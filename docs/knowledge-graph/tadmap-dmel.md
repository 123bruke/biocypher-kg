# TADs for D. melanogaster: building the gene-set input files of tadmap\_adapter

Nov 9, 2026 · @Saulo · updated Dec 15, 2026

## Purpose and outputs

Two D. melanogaster TAD gene-set files were built in house, one per cell line, in the same format as the human TADMap file (`TADMap_geneset_hs.csv`). They are inputs to `tadmap_adapter`.

| File | Cell line | Source study | TADs | Genes assigned |
| --- | --- | --- | --- | --- |
| `tad_geneset_dmel_S2Rplus_GSE101317.csv` | S2R+ | Wang et al. 2018, GEO GSE101317 | 4,123 | 13,273 |
| `tad_geneset_dmel_Kc167_GSE89112.csv` | Kc167 | Eagen & Kornberg 2017, GEO GSE89112 | 2,126 | 11,274 |

**How these differ from the human file.** The human TADMap file is a consensus layout across 7 human cell types, published by TADMap. The dmel files are not a consensus: each holds the TADs called in one cell line by its original study, lifted to dm6. They are kept as separate sets for now, so each dmel TAD node carries the biosample it comes from.

**Provenance.** No published dmel TADMap exists, so `source` / `source_url` point to the GEO series of each study rather than to TADMap. Each CSV header points to this document.

## In the KG

`TADMapAdapter` reads both species' files. The dmel files sit in the dmel input folder, under `tadmap/` (`/mnt/hdd_1/biocypher-kg/input/dmel/tadmap/`);
they are not download-managed (`tadmap` entry of `config/dmel/dmel_data_source_config.yaml`). Samples: `samples/dmel/tadmap/`.

| | Human (TADMap) | dmel Kc167 | dmel S2R+ |
| --- | --- | --- | --- |
| Config entries | `tadmap`, `tadmap_gene` | `tadmap_kc167`, `tadmap_gene_kc167` | `tadmap_s2rplus`, `tadmap_gene_s2rplus` |
| `outdir` | `tadmap` | `tadmap/kc167` | `tadmap/s2rplus` |
| `biosample_stable_id` (config arg) | unset | `FBtc0000001` | `FBtc0000150` |
| TAD node ID | `SO:chr1_800001_1350000_GRCh38_9606` | `SO:2L_58501_73000_dm6_7227_FBtc0000001` | `SO:2L_7717_17449_dm6_7227_FBtc0000150` |
| `source` | TADMap | GEO GSE89112 | GEO GSE101317 |

- **TAD node ID:** `SO:{chr}_{start}_{end}_{assembly}_{taxon_id}`, plus `_{biosample_stable_id}` for the per-cell-line sets. This is the pattern of
  the EnhancerAtlas IDs (which append the tissue). The start is 1-based, like every position in the KG (the CSVs hold BED coordinates; see
  [genomic-coordinates.md](genomic-coordinates.md)). The assembly follows from the taxon (`GRCh38`, `dm6`). No TAD has the same coordinates in both
  dmel sets (checked), so the biosample in the ID keeps the sets apart by design, not to avoid a clash.
- **Breaking change for the human set:** its TAD IDs gain `_9606` (`SO:chr1_800001_1350000_GRCh38` → `SO:chr1_800001_1350000_GRCh38_9606`).
  Anything that stores TAD IDs (hypgen, saved queries) must be updated.
- **Biosample:** the `tad` node carries `biosample_stable_id` and `biosample_name`; the `gene in tad region` edge carries `biosample_name`.
  The adapter takes only `biosample_stable_id` and looks up the name and the provenance (`BIOSAMPLES`, `SOURCES`, `SOURCE_URLS`), so an unknown
  ID fails at start-up.
- **Genes:** field 2 of each gene entry, as `FlyBase:<FBgn>` (writers strip the prefix and uppercase the ID). The FBgn are the ids of the KG's
  Ensembl GTF (see Gene ids below).

## Source data and biosamples

Both TAD lists are the processed TAD calls deposited in GEO, on dm3 coordinates.

|  | S2R+ | Kc167 |
| --- | --- | --- |
| Study | Wang et al. 2018, sub-kb Hi-C | Eagen & Kornberg 2017 |
| GEO series | [GSE101317](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE101317) | [GSE89112](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89112) |
| File | `GSE101317_S2Rplus_G1S_domain.txt.gz` | `GSE89112_Kc167combined_TADs.txt.gz` |
| Rows | 4,123, no header | 2,126 + 1 header row |
| Columns used | chr, start, end | chr1, x1, x2 (2D annotation; x1/x2 = y1/y2) |
| Coordinates | 0-based, `chr` prefix | 0-based, `chr` prefix, 500-bp bins |
| Median TAD length | 13.2 kb | 21.5 kb |
| FBbt term | FBbt:00005737 *S2 cell-line* (parent; FBbt has no S2R+ term) | FBbt:00005349 *Kc167 cell-line* (exact) |
| FlyBase cell line | [FBtc0000150](https://flybase.org/reports/FBtc0000150) | [FBtc0000001](https://flybase.org/reports/FBtc0000001) |
| Cellosaurus | CVCL\_Z831 | CVCL\_Z834 |

**Build evidence (dm3).** The 2R/3R minimum starts are well below the \~4.1 Mb of pericentric sequence added in dm6 (S2R+: 2R 1,540,591, 3R 22,987; Kc167: 2R 574,000, 3R 46,500). All maximum ends are at or below the dm3 arm lengths.

**Not used:** `GSE89112_Kc167combined_loops.txt.gz` (120 Hi-C loops). Loops are a different structure and the schema has no loop type; see Open questions.

## Assemblies and chromosome sizes

Source assembly is UCSC dm3 (BDGP Release 5); target is UCSC dm6 (BDGP Release 6 + ISO1 MT, NCBI GCA\_000001215.4), annotated with FlyBase r6.69. Arm sizes agree across four independent sources.

| Arm | dm3 (bp) | dm6 / FlyBase R6 (bp) |
| --- | --- | --- |
| 2L | 23,011,544 | 23,513,712 |
| 2R | 21,146,708 | 25,286,936 |
| 3L | 24,543,557 | 28,110,227 |
| 3R | 27,905,053 | 32,079,331 |
| 4 | 1,351,857 | 1,348,131 |
| X | 22,422,827 | 23,542,271 |
| Y | — | 3,667,352 |

Sources checked:

- UCSC `dm3.chrom.sizes` and `dm6.chrom.sizes` (hgdownload.soe.ucsc.edu/goldenPath/…/bigZips/).
- FlyBase release notes, Table 2 "Detailed Information on the BDGP Release\_6 Assembly" ([FB2022\_03](https://flybase.org/docs/archive/releasenotes_2022_03)), with GenBank/RefSeq accessions matching UCSC's dm6 assembly table.
- FlyBase `dmel-all-chromosome-r6.69.fasta.gz`, lengths counted from the sequence.
- The chain file headers (`tSize` / `qSize`), one same-arm pair per arm with exactly these sizes.

Names: dm3 and the lifted BED use UCSC names (`chr2L`); the output CSVs use FlyBase names (`2L`), matching the r6.69 GFF.

## Tools and inputs

| Item | Detail |
| --- | --- |
| liftOver | UCSC binary, default parameters (`-minMatch=0.95`) |
| Chain | UCSC `goldenPath/dm3/liftOver/dm3ToDm6.over.chain.gz`, md5 `582f6f4067e41542a4b77a7401dadd45` (matches UCSC `md5sum.txt`) |
| Gene annotation | FlyBase `dmel-all-r6.69.gff.gz` |
| Gene-id map | `scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv`, current FlyBase ids → ids of the KG's Ensembl GTF (see Gene ids below) |
| Gene-set builder | `scripts/dmel/build_tad_geneset_dmel.py` (Python 3, standard library only) |
| Set comparison | `scripts/dmel/compare_tad_sets.py` (Python 3, standard library only) |
| Shell | zcat, mawk, sort, join, uniq; every sort/join/awk run with `LC_ALL=C` (server locale is pt\_BR) |

**Cross-arm blocks in the chain.** Almost all of each dm3 arm maps to the same dm6 arm; all 27,905,053 bp of dm3 3R map to dm6 3R. The largest cross-arm block is chr4 → chr3R (24,053 bp), matching FlyBase's note that \~24.1 kb were removed from the Release 5 chr4 start. The remaining cross-arm blocks are small: chrX → chr2R (1,193 bp) and X/2L blocks of 32–2,928 bp to `chrUn_*` / `chrX_*_random`.

## Procedure

All steps ran in `/mnt/hdd_1/biocypher-kg/input/dmel/tadmap`. Each TAD gets a stable ID before liftOver so that lost, moved or resized TADs can be traced one by one.

1. Confirm the input build (2R/3R min starts and max ends; see Source data).

```bash
zcat GSE101317_S2Rplus_G1S_domain.txt.gz | LC_ALL=C awk '$1=="chr2R"||$1=="chr3R"{if(!($1 in m)||$2<m[$1])m[$1]=$2} END{for(c in m)print c,m[c]}'
```

2. Verify the chain file and its sizes.

```bash
curl -s https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/md5sum.txt | grep dm3ToDm6
md5sum dm3ToDm6.over.chain.gz
zcat dm3ToDm6.over.chain.gz | awk '$1=="chain"{print $3,$4,"->",$8,$9}' | sort -u
```

3. Build a BED with IDs and lift it. S2R+ uses IDs `tad<N>`; Kc167 skips the header row and uses `kc<N>`.

```bash
# S2R+
zcat GSE101317_S2Rplus_G1S_domain.txt.gz | LC_ALL=C awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"tad"NR}' > wang_s2rplus_tads_dm3.bed
liftOver wang_s2rplus_tads_dm3.bed dm3ToDm6.over.chain.gz wang_s2rplus_tads_dm6.bed wang_s2rplus_tads_unmapped.bed

# Kc167
zcat GSE89112_Kc167combined_TADs.txt.gz | LC_ALL=C awk 'BEGIN{OFS="\t"} $2 ~ /^[0-9]+$/ {c=$1; if(c !~ /^chr/) c="chr"c; print c,$2,$3,"kc"(++n)}' > eagen_kc167_tads_dm3.bed
liftOver eagen_kc167_tads_dm3.bed dm3ToDm6.over.chain.gz eagen_kc167_tads_dm6.bed eagen_kc167_tads_unmapped.bed
```

4. Audit the lift: count unmapped TADs, then list TADs that changed chromosome (`CHROM`) or length (`LEN`). Shown for S2R+; Kc167 is the same with its file names.

```bash
grep -v '^#' wang_s2rplus_tads_unmapped.bed | wc -l
LC_ALL=C join -t $'\t' -1 4 -2 4 <(LC_ALL=C sort -k4,4 wang_s2rplus_tads_dm3.bed) <(LC_ALL=C sort -k4,4 wang_s2rplus_tads_dm6.bed) |
  LC_ALL=C awk -F'\t' 'BEGIN{OFS="\t"}{l3=$4-$3; l6=$7-$6;
    if($2!=$5) print "CHROM",$1,$2":"$3"-"$4,$5":"$6"-"$7;
    else if(l3!=l6) print "LEN",$1,$2":"$3"-"$4,l3,l6,l6-l3}' > lift_audit.txt
```

5. Check the 3R offset against FlyBase's Release 5 → 6 mapping (expected: every 3R TAD shifted by +4,174,278).

```bash
LC_ALL=C join -t $'\t' -1 4 -2 4 <(LC_ALL=C sort -k4,4 wang_s2rplus_tads_dm3.bed) <(LC_ALL=C sort -k4,4 wang_s2rplus_tads_dm6.bed) |
  LC_ALL=C awk -F'\t' '$2=="chr3R"{print $6-$3, $7-$4}' | LC_ALL=C sort | uniq -c
```

6. Build the gene-set CSVs. `REPO` is the repository root. The script writes the `#` provenance lines (`--header`) and replaces the gene ids
   that the KG's Ensembl GTF does not have (`--gene-id-map`; see Gene ids below).

```bash
GFF=/mnt/hdd_1/biocypher-kg/input/dmel/flybase/dmel-all-r6.69.gff.gz
MAP=$REPO/scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv
python3 $REPO/scripts/dmel/build_tad_geneset_dmel.py --tads wang_s2rplus_tads_dm6.bed --gff $GFF --gene-id-map $MAP \
  --header "dmel TAD gene set, built in house (not a TADMap release)" \
  --header "cell line: S2R+ (FBtc0000150); source: GEO GSE101317 (Wang et al. 2018); lifted dm3->dm6; FlyBase r6.69; gene ids as in the Ensembl GTF BDGP6.54 (scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv)" \
  --header "build documentation: docs/knowledge-graph/tadmap-dmel.md" \
  --out tad_geneset_dmel_S2Rplus_GSE101317.csv
# expect: [summary] tads=4123 ... ; gene ids replaced by --gene-id-map: 31 gene(s)
python3 $REPO/scripts/dmel/build_tad_geneset_dmel.py --tads eagen_kc167_tads_dm6.bed --gff $GFF --gene-id-map $MAP \
  --header "dmel TAD gene set, built in house (not a TADMap release)" \
  --header "cell line: Kc167 (FBtc0000001); source: GEO GSE89112 (Eagen & Kornberg 2017); lifted dm3->dm6; FlyBase r6.69; gene ids as in the Ensembl GTF BDGP6.54 (scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv)" \
  --header "build documentation: docs/knowledge-graph/tadmap-dmel.md" \
  --out tad_geneset_dmel_Kc167_GSE89112.csv
# expect: [summary] tads=2126 ... ; gene ids replaced by --gene-id-map: 28 gene(s)
```

Without `--gene-id-map` and `--header`, the script reproduces the first build byte for byte (`*.noheader.csv`, checked 2026-12-15).

7. Compare the two sets.

```bash
python3 $REPO/scripts/dmel/compare_tad_sets.py \
  --bed-a wang_s2rplus_tads_dm6.bed --csv-a tad_geneset_dmel_S2Rplus_GSE101317.csv --name-a S2R+ \
  --bed-b eagen_kc167_tads_dm6.bed  --csv-b tad_geneset_dmel_Kc167_GSE89112.csv  --name-b Kc167
```

## Output format and gene assignment

The CSVs follow the human TADMap file exactly: a `tad,genelist` header, then one row per TAD.

```csv
tad,genelist
1|2L|7716|17449,SYM1|Ensembl:FBgn0000001|FlyBase:SYM1;SYM2|Ensembl:FBgn0000002|FlyBase:SYM2
2|2L|21643|66422,
```

- **`tad`** = `<id>|<chrom>|<start>|<end>`. IDs run 1..N in arm order (2L, 2R, 3L, 3R, 4, X, Y). Coordinates are the lifted dm6 BED coordinates (0-based, half-open). Chromosome names have no `chr` prefix.
- **`genelist`** = genes separated by `;`, each `SYMBOL|Ensembl:FBgn…|FlyBase:SYMBOL`. Ensembl uses FlyBase FBgn IDs as dmel gene IDs, so field 2 is what the adapter reads. Field 2 is the id of the KG's Ensembl GTF (BDGP6.54), and the symbols are FlyBase r6.69's (see Gene ids). The script stops if a symbol contains `,`, `;` or `|`.
- **Gene universe:** protein-coding genes, defined as a FlyBase `gene` with at least one `mRNA` child (13,968 in r6.69 on the main arms). The human file is also protein-coding only.
- **Assignment:** a gene is listed in every TAD it overlaps by at least 1 bp, as in the human file. GFF coordinates are converted to 0-based half-open before comparing.
- **Empty TADs** are kept with an empty `genelist`, as in the human file (118 there).
- **Provenance header:** `#`-prefixed lines before `tad,genelist`, pointing to this document, written by `build_tad_geneset_dmel.py --header`. The adapter must skip `#` lines before the header. The first build prepended them in the shell; its header-less output is kept as \*.noheader.csv, and the files before the gene-id map as \*.pre_gene_id_map.csv.

## Gene ids: FlyBase r6.69 vs the KG's Ensembl GTF

The genes come from the FlyBase r6.69 GFF, but the KG's dmel gene nodes come from the Ensembl GTF BDGP6.54.63, whose FlyBase annotation dates from
2023. FlyBase has since given new FBgn ids to 34 genes it merged or re-annotated, so the first build listed 31 genes (S2R+) and 28 (Kc167) whose ids are
not gene nodes in the KG. Example: `dysf` is FBgn0290398 in r6.69 and FBgn0039411 in the GTF.

The build replaces them with the GTF id from `scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv`, which is built from FlyBase's secondary ids.
The comparison of the two annotations, the mapping rule and the rebuild command are in
[docs/knowledge-graph/dmel-gene-ids.md](dmel-gene-ids.md).

Effect (2026-12-15): the TAD rows, the gene entries per TAD (15,824 S2R+, 11,661 Kc167) and every count below are unchanged. 33 lines differ in S2R+
and 24 in Kc167, only in field 2 of the replaced genes. 0 gene ids are left outside the GTF.

## QC results

Both lifts were clean: no TAD failed to map and none moved to another chromosome. Seven TADs changed length, all next to Release 6 assembly changes.

| Check | S2R+ | Kc167 |
| --- | --- | --- |
| TADs in / unmapped | 4,123 / 0 | 2,126 / 0 |
| CHROM (moved chromosome) | 0 | 0 |
| LEN (length changed) | 6 | 1 (kc745, −18 bp) |
| 3R offset | all 986 TADs +4,174,278 | all 507 TADs +4,174,278 |

**S2R+ length changes (dm3 coordinates):**

| TAD | dm3 location | Change (bp) | Explanation |
| --- | --- | --- | --- |
| tad1700 | chr3L:4,840,313–5,126,762 | +6,900 | Spans the 3L gap sized at 7 kb in R6 (3L:5,107,767..5,114,766); the 3L offset after it is exactly +6,900 |
| tad3340 | chr4:1,217,070–1,233,973 | +16,900 | A 100-bp placeholder gap became a sized 17,000-bp gap: the r6.69 FASTA has one N run at chr4:1,200,663–1,217,662 inside the lifted TAD (dm6 chr4:1,196,444–1,230,247). Half of the 33.8 kb TAD is now N; its 3 genes (PIP4K, Mitf, Dyrk3) are unaffected |
| tad3343 | chrX:38,004–98,981 | −617 | Distal X tip, outside FlyBase's unchanged X span |
| tad1399 | chr2R:18,694,392–18,741,886 | −18 | The 18 bp of dm3 2R that don't align to dm6 2R in the chain fall here; Kc167's only LEN TAD (kc745, chr2R:18,698,000–18,738,000) loses the same 18 bp |
| tad4080 | chrX:20,122,530–20,127,531 | +48 | Just past the end of FlyBase's unchanged X span (r5 20,073,489) |
| tad4081 | chrX:20,129,799–20,262,274 | −1 | Same region as tad4080 |

**3R offset.** The chain's +4,174,278 is correct. FlyBase's Table 2 states r5:3R:1 → r6:3R:4,174,278, but its own gap table lists 3R:4,174,179..4,174,278 as an unsized gap, so sequence starts at 4,174,279. The arm end confirms it: 27,905,053 + 4,174,278 = 32,079,331.

**Gene sets (vs. the human TADMap file):**

|  | S2R+ | Kc167 | Human TADMap |
| --- | --- | --- | --- |
| TADs | 4,123 | 2,126 | 3,036 |
| Median TAD length | 13.2 kb | 21.5 kb | 700 kb |
| Median genes per TAD | 3 | 4 | 4 |
| Singleton TADs | 594 (14.4%) | 267 (12.6%) | 319 (10.5%) |
| Empty TADs | 25 | 4 | 118 |
| Genes assigned | 13,273 | 11,274 | 17,673 |
| Protein-coding genes in no TAD | 695 (5.0%) | 2,694 (19.3%) | — |
| Genes in >1 TAD | 2,240 (16.9%) | 356 (3.2%) | 1,283 (7.3%) |

## Comparison between the two sets

The sets agree well and are largely nested: S2R+ TADs mostly subdivide Kc167 TADs. Cell line, resolution and calling method all differ, so the data cannot separate biology from method.

**Coverage.** S2R+ TADs cover 111.9 Mb and Kc167 TADs 95.4 Mb. 96.9% of Kc167 TAD sequence lies inside S2R+ TADs; 82.7% of S2R+ TAD sequence lies inside Kc167 TADs (bp Jaccard 0.806). Kc167 TADs leave gaps between neighbours: its 2,126 TADs have 4,252 distinct boundaries, so no two share one.

**Boundaries** (fraction within tolerance; baseline = uniform random positions, 20 runs):

| Tolerance | Kc167 → S2R+ | Random | S2R+ → Kc167 | Random |
| --- | --- | --- | --- | --- |
| 0 bp | 0.000 | 0.000 | 0.000 | 0.000 |
| ≤500 bp | 0.300 | 0.043 | 0.247 | 0.035 |
| ≤1 kb | 0.498 | 0.083 | 0.384 | 0.066 |
| ≤2 kb | 0.703 | 0.158 | 0.509 | 0.122 |
| ≤5 kb | 0.868 | 0.328 | 0.660 | 0.260 |

The uniform baseline is weak, since real boundaries cluster near genes; read it as "far above chance placement", not a significance test.

**Gene pairs sharing a TAD** (what `in_tad_with` relations encode), over the 11,013 genes assigned in both sets:

- 90.8% of S2R+ co-TAD pairs are also co-TAD in Kc167.
- 48.9% of Kc167 co-TAD pairs are also co-TAD in S2R+.
- All genes: S2R+ 42,691 pairs, Kc167 64,368, shared 30,329, union 76,730 (Jaccard 0.395; 0.465 over the shared genes).

## Open questions and TO DOs

**Decided for now, revisit later**

- Separate TAD sets per cell line, unlike the human consensus. A consensus would need a merge method; tadmap does not ship the code that built its scaffold.
- TAD node ID: `SO:{chr}_{start}_{end}_{assembly}_{taxon_id}`, as EnhancerAtlas does, with assembly `GRCh38` for the human set and `dm6` for dmel. The dmel IDs append the FlyBase cell-line ID: FBtc0000001 for Kc167, FBtc0000150 for S2R+ (decided December 2026; see In the KG).
- Biosample kept as `tad` node properties, not as an edge, until dmel `cell_line` nodes exist (see TO DO). Not set for the human set.
- The `gene in tad region` edge also carries `biosample_name`, so each edge identifies its source set without a node lookup.
- hypgen uses both dmel sets.
- Input files live under `tadmap/` in each species' input folder (dmel: `input/dmel/tadmap/`; human: `input/hsa/tadmap/`).

| TAD set | `biosample_stable_id` | `biosample_name` |
| --- | --- | --- |
| Kc167 | FBtc0000001 | kc167 |
| S2R+ | FBtc0000150 | s2rplus |

**Open**

- Gene assignment rule: any ≥1 bp overlap (current, as in the human file) vs. TSS-based. Any-overlap puts 16.9% of S2R+ genes in more than one TAD.
- Genes in no TAD (695 S2R+, 2,694 Kc167): no TAD edge (current) vs. nearest TAD. Downstream, "no TAD in this cell line" must not read as "absent".
- `GSE89112_Kc167combined_loops.txt.gz` (120 loops, 1-based anchors, 7 loops > 1 Mb): unused. Using it needs a schema type for loops and a new adapter.

**TO DO**

- [x] Inspect the Kc167 `LEN` TAD: kc745, −18 bp, same region as S2R+ tad1399.
- [x] Confirm the chr4 gap behind tad3340: a 17,000-bp N run in the r6.69 FASTA, with no genes in it.
- [x] Make the adapter skip `#` lines before the `tad,genelist` header (December 2026).
- [x] Have `build_tad_geneset_dmel.py` write the header itself (`--header`, 2026-12-15).
- [x] Replace the gene ids that the KG's Ensembl GTF does not have (`--gene-id-map`, 2026-12-15; see Gene ids).
- [x] Schema: add `biosample_stable_id` and `biosample_name` to `tad`; add `biosample_name` to `gene in tad region` (December 2026). Its `taxon_id` stays `int`, like the other 19 schema entries that declare it as `int`/`integer`.

### TO DO: request an S2R+ term in FBbt

FBbt (the Drosophila Gross Anatomy Ontology, imported by BioAS) has no S2R+ term. Its cell-line branch has only 14 terms; the closest is FBbt:00005737 *S2 cell-line*, the parent line. S2R+ is an S2 isolate that expresses the Wingless receptors Frizzled and Frizzled 2 (Yanagawa et al. 1998), so the S2R+ TAD set uses the broader parent term for now.

A related gap: FBbt classes Kc167 as both embryo-derived and hemocyte-derived, but S2 only as embryo-derived. A query on "hemocyte-derived cell-line" returns Kc167 TADs but not S2R+ TADs, although both lines are described as hemocyte-like.

Steps to request the term from FlyBase:

1. Search the FBbt issue tracker, [github.com/FlyBase/drosophila-anatomy-developmental-ontology/issues](https://github.com/FlyBase/drosophila-anatomy-developmental-ontology/issues), for "S2R+" or "S2 receptor plus" to avoid a duplicate.
2. Open a new issue, using the new-term template if the repository offers one (not checked). Include:
   - Proposed label: S2R+ cell-line
   - Parent: is\_a FBbt:00005737 (S2 cell-line)
   - Definition (draft; check against the paper): "S2 cell-line isolate that expresses the Wingless receptors Frizzled and Frizzled 2 and responds to Wingless signaling, unlike most S2 stocks."
   - Reference: Yanagawa, Lee & Ishimoto (1998) J. Biol. Chem. 273:32353-32359 (FlyBase FBrf0105343)
   - Synonyms: "S2 receptor plus" (exact), "S2-R+" (exact)
   - Cross-references: FlyBase FBtc0000150, Cellosaurus CVCL\_Z831
   - Requester ORCID, if asked
3. Optionally, in the same or a separate issue, ask whether S2 cell-line should also be is\_a hemocyte-derived cell-line.
4. Once released: confirm the term in the published `fbbt.obo`, bump the FBbt version BioAS imports, replace FBbt:00005737 in the S2R+ set, rebuild.

### TO DO: replace biosample properties with edges to `cell_line` nodes

The biosample properties are a stopgap. The schema already has a `cell line` node type (`is_a: ontology term`, biolink:CellLine), but no dmel cell-line nodes exist. FBbt's cell-line terms sit inside the anatomy ontology (under somatic cell) and cover only a few lines, so they cannot compose dmel `cell_line` nodes on their own.

When a separate set of dmel cell-line terms exists, created by us or by FlyBase:

1. Load the dmel cell lines as `cell_line` nodes (at least FBtc0000001 Kc167 and FBtc0000150 S2R+), each mapped to its FBbt term.
2. Add a schema edge from `tad` to `cell line` (label and predicate to be decided).
3. Have `tadmap_adapter` emit that edge for the dmel sets, using the FBtc ID already in the TAD node ID.
4. Remove `biosample_stable_id` and `biosample_name` from `tad`, and rebuild.
