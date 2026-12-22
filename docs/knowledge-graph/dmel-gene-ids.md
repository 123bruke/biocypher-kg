# D. melanogaster gene ids: FlyBase release vs the KG's Ensembl GTF

Status (2026-12-15): map built and used by the dmel TAD gene sets (`tadmap_adapter`). Other inputs built from a current FlyBase release
(for example the modERN TF→gene table) can use the same map.

## The problem

The KG's dmel gene nodes come from the Ensembl GTF `Drosophila_melanogaster.BDGP6.54.63.gtf.gz` (header `genebuild-last-updated 2023-09`).
Its gene ids are FlyBase FBgn ids, but from the FlyBase annotation of 2023. Inputs built from a newer FlyBase release (GFF `dmel-all-r6.69.gff.gz`,
the FB2026_03 tables) use the FBgn ids FlyBase has given since then to genes it merged, split or re-annotated. Those ids are not gene nodes in the KG,
so edges to them point to a missing node.

Example: `dysf` is FBgn0290398 in FB2026_03 and FBgn0039411 in the GTF.

## The two annotations compared

FlyBase `dmel-all-r6.69.gtf.gz` against Ensembl `Drosophila_melanogaster.BDGP6.54.63.gtf.gz` (measured 2026-12-15).

| | FlyBase r6.69 GTF | Ensembl BDGP6.54.63 GTF |
|---|---|---|
| Header | none | assembly BDGP6.54, GCA_000001215.4, genebuild 2023-09 |
| `gene` lines | 17,872 (all FBgn) | 24,254: 17,873 FBgn, 5,734 FBti and 162 `RR…` transposable elements, 485 miRNAs keyed by transcript id (`FBtr…_df_nrg`) |
| Protein-coding genes | 13,986 (genes with an `mRNA`) | 13,986 (`gene_biotype "protein_coding"`) |
| Gene attributes | `gene_id`, `gene_symbol` | `gene_id`, `gene_name`, `gene_source`, `gene_biotype` |
| Transcript attributes | `transcript_id`, `transcript_symbol`; biotype only as the feature type (`mRNA`, `ncRNA`, `miRNA`, `pseudogene`, …) | `transcript_id`, `transcript_name`, `transcript_biotype`, `tag "Ensembl_canonical"` |
| Exon attributes | none beyond the transcript ones | `exon_id`, `exon_number` |
| Chromosome names | `2L` … `X`, `Y`, `4`, `mitochondrion_genome` | same |

FBgn ids present in both: 17,838. For these, chromosome and strand agree for all of them, coordinates differ for 131 (newer annotation), and the
symbol differs for 509 (FlyBase renamed them, e.g. `abo` → `ao`, `rut` → `Adcy1`, `Zw` → `G6pd`).

FBgn ids only in FlyBase r6.69: 34 (33 protein-coding, 1 lncRNA). All of them are new ids (FBgn0289… / FBgn0290…). Each one overlaps, on the same
chromosome and strand, a GTF gene with an older id. That older id is one of the new gene's secondary ids in FlyBase.

The KG keeps the Ensembl GTF as the source of gene nodes, because it has the transposable elements and explicit biotypes, and the gene adapter reads
`gene_name` and `gene_biotype`. Inputs that use current FlyBase ids are translated to GTF ids with the map below.

## The map

- Script: [`scripts/dmel/build_dmel_gene_id_to_gtf_map.py`](../../scripts/dmel/build_dmel_gene_id_to_gtf_map.py) (Python 3, standard library only).
- Output: [`scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv`](../../scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv)
  (`flybase_id`, `gtf_id`, `symbol`, `relation`). Unmapped ids, if any, go to `dmel_fb2026_03_to_bdgp6_54_unmapped.tsv`.

The script reads every current Dmel primary FBgn from FlyBase's `fbgn_annotation_ID` table. FlyBase keeps every retired id as a secondary id of the
current gene. For each primary id that is not a GTF gene id, the script applies these rules:

1. If exactly one of its secondary ids is a GTF gene id, the primary id is mapped to it (`secondary id in the GTF`).
2. If several are, and exactly one of them has the current symbol as its GTF `gene_name`, the primary id is mapped to that one
   (`secondary id in the GTF, same symbol`).
3. Otherwise the id is not mapped, and it is written to the unmapped file with the candidates.

Result with FB2026_03 and BDGP6.54.63: 34 primary ids are not in the GTF, and all 34 are mapped (33 by rule 1, 1 by rule 2). The one mapped by
rule 2 is `Or67c` (FBgn0289868), a merge of the protein-coding Or67c (FBgn0036078) and lncRNA:CR44541 (FBgn0265734), and it maps to FBgn0036078.
Every pair also agrees with the match by position (same chromosome and strand, overlapping).

A gene that FlyBase merged has a single current id, and it maps to one GTF gene. The other GTF genes of the merge (here lncRNA:CR44541) get no edges
from inputs that use current ids.

### Rebuild

Rebuild the map whenever the Ensembl GTF or the FlyBase release changes, and name the file after both.

```bash
python3 scripts/dmel/build_dmel_gene_id_to_gtf_map.py \
  --table /mnt/hdd_1/biocypher-kg/input/multi/enhancer_atlas/fbgn_annotation_ID.tsv.gz \
  --gtf /mnt/hdd_1/biocypher-kg/input/dmel/ensembl/Drosophila_melanogaster.BDGP6.54.63.gtf.gz \
  --out scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54.tsv \
  --notes scripts/dmel/gene_id_maps/dmel_fb2026_03_to_bdgp6_54_unmapped.tsv
# expect: [summary] Dmel primary ids in the table=17871 GTF gene ids=24254 not in the GTF=34 mapped=34 not_mapped=0
```

The table used is the FB2026_03 `fbgn_annotation_ID` file (header "Generated: Mon Aug 31 12:49:10 2026", database `fb_2026_03_reporting`). It was
downloaded for the EnhancerAtlas lift, hence its folder. It is FlyBase's precomputed gene file, downloaded from:

```
https://s3ftp.flybase.org/releases/current/precomputed_files/genes/fbgn_annotation_ID_fb_2026_03.tsv.gz
```

The same table is also served without the release in its name (`.../genes/fbgn_annotation_ID.tsv.gz`). Both URLs are under `releases/current/`,
so they serve whichever release is current when they are opened: check the `Generated:` line and the `fb_YYYY_NN` database name in the header.
The local copy is named `fbgn_annotation_ID.tsv.gz` and its header says FB2026_03. FlyBase sits behind a web firewall: from the server's shell the
request returns HTTP 202 with an empty body (checked 2026-12-15), so download it in a browser and copy it to the server.

## Where it is used

| Input | How |
|---|---|
| dmel TAD gene sets (`tad_geneset_dmel_*.csv`) | `scripts/dmel/build_tad_geneset_dmel.py --gene-id-map`: 31 genes replaced in S2R+, 28 in Kc167. 0 gene ids left outside the GTF ([build doc](tadmap-dmel.md)). |
| modERN TF→gene table (PR #380) | Not applied yet: `dysf` (FBgn0290398) gives 4,820 edges to a missing gene node. |

EnhancerAtlas needs the opposite direction: its dm3-era ids are older than the GTF. It has its own map, built by `scripts/dmel/build_dmel_gene_id_map.py`
(see [enhancer-atlas-liftover.md](enhancer-atlas-liftover.md)).
