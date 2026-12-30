# Drosophila input preparation for modERN TFBS, JASPAR and MotifDiff

Section 1 builds the two files required by `TfbsAdapter`. Sections 2 and 3 document
the separate JASPAR and MotifDiff runs and refer to scripts outside this TFBS change.
Section 4 describes the human UCSC input for comparison.

Set `REPO` to the repository root before changing directories. The TFBS scripts use the Python standard library.

```bash
export REPO="$(git rev-parse --show-toplevel)"
export LC_ALL=C
```

See [TFBS score methodology](tfbs_score_methodology.md) for the comparison of ENCODE score fields.

---

## 0. Environment and release notes

Use `LC_ALL=C` when running shell checks. With a decimal-comma locale,
`awk` can compare decimal fields as text and report incorrect extrema.
The Python scripts parse decimal points independently of the shell locale.

The October 2026 variant run used EVA RS release 9. The December 14 check
found identical Drosophila VCFs for releases 9 and 10 (60,847,224 bytes,
MD5 `1cc0c9036c1d78efdce1125cc9292228`). Section 3 lists the source URLs,
the MotifDiff revision and the recorded Python environment.

## 1. TFBS (modERN, dmel)

The `encode_modern_tfbs` entry in `config/dmel/dmel_data_source_config.yaml` lists two manually
provisioned files under `input/dmel/encode/`. The parser writes `modern_dmel_tfbs.tsv`. The mapping script
uses curated overrides to produce `modern_tf_fbgn_map.tsv`.

The peak table retains separate summits. `TfbsAdapter` converts the start to 1-based coordinates
and emits a single node per distinct dm6 interval. For each mapped gene and interval it selects
the row with the highest `signalValue` across files and emits one edge scored with `log10(signalValue)`.
Overlapping intervals with different endpoints remain separate. A TF that maps to multiple genes
contributes to each gene independently.

### Download and verify the peak files

Run the following commands in the `encode/` directory under the configured
Drosophila input directory. The [modERN project](https://www.encodeproject.org/2017-01-11-modern-drosophila-chipseq/)
metadata snapshot contained 4,380 narrowPeak files across dm3 and dm6.
The verification script selects one dm6 file per experiment by output type
and checks file sizes and MD5 checksums.

```bash
wget -O metadata.tsv "https://www.encodeproject.org/metadata/type=Experiment&award.rfa=modERN&replicates.library.biosample.donor.organism.scientific_name=Drosophila+melanogaster&files.file_type=bed+narrowPeak&status=released/metadata.tsv"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="File download URL") c=i} NR>1{print $c}' metadata.tsv > urls.txt
wget -c -i urls.txt
python3 "$REPO/scripts/encode/check_resume_modern.py" \
    --metadata metadata.tsv --files-dir . --out-urls urls_remaining.txt
```

The reference run selected 640 experiments with zero missing or corrupt files.
If files are missing, use `wget -c -i urls_remaining.txt` and repeat the check.
Replace corrupt downloads before parsing. Use the same `--output-type-priority`
for verification, parsing and optional cleanup.

### Build and validate the peak table

```bash
python3 "$REPO/scripts/encode/parse_modern_narrowpeak.py" \
    --metadata metadata.tsv --files-dir . --out modern_dmel_tfbs.tsv &&
python3 "$REPO/scripts/tfbs/check_modern_tsv.py" modern_dmel_tfbs.tsv
python3 "$REPO/scripts/tfbs/signal_value_stats.py" modern_dmel_tfbs.tsv
```

The output columns are `chr`, `start`, `end`, `tf`, `score`, `signalValue`, `pValue`,
`qValue`, `peak`, `file_accession`, `biosample` and `output_type`.

The parser removes the `chr` prefix and maps `chrM` to `MT`. It excludes
scaffolds by default because ENCODE and FlyBase use different scaffold names.
Use `--keep-scaffolds` to retain them. The parser replaces the output only
after reading every selected file and writing at least one peak.

The reference table contains 3,012,910 rows and 613 distinct TF names after
excluding 3,024 scaffold peaks. The checker validates the header, field count,
coordinates and numeric fields. Compare its per-sequence counts with the
reference run when using the same release.

| Sequence | 2L | 2R | 3L | 3R | 4 | X | Y | MT |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Peaks | 554,356 | 555,729 | 645,386 | 700,570 | 12,156 | 543,841 | 128 | 744 |

To list downloads excluded by the selection, run
`python3 "$REPO/scripts/encode/cleanup_modern_extra.py" --metadata metadata.tsv --files-dir .`.
Review `extra_files_to_remove.txt` before using `--delete`.

### Map TF names to FlyBase genes

Use matching releases of the [FlyBase accession table](https://s3ftp.flybase.org/releases/current/precomputed_files/genes/)
and [synonym table](https://s3ftp.flybase.org/releases/current/precomputed_files/synonyms/).
The commands below assume release `2026_03`. Check filenames when using the
`current` links because they change with each release.

```bash
tail -n +2 modern_dmel_tfbs.tsv | cut -f4 | sort -u > modern_tf_names.txt
python3 "$REPO/scripts/tfbs/map_modern_tfs_to_fbgn.py" \
    --names modern_tf_names.txt \
    --flybase-table ../jaspar/fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz \
    --synonym-file "$REPO/aux_files/dmel/fb_synonym_fb_2026_03.tsv.gz" \
    --overrides "$REPO/scripts/tfbs/modern_tf_overrides.tsv" \
    --out modern_tf_fbgn_map.tsv --review-out modern_tf_review_candidates.tsv
```

The mapper checks current symbols, Greek-letter variants and synonyms before
trying a case-insensitive match. Case can distinguish genes such as `h` (hairy)
and `H` (Hairless). Review case-insensitive matches, ambiguous synonyms and
unresolved names in `modern_tf_review_candidates.tsv`.

Curated mappings in `scripts/tfbs/modern_tf_overrides.tsv` take precedence.
The `note` column records the ENCODE evidence for each decision. For example,
ENCODE links `CG6854` to both `FBgn0266441` and `FBgn0266452`. The map stores
both IDs in the same `fbgn` field, separated by a semicolon.

### Cross-check the map against ENCODE

```bash
wget -O encode_targets_dmel.json "https://www.encodeproject.org/search/?type=Target&organism.scientific_name=Drosophila+melanogaster&limit=all&frame=object&format=json" &&
python3 "$REPO/scripts/tfbs/check_targets_against_encode.py" \
    encode_targets_dmel.json modern_tf_fbgn_map.tsv \
    --flybase-table ../jaspar/fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz
```

The `frame=object` response includes NCBI GeneIDs. The checker translates
them to FlyBase IDs using the accession table. Inspect disagreements and
partial matches. Use `--suggest-overrides suggested_overrides.tsv` to export
candidates for manual review.

The October 2026 run used the `2026_03` accession table and the `2026_01`
synonym table. All 613 names agreed with ENCODE after curation (534 exact,
62 synonym, 7 curated, 7 Greek-letter and 3 exact matches from the synonym
file). Repeat the cross-check with the `2026_03` synonym table before using
those counts as a baseline for the newer release.

---

## 2. Motif set (JASPAR) -> `dmel_jaspar_v4.meme`, `dmel_motif_map_v4.tsv`, `dmel_motif_status.tsv`
Adapter: `JasparMotifAdapter` (motif nodes; `biocypher_metta/adapters/jaspar_motif_adapter.py`). The same map is read by `MotifDiffAdapter` (pipeline 3).

Working directory: `/mnt/hdd_1/biocypher-kg/input/dmel/jaspar/`.

**Inputs and sources**
| file | source |
|---|---|
| `JASPAR2026_CORE_insects_redundant_pfms_meme.txt` | https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_insects_redundant_pfms_meme.txt |
| `JASPAR2026_CORE_insects_redundant_pfms_transfac.txt` | https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_insects_redundant_pfms_transfac.txt |
| `DROME_7227_idmapping.dat.gz` (UniProt accession -> FlyBase gene, includes unreviewed entries) | https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/DROME_7227_idmapping.dat.gz |
| `fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz` (FlyBase accession table, release fb_2026_03) | https://s3ftp.flybase.org/releases/current/precomputed_files/genes/ (file name changes with the release) |
| `dmel_motif_overrides.tsv` | Two curated mappings with evidence in the `note` column |

```bash
# 1. downloads (JASPAR files: the "download/data/<year>/CORE" path changes with the JASPAR release; browse https://jaspar.elixir.no/downloads/)
wget https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_insects_redundant_pfms_meme.txt
wget https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_insects_redundant_pfms_transfac.txt
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/DROME_7227_idmapping.dat.gz
wget -r -np -nd -A "fbgn_NAseq_Uniprot_fb_*.tsv.gz" https://s3ftp.flybase.org/releases/current/precomputed_files/genes/
#    FlyBase sits behind a web firewall; if a download is an empty file (HTTP 202, header x-amzn-waf-action: challenge), download in a browser and copy it.
# 2. build the motif set (357 motifs in 2026; resolves every motif to FlyBase gene ids by three routes and reconciles them)
python3 $REPO/scripts/jaspar/build_dmel_motif_set.py \
  --transfac JASPAR2026_CORE_insects_redundant_pfms_transfac.txt \
  --meme JASPAR2026_CORE_insects_redundant_pfms_meme.txt \
  --idmapping DROME_7227_idmapping.dat.gz \
  --flybase-table fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz \
  --overrides $REPO/scripts/jaspar/dmel_motif_overrides.tsv \
  --out dmel_jaspar_v4.meme --map-out dmel_motif_map_v4.tsv --status-out dmel_motif_status.tsv
```
Expected (2026): `357 motifs, 294 distinct accessions`; routes: 294/294 accessions resolved by the UniProt file, 290 by the FlyBase table; statuses
`agree 344, acc_only 10, curated 2, symbol_sibling 1`; nothing "not accepted"; the MEME passes the MotifDiff format check.

**Re-run, 14 December 2026:** with JASPAR files, the UniProt idmapping file and the FlyBase accession table `fb_2026_03` (header: `fb_2026_03_reporting`, generated 31 August 2026) downloaded or checked again that day, the build gave the same counts (357 motifs, 294 accessions; `agree 344, acc_only 10, curated 2, symbol_sibling 1`; not accepted 0) and `dmel_jaspar_v4.meme`, `dmel_motif_map_v4.tsv` and `dmel_motif_status.tsv` are **byte-identical** to the October files (`cmp`).

The three routes: (A) accession -> gene from the UniProt idmapping file; (B) accession -> gene from the FlyBase table (Dmel rows only); (C) current *Dmel* symbol
(exact case) from the same table. Status `agree`, `acc_only`, `symbol_sibling`, `symbol_only`, `disagree` or `none`; defaults accept the first three.
**With a new JASPAR or FlyBase release:** re-run, then read `dmel_motif_status.tsv`: every motif that is `disagree`, `none` or `symbol_only` needs a decision, and each line of
`dmel_motif_overrides.tsv` (MA0239.1 -> prd, MA0452.1 -> Kr; evidence: Meng 2005 PMID 16041365, Noyes 2008 PMID 18332042) must be re-checked, because JASPAR may have corrected those entries.

Optional checks: `python3 $REPO/scripts/jaspar/floor_impact.py dmel_jaspar_v4.meme` (effect of the PWM probability floor: 10 motifs, 113 of 13,088 cells in 2026).
The original `jaspar_motif` configuration follows the HOCOMOCO PWM weighting scheme.
The earlier UniProt reference-proteome filter excluded 40 motifs.

---

## 3. MotifDiff (variant effect) -> one merged `.diff`
Adapter: `MotifDiffAdapter` (edges `tf_snp`; `biocypher_metta/adapters/motif_diff_adapter.py`). Needs pipeline 2 first (`dmel_jaspar_v4.meme`, `dmel_motif_map_v4.tsv`).

**Inputs and sources**
| file | source |
|---|---|
| `7227_GCA_000001215.4_current_ids.vcf.gz` (EVA RS release 9 in October 2026: 5,633,119 variants) | https://ftp.ebi.ac.uk/pub/databases/eva/rs_releases/release_9/by_species/drosophila_melanogaster/GCA_000001215.4/7227_GCA_000001215.4_current_ids.vcf.gz |
| same file name, EVA RS **release 10** (December 2026; byte-identical to release 9, md5 `1cc0c9036c1d78efdce1125cc9292228`; saved as `..._current_ids.release_10.vcf.gz`) | https://ftp.ebi.ac.uk/pub/databases/eva/rs_releases/release_10/by_species/drosophila_melanogaster/GCA_000001215.4/7227_GCA_000001215.4_current_ids.vcf.gz |
| `dmel-all-chromosome-r6.69.fasta.gz` (FlyBase r6.69, 1,870 sequences) | https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/current/fasta/dmel-all-chromosome-r6.69.fasta.gz (scripted download returned an empty file because of the firewall; download in a browser, then `scp`) |
| MotifDiff code | https://github.com/rezwanhosseini/MotifDiff , commit `a28cc5624c2172ea3020d0884cf6cbc3345ca011` |

### 3.1 Prepare the FASTA and the variants
```bash
cd /mnt/hdd_1/biocypher-kg/input/dmel/jaspar
gunzip -k dmel-all-chromosome-r6.69.fasta.gz
grep -c '>' dmel-all-chromosome-r6.69.fasta          # expect 1870; names such as 2L, 2R, 3L, 3R, 4, X, mitochondrion_genome and scaffolds, with no "chr" prefix (check with: grep '>' dmel-all-chromosome-r6.69.fasta | cut -d' ' -f1 | head -20)
```
Prepare the variant list with `scripts/motif_diff/prepare_motifdiff_input.py`. The script checks every REF allele against the FASTA before the run (SNVs only by default) and writes the rejects file:
```bash
python3 "$REPO/scripts/motif_diff/prepare_motifdiff_input.py" \
    --vcf ../eva/7227_GCA_000001215.4_current_ids.vcf.gz \
    --fasta dmel-all-chromosome-r6.69.fasta \
    --out dmel_variants.tsv --rejects dmel_rejects.tsv
```
Re-run on 14 December 2026 (VCF of release 10, FASTA r6.69): the same numbers, and `dmel_variants.tsv` is **byte-identical** to the October file (`cmp`). Expected (EVA release 9 or 10, which are the same file): 5,633,119 read; **5,327,112 kept**; 306,005 dropped as non-SNV; 2 dropped because the sequence `MT` is `mitochondrion_genome` in the FASTA
(optional `--rename-seq MT=mitochondrion_genome` recovers the one MT SNV); **0 reference-allele mismatches** on 2L, 2R, 3L, 3R, 4 and X (this confirms
that EVA and r6.69 share coordinates; any mismatch rate above 1% means the wrong assembly). Indels are excluded by design (`--include-indels` exists, not used).
The reasons in the rejects file (`dmel_rejects.tsv`) are the codes `multiallelic`, `sequence_not_in_fasta`, `missing_id`, `allele_not_ACGT`, `not_SNV`, `allele_longer_than_max_len`, `invalid_pos` and `ref_differs_from_fasta` (header `reason chr pos id ref alt`); nothing reads that file, it is a diagnostic.

### 3.2 Install MotifDiff (do not use the pip package)
```bash
git clone https://github.com/rezwanhosseini/MotifDiff.git ~/MotifDiff
git -C ~/MotifDiff rev-parse HEAD                     # expect a28cc5624c2172ea3020d0884cf6cbc3345ca011
```
The pip package `MotifDiff-pkg` 1.0.0 fails with `--mode average` and lacks the N/gap masking present on GitHub.

### 3.3 Python environment

The December 2026 environment snapshot recorded Python 3.12.2, torch 2.14.1,
numpy 1.26.4, pandas 2.3.3, scipy 1.16.0, pysam 0.22.1, regex 2025.11.3,
typer 0.12.5, click 8.3.1 and matplotlib 3.10.8. The original October run
did not record package versions. The example filenames below follow the
Python 3.12 naming convention.

### 3.4 Test, then run in chunks
```bash
head -1000 dmel_variants.tsv > dmel_variants_test.tsv
time python3 ~/MotifDiff/MotifDiff.py --genome dmel-all-chromosome-r6.69.fasta --motif dmel_jaspar_v4.meme \
    --vcf dmel_variants_test.tsv --nuc mono --method probNorm --mode average --out dmel_test
#    expected: 8 batches, about 5 s of compute; outputs dmel_test_nucleotide_type.mono_score_type.probNorm_mode_type.average.{diff,alt,ref} and ..probNorm.{refMaxPos,altMaxPos}
```
Run the chunks with `scripts/motif_diff/run_motifdiff_chunks.sh`. The script splits the variants (250,000 per chunk, 22 chunks), runs MotifDiff on each chunk into `chunks/`, and writes `chunks/v_NNN.done` only when the `.diff` has exactly one line per variant plus the header; re-running resumes and skips finished chunks.
```bash
nohup bash "$REPO/scripts/motif_diff/run_motifdiff_chunks.sh" \
    dmel_variants.tsv dmel-all-chromosome-r6.69.fasta dmel_jaspar_v4.meme 250000 chunks > chunks.log 2>&1 &
tail -f chunks.log
```
The arguments are `VARIANTS.tsv GENOME.fasta MOTIFS.meme [CHUNK_LINES] [OUTDIR]`. The script uses `MOTIFDIFF` (default `~/MotifDiff/MotifDiff.py`) and `KEEP_EXTRA` (default 1). Expected: `[all done] 22 chunks`, about 4.8 hours, 91 GiB (the `.diff` files are about 26 GiB; `KEEP_EXTRA=0` deletes `.alt`, `.ref`,
`.refMaxPos`, `.altMaxPos` per chunk). It runs serially because every run writes `coordinatesUsed.bed` in the current directory.

**Repeatability check (14 December 2026).** The first 1,000 variants of the October list were scored again with the October motif file, the same MotifDiff commit and the environment of section 3.3 (Python 3.12.2, torch 2.14.1): the output is byte-for-byte identical to the first 1,001 lines of the October `.diff` (`cmp`). This covers 1,000 variants, all on 2R, not the whole run. An EVA release 10 download for this species turned out byte-identical to release 9 (section 0).

### 3.5 Verify and merge into one `.diff` (the adapter reads one file)
```bash
pgrep -af run_motifdiff_chunks.sh || echo "runner is not running"
wc -l chunks/v_*average.diff | tail -1                # expect 5327134 = 5,327,112 variants + 22 header lines
grep -l -E "Traceback|Error" chunks/*.log || echo "no errors in the logs"
for f in chunks/v_*average.diff; do head -1 "$f" | md5sum; done | sort | uniq -c   # expect ONE line, count 22
mkdir -p ../motif_diff && out=../motif_diff/_mono_probNorm_average.diff
head -1 chunks/v_000_*average.diff > $out
for f in chunks/v_*average.diff; do tail -n +2 "$f" >> $out; done
wc -l $out                                            # expect 5327113
LC_ALL=C awk -F'\t' '{print NF}' $out | sort | uniq -c   # expect a single line: 5327113 358 (header + variants, 357 motifs + the id column)
LC_ALL=C grep -c ',' $out                             # expect 0 (a comma would mean a locale problem when the numbers were written)
```
Adapter input: `/mnt/hdd_1/biocypher-kg/input/dmel/motif_diff/_mono_probNorm_average.diff` (empty first header cell; columns named like `MA0010.1 br`; lowercase `rs` ids).
The `motif_diff_tf_snp` configuration uses `threshold: 0.001`, `variant_prefix: "EVA:"` and `uppercase_variant: false`, so an input `rs123` becomes the graph identifier `EVA:rs123`, matching EVA adapter node IDs. Gene IDs remain bare `FBgn...` identifiers.
Summarise the merged `.diff` with `scripts/motif_diff/diff_stats.py` (reads the first 200,000 rows by default; `--max-rows 0` reads the whole file, and `--total-rows N` sets the row count used to scale the estimated edge count):
```bash
python3 "$REPO/scripts/motif_diff/diff_stats.py" $out --max-rows 200000
```
Expected output: approximately 84 million edges at threshold `1e-3`.
Run `pytest test/test_motif_diff_adapter.py -v` for the adapter test.

**New data:** a new EVA release repeats 3.1 and 3.4 to 3.5 (the motif set is unchanged, so only the new variants need scoring). A new JASPAR release changes the motifs, so
pipeline 2 and **all of section 3** must be re-run from scratch.

---

## 4. Human TFBS input

The human configuration reads `tfbs/encRegTfbsClustered.txt.gz` for
`tfbs_transcription_factor_binding_site` and `tfbs_gene_association`.
For this headerless UCSC table, `TfbsAdapter` resolves
TF symbols to Ensembl IDs with `HGNCProcessor` and divides the UCSC cluster score by 1,000.
The fly configuration in section 1 uses the FlyBase map and applies the logarithm to the
strongest signal for each gene and binding site. These two score scales differ.

### Historical signal distribution

The October 2026 table included 3,024 scaffold peaks (3,015,934 peaks across 640 experiments).
`signalValue` from 2.0002 to 191,863; quantiles 1%: 34.4, 5%: 55.9, 25%: 125.8, median 211.5, 75%: 374.5, 95%: 1,097, 99%: 2,823, 99.9%: 9,918. Bands: below 10: 0.38%;
10 to 100: 16.36%; 100 to 1,000: 77.44%; 1,000 to 10,000: 5.71%; 10,000 to 100,000: 0.10% (2,968 peaks); above 100,000: 5 peaks. Per experiment: the median
of an experiment's peaks goes from 44.7 to 1,077 (24 times between the lowest and the highest), 25% 92.9, median 161.3, 75% 251.3; the maximum of an
experiment goes from 192 to 191,863 (median 3,161) and 549 of 640 experiments have a maximum above 1,000. Dividing by 1,000 as the human adapter does would give a median of 0.21
but leave 5.81% of the peaks (175,319) at or above 1; a min-max scaling of log10 would put the bulk (10 to 1,000) between 0.14 and 0.54.
