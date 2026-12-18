# TFBS scoring in Drosophila and cross-species considerations

## How the Drosophila knowledge graph uses these measurements

The modERN peak table has one row per summit. In the [full-table review](https://github.com/rejuve-bio/biocypher-kg/pull/380#issuecomment-7559443699),
2,429,922 of 3,012,910 rows had a zero `score`. Every row had a positive
`signalValue`, ranging from about 2 to 191,863. The fly configuration uses
`log10(signalValue)` to compress that range while preserving the order of the signals.

Several summits can map to the same gene and genomic interval. The adapter
retains the highest signal for each FlyBase gene and exact dm6 interval before
applying the logarithm. For example, signals of 1,471.17 and 23,641.96 for the
same pair yield one `gene_tfbs` edge with a score of approximately 4.374.
The two genes mapped from `CG6854` are considered independently. If the
highest signal is non-positive, the edge has a missing log score.

See [the input runbook](tfbs_motif_dif_jaspar_REPRODUCIBILITY.md) for the
preparation steps. The cross-species investigation below describes the
original measurements and proposals for hypgen.

**Scope:** sourcing and validating a quantitative TF ChIP-seq score (binding
strength per peak) for the `transcription_binding_site` / `binds_to` edge in
hypgen, as the pipeline is extended from human (hsa) to *D. melanogaster*
(dmel), and subsequently to mouse (mmu).

The analysis below covers the original Drosophila extraction.
The proposed human and mouse extractions are outside the scope of the fly adapter.

---

## 1. Background

hypgen's existing human-side TFBS data is sourced indirectly, via a live
UCSC REST API call to the `encRegTfbsClustered` track (`inference_util.py`,
`get_tfbs_data`). This track is hardcoded to `genome=hg38` and has no dm6
(or mm10/mm39) equivalent, so it cannot be reused as-is for dmel or mmu.

Two candidate replacement sources were evaluated for dmel:

- **ReMap 2022** (`remap.univ-amu.fr`) — third-party aggregation of public
  ChIP-seq datasets, including Human, Mouse, Drosophila, and Arabidopsis
  [5, 6].
- **modERN** (via the ENCODE portal) — the official "model organism ENCODE"
  project, which processes *D. melanogaster* and *C. elegans* TF ChIP-seq
  through the same uniform pipeline used for human/mouse ENCODE data [3].

**modERN was selected** because it uses ENCODE's own standardized
TF-ChIP-seq processing pipeline (same pipeline family as the data that
originally fed the human `encRegTfbsClustered` track), giving a
methodologically closer match to the human side than ReMap's independent
Bowtie2+MACS2 reprocessing.

---

## 2. Pipeline overview

Set `REPO` to the repository root and run the commands from the ENCODE input directory.

### 2.1 Metadata retrieval

```bash
wget -O metadata.tsv "https://www.encodeproject.org/metadata/type=Experiment&award.rfa=modERN&replicates.library.biosample.donor.organism.scientific_name=Drosophila+melanogaster&files.file_type=bed+narrowPeak&status=released/metadata.tsv"
```

This returns **all** modERN TF ChIP-seq narrowPeak files for *D.
melanogaster*, across **both** genome assemblies (dm3 and dm6) and **all**
file output types (see §2.2). For this species: **4,380 rows** total
(2,986 dm6 + 1,394 dm3).

The equivalent query for human and mouse (dropping `award.rfa=modERN`,
since modERN does not cover these species — see §5):

```bash
# Human
wget -O metadata_human.tsv "https://www.encodeproject.org/metadata/type=Experiment&assay_title=TF+ChIP-seq&replicates.library.biosample.donor.organism.scientific_name=Homo+sapiens&files.file_type=bed+narrowPeak&status=released/metadata.tsv"

# Mouse
wget -O metadata_mouse.tsv "https://www.encodeproject.org/metadata/type=Experiment&assay_title=TF+ChIP-seq&replicates.library.biosample.donor.organism.scientific_name=Mus+musculus&files.file_type=bed+narrowPeak&status=released/metadata.tsv"
```

### 2.2 Output-type prioritization

Each ENCODE TF ChIP-seq experiment can produce up to five `Output type`
values per file. Only one should be kept per experiment:

| Output type | Count (dm3 and dm6 combined) | Decision |
|---|---|---|
| `peaks and background as input for IDR` | 2,295 | **excluded** — intermediate IDR input, not a final peak set |
| `optimal IDR thresholded peaks` | 775 | **preferred** (rank 1) |
| `IDR thresholded peaks` | 711 | rank 3 |
| `peaks` | 423 | rank 2 — used when no IDR applies (single-replicate experiments) |
| `conservative IDR thresholded peaks` | 176 | rank 4 |

Default priority order: `optimal IDR thresholded peaks > peaks > IDR
thresholded peaks > conservative IDR thresholded peaks`. Configurable via
`--output-type-priority`.

After filtering to assembly `dm6` and applying this priority, **640
experiments** (1 file each) are the target set — not the 2,986 raw dm6
rows, and not the 4,380 total rows.

### 2.3 Download

```bash
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="File download URL") c=i} NR>1{print $c}' metadata.tsv > urls.txt
wget -c -i urls.txt
```

### 2.4 Integrity verification (resumable, md5-based)

`check_resume_modern.py` re-applies the same assembly + output-type
priority filter as the parser (§2.5), then verifies each expected local
file's size and md5sum against the `metadata.tsv` record, before listing
anything still missing or corrupted:

```bash
python3 "$REPO/scripts/encode/check_resume_modern.py" \
    --metadata metadata.tsv \
    --files-dir . \
    --out-urls urls_remaining.txt
```

**dmel verification result (final run):**

```
[summary] total_metadata_rows=4380 expected_experiments=640 ok=640 missing=0 corrupt=0
[ok] 0 remaining URL(s) written to urls_remaining.txt
```

All 640 required dm6 files confirmed present and byte-for-byte correct
(size + md5 match). No further downloads needed. (2,712 files were
downloaded in total; the remainder are dm3 files and discarded
intermediate output types, safe to remove — see §2.7.)

### 2.5 Parsing into a unified table

`parse_modern_narrowpeak.py` joins the verified narrowPeak files with
`metadata.tsv` (for TF identity, via the `Experiment target` field) into a
single TSV:

```bash
python3 "$REPO/scripts/encode/parse_modern_narrowpeak.py" \
    --metadata metadata.tsv \
    --files-dir . \
    --out modern_dmel_tfbs.tsv
```

Output columns: `chr, start, end, tf, score, signalValue, pValue, qValue,
peak, file_accession, biosample, output_type`.

The original extraction included 3,015,934 peak rows across 613 TFs.
The current parser excludes 3,024 scaffold peaks by default, leaving
3,012,910 rows. Use `--keep-scaffolds` to reproduce the historical counts
in section 3.

### 2.6 TF-name parsing note

`Experiment target` is a plain string of the form `<SYMBOL>-dmelanogaster`
(e.g. `CG3407-dmelanogaster`). Gene symbols with internal hyphens (`Atf-2`,
`Blimp-1`, `B-H1`, `Sry-β`) are handled correctly by `rsplit('-', 1)`,
which only strips the final `-dmelanogaster` suffix. Verified against all
613 distinct target strings; no edge cases found.

### 2.7 Optional cleanup

`cleanup_modern_extra.py` lists files whose accessions appear in the metadata
but fall outside the selected assembly or output types. Review the list before
passing `--delete`. The original analysis retained these files.

---

## 3. Score-field verification

The original analysis covered 3,015,934 peaks across 640 experiments.
The column numbers below refer to the parsed TSV. In the source narrowPeak
files, `score`, `signalValue`, `pValue` and `qValue` occupy columns 5, 7, 8
and 9 respectively [1, 2].

### 3.1 `score` (column 5)

```bash
awk -F'\t' '{print $5}' modern_dmel_tfbs.tsv | sort -n | uniq -c | sort -rn | head -10
```

```
2429922 0
 482153 1000
    679 838
    678 836
    675 834
    671 841
    671 832
    669 831
    666 844
    664 845
```

A zero score occurs in 80.6% of the rows. A further 482,153 peaks
have a score of 1,000. These ties limit the usefulness of `score` for ranking.

### 3.2 `pValue` (column 7)

```bash
awk -F'\t' '{print $7}' modern_dmel_tfbs.tsv | sort -n | uniq -c | sort -rn | head -10
```

```
2429922 -1
 586012 -1.00000
```

Both representations of `-1` indicate a missing p-value [9]. Together
they account for every row in the original extraction.

### 3.3 `qValue` (column 8)

Count distinct q-values per experiment to identify files with a constant value.

```bash
cut -f8,10 modern_dmel_tfbs.tsv | tail -n +2 | sort -u | cut -f2 | sort | uniq -c | awk '{print $1}' | sort -n | uniq -c
```

Of 640 experiments, 179 (28.0%) have a single q-value across all peaks.
The other 461 have between 2 and 9,570 distinct q-values per experiment.
The constant values prevent ranking peaks within those 179 experiments.

### 3.4 `signalValue` (column 6)

Count distinct signal values per experiment using the same method.

```bash
cut -f6,10 modern_dmel_tfbs.tsv | tail -n +2 | sort -u | cut -f2 | sort | uniq -c | awk '{print $1}' | sort -n | uniq -c
```

Every experiment had variation in `signalValue`, with 199 to 13,583
distinct values per experiment. The following check reports the range
across the full table.

```bash
LC_ALL=C awk -F'\t' 'NR==2{min=max=$6+0} NR>1{v=$6+0; if(v<min)min=v; if(v>max)max=v} END{printf "min=%.15g max=%.15g\n", min, max}' modern_dmel_tfbs.tsv
# min=2.0002 max=191862.897929107
```

The values span nearly five orders of magnitude (about 2 to 192,000).
The fly adapter uses a base-10 logarithm, giving scores from about 0.301 to 5.283.

Use `LC_ALL=C` for numeric comparisons in `awk`. A decimal-comma locale
can cause a lexical comparison and give incorrect minimum and maximum values.

### 3.5 Summary

| Field | Observation | Implication for ranking |
|---|---|---|
| `score` | 80.6% of peaks have a zero score | Most peaks tie |
| `pValue` | Every peak has a value of -1 | No p-values available |
| `qValue` | 28.0% of experiments have a constant value | Limited to experiments with variation |
| `signalValue` | Values vary in all 640 experiments | Used for fly edge scores |

---

## 4. How score conventions differ across sources

The ENCODE and UCSC datasets handle missing and rescaled scores differently.
The following examples explain why a numerical score can have different
interpretations across datasets.

**(a) ENCODE DCC score-reassignment convention (affects modERN/dmel).**
Per ENCODE community documentation [9]: when a submitting lab leaves the
narrowPeak `score` field at 0, the ENCODE DCC is expected to post-process
the file and assign a 1–1000 score derived from `signalValue`. The mixed
distribution observed in §3.1 (80.6% raw zero / 16% saturated at 1000 /
a scattered remainder) is consistent with this reassignment having been
applied inconsistently across modERN's multi-year submission history
(2017–2023) — i.e., some files pre-date or were never run through this
step.

UCSC's open-source `bedScore` utility documents an `encode` method that
fits this description: a linear min-max rescaling of `signalValue` to 0-1000,
"used [in] the ENCODE pipeline (hgLoadBed -fillInScore), applied to
signalValue of ENCODE datasets lacking browser scores" [13]. This is
consistent with the DCC behavior in [9], but none of the sources we found
states that it is the procedure applied to the modERN files.

**(b) UCSC mirror zeroing (affects the dm6 ReMap mirror specifically, not
modERN).** Unrelated to (a): the UCSC copy of ReMap 2022 for dm6
(`gbdb/dm6/reMap/reMap2022.bb`, converted with `bigBedToBed`) has
`score = 0` in **every row of the file**, while the equivalent file pulled
directly from ReMap (`remap2022_all_macs2_dm6_v1_0.bed.gz`) has real
continuous MACS2 values. Full-file check:

```bash
# UCSC copy (bigBedToBed output)
awk -F'\t' '{n++; if($5==0) z++; else {nz++; if(min==""||$5<min)min=$5; if($5>max)max=$5}} END{print "rows="n, "score==0="z+0, "score!=0="nz+0, "min_nonzero="min, "max="max}' reMap2022_dm6.bed
# rows=16635327 score==0=16635327 score!=0=0 min_nonzero= max=

# ReMap's own file, for comparison
zcat remap2022_all_macs2_dm6_v1_0.bed.gz | wc -l
# 16634486
```

The UCSC copy therefore carries no binding-strength column at all: all
16,635,327 rows are zero. It keeps coordinates, the
`GSE.TF.biotype:FBgn` name, the summit and, in separate columns, TF,
biotype and gene ID (columns seen in the first 10 rows; the full bigBed
schema was not inspected). The two files are not identical in size: the
UCSC copy has 841 more rows (0.005%), and the reason was not
investigated. Before this check, the claim rested on 10 sampled rows.

Why the value is zero is a hypothesis, not a confirmed fact. ReMap's own
BED output does not conform to the BED/narrowPeak score spec (values can
exceed 1000, a known MACS2 behavior documented upstream [10]), and
UCSC's bigBed conversion may have zeroed the field rather than attempt a
rescale. UCSC has not confirmed this.

**Shared theme, distinct mechanisms:** both failures trace back to the
same structural weakness — the BED/narrowPeak `score` field is
spec-constrained to 0–1000, frequently left unpopulated by data
generators on the understanding that `signalValue` is the authoritative
measurement, and inconsistently reconciled by different downstream
tools/consortia. This is a widely-acknowledged convention in the ChIP-seq
tooling ecosystem, not specific to this project.

**Consequence for the human side:** the `encRegTfbsClustered` score is not
a raw per-experiment value either. UCSC's track description [11, 12] states
that per-peak scores are the input signal multiplied by a normalization
factor (1000 divided by the signal value at one standard deviation from the
mean, with values above 1000 capped at 1000), that peaks were clustered with
`hgBedsToBedExps`, and that "the cluster score is the highest score for any
peak contributing to the cluster". The `bedScore` utility implements the same
normalization as its `reg` method, "used by the hg/regulate suite to score
TFBS peaks (in narrowPeak format) based [on] signalValue" [13], so the
per-peak scores of the human track are derived from `signalValue`. Since everything above roughly mean + 1 SD
is assigned the maximum, saturation at 1000 is a designed outcome. This is
consistent with what we measured in the hg38 file we downloaded (10,565,630
clusters): 1,061,541 clusters (10.0%) at 1000, and all 340 TFs with at least
one cluster at 1000.

```bash
awk -F'\t' '{print $6}' encRegTfbsClustered.txt | sort -n | uniq -c | sort -rn | head -3
awk -F'\t' '{tf[$5]++; if($6==1000) top[$5]++} END{n=0;m=0; for(t in tf){n++; if(t in top) m++}; print m" of "n" TFs have at least one peak at 1000"}' encRegTfbsClustered.txt
```

The description does not say whether the mean and standard deviation are
computed per experiment or across all peaks. The cluster score is therefore a
different statistical quantity (cluster maximum of a capped, rescaled proxy)
than the per-experiment `signalValue` now used for dmel, and the two are not
directly comparable.

---

## 5. Recommendation

Use `signalValue` for the Drosophila graph. It varies within each of the 640
experiments and preserves the original peak measurements before aggregation.
The human graph currently uses the UCSC cluster score.

A cross-species analysis would require extracting comparable fields from
human and mouse narrowPeak files (section 2.1) and checking the assembly,
chromosome naming and score distributions for each species. The parser
currently filters to Drosophila sequence names by default.

**Scale warning:** the human ENCODE TF ChIP-seq collection is
substantially larger than modERN's 640 dmel experiments (thousands of
experiments, hundreds of TFs, many cell types). Run
`check_resume_modern.py`'s metadata-counting step first to size the
download before triggering it in bulk.

---

## 6. Open design questions

- **qValue fallback logic:** should a pipeline attempt to use `qValue`
  when available (72% of experiments) and fall back to `signalValue` only
  for the degenerate 28%, or should `signalValue` be used universally for
  simplicity/consistency? Current recommendation is the latter, but this
  is a judgment call, not a settled fact.
- **Output-type priority order:** the default
  (`optimal IDR thresholded peaks > peaks > IDR thresholded peaks >
  conservative IDR thresholded peaks`) follows ENCODE convention but is
  configurable (`--output-type-priority`); switching to `conservative`
  would yield a smaller, stricter peak set.
- **Multiple experiments per TF:** The graph keeps the strongest signal for
  identical gene and interval pairs. Combining partially overlapping intervals
  or representing experiment-specific conditions would require a separate policy.
- **Heterodimer/multi-target motifs** (relevant to the adjacent
  JASPAR/MotifDiff motif-effect thread, not scored here): whether a motif
  should be kept for dmel when only one of two protein partners maps to a
  *D. melanogaster* UniProt accession, or both must. See the separate
  `get_dmel_jaspar_v2.py` `--require-all` flag.
- **Scale of the modERN narrowPeak scores:** the normalization in UCSC's
  description [11] applies to the per-peak scores of the clustered human
  track. We found no documentation of how, or whether, the same procedure
  produced the `score` values in the modERN narrowPeak files; the ENCODE DCC
  reassignment [9] is described only as scores 1-1000 "based on signal
  value".
- **Per-experiment or global normalization in the human track:** `bedScore`
  computes the mean and standard deviation separately for each input file by
  default, and across all input files only with its `-uniform` option [13].
  The track description does not say which was used, so we do not know
  whether a score of 1000 means the same signal level in different
  experiments. This does not affect the `signalValue`-based recommendation
  above.

---

## 7. Scripts referenced

- [Check downloads](../scripts/encode/check_resume_modern.py) verifies file sizes and MD5 checksums.
- [Parse narrowPeak files](../scripts/encode/parse_modern_narrowpeak.py) joins peaks with ENCODE metadata.
- [Inspect excluded downloads](../scripts/encode/cleanup_modern_extra.py) lists files eligible for optional cleanup.
- [Summarize signals](../scripts/tfbs/signal_value_stats.py) reports quantiles and per-file variation.

For the JASPAR motif set and the original UniProt filtering comparison, see
section 2 of the [runbook](tfbs_motif_dif_jaspar_REPRODUCIBILITY.md) [7, 8].

---

## References

1. UCSC Genome Browser FAQ — File Formats, narrowPeak specification (BED
   score field constrained to 0–1000).
   https://genome.ucsc.edu/FAQ/FAQformat.html#format12
2. UCSC Genome Browser — bigNarrowPeak Track Format (this page was not
   opened; the same format is described in the bigNarrowPeak section of [1]).
   https://genome.ucsc.edu/goldenpath/help/bigNarrowPeak.html
3. ENCODE Portal news — "modern ChIP-seq production in Drosophila"
   (modERN project announcement, 2017-01-11).
   https://www.encodeproject.org/2017-01-11-modern-drosophila-chipseq/
4. UCSC Genome Browser — `dm6` `trackDb.txt` (ReMap 2022 / JASPAR track
   descriptions and methods summary for *D. melanogaster*).
   https://hgdownload.soe.ucsc.edu/gbdb/dm6/trackDb.txt
5. Hammal F, de Langen P, Bergon A, Lopez F, Ballester B. ReMap 2022: a
   database of Human, Mouse, Drosophila and Arabidopsis regulatory
   regions from an integrative analysis of DNA-binding sequencing
   experiments. *Nucleic Acids Res.* 2022;50(D1):D316–D325.
   PMID: 34751401. https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728178/
6. ReMap downloads page. https://remap.univ-amu.fr/download_page
7. JASPAR downloads page (CORE collection, redundant/non-redundant ×
   jaspar/meme/transfac formats, by taxonomic group).
   https://jaspar.elixir.no/downloads/
8. UniProt REST API — proteome accession stream endpoint (used to fetch
   the *D. melanogaster* reference proteome, UP000000803).
   https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000000803&format=list
9. Biostars — "NarrowPeak format of ChIP-seq" (community confirmation
   that the ENCODE DCC assigns 1–1000 scores from signalValue when
   submitters leave the score field at 0).
   https://www.biostars.org/p/102710/
10. MACS GitHub repository (macs3-project/MACS) — Issue #123, "narrowPeak
    score (5th) column value above 1000". Only the issue title was checked,
    not the discussion.
    https://github.com/macs3-project/MACS/issues/123
11. UCSC Genome Browser track description, "ENCODE 3 TF ChIP-seq Clusters"
    (hg38 `encRegTfbsClustered`; source file in the UCSC `kent` repository).
    Methods: per-peak score normalization, cap at 1000, and cluster score =
    highest peak score; 1,256 experiments, 340 TFs, 129 cell types in hg38.
    https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/makeDb/trackDb/human/encRegTfbsClustered.html
12. UCSC Genome Browser track description for the earlier hg19 release,
    `wgEncodeRegTfbsClusteredV3` (`kent` repository): same Methods text,
    plus the `factorSource` table format (BED5 + expCount, expNums,
    expScores).
    https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/makeDb/trackDb/human/hg19/wgEncodeRegTfbsClusteredV3.html
13. UCSC `kent` repository — `bedScore` utility, source code (`encode`, `reg`,
    `std2` and `asinh` scoring methods, and the `-uniform` option).
    https://github.com/ucscGenomeBrowser/kent/blob/master/src/utils/bedScore/bedScore.c
