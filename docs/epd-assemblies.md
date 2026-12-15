# EPD Releases and Supported Genome Assemblies

## Overview

The Eukaryotic Promoter Database (EPD) provides promoter annotations (`promoter` nodes and `promoter_gene` edges) across five supported species through [`EPDAdapter`](../biocypher_metta/adapters/epd_adapter.py).

## Supported Species, Taxon IDs, and Genome Assemblies

The canonical mapping is defined in `SUPPORTED_ASSEMBLY` in [`biocypher_metta/adapters/epd_adapter.py`](../biocypher_metta/adapters/epd_adapter.py) and `ALLOWED_ASSEMBLIES` in [`biocypher_metta/adapters/helpers.py`](../biocypher_metta/adapters/helpers.py):

| Species | Code | Taxon ID | Genome Assembly | `COORDINATES['source_assembly']` | Source URL (`current/` BED) |
|---|---|---:|---|---|---|
| *Homo sapiens* | `hsa` | `9606` | `GRCh38` | `hg38` | `https://epd.expasy.org/ftp/epdnew/H_sapiens/current/Hs_EPDnew.bed` |
| *Drosophila melanogaster* | `dmel` | `7227` | `dm6` | `dm6` | `https://epd.expasy.org/ftp/epdnew/D_melanogaster/current/Dm_EPDnew.bed` |
| *Caenorhabditis elegans* | `cel` | `6239` | `ce6` | `ce6` | `https://epd.expasy.org/ftp/epdnew/C_elegans/current/Ce_EPDnew.bed` |
| *Mus musculus* | `mmu` | `10090` | `mm10` | `mm10` | `https://epd.expasy.org/ftp/epdnew/M_musculus/current/Mm_EPDnew.bed` |
| *Rattus norvegicus* | `rno` | `10116` | `rn6` | `rn6` | `https://epd.expasy.org/ftp/epdnew/R_norvegicus/current/Rn_EPDnew.bed` |

> **Assembly note:** As noted in `EPDAdapter.COORDINATES`, EPDnew assemblies come from the `DR UCSC` lines of the EPDnew `.dat` files. For `cel` (`ce6`), `mmu` (`mm10`), and `rno` (`rn6`), these differ from the Ensembl GTF assemblies used by gene/transcript adapters for those species.

## EPD Releases and Versioning

- **Adapter release metadata:** `EPDAdapter` sets `self.source = 'EPD'`, `self.version = '006'`, and resolves `self.source_url` per `taxon_id` from `_SOURCE_URLS` (e.g., `https://epd.expasy.org/ftp/epdnew/H_sapiens/`).
- **Data source configuration:** Each species' `config/<species>/<species>_data_source_config.yaml` fetches the EPDnew BED file from the species' `current/` URL with `compress: gzip` (stored locally as `epd/<Prefix>_EPDnew.bed.gz`, e.g., `epd/Hs_EPDnew.bed.gz`).
- **Version tracking:** Because the EPD `data_source_config.yaml` entries point to `current/` without an explicit `version:` block, the downloader falls back to `http_head` change detection (see [dataset-versioning.md](knowledge-graph/dataset-versioning.md)).

## Assembly Validation and Identifier Generation

`EPDAdapter` enforces taxon ID and genome assembly validation at initialization:

1. **Taxon check:** `taxon_id` must be a key in `SUPPORTED_ASSEMBLY` (`6239`, `7227`, `9606`, `10090`, `10116`); otherwise a `ValueError` is raised.
2. **Required assembly for non-human species:** For `dmel`, `cel`, `mmu`, and `rno`, `assembly` is required (`assembly=None` raises `ValueError`) and must exactly match `SUPPORTED_ASSEMBLY[taxon_id]`.
3. **Human default:** For `hsa` (`9606`), `assembly=None` defaults to `'GRCh38'` for backward compatibility; if provided, it must be `'GRCh38'`.
4. **Identifier format:** Promoter IDs are generated via `build_regulatory_region_id(chr, coord_start, coord_end, self.assembly)` (decorated with `@assembly_check` against `ALLOWED_ASSEMBLIES`), producing `EPD:<chr>_<start>_<end>_<assembly>` using 1-based closed coordinates (`start + 1`, `end` from the 0-based half-open BED input; see [genomic-coordinates.md](knowledge-graph/genomic-coordinates.md)).

### Verification

- Assembly unit tests: `pytest test/test_epd_assembly.py`
- Config and ID-builder checks across species: `python scripts/checks/check_assembly_by_species.py`