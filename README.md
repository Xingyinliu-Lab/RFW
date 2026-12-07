# RFW v2 (GTDB R232 / eggNOG v7)

**RFW v2** is a reference-based engine for inferring **Function-Specific Sub-Community Abundance (FSCA)** from whole-metagenome sequencing (WMS) taxonomic profiles:

$$A(f) = \sum_{i \in \text{species}} p_i \cdot \mathbb{I}(f \in G_i) + \sum_{j \in \text{higher}} p_j \cdot \text{prev}_j(f) \in [0, 1]$$

For every evaluable sample, each output value lies strictly in `[0, 1]` (unevaluable samples—such as zero mapped abundance in `mapped` mode or zero raw total—are emitted as `NaN`) and directly represents **the relative abundance of microbes in the community capable of encoding a given function (EC / KO / COG)**, with an optional EC-coverage-based MetaCyc pathway approximation (`--enable_pathway`). RFW v2 focuses exclusively on pure FSCA (the gene copy-number `FA` mode and legacy `DFSCA_BC.py` have been removed).

---

## 1. Installation

```bash
conda create -n rfw_v2 python=3.10
conda activate rfw_v2
pip install -r requirements.txt
```

Core dependencies: `numpy`, `pandas`, `scipy` (for sparse matrix acceleration; optional `pyarrow` for `--contri_format parquet`). `taxoniq` is no longer required.

---

## 2. Reference Database Preparation

The RFW v2 compact release database directory (`--db_place`, **`3.10 GB` total**) contains four SQLite files:
1. `taxonomyInfoDB.db` (`1.13 GB`, includes bridges + `higher_rank_pathway`)
2. `fundb-EC.db` (`414 MB`)
3. `fundb-KO.db` (`846 MB`)
4. `fundb-COG.db` (`748 MB`)

- **RFW v2 (GTDB R232 / eggNOG v7) Database**: Download `RFW_v2_GTDB_R232_eggNOG_v7_db.tar.gz` (1.62 GB compressed; 3.10 GB uncompressed) and `SHA256SUMS.txt` from [Figshare (doi:10.6084/m9.figshare.35239384)](https://doi.org/10.6084/m9.figshare.35239384), then verify and extract:
  ```bash
  sha256sum -c SHA256SUMS.txt
  tar -xzf RFW_v2_GTDB_R232_eggNOG_v7_db.tar.gz
  ```
- *(Legacy RFW v1 code is archived under [`archive_v1/`](archive_v1/), and the legacy v1 database remains archived at [Figshare (doi:10.6084/m9.figshare.24541876)](https://doi.org/10.6084/m9.figshare.24541876).)*

### Database Construction & Quality Control Summary
For full SQLite schemas, BLOB unpacking snippets, and false-positive filtering details, see **[DATABASE_DESIGN.md](DATABASE_DESIGN.md)**. Key highlights:
- **Reference Genomes**: All **199,923** prokaryotic representative species in **GTDB R232** (**189,801** Bacteria + **10,122** Archaea; strict 1:1 species-to-representative mapping).
- **eggNOG v7 + Four False-Positive Gates**: `evalue <= 1e-5` & `score >= 60.0`; per-protein cap `max_ec_per_protein = 3` and `max_ko_per_protein = 3` (with `co_annotation_pairs` tracking 2–3 function proteins); strict 4-digit EC / `K\d{5}` / `(ar)?COG\d{4,}` validation; raw eggNOG `KEGG_Pathway` strictly excluded.
- **Higher-Rank Percentage Inference (`higher_rank_fun_blob`)**: Continuous species prevalence (`prevalence >= 0.1`) inferred bottom-up across **47,443** nodes (**37,503** genera, **6,747** families, **2,351** orders, **645** classes, **197** phyla).
- **Compact Self-Contained Format**: `zlib`-compressed `uint16` species/higher-rank blobs (`2.58 GB` vs `109.1 GB` raw master DB, 10–30x faster lookup), self-contained with `fun_dict`, `genome_dict`, `co_annotation_pairs`, and domain-aware `fun_qc_meta` (`housekeeping_core`).
- **Official Function Descriptions**: 56,153 entries from KEGG EC/KO, NCBI COG 2024, and NCBI arCOG (>99.98% coverage).

---

## 3. Modular Architecture & Supported Taxonomy Identifiers

Taxonomy mapping is decoupled from `RFW.py` into standalone, importable bridge modules:
- `RFW.py`: Core FSCA inference engine (sparse matrix computation, weighted contributions, anti-inflation MetaCyc pathway abundance).
- `taxonomy_bridge.py`: Standalone bridge for `NCBI_ID` and exact `R232_ID` (also runnable directly via CLI).
- `gtdb_version_bridge.py`: Standalone cross-version bridge for legacy GTDB releases `R207_ID` / `R220_ID` / `R226_ID` → `R232` (also runnable directly via CLI).

| `--taxonomy_id_type` | Recommended Upstream Tools | Mapping Strategy |
| :--- | :--- | :--- |
| **`NCBI_ID`** | Kraken2 / Bracken / Centrifuge (NCBI taxonomy) | Frozen **NCBI → GTDB R232 assembly-intersection majority bridge** (`CURRENT_NCBI 2026-09-29`), with automatic `merged.dmp` redirects and exact `nodes.dmp` ancestor fallback for `NO_INTERSECTION` TaxIDs. Zero string guessing. |
| **`R232_ID`** (alias `GTDB_ANNO`) | GTDB-Tk R232, Sylph, Kraken2-GTDB-R232 | Exact lookup against `r232_id_index` (full R232 lineage, `s__`, `g__`, `gtdb_accession`, `refseq_id`, `node_id`, or `pas_node_id`). |
| **`R207_ID` / `R220_ID` / `R226_ID`** | MetaPhlAn 4 (`sgb_to_gtdb_profile.py`) or historical GTDB cohorts | Explicit strict-majority crosswalk to GTDB R232 via `gtdb_version_bridge.py` (417,099 precomputed entries). |

> **Note for Kraken2 / Bracken users (`NCBI_ID`)**:
> RFW v2 directly supports Kraken2 / Bracken (and Centrifuge) abundance tables indexed by **NCBI TaxID** (`--taxonomy_id_type NCBI_ID`). No pre-conversion is needed: `taxonomy_bridge.py` automatically maps NCBI TaxIDs to GTDB R232 via the frozen assembly-intersection majority bridge (handling `merged.dmp` redirects and `nodes.dmp` ancestor fallback for higher-rank/unmapped TaxIDs). Use Bracken species-level outputs (or mutually exclusive leaf-level counts) rather than cumulative Kraken2 clade-summed counts.

> **Note for MetaPhlAn 4 users (`sgb_to_gtdb_profile.py`)**:
> RFW v2 supports MetaPhlAn 4 profiles via MetaPhlAn's built-in `sgb_to_gtdb_profile.py` utility:
> ```bash
> sgb_to_gtdb_profile.py -i metaphlan_profile.tsv -d <mpa_db_index> -o gtdb_profile.tsv
> ```
> Because `sgb_to_gtdb_profile.py` outputs cumulative abundances across all ranks (`d__` through `s__`), filter the converted table to **species-level (`s__`) rows** (mutually exclusive abundances) and pass the corresponding GTDB release flag to `RFW.py` (e.g., `--taxonomy_id_type R207_ID` for `mpa_vOct22`, `R220_ID` for `mpa_vJun23`, or `R226_ID` / `R232_ID` for newer releases). RFW v2 will automatically bridge legacy GTDB releases to GTDB R232.

---

## 4. Input Contract & Templates (`demo_data/`)

> **Important Input Contract — Exclusive (Non-Overlapping) Abundances Required**:
> RFW v2 expects mutually exclusive taxon abundances (e.g., leaf-level species counts, or exclusive-mass profiles where parent genus abundance does **not** include already-listed child species). Do **not** mix cumulative parent abundances (e.g., `g__Bacteroides = 30%`) with descendant species abundances (`s__Bacteroides uniformis = 20%`) in the same table, as doing so double-counts community mass. `RFW.py` emits a `[WARNING]` when potential overlap between mapped higher-rank taxa and mapped species is detected.

> **`--normalize_mode mapped` vs `total`**:
> - `mapped` (default): $F_{\text{mapped}}(f) = \frac{\sum_{i \in M} a_i w_{if}}{\sum_{i \in M} a_i}$ — functional-encoding fraction **within the mapped community**.
> - `total`: $F_{\text{total}}(f) = \frac{\sum_{i \in M} a_i w_{if}}{\sum_{i \in U} a_i}$ — conservative functional-encoding fraction **relative to the raw total input abundance** (computed *before* dropping `-1` / empty unclassified rows). Both denominators and per-sample mapped fractions are reported in `sample_mapping_qc.csv`.

RFW v2 retains the familiar two-CSV input format from v1 (comma-delimited; raw read counts or relative abundances are both accepted). Three ready-to-run templates are provided under `demo_data/`:

### 4.1 Column Metadata (`col_info_*.csv`)
| col | type | note | group |
| :--- | :--- | :--- | :--- |
| `taxonomy_id` | `NCBI_ID` (or `R232_ID` / `R207_ID` / `R220_ID` / `R226_ID` / `GTDB_ANNO`) | | |
| `S1` | `sample` | | `Control` |
| `S2` | `sample` | | `Control` |
| `S3` | `sample` | | `Treat` |
| `S4` | `sample` | | `Treat` |

### 4.2 Abundance Table (`demo_*_abundance.csv`)
- **NCBI TaxID**: `demo_data/demo_ncbi_abundance.csv` + `demo_data/col_info_ncbi.csv`
- **GTDB R232**: `demo_data/demo_r232_abundance.csv` + `demo_data/col_info_r232.csv`
- **Legacy GTDB (R220)**: `demo_data/demo_r220_abundance.csv` + `demo_data/col_info_r220.csv`

---

## 5. Usage

```bash
# Mode A: NCBI TaxID input (e.g., Kraken2 / Bracken)
python3 RFW.py \
  --col_info_name demo_data/col_info_ncbi.csv \
  --abu_df_name demo_data/demo_ncbi_abundance.csv \
  --output_dir ./rfw_out_ncbi \
  --anno_type EC \
  --db_place /path/to/rfw_db \
  --taxonomy_id_type NCBI_ID

# Mode B: GTDB R232 identifier input
python3 RFW.py \
  --col_info_name demo_data/col_info_r232.csv \
  --abu_df_name demo_data/demo_r232_abundance.csv \
  --output_dir ./rfw_out_r232 \
  --anno_type EC \
  --db_place /path/to/rfw_db \
  --taxonomy_id_type R232_ID

# Mode C: Historical GTDB release (R207 / R220 / R226 -> R232)
python3 RFW.py \
  --col_info_name demo_data/col_info_r220.csv \
  --abu_df_name demo_data/demo_r220_abundance.csv \
  --output_dir ./rfw_out_r220 \
  --anno_type EC \
  --db_place /path/to/rfw_db \
  --taxonomy_id_type R220_ID
```

### Key Arguments
| Argument | Default | Description |
| :--- | :--- | :--- |
| `--anno_type` | `EC` | Functional annotation type: `EC`, `KO`, or `COG` |
| `--taxonomy_id_type` | *(required)* | `NCBI_ID`, `R232_ID` (alias `GTDB_ANNO`), `R207_ID`, `R220_ID`, or `R226_ID` |
| `--min_fallback_rank_code` | `5` | Lowest rank allowed for consensus fallback (`6`=species only, `5`=genus [default], `4`=family, `3`=order, `2`=class, `1`=phylum) |
| `--strict_species_only` | `False` | Shorthand for `--min_fallback_rank_code 6` |
| `--normalize_mode` | `mapped` | `mapped` (normalize by mapped taxon sum) or `total` (normalize by true raw total abundance) |
| `--fillna_zero` | `False` | Treat missing/empty abundance values as `0` (by default missing/negative/non-finite abundances raise an error) |
| `--exclude_housekeeping` | `False` | Exclude `housekeeping_core` functions (`>95%` prevalence in HQ genomes) from FSCA output (never alters pathway evaluation) |
| `--min_completeness` | `0.0` | Filter species representatives below this CheckM2 completeness threshold |
| `--enable_pathway` | `False` | Enable optional MetaCyc EC-coverage pathway approximation (`EC` mode only; off by default) |
| `--pathway_abu_mode` | `strict_taxon` | Optional pathway approximation mode: `strict_taxon` (species with EC coverage `>= min_pathway_coverage` + precomputed species-derived higher-rank prevalence), `bottleneck_ec` (25th percentile across pathway ECs), or `legacy_union` |
| `--min_pathway_coverage` | `0.75` | Minimum EC coverage ratio for optional MetaCyc pathway approximation (when higher-rank inputs are present in `strict_taxon` mode, only the precomputed threshold `0.75` is supported) |
| `--contri_format` | `tsv` | Taxon contribution output: `tsv` (per-function files), `parquet` (single compressed sparse table of non-zero contributions for evaluable samples), or `none` |
| `--overwrite` | `False` | Allow writing into an existing non-empty output directory (clears all stale RFW-generated artifacts first without touching unrelated files) |

---

## 6. Standalone Taxonomy Bridge Usage

Both taxonomy bridge modules are self-contained inside `taxonomyInfoDB.db` (zero external `.tsv.gz`, `.dmp`, or `taxoniq` files required) and can be run independently from `RFW.py` to translate or audit taxon IDs before downstream analysis.

### 6.1 NCBI TaxID → GTDB R232 Bridge (`taxonomy_bridge.py`)
Maps NCBI TaxIDs (e.g., from Kraken2 / Bracken / Centrifuge) to GTDB R232 using the frozen assembly-intersection majority bridge (`CURRENT_NCBI 2026-09-29`):
- **Historical TaxIDs**: Automatically resolved via `merged.dmp` (`raw_status = MERGED_TO_*`).
- **Direct hits (`MAPPED`)**: Mapped to the majority-supported GTDB R232 node (`target_node_id`, `projection_support`).
- **Zero-intersection nodes (`NO_INTERSECTION`)**: Automatically walks up `CURRENT_NCBI nodes.dmp` to the nearest `MAPPED` ancestor (`mapping_status = ANCESTOR_FALLBACK`, recording `fallback_hops` and `fallback_ancestor_taxid`)—never guesses by string similarity.
- **Resolution handling**: Species-level hits (`target_rank_code = 6`) map directly to `rep_refseq_id`; genus or higher-rank hits (`target_rank_code <= 5`) are accepted down to `--min_fallback_rank_code` (default `5` = genus) or reported as `HIGHER_RANK_ONLY` in `--unmapped_output`.

```bash
# Standalone NCBI TaxID -> GTDB R232 mapping
python3 taxonomy_bridge.py \
  --db_place /path/to/rfw_db \
  --taxonomy_id_type NCBI_ID \
  --input ncbi_taxids.txt \
  --output ncbi_to_r232_mapped.csv \
  --unmapped_output ncbi_to_r232_unmapped.csv \
  --min_fallback_rank_code 5

# Standalone exact GTDB R232 identifier lookup
python3 taxonomy_bridge.py \
  --db_place /path/to/rfw_db \
  --taxonomy_id_type R232_ID \
  --input r232_ids.txt \
  --output r232_mapped.csv \
  --unmapped_output r232_unmapped.csv
```

*(Pass `--has_header` if your input file has a header line; comma- and tab-delimited tables are accepted and the first column is read.)*

### 6.2 GTDB Cross-Version Bridge (`gtdb_version_bridge.py`, R207 / R220 / R226 → R232)
Maps historical GTDB taxonomy labels (e.g., MetaPhlAn 4 `sgb_to_gtdb_profile.py` outputs or legacy GTDB-Tk R207/R220/R226 cohorts, covering both Bacteria and Archaea) to GTDB R232 via frozen strict-majority crosswalks:
- **Input flexibility**: Accepts either full semicolon-delimited GTDB lineages (`d__Bacteria;...;s__Blautia_A wexlerae`) or single rank tokens (`s__Blautia_A wexlerae`, `g__Bacteroides`); empty trailing placeholders (e.g., `s__`) are skipped automatically to match the deepest valid rank token.
- **Strict majority protection**: Ambiguous splits without a strict majority are marked `NO_STRICT_MAJORITY` and placed in `--unmapped_output` instead of guessing.
- **Provenance columns**: Output includes `source_release`, `source_taxon`, `selection_type`, `projection_support`, `fallback_hops` (`resolution_loss`), `gtdb_taxon`, `gtdb_lineage`, and `refseq_id`.

```bash
# Standalone GTDB R220 -> R232 mapping (supports --source_release 207 | 220 | 226)
python3 gtdb_version_bridge.py \
  --db_place /path/to/rfw_db \
  --source_release 220 \
  --input r220_taxa.txt \
  --output r220_to_r232_mapped.csv \
  --unmapped_output r220_to_r232_unmapped.csv \
  --min_fallback_rank_code 5
```

When running `RFW.py` directly, you do **not** need to invoke the bridge scripts manually—simply pass `--taxonomy_id_type NCBI_ID`, `R232_ID`, `R207_ID`, `R220_ID`, or `R226_ID` and `RFW.py` calls the corresponding bridge module automatically.

---

## 7. Output Files

- `mapping_taxa_df.csv`: Mapped taxa with full provenance (`mapping_status`, `mapping_resolution`, `fallback_hops`, `projection_support`, `checkm2_completeness`, `ec_annotated_protein_frac`).
- `no_mapping_taxa_df.csv`: Unmapped taxa with explicit reason (`NOT_IN_BRIDGE`, `NOT_IN_R232_INDEX`, `HIGHER_RANK_ONLY`, etc.).
- `sample_mapping_qc.csv`: Per-sample raw total abundance, mapped abundance, mapped fraction, `evaluable` flag (`1`/`0`), and `qc_status` (`OK` / `ZERO_MAPPED_ABUNDANCE` / `ZERO_RAW_TOTAL`). Unevaluable samples (e.g., zero mapped mass in `mapped` mode or zero raw total) are emitted as `NaN` rather than `0`.
- `rel_abu.csv`: Normalized taxon relative abundance matrix.
- `fun_abu_df_<ANNO>_FSCA.csv`: Function-specific sub-community abundance matrix in `[0, 1]`. *Note: The set of output function columns is determined by the non-zero mapped reference taxa present in the input table; different cohorts may therefore yield different column subsets.*
- `fun_desc.csv`: Function IDs and official descriptions.
- `taxon_contri/` or `taxon_contri_<ANNO>_FSCA.parquet`: Weighted per-taxon contribution to each function (for evaluable samples, row sums equal `fun_abu_df`; Parquet stores only non-zero entries of evaluable samples).
- `pathway_coverage.csv` / `pathway_abu.csv` *(optional; only when `--anno_type EC --enable_pathway` is passed)*: Dataset-level MetaCyc reference EC coverage and optional EC-coverage pathway approximation (`coverage >= 0.75`, not a full reaction-network/MinPath reconstruction).

---

## 8. Upgrade Philosophy, Removed Features & Changelog (v1 → v2)

### Design Philosophy
RFW v2 intentionally narrows its scope to do one thing cleanly and rigorously: **serve as a unified, deterministic prokaryotic taxonomy-and-function reference system (GTDB R232 + eggNOG v7) and pure FSCA ($F = AZ$) inference engine**, rather than an all-in-one microbiome statistical suite.

### Features Removed from v1 (and Why)
- **Gene Copy-Number Mode (`FA`)**: Removed because copy numbers are heavily confounded by paralog expansion and gene-family size, blurring biological units. RFW v2 focuses exclusively on **pure FSCA**, whose value strictly represents the relative abundance of microbes encoding each function.
- **Legacy `DFSCA_BC.py`**: Decoupled and archived under [`archive_v1/`](archive_v1/) to keep RFW v2 focused purely on reference-based functional inference (generating clean FSCA matrices), leaving downstream differential abundance or statistical modeling to the user's preferred analysis workflow.
- **Legacy `get_fun_contri.py` & `get_taxon_fun.py`**: Discontinued in v2 (archived under [`archive_v1/`](archive_v1/)). Per-taxon weighted functional contributions are already exported directly by `RFW.py` (`taxon_contri.csv` / `.parquet`), and direct SQLite / BLOB lookup snippets for querying any taxon's functions are provided in [DATABASE_DESIGN.md](DATABASE_DESIGN.md).
- **`taxoniq` & Heuristic String Taxonomy Matching**: Replaced by deterministic, frozen assembly-intersection majority bridges (`taxonomy_bridge.py` and `gtdb_version_bridge.py`).
- **Raw eggNOG `KEGG_Pathway` Assignments**: Excluded during database construction to eliminate single-enzyme pathway inflation.

### Note on Pathway Analysis (`--enable_pathway`)
While RFW v2 provides an improved, optional MetaCyc EC-coverage pathway approximation (`--anno_type EC --enable_pathway`, off by default), **simple EC-coverage thresholding (`>= 0.75`) still has inherent limitations**: it does not model alternative reactions, branched pathways, or essential vs. optional steps, and is not a substitute for full metabolic network reconstruction. Users who need rigorous pathway-level interpretation are encouraged to take the high-confidence **EC / KO / COG** features (or differentially abundant functions) produced by RFW v2 and run dedicated pathway enrichment or reconstruction tools (such as **clusterProfiler**, **KEGG Mapper**, **MinPath**, or **GSEA**).

### Key Upgrades Summary
- **Reference Database**: Expanded from 66,811 (v1) to **199,923** GTDB R232 representative species (189,801 Bacteria + 10,122 Archaea), re-annotated with **eggNOG v7** (`evalue <= 1e-5 & score >= 60`, `max_ec/ko_per_protein = 3`, same-protein `co_annotation_pairs`, CheckM2 QC, domain-aware `housekeeping_core`, 56,153 refreshed official descriptions), and compressed into a self-contained **3.10 GB** SQLite release with bottom-up higher-rank prevalence (`g__`→`p__`).
- **Modular Bridges**: Standalone `taxonomy_bridge.py` (`NCBI → R232` with `nodes.dmp` ancestor fallback + `R232_ID`) and `gtdb_version_bridge.py` (`R207/R220/R226 → R232`).
- **Consistency & Performance**: Added `sample_mapping_qc.csv` (explicit `NaN` for unevaluable samples), `--normalize_mode mapped|total`, weighted `taxon_contri`, batched SQLite queries, `scipy.sparse.csr_matrix` acceleration, and optional Parquet contribution export.

---

## 9. Citation

If you use RFW (including RFW v2) in your research, please cite the original *Cell Reports Methods* publication:

> Mi, K., Xu, R., & Liu, X. (2024). RFW captures species-level metagenomic functions by integrating genome annotation information. *Cell Reports Methods*, 100932. https://doi.org/10.1016/j.crmeth.2024.100932
