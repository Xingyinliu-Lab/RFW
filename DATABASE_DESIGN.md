# RFW v2 Reference Database Design (GTDB R232 / eggNOG v7)

This document specifies the construction pipeline, false-positive filtering rules, taxonomy bridge tables, and SQLite schemas for the **RFW v2** reference databases (`2.58 GB` total across 4 files).

---

## 1. Scope & Release Statistics

- **Reference Taxonomy**: **GTDB R232.0** (Bacteria + Archaea)
  - **199,923** representative prokaryotic species (**189,801** Bacteria + **10,122** Archaea; strict 1:1 species-to-representative mapping).
  - **47,443** higher-rank taxonomic nodes inferred bottom-up across 5 ranks: **37,503** genera (`g__`), **6,747** families (`f__`), **2,351** orders (`o__`), **645** classes (`c__`), and **197** phyla (`p__`).
- **Functional Annotation Engine**: **eggNOG-mapper v3.0.0-beta6** (eggNOG v7 database, DIAMOND v2.2.9) with canonical parameters:
  `--dmnd_block_size 8 --dmnd_index_chunks 1 --dmnd_sensmode sensitive --dmnd_iterate yes --evalue 0.001 --annot_evalue 0.001 --tax_scope auto --donor_pool closest --target_orthologs all --pfam_realign none --report_dropped`.

| File (`rfw_db_release/`) | Size | Distinct Functions | Species-Level Pairs | Higher-Rank Pairs (`g__`→`p__`) | Same-Protein Co-Annotation Pairs | Official Name Coverage |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| `taxonomyInfoDB.db` | **1.13 GB** | — | — | 10,583,703 pathway pairs | — | 56,153 entries |
| `fundb-EC.db` | **414 MB** | 4,782 | 136,298,878 | 33,962,472 | 11,017 | 99.98% |
| `fundb-KO.db` | **846 MB** | 19,415 | 262,082,980 | 67,019,026 | 28,334 | 99.99% |
| `fundb-COG.db` | **748 MB** | 4,864 | 237,439,812 | 59,477,659 | 0 | 100.00% |
| **Total** | **3.10 GB** | — | **635,821,670** | **160,459,157** | **39,351** | — |

---

## 2. False-Positive Filtering & Quality Control Pipeline

Raw eggNOG v7 `.emapper.annotations` outputs (~618M proteins across 200 bacterial + 10 archaeal shards) are filtered through four deterministic gates before database ingestion:

1. **Weak-Hit Gate (P1)**:
   - Hard requirement: `evalue <= 1e-5` **AND** `score >= 60.0`.
   - Removes ~2.55% of marginal EC hits (~4.3% of all annotated proteins) that would otherwise cause false `0 → 1` species-level presence flips.
2. **Strict Identifier Validation & Pathway Exclusion (P0)**:
   - **EC**: strips `ec:` prefix and requires canonical 4-digit EC (`^\d+\.\d+\.\d+\.\d+$`).
   - **KO**: strips optional `ko:` prefix and requires `^K\d{5}$`.
   - **COG / arCOG**: requires `^((?:ar)?COG\d{4,})$` (automatically excludes single-letter functional categories while supporting archaeal `arCOG` entries).
   - **Raw `KEGG_Pathway` column is never ingested** to eliminate single-enzyme pathway inflation.
3. **Promiscuous Multi-Annotation Cap (P0)**:
   - `max_ec_per_protein = 3` and `max_ko_per_protein = 3` (evaluated **independently per database**).
   - Retains canonical single-, bi-, and tri-functional enzymes (`n = 1–3`) while removing promiscuous superfamily spillover (`n >= 4`). Proteins exceeding the cap for a given database have that database's annotations excluded.
   - For retained multi-function proteins (`2 <= n <= 3`), every unordered pair `(e_id_1, e_id_2)` within the same genome and same protein sequence is tallied into `co_annotation_pairs` with both `protein_count` and unique `co_genome_count` (supporting downstream `Same-Protein Co-Annotation` filtering).
4. **Domain-Aware Housekeeping & Genome QC Metadata (P1/P2)**:
   - `genome_qc_meta` records CheckM2 `completeness` / `contamination` and per-database annotated protein fractions (`*_annotated_protein_frac`) for all 199,923 representative species.
   - `fun_qc_meta` computes function prevalence separately among high-quality (`CheckM2 completeness >= 95%`) Bacteria (`n = 91,902`) and Archaea (`n = 2,821`), flagging functions with `> 95%` prevalence in either domain as `housekeeping_core = 1` (`housekeeping_domain` = `Bacteria` | `Archaea` | `both` | `none`):
     - **EC**: 37 Bacteria-only / 13 Archaea-only / 26 both (76 total)
     - **KO**: 71 Bacteria-only / 87 Archaea-only / 20 both (178 total)
     - **COG**: 105 Bacteria-only / 59 Archaea-only / 64 both (228 total)

---

## 3. Bottom-Up Higher-Rank Prevalence Inference (`g__` → `p__`)

For each higher-rank node $(r, T)$ (`rank_code` `5=genus`, `4=family`, `3=order`, `2=class`, `1=phylum`) with $N$ constituent GTDB R232 representative species (equal weight per species to avoid isolate sampling bias):

$$\text{prevalence}(r, T, f) = \frac{k}{N} \in (0, 1]$$

where $k$ is the number of constituent representative species encoding function $f$. Entries with `prevalence >= 0.1` are retained in `higher_rank_fun_blob` and used as continuous FSCA weights when an input taxon maps to a higher rank (default `--min_fallback_rank_code 5`).

---

## 4. SQLite Schemas (Compact Release Format — Scheme B)

To reduce total release size from `109.1 GB` (raw row-oriented master DB) to **`2.58 GB`** while accelerating species lookups by 10–30x, `fundb-{EC,KO,COG}.db` store per-taxon function sets as `zlib`-compressed sorted `uint16` arrays (no gene copy numbers in the release DB).

### 4.1 `fundb-{EC,KO,COG}.db`

| Table | Primary Key | Columns & Purpose |
| :--- | :--- | :--- |
| `db_meta` | `key` | Release metadata (`format=blob_v2`, `dtype=uint16`, `n_genomes`, `n_funs`, `n_taxa_fun_pairs`, etc.) |
| `fun_dict` | `fun_id` | Integer-to-ID dictionary (`fun_id INTEGER PK, e_id TEXT UNIQUE`) |
| `genome_dict` | `genome_id` | Integer-to-genome dictionary (`genome_id INTEGER PK, refseq_id TEXT UNIQUE`, 199,923 rows) |
| `taxa_fun_blob` | `refseq_id` | `(refseq_id, n_funs, fun_ids_zlib)` — 1 row per representative species; `fun_ids_zlib` is `zlib`-compressed sorted `uint16` `fun_id` array |
| `higher_rank_fun_blob` | `(rank_code, gtdb_taxon)` | `(rank_code, gtdb_taxon, n_genomes_total, n_funs, fun_ids_zlib, prev_f32_zlib)` — parallel compressed `uint16` `fun_id` and `float32` `prevalence` arrays |
| `co_annotation_pairs` | `(e_id_1, e_id_2)` | `(e_id_1, e_id_2, protein_count, co_genome_count)` — global same-protein co-annotation statistics |
| `fun_qc_meta` | `(anno_type, e_id)` | Domain-aware `housekeeping_core` and HQ prevalence statistics for this database |

#### Quick Python Snippet to Unpack `taxa_fun_blob`
```python
import sqlite3, zlib, numpy as np

conn = sqlite3.connect("fundb-EC.db")
id_to_ec = dict(conn.execute("SELECT fun_id, e_id FROM fun_dict"))
(blob,) = conn.execute(
    "SELECT fun_ids_zlib FROM taxa_fun_blob WHERE refseq_id = ?",
    ("GCF_003697165.2",),
).fetchone()
ecs = [id_to_ec[i] for i in np.frombuffer(zlib.decompress(blob), dtype=np.uint16)]
```

### 4.2 `taxonomyInfoDB.db`

| Table | Primary Key | Purpose |
| :--- | :--- | :--- |
| `r232_species_reps` | `gtdb_species` | All 199,923 GTDB R232 representative species (`gtdb_genus`, `gtdb_anno`, `gtdb_accession`, `refseq_id`, `domain`, CheckM2 metrics) |
| `r232_id_index` | `id_key` | 1,321,388 exact R232 identifier mappings (full lineage, `s__`, `g__`, `gtdb_accession`, `refseq_id`, `node_id`, `pas_node_id`) |
| `ncbi_r232_bridge` | `source_taxid` | Frozen `CURRENT_NCBI (2026-09-29) → GTDB R232` assembly-intersection majority bridge (134,288 direct `MAPPED`, 22,666 `NO_INTERSECTION` resolved via exact `nodes.dmp` ancestor fallback, plus 16,017 `merged.dmp` redirects) |
| `gtdb_version_bridge` | `(source_release, source_taxon)` | Frozen strict-majority crosswalks for **R207** (88,761), **R220** (146,379), and **R226** (181,959) → **R232** (417,099 total rows) |
| `genome_qc_meta` | `refseq_id` | Per-genome protein counts, annotation fractions, and CheckM2 QC for all 199,923 species |
| `fun_qc_meta` | `(anno_type, e_id)` | Combined EC / KO / COG domain-aware `housekeeping_core` table |
| `fun_info` | `e_id` | 56,153 official function descriptions (KEGG EC/KO, NCBI COG 2024, NCBI arCOG) |
| `pathway_info` | `pathway_id` | 3,445 MetaCyc pathway-to-EC definitions used by `RFW.py --anno_type EC` |
| `higher_rank_pathway` | `(rank_code, gtdb_taxon, pathway_id, min_coverage)` | Precomputed species-derived higher-rank (`g__`→`p__`) MetaCyc pathway prevalence (`min_coverage = 0.75`, `prevalence >= 0.1`, 10,583,703 rows), built from complete species-level EC sets |
