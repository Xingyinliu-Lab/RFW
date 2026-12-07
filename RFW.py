#!/usr/bin/env python3
"""
RFW v2 (GTDB R232 / eggNOG v7 Core Engine — Pure FSCA, without legacy DFSCA)

Computes the Functional-Encoding Microbial Community Abundance (FSCA in [0, 1]):
  - Species (rank_code=6): weight = 1.0
  - Higher ranks (rank_code<=5, default genus): weight = prevalence in (0, 1]

Taxonomy mapping is delegated to standalone modules `taxonomy_bridge.py` and
`gtdb_version_bridge.py`. Supports both compact release BLOB DBs (Scheme B) and
row-oriented master SQLite DBs.
"""
from __future__ import annotations

import argparse
import shutil
import sqlite3
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

from taxonomy_bridge import chunked, map_taxonomy

try:
    from scipy import sparse as sp_sparse
except ImportError:
    sp_sparse = None


def fetch_taxon_functions(
    fun_conn: sqlite3.Connection,
    mapping_df: pd.DataFrame,
) -> pd.DataFrame:
    """Fetch complete (unfiltered) taxon-function weights from Scheme B BLOB DB or Master DB."""
    sp_df = mapping_df[mapping_df["mapping_resolution"] == "species"]
    hi_df = mapping_df[mapping_df["mapping_resolution"] != "species"]

    has_blob = (
        fun_conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='taxa_fun_blob'").fetchone()
        is not None
    )

    records = []

    if has_blob:
        dtype_row = fun_conn.execute("SELECT value FROM db_meta WHERE key='dtype'").fetchone()
        np_dtype = np.uint32 if (dtype_row and dtype_row[0] == "uint32") else np.uint16
        id_to_eid = {fid: eid for fid, eid in fun_conn.execute("SELECT fun_id, e_id FROM fun_dict")}

        if len(sp_df) > 0:
            ref_to_nids = sp_df.groupby("refseq_id")["nid"].apply(list).to_dict()
            refs = list(ref_to_nids.keys())
            for batch in chunked(refs, 900):
                ph = ",".join("?" * len(batch))
                for ref, blob in fun_conn.execute(
                    f"SELECT refseq_id, fun_ids_zlib FROM taxa_fun_blob WHERE refseq_id IN ({ph})",
                    batch,
                ):
                    fids = np.frombuffer(zlib.decompress(blob), dtype=np_dtype)
                    nids = ref_to_nids[ref]
                    for fid in fids.tolist():
                        eid = id_to_eid[fid]
                        for nid in nids:
                            records.append((nid, eid, 1.0))

        if len(hi_df) > 0:
            for rc, sub in hi_df.groupby("target_rank_code"):
                tx_to_nids = sub.groupby("gtdb_taxon")["nid"].apply(list).to_dict()
                taxa = list(tx_to_nids.keys())
                for batch in chunked(taxa, 900):
                    ph = ",".join("?" * len(batch))
                    for tx, f_blob, p_blob in fun_conn.execute(
                        f"SELECT gtdb_taxon, fun_ids_zlib, prev_f32_zlib FROM higher_rank_fun_blob WHERE rank_code = ? AND gtdb_taxon IN ({ph})",
                        [int(rc)] + batch,
                    ):
                        fids = np.frombuffer(zlib.decompress(f_blob), dtype=np_dtype).tolist()
                        prevs = np.frombuffer(zlib.decompress(p_blob), dtype=np.float32).tolist()
                        nids = tx_to_nids[tx]
                        for fid, prev in zip(fids, prevs):
                            eid = id_to_eid[fid]
                            w = float(prev)
                            for nid in nids:
                                records.append((nid, eid, w))

        return pd.DataFrame(records, columns=["nid", "e_id", "weight"])

    # Fallback: master row-oriented SQLite DB
    if len(sp_df) > 0:
        ref_to_nids = sp_df.groupby("refseq_id")["nid"].apply(list).to_dict()
        refs = list(ref_to_nids.keys())
        for batch in chunked(refs, 900):
            ph = ",".join("?" * len(batch))
            for ref, eid in fun_conn.execute(
                f"SELECT refseq_id, e_id FROM taxa_fun WHERE refseq_id IN ({ph})",
                batch,
            ):
                for nid in ref_to_nids[ref]:
                    records.append((nid, eid, 1.0))

    if len(hi_df) > 0:
        for rc, sub in hi_df.groupby("target_rank_code"):
            tx_to_nids = sub.groupby("gtdb_taxon")["nid"].apply(list).to_dict()
            taxa = list(tx_to_nids.keys())
            for batch in chunked(taxa, 900):
                ph = ",".join("?" * len(batch))
                for tx, eid, prev in fun_conn.execute(
                    f"SELECT gtdb_taxon, e_id, prevalence FROM higher_rank_fun WHERE rank_code = ? AND gtdb_taxon IN ({ph})",
                    [int(rc)] + batch,
                ):
                    w = float(prev)
                    for nid in tx_to_nids[tx]:
                        records.append((nid, eid, w))

    return pd.DataFrame(records, columns=["nid", "e_id", "weight"])


def compute_fsca_matrix(
    rel_mat: np.ndarray,
    evaluable: np.ndarray,
    fun_taxon_df: pd.DataFrame,
    nid_to_idx: dict[str, int],
    fun_list: list[str],
) -> np.ndarray:
    n_taxa = rel_mat.shape[1]
    n_funs = len(fun_list)
    if n_funs == 0:
        return np.empty((rel_mat.shape[0], 0), dtype=np.float64)

    eid_to_idx = {e: i for i, e in enumerate(fun_list)}
    t_idx = fun_taxon_df["nid"].map(nid_to_idx).to_numpy(dtype=np.int32)
    f_idx = fun_taxon_df["e_id"].map(eid_to_idx).to_numpy(dtype=np.int32)
    weights = fun_taxon_df["weight"].to_numpy(dtype=np.float64)

    rel_clean = np.where(np.isnan(rel_mat), 0.0, rel_mat)
    if sp_sparse is not None:
        tf_mat = sp_sparse.csr_matrix((weights, (t_idx, f_idx)), shape=(n_taxa, n_funs), dtype=np.float64)
        fun_mat = rel_clean @ tf_mat
    else:
        tf_mat = np.zeros((n_taxa, n_funs), dtype=np.float64)
        tf_mat[t_idx, f_idx] = weights
        fun_mat = rel_clean @ tf_mat

    if not np.all(evaluable):
        fun_mat[~evaluable, :] = np.nan
    return fun_mat


def resolve_id_column(col_info: pd.DataFrame, taxonomy_id_type: str) -> str:
    """Resolve taxonomy ID column symmetrically for R232_ID / GTDB_ANNO and legacy GTDB aliases (P10)."""
    types = col_info["type"]
    if taxonomy_id_type in ("R232_ID", "GTDB_ANNO"):
        candidates = ["R232_ID", "GTDB_ANNO"]
    elif taxonomy_id_type in ("R207_ID", "R220_ID", "R226_ID"):
        candidates = [taxonomy_id_type, "GTDB_ANNO"]
    else:
        candidates = [taxonomy_id_type]

    for cand in candidates:
        cols = list(col_info.loc[types == cand, "col"])
        if cols:
            return cols[0]
    sys.exit(f"ERROR: col_info has no row with type in {candidates}")


def main():
    parser = argparse.ArgumentParser(description="RFW v2 (GTDB R232 / eggNOG v7 — Pure FSCA)")
    parser.add_argument("--col_info_name", type=str, required=True)
    parser.add_argument("--abu_df_name", type=str, required=True)
    parser.add_argument("--output_dir", type=str, required=True)
    parser.add_argument("--anno_type", type=str, default="EC", choices=["EC", "KO", "COG"])
    parser.add_argument("--db_place", type=str, required=True)
    parser.add_argument(
        "--taxonomy_id_type",
        type=str,
        required=True,
        choices=["NCBI_ID", "R232_ID", "GTDB_ANNO", "R207_ID", "R220_ID", "R226_ID"],
        help="NCBI_ID (frozen NCBI->R232 bridge), R232_ID (alias GTDB_ANNO), or explicit legacy GTDB release R207_ID/R220_ID/R226_ID",
    )
    parser.add_argument(
        "--min_fallback_rank_code",
        type=int,
        default=5,
        choices=[1, 2, 3, 4, 5, 6],
        help="Lowest rank_code allowed for consensus fallback (6=species only, 5=genus [default], 4=family, 3=order, 2=class, 1=phylum)",
    )
    parser.add_argument("--strict_species_only", action="store_true", help="Shorthand for --min_fallback_rank_code 6")
    parser.add_argument(
        "--normalize_mode",
        type=str,
        default="mapped",
        choices=["mapped", "total"],
        help="Normalize taxon abundances by mapped sum (default) or raw total abundance",
    )
    parser.add_argument("--fillna_zero", action="store_true", help="Treat missing/empty abundance cells as 0 instead of raising an error (P09)")
    parser.add_argument("--min_completeness", type=float, default=0.0, help="Filter species reps below this CheckM2 completeness")
    parser.add_argument("--exclude_housekeeping", action="store_true", help="Exclude housekeeping_core functions from FSCA output (never alters pathway evaluation)")
    parser.add_argument("--enable_pathway", action="store_true", help="Enable optional MetaCyc EC-coverage pathway approximation (EC mode only; off by default)")
    parser.add_argument("--min_pathway_coverage", type=float, default=0.75, help="Minimum EC coverage ratio for optional MetaCyc pathway approximation (default 0.75)")
    parser.add_argument(
        "--pathway_abu_mode",
        type=str,
        default="strict_taxon",
        choices=["strict_taxon", "bottleneck_ec", "legacy_union"],
        help="MetaCyc pathway abundance mode: strict_taxon (default), bottleneck_ec (Q25 across pathway ECs), or legacy_union",
    )
    parser.add_argument("--min_mapped_taxa", type=int, default=1, help="Minimum mapped taxa required to proceed")
    parser.add_argument(
        "--contri_format",
        type=str,
        default="tsv",
        choices=["tsv", "parquet", "none"],
        help="Output format for taxon_contri (tsv per-function [default], single parquet, or none)",
    )
    parser.add_argument("--skip_taxon_contri", action="store_true", help="Alias for --contri_format none")
    parser.add_argument("--overwrite", action="store_true", help="Allow writing into an existing non-empty output directory (clears stale taxon_contri)")
    parser.add_argument("--processors", type=int, default=1, help=argparse.SUPPRESS)  # legacy no-op alias
    args = parser.parse_args()

    if args.skip_taxon_contri:
        args.contri_format = "none"

    db_dir = Path(args.db_place)
    tax_db_file = db_dir / "taxonomyInfoDB.db"
    fun_db_file = db_dir / f"fundb-{args.anno_type}.db"
    if not tax_db_file.exists():
        sys.exit(f"ERROR: taxonomyInfoDB.db not found at {tax_db_file}")
    if not fun_db_file.exists():
        sys.exit(f"ERROR: {fun_db_file.name} not found at {fun_db_file}")

    # P11 / P14: Refuse to mix new outputs into a non-empty directory unless --overwrite is passed;
    # when --overwrite is passed, clean all RFW-generated artifacts (never touching unrelated user files).
    out_dir = Path(args.output_dir)
    if out_dir.exists() and any(out_dir.iterdir()):
        if not args.overwrite:
            sys.exit(f"ERROR: output_dir '{out_dir}' is not empty. Use a fresh directory or pass --overwrite.")
        for subdir in ("taxon_contri", "taxon_fun"):
            sd = out_dir / subdir
            if sd.exists():
                shutil.rmtree(sd)
        for pattern in (
            "mapping_taxa_df.csv",
            "no_mapping_taxa_df.csv",
            "sample_mapping_qc.csv",
            "rel_abu.csv",
            "fun_desc.csv",
            "pathway_coverage.csv",
            "pathway_abu.csv",
            "fun_abu_df_*_FSCA.csv",
            "taxon_contri_*_FSCA.parquet",
        ):
            for stale in out_dir.glob(pattern):
                if stale.is_file():
                    stale.unlink()

    (out_dir / "taxon_fun").mkdir(parents=True, exist_ok=True)
    if args.contri_format == "tsv":
        (out_dir / "taxon_contri").mkdir(parents=True, exist_ok=True)

    print("[1/5] Loading and validating abundance table ...", flush=True)
    col_info = pd.read_csv(args.col_info_name, sep=",", header=0)
    taxonomy_id_label = resolve_id_column(col_info, args.taxonomy_id_type)
    sample_list = list(col_info.loc[col_info["type"] == "sample", "col"])
    if not sample_list:
        sys.exit("ERROR: col_info has no rows with type='sample'.")

    abu_df = pd.read_csv(args.abu_df_name, sep=",", header=0, dtype={taxonomy_id_label: str})

    # P09: Strict numeric validation (finite, non-negative, explicit missing handling)
    try:
        num_df = abu_df[sample_list].apply(pd.to_numeric, errors="raise")
    except Exception as exc:
        sys.exit(f"ERROR: Non-numeric values found in abundance columns: {exc}")

    if num_df.isna().any().any():
        if args.fillna_zero:
            num_df = num_df.fillna(0.0)
        else:
            n_na = int(num_df.isna().sum().sum())
            sys.exit(
                f"ERROR: Found {n_na} missing (NaN/empty) abundance value(s). "
                f"Replace missing entries with 0 explicitly or pass --fillna_zero."
            )

    num_vals = num_df.to_numpy(dtype=np.float64)
    if not np.isfinite(num_vals).all():
        sys.exit("ERROR: Non-finite (Inf/-Inf) values found in abundance table.")
    if (num_vals < 0).any():
        sys.exit(f"ERROR: Negative abundance values found (min={num_vals.min()}); abundances must be >= 0.")

    abu_df[sample_list] = num_vals

    # P04: Compute true raw total BEFORE dropping '-1'/empty unclassified rows
    raw_total_per_sample = num_vals.sum(axis=0)
    abu_df[taxonomy_id_label] = abu_df[taxonomy_id_label].fillna("").str.strip()
    abu_df = abu_df[(abu_df[taxonomy_id_label] != "-1") & (abu_df[taxonomy_id_label] != "")]
    abu_df = abu_df.groupby(taxonomy_id_label, as_index=False)[sample_list].sum()

    # P07: Drop all-zero taxa before taxonomy/pathway evaluation so zero-only rows cannot inflate coverage
    nonzero_mask = abu_df[sample_list].to_numpy(dtype=np.float64).sum(axis=1) > 0
    n_zero_taxa = int((~nonzero_mask).sum())
    if n_zero_taxa > 0:
        print(f"    Excluded {n_zero_taxa} all-zero taxon row(s) across all samples.", flush=True)
        abu_df = abu_df.loc[nonzero_mask].reset_index(drop=True)

    taxon_list = list(abu_df[taxonomy_id_label])

    tax_conn = sqlite3.connect(f"file:{tax_db_file}?mode=ro", uri=True)
    tax_conn.execute("PRAGMA mmap_size=268435456;")
    min_rc = 6 if args.strict_species_only else args.min_fallback_rank_code
    mapping_df, unmapped_df = map_taxonomy(
        tax_conn,
        taxon_list,
        taxonomy_id_type=args.taxonomy_id_type,
        min_rank_code=min_rc,
        min_completeness=args.min_completeness,
    )

    mapping_df.to_csv(out_dir / "mapping_taxa_df.csv", index=False)
    unmapped_df.to_csv(out_dir / "no_mapping_taxa_df.csv", index=False)
    print(
        f"    Mapped={len(mapping_df)} (species={(mapping_df['mapping_resolution']=='species').sum() if len(mapping_df) else 0}, "
        f"higher_rank={(mapping_df['mapping_resolution']!='species').sum() if len(mapping_df) else 0}), "
        f"Unmapped={len(unmapped_df)}",
        flush=True,
    )

    # P02: Warn if input mixes cumulative higher-rank taxa with mapped descendant species
    if len(mapping_df) > 0:
        hi_taxa = set(mapping_df.loc[mapping_df["target_rank_code"] < 6, "gtdb_taxon"].dropna())
        if hi_taxa:
            sp_lineages = mapping_df.loc[mapping_df["target_rank_code"] == 6, "gtdb_lineage"].dropna()
            overlap_taxa = {
                tok for lin in sp_lineages for tok in str(lin).split(";") if tok.strip() in hi_taxa
            }
            if overlap_taxa:
                print(
                    f"    [WARNING] Detected {len(overlap_taxa)} higher-rank taxon/taxa overlapping with mapped descendant species "
                    f"(e.g. {sorted(overlap_taxa)[:3]}). RFW v2 expects exclusive (non-overlapping) abundances; "
                    f"mixing cumulative parent + child abundances will double-count community mass.",
                    file=sys.stderr,
                    flush=True,
                )

    if len(mapping_df) < args.min_mapped_taxa:
        tax_conn.close()
        sys.exit(f"ERROR: Mapped taxa ({len(mapping_df)}) < min_mapped_taxa ({args.min_mapped_taxa}).")

    # P05: Fetch COMPLETE function table first (never let --exclude_housekeeping alter pathway evaluation)
    print(f"[2/5] Retrieving {args.anno_type} annotations from {fun_db_file.name} ...", flush=True)
    fun_conn = sqlite3.connect(f"file:{fun_db_file}?mode=ro", uri=True)
    fun_conn.execute("PRAGMA mmap_size=268435456;")
    fun_taxon_full = fetch_taxon_functions(fun_conn, mapping_df)
    fun_conn.close()

    if len(fun_taxon_full) == 0:
        tax_conn.close()
        sys.exit("ERROR: No functional annotations found in database for the mapped taxa.")

    excluded_eids: set[str] = set()
    if args.exclude_housekeeping:
        excluded_eids = {
            r[0]
            for r in tax_conn.execute(
                "SELECT e_id FROM fun_qc_meta WHERE anno_type = ? AND housekeeping_core = 1",
                (args.anno_type,),
            )
        }
        print(f"    Excluding {len(excluded_eids)} housekeeping_core {args.anno_type} functions from FSCA output.", flush=True)
        fun_taxon = fun_taxon_full[~fun_taxon_full["e_id"].isin(excluded_eids)].reset_index(drop=True)
    else:
        fun_taxon = fun_taxon_full

    fun_taxon.to_csv(out_dir / "taxon_fun" / f"{args.anno_type}fun_taxon.csv", index=False)

    mapped_nids = list(mapping_df["nid"])
    all_fun_list = sorted(fun_taxon["e_id"].unique().tolist())

    fdesc_rows = []
    for batch in chunked(all_fun_list, 900):
        ph = ",".join("?" * len(batch))
        fdesc_rows.extend(tax_conn.execute(f"SELECT e_id, e_name FROM fun_info WHERE e_id IN ({ph})", batch).fetchall())
    pd.DataFrame(fdesc_rows, columns=["e_id", "e_name"]).to_csv(out_dir / "fun_desc.csv", index=False)

    # P06: Proper sample evaluability & NaN handling for zero-denominator samples
    print(f"[3/5] Computing relative abundance (normalize_mode={args.normalize_mode}) and sparse FSCA ...", flush=True)
    abu_sub = abu_df[abu_df[taxonomy_id_label].isin(mapped_nids)].set_index(taxonomy_id_label).reindex(mapped_nids).fillna(0.0)
    raw_mat = abu_sub[sample_list].to_numpy(dtype=np.float64).T
    mapped_sums = raw_mat.sum(axis=1)
    mapped_frac = np.divide(
        mapped_sums,
        raw_total_per_sample,
        out=np.full_like(mapped_sums, np.nan),
        where=raw_total_per_sample > 0,
    )

    if args.normalize_mode == "mapped":
        denom = mapped_sums
        evaluable = (raw_total_per_sample > 0) & (mapped_sums > 0)
    else:
        denom = raw_total_per_sample
        evaluable = raw_total_per_sample > 0

    qc_status = []
    for rt, ms, ev in zip(raw_total_per_sample, mapped_sums, evaluable):
        if rt <= 0:
            qc_status.append("ZERO_RAW_TOTAL")
        elif ms <= 0:
            qc_status.append("ZERO_MAPPED_ABUNDANCE")
        else:
            qc_status.append("OK")

    pd.DataFrame(
        {
            "sample": sample_list,
            "raw_total_abundance": raw_total_per_sample,
            "mapped_abundance": mapped_sums,
            "mapped_abundance_fraction": np.round(mapped_frac, 6),
            "n_mapped_taxa_detected": (raw_mat > 0).sum(axis=1),
            "evaluable": evaluable.astype(int),
            "qc_status": qc_status,
        }
    ).to_csv(out_dir / "sample_mapping_qc.csv", index=False)

    rel_mat = np.full_like(raw_mat, np.nan, dtype=np.float64)
    if evaluable.any():
        rel_mat[evaluable, :] = raw_mat[evaluable, :] / denom[evaluable, None]

    rel_df = pd.DataFrame(rel_mat, columns=mapped_nids)
    rel_df.insert(0, "sample", sample_list)
    rel_df.to_csv(out_dir / "rel_abu.csv", index=False)

    nid_to_idx = {n: i for i, n in enumerate(mapped_nids)}
    fun_mat = compute_fsca_matrix(rel_mat, evaluable, fun_taxon, nid_to_idx, all_fun_list)

    fun_abu_df = pd.DataFrame(fun_mat, columns=all_fun_list)
    fun_abu_df.insert(0, "sample", sample_list)
    fun_abu_df.to_csv(out_dir / f"fun_abu_df_{args.anno_type}_FSCA.csv", index=False)

    if args.contri_format == "tsv":
        print(f"[4/5] Writing weighted taxon_contri/*.tsv ({len(all_fun_list)} functions) ...", flush=True)
        for eid, grp in fun_taxon.groupby("e_id", sort=False):
            nids = grp["nid"].to_numpy()
            w_arr = grp["weight"].to_numpy(dtype=np.float64)
            cols_idx = np.array([nid_to_idx[n] for n in nids], dtype=np.int32)
            weighted_mat = rel_mat[:, cols_idx] * w_arr[None, :]
            cdf = pd.DataFrame(weighted_mat, columns=nids)
            cdf.insert(0, "sample", sample_list)
            cdf.to_csv(out_dir / "taxon_contri" / f"{eid}.tsv", sep="\t", index=False)
    elif args.contri_format == "parquet":
        print(f"[4/5] Writing single weighted taxon_contri.parquet ({len(all_fun_list)} functions) ...", flush=True)
        sample_arr = np.asarray(sample_list)
        t_idx = fun_taxon["nid"].map(nid_to_idx).to_numpy(dtype=np.int32)
        weights = fun_taxon["weight"].to_numpy(dtype=np.float64)
        e_arr = fun_taxon["e_id"].to_numpy()
        n_arr = fun_taxon["nid"].to_numpy()
        chunks = []
        for s_i in range(len(sample_list)):
            if not evaluable[s_i]:
                continue
            nz_contrib = rel_mat[s_i, t_idx] * weights
            mask = nz_contrib > 0
            if mask.any():
                chunks.append(
                    pd.DataFrame(
                        {
                            "sample": sample_arr[s_i],
                            "e_id": e_arr[mask],
                            "nid": n_arr[mask],
                            "contribution": nz_contrib[mask],
                        }
                    )
                )
        out_pq = pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame(columns=["sample", "e_id", "nid", "contribution"])
        out_pq.to_parquet(out_dir / f"taxon_contri_{args.anno_type}_FSCA.parquet", index=False)
    else:
        print("[4/5] Skipping taxon_contri output (--contri_format none).", flush=True)

    # [5/5] Optional MetaCyc pathway approximation using COMPLETE fun_taxon_full (P01 + P05 + P07)
    if args.anno_type == "EC" and args.enable_pathway:
        print(
            f"[5/5] Calculating MetaCyc pathway coverage & abundance "
            f"(mode={args.pathway_abu_mode}, min_coverage={args.min_pathway_coverage}) ...",
            flush=True,
        )
        pw_df = pd.read_sql("SELECT pathway_id, pathway_name, ec, ec_count FROM pathway_info;", tax_conn).dropna()
        full_fun_list = sorted(fun_taxon_full["e_id"].unique().tolist())
        fun_set_full = set(full_fun_list)

        # Full EC FSCA matrix for bottleneck_ec (unaffected by --exclude_housekeeping)
        if args.pathway_abu_mode == "bottleneck_ec":
            fun_mat_full = (
                fun_mat
                if not args.exclude_housekeeping
                else compute_fsca_matrix(rel_mat, evaluable, fun_taxon_full, nid_to_idx, full_fun_list)
            )
            full_eid_to_idx = {e: i for i, e in enumerate(full_fun_list)}
        else:
            fun_mat_full = None
            full_eid_to_idx = {}

        sp_nids_set = set(mapping_df.loc[mapping_df["mapping_resolution"] == "species", "nid"])
        sp_fun_taxon = fun_taxon_full[fun_taxon_full["nid"].isin(sp_nids_set)]
        sp_nid_to_ecs = sp_fun_taxon.groupby("nid")["e_id"].apply(set).to_dict()
        sp_eid_to_nids = sp_fun_taxon.groupby("e_id")["nid"].apply(set).to_dict()
        all_eid_to_nids = fun_taxon_full.groupby("e_id")["nid"].apply(set).to_dict()

        # Preload species-derived higher-rank pathway prevalence (P01 + P13)
        hi_pw_weights: dict[str, list[tuple[str, float]]] = {}
        hi_df = mapping_df[mapping_df["mapping_resolution"] != "species"]
        if len(hi_df) > 0 and args.pathway_abu_mode == "strict_taxon":
            has_hi_pw = (
                tax_conn.execute(
                    "SELECT 1 FROM sqlite_master WHERE type='table' AND name='higher_rank_pathway'"
                ).fetchone()
                is not None
            )
            if not has_hi_pw:
                tax_conn.close()
                sys.exit(
                    "ERROR: taxonomyInfoDB.db does not contain `higher_rank_pathway`, so strict_taxon "
                    "pathway approximation cannot evaluate higher-rank inputs. Rebuild taxonomyInfoDB.db "
                    "or pass --strict_species_only."
                )
            avail_covs = sorted(
                float(r[0]) for r in tax_conn.execute("SELECT DISTINCT min_coverage FROM higher_rank_pathway")
            )
            if not any(abs(c - float(args.min_pathway_coverage)) < 1e-6 for c in avail_covs):
                tax_conn.close()
                sys.exit(
                    f"ERROR: --min_pathway_coverage {args.min_pathway_coverage} is not precomputed in "
                    f"`higher_rank_pathway` (available: {avail_covs}). Use one of the precomputed thresholds "
                    f"or pass --strict_species_only."
                )
            for rc, sub in hi_df.groupby("target_rank_code"):
                tx_to_nids = sub.groupby("gtdb_taxon")["nid"].apply(list).to_dict()
                taxa = list(tx_to_nids.keys())
                for batch in chunked(taxa, 900):
                    ph = ",".join("?" * len(batch))
                    for tx, pid, prev in tax_conn.execute(
                        f"SELECT gtdb_taxon, pathway_id, prevalence FROM higher_rank_pathway "
                        f"WHERE rank_code = ? AND ABS(min_coverage - ?) < 1e-6 AND gtdb_taxon IN ({ph})",
                        [int(rc), float(args.min_pathway_coverage)] + batch,
                    ):
                        for nid in tx_to_nids[tx]:
                            hi_pw_weights.setdefault(pid, []).append((nid, float(prev)))

        cov_rows = []
        pw_abu_data = {"sample": sample_list}
        n_passed = 0

        for row in pw_df.itertuples(index=False):
            pec_str = str(row.ec)
            if "." not in pec_str:
                continue
            pec_list = sorted({x.strip() for x in pec_str.split(",") if x.strip()})
            pec_set = set(pec_list)
            hit = sorted(pec_set & fun_set_full)
            hi_entries = hi_pw_weights.get(row.pathway_id, [])
            if not hit and not hi_entries:
                continue
            total_c = int(row.ec_count) if row.ec_count and row.ec_count > 0 else len(pec_list)
            comm_ratio = len(hit) / total_c

            sp_cand = {n for e in hit for n in sp_eid_to_nids.get(e, ())}
            strict_sp_nids = sorted(
                n for n in sp_cand if (len(sp_nid_to_ecs.get(n, ()) & pec_set) / total_c) >= args.min_pathway_coverage
            )

            # P12: For strict_taxon, eligibility is determined by qualified species or higher-rank carriers,
            # NOT by marginal dataset-level EC union coverage.
            if args.pathway_abu_mode == "strict_taxon":
                passes = bool(strict_sp_nids or hi_entries)
            else:
                passes = comm_ratio >= args.min_pathway_coverage

            cov_rows.append(
                {
                    "pathway_id": row.pathway_id,
                    "pathway_name": row.pathway_name,
                    "covered_ec_count": len(hit),
                    "total_ec_count": total_c,
                    "dataset_covered_ratio": round(comm_ratio, 6),
                    "n_complete_species": len(strict_sp_nids),
                    "n_higher_rank_contributors": len(hi_entries),
                    "passes_threshold": int(passes),
                    "pathway_ec": ",".join(pec_list),
                    "covered_ec": ",".join(hit),
                }
            )
            if not passes:
                continue

            if args.pathway_abu_mode == "strict_taxon":
                contrib_nids = list(strict_sp_nids) + [n for n, _ in hi_entries]
                contrib_w = [1.0] * len(strict_sp_nids) + [w for _, w in hi_entries]
                if not contrib_nids:
                    continue
                cols_idx = np.array([nid_to_idx[n] for n in contrib_nids], dtype=np.int32)
                w_arr = np.asarray(contrib_w, dtype=np.float64)
                weighted_mat = rel_mat[:, cols_idx] * w_arr[None, :]
                pw_abu_data[row.pathway_id] = weighted_mat.sum(axis=1)
                n_passed += 1
                if args.contri_format == "tsv":
                    cdf = pd.DataFrame(weighted_mat, columns=contrib_nids)
                    cdf.insert(0, "sample", sample_list)
                    cdf.to_csv(out_dir / "taxon_contri" / f"{row.pathway_id}.tsv", sep="\t", index=False)
            elif args.pathway_abu_mode == "bottleneck_ec":
                ec_mat = np.zeros((len(sample_list), len(pec_list)), dtype=np.float64)
                for j, ec in enumerate(pec_list):
                    if ec in full_eid_to_idx:
                        ec_mat[:, j] = fun_mat_full[:, full_eid_to_idx[ec]]
                vals = np.percentile(ec_mat, 25, axis=1)
                if not np.all(evaluable):
                    vals[~evaluable] = np.nan
                pw_abu_data[row.pathway_id] = vals
                n_passed += 1
            else:
                u_nids = sorted({n for e in hit for n in all_eid_to_nids.get(e, ())})
                if not u_nids:
                    continue
                cols_idx = [nid_to_idx[n] for n in u_nids]
                pw_abu_data[row.pathway_id] = rel_mat[:, cols_idx].sum(axis=1)
                n_passed += 1
                if args.contri_format == "tsv":
                    rel_df[["sample"] + u_nids].to_csv(out_dir / "taxon_contri" / f"{row.pathway_id}.tsv", sep="\t", index=False)

        pd.DataFrame(cov_rows).to_csv(out_dir / "pathway_coverage.csv", index=False)
        pd.DataFrame(pw_abu_data).to_csv(out_dir / "pathway_abu.csv", index=False)
        print(f"    Pathways with >=1 EC: {len(cov_rows)}; output in pathway_abu.csv ({args.pathway_abu_mode}): {n_passed}", flush=True)
    else:
        print("[5/5] Optional pathway approximation skipped (pass --enable_pathway with --anno_type EC to enable).", flush=True)

    tax_conn.close()
    print("Done!", flush=True)


if __name__ == "__main__":
    main()
