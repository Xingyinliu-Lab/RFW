#!/usr/bin/env python3
"""
RFW v2 Taxonomy Bridge Module (Standalone & Importable)

Provides strict taxonomy mapping against taxonomyInfoDB.db for:
  1. NCBI_ID: Frozen NCBI -> GTDB R232 assembly-intersection majority bridge
              with precomputed CURRENT_NCBI nodes.dmp ancestor fallback and
              merged.dmp redirects (zero taxoniq, zero string guessing).
  2. R232_ID (alias GTDB_ANNO): Exact match against GTDB R232 consistent IDs
              (full lineage, s__ species, g__ genus, gtdb_accession, refseq_id,
               r232 node_id, pas_node_id).

Can be imported by RFW.py or run directly as a standalone CLI mapper:
  python3 taxonomy_bridge.py --db_place /path/to/rfw_db --taxonomy_id_type NCBI_ID \
      --input taxids.txt --output mapped.csv
"""
from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path

import pandas as pd

from gtdb_version_bridge import map_gtdb_version_ids

RANK_LABELS = {
    6: "species",
    5: "genus_consensus",
    4: "family_consensus",
    3: "order_consensus",
    2: "class_consensus",
    1: "phylum_consensus",
}


def chunked(seq, size: int = 900):
    for i in range(0, len(seq), size):
        yield seq[i : i + size]


def map_ncbi_ids(conn: sqlite3.Connection, taxon_list: list[str], min_rank_code: int = 5):
    """Map NCBI TaxIDs via frozen ncbi_r232_bridge (with precomputed ancestor fallback)."""
    rows = []
    for batch in chunked(taxon_list, 900):
        placeholders = ",".join("?" * len(batch))
        sql = f"""
            SELECT b.source_taxid, b.canonical_taxid, b.raw_status, b.effective_status,
                   b.fallback_hops, b.fallback_ancestor_taxid, b.target_node_id,
                   b.target_rank_code, b.projection_support, b.r232_intersection_n,
                   b.gtdb_taxon, b.gtdb_lineage, b.rep_refseq_id, b.gtdb_genus,
                   q.checkm2_completeness, q.checkm2_contamination, q.ec_annotated_protein_frac
            FROM ncbi_r232_bridge b
            LEFT JOIN genome_qc_meta q ON b.rep_refseq_id = q.refseq_id
            WHERE b.source_taxid IN ({placeholders})
        """
        rows.extend(conn.execute(sql, batch).fetchall())

    found = {str(r[0]): r for r in rows}
    mapped = []
    unmapped = []
    for nid in taxon_list:
        r = found.get(nid)
        if r is None:
            unmapped.append({"nid": nid, "reason": "NOT_IN_BRIDGE", "gtdb_taxon": "", "target_rank_code": -1})
            continue
        eff_st = r[3]
        rc = r[7]
        rep_id = r[12] or ""
        taxon = r[10] or ""
        genus = r[13] or ""
        if eff_st == "UNMAPPED":
            unmapped.append({"nid": nid, "reason": "NO_INTERSECTION_NO_MAPPED_ANCESTOR", "gtdb_taxon": "", "target_rank_code": -1})
            continue
        if rc == 6 and rep_id:
            mapped.append(
                {
                    "nid": nid,
                    "canonical_taxid": r[1],
                    "raw_status": r[2],
                    "mapping_status": eff_st,
                    "mapping_resolution": "species",
                    "fallback_hops": r[4],
                    "fallback_ancestor_taxid": r[5],
                    "target_node_id": r[6],
                    "target_rank_code": rc,
                    "projection_support": r[8],
                    "gtdb_taxon": taxon,
                    "gtdb_lineage": r[11],
                    "refseq_id": rep_id,
                    "gtdb_genus": genus,
                    "checkm2_completeness": r[14],
                    "checkm2_contamination": r[15],
                    "ec_annotated_protein_frac": r[16],
                }
            )
        elif rc is not None and min_rank_code <= rc <= 5 and taxon:
            mapped.append(
                {
                    "nid": nid,
                    "canonical_taxid": r[1],
                    "raw_status": r[2],
                    "mapping_status": eff_st,
                    "mapping_resolution": RANK_LABELS.get(rc, f"rank_{rc}_consensus"),
                    "fallback_hops": r[4],
                    "fallback_ancestor_taxid": r[5],
                    "target_node_id": r[6],
                    "target_rank_code": rc,
                    "projection_support": r[8],
                    "gtdb_taxon": taxon,
                    "gtdb_lineage": r[11],
                    "refseq_id": "",
                    "gtdb_genus": genus,
                    "checkm2_completeness": None,
                    "checkm2_contamination": None,
                    "ec_annotated_protein_frac": None,
                }
            )
        else:
            unmapped.append(
                {
                    "nid": nid,
                    "reason": f"HIGHER_RANK_ONLY (rank_code={rc})",
                    "gtdb_taxon": taxon,
                    "target_rank_code": rc if rc is not None else -1,
                }
            )
    return pd.DataFrame(mapped), pd.DataFrame(unmapped)


def map_r232_ids(conn: sqlite3.Connection, taxon_list: list[str], min_rank_code: int = 5):
    """Map GTDB R232 consistent identifiers via exact r232_id_index."""
    rows = []
    for batch in chunked(taxon_list, 900):
        placeholders = ",".join("?" * len(batch))
        sql = f"""
            SELECT i.id_key, i.id_type, i.target_rank_code, i.gtdb_taxon, i.gtdb_lineage,
                   i.rep_refseq_id, i.gtdb_genus,
                   q.checkm2_completeness, q.checkm2_contamination, q.ec_annotated_protein_frac
            FROM r232_id_index i
            LEFT JOIN genome_qc_meta q ON i.rep_refseq_id = q.refseq_id
            WHERE i.id_key IN ({placeholders})
        """
        rows.extend(conn.execute(sql, batch).fetchall())

    found = {str(r[0]): r for r in rows}
    mapped = []
    unmapped = []
    for nid in taxon_list:
        r = found.get(nid)
        if r is None:
            unmapped.append({"nid": nid, "reason": "NOT_IN_R232_INDEX", "gtdb_taxon": "", "target_rank_code": -1})
            continue
        rc = r[2]
        rep_id = r[5] or ""
        taxon = r[3] or ""
        genus = r[6] or ""
        if rc == 6 and rep_id:
            mapped.append(
                {
                    "nid": nid,
                    "id_type": r[1],
                    "mapping_status": "EXACT_R232",
                    "mapping_resolution": "species",
                    "fallback_hops": 0,
                    "target_rank_code": rc,
                    "gtdb_taxon": taxon,
                    "gtdb_lineage": r[4],
                    "refseq_id": rep_id,
                    "gtdb_genus": genus,
                    "checkm2_completeness": r[7],
                    "checkm2_contamination": r[8],
                    "ec_annotated_protein_frac": r[9],
                }
            )
        elif rc is not None and min_rank_code <= rc <= 5 and taxon:
            mapped.append(
                {
                    "nid": nid,
                    "id_type": r[1],
                    "mapping_status": "EXACT_R232",
                    "mapping_resolution": RANK_LABELS.get(rc, f"rank_{rc}_consensus"),
                    "fallback_hops": 0,
                    "target_rank_code": rc,
                    "gtdb_taxon": taxon,
                    "gtdb_lineage": r[4],
                    "refseq_id": "",
                    "gtdb_genus": genus,
                    "checkm2_completeness": None,
                    "checkm2_contamination": None,
                    "ec_annotated_protein_frac": None,
                }
            )
        else:
            unmapped.append(
                {
                    "nid": nid,
                    "reason": f"HIGHER_RANK_ONLY (rank_code={rc})",
                    "gtdb_taxon": taxon,
                    "target_rank_code": rc if rc is not None else -1,
                }
            )
    return pd.DataFrame(mapped), pd.DataFrame(unmapped)


def map_taxonomy(
    conn: sqlite3.Connection,
    taxon_list: list[str],
    taxonomy_id_type: str,
    min_rank_code: int = 5,
    min_completeness: float = 0.0,
):
    """Unified entry point for RFW v2 taxonomy mapping and optional completeness filtering."""
    if taxonomy_id_type == "NCBI_ID":
        mapping_df, unmapped_df = map_ncbi_ids(conn, taxon_list, min_rank_code=min_rank_code)
    elif taxonomy_id_type in ("R232_ID", "GTDB_ANNO"):
        mapping_df, unmapped_df = map_r232_ids(conn, taxon_list, min_rank_code=min_rank_code)
    elif taxonomy_id_type in ("R207_ID", "R220_ID", "R226_ID"):
        rel = taxonomy_id_type[1:4]
        mapping_df, unmapped_df = map_gtdb_version_ids(conn, taxon_list, source_release=rel, min_rank_code=min_rank_code)
    else:
        raise ValueError(f"Unsupported taxonomy_id_type: {taxonomy_id_type}")

    if min_completeness > 0 and len(mapping_df) > 0:
        low_mask = (mapping_df["mapping_resolution"] == "species") & (
            mapping_df["checkm2_completeness"].fillna(0.0) < min_completeness
        )
        if low_mask.any():
            dropped = mapping_df.loc[low_mask, ["nid", "gtdb_taxon", "target_rank_code"]].copy()
            dropped["reason"] = f"LOW_COMPLETENESS (<{min_completeness})"
            unmapped_df = pd.concat(
                [unmapped_df, dropped[["nid", "reason", "gtdb_taxon", "target_rank_code"]]],
                ignore_index=True,
            )
            mapping_df = mapping_df.loc[~low_mask].reset_index(drop=True)

    return mapping_df, unmapped_df


def _cli():
    ap = argparse.ArgumentParser(description="Standalone RFW v2 Taxonomy Bridge CLI")
    ap.add_argument("--db_place", required=True, help="Directory containing taxonomyInfoDB.db")
    ap.add_argument("--taxonomy_id_type", required=True, choices=["NCBI_ID", "R232_ID", "GTDB_ANNO"])
    ap.add_argument("--input", required=True, help="Text/TSV/CSV file with one taxon ID per line (first column used)")
    ap.add_argument("--has_header", action="store_true", help="Skip first line of --input as header")
    ap.add_argument("--output", required=True, help="Output CSV path for mapped taxa")
    ap.add_argument("--unmapped_output", default="", help="Optional CSV path for unmapped taxa")
    ap.add_argument("--min_fallback_rank_code", type=int, default=5, choices=[1, 2, 3, 4, 5, 6])
    ap.add_argument("--min_completeness", type=float, default=0.0)
    args = ap.parse_args()

    tax_db = Path(args.db_place) / "taxonomyInfoDB.db"
    if not tax_db.exists():
        sys.exit(f"ERROR: taxonomyInfoDB.db not found at {tax_db}")

    ids = []
    with open(args.input, "r", encoding="utf-8") as f:
        if args.has_header:
            f.readline()
        for line in f:
            tok = line.strip().split(",")[0].split("\t")[0].strip()
            if tok and tok != "-1":
                ids.append(tok)
    unique_ids = list(dict.fromkeys(ids))

    conn = sqlite3.connect(f"file:{tax_db}?mode=ro", uri=True)
    mapped_df, unmapped_df = map_taxonomy(
        conn, unique_ids, args.taxonomy_id_type,
        min_rank_code=args.min_fallback_rank_code,
        min_completeness=args.min_completeness,
    )
    conn.close()

    mapped_df.to_csv(args.output, index=False)
    if args.unmapped_output:
        unmapped_df.to_csv(args.unmapped_output, index=False)
    print(f"Mapped={len(mapped_df)}, Unmapped={len(unmapped_df)} -> {args.output}")


if __name__ == "__main__":
    _cli()
