#!/usr/bin/env python3
"""
RFW v2 GTDB Cross-Version Bridge Module (R207 / R220 / R226 -> R232)

Standalone & importable module backed by the frozen strict-majority crosswalks
stored in `taxonomyInfoDB.db` table `gtdb_version_bridge`.

Supports both:
  - Full GTDB lineage strings (e.g. 'd__Bacteria;...;g__Escherichia;s__Escherichia coli')
    -> automatically extracts the leaf token ('s__Escherichia coli') for lookup
  - Single GTDB taxon tokens (e.g. 's__Escherichia coli', 'g__Escherichia')

Can be imported by taxonomy_bridge.py / RFW.py or run directly as a CLI tool:
  python3 gtdb_version_bridge.py --db_place /path/to/rfw_db --source_release 220 \
      --input old_gtdb_ids.txt --output mapped_r232.csv
"""
from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path

import pandas as pd

RANK_STR_TO_CODE = {
    "domain": 0,
    "phylum": 1,
    "class": 2,
    "order": 3,
    "family": 4,
    "genus": 5,
    "species": 6,
}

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


def extract_leaf_taxon(raw_id: str) -> str:
    """Extract the most specific non-empty GTDB taxon token from a lineage or single token."""
    s = raw_id.strip()
    if ";" in s:
        parts = [p.strip() for p in s.split(";") if p.strip()]
        for p in reversed(parts):
            # Skip empty placeholder ranks like 's__' or 'g__'
            if len(p) > 3 and p[1:3] == "__":
                return p
        return parts[-1] if parts else s
    return s


def map_gtdb_version_ids(
    conn: sqlite3.Connection,
    taxon_list: list[str],
    source_release: str,
    min_rank_code: int = 5,
):
    """Map GTDB R207 / R220 / R226 taxa to GTDB R232 via gtdb_version_bridge table."""
    rel = str(source_release).lstrip("rR")
    raw_to_leaf = {nid: extract_leaf_taxon(nid) for nid in taxon_list}
    unique_leaves = list(dict.fromkeys(raw_to_leaf.values()))

    rows = []
    for batch in chunked(unique_leaves, 900):
        ph = ",".join("?" * len(batch))
        sql = f"""
            SELECT b.source_taxon, b.mapping_status, b.target_rank_code, b.target_taxon,
                   b.target_node_id, b.selection_type, b.projection_support, b.resolution_loss,
                   b.gtdb_lineage, b.rep_refseq_id, b.gtdb_genus,
                   q.checkm2_completeness, q.checkm2_contamination, q.ec_annotated_protein_frac
            FROM gtdb_version_bridge b
            LEFT JOIN genome_qc_meta q ON b.rep_refseq_id = q.refseq_id
            WHERE b.source_release = ? AND b.source_taxon IN ({ph})
        """
        rows.extend(conn.execute(sql, [rel] + batch).fetchall())

    found = {str(r[0]): r for r in rows}
    mapped = []
    unmapped = []
    for nid in taxon_list:
        leaf = raw_to_leaf[nid]
        r = found.get(leaf)
        if r is None:
            unmapped.append({"nid": nid, "reason": f"NOT_IN_R{rel}_BRIDGE", "gtdb_taxon": "", "target_rank_code": -1})
            continue
        st = r[1]
        rc = r[2]
        tx = r[3] or ""
        rep_id = r[9] or ""
        genus = r[10] or ""
        if st != "MAPPED":
            unmapped.append({"nid": nid, "reason": f"R{rel}_{st}", "gtdb_taxon": tx, "target_rank_code": -1})
            continue
        if rc == 6 and rep_id:
            mapped.append(
                {
                    "nid": nid,
                    "source_release": rel,
                    "source_taxon": leaf,
                    "mapping_status": f"R{rel}_TO_R232_MAPPED",
                    "mapping_resolution": "species",
                    "fallback_hops": r[7] or 0,
                    "selection_type": r[5],
                    "target_node_id": r[4],
                    "target_rank_code": rc,
                    "projection_support": r[6],
                    "gtdb_taxon": tx,
                    "gtdb_lineage": r[8],
                    "refseq_id": rep_id,
                    "gtdb_genus": genus,
                    "checkm2_completeness": r[11],
                    "checkm2_contamination": r[12],
                    "ec_annotated_protein_frac": r[13],
                }
            )
        elif rc is not None and min_rank_code <= rc <= 5 and tx:
            mapped.append(
                {
                    "nid": nid,
                    "source_release": rel,
                    "source_taxon": leaf,
                    "mapping_status": f"R{rel}_TO_R232_MAPPED",
                    "mapping_resolution": RANK_LABELS.get(rc, f"rank_{rc}_consensus"),
                    "fallback_hops": r[7] or 0,
                    "selection_type": r[5],
                    "target_node_id": r[4],
                    "target_rank_code": rc,
                    "projection_support": r[6],
                    "gtdb_taxon": tx,
                    "gtdb_lineage": r[8],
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
                    "gtdb_taxon": tx,
                    "target_rank_code": rc if rc is not None else -1,
                }
            )
    return pd.DataFrame(mapped), pd.DataFrame(unmapped)


def _cli():
    ap = argparse.ArgumentParser(description="Standalone GTDB Cross-Version Bridge CLI (R207/R220/R226 -> R232)")
    ap.add_argument("--db_place", required=True, help="Directory containing taxonomyInfoDB.db")
    ap.add_argument("--source_release", required=True, choices=["207", "220", "226", "r207", "r220", "r226"])
    ap.add_argument("--input", required=True, help="Text/TSV/CSV file with one GTDB taxon/lineage per line (first column used)")
    ap.add_argument("--has_header", action="store_true")
    ap.add_argument("--output", required=True, help="Output CSV path for mapped R232 taxa")
    ap.add_argument("--unmapped_output", default="", help="Optional CSV path for unmapped taxa")
    ap.add_argument("--min_fallback_rank_code", type=int, default=5, choices=[1, 2, 3, 4, 5, 6])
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
    mapped_df, unmapped_df = map_gtdb_version_ids(
        conn, unique_ids, args.source_release, min_rank_code=args.min_fallback_rank_code
    )
    conn.close()

    mapped_df.to_csv(args.output, index=False)
    if args.unmapped_output:
        unmapped_df.to_csv(args.unmapped_output, index=False)
    print(f"R{args.source_release.lstrip('rR')}->R232: Mapped={len(mapped_df)}, Unmapped={len(unmapped_df)} -> {args.output}")


if __name__ == "__main__":
    _cli()
