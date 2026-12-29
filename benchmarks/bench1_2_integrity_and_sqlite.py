#!/usr/bin/env python3
"""
Benchmark 1 & 2 for EvoCardioGI-PepAtlas (ISMB/ECCB 2027 Proceedings):
  - Forensic data-integrity & reconciled denominator verification against pepatlas.sqlite & JSON bundles.
  - Relational SQLite query-latency benchmark (Indexed 23-idx SQLite vs Unindexed SQLite vs Cold JSON scan)
    and deterministic rebuild timing.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import sqlite3
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent


def resolve_repo_dir(cli_arg: str | None = None) -> Path:
    candidates = [
        Path(cli_arg) if cli_arg else None,
        Path(os.environ["PEPATLAS_REPO_DIR"]) if os.environ.get("PEPATLAS_REPO_DIR") else None,
        OUT_DIR.parent,
        OUT_DIR,
        OUT_DIR.parent.parent / "EvoCardioGI_PepAtlas_v2_0_Deploy" / "github_pages_repo",
    ]
    for cand in candidates:
        if cand is not None and (cand / "pepatlas.sqlite").exists():
            return cand.resolve()
    raise FileNotFoundError("Could not locate pepatlas.sqlite; pass --repo-dir or set PEPATLAS_REPO_DIR.")


REPO_DIR = resolve_repo_dir()


def run_integrity_audit() -> dict:
    db_path = REPO_DIR / "pepatlas.sqlite"
    con = sqlite3.connect(db_path)
    cur = con.cursor()

    integrity = cur.execute("PRAGMA integrity_check").fetchall()
    fk_check = cur.execute("PRAGMA foreign_key_check").fetchall()
    user_ver = cur.execute("PRAGMA user_version").fetchone()[0]

    objects = cur.execute(
        "SELECT type, name FROM sqlite_master WHERE type IN ('table','view','index') ORDER BY type, name"
    ).fetchall()
    tables = [n for t, n in objects if t == "table" and not n.startswith("sqlite_")]
    views = [n for t, n in objects if t == "view"]
    explicit_indexes = [n for t, n in objects if t == "index" and not n.startswith("sqlite_autoindex_")]

    table_counts = {t: cur.execute(f'SELECT COUNT(*) FROM "{t}"').fetchone()[0] for t in tables}
    view_counts = {v: cur.execute(f'SELECT COUNT(*) FROM "{v}"').fetchone()[0] for v in views}

    # Provenance SHA-256 verification
    prov_rows = cur.execute("SELECT file, sha256 FROM provenance ORDER BY file").fetchall()
    prov_checks = {}
    for rel_file, expected_sha in prov_rows:
        fpath = REPO_DIR / rel_file
        if not fpath.exists():
            fpath = REPO_DIR / "data" / rel_file
        actual_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
        prov_checks[rel_file] = {
            "expected": expected_sha,
            "actual": actual_sha,
            "match": actual_sha == expected_sha,
            "size_bytes": fpath.stat().st_size,
        }

    # Reconciled biological & database denominators
    tracks = dict(cur.execute("SELECT host_track, COUNT(*) FROM host GROUP BY host_track").fetchall())
    gold_by_dir = dict(cur.execute("SELECT direction, COUNT(*) FROM gold_candidates GROUP BY direction").fetchall())
    gold_unique_hosts = cur.execute("SELECT COUNT(DISTINCT ensg) FROM gold_candidates").fetchone()[0]
    gold_overlap = cur.execute(
        "SELECT ensg, symbol FROM host WHERE ensg IN "
        "(SELECT ensg FROM gold_candidates WHERE direction='A') "
        "AND ensg IN (SELECT ensg FROM gold_candidates WHERE direction='B')"
    ).fetchall()
    ms_hosts = cur.execute("SELECT COUNT(*) FROM peptide WHERE is_ms_peptidein = 1").fetchone()[0]
    eif2ak3 = cur.execute("SELECT ensg, symbol, host_biotype, host_track FROM host WHERE symbol='EIF2AK3' ORDER BY ensg").fetchall()
    evo_tiers_all = dict(cur.execute("SELECT evo_tier, COUNT(*) FROM peptide GROUP BY evo_tier").fetchall())
    evo_tiers_gold = dict(
        cur.execute(
            "SELECT p.evo_tier, COUNT(DISTINCT p.ensg) FROM peptide p "
            "JOIN gold_candidates g ON p.ensg = g.ensg GROUP BY p.evo_tier"
        ).fetchall()
    )
    sentinel_vis_r = cur.execute("SELECT COUNT(*) FROM peptide WHERE vis_r = -9.0 OR vis_r < -1.0 OR vis_r > 1.0").fetchone()[0]
    null_vis_r = cur.execute("SELECT COUNT(*) FROM peptide WHERE vis_r IS NULL").fetchone()[0]
    underflow_fdr_zeros = cur.execute("SELECT COUNT(*) FROM top_axis WHERE bh_fdr = 0.0").fetchone()[0]
    gold_loops = cur.execute("SELECT COUNT(*) FROM feedback WHERE is_gold_pair = 1").fetchone()[0]
    tier1_pqtl_loci = cur.execute("SELECT COUNT(DISTINCT sep_ensg) FROM ukbppp_tier1_pqtl").fetchone()[0]
    tier1_pqtl_gold_loci = cur.execute("SELECT COUNT(DISTINCT sep_ensg) FROM ukbppp_tier1_pqtl WHERE is_gold = 1").fetchone()[0]
    organ_pair_totals = cur.execute("SELECT SUM(n_dirA), SUM(n_dirB), SUM(total) FROM organ_pair").fetchone()
    meta_dict = dict(cur.execute("SELECT key, value FROM metadata").fetchall())

    # Strict RFC-8259 check across all 12 JSON bundles
    json_bundles = sorted((REPO_DIR / "data").glob("*.json"))
    json_audit = {}
    total_json_bytes = 0
    for jf in json_bundles:
        b = jf.read_bytes()
        total_json_bytes += len(b)
        def _reject(c): raise ValueError(f"Non-RFC8259 token {c}")
        json.loads(b, parse_constant=_reject)
        json_audit[jf.name] = {"bytes": len(b), "rfc8259_strict": True}

    con.close()
    return {
        "sqlite_file_bytes": db_path.stat().st_size,
        "total_json_bytes": total_json_bytes,
        "n_json_bundles": len(json_bundles),
        "user_version": user_ver,
        "integrity_check": integrity[0][0],
        "foreign_key_violations": len(fk_check),
        "n_tables": len(tables),
        "n_views": len(views),
        "n_explicit_indexes": len(explicit_indexes),
        "table_counts": table_counts,
        "view_counts": view_counts,
        "provenance_sha256": prov_checks,
        "host_tracks": tracks,
        "gold_by_direction": gold_by_dir,
        "gold_unique_hosts": gold_unique_hosts,
        "gold_bidirectional_overlap": gold_overlap,
        "ms_peptidein_hosts": ms_hosts,
        "eif2ak3_disambiguation": eif2ak3,
        "evo_tiers_all": evo_tiers_all,
        "evo_tiers_gold": evo_tiers_gold,
        "sentinel_vis_r_leaks": sentinel_vis_r,
        "null_vis_r_count": null_vis_r,
        "underflow_fdr_zeros_in_top_axis": underflow_fdr_zeros,
        "feedback_gold_pairs": gold_loops,
        "tier1_pqtl_unique_loci": tier1_pqtl_loci,
        "tier1_pqtl_gold_loci": tier1_pqtl_gold_loci,
        "organ_pair_sums": {"dirA": organ_pair_totals[0], "dirB": organ_pair_totals[1], "total": organ_pair_totals[2]},
        "metadata": meta_dict,
        "json_bundles": json_audit,
    }


def make_unindexed_db(src_db: Path, dst_db: Path) -> int:
    shutil.copy2(src_db, dst_db)
    con = sqlite3.connect(dst_db)
    idxs = [
        r[0]
        for r in con.execute(
            "SELECT name FROM sqlite_master WHERE type='index' AND name NOT LIKE 'sqlite_autoindex_%'"
        ).fetchall()
    ]
    for idx in idxs:
        con.execute(f'DROP INDEX "{idx}"')
    con.execute("VACUUM")
    con.commit()
    con.close()
    return len(idxs)


def run_query_benchmarks(n_iters: int = 250) -> dict:
    src_db = REPO_DIR / "pepatlas.sqlite"
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        idx_db = td_path / "pepatlas_indexed.sqlite"
        noidx_db = td_path / "pepatlas_unindexed.sqlite"
        shutil.copy2(src_db, idx_db)
        n_dropped = make_unindexed_db(src_db, noidx_db)

        queries = [
            (
                "Q1_Host_Symbol_Lookup",
                "Case-insensitive symbol lookup (EIF2AK3 disambiguation)",
                "SELECT h.ensg, h.symbol, h.host_track, p.orf_id, p.sep_score FROM host h JOIN peptide p ON h.ensg=p.ensg WHERE h.symbol='EIF2AK3'",
            ),
            (
                "Q2_Gold_DirA_Filter",
                "Track-A Gold Cardio->GI axes ranked by BH-FDR",
                "SELECT symbol, orf_id, src, tgt, partial_r, bh_fdr FROM gold_candidates WHERE direction='A' AND bh_fdr < 0.01 ORDER BY bh_fdr ASC",
            ),
            (
                "Q3_Gold_pQTL_Join",
                "3-table Gold SEP x UKB-PPP Tier-1 pQTL join",
                "SELECT g.symbol, g.direction, g.src, g.tgt, q.rsID, q.target_protein, q.beta, q.neg_log10_p "
                "FROM gold_candidates g JOIN ukbppp_tier1_pqtl q ON g.ensg = q.sep_ensg ORDER BY q.neg_log10_p DESC",
            ),
            (
                "Q4_Tissue_TopExpr",
                "Top 25 Heart_LV expressed soluble micropeptides (17,612 rows)",
                "SELECT h.symbol, p.evo_tier, e.median_tpm FROM expression e JOIN host h ON e.ensg=h.ensg "
                "JOIN peptide p ON e.ensg=p.ensg WHERE e.tissue='Heart_LV' ORDER BY e.median_tpm DESC LIMIT 25",
            ),
            (
                "Q5_Feedback_Gold_Loops",
                "Gold-Gold bidirectional feedback loops via view",
                "SELECT cardio_organ, digestive_organ, cardio_sep_symbol, digestive_sep_symbol, r_coupled_partial, fdr_bh "
                "FROM feedback_details WHERE is_gold_pair=1 AND fdr_bh < 1e-4 ORDER BY fdr_bh ASC",
            ),
            (
                "Q6_Chromatin_Plasma_Bridge",
                "Module 15 three-way BivProm2 x ENCODE x plasma join",
                "SELECT b.symbol, b.heart_chromatin_state, b.liver_chromatin_state, b.n_pop_domains, p.evo_tier, p.sep_score "
                "FROM evoregen_threeway_bridge b JOIN peptide p ON b.ensg=p.ensg ORDER BY b.n_pop_domains DESC",
            ),
            (
                "Q7_Clinical_Cohort_Rank",
                "Multi-cohort clinical dysregulation filter (DCM_ICM_LV_64, 11,322 rows)",
                "SELECT h.symbol, c.cohort, c.log2fc FROM clinical c JOIN host h ON c.ensg=h.ensg "
                "WHERE c.cohort='DCM_ICM_LV_64' AND ABS(c.log2fc) >= 0.5 ORDER BY ABS(c.log2fc) DESC",
            ),
            (
                "Q8_SingleCell_Endothelial",
                "Cardiac endothelial niche top-25 query across 7,284 profiles",
                "SELECT h.symbol, cp.cell_type, cp.value FROM cell_profile cp JOIN host h ON cp.ensg=h.ensg "
                "WHERE cp.cell_type='cardiac endothelial cell' ORDER BY cp.value DESC LIMIT 25",
            ),
        ]

        # JSON scan equivalents for cold+parse comparison
        json_paths = {
            "atlas": REPO_DIR / "data/evocardiogi_atlas_v1.json",
            "mod14": REPO_DIR / "data/mod14_ukbppp_plasma_pqtl_v2_2.json",
            "mod15": REPO_DIR / "data/mod15_evoregen_chromatin_v2_3.json",
        }
        # Measure JSON cold parse time (20 runs)
        json_parse_times_ms = {}
        for k, jp in json_paths.items():
            ts = []
            for _ in range(20):
                t0 = time.perf_counter()
                json.loads(jp.read_bytes())
                ts.append((time.perf_counter() - t0) * 1000.0)
            json_parse_times_ms[k] = {
                "median_ms": round(statistics.median(ts), 3),
                "p95_ms": round(sorted(ts)[int(0.95 * len(ts))], 3),
                "size_bytes": jp.stat().st_size,
                "size_mb_si": round(jp.stat().st_size / 1e6, 2),
                "size_mib": round(jp.stat().st_size / (1024.0 * 1024.0), 2),
            }

        con_idx = sqlite3.connect(idx_db)
        con_no = sqlite3.connect(noidx_db)

        results = []
        for qid, desc, sql in queries:
            # Verify identical row counts and warm caches
            r1 = con_idx.execute(sql).fetchall()
            r2 = con_no.execute(sql).fetchall()
            assert len(r1) == len(r2), f"Row mismatch on {qid}: {len(r1)} vs {len(r2)}"

            plan_idx = " | ".join(r[3] for r in con_idx.execute(f"EXPLAIN QUERY PLAN {sql}").fetchall())
            plan_no = " | ".join(r[3] for r in con_no.execute(f"EXPLAIN QUERY PLAN {sql}").fetchall())

            t_idx = []
            for _ in range(n_iters):
                t0 = time.perf_counter()
                con_idx.execute(sql).fetchall()
                t_idx.append((time.perf_counter() - t0) * 1000.0)

            t_no = []
            for _ in range(n_iters):
                t0 = time.perf_counter()
                con_no.execute(sql).fetchall()
                t_no.append((time.perf_counter() - t0) * 1000.0)

            med_idx = statistics.median(t_idx)
            p95_idx = sorted(t_idx)[int(0.95 * len(t_idx))]
            med_no = statistics.median(t_no)
            p95_no = sorted(t_no)[int(0.95 * len(t_no))]
            speedup = med_no / med_idx if med_idx > 0 else 1.0

            uses_sec_idx = (plan_idx != plan_no) and ("USING INDEX" in plan_idx.upper() or "USING COVERING INDEX" in plan_idx.upper())
            results.append({
                "qid": qid,
                "description": desc,
                "n_rows": len(r1),
                "indexed_median_ms": round(med_idx, 4),
                "indexed_p95_ms": round(p95_idx, 4),
                "unindexed_median_ms": round(med_no, 4),
                "unindexed_p95_ms": round(p95_no, 4),
                "speedup_x": round(speedup, 2),
                "uses_secondary_index": uses_sec_idx,
                "plan_indexed": plan_idx,
                "plan_unindexed": plan_no,
            })

        con_idx.close()
        con_no.close()

        # Measure full deterministic rebuild.py runtime (5 runs in temp mirror)
        rebuild_dir = td_path / "rebuild_sandbox"
        (rebuild_dir / "data").mkdir(parents=True)
        for fn in [
            "evocardiogi_atlas_v1.json",
            "mod14_ukbppp_plasma_pqtl_v2_2.json",
            "mod15_evoregen_chromatin_v2_3.json",
        ]:
            shutil.copy2(REPO_DIR / "data" / fn, rebuild_dir / "data" / fn)
        shutil.copy2(REPO_DIR / "rebuild.py", rebuild_dir / "rebuild.py")
        rebuild_times_ms = []
        for _ in range(5):
            t0 = time.perf_counter()
            p = subprocess.run([sys.executable, str(rebuild_dir / "rebuild.py")], capture_output=True, text=True, check=True)
            rebuild_times_ms.append((time.perf_counter() - t0) * 1000.0)

        # Measure Node.js checks.cjs full regression suite runtime (3 runs)
        checks_times_ms = []
        for _ in range(3):
            t0 = time.perf_counter()
            subprocess.run(["node", str(REPO_DIR / "checks.cjs")], capture_output=True, text=True, check=True)
            checks_times_ms.append((time.perf_counter() - t0) * 1000.0)

        node_ver = subprocess.run(["node", "--version"], capture_output=True, text=True).stdout.strip()
        return {
            "environment": {
                "os": f"{platform.system()} {platform.release()}",
                "machine": platform.machine(),
                "python_version": platform.python_version(),
                "sqlite_version": sqlite3.sqlite_version,
                "node_version": node_ver,
                "cache_state": "warm persistent connection (250 iters) vs repeated full-file JSON parse (20 iters)",
            },
            "n_iters": n_iters,
            "n_indexes_dropped_for_baseline": n_dropped,
            "indexed_db_bytes": idx_db.stat().st_size,
            "indexed_db_mb_si": round(idx_db.stat().st_size / 1e6, 2),
            "unindexed_db_bytes": noidx_db.stat().st_size,
            "unindexed_db_mb_si": round(noidx_db.stat().st_size / 1e6, 2),
            "index_overhead_pct": round(100.0 * (idx_db.stat().st_size - noidx_db.stat().st_size) / noidx_db.stat().st_size, 2),
            "queries": results,
            "json_cold_parse_ms": json_parse_times_ms,
            "rebuild_py_median_ms": round(statistics.median(rebuild_times_ms), 1),
            "rebuild_py_runs_ms": [round(x, 1) for x in rebuild_times_ms],
            "checks_cjs_median_ms": round(statistics.median(checks_times_ms), 1),
            "checks_cjs_runs_ms": [round(x, 1) for x in checks_times_ms],
        }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="EvoCardioGI-PepAtlas Integrity & SQLite Benchmark")
    ap.add_argument("--repo-dir", type=str, default=None, help="Path to repository containing pepatlas.sqlite")
    args = ap.parse_args()
    if args.repo_dir:
        REPO_DIR = resolve_repo_dir(args.repo_dir)
    audit = run_integrity_audit()
    perf = run_query_benchmarks(n_iters=250)
    out = {"integrity_audit": audit, "sqlite_benchmark": perf}
    out_file = OUT_DIR / "bench1_2_integrity_and_sqlite.json"
    out_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_file}")
    print(f"Env: {perf['environment']['os']} ({perf['environment']['machine']}) | Py {perf['environment']['python_version']} | SQLite {perf['environment']['sqlite_version']} | Node {perf['environment']['node_version']}")
    print(f"SQLite: {audit['sqlite_file_bytes']/1e6:.2f} MB SI ({perf['index_overhead_pct']}% idx overhead) | {audit['n_tables']} tables, {audit['n_views']} views, {audit['n_explicit_indexes']} indexes | integrity={audit['integrity_check']} | fk_violations={audit['foreign_key_violations']}")
    print(f"Hosts: {audit['host_tracks']} | Gold dir: {audit['gold_by_direction']} (unique={audit['gold_unique_hosts']}, overlap={audit['gold_bidirectional_overlap']})")
    print(f"Provenance SHA-256 all match: {all(v['match'] for v in audit['provenance_sha256'].values())}")
    print(f"rebuild.py median: {perf['rebuild_py_median_ms']} ms | checks.cjs median: {perf['checks_cjs_median_ms']} ms")
    print(f"JSON parse (atlas v1, {perf['json_cold_parse_ms']['atlas']['size_mb_si']} MB SI): {perf['json_cold_parse_ms']['atlas']['median_ms']} ms")
    print("\nQuery Latency Benchmark (250 iters):")
    for q in perf["queries"]:
        print(f"  {q['qid']:28s} rows={q['n_rows']:3d} | idx={q['indexed_median_ms']:.4f} ms (p95 {q['indexed_p95_ms']:.4f}) vs noidx={q['unindexed_median_ms']:.4f} ms | {q['speedup_x']:5.2f}x | sec_idx={q['uses_secondary_index']}")
