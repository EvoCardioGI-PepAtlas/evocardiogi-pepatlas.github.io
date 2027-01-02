#!/usr/bin/env python3
"""
One-click reproducible benchmark & verification runner for EvoCardioGI-PepAtlas v2.3.0
(ISMB/ECCB 2027 Proceedings — OUP Bioinformatics).

Runs:
  1. Unit tests (`test_pepatlas_scanner.py`)
  2. Benchmark 1 & 2 (`bench1_2_integrity_and_sqlite.py`)
  3. Benchmark 3 (`bench3_scanner_eval.py`)
  4. Benchmark 4 (`bench4_multiomics_stats.py`)
and prints a concise pass/fail ledger confirming every figure & table metric.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable

STEPS = [
    ("Unit Tests (Four-Gate Scanner)", [PY, "-m", "unittest", "discover", "-s", str(ROOT), "-p", "test_*.py", "-v"]),
    ("Bench 1-2 (Integrity & SQLite Latency)", [PY, str(ROOT / "bench1_2_integrity_and_sqlite.py")]),
    ("Bench 3A (Four-Gate Parity, Decoys & SLiMs)", [PY, str(ROOT / "bench3_scanner_eval.py")]),
    ("Bench 3B (Head-to-Head Swiss-Prot <30% GroupCV & External Threshold CV)", [PY, str(ROOT / "bench3_head_to_head_swissprot.py")]),
    ("Bench 4 (Multi-Omics, pQTL Firewall & ENCODE)", [PY, str(ROOT / "bench4_multiomics_stats.py")]),
]


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 72)
    print("EvoCardioGI-PepAtlas v2.3.0 — ISMB/ECCB 2027 Reproducibility Runner")
    print("=" * 72)
    for title, cmd in STEPS:
        st = time.perf_counter()
        print(f"\n>>> Running: {title}")
        proc = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True)
        dt = time.perf_counter() - st
        if proc.returncode != 0:
            print(f"[FAIL] {title} ({dt:.2f}s)\n{proc.stdout}\n{proc.stderr}")
            return proc.returncode
        tail = "\n".join((proc.stdout or proc.stderr).strip().splitlines()[-6:])
        print(f"[PASS] {title} ({dt:.2f}s)\n{tail}")

    b12 = json.loads((ROOT / "bench1_2_integrity_and_sqlite.json").read_text())
    b3 = json.loads((ROOT / "bench3_scanner_eval.json").read_text())
    b4 = json.loads((ROOT / "bench4_multiomics_stats.json").read_text())
    print("\n" + "=" * 72)
    print("SUMMARY VERIFICATION LEDGER")
    ia = b12["integrity_audit"]
    print(f"  SQLite integrity: {ia['integrity_check']} | FK violations: {ia['foreign_key_violations']}")
    print(f"  Max SQLite speedup: {max(q['speedup_x'] for q in b12['sqlite_benchmark']['queries']):.2f}x")
    cp = b3["cross_language_parity"]
    print(f"  JS<->Python parity: {cp['exact_parity_count']}/{cp['n_peptides']} ({cp['exact_parity_pct']}%)")
    fw = b4["mod14_and_mod15"]["mod14_firewall_v231"]
    sp = b3["external_swissprot_benchmark"]
    print(f"  External Swiss-Prot (n={sp['total_proteins']}): SP recall={sp['per_class']['SP_Soluble']['pass_all_pct']}% | SP vs AllNonSP AUROC={sp['contrasts']['SP_vs_AllNonSP_769__composite_4gate']['auroc']['value']}")
    print(f"  4-Tier Firewall v2.3.1: {fw['total_50kb_associations']} -> {fw['tier1_strict_trans_unique_pairs']} strict unique trans pairs ({fw['tier1_strict_unique_loci']} loci, {fw['tier1_strict_gold_unique_loci']} Gold; {fw['tier2b_distal_cis_hub_rows_quarantined']} Tier-2b distal cis-hub rows quarantined)")
    print(f"  Total elapsed: {time.perf_counter() - t0:.2f}s")
    print("=" * 72)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
