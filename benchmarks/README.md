# EvoCardioGI-PepAtlas v2.3.0 — ISMB/ECCB 2027 Benchmarks & Python CLI

Reproducible systems, external empirical Swiss-Prot microprotein validation, biophysical scanner, and four-tier UKB-PPP pQTL / ENCODE chromatin audit suite accompanying the **ISMB/ECCB 2027 Proceedings** (*Bioinformatics*) manuscript:

> *EvoCardioGI-PepAtlas: a zero-backend relational platform, audited secretome triage engine, and four-tier pQTL confounding firewall for cardiovascular--gastrointestinal micropeptides*

## Contents

- `pepatlas_scanner.py` — Zero-dependency Python CLI mirror of `analysis.js::evaluateOneSequence` (v2.3.0), verified to **100.0% bit-exact JavaScript--Python parity (1,258/1,258)** via aligned left-to-right IEEE-754 summation. Supports positional or `--fasta`, `--out-json`/`--json-out`, `--out-csv`/`--csv-out`, and custom `--kd8`/`--kd19` thresholds.
- `test_pepatlas_scanner.py` — 9-test unit & CLI regression suite covering all four gates, DNA/RNA translation, near-cognate `CTG` fallback, multi-record FASTA parsing, CLI invocation, and database/parity assertions.
- `bench1_2_integrity_and_sqlite.py` — SQLite integrity (`PRAGMA integrity_check`, `foreign_key_check`), SHA-256 provenance check, RFC-8259 JSON hygiene, deterministic `rebuild.py` timing, and 8-query warm-cache indexed vs. unindexed SQLite latency benchmarks (250 iterations/query, reporting `+40.4%` index footprint and small-table slowdowns transparently).
- `bench3_scanner_eval.py` — Symmetric-warmup JS/Python parity & throughput audit, **independent empirical benchmark on 1,269 reviewed human Swiss-Prot microproteins (24--140 aa)** (`external_swissprot_microproteins.json`: 500 soluble SPs [499 cleavage sites], 243 single-pass TM, 47 Mito mTP, 479 cytosolic/nuclear), unconditioned `n=960` classical SP stress tests with 95% CIs, TM cleavage-shift leakage audit, nested 5-fold CV Youden's $J$ sweep, and global 15-test BH-FDR kinome SLiM null audit.
- `bench4_multiomics_stats.py` — Upgraded **four-tier UKB-PPP 54k pQTL firewall (v2.3.1)** (deduplicating `DLEU1`/`DLEU2` and quarantining 22 Tier-2b distal *cis*-enhancer hub rows at `FUT8`/`CEBPB` to isolate 33 strict unique *trans*-pQTLs across 16 loci, plus `dist_to_sorf_bp` proximity audit), complete 36-test UKB-PPP permutation BH-FDR matrix, 46-track ENCODE peak-yield audit with within-organ Track-A vs. Track-B Fisher controls, and full 36-pair XGBoost transfer summary.
- `run_all_benchmarks.py` — One-click verification runner executing all unit tests and Benchmarks 1--4 end-to-end.

## Quickstart

Requires Python >= 3.10 (`numpy`, `scipy`, `scikit-learn`, `statsmodels`) and Node.js >= 18. All scripts automatically locate `pepatlas.sqlite` in the parent repository root or via `--repo-dir` / `PEPATLAS_REPO_DIR` with zero hardcoded paths and zero external network downloads required.

```bash
# 1. Screen a FASTA file with the standalone Four-Gate Python CLI (both styles supported)
python3 pepatlas_scanner.py input_orfs.fa --out-json results.json
python3 pepatlas_scanner.py --fasta input_orfs.fa --json-out results.json --csv-out results.csv

# 2. Run all unit tests and ISMB/ECCB 2027 quantitative benchmarks
PEPATLAS_REPO_DIR=/path/to/evocardiogi-pepatlas.github.io python3 run_all_benchmarks.py
```

## License

MIT License (matching [EvoCardioGI-PepAtlas](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io), Zenodo archive DOI: `10.5281/zenodo.25233980`).
