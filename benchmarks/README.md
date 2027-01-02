# EvoCardioGI-PepAtlas (v2.3) — ISMB/ECCB 2027 Benchmarks & Python CLI

Reproducible systems, external empirical Swiss-Prot microprotein validation, homology-clustered secretome baselines, four-tier UKB-PPP pQTL confounding firewall, live GTEx v8/v10 *cis*-eQTL verification, and ENCODE chromatin audit suite accompanying the **ISMB/ECCB 2027 Proceedings** (*Bioinformatics*) manuscript:

> *EvoCardioGI-PepAtlas: an evidence-integrated atlas of candidate cardiovascular--gastrointestinal micropeptides*

## Contents

- `pepatlas_scanner.py` — Zero-dependency Python CLI mirror of `analysis.js::evaluateOneSequence` (v2.3), verified to **100.0% bit-exact JavaScript--Python parity (1,258/1,258)** via aligned left-to-right IEEE-754 summation. Supports positional or `--fasta`, `--out-json`/`--json-out`, `--out-csv`/`--csv-out`, and custom `--kd8`/`--kd19` thresholds.
- `test_pepatlas_scanner.py` — 9-test unit & CLI regression suite covering all four gates, DNA/RNA translation, near-cognate `CTG` fallback, multi-record FASTA parsing, CLI invocation, and database/parity assertions.
- `bench1_2_integrity_and_sqlite.py` — SQLite integrity (`PRAGMA integrity_check`, `foreign_key_check`), SHA-256 provenance check, RFC-8259 JSON hygiene, deterministic `rebuild.py` timing, and 8-query warm-cache indexed vs. unindexed SQLite latency benchmarks (250 iterations/query, transparently reporting `+40.4%` index footprint and small-table queries).
- `bench3_scanner_eval.py` — Symmetric-warmup JS/Python parity & throughput audit, **independent empirical benchmark on 1,269 reviewed human Swiss-Prot microproteins (24--140 aa)** (`external_swissprot_microproteins.json`: 500 soluble SPs [499 cleavage sites], 243 single-pass TM, 47 Mito mTP, 479 cytosolic/nuclear), unconditioned `n=960` classical SP synthetic stress tests with 95% CIs, TM cleavage-shift leakage audit, and global 15-test BH-FDR kinome SLiM null audit.
- `bench3_head_to_head_swissprot.py` -> `bench3_head_to_head_swissprot1269.csv` & `bench3_external_threshold_cv.json` — Head-to-head comparison of Four-Gate against zero-parameter ablations (von Heijne cleavage only, KD8 h-core only, Gate 1+2 without TM filter) and supervised baselines (15-feature N-h-c Logistic Regression, 75-feature Random Forest, and Gradient Boosting) evaluated under **CD-HIT-style `<30%` global alignment identity + HGNC paralog-family `StratifiedGroupKFold` 5-fold CV** (617 clusters), paired bootstrap $\Delta$AUROC 95% CIs, and pre-truncation-free external Swiss-Prot $(\theta_8, \theta_{19})$ 5-fold threshold calibration.
- `bench4_multiomics_stats.py` -> `bench4_multiomics_stats.json` — Four-tier UKB-PPP 54k pQTL firewall (deduplicating `DLEU1`/`DLEU2`, quarantining 22 Tier-2b distal *cis*-enhancer hub rows at `FUT8`/`CEBPB`, flagging `8/33` rare `MAF < 0.5%` Tier-1 variants, and auditing `dist_to_sorf_bp` vs. `dist_to_nearest_pc_bp`), 36-test UKB-PPP permutation BH-FDR matrix, 46-track ENCODE peak-yield audit with Track-A vs. Track-B Fisher controls, TPM-matched Yanai $\tau$ control, dyadic organ/cohort permutation checks, and 36-pair XGBoost transfer summary.
- `bench4_gtex_ciseqtl_tier1.csv` & `bench4_gtex_neighbor_coding_negcontrol.csv` — Live GTEx Portal API V2 (`gtex_v8` and `gtex_v10`) exact-variant host *cis*-eQTL verification across all 8 strict Gold Tier-1 loci (plus quarantined `LINC01270` internal control) paired with exact-variant GTEx v8/v10 *cis*-eQTL negative controls across 23 neighboring protein-coding genes (`HOXD3/4/8/9/10/11/13`, `MTX2`, `KCNRG`, `TRIM13`, `SPRYD7`, `KPNA3`, `RNASEH2B`, `POU5F1B`, `MYC`, `DLK1`, `RTL1`, `DIO3`, `SOX9`, `SLC39A11`, `UQCRFS1`, `PRKCQ`, `CEBPB`).
- `run_all_benchmarks.py` — One-click verification runner executing unit tests and Benchmarks 1--4 end-to-end.

## Quickstart

Requires Python >= 3.10 (`numpy`, `pandas`, `scipy`, `scikit-learn`, `statsmodels`) and Node.js >= 18. All local scripts automatically locate `pepatlas.sqlite` in the parent repository root or via `--repo-dir` / `PEPATLAS_REPO_DIR` with zero hardcoded paths and zero external network downloads required.

```bash
# 1. Screen a FASTA file with the standalone Four-Gate Python CLI
python3 pepatlas_scanner.py input_orfs.fa --out-json results.json
python3 pepatlas_scanner.py --fasta input_orfs.fa --json-out results.json --csv-out results.csv

# 2. Run all unit tests and ISMB/ECCB 2027 quantitative benchmarks
PEPATLAS_REPO_DIR=/path/to/evocardiogi-pepatlas.github.io python3 run_all_benchmarks.py
```

## License

MIT License (matching [EvoCardioGI-PepAtlas](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io), Zenodo archive DOI: `10.5281/zenodo.25233980`).
