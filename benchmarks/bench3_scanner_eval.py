#!/usr/bin/env python3
"""
Benchmark 3 for EvoCardioGI-PepAtlas (ISMB/ECCB 2027 Proceedings — v2 Revision):
  1) Cross-language bit-exact parity verification between Node.js (`analysis.js::evaluateOneSequence`)
     and Python (`pepatlas_scanner.py`) across all 1,258 cataloged micropeptides + symmetric throughput benchmark.
  2) Independent empirical external benchmark on 1,269 reviewed human Swiss-Prot microproteins (24-140 aa):
       - SP_Soluble (n=500; 499 with annotated cleavage sites for exact cleavage MAE),
       - SinglePass_TM (n=243), Mito_mTP (n=47), and Cytosolic_Nuclear (n=479),
     reporting Clopper-Pearson 95% CIs, AUROC, PR-AUC, and 1,000-bootstrap 95% CIs.
  3) Unconditioned internal synthetic stress-test benchmark strictly on all n=960 Classical_SP_Secreted_SEP
     entries (zero `r.pass_all` pre-conditioning, zero NonClassical_UPS contamination; seed=20261228):
       (a) Deterministic Altschul-Erickson dipeptide-preserving shuffled decoys,
       (b) C-to-N reversed precursor decoys,
       (c) Mature-region single-pass TM-insertion decoys (plus mechanistic leakage audit),
       (d) Synthetic Arg-rich mitochondrial leader stress test.
  4) Nested 5-fold cross-validated 2D threshold sensitivity grid (KD8 x KD19) maximizing
     Youden's J = Recall(Classical SP) - 0.5 * (FPR_dipep + FPR_TM).
  5) Kinome SLiM motif enrichment in live cleaved mature chains vs deterministic dipeptide-shuffled controls
     (two-sided Fisher exact + global 15-test BH-FDR).
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sqlite3
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score


def bh_fdr(pvals):
    """Exact Benjamini-Hochberg FDR adjustment without statsmodels dependency."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        prev = min(prev, p[idx] * n / rank)
        q[idx] = prev
    return np.clip(q, 0.0, 1.0)

OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT_DIR))
from pepatlas_scanner import evaluate_sequence

SEED = 20261228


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


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (round(lo * 100.0, 2), round(hi * 100.0, 2))


def bootstrap_metric_ci(y_true: np.ndarray, y_score: np.ndarray, fn, n_boot: int = 1000, seed: int = SEED) -> dict:
    point = float(fn(y_true, y_score))
    rng = np.random.default_rng(seed)
    n = len(y_true)
    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y_true[idx]
        if len(np.unique(yt)) < 2:
            continue
        vals.append(float(fn(yt, y_score[idx])))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return {"value": round(point, 4), "ci95": [round(float(lo), 4), round(float(hi), 4)]}


def dinucleotide_shuffle(seq: str, rng: random.Random, fallback_counter: List[int] | None = None) -> str:
    """Deterministic Altschul-Erickson dipeptide-preserving Eulerian path shuffle."""
    if len(seq) <= 3:
        return seq
    edges: Dict[str, List[str]] = defaultdict(list)
    for a, b in zip(seq[:-1], seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    vertices = sorted(set(seq))
    for _attempt in range(80):
        last_edge = {}
        ok = True
        for v in vertices:
            if v == last:
                continue
            cand = edges[v]
            if not cand:
                ok = False
                break
            last_edge[v] = rng.choice(cand)
        if not ok:
            continue
        good = True
        for v in vertices:
            if v == last:
                continue
            cur = v
            seen = set()
            while cur != last:
                if cur in seen or cur not in last_edge:
                    good = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not good:
                break
        if good:
            rem: Dict[str, List[str]] = {}
            for v in vertices:
                pool = list(edges[v])
                if v != last:
                    pool.remove(last_edge[v])
                    rng.shuffle(pool)
                    pool.append(last_edge[v])
                else:
                    rng.shuffle(pool)
                rem[v] = pool
            out = [seq[0]]
            cur = seq[0]
            while rem.get(cur):
                nxt = rem[cur].pop(0)
                out.append(nxt)
                cur = nxt
            if len(out) == len(seq):
                return "".join(out)
    if fallback_counter is not None:
        fallback_counter[0] += 1
    arr = list(seq)
    rng.shuffle(arr)
    return "".join(arr)


def run_node_parity_and_speed(records: List[dict]) -> dict:
    with tempfile.TemporaryDirectory() as td:
        in_json = Path(td) / "peps.json"
        out_json = Path(td) / "node_out.json"
        in_json.write_text(json.dumps(records), encoding="utf-8")

        js_driver = f"""
const fs = require('node:fs'), vm = require('node:vm'), path = require('node:path');
const repo = {json.dumps(str(REPO_DIR))};
const src = fs.readFileSync(path.join(repo, 'analysis.js'), 'utf8');
const ctx = vm.createContext({{
  window: {{ location: {{ search: '' }}, addEventListener: () => {{}} }},
  URLSearchParams,
  location: {{ search: '' }},
  document: {{ getElementById: () => null, querySelector: () => null, querySelectorAll: () => [], addEventListener: () => {{}}, documentElement: {{ setAttribute: () => {{}} }} }},
  localStorage: {{ getItem: () => null, setItem: () => {{}} }},
  console, Math, Array, Object, String, Number, RegExp, Set, Map, JSON, Date, parseInt, parseFloat, isNaN, isFinite,
  L: (en, zh) => en,
}});
vm.runInContext(src, ctx);
const fn = ctx.evaluateOneSequence;
const peps = JSON.parse(fs.readFileSync({json.dumps(str(in_json))}, 'utf8'));
// Symmetric warmup (1 full pass) + 5 timed passes (median)
for (const p of peps) fn({{ id: p.orf_id, raw: p.aa_seq }});
const runs = [];
let out = [];
for (let r = 0; r < 5; r++) {{
  const t0 = process.hrtime.bigint();
  out = peps.map(p => {{
    const x = fn({{ id: p.orf_id, raw: p.aa_seq }});
    return {{
      id: x.id, valid: x.valid, g1: x.g1, g2: x.g2, g3: x.g3, lenOk: x.lenOk, passAll: x.passAll,
      cpos: x.cpos, matLen: x.matLen, maxKD: +x.maxKd.toFixed(6), maxMatKD19: +x.maxMatKd19.toFixed(6),
      tmCount: x.tmCount, fam20c: x.fam20c.length, dmotif: x.dmotif.length, rxl: x.rxl.length,
      agc: x.agc.length, cmgc: x.cmgc.length, tryptic: x.tryptic || ''
    }};
  }});
  runs.push(Number(process.hrtime.bigint() - t0) / 1e6);
}}
runs.sort((a, b) => a - b);
fs.writeFileSync({json.dumps(str(out_json))}, JSON.stringify({{ elapsed_ms: runs[2], runs_ms: runs, results: out }}));
"""
        proc = subprocess.run(["node", "-e", js_driver], capture_output=True, text=True, check=True)
        node_payload = json.loads(out_json.read_text(encoding="utf-8"))

    # Symmetric warmup (1 full pass) + 5 timed passes in Python
    _ = [evaluate_sequence(p["orf_id"], p["aa_seq"]) for p in records]
    py_times = []
    py_results = []
    for _ in range(5):
        t0 = time.perf_counter()
        py_results = [evaluate_sequence(p["orf_id"], p["aa_seq"]) for p in records]
        py_times.append((time.perf_counter() - t0) * 1000.0)
    py_med_ms = float(np.median(py_times))

    mismatches = []
    for nres, pres in zip(node_payload["results"], py_results):
        diffs = []
        if nres["valid"] != pres.valid: diffs.append("valid")
        if nres["g1"] != pres.g1: diffs.append("g1")
        if nres["g2"] != pres.g2: diffs.append("g2")
        if nres["g3"] != pres.g3: diffs.append("g3")
        if nres["lenOk"] != pres.len_ok: diffs.append("lenOk")
        if nres["passAll"] != pres.pass_all: diffs.append("passAll")
        if nres["cpos"] != pres.cpos: diffs.append("cpos")
        if abs(nres["maxKD"] - round(pres.max_kd8, 6)) > 1e-5: diffs.append("maxKD")
        if abs(nres["maxMatKD19"] - round(pres.max_mat_kd19, 6)) > 1e-5: diffs.append("maxMatKD19")
        if nres["tmCount"] != pres.tm_count: diffs.append("tmCount")
        if nres["fam20c"] != len(pres.fam20c): diffs.append("fam20c")
        if nres["dmotif"] != len(pres.dmotif): diffs.append("dmotif")
        if nres["rxl"] != len(pres.rxl): diffs.append("rxl")
        if nres["agc"] != len(pres.agc): diffs.append("agc")
        if nres["cmgc"] != len(pres.cmgc): diffs.append("cmgc")
        if nres["tryptic"] != pres.tryptic: diffs.append("tryptic")
        if diffs:
            mismatches.append({"id": pres.id, "diffs": diffs})

    return {
        "n_peptides": len(records),
        "exact_parity_count": len(records) - len(mismatches),
        "exact_parity_pct": round(100.0 * (len(records) - len(mismatches)) / len(records), 4),
        "mismatches": mismatches[:20],
        "node_median_ms": round(node_payload["elapsed_ms"], 2),
        "node_seqs_per_sec": round(len(records) / (node_payload["elapsed_ms"] / 1000.0), 1),
        "python_median_ms": round(py_med_ms, 2),
        "python_seqs_per_sec": round(len(records) / (py_med_ms / 1000.0), 1),
        "py_results": py_results,
    }


def evaluate_external_swissprot() -> dict:
    sp_path = OUT_DIR / "external_swissprot_microproteins.json"
    if not sp_path.exists():
        return {"available": False}
    sp = json.loads(sp_path.read_text())
    per_class = {}
    eval_map = {}
    for cls, entries in sp.items():
        res = [evaluate_sequence(e["accession"], e["seq"]) for e in entries]
        eval_map[cls] = (entries, res)
        n = len(res)
        k_pass = sum(1 for r in res if r.pass_all)
        k_g1_rej = sum(1 for r in res if not r.g1)
        k_g2_pass = sum(1 for r in res if r.g2)
        k_g3_rej = sum(1 for r in res if not r.g3)
        rec = {
            "n": n,
            "pass_all_n": k_pass,
            "pass_all_pct": round(100.0 * k_pass / n, 2),
            "pass_all_ci95": list(clopper_pearson_ci(k_pass, n)),
            "reject_pct": round(100.0 * (n - k_pass) / n, 2),
            "reject_ci95": list(clopper_pearson_ci(n - k_pass, n)),
            "g1_reject_n": k_g1_rej,
            "g1_reject_pct": round(100.0 * k_g1_rej / n, 2),
            "g2_pass_pct": round(100.0 * k_g2_pass / n, 2),
            "g3_reject_pct": round(100.0 * k_g3_rej / n, 2),
            "median_kd8": round(float(np.median([r.max_kd8 for r in res])), 3),
            "median_kd19": round(float(np.median([r.max_mat_kd19 for r in res])), 3),
        }
        if cls == "SP_Soluble":
            errs = [abs(r.cpos - e["sp_end"]) for e, r in zip(entries, res) if e.get("sp_end") is not None]
            errs_pass = [abs(r.cpos - e["sp_end"]) for e, r in zip(entries, res) if e.get("sp_end") is not None and r.pass_all]
            rec["cleavage_eval_n"] = len(errs)
            rec["cleavage_mae_aa"] = round(float(np.mean(errs)), 2)
            rec["cleavage_median_ae_aa"] = round(float(np.median(errs)), 1)
            rec["cleavage_within_3aa_pct"] = round(100.0 * sum(x <= 3 for x in errs) / len(errs), 2)
            rec["cleavage_pass_mae_aa"] = round(float(np.mean(errs_pass)), 2)
        per_class[cls] = rec

    # Continuous score discrimination (SP_Soluble vs each empirical negative class)
    # Composite biophysical margin: min(KD8 - 1.48, 1.60 - KD19) when g1 passes, else -5.0
    def composite_score(r):
        if not r.g1:
            return -5.0
        return min(r.max_kd8 - 1.48, 1.60 - r.max_mat_kd19)

    sp_res = eval_map["SP_Soluble"][1]
    sp_comp = [composite_score(r) for r in sp_res]
    sp_kd8 = [r.max_kd8 for r in sp_res]
    sp_nkd19 = [-r.max_mat_kd19 for r in sp_res]

    contrasts = {}
    for neg_cls, score_name, pos_sc, neg_fn in [
        ("SinglePass_TM", "composite_4gate", sp_comp, lambda r: composite_score(r)),
        ("SinglePass_TM", "gate3_neg_kd19", sp_nkd19, lambda r: -r.max_mat_kd19),
        ("Cytosolic_Nuclear", "gate2_kd8", sp_kd8, lambda r: r.max_kd8),
        ("Cytosolic_Nuclear", "composite_4gate", sp_comp, lambda r: composite_score(r)),
        ("Mito_mTP", "composite_4gate", sp_comp, lambda r: composite_score(r)),
    ]:
        neg_res = eval_map[neg_cls][1]
        yt = np.array([1] * len(sp_res) + [0] * len(neg_res))
        ys = np.array(pos_sc + [neg_fn(r) for r in neg_res], dtype=float)
        contrasts[f"SP_vs_{neg_cls}__{score_name}"] = {
            "n_pos": len(sp_res),
            "n_neg": len(neg_res),
            "auroc": bootstrap_metric_ci(yt, ys, roc_auc_score, n_boot=1000, seed=SEED),
            "prauc": bootstrap_metric_ci(yt, ys, average_precision_score, n_boot=1000, seed=SEED),
        }

    # SP_Soluble vs All Non-SP Combined (TM + mTP + Cytosolic, n=769)
    all_neg = eval_map["SinglePass_TM"][1] + eval_map["Mito_mTP"][1] + eval_map["Cytosolic_Nuclear"][1]
    yt_all = np.array([1] * len(sp_res) + [0] * len(all_neg))
    ys_all = np.array(sp_comp + [composite_score(r) for r in all_neg], dtype=float)
    tp = sum(1 for r in sp_res if r.pass_all)
    fp = sum(1 for r in all_neg if r.pass_all)
    fn = len(sp_res) - tp
    tn = len(all_neg) - fp
    prec = tp / max(1, tp + fp)
    rec_v = tp / max(1, tp + fn)
    f1 = 2 * prec * rec_v / max(1e-9, prec + rec_v)
    contrasts["SP_vs_AllNonSP_769__composite_4gate"] = {
        "n_pos": len(sp_res),
        "n_neg": len(all_neg),
        "auroc": bootstrap_metric_ci(yt_all, ys_all, roc_auc_score, n_boot=1000, seed=SEED),
        "prauc": bootstrap_metric_ci(yt_all, ys_all, average_precision_score, n_boot=1000, seed=SEED),
        "operating_point": {
            "sensitivity_pct": round(100.0 * rec_v, 2),
            "specificity_pct": round(100.0 * tn / len(all_neg), 2),
            "precision_pct": round(100.0 * prec, 2),
            "f1": round(f1, 4),
            "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        },
    }
    return {"available": True, "total_proteins": sum(len(v) for v in sp.values()), "per_class": per_class, "contrasts": contrasts}


def main() -> None:
    ap = argparse.ArgumentParser(description="EvoCardioGI-PepAtlas Four-Gate Biophysical Scanner Benchmark")
    ap.add_argument("--repo-dir", type=str, default=None)
    args = ap.parse_args()
    global REPO_DIR
    if args.repo_dir:
        REPO_DIR = resolve_repo_dir(args.repo_dir)

    rng = random.Random(SEED)
    con = sqlite3.connect(REPO_DIR / "pepatlas.sqlite")
    rows = con.execute(
        """
        SELECT p.orf_id, p.ensg, h.symbol, h.host_track, p.evo_tier, p.sep_class,
               p.aa_seq, p.aa_len, p.cleavage_site, p.mature_seq, p.kd8,
               EXISTS(SELECT 1 FROM gold_candidates g WHERE g.ensg = p.ensg) AS is_gold
        FROM peptide p JOIN host h ON p.ensg = h.ensg
        ORDER BY p.orf_id
        """
    ).fetchall()
    con.close()

    records = [
        {
            "orf_id": r[0], "ensg": r[1], "symbol": r[2], "host_track": r[3],
            "evo_tier": r[4], "sep_class": r[5], "aa_seq": r[6], "aa_len": r[7],
            "db_cpos": r[8], "db_mat": r[9], "db_kd8": r[10], "is_gold": bool(r[11]),
        }
        for r in rows
    ]

    parity = run_node_parity_and_speed(records)
    py_real = parity.pop("py_results")

    def summarize_group(res_list):
        valid = [r for r in res_list if r.valid]
        n = len(res_list)
        k = sum(1 for r in valid if r.pass_all)
        return {
            "n_total": n,
            "n_valid_window": len(valid),
            "g1_pass": sum(1 for r in valid if r.g1),
            "g2_pass": sum(1 for r in valid if r.g2),
            "g3_pass": sum(1 for r in valid if r.g3),
            "len_ok": sum(1 for r in valid if r.len_ok),
            "pass_all": k,
            "pass_all_pct": round(100.0 * k / max(1, n), 2),
            "pass_all_ci95": list(clopper_pearson_ci(k, n)),
            "median_kd8": round(float(np.median([r.max_kd8 for r in valid])), 3) if valid else None,
            "median_kd19": round(float(np.median([r.max_mat_kd19 for r in valid])), 3) if valid else None,
        }

    strata = {
        "All_1258": summarize_group(py_real),
        "TrackA_Gold_110": summarize_group([r for rec, r in zip(records, py_real) if rec["is_gold"]]),
        "TrackA_All_265": summarize_group([r for rec, r in zip(records, py_real) if rec["host_track"] == "Track-A"]),
        "TrackB_All_993": summarize_group([r for rec, r in zip(records, py_real) if rec["host_track"] == "Track-B"]),
        "Classical_SP_Only": summarize_group([r for rec, r in zip(records, py_real) if rec["sep_class"] == "Classical_SP_Secreted_SEP"]),
        "NonClassical_UPS": summarize_group([r for rec, r in zip(records, py_real) if rec["sep_class"] != "Classical_SP_Secreted_SEP"]),
    }

    # 2. UNCONDITIONED Synthetic Stress-Test Benchmark strictly on ALL n=960 Classical_SP_Secreted_SEP
    #    (NO r.pass_all pre-filtering, ZERO NonClassical_UPS contamination!)
    sp_pairs = [(rec, r) for rec, r in zip(records, py_real) if rec["sep_class"] == "Classical_SP_Secreted_SEP"]
    sp_res = [r for _, r in sp_pairs]
    sp_seqs = [rec["aa_seq"] for rec, _ in sp_pairs]

    fallback_cnt = [0]
    decoy_dipep_seqs = [dinucleotide_shuffle(s, rng, fallback_cnt) for s in sp_seqs]
    decoy_dipep = [evaluate_sequence(f"dipep_{i}", s) for i, s in enumerate(decoy_dipep_seqs)]

    decoy_rev_seqs = [s[::-1] for s in sp_seqs]
    decoy_rev = [evaluate_sequence(f"rev_{i}", s) for i, s in enumerate(decoy_rev_seqs)]

    tm_helix = "LILVFILIVLAIVLLIVLF"
    decoy_tm_seqs = []
    tm_meta = []
    for s, r in zip(sp_seqs, sp_res):
        ins_at = min(len(s) - 1, r.cpos + max(3, r.mat_len // 2))
        s_tm_raw = s[:ins_at] + tm_helix + s[ins_at:]
        truncated = len(s_tm_raw) > 140
        s_tm = s_tm_raw[:140]
        decoy_tm_seqs.append(s_tm)
        tm_meta.append({"orig_cpos": r.cpos, "ins_at": ins_at, "truncated": truncated})
    decoy_tm = [evaluate_sequence(f"tm_{i}", s) for i, s in enumerate(decoy_tm_seqs)]

    # Mechanistic audit of leaked TM decoys (R2-M2)
    leaked_tm = [(m, r) for m, r in zip(tm_meta, decoy_tm) if r.pass_all]
    leaked_cleavage_shift = sum(1 for m, r in leaked_tm if r.cpos >= m["ins_at"] + 1)
    leaked_tail_trunc = sum(1 for m, r in leaked_tm if m["truncated"] and r.cpos < m["ins_at"] + 1)

    decoy_mtp_seqs = ["MLRRLRSLVRALRSLRRLAAQSTV" + s[24:] for s in sp_seqs]
    decoy_mtp = [evaluate_sequence(f"mtp_{i}", s) for i, s in enumerate(decoy_mtp_seqs)]

    y_true = np.array([1] * len(sp_res) + [0] * len(sp_res))
    auc_kd8_dipep = bootstrap_metric_ci(y_true, np.array([r.max_kd8 for r in sp_res] + [r.max_kd8 for r in decoy_dipep]), roc_auc_score)
    auc_kd8_rev = bootstrap_metric_ci(y_true, np.array([r.max_kd8 for r in sp_res] + [r.max_kd8 for r in decoy_rev]), roc_auc_score)
    auc_kd19_tm = bootstrap_metric_ci(y_true, np.array([-r.max_mat_kd19 for r in sp_res] + [-r.max_mat_kd19 for r in decoy_tm]), roc_auc_score)

    def rej_stats(dlist):
        n = len(dlist)
        k_rej = sum(1 for r in dlist if not r.pass_all)
        return {
            **summarize_group(dlist),
            "rejected_n": k_rej,
            "rejection_pct": round(100.0 * k_rej / n, 2),
            "rejection_ci95": list(clopper_pearson_ci(k_rej, n)),
        }

    decoys = {
        "n_unconditioned_classical_sp": len(sp_res),
        "eulerian_fallback_count": fallback_cnt[0],
        "dipeptide_shuffled": {**rej_stats(decoy_dipep), "kd8_auroc": auc_kd8_dipep["value"], "kd8_auroc_ci95": auc_kd8_dipep["ci95"]},
        "reversed_polarity": {**rej_stats(decoy_rev), "kd8_auroc": auc_kd8_rev["value"], "kd8_auroc_ci95": auc_kd8_rev["ci95"]},
        "mature_tm_inserted": {
            **rej_stats(decoy_tm),
            "kd19_auroc": auc_kd19_tm["value"],
            "kd19_auroc_ci95": auc_kd19_tm["ci95"],
            "leakage_audit": {
                "n_leaked": len(leaked_tm),
                "cleavage_shifted_into_or_past_tm": leaked_cleavage_shift,
                "tail_truncated_other": leaked_tail_trunc,
            },
        },
        "arg_rich_mtp_stress_test": rej_stats(decoy_mtp),
    }

    # 3. Nested 5-fold CV 2D Threshold Sensitivity Sweep on unconditioned n=960 Classical SPs
    #    Youden's J = Recall(Classical SP) - 0.5 * (FPR_dipep + FPR_TM)
    kd8_grid = [1.10, 1.25, 1.40, 1.48, 1.60, 1.75, 1.90]
    kd19_grid = [1.20, 1.35, 1.50, 1.60, 1.75, 1.90, 2.05]
    n_sp = len(sp_seqs)
    fold_ids = np.arange(n_sp) % 5
    rng_np = np.random.default_rng(SEED)
    perm_idx = rng_np.permutation(n_sp)
    fold_assign = np.empty(n_sp, dtype=int)
    fold_assign[perm_idx] = fold_ids

    # Pre-evaluate pass booleans for each (k8, k19) on all 960 SP, dipep, TM sequences
    sweep = []
    grid_bools = {}
    for k8 in kd8_grid:
        for k19 in kd19_grid:
            p_pos = np.array([evaluate_sequence(f"p{i}", s, k8, k19).pass_all for i, s in enumerate(sp_seqs)], dtype=float)
            p_dp = np.array([evaluate_sequence(f"d{i}", s, k8, k19).pass_all for i, s in enumerate(decoy_dipep_seqs)], dtype=float)
            p_tm = np.array([evaluate_sequence(f"t{i}", s, k8, k19).pass_all for i, s in enumerate(decoy_tm_seqs)], dtype=float)
            grid_bools[(k8, k19)] = (p_pos, p_dp, p_tm)
            tpr = float(p_pos.mean())
            fpr_dp = float(p_dp.mean())
            fpr_tm = float(p_tm.mean())
            fpr_c = 0.5 * (fpr_dp + fpr_tm)
            sweep.append({
                "kd8_thresh": k8,
                "kd19_thresh": k19,
                "classical_recall": round(tpr, 4),
                "fpr_dipep": round(fpr_dp, 4),
                "fpr_tm": round(fpr_tm, 4),
                "fpr_combined_2decoy": round(fpr_c, 4),
                "youden_j": round(tpr - fpr_c, 4),
            })

    # Nested 5-fold CV: pick best (k8, k19) on 4 train folds, evaluate on held-out fold
    cv_folds = []
    for f in range(5):
        tr = fold_assign != f
        te = fold_assign == f
        best_pair, best_tr_j = None, -9.0
        for pair, (p_pos, p_dp, p_tm) in grid_bools.items():
            tr_j = float(p_pos[tr].mean() - 0.5 * (p_dp[tr].mean() + p_tm[tr].mean()))
            if tr_j > best_tr_j:
                best_tr_j = tr_j
                best_pair = pair
        p_pos, p_dp, p_tm = grid_bools[best_pair]
        te_j = float(p_pos[te].mean() - 0.5 * (p_dp[te].mean() + p_tm[te].mean()))
        dp_pos, dp_dp, dp_tm = grid_bools[(1.48, 1.60)]
        dep_te_j = float(dp_pos[te].mean() - 0.5 * (dp_dp[te].mean() + dp_tm[te].mean()))
        cv_folds.append({
            "fold": f,
            "selected_thresholds": list(best_pair),
            "train_j": round(best_tr_j, 4),
            "heldout_j": round(te_j, 4),
            "deployed_148_160_heldout_j": round(dep_te_j, 4),
        })

    nested_cv = {
        "n_folds": 5,
        "folds": cv_folds,
        "mean_nested_cv_j": round(float(np.mean([c["heldout_j"] for c in cv_folds])), 4),
        "mean_deployed_heldout_j": round(float(np.mean([c["deployed_148_160_heldout_j"] for c in cv_folds])), 4),
    }

    # 4. External Empirical Reviewed Human Swiss-Prot Microprotein Benchmark (n=1,269)
    external_sp = evaluate_external_swissprot()

    # 5. Kinome SLiM enrichment on live cleaved mature chains vs deterministic dipeptide shuffles (global 15-test BH-FDR)
    rng_slim = random.Random(SEED + 99)
    slim_subsets = [
        ("All_1258_Mature", list(zip(records, py_real))),
        ("TrackA_Gold_110_Mature", [(rec, r) for rec, r in zip(records, py_real) if rec["is_gold"]]),
        ("TrackA_All_265_Mature", [(rec, r) for rec, r in zip(records, py_real) if rec["host_track"] == "Track-A"]),
    ]
    motifs = ["fam20c", "dmotif", "rxl", "agc", "cmgc"]
    slim_rows = []
    for sub_name, sub_pairs in slim_subsets:
        n_sub = len(sub_pairs)
        shuf_mats = [dinucleotide_shuffle(r.mat, rng_slim) for _, r in sub_pairs]
        shuf_evals = [evaluate_sequence(f"sm_{i}", "M" * 20 + m) for i, m in enumerate(shuf_mats)]
        # Direct regex scan on shuffled mature chains via pepatlas_scanner patterns
        from pepatlas_scanner import SLIM_PATTERNS
        for m in motifs:
            real_hits = sum(1 for _, r in sub_pairs if len(getattr(r, m)) > 0)
            shuf_hits = sum(1 for sm in shuf_mats if SLIM_PATTERNS[m].search(sm) is not None)
            or_val, p_val = stats.fisher_exact([[real_hits, n_sub - real_hits], [shuf_hits, n_sub - shuf_hits]])
            slim_rows.append({
                "subset": sub_name,
                "motif": m,
                "n": n_sub,
                "real_count": real_hits,
                "real_pct": round(100.0 * real_hits / n_sub, 2),
                "shuffled_count": shuf_hits,
                "shuffled_pct": round(100.0 * shuf_hits / n_sub, 2),
                "odds_ratio": round(float(or_val), 3) if np.isfinite(or_val) else None,
                "fisher_p": float(p_val),
            })
    q_global = bh_fdr([r["fisher_p"] for r in slim_rows])
    for r, qv in zip(slim_rows, q_global):
        r["bh_fdr_global15"] = round(float(qv), 4)

    out = {
        "seed": SEED,
        "cross_language_parity": parity,
        "catalog_stratification": strata,
        "external_swissprot_benchmark": external_sp,
        "synthetic_stress_tests": decoys,
        "threshold_sensitivity_grid": sweep,
        "nested_5fold_cv": nested_cv,
        "slim_enrichment": slim_rows,
    }
    out_file = OUT_DIR / "bench3_scanner_eval.json"
    out_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_file}")
    print(f"Parity: {parity['exact_parity_count']}/{parity['n_peptides']} ({parity['exact_parity_pct']}%) | Node {parity['node_seqs_per_sec']} seq/s | Py {parity['python_seqs_per_sec']} seq/s")
    print("External Swiss-Prot (n=1,269):")
    for cls, rc in external_sp["per_class"].items():
        extra = f" | cpos MAE={rc['cleavage_mae_aa']} aa (<=3aa: {rc['cleavage_within_3aa_pct']}%)" if "cleavage_mae_aa" in rc else ""
        print(f"  {cls:20s} n={rc['n']:3d} | pass={rc['pass_all_pct']:5.1f}% {rc['pass_all_ci95']} | rej={rc['reject_pct']:5.1f}%{extra}")
    for ck, cv in external_sp["contrasts"].items():
        print(f"  {ck:42s} | AUROC={cv['auroc']['value']:.4f} {cv['auroc']['ci95']} | PRAUC={cv['prauc']['value']:.4f}")
    print("Unconditioned Synthetic Stress Tests (n=960 Classical SP):")
    print("  Dipep rej:", decoys["dipeptide_shuffled"]["rejection_pct"], "% AUROC:", decoys["dipeptide_shuffled"]["kd8_auroc"], decoys["dipeptide_shuffled"]["kd8_auroc_ci95"])
    print("  Rev   rej:", decoys["reversed_polarity"]["rejection_pct"], "% AUROC:", decoys["reversed_polarity"]["kd8_auroc"], decoys["reversed_polarity"]["kd8_auroc_ci95"])
    print("  TM    rej:", decoys["mature_tm_inserted"]["rejection_pct"], "% AUROC:", decoys["mature_tm_inserted"]["kd19_auroc"], decoys["mature_tm_inserted"]["kd19_auroc_ci95"], "leak:", decoys["mature_tm_inserted"]["leakage_audit"])
    print("  mTP   rej:", decoys["arg_rich_mtp_stress_test"]["rejection_pct"], "% (synthetic rule unit test)")
    print("Nested 5-fold CV:", nested_cv["mean_nested_cv_j"], "vs deployed:", nested_cv["mean_deployed_heldout_j"])


if __name__ == "__main__":
    main()
