#!/usr/bin/env python3
"""Head-to-head benchmark & external threshold calibration on the EXACT 1,269 independent reviewed human Swiss-Prot microproteins (24-140 aa).

Compares EvoCardioGI-PepAtlas zero-parameter browser Four-Gate rules against:
  1) Kyte-Doolittle h-core only (KD8 >= 1.48)
  2) von Heijne (-3, -1) cleavage motif only
  3) Gate 1 + Gate 2 only (no mature-chain TM filter)
  4) 15-feature N-h-c biophysical Logistic Regression (5-fold homology-clustered GroupKFold CV, <30% identity)
  5) 75-feature Biophysical + AA composition Random Forest (5-fold homology-clustered GroupKFold CV, <30% identity)
  6) 75-feature Biophysical + AA composition Gradient Boosting (5-fold homology-clustered GroupKFold CV, <30% identity)

Also runs an external, pre-truncation-free 5-fold homology-clustered threshold CV over (theta_8, theta_19)
directly on the 1,269 independent Swiss-Prot microproteins (zero overlap with the internal n=960 catalog).
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

BENCH_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH_DIR))
from pepatlas_scanner import evaluate_sequence

KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA20)}
SEED = 20261228


def extract_features(seq: str) -> Dict[str, np.ndarray]:
    """Compute biophysical N-h-c descriptors + N-terminal / mature / full amino-acid composition."""
    s = seq.upper()
    L = len(s)
    kd_vals = np.array([KD.get(ch, 0.0) for ch in s], dtype=np.float32)

    kd8_max = -5.0
    kd8_pos = 0
    end8 = min(33, L - 8)
    for i in range(2, max(3, end8)):
        if i + 8 <= L:
            v = float(kd_vals[i : i + 8].mean())
            if v > kd8_max:
                kd8_max = v
                kd8_pos = i

    kd19_full = max((float(kd_vals[i : i + 19].mean()) for i in range(0, max(1, L - 18))), default=float(kd_vals.mean()))
    kd19_mat = max((float(kd_vals[i : i + 19].mean()) for i in range(min(25, max(0, L - 19)), max(1, L - 18))), default=float(kd_vals[min(25, L - 1):].mean()))
    kd19_n = max((float(kd_vals[i : i + 19].mean()) for i in range(0, min(15, max(1, L - 18)))), default=float(kd_vals[:19].mean()))

    n24 = s[:24]
    n_arg = n24.count("R")
    n_lys = n24.count("K")
    n_neg = n24.count("D") + n24.count("E")
    n_pos_first10 = sum(s[:10].count(x) for x in "RK")
    n_neg_first10 = sum(s[:10].count(x) for x in "DE")
    vh_found = 0.0
    vh_best_pos = -1
    for c in range(max(13, kd8_pos + 8), min(38, L - 12) + 1):
        if c - 3 >= 0 and c - 1 < L and s[c - 1] in "AGSTCV" and s[c - 3] in "AGSTCVL":
            vh_found = 1.0
            vh_best_pos = c
            break
    c_cut = vh_best_pos if vh_best_pos > 0 else min(24, max(12, L - 12))
    mat_vals = kd_vals[c_cut:]
    kd19_after_cut = max((float(mat_vals[i : i + 19].mean()) for i in range(0, max(1, len(mat_vals) - 18))), default=float(mat_vals.mean()) if len(mat_vals) else 0.0)

    bio = np.array([
        L / 140.0,
        kd8_max,
        kd8_pos / 35.0,
        kd19_full,
        kd19_n,
        kd19_mat,
        kd19_after_cut,
        float(kd_vals[:20].mean()),
        float(kd_vals[20:].mean()) if L > 20 else 0.0,
        n_arg / 24.0,
        n_lys / 24.0,
        n_neg / 24.0,
        (n_pos_first10 - n_neg_first10) / 10.0,
        vh_found,
        (vh_best_pos / 40.0) if vh_best_pos > 0 else 0.0,
    ], dtype=np.float32)

    def comp(sub: str) -> np.ndarray:
        vec = np.zeros(20, dtype=np.float32)
        if not sub:
            return vec
        for ch in sub:
            if ch in AA_IDX:
                vec[AA_IDX[ch]] += 1.0
        return vec / len(sub)

    rich = np.concatenate([bio, comp(s[:30]), comp(s[25:]), comp(s)])
    return {"bio": bio, "rich": rich, "kd8_max": kd8_max, "vh_found": vh_found, "kd19_after_cut": kd19_after_cut}


def _hgnc_family(gene: str) -> str:
    parts = (gene or "").upper().split()
    g = parts[0] if parts else ""
    if not g:
        return ""
    for pref in ("IGKV", "IGHV", "IGLV", "TRAV", "TRBV", "S100A", "H2BC", "H2AC", "H3C", "H4C",
                 "KRTAP", "DEFB", "DEFA", "MTRNR2L", "SCGB", "SPINK", "SPRR", "LCE", "CCL", "CXCL", "IFNA"):
        if g.startswith(pref):
            return pref
    m = re.match(r"^([A-Z]{2,}[A-Z])[0-9]", g)
    if m and m.group(1) not in ("FAM", "TMEM", "LOC", "LINC", "MIR", "ORF", "ZNF",
                                "ATP", "COX", "NDUF", "RPL", "RPS", "MRPL", "MRPS", "SMIM"):
        return m.group(1)
    return ""


def _global_aln_identity(a: str, b: str) -> float:
    """Exact Needleman-Wunsch alignment (match=+2, mismatch=-1, gap=-4); returns exact_matches / alignment_cols."""
    la, lb = len(a), len(b)
    GAP = -4
    sc = [GAP * j for j in range(lb + 1)]
    mt = [0] * (lb + 1)
    al = [j for j in range(lb + 1)]
    for i in range(1, la + 1):
        ca = a[i - 1]
        nsc = [GAP * i] + [0] * lb
        nmt = [0] * (lb + 1)
        nal = [i] + [0] * lb
        for j in range(1, lb + 1):
            eq = (ca == b[j - 1])
            ds = sc[j - 1] + (2 if eq else -1)
            us = sc[j] + GAP
            ls = nsc[j - 1] + GAP
            if ds >= us and ds >= ls:
                nsc[j] = ds; nmt[j] = mt[j - 1] + (1 if eq else 0); nal[j] = al[j - 1] + 1
            elif us >= ls:
                nsc[j] = us; nmt[j] = mt[j]; nal[j] = al[j] + 1
            else:
                nsc[j] = ls; nmt[j] = nmt[j - 1]; nal[j] = nal[j - 1] + 1
        sc, mt, al = nsc, nmt, nal
    return mt[lb] / max(1, al[lb])


def cluster_homology_30pct(rows: List[Dict]) -> Tuple[np.ndarray, Dict]:
    """CD-HIT-style greedy representative clustering at >=30% NW global identity + HGNC paralog families."""
    n = len(rows)
    seqs = [r["seq"] for r in rows]
    order = sorted(range(n), key=lambda i: -len(seqs[i]))
    rep_ids: List[int] = []
    rep_4mers: List[set] = []
    clusters = np.full(n, -1, dtype=int)
    fam_to_cid: Dict[str, int] = {}
    seq_4mers = [{s[p : p + 4] for p in range(len(s) - 3)} for s in seqs]

    for idx in order:
        fam = _hgnc_family(rows[idx].get("gene", ""))
        if fam and fam in fam_to_cid:
            clusters[idx] = fam_to_cid[fam]
            continue
        assigned = -1
        km = seq_4mers[idx]
        la = len(seqs[idx])
        for cid, rid in enumerate(rep_ids):
            lb = len(seqs[rid])
            if min(la, lb) / max(la, lb) < 0.45:
                continue
            if len(km & rep_4mers[cid]) < 2:
                continue
            if _global_aln_identity(seqs[idx], seqs[rid]) >= 0.30:
                assigned = cid
                break
        if assigned == -1:
            assigned = len(rep_ids)
            rep_ids.append(idx)
            rep_4mers.append(km)
        clusters[idx] = assigned
        if fam and fam not in fam_to_cid:
            fam_to_cid[fam] = assigned

    uniq_c, counts = np.unique(clusters, return_counts=True)
    meta = {
        "n_proteins": n,
        "n_clusters": int(len(uniq_c)),
        "n_multimember_clusters": int((counts > 1).sum()),
        "max_cluster_size": int(counts.max()),
        "identity_threshold": 0.30,
    }
    return clusters, meta


def boot_ci(y_true: np.ndarray, y_score: np.ndarray, fn, n_boot: int = 1000) -> str:
    rng = np.random.default_rng(SEED)
    vals = []
    n = len(y_true)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(y_true[idx])) < 2:
            continue
        vals.append(float(fn(y_true[idx], y_score[idx])))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return f"[{lo:.3f}, {hi:.3f}]"


def boot_delta_auc(y_true: np.ndarray, score_a: np.ndarray, score_b: np.ndarray, n_boot: int = 1000) -> Tuple[float, str]:
    rng = np.random.default_rng(SEED)
    vals = []
    n = len(y_true)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(y_true[idx])) < 2:
            continue
        vals.append(float(roc_auc_score(y_true[idx], score_a[idx]) - roc_auc_score(y_true[idx], score_b[idx])))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    point = float(roc_auc_score(y_true, score_a) - roc_auc_score(y_true, score_b))
    return round(point, 4), f"[{lo:+.3f}, {hi:+.3f}]"


def main() -> None:
    sp = json.loads((BENCH_DIR / "external_swissprot_microproteins.json").read_text())
    rows = []
    for cls_name, items in sp.items():
        for it in items:
            rows.append({
                "cls": cls_name,
                "y": 1 if cls_name == "SP_Soluble" else 0,
                "seq": it["seq"],
                "acc": it["accession"],
                "gene": it.get("gene") or "",
            })
    df = pd.DataFrame(rows)
    y = df["y"].values
    cls = df["cls"].values
    seqs = df["seq"].tolist()

    clusters, cl_meta = cluster_homology_30pct(rows)
    feats = [extract_features(s) for s in seqs]
    X_bio = np.vstack([f["bio"] for f in feats])
    X_rich = np.vstack([f["rich"] for f in feats])

    # Zero-parameter Four-Gate browser rules + single-rule ablations
    fg_preds, fg_scores = [], []
    kd8_preds, kd8_scores = [], []
    vh_preds, vh_scores = [], []
    notm_preds, notm_scores = [], []

    for idx_s, (s, f) in enumerate(zip(seqs, feats)):
        res = evaluate_sequence(f"seq_{idx_s}", s)
        fg_preds.append(int(res.pass_all))
        fg_scores.append(float(min(res.max_kd8 - 1.48, 1.60 - res.max_mat_kd19)) if res.g1 else -5.0)
        kd8_preds.append(int(res.max_kd8 >= 1.48))
        kd8_scores.append(float(res.max_kd8))
        vh_preds.append(int(f["vh_found"] > 0.5))
        vh_scores.append(float(f["vh_found"]))
        notm_preds.append(int(res.g1 and res.g2 and (res.cpos is not None and res.cpos > 0)))
        notm_scores.append(float(res.max_kd8 - 1.48) if res.g1 else -5.0)

    fg_scores_arr = np.array(fg_scores, dtype=float)

    # Primary leak-free evaluation: 5-fold Homology-Clustered StratifiedGroupKFold (<30% identity)
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    group_splits = list(sgkf.split(X_rich, y, clusters))
    # Diagnostic random split for explicit paralog-leakage comparison
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
    rand_splits = list(skf.split(X_rich, y))

    cv_models = {
        "LogReg_Nhc_Biophysical_GroupCV": (X_bio, lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000, random_state=SEED))),
        "RandomForest_SeqBio_GroupCV": (X_rich, lambda: RandomForestClassifier(n_estimators=300, max_depth=10, random_state=SEED, n_jobs=-1)),
        "GradBoost_SeqBio_GroupCV": (X_rich, lambda: HistGradientBoostingClassifier(max_iter=200, max_depth=5, learning_rate=0.05, random_state=SEED)),
    }

    evals = [
        ("vonHeijne_Cleavage_Only", np.array(vh_preds), np.array(vh_scores), "Zero-param"),
        ("KyteDoolittle_Hcore_Only", np.array(kd8_preds), np.array(kd8_scores), "Zero-param"),
        ("Gate1+Gate2_NoTMFilter", np.array(notm_preds), np.array(notm_scores), "Zero-param"),
        ("PepAtlas_FourGate_Browser", np.array(fg_preds), fg_scores_arr, "Zero-param (Browser)"),
    ]

    rand_diag = {}
    for mname, (X_in, builder) in cv_models.items():
        oof_g = np.zeros(len(y), dtype=float)
        for tr_i, te_i in group_splits:
            clf = builder()
            clf.fit(X_in[tr_i], y[tr_i])
            oof_g[te_i] = clf.predict_proba(X_in[te_i])[:, 1]
        evals.append((mname, (oof_g >= 0.5).astype(int), oof_g, "5-fold GroupCV (<30% id)"))

        oof_r = np.zeros(len(y), dtype=float)
        for tr_i, te_i in rand_splits:
            clf = builder()
            clf.fit(X_in[tr_i], y[tr_i])
            oof_r[te_i] = clf.predict_proba(X_in[te_i])[:, 1]
        rand_diag[mname] = {
            "random_cv_auroc": round(float(roc_auc_score(y, oof_r)), 4),
            "group_cv_auroc": round(float(roc_auc_score(y, oof_g)), 4),
            "random_cv_f1": round(float(f1_score(y, (oof_r >= 0.5).astype(int))), 4),
            "group_cv_f1": round(float(f1_score(y, (oof_g >= 0.5).astype(int))), 4),
        }

    summary = []
    for name, pred, score, regime in evals:
        rec = float((pred[y == 1] == 1).mean())
        spec_all = float((pred[y == 0] == 0).mean())
        spec_cyto = float((pred[cls == "Cytosolic_Nuclear"] == 0).mean())
        spec_mtp = float((pred[cls == "Mito_mTP"] == 0).mean())
        spec_tm = float((pred[cls == "SinglePass_TM"] == 0).mean())
        f1 = float(f1_score(y, pred))
        auc_all = float(roc_auc_score(y, score))
        pr_all = float(average_precision_score(y, score))
        m_cyto = (cls == "SP_Soluble") | (cls == "Cytosolic_Nuclear")
        m_mtp = (cls == "SP_Soluble") | (cls == "Mito_mTP")
        m_tm = (cls == "SP_Soluble") | (cls == "SinglePass_TM")
        d_fg, d_fg_ci = (0.0, "[+0.000, +0.000]") if name == "PepAtlas_FourGate_Browser" else boot_delta_auc(y, score, fg_scores_arr)
        summary.append({
            "Method": name,
            "Regime": regime,
            "AUROC": round(auc_all, 4),
            "AUROC_95CI": boot_ci(y, score, roc_auc_score),
            "Delta_AUROC_vs_FourGate": d_fg,
            "Delta_AUROC_95CI": d_fg_ci,
            "PR_AUC": round(pr_all, 4),
            "F1": round(f1, 4),
            "Recall_pct": round(rec * 100.0, 1),
            "Spec_All_pct": round(spec_all * 100.0, 1),
            "Spec_Cyto_pct": round(spec_cyto * 100.0, 1),
            "Spec_mTP_pct": round(spec_mtp * 100.0, 1),
            "Spec_TM_pct": round(spec_tm * 100.0, 1),
            "AUROC_vs_Cyto": round(float(roc_auc_score(y[m_cyto], score[m_cyto])), 4),
            "AUROC_vs_mTP": round(float(roc_auc_score(y[m_mtp], score[m_mtp])), 4),
            "AUROC_vs_TM": round(float(roc_auc_score(y[m_tm], score[m_tm])), 4),
        })

    df_out = pd.DataFrame(summary)
    out_csv = BENCH_DIR / "bench3_head_to_head_swissprot1269.csv"
    df_out.to_csv(out_csv, index=False)

    # External Swiss-Prot 5-fold Homology-Clustered Threshold Calibration Grid (zero pre-truncation circularity!)
    kd8_grid = [1.10, 1.25, 1.40, 1.48, 1.60, 1.75, 1.90, 2.05, 2.20]
    kd19_grid = [1.20, 1.35, 1.50, 1.60, 1.75, 1.90, 2.05]
    grid_pass = {}
    ext_sweep = []
    for k8 in kd8_grid:
        for k19 in kd19_grid:
            arr = np.array([evaluate_sequence(f"sp_{i}", s, k8, k19).pass_all for i, s in enumerate(seqs)], dtype=float)
            grid_pass[(k8, k19)] = arr
            tpr = float(arr[y == 1].mean())
            fpr = float(arr[y == 0].mean())
            fpr_tm = float(arr[cls == "SinglePass_TM"].mean())
            ext_sweep.append({
                "kd8_thresh": k8,
                "kd19_thresh": k19,
                "sp_recall": round(tpr, 4),
                "all_spec": round(1.0 - fpr, 4),
                "tm_spec": round(1.0 - fpr_tm, 4),
                "youden_j": round(tpr - fpr, 4),
            })

    ext_folds = []
    for f_idx, (tr, te) in enumerate(group_splits):
        best_pair, best_tr_j = None, -9.0
        for pair, arr in grid_pass.items():
            tr_j = float(arr[tr][y[tr] == 1].mean() - arr[tr][y[tr] == 0].mean())
            if tr_j > best_tr_j:
                best_tr_j = tr_j
                best_pair = pair
        te_j = float(grid_pass[best_pair][te][y[te] == 1].mean() - grid_pass[best_pair][te][y[te] == 0].mean())
        dep_j = float(grid_pass[(1.48, 1.60)][te][y[te] == 1].mean() - grid_pass[(1.48, 1.60)][te][y[te] == 0].mean())
        ext_folds.append({
            "fold": f_idx,
            "n_test": int(len(te)),
            "n_test_pos": int(y[te].sum()),
            "selected_thresholds": list(best_pair),
            "train_j": round(best_tr_j, 4),
            "heldout_j": round(te_j, 4),
            "deployed_148_160_heldout_j": round(dep_j, 4),
        })

    ext_payload = {
        "seed": SEED,
        "homology_clustering": cl_meta,
        "random_vs_group_cv_diagnostic": rand_diag,
        "external_threshold_grid": ext_sweep,
        "external_5fold_group_cv": {
            "n_folds": 5,
            "folds": ext_folds,
            "mean_cv_j": round(float(np.mean([f["heldout_j"] for f in ext_folds])), 4),
            "sd_cv_j": round(float(np.std([f["heldout_j"] for f in ext_folds], ddof=1)), 4),
            "mean_deployed_148_160_j": round(float(np.mean([f["deployed_148_160_heldout_j"] for f in ext_folds])), 4),
            "sd_deployed_148_160_j": round(float(np.std([f["deployed_148_160_heldout_j"] for f in ext_folds], ddof=1)), 4),
            "full_deployed_148_160_j": round(float(grid_pass[(1.48, 1.60)][y == 1].mean() - grid_pass[(1.48, 1.60)][y == 0].mean()), 4),
        },
    }
    ext_json = BENCH_DIR / "bench3_external_threshold_cv.json"
    ext_json.write_text(json.dumps(ext_payload, indent=2), encoding="utf-8")

    print(df_out[["Method", "Regime", "AUROC", "AUROC_95CI", "PR_AUC", "F1", "Recall_pct", "Spec_TM_pct", "AUROC_vs_Cyto", "AUROC_vs_TM"]].to_string(index=False))
    print("\nExternal Swiss-Prot 5-fold GroupCV Threshold Calibration:")
    print(json.dumps(ext_payload["external_5fold_group_cv"], indent=2))


if __name__ == "__main__":
    main()
