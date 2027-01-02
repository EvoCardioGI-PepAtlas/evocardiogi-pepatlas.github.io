#!/usr/bin/env python3
"""
Benchmark 4 for EvoCardioGI-PepAtlas (ISMB/ECCB 2027 Proceedings — v2 Revision):
Deterministic statistical re-verification & upgraded 4-tier coding/distal-cis/pleiotropy pQTL firewall:
  1) Module 6: Phylostratigraphic asymmetry (with 95% exact CIs + Gold vs non-Gold Track-A control) and
     complete 36-pair XGBoost transfer matrix (6 clinical cohorts, n=1,262; mean & median delta-AUC).
  2) Module 14: 7-view plasma blind-spot audit, exact P + BH-q + 95% CIs across clinical signatures,
     complete 36-test UKB-PPP 54k permutation BH-FDR matrix (cis vs trans, All vs Gold), and
     UPGRADED 4-TIER pQTL FIREWALL (v2.3.1):
       - Deduplicates unique (rsID, target_protein) pairs (56 rows -> 55 unique pairs),
       - Quarantines Tier-2b distal cis-enhancer & within-UKB-PPP pleiotropic hubs (any locus with a
         genome-wide cis-pQTL to a PC gene within +/-500 kb or >=5 plasma targets -> quarantines
         ENSG00000258760/FUT8 [12 rows] and LINC01270/CEBPB [10 rows]),
       - Audits dist_to_sorf_bp vs dist_to_nearest_pc_bp, beta, SE, and allele frequency (a1_freq).
  3) Module 15: 46-track ENCODE hg38 DNase per-organ fetal/adult peak-yield audit (12 strata),
     formal Track-A vs canonical Track-B within-organ Fisher tests, and 4-set BivProm2 union provenance.
  4) Core GTEx v8 bidirectional paired-donor network summary.
"""
from __future__ import annotations

import argparse
import json
import os
import sqlite3
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import stats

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


def audit_mod6_xgboost() -> dict:
    m6 = json.loads((REPO_DIR / "data/mod6_convergence_rppa_v1_2.json").read_text())
    tm = m6["xgboost"]["transfer_matrix"]
    regimes = {}
    for row in tm:
        regimes.setdefault(row["evaluation_regime"], []).append(row)

    summary = {"total_pairs": len(tm), "cohorts": m6["xgboost"]["cohorts"], "by_regime": {}}
    for reg, rows in sorted(regimes.items()):
        p_auc = np.array([r["auc_pathway_projected_xgb"] for r in rows], dtype=float)
        r_auc = np.array([r["auc_raw_micropeptide_id_xgb"] for r in rows], dtype=float)
        diff = p_auc - r_auc
        wins = int(np.sum(diff > 0))
        w_stat, w_p = (stats.wilcoxon(p_auc, r_auc, alternative="two-sided") if len(rows) >= 5 else (None, None))
        best = max(rows, key=lambda r: r["auc_pathway_projected_xgb"])
        best_gain = max(rows, key=lambda r: r["delta_auc_pathway_minus_raw"])
        summary["by_regime"][reg] = {
            "n_pairs": len(rows),
            "pathway_mean_auc": round(float(np.mean(p_auc)), 4),
            "pathway_median_auc": round(float(np.median(p_auc)), 4),
            "pathway_iqr": [round(float(np.percentile(p_auc, 25)), 4), round(float(np.percentile(p_auc, 75)), 4)],
            "raw_mean_auc": round(float(np.mean(r_auc)), 4),
            "raw_median_auc": round(float(np.median(r_auc)), 4),
            "raw_iqr": [round(float(np.percentile(r_auc, 25)), 4), round(float(np.percentile(r_auc, 75)), 4)],
            "mean_delta_auc": round(float(np.mean(diff)), 4),
            "median_delta_auc": round(float(np.median(diff)), 4),
            "pathway_wins": wins,
            "wilcoxon_stat": float(w_stat) if w_stat is not None else None,
            "wilcoxon_p": float(w_p) if w_p is not None else None,
            "best_pair": {
                "train": best["train_cohort"], "test": best["test_cohort"],
                "pathway_auc": best["auc_pathway_projected_xgb"], "raw_auc": best["auc_raw_micropeptide_id_xgb"],
                "delta": best["delta_auc_pathway_minus_raw"],
            },
            "max_gain_pair": {
                "train": best_gain["train_cohort"], "test": best_gain["test_cohort"],
                "pathway_auc": best_gain["auc_pathway_projected_xgb"], "raw_auc": best_gain["auc_raw_micropeptide_id_xgb"],
                "delta": best_gain["delta_auc_pathway_minus_raw"],
            },
        }

    # Phylostratigraphic 95% exact CIs + Gold vs non-Gold Track-A control
    or_tk, p_tk = stats.fisher_exact([[197, 68], [4, 373]])
    or_gk, p_gk = stats.fisher_exact([[87, 23], [4, 373]])
    or_gn, p_gn = stats.fisher_exact([[87, 23], [110, 45]])
    ci_tk = stats.contingency.odds_ratio([[197, 68], [4, 373]]).confidence_interval(0.95)
    ci_gk = stats.contingency.odds_ratio([[87, 23], [4, 373]]).confidence_interval(0.95)
    ci_gn = stats.contingency.odds_ratio([[87, 23], [110, 45]]).confidence_interval(0.95)
    summary["phylostratigraphy_controls"] = {
        "trackA_vs_kinases": {"or": round(or_tk, 2), "ci95": [round(ci_tk.low, 1), round(ci_tk.high, 1)], "p": float(p_tk)},
        "gold_vs_kinases": {"or": round(or_gk, 2), "ci95": [round(ci_gk.low, 1), round(ci_gk.high, 1)], "p": float(p_gk)},
        "gold_vs_nongold_trackA": {"or": round(or_gn, 2), "ci95": [round(ci_gn.low, 2), round(ci_gn.high, 2)], "p": float(p_gn)},
    }
    summary["asymmetry"] = m6.get("asymmetry", {})
    return summary


def audit_mod14_and_mod15() -> dict:
    m14 = json.loads((REPO_DIR / "data/mod14_ukbppp_plasma_pqtl_v2_2.json").read_text())
    m15 = json.loads((REPO_DIR / "data/mod15_evoregen_chromatin_v2_3.json").read_text())

    # 1. Upgraded 4-Tier Firewall (v2.3.1) on all 56 legacy Tier-1 rows
    t1_raw = m14["pillar3_pqtl_firewall"]["tier1_isolated_pqtls"]
    locus_has_cis = {r["sep_symbol"] for r in t1_raw if r.get("pqtl_type") == "cis"}
    locus_target_counts = Counter(r["sep_symbol"] for r in t1_raw)
    pleio_hub_loci = {loc for loc, cnt in locus_target_counts.items() if cnt >= 5}
    tier2b_loci = sorted(locus_has_cis | pleio_hub_loci)

    # Deduplicate (rsID, target_protein) pairs and partition Tier-2b vs Strict Tier-1
    seen_pairs = {}
    duplicates = []
    tier2b_rows = []
    strict_tier1_rows = []
    strict_tier1_unique_pairs = []
    seen_strict_pairs = set()

    for r in t1_raw:
        pair_key = (r["rsID"], r["target_protein"])
        if pair_key in seen_pairs:
            duplicates.append({
                "rsID": r["rsID"],
                "target_protein": r["target_protein"],
                "loci": [seen_pairs[pair_key], r["sep_symbol"]],
            })
        else:
            seen_pairs[pair_key] = r["sep_symbol"]

        d_pc_kb = round(float(r["dist_to_nearest_pc_bp"]) / 1000.0, 2)
        d_sorf_kb = round(float(r["dist_to_sorf_bp"]) / 1000.0, 2) if r.get("dist_to_sorf_bp") is not None else None
        enriched = {
            **r,
            "dist_nearest_pc_kb": d_pc_kb,
            "dist_sorf_kb": d_sorf_kb,
            "closer_to_pc_than_sorf": (d_sorf_kb is not None and d_sorf_kb > d_pc_kb),
            "firewall_v231_tier": "Tier-2b_DistalCisHub" if r["sep_symbol"] in tier2b_loci else "Tier-1_StrictTransIsolated",
        }
        if r["sep_symbol"] in tier2b_loci:
            tier2b_rows.append(enriched)
        else:
            strict_tier1_rows.append(enriched)
            if pair_key not in seen_strict_pairs:
                seen_strict_pairs.add(pair_key)
                strict_tier1_unique_pairs.append(enriched)

    fw_raw = m14["pillar3_pqtl_firewall"]["firewall_breakdown"]
    fw_v231 = {
        "total_50kb_associations": fw_raw["total_50kb_associations"],
        "tier3_coding_mhc_pleio_excluded": fw_raw["tier3_coding_or_pleiotropic_associations"],
        "tier2a_antisense_shared_flagged": fw_raw["tier2_shared_locus_associations"],
        "legacy_tier1_rows": len(t1_raw),
        "legacy_tier1_unique_variant_target_pairs": len(seen_pairs),
        "duplicate_variant_target_pairs": duplicates,
        "tier2b_distal_cis_hub_loci": tier2b_loci,
        "tier2b_distal_cis_hub_rows_quarantined": len(tier2b_rows),
        "tier1_strict_trans_rows": len(strict_tier1_rows),
        "tier1_strict_trans_unique_pairs": len(strict_tier1_unique_pairs),
        "tier1_strict_unique_loci": len({r["sep_symbol"] for r in strict_tier1_rows}),
        "tier1_strict_gold_rows": sum(1 for r in strict_tier1_rows if r.get("is_gold")),
        "tier1_strict_gold_unique_pairs": sum(1 for r in strict_tier1_unique_pairs if r.get("is_gold")),
        "tier1_strict_gold_unique_loci": len({r["sep_symbol"] for r in strict_tier1_rows if r.get("is_gold")}),
        "tier1_strict_closer_to_pc_than_sorf_n": sum(1 for r in strict_tier1_unique_pairs if r["closer_to_pc_than_sorf"]),
        "tier1_strict_rare_maf_lt_0005_n": sum(
            1 for r in strict_tier1_unique_pairs
            if (r.get("a1_freq") is not None and min(float(r["a1_freq"]), 1.0 - float(r["a1_freq"])) < 0.005)
        ),
        "tier1_strict_dist_pc_kb_range": [
            round(min(r["dist_nearest_pc_kb"] for r in strict_tier1_unique_pairs), 2),
            round(float(np.median([r["dist_nearest_pc_kb"] for r in strict_tier1_unique_pairs])), 2),
            round(max(r["dist_nearest_pc_kb"] for r in strict_tier1_unique_pairs), 2),
        ],
    }

    # 2. Full 36-test UKB-PPP permutation BH-FDR summary
    perms = m14["pillar3_pqtl_firewall"]["genomic_enrichment_perms"]
    fdr_pass = [p for p in perms if float(p.get("fdr_bh", 1.0)) < 0.05]

    # 3. Clinical convergence exact P, BH-q, 95% CIs
    pop_mat = m14["pillar2_population_convergence"]["enrichment_matrix"]
    key_sigs = {}
    for row in pop_mat:
        k = f"{row['query_set']}__{row['signature']}"
        if any(tag in row["signature"] for tag in ["Wang", "Ding", "Oh", "Kjaergaard", "Maretty", "Feng"]):
            key_sigs[k] = {
                "or": row.get("fisher_or"),
                "ci95": [row.get("or_ci95_lo"), row.get("or_ci95_hi")],
                "p": row.get("fisher_p"),
                "q_within_query": row.get("fdr_bh_within_query"),
                "overlap": row.get("overlap"),
            }

    # 4. ENCODE 46-track peak-yield provenance + Track-A vs Track-B within-organ Fisher tests
    org_sum = m15["pillar1_encode_chromatin_dynamics"]["organ_summary"]
    enc_by_organ = {}
    for item in m15["encode_provenance"]:
        organ, stage = item["track"].rsplit("_", 1)
        enc_by_organ.setdefault(organ, {})[stage] = {
            "n_files": item["n_files"],
            "raw_peaks": item["raw_peaks"],
            "merged_regions": item["merged_regions"],
        }
    for organ, stg in enc_by_organ.items():
        stg["adult_over_fetal_merged_ratio"] = round(stg["Adult"]["merged_regions"] / stg["Fetal"]["merged_regions"], 3)
        stg["adult_over_fetal_raw_ratio"] = round(stg["Adult"]["raw_peaks"] / stg["Fetal"]["raw_peaks"], 3)

    within_organ_tests = {}
    for organ in ["Heart", "Liver", "Lung", "SkeletalMuscle", "Brain", "Kidney"]:
        ta = [r for r in org_sum if r["group"] == "TrackA_All_265" and r["organ"] == organ][0]
        tg = [r for r in org_sum if r["group"] == "TrackA_Gold_110" and r["organ"] == organ][0]
        tb = [r for r in org_sum if r["group"] == "TrackB_All_993" and r["organ"] == organ][0]
        or_ab, p_ab = stats.fisher_exact([[ta["fetal_locked_closed_n"], ta["adult_gained_open_n"]],
                                          [tb["fetal_locked_closed_n"], tb["adult_gained_open_n"]]])
        or_gb, p_gb = stats.fisher_exact([[tg["fetal_locked_closed_n"], tg["adult_gained_open_n"]],
                                          [tb["fetal_locked_closed_n"], tb["adult_gained_open_n"]]])
        within_organ_tests[organ] = {
            "trackA_locked_open": [ta["fetal_locked_closed_n"], ta["adult_gained_open_n"]],
            "gold_locked_open": [tg["fetal_locked_closed_n"], tg["adult_gained_open_n"]],
            "trackB_locked_open": [tb["fetal_locked_closed_n"], tb["adult_gained_open_n"]],
            "trackA_vs_trackB": {"or": round(float(or_ab), 3), "p": round(float(p_ab), 4)},
            "gold_vs_trackB": {"or": round(float(or_gb), 3), "p": round(float(p_gb), 4)},
        }

    return {
        "mod14_kpi": m14.get("kpi_headline"),
        "mod14_platforms": m14["pillar1_blindspot_audit"]["platform_table"],
        "mod14_firewall_v231": fw_v231,
        "mod14_strict_tier1_unique_pairs": strict_tier1_unique_pairs,
        "mod14_tier2b_quarantined_rows": tier2b_rows,
        "mod14_perm_enrichment_36tests": perms,
        "mod14_perm_fdr_pass_count": len(fdr_pass),
        "mod14_perm_fdr_pass_entries": fdr_pass,
        "mod14_key_clinical_signatures": key_sigs,
        "mod15_kpi": m15.get("kpi_headline"),
        "mod15_encode_12strata": enc_by_organ,
        "mod15_organ_summary": org_sum,
        "mod15_within_organ_trackA_vs_trackB": within_organ_tests,
        "mod15_bivprom2_top": m15["pillar2_bivprom2_enrichment"][:6],
        "mod15_bridges_n": len(m15["pillar4_threeway_bivprom2_plasma_bridges"]),
    }


def audit_core_network() -> dict:
    con = sqlite3.connect(REPO_DIR / "pepatlas.sqlite")
    cur = con.cursor()
    top_pairs = cur.execute("SELECT cv, gi, n_dirA, n_dirB, total FROM organ_pair ORDER BY total DESC LIMIT 10").fetchall()
    all_pairs = cur.execute("SELECT cv, gi, n_dirA, n_dirB FROM organ_pair").fetchall()
    a_arr = np.array([r[2] for r in all_pairs], dtype=float)
    b_arr = np.array([r[3] for r in all_pairs], dtype=float)
    w_stat, w_p = stats.wilcoxon(a_arr, b_arr)
    # Exact 2^9 = 512 GI-organ cluster sign-flip permutation accounting for dyadic row/column dependence
    gis = sorted({r[1] for r in all_pairs})
    gi_diffs = np.array([sum(r[2] - r[3] for r in all_pairs if r[1] == g) for g in gis], dtype=float)
    obs_diff = float(gi_diffs.sum())
    gi_null = [float(sum(gi_diffs[k] * (1 if (m >> k) & 1 else -1) for k in range(len(gis)))) for m in range(1 << len(gis))]
    p_gi_cluster = float(np.mean(np.abs(gi_null) >= abs(obs_diff)))

    tier_mat = cur.execute(
        "SELECT h.host_track, p.evo_tier, COUNT(*) FROM host h JOIN peptide p ON h.ensg=p.ensg "
        "GROUP BY h.host_track, p.evo_tier ORDER BY h.host_track, p.evo_tier"
    ).fetchall()
    tau_a = [r[0] for r in cur.execute("SELECT p.tau54 FROM peptide p JOIN host h ON p.ensg=h.ensg WHERE h.host_track='Track-A' AND p.tau54 IS NOT NULL").fetchall()]
    tau_b = [r[0] for r in cur.execute("SELECT p.tau54 FROM peptide p JOIN host h ON p.ensg=h.ensg WHERE h.host_track='Track-B' AND p.tau54 IS NOT NULL").fetchall()]
    _, p_tau = stats.mannwhitneyu(tau_a, tau_b, alternative="two-sided")

    # 1:1 log1p(max_tpm)-matched Track-A vs Track-B Yanai tau negative control
    tpm_rows = cur.execute(
        "SELECT h.ensg, h.host_track, p.tau54, MAX(e.median_tpm) "
        "FROM host h JOIN peptide p ON h.ensg=p.ensg JOIN expression e ON h.ensg=e.ensg "
        "WHERE p.tau54 IS NOT NULL GROUP BY h.ensg"
    ).fetchall()
    ta_t = [r for r in tpm_rows if r[1] == "Track-A"]
    tb_t = [r for r in tpm_rows if r[1] == "Track-B"]
    ta_tau_a = np.array([r[2] for r in ta_t], dtype=float)
    ta_ltpm = np.log1p([r[3] for r in ta_t])
    tb_tau_a = np.array([r[2] for r in tb_t], dtype=float)
    tb_ltpm = np.log1p([r[3] for r in tb_t])
    used, m_tb_tau = set(), []
    ord_ta = np.argsort(ta_ltpm)
    for idx in ord_ta:
        best_j = min((j for j in range(len(tb_ltpm)) if j not in used), key=lambda j: abs(tb_ltpm[j] - ta_ltpm[idx]))
        used.add(best_j)
        m_tb_tau.append(tb_tau_a[best_j])
    m_tb_tau_arr = np.array(m_tb_tau, dtype=float)
    _, p_tau_matched_mwu = stats.mannwhitneyu(ta_tau_a[ord_ta], m_tb_tau_arr, alternative="two-sided")
    _, p_tau_matched_wilc = stats.wilcoxon(ta_tau_a[ord_ta] - m_tb_tau_arr)

    ms_breakdown = cur.execute(
        "SELECT h.host_track, EXISTS(SELECT 1 FROM gold_candidates g WHERE g.ensg=p.ensg) AS is_gold, COUNT(*) "
        "FROM peptide p JOIN host h ON p.ensg=h.ensg WHERE p.is_ms_peptidein=1 GROUP BY h.host_track, is_gold"
    ).fetchall()
    as_track_a = cur.execute("SELECT COUNT(*) FROM host WHERE host_track='Track-A' AND symbol LIKE '%-AS%'").fetchone()[0]
    as_gold = cur.execute("SELECT COUNT(*) FROM gold_candidates WHERE symbol LIKE '%-AS%'").fetchone()[0]
    con.close()
    return {
        "top_10_organ_pairs": top_pairs,
        "dirA_vs_dirB_36pairs": {
            "sum_dirA": int(a_arr.sum()), "sum_dirB": int(b_arr.sum()),
            "ratio_A_over_B": round(float(a_arr.sum() / b_arr.sum()), 3),
            "wilcoxon_stat": float(w_stat), "wilcoxon_p": float(w_p),
            "dyadic_gi_cluster_signflip_p": round(p_gi_cluster, 4),
        },
        "track_by_evo_tier": tier_mat,
        "tau54_trackA_vs_trackB": {
            "trackA_median": round(float(np.median(tau_a)), 4),
            "trackB_median": round(float(np.median(tau_b)), 4),
            "mwu_p": float(p_tau),
            "tpm_matched_trackB_median": round(float(np.median(m_tb_tau_arr)), 4),
            "tpm_matched_mwu_p": float(p_tau_matched_mwu),
            "tpm_matched_wilcoxon_p": float(p_tau_matched_wilc),
        },
        "trackA_antisense_counts": {"trackA_AS_hosts": int(as_track_a), "gold_AS_hosts": int(as_gold)},
        "ms_peptidein_breakdown": ms_breakdown,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="EvoCardioGI-PepAtlas Multi-Omics & 4-Tier Firewall Benchmark")
    ap.add_argument("--repo-dir", type=str, default=None)
    args = ap.parse_args()
    if args.repo_dir:
        REPO_DIR = resolve_repo_dir(args.repo_dir)

    res = {
        "mod6_xgboost_and_convergence": audit_mod6_xgboost(),
        "mod14_and_mod15": audit_mod14_and_mod15(),
        "core_network_stats": audit_core_network(),
    }
    out_file = OUT_DIR / "bench4_multiomics_stats.json"
    out_file.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"Wrote {out_file}")
    fw = res["mod14_and_mod15"]["mod14_firewall_v231"]
    print("4-Tier Firewall v2.3.1:", json.dumps(fw, indent=2))
    print("36-test perm BH-FDR < 0.05 count:", res["mod14_and_mod15"]["mod14_perm_fdr_pass_count"])
    print("ENCODE 12-strata adult/fetal merged ratios:", {k: v["adult_over_fetal_merged_ratio"] for k, v in res["mod14_and_mod15"]["mod15_encode_12strata"].items()})
    print("ENCODE Track-A vs Track-B Heart/Liver:", {k: res["mod14_and_mod15"]["mod15_within_organ_trackA_vs_trackB"][k] for k in ["Heart", "Liver"]})
    print("MS peptidein breakdown:", res["core_network_stats"]["ms_peptidein_breakdown"])
