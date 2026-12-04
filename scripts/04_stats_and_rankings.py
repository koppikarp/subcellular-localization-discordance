"""Hypothesis testing (Fisher/MWU + BH FDR), sensitivity checks, multi-localization asymmetry, and top-20 rankings."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.contingency_tables import mcnemar
from statsmodels.stats.multitest import multipletests

ROOT = Path("/Users/pratik/Development/Comparison")
RES = ROOT / "results"


def _to_set(val: object) -> set[str]:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return set()
    s = str(val).strip()
    if not s or s.lower() in {"nan", "none"}:
        return set()
    return {x.strip() for x in s.split("|") if x.strip()}


def engineer_features(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    is_n = df["oc_tagged_terminus"] == "N"
    is_c = df["oc_tagged_terminus"] == "C"

    df["oc_is_n_tag"] = is_n
    df["oc_is_c_tag"] = is_c
    df["has_terminal_tm"] = df["has_nterm_tm"] | df["has_cterm_tm"]
    df["has_nterm_targeting_or_tm"] = df["has_nterm_targeting"] | df["has_nterm_tm"]
    df["has_cterm_targeting_or_tm"] = df["has_cterm_targeting"] | df["has_cterm_tm"]

    df["terminus_matched_targeting"] = (is_n & df["has_nterm_targeting"]) | (is_c & df["has_cterm_targeting"])
    df["terminus_matched_targeting_or_tm"] = (
        (is_n & df["has_nterm_targeting_or_tm"]) | (is_c & df["has_cterm_targeting_or_tm"])
    )
    df["terminus_matched_tm"] = (is_n & df["has_nterm_tm"]) | (is_c & df["has_cterm_tm"])

    df["is_small_lt150aa"] = df["length"] < 150
    df["is_small_lt200aa"] = df["length"] < 200
    q75_deg = df["oc_total_degree"].quantile(0.75)
    df["oc_high_degree_q75"] = df["oc_total_degree"] >= q75_deg
    df["oc_uncurated_no_info"] = df["oc_insertion_justification_type"].fillna("") == "no_information"

    # HPA features
    df["hpa_low_reliability"] = df["hpa_reliability"].isin(["Uncertain", "Approved"])
    df["hpa_uncertain_only"] = df["hpa_reliability"] == "Uncertain"
    df["hpa_high_reliability"] = df["hpa_reliability"].isin(["Enhanced", "Supported"])
    df["hpa_rna_cellline_specific"] = df["hpa_rna_cellline_spec"].isin(
        ["Cell line enriched", "Group enriched", "Cell line enhanced"]
    )

    # Consensus sets
    sol_cyto_oc_gp = []
    cond_oc_gp = []
    cond_oc_hpa = []
    cond_oc_hpa_centro = []
    for d in df[
        [
            "oc_full_set",
            "hpa_full_set",
            "gp_full_set",
            "tm_count",
            "oc_has_condensate_raw",
            "hpa_has_condensate_raw",
            "gp_has_condensate_raw",
        ]
    ].to_dict("records"):
        oc_s = _to_set(d["oc_full_set"])
        hpa_s = _to_set(d["hpa_full_set"])
        gp_s = _to_set(d["gp_full_set"])
        oc_gp = oc_s & gp_s
        oc_hpa = oc_s & hpa_s
        sol_cyto_oc_gp.append(("Cytoplasm/Cytosol" in oc_gp) and (int(d["tm_count"]) == 0))
        cond_oc_gp.append(
            bool(oc_gp & {"Nucleolus", "RNA granules/P-body"})
            or (bool(d["oc_has_condensate_raw"]) and bool(d["gp_has_condensate_raw"]))
        )
        c_oh = bool(oc_hpa & {"Nucleolus", "RNA granules/P-body"}) or (
            bool(d["oc_has_condensate_raw"]) and bool(d["hpa_has_condensate_raw"])
        )
        cond_oc_hpa.append(c_oh)
        cond_oc_hpa_centro.append(c_oh or ("Centrosome" in oc_hpa))

    df["soluble_cytosolic_consensus_oc_gp"] = sol_cyto_oc_gp
    df["consensus_condensate_oc_gp"] = cond_oc_gp
    df["consensus_condensate_oc_hpa"] = cond_oc_hpa
    df["consensus_condensate_oc_hpa_incl_centro"] = cond_oc_hpa_centro
    df["isoform_ge3"] = df["isoform_count"] >= 3
    return df


def fisher_row(
    family: str,
    test_id: str,
    comparison: str,
    feature: str,
    case_df: pd.DataFrame,
    bg_df: pd.DataFrame,
    col: str,
) -> dict:
    c_vals = case_df[col].fillna(False).astype(bool)
    b_vals = bg_df[col].fillna(False).astype(bool)
    k_c, n_c = int(c_vals.sum()), int(len(c_vals))
    k_b, n_b = int(b_vals.sum()), int(len(b_vals))
    table = [[k_c, n_c - k_c], [k_b, n_b - k_b]]
    odds, p = stats.fisher_exact(table, alternative="two-sided")
    return {
        "hypothesis_family": family,
        "test_id": test_id,
        "comparison": comparison,
        "feature": feature,
        "test_type": "Fisher_exact",
        "n_case": n_c,
        "k_or_median_case": float(k_c),
        "rate_or_iqr_case": round(k_c / n_c, 4) if n_c else np.nan,
        "n_bg": n_b,
        "k_or_median_bg": float(k_b),
        "rate_or_iqr_bg": round(k_b / n_b, 4) if n_b else np.nan,
        "effect_size_label": "odds_ratio",
        "effect_size": float(odds),
        "p_value": float(p),
    }


def mwu_row(
    family: str,
    test_id: str,
    comparison: str,
    feature: str,
    case_df: pd.DataFrame,
    bg_df: pd.DataFrame,
    col: str,
) -> dict:
    c_vals = pd.to_numeric(case_df[col], errors="coerce").dropna().to_numpy()
    b_vals = pd.to_numeric(bg_df[col], errors="coerce").dropna().to_numpy()
    n_c, n_b = len(c_vals), len(b_vals)
    if n_c == 0 or n_b == 0:
        return {
            "hypothesis_family": family,
            "test_id": test_id,
            "comparison": comparison,
            "feature": feature,
            "test_type": "Mann_Whitney_U",
            "n_case": n_c,
            "k_or_median_case": np.nan,
            "rate_or_iqr_case": np.nan,
            "n_bg": n_b,
            "k_or_median_bg": np.nan,
            "rate_or_iqr_bg": np.nan,
            "effect_size_label": "rank_biserial_r",
            "effect_size": np.nan,
            "p_value": 1.0,
        }
    u_stat, p = stats.mannwhitneyu(c_vals, b_vals, alternative="two-sided")
    r_rb = (2.0 * u_stat) / (n_c * n_b) - 1.0
    iqr_c = float(np.percentile(c_vals, 75) - np.percentile(c_vals, 25))
    iqr_b = float(np.percentile(b_vals, 75) - np.percentile(b_vals, 25))
    return {
        "hypothesis_family": family,
        "test_id": test_id,
        "comparison": comparison,
        "feature": feature,
        "test_type": "Mann_Whitney_U",
        "n_case": n_c,
        "k_or_median_case": float(np.median(c_vals)),
        "rate_or_iqr_case": round(iqr_c, 4),
        "n_bg": n_b,
        "k_or_median_bg": float(np.median(b_vals)),
        "rate_or_iqr_bg": round(iqr_b, 4),
        "effect_size_label": "rank_biserial_r",
        "effect_size": round(float(r_rb), 4),
        "p_value": float(p),
    }


def run_hypothesis_tests(df: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict] = []
    bg_strict = df[df["triangulation_class"] == "Full_3way_agreement"]
    bg_prim = df[df["triangulation_primary_class"] == "Full_3way_agreement"]

    # --- Family A: OpenCell-only outliers ---
    oc_groups = [
        ("OC_strict_all", df[df["triangulation_class"] == "OpenCell_only_outlier"], bg_strict, "Strict_OC_vs_3wayAgree"),
        ("OC_strict_true_artifact", df[df["opencell_outlier_partition"] == "True_candidate_tagging_artifact"], bg_strict, "Strict_OC_TrueArtifact_vs_3wayAgree"),
        ("OC_primary_all", df[df["triangulation_primary_class"] == "OpenCell_only_outlier"], bg_prim, "Primary_OC_vs_3wayAgree"),
        ("OC_primary_true_artifact", df[df["opencell_primary_outlier_partition"] == "True_candidate_tagging_artifact"], bg_prim, "Primary_OC_TrueArtifact_vs_3wayAgree"),
    ]
    oc_bin_features = [
        "has_signal_peptide",
        "has_mito_transit",
        "has_nterm_targeting",
        "has_kdel_hdel",
        "has_caax_seq",
        "has_gpi_anchor",
        "has_pts1",
        "has_cterm_lipidation",
        "has_cterm_targeting",
        "terminus_matched_targeting",
        "terminus_matched_targeting_or_tm",
        "terminus_matched_tm",
        "has_tm",
        "has_nterm_tm",
        "has_cterm_tm",
        "has_terminal_tm",
        "is_small_lt150aa",
        "is_small_lt200aa",
        "oc_high_degree_q75",
        "in_annotated_complex",
        "oc_uncurated_no_info",
    ]
    for tag, cdf, bdf, comp in oc_groups:
        for feat in oc_bin_features:
            rows.append(fisher_row("A_OpenCell", f"{tag}_{feat}", comp, feat, cdf, bdf, feat))
        rows.append(mwu_row("A_OpenCell", f"{tag}_length_mwu", comp, "length", cdf, bdf, "length"))
        rows.append(mwu_row("A_OpenCell", f"{tag}_degree_mwu", comp, "oc_total_degree", cdf, bdf, "oc_total_degree"))

    # Variant 1: Terminus-matched contrast (N-tag vs C-tag within outliers, and stratified vs background)
    for tag, cdf, bdf in [
        ("OC_strict_all", df[df["triangulation_class"] == "OpenCell_only_outlier"], bg_strict),
        ("OC_primary_all", df[df["triangulation_primary_class"] == "OpenCell_only_outlier"], bg_prim),
    ]:
        c_n = cdf[cdf["oc_is_n_tag"]]
        c_c = cdf[cdf["oc_is_c_tag"]]
        for feat in ["has_nterm_targeting", "has_nterm_tm", "has_nterm_targeting_or_tm"]:
            rows.append(fisher_row("A_OpenCell", f"{tag}_NvsC_{feat}", f"{tag}_Ntag_vs_Ctag", feat, c_n, c_c, feat))
        for feat in ["has_cterm_targeting", "has_cterm_tm", "has_cterm_targeting_or_tm"]:
            rows.append(fisher_row("A_OpenCell", f"{tag}_CvsN_{feat}", f"{tag}_Ctag_vs_Ntag", feat, c_c, c_n, feat))
        # Stratified vs concordant controls
        b_n = bdf[bdf["oc_is_n_tag"]]
        b_c = bdf[bdf["oc_is_c_tag"]]
        for feat in ["has_nterm_targeting", "has_nterm_tm", "has_nterm_targeting_or_tm"]:
            rows.append(fisher_row("A_OpenCell", f"{tag}_Nstrat_{feat}", f"{tag}_Ntag_vs_3wayAgree_Ntag", feat, c_n, b_n, feat))
        for feat in ["has_cterm_targeting", "has_cterm_tm", "has_cterm_targeting_or_tm"]:
            rows.append(fisher_row("A_OpenCell", f"{tag}_Cstrat_{feat}", f"{tag}_Ctag_vs_3wayAgree_Ctag", feat, c_c, b_c, feat))

    # --- Family B: HPA-only outliers ---
    hpa_groups = [
        ("HPA_strict", df[df["triangulation_class"] == "HPA_only_outlier"], bg_strict, "Strict_HPA_vs_3wayAgree"),
        ("HPA_primary", df[df["triangulation_primary_class"] == "HPA_only_outlier"], bg_prim, "Primary_HPA_vs_3wayAgree"),
    ]
    hpa_bin_features = [
        "hpa_low_reliability",
        "hpa_uncertain_only",
        "soluble_cytosolic_consensus_oc_gp",
        "has_disordered_region",
        "has_compbias",
        "consensus_condensate_oc_gp",
        "hpa_sc_var_any",
        "hpa_sc_var_intensity",
        "hpa_sc_var_spatial",
        "hpa_cell_cycle_dep",
        "hpa_rna_cellline_specific",
        "is_dense_complex_subunit",
        "in_annotated_complex",
    ]
    for tag, cdf, bdf, comp in hpa_groups:
        for feat in hpa_bin_features:
            rows.append(fisher_row("B_HPA", f"{tag}_{feat}", comp, feat, cdf, bdf, feat))
        rows.append(mwu_row("B_HPA", f"{tag}_disorder_frac_mwu", comp, "disordered_aa_fraction", cdf, bdf, "disordered_aa_fraction"))
        rows.append(mwu_row("B_HPA", f"{tag}_rna_tau_mwu", comp, "hpa_rna_cellline_tau", cdf, bdf, "hpa_rna_cellline_tau"))
        rows.append(mwu_row("B_HPA", f"{tag}_degree_mwu", comp, "oc_total_degree", cdf, bdf, "oc_total_degree"))

    # --- Family C: grassp-only outliers ---
    gp_groups = [
        ("GP_strict", df[df["triangulation_class"] == "grassp_only_outlier"], bg_strict, "Strict_GP_vs_3wayAgree"),
        ("GP_primary", df[df["triangulation_primary_class"] == "grassp_only_outlier"], bg_prim, "Primary_GP_vs_3wayAgree"),
    ]
    gp_bin_features = [
        "consensus_condensate_oc_hpa",
        "consensus_condensate_oc_hpa_incl_centro",
        "is_peripheral_membrane",
        "has_multi_isoform",
        "isoform_ge3",
        "has_isoform_diff_loc",
        "is_dense_complex_subunit",
    ]
    for tag, cdf, bdf, comp in gp_groups:
        for feat in gp_bin_features:
            rows.append(fisher_row("C_grassp", f"{tag}_{feat}", comp, feat, cdf, bdf, feat))
        rows.append(mwu_row("C_grassp", f"{tag}_isoform_count_mwu", comp, "isoform_count", cdf, bdf, "isoform_count"))

    # Variant 2 (Assay-type split): Both DC & OrgIP failure vs 3wayAgree, and DC_only vs Both
    gp_both = df[df["grassp_assay_split"] == "Both_DC_and_OrgIP_failure"]
    gp_dc = df[df["grassp_assay_split"] == "DC_only_failure"]
    gp_prim_both = df[df["grassp_primary_assay_split"] == "Both_DC_and_OrgIP_failure"]
    gp_prim_dc = df[df["grassp_primary_assay_split"] == "DC_only_failure"]
    for feat in ["consensus_condensate_oc_hpa", "is_peripheral_membrane", "has_multi_isoform", "has_isoform_diff_loc"]:
        rows.append(fisher_row("C_grassp", f"GP_strict_BothFail_{feat}", "Strict_GP_BothFail_vs_3wayAgree", feat, gp_both, bg_strict, feat))
        rows.append(fisher_row("C_grassp", f"GP_prim_BothFail_{feat}", "Primary_GP_BothFail_vs_3wayAgree", feat, gp_prim_both, bg_prim, feat))
        rows.append(fisher_row("C_grassp", f"GP_prim_DCOnlyFail_{feat}", "Primary_GP_DCOnlyFail_vs_3wayAgree", feat, gp_prim_dc, bg_prim, feat))
        rows.append(fisher_row("C_grassp", f"GP_prim_DC_vs_Both_{feat}", "Primary_GP_DCOnly_vs_BothFail", feat, gp_prim_dc, gp_prim_both, feat))

    res = pd.DataFrame(rows)

    # BH FDR within each family and globally
    res["q_value_family"] = np.nan
    for fam, idx in res.groupby("hypothesis_family").groups.items():
        _, q_fam, _, _ = multipletests(res.loc[idx, "p_value"].to_numpy(), method="fdr_bh")
        res.loc[idx, "q_value_family"] = q_fam
    _, q_glob, _, _ = multipletests(res["p_value"].to_numpy(), method="fdr_bh")
    res["q_value_global"] = q_glob
    res = res.sort_values(["hypothesis_family", "p_value"]).reset_index(drop=True)
    return res


def run_sensitivity_checks(df: pd.DataFrame) -> pd.DataFrame:
    filters = [
        ("Baseline_all", pd.Series(True, index=df.index)),
        ("grassp_prob_gt_0.7", df["gp_top1_prob"] > 0.70),
        ("grassp_prob_gt_0.8", df["gp_top1_prob"] > 0.80),
        ("HPA_Enhanced_or_Supported", df["hpa_high_reliability"]),
        ("Combined_gp_gt_0.7_and_HPA_EnhSup", (df["gp_top1_prob"] > 0.70) & df["hpa_high_reliability"]),
    ]
    rows = []
    for name, mask in filters:
        sub = df[mask]
        vc = sub["triangulation_class"].value_counts()
        n = len(sub)
        bg = sub[sub["triangulation_class"] == "Full_3way_agreement"]
        oc = sub[sub["triangulation_class"] == "OpenCell_only_outlier"]
        hp = sub[sub["triangulation_class"] == "HPA_only_outlier"]
        gp = sub[sub["triangulation_class"] == "grassp_only_outlier"]

        # Key hallmark ORs under each sensitivity filter
        _, p_oc_tm = stats.fisher_exact(
            [
                [int(oc["has_terminal_tm"].sum()), len(oc) - int(oc["has_terminal_tm"].sum())],
                [int(bg["has_terminal_tm"].sum()), len(bg) - int(bg["has_terminal_tm"].sum())],
            ]
        )
        or_oc_tm, _ = stats.fisher_exact(
            [
                [int(oc["has_terminal_tm"].sum()), len(oc) - int(oc["has_terminal_tm"].sum())],
                [int(bg["has_terminal_tm"].sum()), len(bg) - int(bg["has_terminal_tm"].sum())],
            ]
        )
        or_hpa_rel, p_hpa_rel = stats.fisher_exact(
            [
                [int(hp["hpa_low_reliability"].sum()), len(hp) - int(hp["hpa_low_reliability"].sum())],
                [int(bg["hpa_low_reliability"].sum()), len(bg) - int(bg["hpa_low_reliability"].sum())],
            ]
        )
        or_gp_cond, p_gp_cond = stats.fisher_exact(
            [
                [int(gp["consensus_condensate_oc_hpa"].sum()), len(gp) - int(gp["consensus_condensate_oc_hpa"].sum())],
                [int(bg["consensus_condensate_oc_hpa"].sum()), len(bg) - int(bg["consensus_condensate_oc_hpa"].sum())],
            ]
        )

        rows.append(
            {
                "filter_name": name,
                "n_total": n,
                "n_Full_3way_agreement": int(vc.get("Full_3way_agreement", 0)),
                "pct_Full_3way_agreement": round(100.0 * vc.get("Full_3way_agreement", 0) / n, 2),
                "n_Partial_multiloc_bridge": int(vc.get("Partial_multiloc_bridge", 0)),
                "n_OpenCell_only_outlier": int(vc.get("OpenCell_only_outlier", 0)),
                "pct_OpenCell_only_outlier": round(100.0 * vc.get("OpenCell_only_outlier", 0) / n, 2),
                "n_HPA_only_outlier": int(vc.get("HPA_only_outlier", 0)),
                "pct_HPA_only_outlier": round(100.0 * vc.get("HPA_only_outlier", 0) / n, 2),
                "n_grassp_only_outlier": int(vc.get("grassp_only_outlier", 0)),
                "pct_grassp_only_outlier": round(100.0 * vc.get("grassp_only_outlier", 0) / n, 2),
                "n_3way_disagreement": int(vc.get("3way_disagreement", 0)),
                "OR_OC_terminal_tm": round(float(or_oc_tm), 3),
                "p_OC_terminal_tm": float(p_oc_tm),
                "OR_HPA_low_reliability": round(float(or_hpa_rel), 3),
                "p_HPA_low_reliability": float(p_hpa_rel),
                "OR_GP_condensate": round(float(or_gp_cond), 3),
                "p_GP_condensate": float(p_gp_cond),
            }
        )
    return pd.DataFrame(rows)


def run_multiloc_asymmetry(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    # 1. Per-modality compartment cardinality & multi-localization rate (raw-concept AND core-set)
    for mod, col_raw, col_core in [
        ("OpenCell", "oc_n_concepts_raw", "oc_n_core_full"),
        ("HPA", "hpa_n_concepts_raw", "hpa_n_core_full"),
        ("grassp", "gp_n_concepts_raw", "gp_n_core_full"),
    ]:
        s_raw = df[col_raw]
        s_core = df[col_core]
        rows.append(
            {
                "section": "modality_cardinality",
                "metric": f"{mod}_raw_concepts",
                "n": len(df),
                "mean": round(float(s_raw.mean()), 4),
                "median": float(s_raw.median()),
                "pct_multiloc_ge2": round(float((s_raw >= 2).mean() * 100), 2),
                "details": f"count_ge2={int((s_raw >= 2).sum())}",
            }
        )
        rows.append(
            {
                "section": "modality_cardinality",
                "metric": f"{mod}_core_compartments",
                "n": len(df),
                "mean": round(float(s_core.mean()), 4),
                "median": float(s_core.median()),
                "pct_multiloc_ge2": round(float((s_core >= 2).mean() * 100), 2),
                "details": f"count_ge2={int((s_core >= 2).sum())}",
            }
        )

    # 2. Pairwise Wilcoxon and McNemar on raw-concept multi-localization
    pairs = [
        ("OpenCell", "oc_n_concepts_raw", "HPA", "hpa_n_concepts_raw"),
        ("OpenCell", "oc_n_concepts_raw", "grassp", "gp_n_concepts_raw"),
        ("HPA", "hpa_n_concepts_raw", "grassp", "gp_n_concepts_raw"),
    ]
    for m1, c1, m2, c2 in pairs:
        w_stat, w_p = stats.wilcoxon(df[c1], df[c2])
        b1 = df[c1] >= 2
        b2 = df[c2] >= 2
        n10 = int((b1 & ~b2).sum())
        n01 = int((~b1 & b2).sum())
        mc = mcnemar([[int((b1 & b2).sum()), n10], [n01, int((~b1 & ~b2).sum())]], exact=(n10 + n01 < 25))
        rows.append(
            {
                "section": "pairwise_asymmetry_raw_concepts",
                "metric": f"{m1}_vs_{m2}",
                "n": len(df),
                "mean": round(float(df[c1].mean() - df[c2].mean()), 4),
                "median": np.nan,
                "pct_multiloc_ge2": round(float((b1.mean() - b2.mean()) * 100), 2),
                "details": f"wilcoxon_p={w_p:.3e}; {m1}_only_multiloc={n10}; {m2}_only_multiloc={n01}; mcnemar_p={mc.pvalue:.3e}",
            }
        )

    # 3. Classic dual-localized pairs
    dual_pairs = [
        ("Nucleus + Cytoplasm/Cytosol", "Nucleus", "Cytoplasm/Cytosol"),
        ("Mitochondrion + Cytoplasm/Cytosol", "Mitochondrion", "Cytoplasm/Cytosol"),
        ("ER + Golgi", "ER", "Golgi"),
        ("Nucleus + Nucleolus", "Nucleus", "Nucleolus"),
    ]
    oc_sets = [_to_set(v) for v in df["oc_full_set"]]
    hpa_sets = [_to_set(v) for v in df["hpa_full_set"]]
    gp_sets = [_to_set(v) for v in df["gp_full_set"]]

    for label, a, b in dual_pairs:
        oc_both = sum(a in s and b in s for s in oc_sets)
        hpa_both = sum(a in s and b in s for s in hpa_sets)
        gp_both = sum(a in s and b in s for s in gp_sets)
        any_both = sum((a in o and b in o) or (a in h and b in h) or (a in g and b in g) for o, h, g in zip(oc_sets, hpa_sets, gp_sets))
        rows.append(
            {
                "section": "dual_localization_pairs",
                "metric": label,
                "n": any_both,
                "mean": np.nan,
                "median": np.nan,
                "pct_multiloc_ge2": np.nan,
                "details": f"OC={oc_both}, HPA={hpa_both}, grassp={gp_both}, union_any={any_both}",
            }
        )

    return pd.DataFrame(rows)


def build_top20_lists(df: pd.DataFrame) -> None:
    # 1. OpenCell tagging artifacts (prioritize True_candidate_tagging_artifact)
    oc_sub = df[df["triangulation_class"] == "OpenCell_only_outlier"].copy()
    oc_sub["both_hek_ms_disagree"] = (oc_sub["oc_agrees_hein25"] == False) & (oc_sub["oc_agrees_frank26"] == False)
    oc_sub["score"] = (
        (oc_sub["opencell_outlier_partition"] == "True_candidate_tagging_artifact").astype(int) * 100
        + oc_sub["both_hek_ms_disagree"].astype(int) * 25
        + oc_sub["hpa_high_reliability"].astype(int) * 15
        + oc_sub["terminus_matched_targeting_or_tm"].astype(int) * 20
        + oc_sub["has_terminal_tm"].astype(int) * 10
        + oc_sub["oc_uncurated_no_info"].astype(int) * 5
        + oc_sub["gp_top1_prob"].fillna(0) * 10
    )
    oc_cols = [
        "oc_gene",
        "uniprot_id",
        "hpa_ensg_id",
        "opencell_outlier_partition",
        "oc_tagged_terminus",
        "oc_insertion_justification_type",
        "oc_raw_g3",
        "oc_raw_g2",
        "oc_full_set",
        "hpa_full_set",
        "hpa_reliability",
        "gp_full_set",
        "gp_top1_prob",
        "hein25_full_set",
        "frank26_full_set",
        "hpa_hek293_stained",
        "hpa_hek293_locations_raw",
        "length",
        "tm_count",
        "has_signal_peptide",
        "has_mito_transit",
        "has_cterm_targeting",
        "has_nterm_tm",
        "has_cterm_tm",
        "oc_total_degree",
        "score",
    ]
    oc_top = oc_sub.sort_values(["score", "gp_top1_prob"], ascending=[False, False]).head(20)[oc_cols]
    oc_top.to_csv(RES / "top20_opencell_tagging_artifacts.csv", index=False)

    # 2. HPA-only artifacts
    hpa_sub = df[df["triangulation_class"] == "HPA_only_outlier"].copy()
    hpa_sub["score"] = (
        hpa_sub["oc_has_grade3"].astype(int) * 15
        + hpa_sub["gp_top1_prob"].fillna(0) * 20
        + hpa_sub["hek293t_ms_agrees_oc"].astype(int) * 20
        + hpa_sub["hpa_low_reliability"].astype(int) * 15
        + hpa_sub["hpa_uncertain_only"].astype(int) * 10
        + hpa_sub["hpa_sc_var_any"].astype(int) * 10
        + hpa_sub["soluble_cytosolic_consensus_oc_gp"].astype(int) * 10
        + hpa_sub["is_dense_complex_subunit"].astype(int) * 10
        + hpa_sub["has_disordered_region"].astype(int) * 5
    )
    hpa_cols = [
        "oc_gene",
        "uniprot_id",
        "hpa_ensg_id",
        "hpa_reliability",
        "hpa_raw_main",
        "hpa_raw_add",
        "hpa_full_set",
        "oc_full_set",
        "gp_full_set",
        "gp_top1_prob",
        "hein25_full_set",
        "frank26_full_set",
        "hpa_sc_var_intensity",
        "hpa_sc_var_spatial",
        "hpa_cell_cycle_dep",
        "hpa_rna_cellline_spec",
        "soluble_cytosolic_consensus_oc_gp",
        "disordered_aa_fraction",
        "is_dense_complex_subunit",
        "oc_total_degree",
        "score",
    ]
    hpa_top = hpa_sub.sort_values(["score", "gp_top1_prob"], ascending=[False, False]).head(20)[hpa_cols]
    hpa_top.to_csv(RES / "top20_hpa_artifacts.csv", index=False)

    # 3. grassp-only artifacts
    gp_sub = df[df["triangulation_class"] == "grassp_only_outlier"].copy()
    gp_sub["score"] = (
        gp_sub["oc_has_grade3"].astype(int) * 15
        + gp_sub["hpa_high_reliability"].astype(int) * 20
        + (gp_sub["grassp_assay_split"] == "Both_DC_and_OrgIP_failure").astype(int) * 20
        + gp_sub["consensus_condensate_oc_hpa"].astype(int) * 15
        + gp_sub["is_peripheral_membrane"].astype(int) * 15
        + gp_sub["has_isoform_diff_loc"].astype(int) * 15
        + (gp_sub["isoform_count"] >= 3).astype(int) * 10
    )
    gp_cols = [
        "oc_gene",
        "uniprot_id",
        "grassp_assay_split",
        "gp_raw_compact",
        "gp_full_set",
        "gp_top1_prob",
        "hein25_full_set",
        "frank26_full_set",
        "oc_full_set",
        "hpa_full_set",
        "hpa_reliability",
        "consensus_condensate_oc_hpa",
        "is_peripheral_membrane",
        "isoform_count",
        "has_isoform_diff_loc",
        "gp_n_maps_detected",
        "score",
    ]
    gp_top = gp_sub.sort_values(["score", "isoform_count"], ascending=[False, False]).head(20)[gp_cols]
    gp_top.to_csv(RES / "top20_grassp_artifacts.csv", index=False)
    print(f"Saved top-20 lists: OC={len(oc_top)}, HPA={len(hpa_top)}, grassp={len(gp_top)}")


def _df_to_md(df: pd.DataFrame, include_index: bool = False) -> str:
    d = df.reset_index() if include_index else df.copy()
    cols = [str(c) for c in d.columns]
    header = "| " + " | ".join(cols) + " |"
    sep = "| " + " | ".join(["---"] * len(cols)) + " |"
    lines = [header, sep]
    for row in d.itertuples(index=False):
        lines.append("| " + " | ".join(str(x) for x in row) + " |")
    return "\n".join(lines)


def write_summary_report(
    df: pd.DataFrame,
    hyp: pd.DataFrame,
    sens: pd.DataFrame,
    asym: pd.DataFrame,
) -> None:
    vc = df["triangulation_class"].value_counts()
    vc_p = df["triangulation_primary_class"].value_counts()
    oc_part = df.loc[df["triangulation_class"] == "OpenCell_only_outlier", "opencell_outlier_partition"].value_counts()
    gp_split = df.loc[df["triangulation_class"] == "grassp_only_outlier", "grassp_assay_split"].value_counts()

    sig = hyp[hyp["q_value_family"] < 0.10].sort_values("p_value")
    sig_lines = []
    for r in sig.head(30).to_dict("records"):
        sig_lines.append(
            f"- **{r['hypothesis_family']} | {r['test_id']}** ({r['comparison']}): "
            f"case={r['k_or_median_case']}/{r['n_case']} ({r['rate_or_iqr_case']}), "
            f"bg={r['k_or_median_bg']}/{r['n_bg']} ({r['rate_or_iqr_bg']}), "
            f"{r['effect_size_label']}={r['effect_size']:.3f}, p={r['p_value']:.3e}, q_fam={r['q_value_family']:.3e}"
        )

    md = f"""# Proteome-Wide 3-Way Subcellular Localization Discordance Screen

## 1. Cohort & 2v1 Triangulation Overview
- **3-way reviewed human intersection**: **{len(df)}** canonical Swiss-Prot proteins across OpenCell (HEK293T endogenous mNG11), HPA (immunofluorescence), and grassp (pan-human MS map).
- **HEK293T MS coverage**: **{int(df['hein25_full_set'].notna().sum())}** in `Hein_2025_HEK293_WT` (OrgIP) and **{int(df['frank26_full_set'].notna().sum())}** in `Frank_2026_HEK293` (DC); **{(df['hein25_full_set'].notna() | df['frank26_full_set'].notna()).sum()}** ({100*(df['hein25_full_set'].notna() | df['frank26_full_set'].notna()).mean():.1f}%) in at least one standalone HEK293T MS map.

### Strict Multi-Label 2v1 Classification (N={len(df)})
{_df_to_md(vc.to_frame('count'), include_index=True)}

### Primary Top-1 2v1 Classification (N={len(df)})
{_df_to_md(vc_p.to_frame('count'), include_index=True)}

### HEK293T Confounding Control (Strict OpenCell-only Outliers, n={int(vc.get('OpenCell_only_outlier', 0))})
{_df_to_md(oc_part.to_frame('count'), include_index=True)}

### grassp Assay-Type Failure Split (Strict grassp-only Outliers, n={int(vc.get('grassp_only_outlier', 0))})
{_df_to_md(gp_split.to_frame('count'), include_index=True)}

## 2. Highlighted Hypothesis Test Findings (q_family < 0.10)
{chr(10).join(sig_lines) if sig_lines else "No tests reached q_family < 0.10; inspect results/hypothesis_tests.csv for full effect sizes and raw p-values."}

## 3. Sensitivity Checks (Probability & Reliability Thresholds)
{_df_to_md(sens)}

## 4. Multi-Localization Asymmetry
{_df_to_md(asym)}
"""
    (RES / "summary_report.md").write_text(md)
    print("Saved results/summary_report.md")


def main() -> None:
    df = pd.read_parquet(RES / "master_triangulation.parquet")
    df = engineer_features(df)
    # Persist engineered features back into master_triangulation
    df.to_parquet(RES / "master_triangulation.parquet", index=False)
    df.to_csv(RES / "master_triangulation.csv", index=False)

    hyp = run_hypothesis_tests(df)
    hyp.to_csv(RES / "hypothesis_tests.csv", index=False)
    print(f"Saved hypothesis_tests.csv: {hyp.shape}")

    sens = run_sensitivity_checks(df)
    sens.to_csv(RES / "sensitivity_checks.csv", index=False)
    print(f"Saved sensitivity_checks.csv: {sens.shape}")

    asym = run_multiloc_asymmetry(df)
    asym.to_csv(RES / "multiloc_asymmetry.csv", index=False)
    print(f"Saved multiloc_asymmetry.csv: {asym.shape}")

    build_top20_lists(df)
    write_summary_report(df, hyp, sens, asym)


if __name__ == "__main__":
    main()
