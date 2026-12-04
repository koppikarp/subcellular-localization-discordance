"""2v1 triangulation across OpenCell, HPA, and grassp with mandatory HEK293T confounding control."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"


def _to_set(val: object) -> set[str]:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return set()
    s = str(val).strip()
    if not s or s.lower() in {"nan", "none"}:
        return set()
    return {x.strip() for x in s.split("|") if x.strip()}


def classify_triangulation(oc: set[str], hpa: set[str], gp: set[str]) -> tuple[str, str, str]:
    """Return (triangulation_class, discordance_type, bridge_modality) using strict set overlap."""
    oc_hpa = bool(oc & hpa)
    oc_gp = bool(oc & gp)
    hpa_gp = bool(hpa & gp)
    all3 = bool(oc & hpa & gp)

    if all3:
        if oc == hpa == gp:
            return "Full_3way_agreement", "Exact_match", "None"
        return "Full_3way_agreement", "Partial_multiloc_difference", "None"

    n_pairs = int(oc_hpa) + int(oc_gp) + int(hpa_gp)
    if n_pairs >= 2:
        if n_pairs == 3:
            bridge = "Circular_3pair"
        elif oc_hpa and oc_gp:
            bridge = "OpenCell_bridges_HPA_GP"
        elif oc_hpa and hpa_gp:
            bridge = "HPA_bridges_OC_GP"
        else:
            bridge = "grassp_bridges_OC_HPA"
        return "Partial_multiloc_bridge", "Partial_multiloc_bridge", bridge

    if hpa_gp and not oc_hpa and not oc_gp:
        return "OpenCell_only_outlier", "Strict_2v1_outlier", "None"
    if oc_gp and not oc_hpa and not hpa_gp:
        return "HPA_only_outlier", "Strict_2v1_outlier", "None"
    if oc_hpa and not oc_gp and not hpa_gp:
        return "grassp_only_outlier", "Strict_2v1_outlier", "None"
    return "3way_disagreement", "Strict_3way_disagreement", "None"


def _hek_ms_partition(oc_s: set[str], hein_s: set[str], frank_s: set[str]) -> tuple[bool | None, bool | None, bool, str]:
    a_hein = bool(oc_s & hein_s) if hein_s else None
    a_frank = bool(oc_s & frank_s) if frank_s else None
    measured = [x for x in [a_hein, a_frank] if x is not None]
    any_agree = any(measured) if measured else False
    if not measured:
        status = "Unresolved_not_in_HEK293T_MS"
    elif any_agree:
        status = "Candidate_HEK293T_plasticity"
    else:
        status = "True_candidate_tagging_artifact"
    return a_hein, a_frank, any_agree, status


def build_pre_table() -> pd.DataFrame:
    oc = pd.read_parquet(PROC / "harmonized_opencell.parquet")
    hpa = pd.read_parquet(PROC / "harmonized_hpa.parquet")
    gp = pd.read_parquet(PROC / "harmonized_grassp_panhuman.parquet")
    hein = pd.read_parquet(PROC / "harmonized_grassp_hein25.parquet")
    frank = pd.read_parquet(PROC / "harmonized_grassp_frank26.parquet")
    uf = pd.read_parquet(PROC / "uniprot_features.parquet")

    df = oc.merge(hpa, on="uniprot_id", how="inner").merge(gp, on="uniprot_id", how="inner")
    df = df.merge(hein, on="uniprot_id", how="left").merge(frank, on="uniprot_id", how="left")
    df = df.merge(uf, on="uniprot_id", how="left")

    classes_full, disc_types, bridges, classes_prim = [], [], [], []
    for d in df[
        ["oc_full_set", "hpa_full_set", "gp_full_set", "oc_primary_set", "hpa_primary_set", "gp_primary_set"]
    ].to_dict("records"):
        c_full, dt, br = classify_triangulation(
            _to_set(d["oc_full_set"]), _to_set(d["hpa_full_set"]), _to_set(d["gp_full_set"])
        )
        c_prim, _, _ = classify_triangulation(
            _to_set(d["oc_primary_set"]), _to_set(d["hpa_primary_set"]), _to_set(d["gp_primary_set"])
        )
        classes_full.append(c_full)
        disc_types.append(dt)
        bridges.append(br)
        classes_prim.append(c_prim)

    df["triangulation_class"] = classes_full
    df["discordance_type"] = disc_types
    df["bridge_modality"] = bridges
    df["triangulation_primary_class"] = classes_prim

    oc_agrees_hein, oc_agrees_frank, hek_ms_any_agrees_oc = [], [], []
    hek_ms_status, hek_ms_prim_status, grassp_assay_split, grassp_prim_assay_split = [], [], [], []

    for d in df[
        [
            "oc_full_set",
            "hpa_full_set",
            "oc_primary_set",
            "hpa_primary_set",
            "hein25_full_set",
            "frank26_full_set",
            "hein25_primary_set",
            "frank26_primary_set",
        ]
    ].to_dict("records"):
        oc_s = _to_set(d["oc_full_set"])
        hpa_s = _to_set(d["hpa_full_set"])
        hein_s = _to_set(d["hein25_full_set"])
        frank_s = _to_set(d["frank26_full_set"])

        a_hein, a_frank, any_agree, st = _hek_ms_partition(oc_s, hein_s, frank_s)
        oc_agrees_hein.append(a_hein)
        oc_agrees_frank.append(a_frank)
        hek_ms_any_agrees_oc.append(any_agree)
        hek_ms_status.append(st)

        _, _, _, st_prim = _hek_ms_partition(
            _to_set(d["oc_primary_set"]), _to_set(d["hein25_primary_set"]), _to_set(d["frank26_primary_set"])
        )
        hek_ms_prim_status.append(st_prim)

        oc_hpa = oc_s & hpa_s
        h_ok = bool(hein_s & oc_hpa) if (hein_s and oc_hpa) else None
        f_ok = bool(frank_s & oc_hpa) if (frank_s and oc_hpa) else None
        if h_ok is None or f_ok is None:
            grassp_assay_split.append("Incomplete_HEK293T_coverage")
        elif (not f_ok) and h_ok:
            grassp_assay_split.append("DC_only_failure")
        elif (not h_ok) and f_ok:
            grassp_assay_split.append("OrgIP_only_failure")
        elif (not h_ok) and (not f_ok):
            grassp_assay_split.append("Both_DC_and_OrgIP_failure")
        else:
            grassp_assay_split.append("Neither_HEK293T_fails_panhuman_integration_only")

        oc_hpa_p = _to_set(d["oc_primary_set"]) & _to_set(d["hpa_primary_set"])
        hein_p = _to_set(d["hein25_primary_set"])
        frank_p = _to_set(d["frank26_primary_set"])
        hp_ok = bool(hein_p & oc_hpa_p) if (hein_p and oc_hpa_p) else None
        fp_ok = bool(frank_p & oc_hpa_p) if (frank_p and oc_hpa_p) else None
        if hp_ok is None or fp_ok is None:
            grassp_prim_assay_split.append("Incomplete_HEK293T_coverage")
        elif (not fp_ok) and hp_ok:
            grassp_prim_assay_split.append("DC_only_failure")
        elif (not hp_ok) and fp_ok:
            grassp_prim_assay_split.append("OrgIP_only_failure")
        elif (not hp_ok) and (not fp_ok):
            grassp_prim_assay_split.append("Both_DC_and_OrgIP_failure")
        else:
            grassp_prim_assay_split.append("Neither_HEK293T_fails_panhuman_integration_only")

    df["oc_agrees_hein25"] = oc_agrees_hein
    df["oc_agrees_frank26"] = oc_agrees_frank
    df["hek293t_ms_agrees_oc"] = hek_ms_any_agrees_oc
    df["opencell_outlier_ms_partition"] = np.where(
        df["triangulation_class"] == "OpenCell_only_outlier",
        hek_ms_status,
        "Not_OpenCell_outlier",
    )
    df["opencell_primary_outlier_ms_partition"] = np.where(
        df["triangulation_primary_class"] == "OpenCell_only_outlier",
        hek_ms_prim_status,
        "Not_OpenCell_outlier",
    )
    df["grassp_assay_split"] = np.where(
        df["triangulation_class"] == "grassp_only_outlier",
        grassp_assay_split,
        "Not_grassp_outlier",
    )
    df["grassp_primary_assay_split"] = np.where(
        df["triangulation_primary_class"] == "grassp_only_outlier",
        grassp_prim_assay_split,
        "Not_grassp_outlier",
    )
    return df


def finalize_with_hpa_hek293(df: pd.DataFrame) -> pd.DataFrame:
    hek_path = PROC / "hpa_hek293_outliers.parquet"
    if hek_path.exists():
        hek_df = pd.read_parquet(hek_path)
        df = df.merge(hek_df, on="uniprot_id", how="left")
    else:
        df["hpa_hek293_stained"] = False
        df["hpa_hek293_locations_raw"] = ""
        df["hpa_hek293_core_set"] = ""
        df["hpa_cell_lines_stained"] = ""

    final_part, final_prim_part = [], []
    for d in df[
        [
            "triangulation_class",
            "triangulation_primary_class",
            "opencell_outlier_ms_partition",
            "opencell_primary_outlier_ms_partition",
            "oc_full_set",
            "oc_primary_set",
            "hpa_hek293_stained",
            "hpa_hek293_core_set",
        ]
    ].to_dict("records"):
        hek_hpa_s = _to_set(d["hpa_hek293_core_set"])
        stained = bool(d["hpa_hek293_stained"]) if pd.notna(d["hpa_hek293_stained"]) else False

        if d["triangulation_class"] != "OpenCell_only_outlier":
            final_part.append("Not_OpenCell_outlier")
        else:
            ms_p = d["opencell_outlier_ms_partition"]
            agrees_hek_hpa = stained and bool(_to_set(d["oc_full_set"]) & hek_hpa_s)
            if ms_p == "Candidate_HEK293T_plasticity" or agrees_hek_hpa:
                final_part.append("Candidate_HEK293T_plasticity")
            elif ms_p == "True_candidate_tagging_artifact":
                final_part.append("True_candidate_tagging_artifact")
            else:
                final_part.append("Unresolved_not_in_HEK293T_MS")

        if d["triangulation_primary_class"] != "OpenCell_only_outlier":
            final_prim_part.append("Not_OpenCell_outlier")
        else:
            ms_p = d["opencell_primary_outlier_ms_partition"]
            agrees_hek_hpa = stained and bool(_to_set(d["oc_primary_set"]) & hek_hpa_s)
            if ms_p == "Candidate_HEK293T_plasticity" or agrees_hek_hpa:
                final_prim_part.append("Candidate_HEK293T_plasticity")
            elif ms_p == "True_candidate_tagging_artifact":
                final_prim_part.append("True_candidate_tagging_artifact")
            else:
                final_prim_part.append("Unresolved_not_in_HEK293T_MS")

    df["opencell_outlier_partition"] = final_part
    df["opencell_primary_outlier_partition"] = final_prim_part
    return df


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--stage", choices=["pre", "final"], required=True)
    args = p.parse_args()

    if args.stage == "pre":
        df = build_pre_table()
        df.to_parquet(PROC / "triangulated_pre.parquet", index=False)
        mask = (df["triangulation_class"] == "OpenCell_only_outlier") | (
            df["triangulation_primary_class"] == "OpenCell_only_outlier"
        )
        outliers = df.loc[
            mask,
            ["uniprot_id", "oc_gene", "hpa_ensg_id", "triangulation_class", "triangulation_primary_class"],
        ]
        outliers.to_csv(PROC / "opencell_outliers_for_hpa_hek.csv", index=False)
        print("2v1 Triangulation Counts (Strict Multi-label):")
        print(df["triangulation_class"].value_counts())
        print("\nBridge Modality Counts:")
        print(df["bridge_modality"].value_counts())
        print("\nDiscordance Type Counts:")
        print(df["discordance_type"].value_counts())
        print("\n2v1 Triangulation Counts (Primary Top-1):")
        print(df["triangulation_primary_class"].value_counts())
        print("\nOpenCell Outliers queued for HPA HEK 293 XML check:", len(outliers))
    else:
        df = pd.read_parquet(PROC / "triangulated_pre.parquet")
        df = finalize_with_hpa_hek293(df)
        assert len(df) == 1087, f"Expected 1087 rows, got {len(df)}"
        assert df["uniprot_id"].is_unique, "Duplicate canonical uniprot_id found!"
        assert df["triangulation_class"].notna().all(), "NaN in triangulation_class!"
        df.to_parquet(RES / "master_triangulation.parquet", index=False)
        df.to_csv(RES / "master_triangulation.csv", index=False)
        print("Saved master_triangulation.parquet & .csv:", df.shape)
        print("Final Strict OpenCell Outlier Partition:")
        print(df.loc[df["triangulation_class"] == "OpenCell_only_outlier", "opencell_outlier_partition"].value_counts())
        print("Final Primary OpenCell Outlier Partition:")
        print(df.loc[df["triangulation_primary_class"] == "OpenCell_only_outlier", "opencell_primary_outlier_partition"].value_counts())


if __name__ == "__main__":
    main()
