"""Generate interactive dark-theme Venn + Disagreement Explorer web app (artifact + offline single-file PI HTML)."""
from __future__ import annotations

import html
import json
import math
import random
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
ART_DIR = Path("/Users/pratik/.gemini/antigravity/brain/fc363b16-b9ae-4dcc-bcfa-6f1c23f32dba")
ART_ASSETS = ART_DIR / "report_assets"

# Symmetric 3-circle Venn geometry in viewBox 0 0 920 660
R = 205.0
C_OC = (365.0, 255.0)
C_HPA = (555.0, 255.0)
C_GP = (460.0, 415.0)

CURATED_NOTES = {
    "SLC2A1": ("Limitation", "C-terminal tagging on this 12-pass glucose transporter blocks normal surface trafficking and traps the protein in intracellular vesicles instead of the plasma membrane."),
    "ELOVL1": ("Limitation", "C-terminal tagging on this 7-pass ER enzyme disrupts ER localization and reroutes it into punctate vesicles, while HPA and all grassp maps recover the ER."),
    "ELOVL5": ("Limitation", "C-terminal tagging on this 7-pass ER elongase traps the protein in vesicles rather than the ER membrane."),
    "MAN1A2": ("Limitation", "N-terminal tagging near its single N-terminal transmembrane anchor mislocalizes this Golgi mannosidase into vesicles."),
    "BET1L": ("Limitation", "Tagging this small 111-residue tail-anchored SNARE shifts it from the Golgi into cytoplasmic vesicles."),
    "SC5D": ("Limitation", "C-terminal tagging on this multi-pass ER desaturase causes accumulation in vesicles instead of the ER."),
    "POLR2H": ("Limitation", "C-terminal tagging on this small 150-residue RNA polymerase subunit enriches it in the nucleolus rather than nucleoplasm."),
    "PSMC2": ("Limitation", "N-terminal tagging on this proteasome subunit concentrates it in the nucleus, whereas HPA and grassp place the bulk pool in the cytosol."),
    "RBSN": ("Limitation", "N-terminal tagging induces large cytoplasmic aggregates instead of its native endosomal localization."),
    "NUF2": ("Limitation", "C-terminal tagging highlights cytoplasmic filaments rather than nuclear and kinetochore pools seen in HPA and HEK293T mass spectrometry."),
    "KIF20A": ("Limitation", "C-terminal tagging keeps this mitotic kinesin diffuse in the cytoplasm, missing the nuclear pool seen in HPA and grassp."),
    "RABL3": ("Limitation", "N-terminal tagging diverts this small GTPase into vesicles instead of the ER."),
    "SLC9A3R2": ("Limitation", "C-terminal tagging near its PDZ-binding scaffolding tail misroutes this cortical adaptor from the plasma membrane to vesicles."),
    "EDC4": ("Limitation", "OpenCell lacks a dedicated P-body label in its annotation vocabulary, so this P-body scaffold is scored as generic vesicles while HPA and HEK293T MS resolve P-bodies."),
    "ARF1": ("Advantage", "Both live-cell OpenCell and gentle HEK293T organelle IP detect a real Golgi pool in HEK293T cells that is missed by pan-human averaging and non-HEK HPA cell lines."),
    "COMMD1": ("Advantage", "OpenCell and Frank_2026 HEK293T fractionation both detect an endosomal pool in HEK293T cells, reflecting cell-line-specific localization."),
    "DHX37": ("Advantage", "OpenCell and Hein_2025 HEK293T organelle IP both place this RNA helicase in the nucleolus, capturing HEK293T biology missed in pan-human averages."),
    "VAMP4": ("Advantage", "OpenCell and Hein_2025 HEK293T organelle IP both find an endosomal/vesicular pool in HEK293T rather than pure Golgi."),
    "SRP54": ("Advantage", "Live-cell imaging preserves transient docking of the signal recognition particle onto the ER membrane, whereas fixation and lysis strip it back to the cytosol."),
    "EPS15": ("Advantage", "Live-cell imaging captures transient recruitment of this endocytic adaptor to the plasma membrane that washes off during fixation and cell lysis."),
    "SEC14L1": ("Advantage", "Live-cell imaging preserves weak plasma membrane association that dissociates into the cytosol after fixation or lysis."),
    "HOMER1": ("Advantage", "Live-cell imaging captures cortical cell-contact and centrosomal pools that are largely lost after fixation or homogenization."),
    "HSPA12A": ("Advantage", "Live-cell imaging detects a peripheral membrane-associated pool that is lost in fixed HPA and bulk grassp maps."),
    "ACTR2": ("Advantage", "Live-cell imaging resolves Arp2 at the plasma membrane and vesicles, whereas fixation and lysis recover only bulk cytoskeleton and cytosol."),
    "KRAS": ("Limitation", "HPA assigns only cytosol with Uncertain antibody reliability, missing the prenylated plasma membrane pool captured by OpenCell and every grassp map."),
    "RICTOR": ("Limitation", "An Approved HPA antibody cross-reacts with mitochondria, while OpenCell and grassp agree on cytoplasmic and cortical mTORC2 localization."),
    "PKN1": ("Limitation", "HPA places this soluble kinase at the plasma membrane and cytokinetic bridge with Approved reliability, whereas OpenCell and grassp recover bulk cytosol."),
    "KIF1B": ("Limitation", "An Uncertain HPA antibody stains cytoskeletal structures, while OpenCell and grassp place the major pool in the cytoplasm."),
    "ACAP2": ("Limitation", "An Approved HPA antibody stains endosomes while OpenCell and grassp see predominantly cytoplasmic localization."),
    "PDCD6IP": ("Limitation", "An Approved HPA antibody stains vesicles and centrosomes while OpenCell and grassp see predominantly cytoplasmic Alix."),
    "VPS4A": ("Advantage", "A Supported HPA antibody resolves the transient midbody bridge in dividing cells, whereas interphase live-cell scoring and bulk MS capture only the cytoplasmic pool."),
    "CDC42": ("Advantage", "A Supported HPA antibody highlights cytokinetic bridge and microtubule pools during cell division alongside steady-state membrane and cytosol."),
    "EDC3": ("Advantage", "A Supported HPA antibody cleanly resolves cytoplasmic P-bodies, whereas OpenCell lacks a P-body term and bulk MS blurs it across cytoplasm and nucleus."),
    "MSN": ("Advantage", "An Enhanced HPA antibody captures cortical plasma membrane Moesin, whereas OpenCell and grassp recover only diffuse cytoplasm."),
    "PI4KB": ("Limitation", "This peripheral Golgi kinase lacks transmembrane helices and detaches into the soluble cytoplasm fraction upon cell lysis across all three grassp MS maps."),
    "DBNL": ("Limitation", "A peripheral cortical actin-binding protein that dissociates from membranes during lysis across pan-human and HEK293T MS maps."),
    "FNBP1": ("Limitation", "A peripheral BAR-domain membrane binder that detaches into the cytosolic fraction upon homogenization."),
    "TJP1": ("Limitation", "A peripheral tight-junction scaffold that loses plasma membrane attachment during fractionation and appears in cytosol and cytoskeleton."),
    "TCOF1": ("Limitation", "Gentle HEK293T organelle IP preserves this disordered scaffold in the nucleolus, whereas differential centrifugation and pan-human MS collapse it into bulk nucleus."),
    "ITPR3": ("Advantage", "Both microscopy platforms misread punctate ER calcium-channel clusters as generic vesicles, while grassp MS cleanly identifies the endoplasmic reticulum."),
    "OCRL": ("Advantage", "grassp MS recovers the true Golgi and endosome membrane association of this inositol phosphatase, whereas OpenCell sees cytosol and HPA stains microtubules."),
    "ARL13B": ("Advantage", "grassp MS captures physical partitioning with the cell membrane via palmitoylation, whereas microscopy scores the ciliary and centrosomal shape."),
    "RAB5A": ("Advantage", "grassp MS resolves its membrane-anchored state across cell membrane and endosome while microscopy calls broad vesicles and cytosol."),
}


def _s(v: object) -> str:
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    s = str(v).strip()
    return "" if s.lower() in {"nan", "none"} else s


def classify_verdict(d: dict) -> tuple[str, str, str]:
    """Return (verdict, verdict_title, note) with zero em dashes and minimal parentheses."""
    gene = d["oc_gene"]
    cls = d["triangulation_class"]
    if gene in CURATED_NOTES:
        v, note = CURATED_NOTES[gene]
        mod_map = {
            "OpenCell_only_outlier": "OpenCell",
            "HPA_only_outlier": "HPA",
            "grassp_only_outlier": "grassp",
        }
        m = mod_map.get(cls, "")
        title = f"{m} {'Unique Advantage' if v == 'Advantage' else 'Limitation'}" if m else v
        return v, title, note

    if cls == "OpenCell_only_outlier":
        if d["opencell_outlier_partition"] == "Candidate_HEK293T_plasticity":
            return (
                "Advantage",
                "OpenCell Unique Advantage",
                "OpenCell agrees with standalone HEK293T mass spectrometry, indicating genuine HEK293T cell-line localization rather than a tagging error.",
            )
        if d["has_nterm_tm"] or d["has_cterm_tm"]:
            return (
                "Limitation",
                "OpenCell Limitation",
                "Tagging near a terminal transmembrane segment likely perturbs membrane insertion or sorting, leaving OpenCell discordant with HPA and all HEK293T MS controls.",
            )
        return (
            "Limitation",
            "OpenCell Limitation",
            "OpenCell disagrees with HPA, pan-human grassp, and HEK293T mass spectrometry, pointing to tag interference or live-cell aggregation.",
        )

    if cls == "HPA_only_outlier":
        rel = d["hpa_reliability"]
        if rel in {"Enhanced", "Supported"}:
            if d["hpa_cell_cycle_dep"]:
                return (
                    "Advantage",
                    "HPA Unique Advantage",
                    f"A {rel} HPA antibody highlights a cell-cycle-dependent structure seen in dividing cells that bulk MS and interphase OpenCell miss.",
                )
            return (
                "Advantage",
                "HPA Unique Advantage",
                f"A {rel} HPA antibody resolves a discrete sub-compartment or low-abundance pool that is diluted or unannotated in the other two modalities.",
            )
        if d["soluble_cytosolic_consensus_oc_gp"]:
            return (
                "Limitation",
                "HPA Limitation",
                f"With {rel} reliability on a soluble cytosolic protein, fixation washout and off-target antibody staining likely drive this discordance.",
            )
        return (
            "Limitation",
            "HPA Limitation",
            f"A lower-confidence {rel} HPA annotation disagrees with both live-cell OpenCell and mass spectrometry.",
        )

    if cls == "grassp_only_outlier":
        if d["is_peripheral_membrane"]:
            return (
                "Limitation",
                "grassp Limitation",
                "This peripheral membrane protein lacks transmembrane domains and likely detached into the cytosolic fraction during mechanical cell lysis.",
            )
        if d["consensus_condensate_oc_hpa"]:
            return (
                "Limitation",
                "grassp Limitation",
                "Biomolecular condensates lack lipid membranes and often co-sediment into neighboring bulk fractions during centrifugation.",
            )
        if d["isoform_count"] >= 3 or d["has_isoform_diff_loc"]:
            return (
                "Limitation",
                "grassp Limitation",
                f"Bottom-up proteomics merges peptides across {int(d['isoform_count'])} splice isoforms into a single gene-level location call.",
            )
        return (
            "Limitation",
            "grassp Limitation",
            "Mass spectrometry disagrees with both live-cell OpenCell and fixed-cell HPA, reflecting lysis disruption or fractionation spillover.",
        )

    if cls == "3way_disagreement":
        return (
            "Limitation",
            "Three-Way Disagreement",
            "All three modalities assign non-overlapping compartments, reflecting severe sensitivity to tagging, fixation, or biochemical fractionation.",
        )

    if cls == "Partial_multiloc_bridge":
        return (
            "Bridge",
            "Partial Multi-Localization Bridge",
            "One modality detects multiple pools that bridge the single compartments seen by the other two methods.",
        )

    return (
        "Agreement",
        "Three-Way Agreement",
        "All three modalities agree on at least one shared core compartment.",
    )


def _in_circle(x: float, y: float, c: tuple[float, float], r: float) -> bool:
    return (x - c[0]) ** 2 + (y - c[1]) ** 2 <= r * r


def _region_predicate(region: str):
    pad = 8.0
    pad_out = 10.0

    def check(x: float, y: float) -> bool:
        in_oc = _in_circle(x, y, C_OC, R - pad)
        in_hpa = _in_circle(x, y, C_HPA, R - pad)
        in_gp = _in_circle(x, y, C_GP, R - pad)
        out_oc = not _in_circle(x, y, C_OC, R + pad_out)
        out_hpa = not _in_circle(x, y, C_HPA, R + pad_out)
        out_gp = not _in_circle(x, y, C_GP, R + pad_out)

        if region == "center":
            return in_oc and in_hpa and in_gp
        if region == "oc_outlier":  # HPA & GP, not OC
            return out_oc and in_hpa and in_gp
        if region == "hpa_outlier":  # OC & GP, not HPA
            return in_oc and out_hpa and in_gp
        if region == "gp_outlier":  # OC & HPA, not GP
            return in_oc and in_hpa and out_gp
        if region == "oc_bridge":  # OC only crescent
            return in_oc and out_hpa and out_gp
        if region == "hpa_bridge":  # HPA only crescent
            return out_oc and in_hpa and out_gp
        if region == "gp_bridge":  # GP only crescent
            return out_oc and out_hpa and in_gp
        # Outer cluster below-right for 3-way disagreement & circular bridges
        return (725 <= x <= 860) and (490 <= y <= 595)

    return check


def assign_venn_coordinates(records: list[dict]) -> None:
    rng = random.Random(42)
    region_boxes = {
        "center": (315, 605, 195, 425),
        "oc_outlier": (465, 625, 315, 480),
        "hpa_outlier": (295, 455, 315, 480),
        "gp_outlier": (385, 535, 100, 225),
        "oc_bridge": (165, 390, 55, 405),
        "hpa_bridge": (530, 755, 55, 405),
        "gp_bridge": (310, 610, 415, 615),
        "outer": (725, 860, 490, 595),
    }
    min_dist = {
        "center": 5.5,
        "oc_outlier": 12.5,
        "hpa_outlier": 9.5,
        "gp_outlier": 12.0,
        "oc_bridge": 11.5,
        "hpa_bridge": 12.5,
        "gp_bridge": 14.0,
        "outer": 13.0,
    }
    placed: dict[str, list[tuple[float, float]]] = {k: [] for k in region_boxes}

    def get_region(rec: dict) -> str:
        c = rec["cls"]
        if c == "Full_3way_agreement":
            return "center"
        if c == "OpenCell_only_outlier":
            return "oc_outlier"
        if c == "HPA_only_outlier":
            return "hpa_outlier"
        if c == "grassp_only_outlier":
            return "gp_outlier"
        if c == "Partial_multiloc_bridge":
            br = rec["br"]
            if br == "OpenCell_bridges_HPA_GP":
                return "oc_bridge"
            if br == "HPA_bridges_OC_GP":
                return "hpa_bridge"
            if br == "grassp_bridges_OC_HPA":
                return "gp_bridge"
        return "outer"

    for rec in records:
        reg = get_region(rec)
        pred = _region_predicate(reg)
        x0, x1, y0, y1 = region_boxes[reg]
        md = min_dist[reg]
        pts = placed[reg]
        chosen = None
        for attempt in range(800):
            thresh = md if attempt < 400 else md * 0.65
            x = rng.uniform(x0, x1)
            y = rng.uniform(y0, y1)
            if not pred(x, y):
                continue
            if all((x - px) ** 2 + (y - py) ** 2 >= thresh * thresh for px, py in pts):
                chosen = (round(x, 1), round(y, 1))
                break
        if chosen is None:
            # Deterministic fallback inside region
            while True:
                x = rng.uniform(x0, x1)
                y = rng.uniform(y0, y1)
                if pred(x, y):
                    chosen = (round(x, 1), round(y, 1))
                    break
        pts.append(chosen)
        rec["x"], rec["y"] = chosen


def build_records() -> tuple[list[dict], list[dict]]:
    df = pd.read_parquet(RES / "master_triangulation.parquet")
    probs = pd.read_parquet(PROC / "grassp_panhuman_probs.parquet").set_index("raw_id")
    prob_cols = list(probs.columns)
    thumbs = json.loads((PROC / "all_outlier_thumbs.json").read_text())

    artifact_recs: list[dict] = []
    standalone_recs: list[dict] = []

    for d in df.to_dict("records"):
        uid = d["uniprot_id"]
        gene = d["oc_gene"]
        ensg = d["hpa_ensg_id"]
        verdict, v_title, note = classify_verdict(d)

        # Top 4 pan-human grassp probabilities
        p_row = probs.loc[uid, prob_cols].sort_values(ascending=False).head(4)
        gp4 = [[str(k), round(float(v), 3)] for k, v in p_row.items()]

        tinfo = thumbs.get(uid, {})
        base = {
            "id": uid,
            "g": gene,
            "e": ensg,
            "cls": d["triangulation_class"],
            "br": _s(d.get("bridge_modality")),
            "tag": _s(d["oc_tagged_terminus"]),
            "oc": _s(d["oc_full_set"]).replace("|", ", "),
            "oc_raw": _s(d["oc_raw_g3"]) or _s(d["oc_raw_g2"]) or _s(d["oc_raw_g1"]),
            "hpa": _s(d["hpa_full_set"]).replace("|", ", "),
            "hpa_raw": _s(d["hpa_raw_main"]) + (f" (+{_s(d['hpa_raw_add'])})" if _s(d["hpa_raw_add"]) else ""),
            "hpa_rel": _s(d["hpa_reliability"]),
            "hpa_cl": _s(tinfo.get("hpa_img_cell_line")) or "HPA IF",
            "gp": _s(d["gp_full_set"]).replace("|", ", "),
            "gp_raw": _s(d["gp_raw_compact"]),
            "gp_p": round(float(d["gp_top1_prob"]), 3),
            "gp4": gp4,
            "h25": _s(d["hein25_full_set"]).replace("|", ", "),
            "f26": _s(d["frank26_full_set"]).replace("|", ", "),
            "len": int(d["length"]),
            "tm": int(d["tm_count"]),
            "iso": int(d["isoform_count"]),
            "verdict": verdict,
            "verdict_title": v_title,
            "note": note,
        }

        r_art = dict(base)
        r_art["oc_img"] = tinfo.get("oc_file", "")
        r_art["hpa_img"] = tinfo.get("hpa_file", "")

        r_std = dict(base)
        r_std["oc_img"] = f"data:image/jpeg;base64,{tinfo['oc_b64']}" if tinfo.get("oc_b64") else ""
        r_std["hpa_img"] = f"data:image/jpeg;base64,{tinfo['hpa_b64']}" if tinfo.get("hpa_b64") else ""

        artifact_recs.append(r_art)
        standalone_recs.append(r_std)

    assign_venn_coordinates(artifact_recs)
    for ra, rs in zip(artifact_recs, standalone_recs):
        rs["x"], rs["y"] = ra["x"], ra["y"]

    return artifact_recs, standalone_recs


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Three-Way Subcellular Localization Screen</title>
<style>
  *, *::before, *::after { box-sizing: border-box; }
  :root {
    --bg: #050608;
    --surface: #0d1016;
    --surface-2: #121722;
    --border: #1e2430;
    --text: #f9fafb;
    --muted: #9ca3af;
    --blue: #60a5fa;
    --blue-light: #93c5fd;
    --blue-dim: rgba(96, 165, 250, 0.14);
    --coral: #fca5a5;
    --coral-bg: rgba(248, 113, 113, 0.12);
    --coral-border: rgba(248, 113, 113, 0.35);
    --adv-bg: rgba(96, 165, 250, 0.14);
    --adv-border: rgba(96, 165, 250, 0.42);
  }
  body {
    margin: 0;
    background: var(--bg);
    color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    font-size: 15px;
    line-height: 1.65;
    -webkit-font-smoothing: antialiased;
  }
  a { color: var(--blue-light); text-decoration: none; }
  a:hover { text-decoration: underline; }
  code, .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; font-size: 12.5px; font-variant-numeric: tabular-nums; }

  .topbar {
    max-width: 1120px;
    margin: 0 auto;
    padding: 18px 24px 0;
    display: flex;
    justify-content: flex-end;
    gap: 24px;
  }
  .nav-tab {
    background: none;
    border: none;
    border-bottom: 2px solid transparent;
    color: var(--muted);
    font-size: 14px;
    font-weight: 500;
    padding: 6px 2px;
    cursor: pointer;
    transition: color 0.15s ease, border-color 0.15s ease;
  }
  .nav-tab:hover { color: var(--text); }
  .nav-tab[aria-selected="true"] {
    color: var(--blue-light);
    border-bottom-color: var(--blue);
  }

  .wrap { max-width: 1120px; margin: 0 auto; padding: 12px 24px 72px; }
  .view[hidden] { display: none; }

  h1.hero-title {
    text-align: center;
    font-size: clamp(24px, 3vw, 34px);
    font-weight: 600;
    letter-spacing: -0.02em;
    margin: 18px 0 12px;
    color: var(--text);
  }

  .venn-stage {
    position: relative;
    max-width: 920px;
    margin: 0 auto 36px;
  }
  .venn-svg { width: 100%; height: auto; display: block; }
  .pt { cursor: pointer; transition: transform 170ms cubic-bezier(0.22, 1, 0.36, 1), r 120ms ease, opacity 120ms ease; }
  .pt:hover { stroke: #ffffff; stroke-width: 1.6; }

  .legend-row {
    display: flex;
    flex-wrap: wrap;
    justify-content: center;
    gap: 18px;
    font-size: 12.5px;
    color: var(--muted);
    margin-top: 4px;
  }
  .legend-item { display: inline-flex; align-items: center; gap: 7px; }
  .lg-dot { width: 9px; height: 9px; border-radius: 999px; display: inline-block; }

  /* Floating hover tooltip */
  .hover-tip {
    position: fixed;
    z-index: 40;
    pointer-events: none;
    background: rgba(13, 16, 22, 0.96);
    border: 1px solid #2b3446;
    border-radius: 10px;
    padding: 10px 12px;
    max-width: 340px;
    box-shadow: 0 16px 40px rgba(0, 0, 0, 0.75);
  }
  .hover-tip[hidden] { display: none; }
  .ht-head { display: flex; justify-content: space-between; align-items: baseline; gap: 10px; margin-bottom: 4px; }
  .ht-gene { font-size: 15px; font-weight: 700; color: var(--text); }
  .ht-cls { font-size: 11.5px; color: var(--blue-light); font-weight: 500; }
  .ht-calls { font-size: 12px; color: var(--muted); line-height: 1.4; }
  .ht-imgs { display: grid; grid-template-columns: repeat(2, 1fr); gap: 8px; margin-top: 8px; }
  .ht-thumb { background: #000000; border: 1px solid var(--border); border-radius: 6px; overflow: hidden; }
  .ht-thumb img { width: 100%; height: 110px; object-fit: cover; display: block; }
  .ht-thumb span { display: block; font-size: 11px; color: var(--muted); padding: 3px 6px; background: var(--surface); }
  .ht-hint { font-size: 11px; color: var(--blue); margin-top: 6px; }

  /* Searchable Explorer */
  .explorer-sec { max-width: 1040px; margin: 44px auto 0; border-top: 1px solid var(--border); padding-top: 28px; }
  .explorer-top { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 12px; margin-bottom: 14px; }
  .explorer-title { font-size: 17px; font-weight: 600; margin: 0; }
  .pill-row { display: flex; flex-wrap: wrap; gap: 6px; }
  .pill {
    background: var(--surface);
    border: 1px solid var(--border);
    color: var(--muted);
    padding: 6px 12px;
    border-radius: 999px;
    font-size: 12.5px;
    font-weight: 500;
    cursor: pointer;
  }
  .pill:hover { color: var(--text); border-color: #374151; }
  .pill[aria-pressed="true"] {
    background: var(--blue-dim);
    border-color: var(--blue);
    color: var(--blue-light);
  }
  .search-box {
    background: var(--surface);
    border: 1px solid var(--border);
    color: var(--text);
    padding: 7px 12px;
    border-radius: 8px;
    font-size: 13px;
    min-width: 240px;
  }
  .search-box::placeholder { color: #6b7280; }
  .count-line { font-size: 12.5px; color: var(--muted); margin-bottom: 10px; }
  .tbl-wrap { overflow-x: auto; border: 1px solid var(--border); border-radius: 10px; background: var(--surface); }
  table.exp-tbl { width: 100%; border-collapse: collapse; font-size: 13px; text-align: left; }
  .exp-tbl th { background: var(--surface-2); color: var(--muted); font-weight: 600; padding: 10px 12px; border-bottom: 1px solid var(--border); white-space: nowrap; }
  .exp-tbl td { padding: 9px 12px; border-bottom: 1px solid #161b24; vertical-align: top; color: #e5e7eb; }
  .exp-tbl tbody tr { cursor: pointer; }
  .exp-tbl tbody tr:hover { background: #141a26; }
  .exp-tbl tr:last-child td { border-bottom: none; }
  .v-tag { display: inline-block; font-size: 11px; font-weight: 600; padding: 2px 8px; border-radius: 999px; white-space: nowrap; }
  .v-adv { background: var(--adv-bg); color: var(--blue-light); border: 1px solid var(--adv-border); }
  .v-lim { background: var(--coral-bg); color: var(--coral); border: 1px solid var(--coral-border); }
  .v-neu { background: #1a202c; color: var(--muted); border: 1px solid var(--border); }

  /* Modal Overlay */
  .modal-backdrop {
    position: fixed;
    inset: 0;
    z-index: 60;
    background: rgba(0, 0, 0, 0.82);
    display: flex;
    align-items: center;
    justify-content: center;
    padding: 20px;
  }
  .modal-backdrop[hidden] { display: none; }
  .modal-card {
    position: relative;
    width: 100%;
    max-width: 920px;
    max-height: 90vh;
    overflow-y: auto;
    background: var(--surface);
    border: 1px solid #2b3446;
    border-radius: 12px;
    padding: 24px 26px 26px;
    box-shadow: 0 24px 60px rgba(0, 0, 0, 0.85);
  }
  .modal-close {
    position: absolute;
    top: 14px;
    right: 16px;
    width: 34px;
    height: 34px;
    border-radius: 999px;
    border: 1px solid var(--border);
    background: var(--surface-2);
    color: var(--text);
    font-size: 20px;
    line-height: 1;
    cursor: pointer;
    display: flex;
    align-items: center;
    justify-content: center;
  }
  .modal-close:hover { border-color: var(--blue); color: var(--blue-light); }
  .modal-gene { font-size: 24px; font-weight: 700; margin: 0 0 4px; padding-right: 40px; }
  .modal-meta { font-family: ui-monospace, monospace; font-size: 12.5px; color: var(--muted); margin-bottom: 14px; }
  .verdict-box {
    border-radius: 8px;
    padding: 12px 14px;
    margin-bottom: 18px;
    font-size: 14px;
    line-height: 1.55;
  }
  .verdict-box.adv { background: var(--adv-bg); border: 1px solid var(--adv-border); }
  .verdict-box.lim { background: var(--coral-bg); border: 1px solid var(--coral-border); }
  .verdict-box.neu { background: var(--surface-2); border: 1px solid var(--border); }
  .verdict-box strong { display: block; font-size: 13px; text-transform: uppercase; letter-spacing: 0.04em; margin-bottom: 4px; color: var(--text); }

  .modal-grid { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 14px; }
  .m-col {
    background: #080a0f;
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 12px;
    display: flex;
    flex-direction: column;
    min-width: 0;
  }
  .m-col-head { display: flex; justify-content: space-between; align-items: baseline; gap: 8px; font-size: 13px; font-weight: 600; margin-bottom: 10px; }
  .m-img-box {
    width: 100%;
    aspect-ratio: 1 / 1;
    background: #000000;
    border: 1px solid var(--border);
    border-radius: 6px;
    overflow: hidden;
    display: flex;
    align-items: center;
    justify-content: center;
    margin-bottom: 10px;
    color: #6b7280;
    font-size: 12px;
    text-align: center;
    padding: 8px;
  }
  .m-img-box img { width: 100%; height: 100%; object-fit: cover; display: block; }
  .m-kv { font-size: 12.5px; color: #e5e7eb; margin-top: 4px; word-break: break-word; }
  .m-kv span { color: var(--muted); }
  .gp-bars { margin-bottom: 10px; }

  /* About Tab */
  .about-wrap { max-width: 680px; margin: 28px auto 0; }
  .about-wrap h1 { font-size: 26px; font-weight: 600; margin: 0 0 22px; }
  .about-wrap h2 { font-size: 17px; font-weight: 600; color: var(--blue-light); margin: 28px 0 8px; }
  .about-wrap p { color: #d1d5db; margin: 0 0 14px; font-size: 15px; line-height: 1.72; }
  .about-links { margin-top: 32px; padding-top: 18px; border-top: 1px solid var(--border); font-size: 13px; color: var(--muted); }

  @media (max-width: 780px) {
    .modal-grid { grid-template-columns: 1fr; }
    .topbar { justify-content: center; }
    .hover-tip { display: none !important; }
  }
</style>
</head>
<body>
<nav class="topbar" aria-label="Primary">
  <button class="nav-tab" role="tab" aria-selected="true" id="btn-explore">Explore</button>
  <button class="nav-tab" role="tab" aria-selected="false" id="btn-about">About</button>
</nav>

<main class="wrap">
  <section id="view-explore" class="view">
    <h1 class="hero-title">Three-Way Subcellular Localization Screen</h1>

    <div class="venn-stage">
      <svg id="venn-svg" class="venn-svg" viewBox="0 0 920 676" role="img" aria-label="Three-way Venn diagram of OpenCell, HPA, and grassp">
        <!-- Three circles -->
        <circle cx="365" cy="255" r="205" fill="rgba(255,255,255,0.02)" stroke="#374151" stroke-width="1.5"/>
        <circle cx="555" cy="255" r="205" fill="rgba(255,255,255,0.02)" stroke="#374151" stroke-width="1.5"/>
        <circle cx="460" cy="415" r="205" fill="rgba(255,255,255,0.02)" stroke="#374151" stroke-width="1.5"/>

        <!-- Modality Labels -->
        <text x="190" y="64" text-anchor="middle" font-size="20" font-weight="600" fill="#f9fafb">OpenCell</text>
        <text x="190" y="84" text-anchor="middle" font-size="13.5" fill="#9ca3af">Live HEK293T</text>

        <text x="730" y="64" text-anchor="middle" font-size="20" font-weight="600" fill="#f9fafb">HPA</text>
        <text x="730" y="84" text-anchor="middle" font-size="13.5" fill="#9ca3af">Fixed Immunofluorescence</text>

        <text x="460" y="646" text-anchor="middle" font-size="20" font-weight="600" fill="#f9fafb">grassp</text>
        <text x="460" y="666" text-anchor="middle" font-size="13.5" fill="#9ca3af">Mass Spectrometry</text>

        <!-- Region Labels -->
        <text x="460" y="304" text-anchor="middle" font-size="14" font-weight="600" fill="rgba(255,255,255,0.55)" pointer-events="none">3-way agree · 847</text>
        <text x="460" y="132" text-anchor="middle" font-size="13.5" font-weight="600" fill="#93c5fd" pointer-events="none">grassp outliers · 27</text>
        <text x="354" y="466" text-anchor="middle" font-size="13.5" font-weight="600" fill="#93c5fd" pointer-events="none">HPA outliers · 62</text>
        <text x="566" y="466" text-anchor="middle" font-size="13.5" font-weight="600" fill="#93c5fd" pointer-events="none">OpenCell outliers · 24</text>
        <text x="236" y="196" text-anchor="middle" font-size="13" font-weight="500" fill="rgba(147,197,253,0.7)" pointer-events="none">OpenCell bridges · 68</text>
        <text x="684" y="196" text-anchor="middle" font-size="13" font-weight="500" fill="rgba(147,197,253,0.7)" pointer-events="none">HPA bridges · 35</text>
        <text x="460" y="564" text-anchor="middle" font-size="13" font-weight="500" fill="rgba(147,197,253,0.7)" pointer-events="none">grassp bridges · 8</text>
        <text x="794" y="476" text-anchor="middle" font-size="13" font-weight="500" fill="#9ca3af" pointer-events="none">All 3 differ · 9</text>

        <g id="venn-points"></g>
      </svg>

      <div class="legend-row">
        <span class="legend-item"><span class="lg-dot" style="background:#60a5fa;"></span> Pairwise discordant outliers (113)</span>
        <span class="legend-item"><span class="lg-dot" style="background:#93c5fd; opacity:0.85;"></span> All 3 differ (9)</span>
        <span class="legend-item"><span class="lg-dot" style="background:rgba(147,197,253,0.35);"></span> Partial multi-localization bridges (118)</span>
        <span class="legend-item"><span class="lg-dot" style="background:rgba(255,255,255,0.28);"></span> Full 3-way agreement (847)</span>
      </div>
    </div>

    <section class="explorer-sec" aria-label="Disagreement explorer">
      <div class="explorer-top">
        <h2 class="explorer-title">Disagreement Explorer</h2>
        <input type="search" id="search-input" class="search-box" placeholder="Search gene, compartment, or note..." aria-label="Search discordant proteins">
      </div>
      <div class="pill-row" id="filter-pills" style="margin-bottom: 12px;">
        <button class="pill" data-filter="all_disc" aria-pressed="true">All Disagreements (122)</button>
        <button class="pill" data-filter="OpenCell_only_outlier" aria-pressed="false">OpenCell Outliers (24)</button>
        <button class="pill" data-filter="HPA_only_outlier" aria-pressed="false">HPA Outliers (62)</button>
        <button class="pill" data-filter="grassp_only_outlier" aria-pressed="false">grassp Outliers (27)</button>
        <button class="pill" data-filter="3way_disagreement" aria-pressed="false">All 3 Differ (9)</button>
        <button class="pill" data-filter="Partial_multiloc_bridge" aria-pressed="false">Partial Bridges (118)</button>
      </div>
      <div class="count-line" id="row-count"></div>
      <div class="tbl-wrap">
        <table class="exp-tbl">
          <thead>
            <tr>
              <th>Protein</th>
              <th>Class</th>
              <th>Verdict</th>
              <th>OpenCell</th>
              <th>HPA</th>
              <th>grassp Pan-Human</th>
              <th>HEK293T MS</th>
            </tr>
          </thead>
          <tbody id="exp-tbody"></tbody>
        </table>
      </div>
    </section>
  </section>

  <section id="view-about" class="view" hidden>
    <article class="about-wrap">
      <h1>About This Screen</h1>
      <p>
        We compared subcellular localization calls across 1,087 human proteins measured in three independent datasets: OpenCell, the Human Protein Atlas, and the grassp mass spectrometry portal. Instead of averaging the datasets into a consensus map, we used a 2-against-1 voting rule to isolate proteins where two methods agree and a third disagrees. Because OpenCell uses HEK293T cells while the Human Protein Atlas and the pan-human grassp map draw from many cell lines, we cross-checked every OpenCell outlier against standalone HEK293T mass spectrometry maps from Hein et al. and Frank et al. as well as HEK293 annotations from the Human Protein Atlas.
      </p>
      <p>
        To compare annotations fairly across technologies, we mapped every reviewed protein to canonical Swiss-Prot identifiers and projected raw localization vocabularies onto 13 shared core compartments. We tracked both full multi-localization sets and single top-1 assignments so partial overlap could be separated from strict zero-overlap disagreements. Statistical enrichments were evaluated against the three-way agreement background using two-sided Fisher exact tests and Mann-Whitney U tests with Benjamini-Hochberg false discovery rate correction, and key signals held when restricting grassp probabilities above 0.7 or 0.8 and Human Protein Atlas reliability to Enhanced or Supported tiers.
      </p>

      <h2>OpenCell: Endogenous Tagging in Live Cells</h2>
      <p>
        OpenCell inserts a split fluorescent tag onto the N-terminus or C-terminus of endogenous proteins in living HEK293T cells. Because the OpenCell library already avoided placing tags on well-known signal peptides and C-terminal retention motifs, remaining strict tagging artifacts are strongly enriched for proteins with terminal transmembrane helices, where a bulky tag can jam membrane insertion or sorting and trap the protein in vesicles (such as SLC2A1, trapped in vesicles instead of the plasma membrane seen in HPA and grassp, or ELOVL1, trapped in vesicles instead of the ER). At the same time, OpenCell holds two distinct advantages: it captures genuine HEK293T-specific localization confirmed by HEK293T mass spectrometry (such as ARF1 at the Golgi, matching HEK293T organelle IP while pan-human MS and non-HEK HPA report cytosol), and it preserves fragile, transient live-cell membrane docking that washes away during chemical fixation or cell lysis (such as SRP54 docking at the ER in live cells while fixation and lysis leave only cytosol).
      </p>

      <h2>Human Protein Atlas: Fixed-Cell Immunofluorescence</h2>
      <p>
        The Human Protein Atlas stains fixed and detergent-permeabilized cells with antibodies across several human cell lines. Proteins where the Human Protein Atlas disagrees with both OpenCell and grassp are heavily enriched for lower antibody reliability tiers and soluble cytosolic proteins, consistent with partial cytosolic washout during permeabilization leaving faint off-target staining behind (such as KRAS, called cytosol with Uncertain reliability instead of the plasma membrane seen in OpenCell and grassp, and RICTOR, miscalled as mitochondria instead of cytosol). Conversely, well-validated antibodies in the Human Protein Atlas excel at catching rare cell-cycle structures in the small fraction of dividing cells (such as VPS4A at the midbody during cell division while OpenCell and grassp see cytosol), as well as discrete RNA granules that bulk proteomics averages out and OpenCell lacks dedicated labels for (such as EDC3 in P-body cytoplasmic bodies while OpenCell labels vesicles and grassp blurs cytoplasm and nucleus).
      </p>

      <h2>grassp: Spatial Proteomics by Mass Spectrometry</h2>
      <p>
        grassp integrates spatial mass spectrometry maps built by lysing cells and separating organelles by centrifugation or organelle immunoprecipitation. Proteins where grassp disagrees with both microscopy methods are strongly enriched for peripheral membrane proteins that lack transmembrane spans and detach into the soluble cytosol upon cell lysis (such as PI4KB, a Golgi kinase that detaches into cytosol across all grassp maps), alongside proteins with multiple splice isoforms that bottom-up proteomics collapses to a single gene-level call and nuclear condensates that blur during differential centrifugation (such as TCOF1, a nucleolar condensate that blurs into bulk nucleus under differential centrifugation). On the other hand, grassp does not depend on visual judgment without organelle co-stains and unambiguously separates endoplasmic reticulum, Golgi, endosomes, and lysosomes that both microscopy atlases frequently group together as generic vesicles (such as ITPR3, placed in the ER while both OpenCell and HPA mistake its puncta for vesicles, and OCRL, recovered at the Golgi and endosomes while OpenCell sees cytosol and HPA stains microtubules).
      </p>

      <h2>Why Partial Bridges Are Common</h2>
      <p>
        Across all 1,087 proteins, microscopy calls multiple compartments far more often than mass spectrometry. Using raw compartment concepts so generic vesicles count once, the Human Protein Atlas assigns multi-localization to 64.0% of proteins and OpenCell to 48.9%, compared to 27.2% for grassp. Microscopy readily spots minor secondary pools, whereas mass spectrometry reports where the bulk of protein mass resides, explaining why 118 proteins act as partial multi-localization bridges rather than strict errors. On the Venn diagram, those partial bridges sit in the non-overlapping outer portion of whichever single method detected both compartments seen separately by the other two.
      </p>

      <div class="about-links">
        Data sources: <a href="https://opencell.sf.czbiohub.org/" target="_blank" rel="noopener">OpenCell</a>,
        <a href="https://www.proteinatlas.org/about/licence" target="_blank" rel="noopener">Human Protein Atlas</a>,
        <a href="https://grassp.apps.biohub.org/" target="_blank" rel="noopener">grassp</a>, and
        <a href="https://www.uniprot.org/help/license" target="_blank" rel="noopener">UniProtKB</a>.
      </div>
    </article>
  </section>
</main>

<div id="hover-tip" class="hover-tip" hidden></div>

<div id="modal-backdrop" class="modal-backdrop" hidden role="dialog" aria-modal="true" aria-labelledby="modal-gene">
  <div class="modal-card">
    <button id="modal-close" class="modal-close" aria-label="Close detail view">&times;</button>
    <div id="modal-body"></div>
  </div>
</div>

__DATA_SCRIPT__
<script>
(function() {
  const DATA = window.REPORT_DATA || [];
  const byId = Object.fromEntries(DATA.map(d => [d.id, d]));

  const DISCORDANT_CLASSES = new Set([
    "OpenCell_only_outlier",
    "HPA_only_outlier",
    "grassp_only_outlier",
    "3way_disagreement"
  ]);

  const CLASS_LABELS = {
    Full_3way_agreement: "3-way agreement",
    Partial_multiloc_bridge: "Partial bridge",
    OpenCell_only_outlier: "OpenCell outlier",
    HPA_only_outlier: "HPA outlier",
    grassp_only_outlier: "grassp outlier",
    "3way_disagreement": "All 3 differ"
  };

  // Tab navigation
  const btnExplore = document.getElementById("btn-explore");
  const btnAbout = document.getElementById("btn-about");
  const viewExplore = document.getElementById("view-explore");
  const viewAbout = document.getElementById("view-about");

  function switchTab(which) {
    const isExp = which === "explore";
    btnExplore.setAttribute("aria-selected", String(isExp));
    btnAbout.setAttribute("aria-selected", String(!isExp));
    viewExplore.hidden = !isExp;
    viewAbout.hidden = isExp;
  }
  btnExplore.addEventListener("click", () => switchTab("explore"));
  btnAbout.addEventListener("click", () => switchTab("about"));

  // Escape HTML safely
  function esc(s) {
    return String(s || "").replace(/[&<>"']/g, c => ({
      "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
    })[c]);
  }

  // Render SVG Venn points
  const ptLayer = document.getElementById("venn-points");
  const tip = document.getElementById("hover-tip");

  // Draw background dots first, then highlighted discordant dots on top
  const ordered = [...DATA].sort((a, b) => {
    const da = DISCORDANT_CLASSES.has(a.cls) ? 1 : 0;
    const db = DISCORDANT_CLASSES.has(b.cls) ? 1 : 0;
    return da - db;
  });

  const NS = "http://www.w3.org/2000/svg";
  const frag = document.createDocumentFragment();
  const nodes = [];
  ordered.forEach(d => {
    const c = document.createElementNS(NS, "circle");
    c.setAttribute("cx", d.x);
    c.setAttribute("cy", d.y);
    c.setAttribute("class", "pt");
    c.dataset.id = d.id;

    if (d.cls === "OpenCell_only_outlier" || d.cls === "HPA_only_outlier" || d.cls === "grassp_only_outlier") {
      c.setAttribute("r", "4.1");
      c.setAttribute("fill", "#60a5fa");
      c.setAttribute("fill-opacity", "0.92");
    } else if (d.cls === "3way_disagreement") {
      c.setAttribute("r", "4.1");
      c.setAttribute("fill", "#93c5fd");
      c.setAttribute("fill-opacity", "0.9");
    } else if (d.cls === "Partial_multiloc_bridge") {
      c.setAttribute("r", "2.6");
      c.setAttribute("fill", "#93c5fd");
      c.setAttribute("fill-opacity", "0.30");
    } else {
      c.setAttribute("r", "2.2");
      c.setAttribute("fill", "#ffffff");
      c.setAttribute("fill-opacity", "0.18");
    }
    nodes.push({ el: c, id: d.id, x: d.x, y: d.y });
    frag.appendChild(c);
  });
  ptLayer.appendChild(frag);

  let activeBubbleId = null;
  const nudged = new Set();
  const R_EFF = 30;
  const MAX_PUSH = 4.5;

  function clearBubble() {
    nudged.forEach(el => { el.style.transform = ""; });
    nudged.clear();
    activeBubbleId = null;
  }

  function applyBubble(target) {
    if (activeBubbleId === target.id) return;
    clearBubble();
    activeBubbleId = target.id;
    const tx = target.x, ty = target.y;
    for (let i = 0; i < nodes.length; i++) {
      const n = nodes[i];
      if (n.id === target.id) continue;
      const dx = n.x - tx;
      const dy = n.y - ty;
      const d2 = dx * dx + dy * dy;
      if (d2 > 0.01 && d2 < R_EFF * R_EFF) {
        const dist = Math.sqrt(d2);
        const push = MAX_PUSH * Math.pow(1 - dist / R_EFF, 2);
        const ox = (dx / dist) * push;
        const oy = (dy / dist) * push;
        n.el.style.transform = `translate(${ox.toFixed(2)}px, ${oy.toFixed(2)}px)`;
        nudged.add(n.el);
      }
    }
  }

  function positionTip(ev) {
    const pad = 16;
    const w = tip.offsetWidth || 280;
    const h = tip.offsetHeight || 120;
    let x = ev.clientX + pad;
    let y = ev.clientY + pad;
    if (x + w > window.innerWidth - 10) x = ev.clientX - w - pad;
    if (y + h > window.innerHeight - 10) y = Math.max(10, ev.clientY - h - pad);
    tip.style.left = x + "px";
    tip.style.top = y + "px";
  }

  ptLayer.addEventListener("mousemove", ev => {
    const el = ev.target.closest(".pt");
    if (!el) {
      tip.hidden = true;
      clearBubble();
      return;
    }
    const d = byId[el.dataset.id];
    if (!d) return;
    applyBubble(d);

    const showImgs = DISCORDANT_CLASSES.has(d.cls) && (d.oc_img || d.hpa_img);
    let imgsHtml = "";
    if (showImgs) {
      imgsHtml = `<div class="ht-imgs">
        ${d.oc_img ? `<div class="ht-thumb"><img src="${esc(d.oc_img)}" alt="${esc(d.g)} OpenCell"><span>OpenCell: ${esc(d.oc_raw || d.oc)}</span></div>` : ""}
        ${d.hpa_img ? `<div class="ht-thumb"><img src="${esc(d.hpa_img)}" alt="${esc(d.g)} HPA"><span>HPA: ${esc(d.hpa_raw || d.hpa)}</span></div>` : ""}
      </div><div class="ht-hint">Click point for full breakdown and grassp profile</div>`;
    }

    tip.innerHTML = `
      <div class="ht-head">
        <span class="ht-gene">${esc(d.g)}</span>
        <span class="ht-cls">${esc(CLASS_LABELS[d.cls] || d.cls)}</span>
      </div>
      <div class="ht-calls">
        OpenCell: ${esc(d.oc)}<br>
        HPA: ${esc(d.hpa)}<br>
        grassp: ${esc(d.gp)}
      </div>
      ${imgsHtml}
    `;
    tip.hidden = false;
    positionTip(ev);
  });

  ptLayer.addEventListener("mouseleave", () => {
    tip.hidden = true;
    clearBubble();
  });

  ptLayer.addEventListener("click", ev => {
    const el = ev.target.closest(".pt");
    if (!el) return;
    const d = byId[el.dataset.id];
    if (d) openModal(d);
  });

  // Modal logic
  const backdrop = document.getElementById("modal-backdrop");
  const modalBody = document.getElementById("modal-body");
  const modalClose = document.getElementById("modal-close");

  function renderGpBars(gp4) {
    const w = 240, left = 104, plotW = 94, barH = 14, gap = 7;
    const h = gp4.length * (barH + gap) + 6;
    const rows = gp4.map((item, idx) => {
      const y = 4 + idx * (barH + gap);
      let lbl = item[0];
      if (lbl.length > 15) lbl = lbl.slice(0, 14) + "...";
      const p = Number(item[1]);
      const bw = Math.max(2, p * plotW);
      const fill = idx === 0 ? "#60a5fa" : "rgba(96,165,250,0.4)";
      return `<text x="${left - 6}" y="${y + 11}" text-anchor="end" font-size="11" fill="#d1d5db">${esc(lbl)}</text>
        <rect x="${left}" y="${y}" width="${plotW}" height="${barH}" rx="2" fill="#181d27"/>
        <rect x="${left}" y="${y}" width="${bw.toFixed(1)}" height="${barH}" rx="2" fill="${fill}"/>
        <text x="${left + plotW + 6}" y="${y + 11}" font-size="11" font-family="ui-monospace, monospace" fill="#f9fafb">${p.toFixed(2)}</text>`;
    }).join("");
    return `<svg viewBox="0 0 ${w} ${h}" style="width:100%;height:auto;display:block;">${rows}</svg>`;
  }

  function openModal(d) {
    tip.hidden = true;
    const vCls = d.verdict === "Advantage" ? "adv" : (d.verdict === "Limitation" ? "lim" : "neu");
    const ocUrl = `https://opencell.sf.czbiohub.org/target/${esc(d.e)}`;
    const hpaUrl = `https://www.proteinatlas.org/${esc(d.e)}-${esc(d.g)}/subcellular`;
    const gpUrl = `https://grassp.apps.biohub.org/proteins/${esc(d.id)}`;

    const ocVisual = d.oc_img
      ? `<img src="${esc(d.oc_img)}" alt="OpenCell image of ${esc(d.g)}">`
      : `<span>Live image preview available on OpenCell portal</span>`;
    const hpaVisual = d.hpa_img
      ? `<img src="${esc(d.hpa_img)}" alt="HPA immunofluorescence image of ${esc(d.g)}">`
      : `<span>Immunofluorescence image available on HPA Atlas</span>`;

    modalBody.innerHTML = `
      <h2 id="modal-gene" class="modal-gene">${esc(d.g)}</h2>
      <div class="modal-meta">${esc(d.id)} · ${esc(d.e)} · ${d.len} aa · ${d.tm} TM · ${d.iso} isoforms · ${esc(CLASS_LABELS[d.cls] || d.cls)}</div>
      <div class="verdict-box ${vCls}">
        <strong>${esc(d.verdict_title)}</strong>
        ${esc(d.note)}
      </div>
      <div class="modal-grid">
        <div class="m-col">
          <div class="m-col-head"><span>OpenCell · ${esc(d.tag)}-tag</span><a href="${ocUrl}" target="_blank" rel="noopener">Portal ↗</a></div>
          <div class="m-img-box">${ocVisual}</div>
          <div class="m-kv"><span>Raw call:</span> ${esc(d.oc_raw || "None")}</div>
          <div class="m-kv"><span>Core:</span> ${esc(d.oc)}</div>
        </div>
        <div class="m-col">
          <div class="m-col-head"><span>HPA · ${esc(d.hpa_rel)}</span><a href="${hpaUrl}" target="_blank" rel="noopener">Atlas ↗</a></div>
          <div class="m-img-box">${hpaVisual}</div>
          <div class="m-kv"><span>Image cell line:</span> ${esc(d.hpa_cl)}</div>
          <div class="m-kv"><span>Raw call:</span> ${esc(d.hpa_raw)}</div>
          <div class="m-kv"><span>Core:</span> ${esc(d.hpa)}</div>
        </div>
        <div class="m-col">
          <div class="m-col-head"><span>grassp MS</span><a href="${gpUrl}" target="_blank" rel="noopener">Portal ↗</a></div>
          <div class="gp-bars">${renderGpBars(d.gp4)}</div>
          <div class="m-kv"><span>Pan-human:</span> ${esc(d.gp_raw)} (p=${d.gp_p.toFixed(2)})</div>
          <div class="m-kv"><span>Hein_2025 OrgIP:</span> ${esc(d.h25 || "Not detected")}</div>
          <div class="m-kv"><span>Frank_2026 DC:</span> ${esc(d.f26 || "Not detected")}</div>
        </div>
      </div>
    `;
    backdrop.hidden = false;
    modalClose.focus();
  }

  function closeModal() {
    backdrop.hidden = true;
  }
  modalClose.addEventListener("click", closeModal);
  backdrop.addEventListener("click", ev => {
    if (ev.target === backdrop) closeModal();
  });
  document.addEventListener("keydown", ev => {
    if (ev.key === "Escape" && !backdrop.hidden) closeModal();
  });

  // Searchable Explorer Table
  const tbody = document.getElementById("exp-tbody");
  const countEl = document.getElementById("row-count");
  const searchEl = document.getElementById("search-input");
  const pills = document.querySelectorAll("#filter-pills .pill");
  let activeFilter = "all_disc";

  function renderTable() {
    const q = (searchEl.value || "").trim().toLowerCase();
    const filtered = DATA.filter(d => {
      if (activeFilter === "all_disc") {
        if (!DISCORDANT_CLASSES.has(d.cls)) return false;
      } else if (d.cls !== activeFilter) {
        return false;
      }
      if (!q) return true;
      const hay = `${d.g} ${d.id} ${d.oc} ${d.oc_raw} ${d.hpa} ${d.hpa_raw} ${d.gp} ${d.gp_raw} ${d.h25} ${d.f26} ${d.verdict_title} ${d.note}`.toLowerCase();
      return hay.includes(q);
    });

    countEl.textContent = `Showing ${filtered.length} proteins. Click any row to open full comparison.`;
    tbody.innerHTML = filtered.map(d => {
      const vTagCls = d.verdict === "Advantage" ? "v-adv" : (d.verdict === "Limitation" ? "v-lim" : "v-neu");
      const vShort = d.verdict === "Advantage" ? "Advantage" : (d.verdict === "Limitation" ? "Limitation" : d.verdict);
      const hek = (d.h25 || "None") + " / " + (d.f26 || "None");
      return `<tr data-id="${esc(d.id)}">
        <td><strong>${esc(d.g)}</strong><br><span class="mono" style="color:#9ca3af;font-size:11.5px;">${esc(d.id)}</span></td>
        <td style="white-space:nowrap;">${esc(CLASS_LABELS[d.cls] || d.cls)}</td>
        <td><span class="v-tag ${vTagCls}">${esc(vShort)}</span></td>
        <td>${esc(d.oc)}</td>
        <td>${esc(d.hpa)} <span style="color:#9ca3af;font-size:11.5px;">(${esc(d.hpa_rel)})</span></td>
        <td>${esc(d.gp)} <span class="mono" style="color:#9ca3af;font-size:11.5px;">${d.gp_p.toFixed(2)}</span></td>
        <td>${esc(hek)}</td>
      </tr>`;
    }).join("");
  }

  tbody.addEventListener("click", ev => {
    const tr = ev.target.closest("tr");
    if (!tr) return;
    const d = byId[tr.dataset.id];
    if (d) openModal(d);
  });

  pills.forEach(btn => {
    btn.addEventListener("click", () => {
      pills.forEach(p => p.setAttribute("aria-pressed", "false"));
      btn.setAttribute("aria-pressed", "true");
      activeFilter = btn.dataset.filter;
      renderTable();
    });
  });

  searchEl.addEventListener("input", renderTable);
  renderTable();
})();
</script>
</body>
</html>
"""


def main() -> None:
    art_recs, std_recs = build_records()

    # Verify zero em dashes in prose & notes
    for r in art_recs:
        assert "\u2014" not in r["note"], f"Em dash in note for {r['g']}"

    # 1. Write artifact data.js + HTML body
    data_js = "window.REPORT_DATA = " + json.dumps(art_recs, separators=(",", ":")) + ";"
    (ART_ASSETS / "data.js").write_text(data_js, encoding="utf-8")

    art_html = HTML_TEMPLATE.replace("__DATA_SCRIPT__", '<script src="report_assets/data.js"></script>')
    assert "\u2014" not in art_html, "Found em dash in artifact HTML!"
    (PROC / "venn_artifact_shell.html").write_text(art_html, encoding="utf-8")

    # 2. Write single-file offline standalone HTML for PI
    std_script = "<script>window.REPORT_DATA = " + json.dumps(std_recs, separators=(",", ":")) + ";</script>"
    std_html = HTML_TEMPLATE.replace("__DATA_SCRIPT__", std_script)
    assert "\u2014" not in std_html, "Found em dash in standalone HTML!"
    out_std = RES / "subcellular_discordance_report.html"
    out_std.write_text(std_html, encoding="utf-8")

    n_both = sum(1 for r in art_recs if r["oc_img"] and r["hpa_img"])
    print(f"Records: {len(art_recs)}, with both OC+HPA thumbs: {n_both}")
    print(f"Artifact data.js: {(ART_ASSETS / 'data.js').stat().st_size / 1024:.1f} KB")
    print(f"Artifact HTML shell: {(PROC / 'venn_artifact_shell.html').stat().st_size / 1024:.1f} KB")
    print(f"Standalone PI HTML: {out_std.stat().st_size / 1024:.1f} KB")


if __name__ == "__main__":
    main()
