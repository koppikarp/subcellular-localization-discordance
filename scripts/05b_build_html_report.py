"""Build a clean, white-background, self-contained HTML report for PI sharing and an artifact-linked HTML copy."""
from __future__ import annotations

import html
import json
from pathlib import Path

import pandas as pd

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
ART_HTML_BODY = PROC / "artifact_report_body.html"

PROTEIN_BLURBS = {
    "SLC2A1": (
        "12-pass glucose transporter (GLUT1). Tagged on the C-terminus with no prior topological curation, "
        "which traps the protein in intracellular vesicles instead of the plasma membrane (confirmed by HPA, "
        "pan-human grassp, and both HEK293T MS maps)."
    ),
    "ELOVL1": (
        "7-pass ER fatty-acid elongase. C-terminal tagging disrupts ER retention/insertion and reroutes the "
        "protein to punctate vesicles, whereas HPA, pan-human grassp, and both HEK293T MS maps localize it to the ER."
    ),
    "ARF1": (
        "Small Golgi/secretory GTPase. OpenCell (live HEK293T) and Hein_2025 (gentle HEK293T OrgIP) detect its "
        "Golgi pool, whereas pan-human MS and non-HEK HPA lines (where HPA did not stain HEK293) score only cytosol."
    ),
    "SRP54": (
        "Signal Recognition Particle subunit that transiently docks nascent chains onto the ER membrane. "
        "Live-cell OpenCell preserves this fragile ER docking, while fixation/washout (HPA) and cell lysis (grassp) leave only the cytosolic pool."
    ),
    "KRAS": (
        "Canonical prenylated plasma-membrane GTPase. OpenCell, pan-human grassp, and both HEK293T MS maps place it "
        "at the plasma membrane; HPA calls only cytosol with 'Uncertain' antibody reliability."
    ),
    "RICTOR": (
        "Soluble/cytosolic mTORC2 scaffold. OpenCell, pan-human grassp, and Hein_2025 HEK293T OrgIP agree on "
        "cytoplasmic/cortical localization, whereas an 'Approved' HPA antibody cross-reacts with mitochondria."
    ),
    "VPS4A": (
        "ESCRT-III ATPase that diffuses in the cytosol during interphase (>95% of cells) but concentrates sharply "
        "at the midbody during cytokinesis (~5% of cells). HPA annotators capture this real transient mitotic address."
    ),
    "EDC3": (
        "Core mRNA-decapping enhancer in cytoplasmic P-bodies. HPA ('Supported') resolves its discrete Cytoplasmic bodies; "
        "OpenCell lacks a P-body category (calling vesicles/cytoplasmic), and MS blurs it into Cytoplasm/Nucleus."
    ),
    "PI4KB": (
        "Peripheral Golgi PI4-kinase (0 transmembrane domains). Both live OpenCell and HPA ('Supported') localize it to the Golgi, "
        "but mechanical lysis detaches it into the soluble Cytoplasm fraction across pan-human, Hein_2025, and Frank_2026 MS."
    ),
    "TCOF1": (
        "Treacle, a disordered nucleolar condensate scaffold. Gentle OrgIP (Hein_2025) preserves its Nucleolus localization "
        "(matching OpenCell and HPA 'Enhanced'), whereas differential centrifugation (Frank_2026) and pan-human MS collapse it into bulk Nucleus."
    ),
    "ITPR3": (
        "IP3-gated ER calcium channel (6 transmembrane domains). Both microscopy platforms visually misread its punctate "
        "ER clusters as generic 'vesicles', whereas grassp mass spectrometry unambiguously identifies Endoplasmic reticulum."
    ),
    "OCRL": (
        "Inositol 5-phosphatase regulating Golgi/endosomal trafficking (mutated in Lowe syndrome). grassp recovers its true "
        "Golgi (pan-human) and Endosome (Hein_2025) membrane association, while OpenCell sees diffuse cytosol and HPA stains microtubules."
    ),
}


def esc(v: object) -> str:
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    return html.escape(str(v))


def fmt_p(p: float) -> str:
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def svg_horizontal_bars(items: list[tuple[str, int, str]], max_val: int, width: int = 500) -> str:
    bar_h = 20
    gap = 10
    left = 178
    right = 54
    plot_w = width - left - right
    height = len(items) * (bar_h + gap) + 10
    parts = [
        f'<svg viewBox="0 0 {width} {height}" class="w-full h-auto" role="img" aria-label="Horizontal bar chart">'
    ]
    for i, (label, val, color) in enumerate(items):
        y = 6 + i * (bar_h + gap)
        bw = (val / max_val) * plot_w if max_val else 0
        pct = 100.0 * val / max_val if max_val else 0
        parts.append(
            f'<text x="{left - 8}" y="{y + 14}" text-anchor="end" font-size="12" fill="#374151">{esc(label)}</text>'
            f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" rx="3" fill="#f3f4f6"/>'
            f'<rect x="{left}" y="{y}" width="{bw:.1f}" height="{bar_h}" rx="3" fill="{color}"/>'
            f'<text x="{left + bw + 6:.1f}" y="{y + 14}" font-size="12" font-family="ui-monospace, monospace" fill="#111827">{val}</text>'
        )
    parts.append("</svg>")
    return "\n".join(parts)


def svg_gp_probs(top4: list[dict]) -> str:
    w = 240
    left = 108
    right = 40
    plot_w = w - left - right
    bar_h = 14
    gap = 7
    h = len(top4) * (bar_h + gap) + 6
    parts = [f'<svg viewBox="0 0 {w} {h}" class="w-full h-auto" role="img" aria-label="grassp probabilities">']
    for i, item in enumerate(top4):
        y = 4 + i * (bar_h + gap)
        lbl = item["compartment"]
        if len(lbl) > 16:
            lbl = lbl[:15] + "…"
        p = float(item["prob"])
        bw = max(1.5, p * plot_w)
        col = "#b45309" if i == 0 else "#d97706"
        op = "1" if i == 0 else "0.45"
        parts.append(
            f'<text x="{left - 6}" y="{y + 11}" text-anchor="end" font-size="11" fill="#374151">{esc(lbl)}</text>'
            f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" rx="2" fill="#f3f4f6"/>'
            f'<rect x="{left}" y="{y}" width="{bw:.1f}" height="{bar_h}" rx="2" fill="{col}" fill-opacity="{op}"/>'
            f'<text x="{left + plot_w + 4}" y="{y + 11}" font-size="11" font-family="ui-monospace, monospace" fill="#111827">{p:.2f}</text>'
        )
    parts.append("</svg>")
    return "\n".join(parts)


def svg_pipeline() -> str:
    return """<svg viewBox="0 0 880 120" class="w-full h-auto" role="img" aria-label="Pipeline schematic">
  <defs>
    <marker id="arr" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#9ca3af"/>
    </marker>
  </defs>
  <rect x="8" y="14" width="186" height="92" rx="6" fill="#f9fafb" stroke="#e5e7eb"/>
  <text x="20" y="36" font-size="12" font-weight="600" fill="#111827">1. Orthogonal Modalities</text>
  <text x="20" y="54" font-size="11" fill="#2563eb">OpenCell (n=1,300 HEK293T)</text>
  <text x="20" y="71" font-size="11" fill="#0f766e">HPA IF (n=13,265 multi-line)</text>
  <text x="20" y="88" font-size="11" fill="#b45309">grassp MS (n=9,186 pan-human)</text>

  <line x1="194" y1="60" x2="226" y2="60" stroke="#9ca3af" stroke-width="1.5" marker-end="url(#arr)"/>

  <rect x="230" y="14" width="194" height="92" rx="6" fill="#f9fafb" stroke="#e5e7eb"/>
  <text x="242" y="36" font-size="12" font-weight="600" fill="#111827">2. Harmonization</text>
  <text x="242" y="54" font-size="11" fill="#4b5563">Reviewed Swiss-Prot IDs</text>
  <text x="242" y="71" font-size="11" fill="#4b5563">13-Compartment Ontology</text>
  <text x="242" y="88" font-size="11" font-weight="600" fill="#111827">3-Way Intersection: 1,087</text>

  <line x1="424" y1="60" x2="456" y2="60" stroke="#9ca3af" stroke-width="1.5" marker-end="url(#arr)"/>

  <rect x="460" y="14" width="196" height="92" rx="6" fill="#f9fafb" stroke="#e5e7eb"/>
  <text x="472" y="36" font-size="12" font-weight="600" fill="#111827">3. 2v1 + HEK293T Control</text>
  <text x="472" y="54" font-size="11" fill="#4b5563">Strict 2v1 vs Partial Bridges</text>
  <text x="472" y="71" font-size="11" fill="#4b5563">Hein_2025 OrgIP &amp; Frank_2026 DC</text>
  <text x="472" y="88" font-size="11" fill="#4b5563">+ Targeted HPA HEK293 XML</text>

  <line x1="656" y1="60" x2="688" y2="60" stroke="#9ca3af" stroke-width="1.5" marker-end="url(#arr)"/>

  <rect x="692" y="14" width="180" height="92" rx="6" fill="#f9fafb" stroke="#e5e7eb"/>
  <text x="704" y="36" font-size="12" font-weight="600" fill="#111827">4. Mechanism Screen</text>
  <text x="704" y="54" font-size="11" fill="#4b5563">Fisher Exact &amp; MWU + BH FDR</text>
  <text x="704" y="71" font-size="11" fill="#4b5563">Prob &amp; Reliability Sensitivity</text>
  <text x="704" y="88" font-size="11" fill="#4b5563">Ranked Top-20 Candidates</text>
</svg>"""


def render_example_card(ex: dict, embed_b64: bool) -> str:
    gene = ex["gene"]
    is_lim = ex["role"] == "Limitation"
    badge_cls = "badge-lim" if is_lim else "badge-adv"
    badge_txt = "Outlier Limitation" if is_lim else "Unique Advantage"
    oc_src = f"data:image/jpeg;base64,{ex['oc_thumb_b64']}" if embed_b64 else esc(ex["oc_thumb_file"])
    hpa_src = f"data:image/jpeg;base64,{ex['hpa_thumb_b64']}" if embed_b64 else esc(ex["hpa_thumb_file"])

    hein_txt = ex["hein25_full_set"] or "Not detected"
    frank_txt = ex["frank26_full_set"] or "Not detected"
    blurb = PROTEIN_BLURBS[gene]

    return f"""<article class="ex-card">
  <div class="ex-head">
    <div>
      <span class="gene-title">{esc(gene)}</span>
      <span class="meta-mono">{esc(ex['uniprot_id'])} · {esc(ex['ensg_id'])} · {ex['length']} aa · {ex['tm_count']} TM · {ex['isoform_count']} isoforms</span>
    </div>
    <span class="badge {badge_cls}">{badge_txt}</span>
  </div>
  <p class="ex-blurb">{esc(blurb)}</p>
  <div class="tri-grid">
    <div class="mod-box mod-oc">
      <div class="mod-label"><span>OpenCell (HEK293T · {esc(ex['oc_tagged_terminus'])}-tag)</span><a href="{esc(ex['oc_url'])}" target="_blank" rel="noopener">Portal ↗</a></div>
      <div class="thumb-wrap"><img src="{oc_src}" alt="OpenCell live-cell fluorescence thumbnail for {esc(gene)}" loading="lazy" width="260" height="260"/></div>
      <div class="mod-call"><strong>Raw:</strong> {esc(ex['oc_raw_g3'] or ex['oc_raw_g2'])}</div>
      <div class="mod-call muted"><strong>Core:</strong> {esc(ex['oc_full_set'].replace('|', ', '))}</div>
    </div>
    <div class="mod-box mod-hpa">
      <div class="mod-label"><span>HPA IF ({esc(ex['hpa_reliability'])} · {esc(ex['hpa_img_cell_line'])})</span><a href="{esc(ex['hpa_url'])}" target="_blank" rel="noopener">Atlas ↗</a></div>
      <div class="thumb-wrap"><img src="{hpa_src}" alt="HPA immunofluorescence thumbnail for {esc(gene)}" loading="lazy" width="260" height="260"/></div>
      <div class="mod-call"><strong>Main:</strong> {esc(ex['hpa_raw_main'])}{(' (+ ' + esc(ex['hpa_raw_add']) + ')') if ex['hpa_raw_add'] else ''}</div>
      <div class="mod-call muted"><strong>Core:</strong> {esc(ex['hpa_full_set'].replace('|', ', '))}</div>
    </div>
    <div class="mod-box mod-gp">
      <div class="mod-label"><span>grassp MS (Pan-Human &amp; HEK293T)</span><a href="{esc(ex['gp_url'])}" target="_blank" rel="noopener">Portal ↗</a></div>
      <div class="gp-chart-wrap">{svg_gp_probs(ex['gp_top4_probs'])}</div>
      <div class="mod-call"><strong>Pan-human:</strong> {esc(ex['gp_raw_compact'])} (p={ex['gp_top1_prob']:.2f})</div>
      <div class="mod-call muted"><strong>Hein_2025 (OrgIP):</strong> {esc(hein_txt.replace('|', ', '))}</div>
      <div class="mod-call muted"><strong>Frank_2026 (DC):</strong> {esc(frank_txt.replace('|', ', '))}</div>
    </div>
  </div>
</article>"""


def _s(v: object, default: str = "") -> str:
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return default
    s = str(v).strip()
    return default if s.lower() in {"", "nan", "none"} else s


def build_top20_table(df: pd.DataFrame, kind: str) -> str:
    if kind == "oc":
        headers = ["Gene", "Tag", "Justification", "OpenCell Call", "HPA (Rel.)", "Pan-Human MS (Prob)", "Hein_2025 / Frank_2026", "TM / Flags"]
        rows_html = []
        for r in df.to_dict("records"):
            flags = []
            if r["has_nterm_tm"]:
                flags.append("N-term TM")
            if r["has_cterm_tm"]:
                flags.append("C-term TM")
            if r["tm_count"] > 0 and not (r["has_nterm_tm"] or r["has_cterm_tm"]):
                flags.append(f"{r['tm_count']} TM")
            if r["oc_total_degree"] >= 20:
                flags.append(f"Deg {r['oc_total_degree']}")
            if not flags:
                flags.append(f"{r['length']} aa")
            hek = f"{_s(r['hein25_full_set'], '—')} / {_s(r['frank26_full_set'], '—')}"
            oc_call = _s(r["oc_raw_g3"]) or _s(r["oc_raw_g2"]) or _s(r["oc_full_set"])
            rows_html.append(
                f"<tr><td><strong>{esc(r['oc_gene'])}</strong><br><span class='sub'>{esc(r['uniprot_id'])}</span></td>"
                f"<td>{esc(r['oc_tagged_terminus'])}</td>"
                f"<td>{esc(_s(r['oc_insertion_justification_type'], '—'))}</td>"
                f"<td>{esc(oc_call)}</td>"
                f"<td>{esc(r['hpa_full_set'].replace('|', ', '))}<br><span class='sub'>{esc(r['hpa_reliability'])}</span></td>"
                f"<td>{esc(r['gp_full_set'].replace('|', ', '))} <span class='sub'>({r['gp_top1_prob']:.2f})</span></td>"
                f"<td>{esc(hek.replace('|', ', '))}</td>"
                f"<td>{esc(', '.join(flags))}</td></tr>"
            )
    elif kind == "hpa":
        headers = ["Gene", "HPA Rel.", "HPA Main / Add", "OpenCell Call", "Pan-Human MS (Prob)", "Hein_2025 / Frank_2026", "Driver / Flags"]
        rows_html = []
        for r in df.to_dict("records"):
            flags = []
            if r["soluble_cytosolic_consensus_oc_gp"]:
                flags.append("Soluble Cytosolic")
            if r["hpa_sc_var_intensity"] or r["hpa_sc_var_spatial"]:
                flags.append("SC Var")
            if r["hpa_cell_cycle_dep"]:
                flags.append("Cell Cycle")
            if r["is_dense_complex_subunit"]:
                flags.append("Dense Complex")
            hek = f"{_s(r['hein25_full_set'], '—')} / {_s(r['frank26_full_set'], '—')}"
            add_str = _s(r["hpa_raw_add"])
            hpa_raw = _s(r["hpa_raw_main"], "—") + (f" (+{add_str})" if add_str else "")
            rows_html.append(
                f"<tr><td><strong>{esc(r['oc_gene'])}</strong><br><span class='sub'>{esc(r['uniprot_id'])}</span></td>"
                f"<td>{esc(r['hpa_reliability'])}</td>"
                f"<td>{esc(hpa_raw)}</td>"
                f"<td>{esc(r['oc_full_set'].replace('|', ', '))}</td>"
                f"<td>{esc(r['gp_full_set'].replace('|', ', '))} <span class='sub'>({r['gp_top1_prob']:.2f})</span></td>"
                f"<td>{esc(hek.replace('|', ', '))}</td>"
                f"<td>{esc(', '.join(flags) or '—')}</td></tr>"
            )
    else:
        headers = ["Gene", "Assay Split", "Pan-Human MS (Prob)", "Hein_2025 / Frank_2026", "OpenCell Call", "HPA (Rel.)", "Mechanistic Flags"]
        rows_html = []
        for r in df.to_dict("records"):
            flags = []
            if r["is_peripheral_membrane"]:
                flags.append("Peripheral Memb")
            if r["consensus_condensate_oc_hpa"]:
                flags.append("Condensate")
            if r["isoform_count"] >= 3:
                flags.append(f"{r['isoform_count']} Isoforms")
            if r["has_isoform_diff_loc"]:
                flags.append("Diff-loc Isoforms")
            hek = f"{_s(r['hein25_full_set'], '—')} / {_s(r['frank26_full_set'], '—')}"
            rows_html.append(
                f"<tr><td><strong>{esc(r['oc_gene'])}</strong><br><span class='sub'>{esc(r['uniprot_id'])}</span></td>"
                f"<td>{esc(r['grassp_assay_split'].replace('_', ' '))}</td>"
                f"<td>{esc(r['gp_raw_compact'])} <span class='sub'>({r['gp_top1_prob']:.2f})</span></td>"
                f"<td>{esc(hek.replace('|', ', '))}</td>"
                f"<td>{esc(r['oc_full_set'].replace('|', ', '))}</td>"
                f"<td>{esc(r['hpa_full_set'].replace('|', ', '))}<br><span class='sub'>{esc(r['hpa_reliability'])}</span></td>"
                f"<td>{esc(', '.join(flags) or '—')}</td></tr>"
            )
    th = "".join(f"<th>{esc(h)}</th>" for h in headers)
    return f'<div class="tbl-wrap"><table class="data-tbl filterable-tbl"><thead><tr>{th}</tr></thead><tbody>{"".join(rows_html)}</tbody></table></div>'


def render_html(embed_b64: bool) -> str:
    master = pd.read_parquet(RES / "master_triangulation.parquet")
    hyp = pd.read_csv(RES / "hypothesis_tests.csv")
    sens = pd.read_csv(RES / "sensitivity_checks.csv")
    asym = pd.read_csv(RES / "multiloc_asymmetry.csv")
    ont = json.loads((RES / "ontology_mapping.json").read_text())
    audit = json.loads((RES / "mapping_audit.json").read_text())
    examples = json.loads((PROC / "example_thumbnails.json").read_text())

    top20_oc = pd.read_csv(RES / "top20_opencell_tagging_artifacts.csv")
    top20_hpa = pd.read_csv(RES / "top20_hpa_artifacts.csv")
    top20_gp = pd.read_csv(RES / "top20_grassp_artifacts.csv")

    vc = master["triangulation_class"].value_counts()
    vc_p = master["triangulation_primary_class"].value_counts()
    n_tot = len(master)
    n_agree = int(vc.get("Full_3way_agreement", 0))
    n_strict_out = int(vc.get("OpenCell_only_outlier", 0) + vc.get("HPA_only_outlier", 0) + vc.get("grassp_only_outlier", 0))
    n_hek_cov = int((master["hein25_full_set"].notna() | master["frank26_full_set"].notna()).sum())

    strict_chart = svg_horizontal_bars(
        [
            ("Full 3-way agreement", int(vc.get("Full_3way_agreement", 0)), "#10b981"),
            ("Partial multiloc bridge", int(vc.get("Partial_multiloc_bridge", 0)), "#6b7280"),
            ("HPA-only outlier", int(vc.get("HPA_only_outlier", 0)), "#0f766e"),
            ("grassp-only outlier", int(vc.get("grassp_only_outlier", 0)), "#b45309"),
            ("OpenCell-only outlier", int(vc.get("OpenCell_only_outlier", 0)), "#2563eb"),
            ("3-way disagreement", int(vc.get("3way_disagreement", 0)), "#ef4444"),
        ],
        max_val=n_tot,
    )
    prim_chart = svg_horizontal_bars(
        [
            ("Full 3-way agreement", int(vc_p.get("Full_3way_agreement", 0)), "#10b981"),
            ("HPA-only outlier", int(vc_p.get("HPA_only_outlier", 0)), "#0f766e"),
            ("Partial multiloc bridge", int(vc_p.get("Partial_multiloc_bridge", 0)), "#6b7280"),
            ("grassp-only outlier", int(vc_p.get("grassp_only_outlier", 0)), "#b45309"),
            ("OpenCell-only outlier", int(vc_p.get("OpenCell_only_outlier", 0)), "#2563eb"),
            ("3-way disagreement", int(vc_p.get("3way_disagreement", 0)), "#ef4444"),
        ],
        max_val=n_tot,
    )

    # Curated key hypothesis rows covering Families A, B, C cleanly
    key_test_ids = [
        "OC_strict_true_artifact_has_nterm_tm",
        "OC_primary_true_artifact_has_terminal_tm",
        "OC_primary_all_degree_mwu",
        "HPA_primary_hpa_low_reliability",
        "HPA_strict_hpa_low_reliability",
        "HPA_primary_hpa_uncertain_only",
        "HPA_primary_soluble_cytosolic_consensus_oc_gp",
        "HPA_strict_soluble_cytosolic_consensus_oc_gp",
        "HPA_strict_is_dense_complex_subunit",
        "GP_strict_is_peripheral_membrane",
        "GP_primary_is_peripheral_membrane",
        "GP_strict_BothFail_is_peripheral_membrane",
        "GP_strict_isoform_count_mwu",
        "GP_primary_isoform_ge3",
    ]
    hyp_key = hyp.set_index("test_id").loc[key_test_ids].reset_index()
    hyp_rows = []
    for r in hyp_key.to_dict("records"):
        if r["test_type"] == "Fisher_exact":
            case_str = f"{int(r['k_or_median_case'])}/{int(r['n_case'])} ({100*r['rate_or_iqr_case']:.1f}%)"
            bg_str = f"{int(r['k_or_median_bg'])}/{int(r['n_bg'])} ({100*r['rate_or_iqr_bg']:.1f}%)"
            eff_str = f"OR = {r['effect_size']:.2f}"
        else:
            case_str = f"med {r['k_or_median_case']:.1f} (IQR {r['rate_or_iqr_case']:.1f}, n={int(r['n_case'])})"
            bg_str = f"med {r['k_or_median_bg']:.1f} (IQR {r['rate_or_iqr_bg']:.1f}, n={int(r['n_bg'])})"
            eff_str = f"r = {r['effect_size']:.3f}"
        hyp_rows.append(
            f"<tr><td>{esc(r['hypothesis_family'])}</td>"
            f"<td><code>{esc(r['feature'])}</code><br><span class='sub'>{esc(r['comparison'].replace('_', ' '))}</span></td>"
            f"<td>{esc(case_str)}</td><td>{esc(bg_str)}</td>"
            f"<td class='mono'>{esc(eff_str)}</td>"
            f"<td class='mono'>{fmt_p(r['p_value'])}</td>"
            f"<td class='mono'>{fmt_p(r['q_value_family'])}</td></tr>"
        )

    sens_rows = []
    for r in sens.to_dict("records"):
        sens_rows.append(
            f"<tr><td>{esc(r['filter_name'].replace('_', ' '))}</td>"
            f"<td class='mono'>{int(r['n_total'])}</td>"
            f"<td class='mono'>{r['pct_Full_3way_agreement']:.1f}% ({int(r['n_Full_3way_agreement'])})</td>"
            f"<td class='mono'>{r['pct_OpenCell_only_outlier']:.1f}% ({int(r['n_OpenCell_only_outlier'])})</td>"
            f"<td class='mono'>{r['pct_HPA_only_outlier']:.1f}% ({int(r['n_HPA_only_outlier'])})</td>"
            f"<td class='mono'>{r['pct_grassp_only_outlier']:.1f}% ({int(r['n_grassp_only_outlier'])})</td>"
            f"<td class='mono'>OR={r['OR_OC_terminal_tm']:.2f} (p={fmt_p(r['p_OC_terminal_tm'])})</td></tr>"
        )

    # Ontology details rows
    ont_rows = []
    for comp in ont["core_compartments"]:
        oc_t = [k for k, v in ont["mapping"]["OpenCell"].items() if comp in v]
        hpa_t = [k for k, v in ont["mapping"]["HPA"].items() if comp in v]
        gp_t = [k for k, v in ont["mapping"]["grassp"].items() if comp in v]
        ont_rows.append(
            f"<tr><td><strong>{esc(comp)}</strong></td>"
            f"<td>{esc(', '.join(oc_t) or '—')}</td>"
            f"<td>{esc(', '.join(hpa_t) or '—')}</td>"
            f"<td>{esc(', '.join(gp_t) or '—')}</td></tr>"
        )

    oc_cards = "\n".join(render_example_card(x, embed_b64) for x in examples if x["modality"] == "OpenCell")
    hpa_cards = "\n".join(render_example_card(x, embed_b64) for x in examples if x["modality"] == "HPA")
    gp_cards = "\n".join(render_example_card(x, embed_b64) for x in examples if x["modality"] == "grassp")

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>3-Way Subcellular Localization Discordance Screen: OpenCell × HPA × grassp</title>
<style>
  *, *::before, *::after {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    background: #ffffff;
    color: #111827;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    font-size: 15px;
    line-height: 1.6;
    -webkit-font-smoothing: antialiased;
  }}
  .wrap {{ max-width: 1120px; margin: 0 auto; padding: 36px 24px 64px; }}
  header {{ border-bottom: 1px solid #e5e7eb; padding-bottom: 24px; margin-bottom: 32px; }}
  .eyebrow {{ font-size: 12px; font-weight: 600; letter-spacing: 0.06em; text-transform: uppercase; color: #6b7280; margin-bottom: 6px; }}
  h1 {{ font-size: 28px; line-height: 1.25; font-weight: 700; margin: 0 0 10px; letter-spacing: -0.015em; }}
  .subtitle {{ color: #4b5563; font-size: 16px; max-width: 820px; margin: 0; }}
  h2 {{ font-size: 20px; font-weight: 700; margin: 44px 0 12px; padding-bottom: 8px; border-bottom: 1px solid #e5e7eb; }}
  h3 {{ font-size: 16px; font-weight: 600; margin: 24px 0 8px; color: #111827; }}
  p {{ margin: 0 0 12px; color: #374151; }}
  a {{ color: #2563eb; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
  code, .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; font-size: 12.5px; font-variant-numeric: tabular-nums; }}
  .sub {{ color: #6b7280; font-size: 12px; font-weight: 400; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 14px; margin: 24px 0 0; }}
  .kpi {{ background: #f9fafb; border: 1px solid #e5e7eb; border-radius: 8px; padding: 14px 16px; }}
  .kpi-num {{ font-size: 24px; font-weight: 700; font-variant-numeric: tabular-nums; color: #111827; }}
  .kpi-lbl {{ font-size: 12px; font-weight: 600; color: #4b5563; margin-top: 2px; }}
  .kpi-sub {{ font-size: 12px; color: #6b7280; margin-top: 2px; }}
  .two-col {{ display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 20px; margin: 16px 0; }}
  .panel {{ background: #ffffff; border: 1px solid #e5e7eb; border-radius: 8px; padding: 16px 18px; }}
  .callout {{ background: #f9fafb; border-left: 3px solid #111827; padding: 12px 16px; margin: 16px 0; border-radius: 0 6px 6px 0; font-size: 14px; color: #374151; }}
  .tbl-wrap {{ overflow-x: auto; border: 1px solid #e5e7eb; border-radius: 8px; margin: 14px 0; }}
  .data-tbl {{ width: 100%; border-collapse: collapse; font-size: 13px; text-align: left; }}
  .data-tbl th {{ background: #f9fafb; color: #374151; font-weight: 600; padding: 9px 12px; border-bottom: 1px solid #e5e7eb; white-space: nowrap; }}
  .data-tbl td {{ padding: 8px 12px; border-bottom: 1px solid #f3f4f6; vertical-align: top; color: #1f2937; }}
  .data-tbl tr:last-child td {{ border-bottom: none; }}
  details {{ border: 1px solid #e5e7eb; border-radius: 8px; padding: 10px 14px; margin: 14px 0; background: #ffffff; }}
  summary {{ cursor: pointer; font-weight: 600; font-size: 14px; color: #111827; }}
  .mod-header {{ display: flex; align-items: center; gap: 10px; margin: 28px 0 10px; }}
  .dot {{ width: 10px; height: 10px; border-radius: 999px; display: inline-block; flex-shrink: 0; }}
  .dot-oc {{ background: #2563eb; }}
  .dot-hpa {{ background: #0f766e; }}
  .dot-gp {{ background: #b45309; }}
  .summary-split {{ display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 14px; margin-bottom: 16px; }}
  .summary-box {{ border: 1px solid #e5e7eb; border-radius: 8px; padding: 12px 16px; background: #f9fafb; font-size: 13.5px; }}
  .summary-box strong {{ display: block; margin-bottom: 4px; color: #111827; }}
  .ex-card {{ border: 1px solid #e5e7eb; border-radius: 8px; padding: 16px 18px; margin: 14px 0; background: #ffffff; break-inside: avoid; }}
  .ex-head {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 8px; margin-bottom: 8px; }}
  .gene-title {{ font-size: 17px; font-weight: 700; color: #111827; margin-right: 10px; }}
  .meta-mono {{ font-family: ui-monospace, monospace; font-size: 12px; color: #6b7280; }}
  .badge {{ font-size: 12px; font-weight: 600; padding: 2px 10px; border-radius: 999px; border: 1px solid; }}
  .badge-lim {{ color: #991b1b; background: #fef2f2; border-color: #fecaca; }}
  .badge-adv {{ color: #065f46; background: #ecfdf5; border-color: #a7f3d0; }}
  .ex-blurb {{ font-size: 14px; color: #374151; margin-bottom: 12px; }}
  .tri-grid {{ display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 12px; }}
  .mod-box {{ border: 1px solid #e5e7eb; border-top-width: 3px; border-radius: 6px; padding: 10px 12px; background: #ffffff; min-width: 0; }}
  .mod-oc {{ border-top-color: #2563eb; }}
  .mod-hpa {{ border-top-color: #0f766e; }}
  .mod-gp {{ border-top-color: #b45309; }}
  .mod-label {{ display: flex; justify-content: space-between; align-items: baseline; gap: 6px; font-size: 12px; font-weight: 600; color: #111827; margin-bottom: 8px; }}
  .mod-label a {{ font-weight: 500; font-size: 12px; white-space: nowrap; }}
  .thumb-wrap {{ width: 100%; aspect-ratio: 1 / 1; max-height: 210px; background: #111827; border-radius: 4px; overflow: hidden; display: flex; align-items: center; justify-content: center; margin-bottom: 8px; }}
  .thumb-wrap img {{ width: 100%; height: 100%; object-fit: cover; display: block; }}
  .gp-chart-wrap {{ margin-bottom: 8px; padding: 6px 0; }}
  .mod-call {{ font-size: 12.5px; color: #111827; line-height: 1.4; margin-top: 3px; word-break: break-word; }}
  .mod-call.muted {{ color: #4b5563; }}
  .tabs-bar {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; margin: 14px 0 8px; }}
  .tab-list {{ display: flex; flex-wrap: wrap; gap: 6px; }}
  .tab-btn {{ background: #ffffff; border: 1px solid #d1d5db; color: #374151; padding: 7px 14px; border-radius: 6px; font-size: 13px; font-weight: 600; cursor: pointer; }}
  .tab-btn[aria-selected="true"] {{ background: #111827; color: #ffffff; border-color: #111827; }}
  .search-input {{ border: 1px solid #d1d5db; border-radius: 6px; padding: 7px 12px; font-size: 13px; min-width: 220px; color: #111827; background: #ffffff; }}
  .tab-panel[hidden] {{ display: none; }}
  footer {{ margin-top: 48px; padding-top: 20px; border-top: 1px solid #e5e7eb; font-size: 12.5px; color: #6b7280; }}
  @media (max-width: 820px) {{
    .kpi-grid {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
    .two-col, .summary-split, .tri-grid {{ grid-template-columns: 1fr; }}
  }}
  @media print {{
    body {{ font-size: 12px; }}
    .wrap {{ padding: 0; max-width: 100%; }}
    .tabs-bar .search-input {{ display: none; }}
    .tab-panel[hidden] {{ display: block; margin-top: 18px; }}
  }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div class="eyebrow">Computational Proteomics · Subcellular Triangulation Report</div>
    <h1>Three-Way Subcellular Localization Discordance Screen</h1>
    <p class="subtitle">
      Using 2-against-1 (2v1) voting across <strong>OpenCell</strong> (live-cell endogenous tagging in HEK293T),
      the <strong>Human Protein Atlas</strong> (fixed-cell immunofluorescence), and <strong>grassp</strong>
      (mass spectrometry spatial proteomics) to separate true cell-line plasticity from modality-specific artifacts and unique biological strengths.
    </p>
    <div class="kpi-grid">
      <div class="kpi">
        <div class="kpi-num">{n_tot:,}</div>
        <div class="kpi-lbl">3-Way Harmonized Proteins</div>
        <div class="kpi-sub">Reviewed Swiss-Prot intersection</div>
      </div>
      <div class="kpi">
        <div class="kpi-num">{100*n_agree/n_tot:.1f}%</div>
        <div class="kpi-lbl">Full 3-Way Agreement</div>
        <div class="kpi-sub">{n_agree} proteins (192 exact; 655 subset)</div>
      </div>
      <div class="kpi">
        <div class="kpi-num">{n_strict_out}</div>
        <div class="kpi-lbl">Strict 2v1 Outliers</div>
        <div class="kpi-sub">24 OpenCell · 62 HPA · 27 grassp</div>
      </div>
      <div class="kpi">
        <div class="kpi-num">{100*n_hek_cov/n_tot:.1f}%</div>
        <div class="kpi-lbl">HEK293T MS Coverage</div>
        <div class="kpi-sub">{n_hek_cov}/{n_tot} in Hein_2025 or Frank_2026</div>
      </div>
    </div>
  </header>

  <section id="methodology">
    <h2>1. Methodology &amp; Cell-Line Confounding Control</h2>
    <p>
      Rather than building a consensus benchmark, we intersected canonical reviewed human UniProt accessions measured across all three orthogonal modalities
      and projected every localization annotation into an auditable <strong>13-compartment core ontology</strong> (preserving both top-1 primary labels and full multi-label sets).
    </p>
    <div class="panel" style="margin: 14px 0;">{svg_pipeline()}</div>

    <div class="tbl-wrap">
      <table class="data-tbl">
        <thead>
          <tr><th>Modality</th><th>Principle</th><th>Cell Line Context</th><th>Harmonized Pool</th><th>Key Confounder Controlled</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong style="color:#2563eb;">OpenCell</strong></td>
            <td>Live-cell confocal imaging of endogenous CRISPR split-mNG11 tags</td>
            <td><strong>100% HEK293T</strong></td>
            <td>{audit['opencell']['harmonized_rows']:,}</td>
            <td>N- or C-terminal tagging can sterically block membrane insertion or sorting signals</td>
          </tr>
          <tr>
            <td><strong style="color:#0f766e;">HPA Subcellular</strong></td>
            <td>Paraformaldehyde-fixed, detergent-permeabilized immunofluorescence</td>
            <td>Mostly U-2 OS, A-431, U-251 MG (only 6/63 OpenCell outliers stained in HEK293)</td>
            <td>{audit['hpa']['harmonized_rows']:,}</td>
            <td>Antibody cross-reactivity, cytosolic detergent washout, and non-HEK cell-line differences</td>
          </tr>
          <tr>
            <td><strong style="color:#b45309;">grassp (Pan-Human)</strong></td>
            <td>Graph integration of 51 spatial MS maps (DC, density gradient, OrgIP)</td>
            <td>~25+ human cell lines &amp; tissues</td>
            <td>{audit['grassp_panhuman']['harmonized_rows']:,}</td>
            <td>Cell lysis detachment, condensate sedimentation blurring, and gene-level isoform collapse</td>
          </tr>
          <tr>
            <td><strong>HEK293T MS Controls</strong></td>
            <td>Standalone <code>Hein_2025_HEK293_WT</code> (OrgIP) &amp; <code>Frank_2026_HEK293</code> (DC)</td>
            <td><strong>100% HEK293T</strong></td>
            <td>{audit['grassp_hein25']['harmonized_rows']:,} / {audit['grassp_frank26']['harmonized_rows']:,}</td>
            <td>Mandatory tie-breaker separating HEK293T plasticity from true tagging artifacts</td>
          </tr>
        </tbody>
      </table>
    </div>

    <div class="callout">
      <strong>Why HEK293T tie-breaking was essential:</strong> Because OpenCell is exclusively HEK293T while HPA and the pan-human grassp map pool across other cell types,
      an OpenCell-only outlier could reflect true HEK293T biology rather than a broken tag. Cross-checking against standalone HEK293T mass spectrometry
      (<code>Hein_2025</code> + <code>Frank_2026</code>) and per-gene HPA HEK293 XML records partitioned the 24 strict OpenCell-only outliers into
      <strong>20 true candidate tagging artifacts</strong> (disagreeing even with HEK293T MS) and <strong>4 candidate HEK293T plasticity proteins</strong>
      (<code>ARF1</code>, <code>COMMD1</code>, <code>DHX37</code>, <code>VAMP4</code>; 44 vs. 14 under primary top-1 voting).
    </div>

    <details>
      <summary>Inspect Explicit 13-Compartment Ontology Mapping Dictionary (auditable)</summary>
      <div class="tbl-wrap">
        <table class="data-tbl">
          <thead><tr><th>Core Compartment</th><th>OpenCell Terms</th><th>HPA Terms</th><th>grassp UniProt Coarse Terms</th></tr></thead>
          <tbody>{''.join(ont_rows)}</tbody>
        </table>
      </div>
      <p class="sub">Note: Generic microscopy <code>vesicles</code>/<code>Vesicles</code> projects to <code>Endosome|Lysosome|Peroxisome</code> for overlap voting (preventing false discordance where OpenCell lacks dedicated lysosome/peroxisome labels), while raw-concept cardinality counts it as 1 vesicular concept so multi-localization rates remain unbiased.</p>
    </details>
  </section>

  <section id="triangulation">
    <h2>2. 2v1 Triangulation &amp; Multi-Localization Asymmetry</h2>
    <div class="two-col">
      <div class="panel">
        <h3>Strict Multi-Label 2v1 Classes (N = {n_tot:,})</h3>
        {strict_chart}
      </div>
      <div class="panel">
        <h3>Primary Top-1 Only 2v1 Classes (N = {n_tot:,})</h3>
        {prim_chart}
      </div>
    </div>

    <div class="callout">
      <strong>Multi-localization asymmetry explains the 118 partial bridges:</strong> Microscopy detects minor spatial pools visually (raw-concept multi-localization rate:
      <strong>HPA 64.0%</strong> [mean 1.95], <strong>OpenCell 48.9%</strong> [mean 1.60]), whereas mass spectrometry is mass-weighted and reports where the bulk protein resides
      (<strong>grassp 27.2%</strong> [mean 1.31]; HPA vs. grassp Wilcoxon <code>p = 1.91e-70</code>, McNemar <code>p = 3.84e-65</code>).
      For example, <code>Nucleus + Cytoplasm/Cytosol</code> shuttling is called in 247 proteins by HPA and 238 by OpenCell, vs. 111 by grassp.
    </div>
  </section>

  <section id="statistics">
    <h2>3. Hypothesis Screen &amp; Sensitivity Checks</h2>
    <p>Two-sided Fisher's exact and Mann-Whitney U tests comparing each outlier class against the 3-way agreement background, with Benjamini-Hochberg FDR correction per hypothesis family.</p>
    <div class="tbl-wrap">
      <table class="data-tbl">
        <thead><tr><th>Family</th><th>Feature &amp; Comparison</th><th>Outliers</th><th>3-Way Agreement</th><th>Effect Size</th><th>Raw p</th><th>FDR q (family)</th></tr></thead>
        <tbody>{''.join(hyp_rows)}</tbody>
      </table>
    </div>

    <h3>Cross-Cutting Confidence Threshold Sensitivity</h3>
    <div class="tbl-wrap">
      <table class="data-tbl">
        <thead><tr><th>Confidence Filter</th><th>n</th><th>3-Way Agree</th><th>OpenCell Outlier</th><th>HPA Outlier</th><th>grassp Outlier</th><th>OC Terminal-TM Enrichment</th></tr></thead>
        <tbody>{''.join(sens_rows)}</tbody>
      </table>
    </div>
  </section>

  <section id="deep-dive">
    <h2>4. Modality Limitations vs. Unique Advantages (Representative Visuals)</h2>
    <p>
      2v1 voting highlights where each platform fails systematically, <strong>but the lone outlier is not always wrong</strong>:
      whenever two modalities share a physical blind spot (e.g., fixation + lysis disrupting transient complexes, or two microscopy pipelines lacking organelle co-stains),
      the minority modality can capture real biology missed by the majority.
    </p>

    <div class="mod-header"><span class="dot dot-oc"></span><h3 style="margin:0;">OpenCell (Live-Cell Endogenous Tagging in HEK293T)</h3></div>
    <div class="summary-split">
      <div class="summary-box">
        <strong>Main Limitations (Why OpenCell Outliers Fail)</strong>
        OpenCell pre-screened classical signal/transit peptides and KDEL/GPI/CAAX motifs, so remaining true artifacts are enriched for <strong>terminal transmembrane domains</strong> (N-term TM OR = 5.80, <code>p = 4.57e-3</code>; combined high-confidence terminal TM OR = 22.37, <code>p = 1.09e-4</code>) and lower complex degree, trapping mistargeted membrane proteins in vesicles.
      </div>
      <div class="summary-box">
        <strong>Unique Advantages (When OpenCell Is Right)</strong>
        Preserves <strong>HEK293T-specific localization</strong> (4/24 strict outliers confirmed by HEK293T MS) and <strong>fragile, transient live-cell interactions</strong> (e.g., ribosome-nascent-chain docking or dynamic membrane adaptors) that wash away during HPA fixation or grassp cell lysis.
      </div>
    </div>
    {oc_cards}

    <div class="mod-header"><span class="dot dot-hpa"></span><h3 style="margin:0;">Human Protein Atlas (Fixed-Cell Immunofluorescence)</h3></div>
    <div class="summary-split">
      <div class="summary-box">
        <strong>Main Limitations (Why HPA Outliers Fail)</strong>
        Strongly driven by <strong>lower antibody reliability</strong> (<code>Approved</code>/<code>Uncertain</code>: OR = 3.48–4.12, <code>p = 3.0e-13</code>) and <strong>soluble cytosolic washout</strong> (OR = 3.46, <code>p = 9.5e-11</code>), where poor fixation/permeabilization leaves faint off-target organelle staining. Abundant dense complexes (ribosomes/proteasomes) are depleted (OR = 0.21–0.36).
      </div>
      <div class="summary-box">
        <strong>Unique Advantages (When HPA Is Right)</strong>
        High-reliability (<code>Enhanced</code>/<code>Supported</code>) antibodies resolve <strong>transient cell-cycle structures</strong> in the ~5% of dividing cells (midbody, cytokinetic bridge) and <strong>fine ribonucleoprotein granules</strong> (P-bodies) averaged out by bulk MS or omitted from OpenCell's 17-term vocabulary.
      </div>
    </div>
    {hpa_cards}

    <div class="mod-header"><span class="dot dot-gp"></span><h3 style="margin:0;">grassp (Mass Spectrometry Spatial Proteomics)</h3></div>
    <div class="summary-split">
      <div class="summary-box">
        <strong>Main Limitations (Why grassp Outliers Fail)</strong>
        Strongly enriched for <strong>peripheral membrane proteins</strong> (OR = 5.41, <code>p = 2.1e-4</code>; rising to OR = 13.81 across shared DC + OrgIP failures) that detach into cytosol upon cell lysis, plus higher <strong>splice isoform counts</strong> (<code>p = 0.023</code>) and DC sedimentation blurring of condensates like nucleoli.
      </div>
      <div class="summary-box">
        <strong>Unique Advantages (When grassp Is Right)</strong>
        Provides <strong>unambiguous biochemical organelle identity</strong> without needing fluorescent co-stains—cleanly separating ER, Golgi, endosomes, and lysosomes that both OpenCell and HPA visually collapse into generic "vesicles."
      </div>
    </div>
    {gp_cards}
  </section>

  <section id="explorer">
    <h2>5. Ranked Top-20 Candidate Artifacts Explorer</h2>
    <p>Filter by gene symbol, compartment, or mechanistic flag. Full tables are exported as CSV/Parquet in <code>results/</code>.</p>
    <div class="tabs-bar">
      <div class="tab-list" role="tablist" aria-label="Outlier classes">
        <button class="tab-btn" role="tab" aria-selected="true" aria-controls="panel-oc" id="tab-oc">OpenCell Tagging Artifacts (20)</button>
        <button class="tab-btn" role="tab" aria-selected="false" aria-controls="panel-hpa" id="tab-hpa">HPA-Only Outliers (20)</button>
        <button class="tab-btn" role="tab" aria-selected="false" aria-controls="panel-gp" id="tab-gp">grassp-Only Outliers (20)</button>
      </div>
      <input type="search" id="tbl-search" class="search-input" placeholder="Filter gene or compartment…" aria-label="Filter candidate table"/>
    </div>
    <div id="panel-oc" class="tab-panel" role="tabpanel" aria-labelledby="tab-oc">{build_top20_table(top20_oc, 'oc')}</div>
    <div id="panel-hpa" class="tab-panel" role="tabpanel" aria-labelledby="tab-hpa" hidden>{build_top20_table(top20_hpa, 'hpa')}</div>
    <div id="panel-gp" class="tab-panel" role="tabpanel" aria-labelledby="tab-gp" hidden>{build_top20_table(top20_gp, 'gp')}</div>
  </section>

  <footer>
    <strong>Data Sources &amp; Licenses:</strong>
    <a href="https://opencell.sf.czbiohub.org/" target="_blank" rel="noopener">OpenCell</a> (CZ Biohub SF) ·
    <a href="https://www.proteinatlas.org/about/licence" target="_blank" rel="noopener">Human Protein Atlas</a> (CC BY-SA 3.0) ·
    <a href="https://grassp.apps.biohub.org/" target="_blank" rel="noopener">grassp Portal</a> (pan-human map, Hein_2025_HEK293_WT, Frank_2026_HEK293) ·
    <a href="https://www.uniprot.org/help/license" target="_blank" rel="noopener">UniProtKB/Swiss-Prot</a> (CC BY 4.0).
  </footer>
</div>

<script>
(function() {{
  const tabs = document.querySelectorAll('.tab-btn');
  const panels = document.querySelectorAll('.tab-panel');
  const search = document.getElementById('tbl-search');

  function applyFilter() {{
    const q = (search.value || '').trim().toLowerCase();
    panels.forEach(panel => {{
      const rows = panel.querySelectorAll('tbody tr');
      rows.forEach(tr => {{
        tr.style.display = (!q || tr.textContent.toLowerCase().includes(q)) ? '' : 'none';
      }});
    }});
  }}

  tabs.forEach(btn => {{
    btn.addEventListener('click', () => {{
      tabs.forEach(b => b.setAttribute('aria-selected', 'false'));
      panels.forEach(p => p.hidden = true);
      btn.setAttribute('aria-selected', 'true');
      const target = document.getElementById(btn.getAttribute('aria-controls'));
      if (target) target.hidden = false;
      applyFilter();
    }});
  }});

  if (search) {{
    search.addEventListener('input', applyFilter);
  }}
}})();
</script>
</body>
</html>"""


def main() -> None:
    standalone_html = render_html(embed_b64=True)
    out_standalone = RES / "subcellular_discordance_report.html"
    out_standalone.write_text(standalone_html, encoding="utf-8")

    artifact_html = render_html(embed_b64=False)
    ART_HTML_BODY.write_text(artifact_html, encoding="utf-8")
    print(f"Wrote standalone PI report: {out_standalone} ({out_standalone.stat().st_size / 1024:.1f} KB)")
    print(f"Wrote artifact HTML body: {ART_HTML_BODY} ({ART_HTML_BODY.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
