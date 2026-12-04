"""Canonicalize identifiers across OpenCell, HPA, and grassp and harmonize onto a 13-compartment ontology."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"

CORE_COMPARTMENTS = [
    "Nucleus",
    "Nucleolus",
    "Cytoplasm/Cytosol",
    "Mitochondrion",
    "ER",
    "Golgi",
    "Plasma membrane",
    "Endosome",
    "Lysosome",
    "Peroxisome",
    "Cytoskeleton",
    "Centrosome",
    "RNA granules/P-body",
]

# Explicit, auditable raw-term -> core compartment(s) mapping.
# Note: Microscopy "vesicles"/"Vesicles" is an ambiguous punctate category covering
# endosomes, lysosomes, and peroxisomes (OpenCell lacks dedicated endosome/lysosome/peroxisome labels).
ONTOLOGY_MAPPING: dict[str, dict[str, list[str]]] = {
    "OpenCell": {
        "nucleoplasm": ["Nucleus"],
        "chromatin": ["Nucleus"],
        "nuclear_membrane": ["Nucleus"],
        "nuclear_punctae": ["Nucleus"],
        "nucleolus_gc": ["Nucleolus"],
        "nucleolus_fc_dfc": ["Nucleolus"],
        "cytoplasmic": ["Cytoplasm/Cytosol"],
        "mitochondria": ["Mitochondrion"],
        "er": ["ER"],
        "golgi": ["Golgi"],
        "membrane": ["Plasma membrane"],
        "cell_contact": ["Plasma membrane"],
        "focal_adhesions": ["Plasma membrane"],
        "centrosome": ["Centrosome"],
        "cytoskeleton": ["Cytoskeleton"],
        "vesicles": ["Endosome", "Lysosome", "Peroxisome"],
        "big_aggregates": ["RNA granules/P-body"],
    },
    "HPA": {
        "Nucleoplasm": ["Nucleus"],
        "Nuclear bodies": ["Nucleus"],
        "Nuclear speckles": ["Nucleus"],
        "Nuclear membrane": ["Nucleus"],
        "Mitotic chromosome": ["Nucleus"],
        "Kinetochore": ["Nucleus"],
        "Nucleoli": ["Nucleolus"],
        "Nucleoli fibrillar center": ["Nucleolus"],
        "Nucleoli rim": ["Nucleolus"],
        "Cytosol": ["Cytoplasm/Cytosol"],
        "Aggresome": ["Cytoplasm/Cytosol"],
        "Rods & Rings": ["Cytoplasm/Cytosol"],
        "Mitochondria": ["Mitochondrion"],
        "Endoplasmic reticulum": ["ER"],
        "Golgi apparatus": ["Golgi"],
        "Plasma membrane": ["Plasma membrane"],
        "Cell Junctions": ["Plasma membrane"],
        "Focal adhesion sites": ["Plasma membrane"],
        "Endosomes": ["Endosome"],
        "Lysosomes": ["Lysosome"],
        "Peroxisomes": ["Peroxisome"],
        "Vesicles": ["Endosome", "Lysosome", "Peroxisome"],
        "Actin filaments": ["Cytoskeleton"],
        "Microtubules": ["Cytoskeleton"],
        "Intermediate filaments": ["Cytoskeleton"],
        "Microtubule ends": ["Cytoskeleton"],
        "Mitotic spindle": ["Cytoskeleton"],
        "Cytokinetic bridge": ["Cytoskeleton"],
        "Midbody": ["Cytoskeleton"],
        "Midbody ring": ["Cytoskeleton"],
        "Cleavage furrow": ["Cytoskeleton"],
        "Centrosome": ["Centrosome"],
        "Centriolar satellite": ["Centrosome"],
        "Basal body": ["Centrosome"],
        "Flagellar centriole": ["Centrosome"],
        "Primary cilium": ["Centrosome"],
        "Primary cilium tip": ["Centrosome"],
        "Primary cilium transition zone": ["Centrosome"],
        "Cytoplasmic bodies": ["RNA granules/P-body"],
        # Sperm-specific / non-somatic structures -> Unmapped/Other
        "Acrosome": [],
        "Annulus": [],
        "Calyx": [],
        "Connecting piece": [],
        "End piece": [],
        "Equatorial segment": [],
        "Mid piece": [],
        "Perinuclear theca": [],
        "Principal piece": [],
        "Lipid droplets": [],
    },
    "grassp": {
        "Nucleus": ["Nucleus"],
        "Nucleus membrane": ["Nucleus"],
        "Nuclear pore complex": ["Nucleus"],
        "Nucleolus": ["Nucleolus"],
        "Cytoplasm": ["Cytoplasm/Cytosol"],
        "40S cytosolic ribosome": ["Cytoplasm/Cytosol"],
        "60S cytosolic ribosome": ["Cytoplasm/Cytosol"],
        "Proteasome": ["Cytoplasm/Cytosol"],
        "Mitochondrion": ["Mitochondrion"],
        "Endoplasmic reticulum": ["ER"],
        "ERGIC": ["ER", "Golgi"],
        "Golgi apparatus": ["Golgi"],
        "Cell membrane": ["Plasma membrane"],
        "Cell cortex": ["Plasma membrane"],
        "Endosome": ["Endosome"],
        "Early endosome": ["Endosome"],
        "Lysosome": ["Lysosome"],
        "Peroxisome": ["Peroxisome"],
        "Cytoskeleton": ["Cytoskeleton"],
        "Centrosome": ["Centrosome"],
        "Cilium": ["Centrosome"],
        "RNA granules": ["RNA granules/P-body"],
        "P-body": ["RNA granules/P-body"],
        "Stress granule": ["RNA granules/P-body"],
        "Autophagosome": [],
        "Lipid droplet": [],
    },
}

CONDENSATE_RAW_TERMS = {
    # OpenCell
    "nucleolus_gc",
    "nucleolus_fc_dfc",
    "nuclear_punctae",
    "big_aggregates",
    # HPA
    "Nucleoli",
    "Nucleoli fibrillar center",
    "Nucleoli rim",
    "Nuclear speckles",
    "Nuclear bodies",
    "Cytoplasmic bodies",
    # grassp
    "Nucleolus",
    "RNA granules",
    "P-body",
    "Stress granule",
}


def _split_terms(val: object, sep: str = ";") -> list[str]:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    s = str(val).strip()
    if not s or s.lower() in {"nan", "none", ""}:
        return []
    return [t.strip() for t in s.split(sep) if t.strip()]


def _map_terms(raw_terms: list[str], modality_key: str, unmapped_counter: dict[str, int]) -> list[str]:
    mapping = ONTOLOGY_MAPPING[modality_key]
    out: list[str] = []
    seen: set[str] = set()
    for t in raw_terms:
        if t not in mapping:
            unmapped_counter[f"{modality_key}:UNLISTED:{t}"] = unmapped_counter.get(f"{modality_key}:UNLISTED:{t}", 0) + 1
            continue
        mapped = mapping[t]
        if not mapped:
            unmapped_counter[f"{modality_key}:UNMAPPED:{t}"] = unmapped_counter.get(f"{modality_key}:UNMAPPED:{t}", 0) + 1
            continue
        for c in mapped:
            if c not in seen:
                seen.add(c)
                out.append(c)
    return out


def _clean_uniprot_id(raw_id: str, reviewed_set: set[str]) -> str | None:
    """Canonicalize a UniProt ID (strip isoform suffix -N); return None if not in reviewed human set."""
    s = str(raw_id).strip()
    if not s or s.lower() in {"nan", "none"}:
        return None
    if ";" in s:
        # Take only if unambiguous single reviewed canonical ID after stripping isoform suffixes
        parts = {re.sub(r"-\d+$", "", p.strip()) for p in s.split(";") if p.strip()}
        parts = parts & reviewed_set
        if len(parts) == 1:
            return next(iter(parts))
        return None
    base = re.sub(r"-\d+$", "", s)
    return base if base in reviewed_set else None


def build_gene_lookup(uf: pd.DataFrame) -> tuple[dict[str, str], dict[str, str], dict[str, int]]:
    reviewed_set = set(uf["uniprot_id"])
    # Unique gene_primary -> uniprot_id
    gp_counts = uf["gene_primary"].value_counts()
    unique_gp = set(gp_counts[gp_counts == 1].index)
    gene_to_up = dict(
        zip(
            uf.loc[uf["gene_primary"].isin(unique_gp), "gene_primary"],
            uf.loc[uf["gene_primary"].isin(unique_gp), "uniprot_id"],
        )
    )
    # Unambiguous gene synonyms
    syn_map: dict[str, set[str]] = {}
    for row in uf[["uniprot_id", "gene_synonyms"]].itertuples(index=False):
        for syn in str(row[1]).split():
            syn = syn.strip()
            if syn:
                syn_map.setdefault(syn, set()).add(row[0])
    syn_to_up = {k: next(iter(v)) for k, v in syn_map.items() if len(v) == 1 and k not in gene_to_up}
    stats = {
        "reviewed_total": len(uf),
        "unique_gene_primary": len(gene_to_up),
        "ambiguous_gene_primary": int((gp_counts > 1).sum()),
        "unique_synonym_fallbacks": len(syn_to_up),
        "reviewed_set_size": len(reviewed_set),
    }
    return gene_to_up, syn_to_up, stats


def harmonize_opencell(uf: pd.DataFrame, unmapped: dict[str, int]) -> tuple[pd.DataFrame, dict]:
    oc_loc = pd.read_csv(PROC / "opencell_localization.csv")
    oc_meta = pd.read_csv(PROC / "opencell_metadata.csv")
    oc_deg = pd.read_parquet(PROC / "opencell_complex_degree.parquet")

    df = oc_meta.merge(oc_loc, on="ensg_id", how="inner")
    df["tagged_terminus"] = df["tagged_terminus"].astype(str).str.strip().str.upper()

    reviewed_set = set(uf["uniprot_id"])
    df["uniprot_canon"] = df["uniprot_id"].apply(lambda x: _clean_uniprot_id(x, reviewed_set))
    dropped_nonreviewed = int(df["uniprot_canon"].isna().sum())
    df = df[df["uniprot_canon"].notna()].copy()

    # Check duplicate canonical UniProt IDs
    dup_ups = int(df["uniprot_canon"].duplicated().sum())
    df = df.merge(oc_deg, on="ensg_id", how="left")
    for c in ["oc_bait_degree", "oc_prey_degree", "oc_total_degree"]:
        df[c] = df[c].fillna(0).astype(int)

    records = []
    dropped_unlabeled = 0
    for row in df.itertuples(index=False):
        g3 = _split_terms(row.annotations_grade_3, ";")
        g2 = _split_terms(row.annotations_grade_2, ";")
        g1 = _split_terms(row.annotations_grade_1, ";")
        # Primary raw terms = highest non-empty grade (g3 else g2 else g1)
        primary_raw = g3 if g3 else (g2 if g2 else g1)
        # Full multi-label raw terms: grade 3 + grade 2 (and grade 1 fallback if both 3 & 2 empty)
        full_raw = list(dict.fromkeys((g3 + g2) if (g3 or g2) else g1))
        full_with_g1_raw = list(dict.fromkeys(g3 + g2 + g1))

        primary_core = _map_terms(primary_raw, "OpenCell", unmapped)
        full_core = _map_terms(full_raw, "OpenCell", unmapped)
        if not primary_core and full_core:
            primary_core = full_core
        if not full_core:
            dropped_unlabeled += 1
            continue

        # Raw concept cardinality (treats vesicles as 1 concept instead of 3)
        raw_concepts_g32 = list(dict.fromkeys(
            ["Vesicle_umbrella" if t == "vesicles" else "|".join(ONTOLOGY_MAPPING["OpenCell"].get(t, [t])) for t in full_raw]
        ))

        records.append(
            {
                "uniprot_id": row.uniprot_canon,
                "oc_gene": row.gene_name,
                "oc_ensg_id": row.ensg_id,
                "oc_tagged_terminus": row.tagged_terminus,
                "oc_insertion_justification_type": str(row.insertion_justification_type) if pd.notna(row.insertion_justification_type) else "",
                "oc_frac_mng11": float(row.fraction_mng11_integrated_alleles) if pd.notna(row.fraction_mng11_integrated_alleles) else np.nan,
                "oc_bait_degree": row.oc_bait_degree,
                "oc_prey_degree": row.oc_prey_degree,
                "oc_total_degree": row.oc_total_degree,
                "oc_raw_g3": ";".join(g3),
                "oc_raw_g2": ";".join(g2),
                "oc_raw_g1": ";".join(g1),
                "oc_primary_set": "|".join(primary_core),
                "oc_full_set": "|".join(full_core),
                "oc_n_core_full": len(full_core),
                "oc_n_concepts_raw": len(raw_concepts_g32),
                "oc_has_vesicles": "vesicles" in full_raw,
                "oc_has_big_aggregates": "big_aggregates" in full_raw,
                "oc_has_condensate_raw": any(t in CONDENSATE_RAW_TERMS for t in full_raw),
                "oc_has_grade3": len(g3) > 0,
            }
        )

    out = pd.DataFrame(records)
    audit = {
        "raw_rows": len(oc_meta),
        "dropped_nonreviewed_uniprot": dropped_nonreviewed,
        "duplicate_canonical_uniprot": dup_ups,
        "dropped_no_core_label": dropped_unlabeled,
        "harmonized_rows": len(out),
    }
    return out, audit


def harmonize_hpa(uf: pd.DataFrame, gene_to_up: dict[str, str], syn_to_up: dict[str, str], unmapped: dict[str, int]) -> tuple[pd.DataFrame, dict]:
    hpa_sub = pd.read_parquet(PROC / "hpa_subcellular.parquet")
    hpa_meta = pd.read_parquet(PROC / "hpa_metadata.parquet")
    reviewed_set = set(uf["uniprot_id"])

    # Map HPA Gene (Ensembl ID) -> UniProt via hpa_metadata first, then primary gene symbol
    meta_map = hpa_meta.set_index("Ensembl")[["Uniprot", "Protein class", "RNA cell line specificity", "RNA cell line specificity score", "Antibody", "Reliability (IF)"]].to_dict("index")

    mapped_ups = []
    map_source = {"hpa_uniprot": 0, "gene_primary": 0, "gene_synonym": 0, "unmapped": 0}
    for row in hpa_sub.itertuples(index=False):
        ensg = str(row.Gene).strip()
        gname = str(row._1).strip()  # 'Gene name'
        m = meta_map.get(ensg, {})
        up = _clean_uniprot_id(m.get("Uniprot", ""), reviewed_set)
        if up:
            map_source["hpa_uniprot"] += 1
        elif gname in gene_to_up:
            up = gene_to_up[gname]
            map_source["gene_primary"] += 1
        elif gname in syn_to_up:
            up = syn_to_up[gname]
            map_source["gene_synonym"] += 1
        else:
            map_source["unmapped"] += 1
        mapped_ups.append(up)

    hpa_sub["uniprot_canon"] = mapped_ups
    hpa_sub = hpa_sub.merge(
        hpa_meta[["Ensembl", "Protein class", "RNA cell line specificity", "RNA cell line specificity score", "Antibody"]].rename(columns={"Ensembl": "Gene"}),
        on="Gene",
        how="left",
    )

    valid = hpa_sub[hpa_sub["uniprot_canon"].notna()].copy()
    # Handle duplicate canonical UniProt IDs (keep highest reliability tier, then most annotations)
    tier_rank = {"Enhanced": 4, "Supported": 3, "Approved": 2, "Uncertain": 1}
    valid["_tier_rank"] = valid["Reliability"].map(tier_rank).fillna(0)
    valid["_has_main"] = valid["Main location"].fillna("").str.len() > 0
    valid = valid.sort_values(["uniprot_canon", "_tier_rank", "_has_main"], ascending=[True, False, False])
    dup_dropped = int(valid["uniprot_canon"].duplicated().sum())
    valid = valid.drop_duplicates(subset=["uniprot_canon"], keep="first").copy()

    records = []
    dropped_no_core = 0
    for row in valid.itertuples(index=False):
        main_raw = _split_terms(getattr(row, "_3"), ";")  # 'Main location'
        add_raw = _split_terms(getattr(row, "_4"), ";")   # 'Additional location'
        primary_raw = main_raw if main_raw else add_raw
        full_raw = list(dict.fromkeys(main_raw + add_raw))

        primary_core = _map_terms(primary_raw, "HPA", unmapped)
        full_core = _map_terms(full_raw, "HPA", unmapped)
        if not primary_core and full_core:
            primary_core = full_core
        if not full_core:
            dropped_no_core += 1
            continue

        sc_int = str(getattr(row, "_10") or "").strip()  # Single-cell variation intensity
        sc_spa = str(getattr(row, "_11") or "").strip()  # Single-cell variation spatial
        ccd = str(getattr(row, "_12") or "").strip()     # Cell cycle dependency

        raw_concepts = list(dict.fromkeys(
            ["Vesicle_umbrella" if t == "Vesicles" else "|".join(ONTOLOGY_MAPPING["HPA"].get(t, [t])) for t in full_raw if ONTOLOGY_MAPPING["HPA"].get(t)]
        ))

        rna_spec = str(getattr(row, "_15") or "").strip() if hasattr(row, "_15") else ""
        # Safer direct column access via dict? Let's avoid positional tuple pitfalls below!
        records.append(row.uniprot_canon)

    # Re-iterate cleanly with to_dict("records") to guarantee zero positional index bugs
    records_clean = []
    dropped_no_core = 0
    for d in valid.to_dict("records"):
        main_raw = _split_terms(d["Main location"], ";")
        add_raw = _split_terms(d["Additional location"], ";")
        primary_raw = main_raw if main_raw else add_raw
        full_raw = list(dict.fromkeys(main_raw + add_raw))

        primary_core = _map_terms(primary_raw, "HPA", unmapped)
        full_core = _map_terms(full_raw, "HPA", unmapped)
        if not primary_core and full_core:
            primary_core = full_core
        if not full_core:
            dropped_no_core += 1
            continue

        sc_int = str(d.get("Single-cell variation intensity") or "").strip()
        sc_spa = str(d.get("Single-cell variation spatial") or "").strip()
        ccd = str(d.get("Cell cycle dependency") or "").strip()
        for val_name in [sc_int, sc_spa, ccd]:
            pass
        has_sc_int = sc_int not in ("", "nan", "None")
        has_sc_spa = sc_spa not in ("", "nan", "None")
        has_ccd = ccd not in ("", "nan", "None")

        raw_concepts = list(dict.fromkeys(
            ["Vesicle_umbrella" if t == "Vesicles" else "|".join(ONTOLOGY_MAPPING["HPA"].get(t, [t])) for t in full_raw if ONTOLOGY_MAPPING["HPA"].get(t)]
        ))

        rna_spec = str(d.get("RNA cell line specificity") or "").strip()
        rna_tau = pd.to_numeric(d.get("RNA cell line specificity score"), errors="coerce")

        records_clean.append(
            {
                "uniprot_id": d["uniprot_canon"],
                "hpa_ensg_id": d["Gene"],
                "hpa_gene": d["Gene name"],
                "hpa_reliability": d["Reliability"],
                "hpa_raw_main": ";".join(main_raw),
                "hpa_raw_add": ";".join(add_raw),
                "hpa_primary_set": "|".join(primary_core),
                "hpa_full_set": "|".join(full_core),
                "hpa_n_core_full": len(full_core),
                "hpa_n_concepts_raw": len(raw_concepts),
                "hpa_has_vesicles": "Vesicles" in full_raw,
                "hpa_has_condensate_raw": any(t in CONDENSATE_RAW_TERMS for t in full_raw),
                "hpa_sc_var_intensity": has_sc_int,
                "hpa_sc_var_spatial": has_sc_spa,
                "hpa_sc_var_any": has_sc_int or has_sc_spa,
                "hpa_cell_cycle_dep": has_ccd,
                "hpa_rna_cellline_spec": rna_spec,
                "hpa_rna_cellline_tau": float(rna_tau) if pd.notna(rna_tau) else np.nan,
                "hpa_protein_class": str(d.get("Protein class") or ""),
                "hpa_antibody": str(d.get("Antibody") or ""),
            }
        )

    out = pd.DataFrame(records_clean)
    audit = {
        "raw_rows": len(hpa_sub),
        "mapping_sources": map_source,
        "duplicate_uniprot_collapsed": dup_dropped,
        "dropped_no_core_label": dropped_no_core,
        "harmonized_rows": len(out),
    }
    return out, audit


def harmonize_grassp_dataset(
    name: str,
    prefix: str,
    uf: pd.DataFrame,
    gene_to_up: dict[str, str],
    unmapped: dict[str, int],
    probs_file: Path | None = None,
) -> tuple[pd.DataFrame, dict]:
    obs = pd.read_parquet(PROC / f"grassp_{name}_obs.parquet")
    reviewed_set = set(uf["uniprot_id"])

    def _map_grassp_row(d: dict) -> str | None:
        up = _clean_uniprot_id(d.get("raw_id", ""), reviewed_set)
        if up:
            return up
        for col in ["Majority protein IDs", "Protein IDs"]:
            val = str(d.get(col) or "")
            if val and val not in ("nan", "None"):
                cands = {re.sub(r"-\d+$", "", p.strip()) for p in val.split(";") if p.strip()} & reviewed_set
                if len(cands) == 1:
                    return next(iter(cands))
        for col in ["Gene_name_canonical", "gene_symbol"]:
            g = str(d.get(col) or "").strip()
            if g in gene_to_up:
                return gene_to_up[g]
        return None

    obs["uniprot_canon"] = [_map_grassp_row(d) for d in obs[["raw_id"] + [c for c in ["Majority protein IDs", "Protein IDs", "Gene_name_canonical", "gene_symbol"] if c in obs.columns]].to_dict("records")]
    obs["is_isoform_id"] = obs["raw_id"].astype(str).str.contains(r"-\d+$")
    nonreviewed = int(obs["uniprot_canon"].isna().sum())
    valid = obs[obs["uniprot_canon"].notna()].copy()

    probs_df = None
    if probs_file and probs_file.exists():
        probs_df = pd.read_parquet(probs_file)
        prob_cols = [c for c in probs_df.columns if c != "raw_id"]
        valid = valid.merge(probs_df, on="raw_id", how="left")
    else:
        prob_cols = []

    # Collapse multiple isoform rows per canonical UniProt ID (e.g., Frank_2026_HEK293):
    # prefer canonical non-isoform row if present, else highest ind_diff_uniprot_coarse_probability,
    # and also track union of multi-isoform calls!
    valid["prob_num"] = pd.to_numeric(valid["ind_diff_uniprot_coarse_probability"], errors="coerce").fillna(0.0)
    valid["has_compact"] = valid["ind_diff_uniprot_coarse_label_compact"].notna() & (
        ~valid["ind_diff_uniprot_coarse_label_compact"].astype(str).isin(["nan", "None", ""])
    )
    valid = valid.sort_values(
        ["uniprot_canon", "is_isoform_id", "has_compact", "prob_num"],
        ascending=[True, True, False, False],
    )

    # Track multi-isoform union before deduplicating
    iso_counts = valid.groupby("uniprot_canon").size().to_dict()
    dup_rows = int(valid["uniprot_canon"].duplicated().sum())

    # Union of mapped compartments across isoforms (if multiple isoforms exist)
    iso_union_core: dict[str, list[str]] = {}
    for uid, grp in valid.groupby("uniprot_canon"):
        if len(grp) > 1:
            terms_all: list[str] = []
            for v in grp["ind_diff_uniprot_coarse_label_compact"]:
                sep = "/" if "/" in str(v) else ";"
                terms_all.extend(_split_terms(v, sep))
            iso_union_core[uid] = _map_terms(list(dict.fromkeys(terms_all)), "grassp", {})

    dedup = valid.drop_duplicates(subset=["uniprot_canon"], keep="first").copy()

    records = []
    dropped_no_label = 0
    for d in dedup.to_dict("records"):
        uid = d["uniprot_canon"]
        coarse_raw = str(d.get("ind_diff_uniprot_coarse") or "").strip()
        compact_raw = str(d.get("ind_diff_uniprot_coarse_label_compact") or "").strip()
        fine_raw = str(d.get("ind_diff_uniprot_fine_label_compact") or "").strip()

        sep = "/" if "/" in compact_raw else ";"
        compact_terms = _split_terms(compact_raw, sep)
        coarse_terms = _split_terms(coarse_raw, sep)

        # Top-1 raw label: ind_diff_uniprot_coarse if present, else argmax from probs, else first compact term
        top1_raw = ""
        if coarse_terms:
            top1_raw = coarse_terms[0]
        elif prob_cols:
            vals = {c: d.get(c, 0.0) for c in prob_cols if pd.notna(d.get(c))}
            if vals:
                top1_raw = max(vals, key=vals.get)
        elif compact_terms:
            top1_raw = compact_terms[0]

        primary_core = _map_terms([top1_raw] if top1_raw else [], "grassp", unmapped)
        # Full multi-label set: official compact multi-label call (prob >= 0.50);
        # if compact is empty, check prob >= 0.20 in probability matrix? No, keep track separately!
        full_terms = compact_terms if compact_terms else ([top1_raw] if top1_raw else [])
        full_core = _map_terms(full_terms, "grassp", unmapped)

        # Also extract secondary probabilities >= 0.20 if panhuman matrix exists
        prob_ge20_terms = []
        if prob_cols:
            for c in prob_cols:
                val = d.get(c, 0.0)
                if pd.notna(val) and float(val) >= 0.20:
                    prob_ge20_terms.append(c)
        prob_ge20_core = _map_terms(prob_ge20_terms, "grassp", {}) if prob_ge20_terms else []

        if not primary_core and full_core:
            primary_core = full_core
        if not compact_terms or not full_core:
            dropped_no_label += 1
            continue

        fine_terms = _split_terms(fine_raw, "/" if "/" in fine_raw else ";")
        has_condensate_raw = any(t in CONDENSATE_RAW_TERMS for t in (full_terms + fine_terms)) or any(
            k in fine_raw.lower() for k in ["speckle", "p-body", "stress granule", "ribonucleoprotein granule", "pml body", "cajal body"]
        )

        # Raw concept count for multi-localization symmetry
        raw_concepts = list(dict.fromkeys(
            ["|".join(ONTOLOGY_MAPPING["grassp"].get(t, [t])) for t in full_terms if ONTOLOGY_MAPPING["grassp"].get(t)]
        ))

        rec = {
            "uniprot_id": uid,
            f"{prefix}_raw_coarse": coarse_raw if coarse_raw not in ("nan", "None") else "",
            f"{prefix}_raw_compact": compact_raw,
            f"{prefix}_raw_fine": fine_raw if fine_raw not in ("nan", "None") else "",
            f"{prefix}_top1_raw": top1_raw,
            f"{prefix}_top1_prob": float(d["prob_num"]),
            f"{prefix}_primary_set": "|".join(primary_core),
            f"{prefix}_full_set": "|".join(full_core),
            f"{prefix}_prob_ge20_set": "|".join(prob_ge20_core) if prob_ge20_core else "|".join(full_core),
            f"{prefix}_n_core_full": len(full_core),
            f"{prefix}_n_concepts_raw": len(raw_concepts),
            f"{prefix}_has_condensate_raw": has_condensate_raw,
            f"{prefix}_n_isoforms_ms": iso_counts.get(uid, 1),
            f"{prefix}_iso_union_set": "|".join(iso_union_core.get(uid, full_core)),
        }
        if "n_maps_detected" in d:
            rec[f"{prefix}_n_maps_detected"] = int(d["n_maps_detected"]) if pd.notna(d["n_maps_detected"]) else 0
        if "comp_diff_panhuman" in d:
            cd_raw = str(d.get("comp_diff_panhuman") or "").strip()
            cd_core = _map_terms(_split_terms(cd_raw, "/"), "grassp", {})
            rec[f"{prefix}_comp_panhuman_set"] = "|".join(cd_core)
            rec[f"{prefix}_comp_panhuman_prob"] = float(d.get("comp_diff_panhuman_probability") or 0.0)
        records.append(rec)

    out = pd.DataFrame(records)
    audit = {
        "raw_rows": len(obs),
        "dropped_nonreviewed": nonreviewed,
        "isoform_rows_collapsed": dup_rows,
        "dropped_no_compact_or_unmapped": dropped_no_label,
        "harmonized_rows": len(out),
    }
    return out, audit


def main() -> None:
    uf = pd.read_parquet(PROC / "uniprot_features.parquet")
    gene_to_up, syn_to_up, up_stats = build_gene_lookup(uf)

    unmapped: dict[str, int] = {}
    oc_df, oc_audit = harmonize_opencell(uf, unmapped)
    hpa_df, hpa_audit = harmonize_hpa(uf, gene_to_up, syn_to_up, unmapped)
    gp_pan, gp_pan_audit = harmonize_grassp_dataset(
        "panhuman", "gp", uf, gene_to_up, unmapped, probs_file=PROC / "grassp_panhuman_probs.parquet"
    )
    gp_hein, gp_hein_audit = harmonize_grassp_dataset(
        "Hein_2025_HEK293_WT", "hein25", uf, gene_to_up, unmapped
    )
    gp_frank, gp_frank_audit = harmonize_grassp_dataset(
        "Frank_2026_HEK293", "frank26", uf, gene_to_up, unmapped, probs_file=PROC / "grassp_Frank_2026_HEK293_probs.parquet"
    )

    oc_df.to_parquet(PROC / "harmonized_opencell.parquet", index=False)
    hpa_df.to_parquet(PROC / "harmonized_hpa.parquet", index=False)
    gp_pan.to_parquet(PROC / "harmonized_grassp_panhuman.parquet", index=False)
    gp_hein.to_parquet(PROC / "harmonized_grassp_hein25.parquet", index=False)
    gp_frank.to_parquet(PROC / "harmonized_grassp_frank26.parquet", index=False)

    # Save auditable ontology dictionary + unmapped counts
    ontology_doc = {
        "core_compartments": CORE_COMPARTMENTS,
        "mapping": ONTOLOGY_MAPPING,
        "condensate_raw_terms": sorted(CONDENSATE_RAW_TERMS),
        "unmapped_or_excluded_term_counts": dict(sorted(unmapped.items())),
    }
    (RES / "ontology_mapping.json").write_text(json.dumps(ontology_doc, indent=2))

    # Intersection check
    oc_ids = set(oc_df["uniprot_id"])
    hpa_ids = set(hpa_df["uniprot_id"])
    gp_ids = set(gp_pan["uniprot_id"])
    inter_ids = oc_ids & hpa_ids & gp_ids

    audit_doc = {
        "uniprot_lookup": up_stats,
        "opencell": oc_audit,
        "hpa": hpa_audit,
        "grassp_panhuman": gp_pan_audit,
        "grassp_hein25": gp_hein_audit,
        "grassp_frank26": gp_frank_audit,
        "intersection_3way": len(inter_ids),
        "oc_in_hein25": len(inter_ids & set(gp_hein["uniprot_id"])),
        "oc_in_frank26": len(inter_ids & set(gp_frank["uniprot_id"])),
        "oc_in_either_hek_ms": len(inter_ids & (set(gp_hein["uniprot_id"]) | set(gp_frank["uniprot_id"]))),
    }
    (RES / "mapping_audit.json").write_text(json.dumps(audit_doc, indent=2))
    print(json.dumps(audit_doc, indent=2))
    print("Unmapped counts:", json.dumps(unmapped, indent=2))


if __name__ == "__main__":
    main()
