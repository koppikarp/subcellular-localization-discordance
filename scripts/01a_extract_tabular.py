"""Extract compact Parquet tables from OpenCell interactions, HPA TSVs, and UniProt TSV."""
from __future__ import annotations

import re
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path("/Users/pratik/Development/Comparison")
TMP = ROOT / "data" / "tmp"
PROC = ROOT / "data" / "processed"


def extract_opencell_interactions() -> None:
    path = TMP / "opencell_interactions.csv"
    df = pd.read_csv(path)
    # Count distinct interactors per target bait, and also total undirected degree across bait/prey
    bait_deg = (
        df.groupby("target_ensg_id")["interactor_ensg_id"]
        .nunique()
        .rename("oc_bait_degree")
    )
    prey_deg = (
        df.groupby("interactor_ensg_id")["target_ensg_id"]
        .nunique()
        .rename("oc_prey_degree")
    )
    # Undirected unique partners
    edges_a = df[["target_ensg_id", "interactor_ensg_id"]].rename(
        columns={"target_ensg_id": "a", "interactor_ensg_id": "b"}
    )
    edges_b = df[["interactor_ensg_id", "target_ensg_id"]].rename(
        columns={"interactor_ensg_id": "a", "target_ensg_id": "b"}
    )
    undir = pd.concat([edges_a, edges_b], ignore_index=True).drop_duplicates()
    undir_deg = undir.groupby("a")["b"].nunique().rename("oc_total_degree")

    deg = pd.concat([bait_deg, prey_deg, undir_deg], axis=1).fillna(0).astype(int)
    deg.index.name = "ensg_id"
    deg = deg.reset_index()
    deg.to_parquet(PROC / "opencell_complex_degree.parquet", index=False)
    print(f"Saved opencell_complex_degree.parquet: {deg.shape}")
    path.unlink()


def extract_hpa() -> None:
    sub_zip = TMP / "subcellular_location.tsv.zip"
    with zipfile.ZipFile(sub_zip) as zf:
        with zf.open(zf.namelist()[0]) as f:
            hpa_sub = pd.read_csv(f, sep="\t", dtype=str)
    print("HPA subcellular columns:", list(hpa_sub.columns))
    hpa_sub.to_parquet(PROC / "hpa_subcellular.parquet", index=False)
    print(f"Saved hpa_subcellular.parquet: {hpa_sub.shape}")
    sub_zip.unlink()

    all_zip = TMP / "proteinatlas.tsv.zip"
    with zipfile.ZipFile(all_zip) as zf:
        with zf.open(zf.namelist()[0]) as f:
            cols_preview = pd.read_csv(f, sep="\t", nrows=0).columns.tolist()
    wanted = [
        "Gene",
        "Gene synonym",
        "Ensembl",
        "Uniprot",
        "Protein class",
        "RNA cell line specificity",
        "RNA cell line distribution",
        "RNA cell line specificity score",
        "RNA cell line specific nTPM",
        "Antibody",
        "Reliability (IF)",
        "Subcellular location",
        "Subcellular main location",
        "Subcellular additional location",
        "CCD Protein",
        "CCD Transcript",
        "Interactions",
    ]
    usecols = [c for c in wanted if c in cols_preview]
    with zipfile.ZipFile(all_zip) as zf:
        with zf.open(zf.namelist()[0]) as f:
            hpa_meta = pd.read_csv(f, sep="\t", usecols=usecols, dtype=str)
    hpa_meta.to_parquet(PROC / "hpa_metadata.parquet", index=False)
    print(f"Saved hpa_metadata.parquet: {hpa_meta.shape}, cols={usecols}")
    all_zip.unlink()


def _parse_spans(ft_text: str, label_prefix: str | None = None) -> list[tuple[int, int, str]]:
    """Parse UniProt feature coordinate spans like 'TRANSMEM 10..30; /note=\"...\"'."""
    if not ft_text:
        return []
    spans: list[tuple[int, int, str]] = []
    # Match entries such as SIGNAL 1..24; or REGION 1..120; /note="Disordered"
    pattern = re.compile(r"([A-Z_]+)\s+(?:[<>]?(\d+))\.\.(?:[<>]?(\d+))(.*?)(?=(?:;\s*[A-Z_]+\s+[<>]?\d+\.\.)|$)")
    for m in pattern.finditer(ft_text):
        ftype = m.group(1)
        if label_prefix and ftype != label_prefix:
            continue
        start = int(m.group(2))
        end = int(m.group(3))
        rest = m.group(4)
        spans.append((start, end, rest))
    return spans


def _parse_single_pos(ft_text: str, label_prefix: str | None = None) -> list[tuple[int, str]]:
    """Parse single-position features like LIPID 185; /note=\"S-farnesyl cysteine\"."""
    if not ft_text:
        return []
    out: list[tuple[int, str]] = []
    pattern = re.compile(r"([A-Z_]+)\s+(\d+)(?!\.\.)(.*?)(?=(?:;\s*[A-Z_]+\s+\d+)|$)")
    for m in pattern.finditer(ft_text):
        ftype = m.group(1)
        if label_prefix and ftype != label_prefix:
            continue
        out.append((int(m.group(2)), m.group(3)))
    return out


DENSE_COMPLEX_PATTERNS = re.compile(
    r"\b("
    r"ribosom(?:e|al)|"
    r"proteasom(?:e|al)|"
    r"respiratory chain|oxidative phosphorylation|mitochondrial complex|"
    r"NADH dehydrogenase|cytochrome c oxidase|cytochrome b-c1|ATP synthase|"
    r"spliceosom(?:e|al)|"
    r"nuclear pore complex|"
    r"chaperonin|TCP-1|TRiC|CCT complex|"
    r"RNA polymerase|"
    r"exosome \(RNase complex\)|"
    r"mediator complex|"
    r"anaphase-promoting complex"
    r")\b",
    re.IGNORECASE,
)


def extract_uniprot() -> None:
    tsv_path = TMP / "uniprot_human_reviewed.tsv"
    df = pd.read_csv(tsv_path, sep="\t", dtype=str).fillna("")
    print("UniProt raw columns:", list(df.columns), "rows:", len(df))

    records = []
    for row in df.itertuples(index=False):
        acc = row[0]
        entry_name = row[1]
        gene_primary = row[2]
        gene_syn = row[3]
        xref_ensg = row[4]
        length = int(row[5]) if row[5] else 0
        mass = int(row[6]) if row[6] else 0
        ft_signal = row[7]
        ft_transit = row[8]
        ft_transmem = row[9]
        ft_intramem = row[10]
        ft_lipid = row[11]
        ft_region = row[12]
        ft_compbias = row[13]
        cc_alt = row[14]
        cc_sub = row[15]
        cc_loc = row[16]
        go_c = row[17]
        seq = row[18].strip()

        # Ensembl gene IDs from xref_ensembl (e.g., ENST000... [ENSG000...]; or ENSG000...)
        ensg_ids = sorted(set(re.findall(r"ENSG\d+", xref_ensg)))

        has_signal = bool(ft_signal.strip())
        has_any_transit = bool(ft_transit.strip())
        has_mito_transit = bool(re.search(r"Mitochondrion", ft_transit, re.IGNORECASE))
        has_nterm_targeting = has_signal or has_any_transit

        # C-terminal sequence motifs
        has_kdel_hdel = bool(re.search(r"[KH]DEL$", seq))
        has_er_ret_broad = bool(re.search(r"[KHRS][DE]EL$", seq))
        has_caax_seq = bool(re.search(r"C[AILMVFWP]{2}[ACDFGHIKLMNPQRSTVWY]$", seq))
        has_pts1 = bool(re.search(r"[SAC][KRH][LM]$", seq))

        # UniProt lipid annotations
        lipid_lower = ft_lipid.lower()
        has_gpi_anchor = "gpi-anchor" in lipid_lower
        lipid_positions = _parse_single_pos(ft_lipid, "LIPID")
        has_cterm_lipidation = any(
            (length > 0 and pos >= length - 15)
            and any(k in note.lower() for k in ["farnesyl", "geranylgeranyl", "prenyl", "methyl", "palmitoyl", "gpi"])
            for pos, note in lipid_positions
        ) or ("farnesyl" in lipid_lower or "geranylgeranyl" in lipid_lower)

        has_cterm_targeting = has_kdel_hdel or has_gpi_anchor or has_pts1 or has_cterm_lipidation

        # Transmembrane topology
        tm_spans = _parse_spans(ft_transmem, "TRANSMEM")
        intramem_spans = _parse_spans(ft_intramem, "INTRAMEM")
        all_tm = tm_spans + intramem_spans
        tm_count = len(tm_spans)
        has_tm = tm_count > 0
        has_nterm_tm = any(start <= 50 for start, _, _ in tm_spans)
        has_cterm_tm = any((length > 0 and end >= length - 50) for _, end, _ in tm_spans)

        # Peripheral membrane protein (UniProt annotation and no TM)
        is_peripheral_membrane = bool(
            re.search(r"Peripheral membrane protein", cc_loc, re.IGNORECASE) and tm_count == 0
        )

        # Disordered regions
        disordered_len = 0
        for s, e, note in _parse_spans(ft_region, "REGION"):
            if "disordered" in note.lower():
                disordered_len += max(0, e - s + 1)
        disordered_frac = disordered_len / length if length > 0 else 0.0
        has_disordered_region = (disordered_len >= 30) or (disordered_frac >= 0.30)
        has_compbias = bool(ft_compbias.strip())

        # Isoforms
        m_iso = re.search(r"Named isoforms=(\d+)", cc_alt)
        isoform_count = int(m_iso.group(1)) if m_iso else 1
        has_multi_isoform = isoform_count > 1
        has_isoform_diff_loc = bool(re.search(r"\[Isoform [^\]]+\]:", cc_loc))

        # Complexes
        in_annotated_complex = bool(
            re.search(r"\b(subunit|complex|heteromer|heterodimer|heterotrimer|homodimer|homooligomer|oligomer)\b", cc_sub, re.IGNORECASE)
        )
        is_dense_complex_subunit = bool(
            DENSE_COMPLEX_PATTERNS.search(go_c) or DENSE_COMPLEX_PATTERNS.search(cc_sub)
        )

        records.append(
            {
                "uniprot_id": acc,
                "uniprot_entry_name": entry_name,
                "gene_primary": gene_primary,
                "gene_synonyms": gene_syn,
                "ensembl_gene_ids": ";".join(ensg_ids),
                "length": length,
                "mass": mass,
                "has_signal_peptide": has_signal,
                "has_mito_transit": has_mito_transit,
                "has_any_transit": has_any_transit,
                "has_nterm_targeting": has_nterm_targeting,
                "has_kdel_hdel": has_kdel_hdel,
                "has_er_ret_broad": has_er_ret_broad,
                "has_caax_seq": has_caax_seq,
                "has_pts1": has_pts1,
                "has_gpi_anchor": has_gpi_anchor,
                "has_cterm_lipidation": has_cterm_lipidation,
                "has_cterm_targeting": has_cterm_targeting,
                "tm_count": tm_count,
                "intramem_count": len(intramem_spans),
                "has_tm": has_tm,
                "has_nterm_tm": has_nterm_tm,
                "has_cterm_tm": has_cterm_tm,
                "is_peripheral_membrane": is_peripheral_membrane,
                "disordered_aa_len": disordered_len,
                "disordered_aa_fraction": round(disordered_frac, 4),
                "has_disordered_region": has_disordered_region,
                "has_compbias": has_compbias,
                "isoform_count": isoform_count,
                "has_multi_isoform": has_multi_isoform,
                "has_isoform_diff_loc": has_isoform_diff_loc,
                "in_annotated_complex": in_annotated_complex,
                "is_dense_complex_subunit": is_dense_complex_subunit,
                "cc_subcellular_location": cc_loc,
                "go_c": go_c,
            }
        )

    out_df = pd.DataFrame(records)
    out_df.to_parquet(PROC / "uniprot_features.parquet", index=False)
    print(f"Saved uniprot_features.parquet: {out_df.shape}")
    for col in [
        "has_signal_peptide",
        "has_mito_transit",
        "has_kdel_hdel",
        "has_caax_seq",
        "has_gpi_anchor",
        "has_pts1",
        "has_cterm_lipidation",
        "has_cterm_targeting",
        "has_tm",
        "has_nterm_tm",
        "has_cterm_tm",
        "is_peripheral_membrane",
        "has_disordered_region",
        "has_multi_isoform",
        "has_isoform_diff_loc",
        "is_dense_complex_subunit",
    ]:
        print(f"  {col}: {int(out_df[col].sum())}")
    tsv_path.unlink()


if __name__ == "__main__":
    extract_opencell_interactions()
    extract_hpa()
    extract_uniprot()
