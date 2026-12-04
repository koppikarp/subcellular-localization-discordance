"""Fetch per-cell-line IF staining annotations from HPA XML for OpenCell-only outlier genes."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(
    0,
    "/Users/pratik/.gemini/config/plugins/structural-biology/skills/human_protein_atlas_database/scripts",
)
import hpa_cli  # type: ignore

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"
sys.path.insert(0, str(ROOT / "scripts"))
import importlib
harmonize = importlib.import_module("02_harmonize")
HPA_MAP_LOWER = {k.lower(): v for k, v in harmonize.ONTOLOGY_MAPPING["HPA"].items()}


def parse_gene_cell_lines(ensg: str) -> dict:
    try:
        root = hpa_cli._fetch_xml(ensg)
    except Exception as exc:
        return {
            "hpa_cell_lines_stained": "",
            "hpa_hek293_stained": False,
            "hpa_hek293_locations_raw": f"ERROR:{exc}",
            "hpa_hek293_core_set": "",
        }

    for elem in root.iter():
        if "}" in elem.tag:
            elem.tag = elem.tag.split("}", 1)[1]

    cell_lines: list[str] = []
    hek_locs: list[str] = []

    for ce in root.findall(".//cellExpression"):
        if ce.get("technology") != "ICC/IF":
            continue
        for data in ce.findall(".//data"):
            cl_node = data.find("cellLine")
            if cl_node is None or not (cl_node.text or "").strip():
                continue
            cl_name = cl_node.text.strip()
            if cl_name not in cell_lines:
                cell_lines.append(cl_name)
            if "hek" in cl_name.lower() or "293" in cl_name.lower():
                for loc_node in data.findall(".//location"):
                    lt = (loc_node.text or "").strip()
                    if lt and lt not in hek_locs:
                        hek_locs.append(lt)

    hek_core: list[str] = []
    for lt in hek_locs:
        for c in HPA_MAP_LOWER.get(lt.lower(), []):
            if c not in hek_core:
                hek_core.append(c)

    hek_stained = any("hek" in c.lower() or "293" in c.lower() for c in cell_lines)
    return {
        "hpa_cell_lines_stained": ";".join(cell_lines),
        "hpa_hek293_stained": hek_stained,
        "hpa_hek293_locations_raw": ";".join(hek_locs),
        "hpa_hek293_core_set": "|".join(hek_core),
    }


def main() -> None:
    outliers = pd.read_csv(PROC / "opencell_outliers_for_hpa_hek.csv")
    rows = []
    for i, d in enumerate(outliers.to_dict("records"), 1):
        info = parse_gene_cell_lines(d["hpa_ensg_id"])
        info["uniprot_id"] = d["uniprot_id"]
        rows.append(info)
        if i % 15 == 0 or i == len(outliers):
            print(f"Fetched {i}/{len(outliers)} HPA XML entries...", flush=True)

    out = pd.DataFrame(rows)
    out.to_parquet(PROC / "hpa_hek293_outliers.parquet", index=False)
    print(f"Saved hpa_hek293_outliers.parquet: {out.shape}")
    print("HEK 293 stained count:", int(out["hpa_hek293_stained"].sum()))
    if out["hpa_hek293_stained"].sum() > 0:
        print(out[out["hpa_hek293_stained"]].to_string())


if __name__ == "__main__":
    main()
