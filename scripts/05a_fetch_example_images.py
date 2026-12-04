"""Fetch compact microscopy thumbnails from OpenCell & HPA and grassp probability profiles for 12 featured examples."""
from __future__ import annotations

import base64
import io
import json
import sys
import urllib.request
from pathlib import Path

import pandas as pd
from PIL import Image

sys.path.insert(
    0,
    "/Users/pratik/.gemini/config/plugins/structural-biology/skills/human_protein_atlas_database/scripts",
)
import hpa_cli  # type: ignore
from polite_http import http_client  # type: ignore

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
ART_ASSETS = Path("/Users/pratik/.gemini/antigravity/brain/fc363b16-b9ae-4dcc-bcfa-6f1c23f32dba/report_assets")
ART_ASSETS.mkdir(parents=True, exist_ok=True)

FEATURED = [
    ("SLC2A1", "OpenCell", "Limitation"),
    ("ELOVL1", "OpenCell", "Limitation"),
    ("ARF1", "OpenCell", "Advantage"),
    ("SRP54", "OpenCell", "Advantage"),
    ("KRAS", "HPA", "Limitation"),
    ("RICTOR", "HPA", "Limitation"),
    ("VPS4A", "HPA", "Advantage"),
    ("EDC3", "HPA", "Advantage"),
    ("PI4KB", "grassp", "Limitation"),
    ("TCOF1", "grassp", "Limitation"),
    ("ITPR3", "grassp", "Advantage"),
    ("OCRL", "grassp", "Advantage"),
]

OC_CLIENT = http_client.HttpClient("https://opencell.sf.czbiohub.org", qps=4.0)


def _compress_jpeg_bytes(raw_bytes: bytes, max_dim: int = 260, quality: int = 82) -> bytes:
    with Image.open(io.BytesIO(raw_bytes)) as img:
        img = img.convert("RGB")
        img.thumbnail((max_dim, max_dim), Image.Resampling.LANCZOS)
        buf = io.BytesIO()
        img.save(buf, format="JPEG", quality=quality, optimize=True)
        return buf.getvalue()


def fetch_opencell_line_map() -> dict[str, dict]:
    raw = OC_CLIENT.fetch_bytes("https://opencell.sf.czbiohub.org/api/lines?publication_ready=true")
    lines = json.loads(raw.decode("utf-8"))
    out = {}
    for x in lines:
        ensg = x.get("metadata", {}).get("ensg_id")
        if ensg:
            out[ensg] = {
                "cell_line_id": x["metadata"]["cell_line_id"],
                "target_name": x["metadata"].get("target_name"),
                "target_terminus": x["metadata"].get("target_terminus"),
            }
    return out


def fetch_opencell_thumb(ensg: str, oc_map: dict[str, dict]) -> dict:
    info = oc_map.get(ensg)
    if not info:
        return {"ok": False, "error": f"No OpenCell line for {ensg}"}
    cid = info["cell_line_id"]
    for url in [
        f"https://opencell.sf.czbiohub.org/api/lines/{cid}/fovs?fields=rois&annotatedonly=true",
        f"https://opencell.sf.czbiohub.org/api/lines/{cid}/fovs?fields=rois",
    ]:
        raw = OC_CLIENT.fetch_bytes(url)
        fovs = json.loads(raw.decode("utf-8"))
        for fov in fovs:
            for roi in fov.get("rois", []):
                b64 = roi.get("thumbnail", {}).get("data")
                if b64:
                    jpeg_raw = base64.b64decode(b64)
                    comp = _compress_jpeg_bytes(jpeg_raw)
                    return {
                        "ok": True,
                        "cell_line_id": cid,
                        "fov_id": fov.get("metadata", {}).get("id"),
                        "roi_id": roi.get("id"),
                        "jpeg_bytes": comp,
                    }
    return {"ok": False, "error": f"No ROI thumbnail for cell_line_id={cid}"}


def fetch_hpa_thumb(ensg: str) -> dict:
    root = hpa_cli._fetch_xml(ensg)
    for elem in root.iter():
        if "}" in elem.tag:
            elem.tag = elem.tag.split("}", 1)[1]

    candidates = []
    for ce in root.findall(".//cellExpression"):
        if ce.get("technology") != "ICC/IF":
            continue
        for data in ce.findall(".//data"):
            cl_node = data.find("cellLine")
            cl_name = (cl_node.text or "").strip() if cl_node is not None else ""
            locs = [(l.text or "").strip() for l in data.findall(".//location") if (l.text or "").strip()]
            for img in data.findall(".//imageUrl"):
                u = (img.text or "").strip()
                if u:
                    candidates.append((cl_name, locs, u))
        # Also fallback to summary imageUrl directly under cellExpression
        for img in ce.findall("./imageUrl"):
            u = (img.text or "").strip()
            if u:
                candidates.append(("Representative", [], u))

    # Prefer _blue_red_green.jpg (shows protein in green, microtubules in red, nucleus in blue) or _selected.jpg
    chosen = None
    for cl, locs, u in candidates:
        if "_blue_red_green.jpg" in u and cl:
            chosen = (cl, locs, u)
            break
    if not chosen:
        for cl, locs, u in candidates:
            if "_selected.jpg" in u or "if_selected.jpg" in u:
                chosen = (cl, locs, u)
                break
    if not chosen and candidates:
        chosen = candidates[0]

    if not chosen:
        return {"ok": False, "error": f"No HPA IF imageUrl for {ensg}"}

    cl, locs, url = chosen
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        raw_img = resp.read()
    comp = _compress_jpeg_bytes(raw_img)
    return {
        "ok": True,
        "cell_line": cl or "HPA IF",
        "cell_line_locs": "; ".join(locs),
        "source_url": url,
        "jpeg_bytes": comp,
    }


def main() -> None:
    df = pd.read_parquet(RES / "master_triangulation.parquet")
    probs = pd.read_parquet(PROC / "grassp_panhuman_probs.parquet")
    prob_cols = [c for c in probs.columns if c != "raw_id"]
    probs_idx = probs.set_index("raw_id")

    oc_map = fetch_opencell_line_map()
    out_records = []

    for gene, modality, role in FEATURED:
        row_df = df[df["oc_gene"] == gene]
        if len(row_df) != 1:
            raise ValueError(f"Expected 1 row for {gene}, got {len(row_df)}")
        d = row_df.iloc[0].to_dict()
        ensg = d["hpa_ensg_id"]
        uid = d["uniprot_id"]

        oc_res = fetch_opencell_thumb(ensg, oc_map)
        hpa_res = fetch_hpa_thumb(ensg)

        if not oc_res["ok"] or not hpa_res["ok"]:
            raise RuntimeError(f"Image fetch failed for {gene}: OC={oc_res}, HPA={hpa_res}")

        oc_file = ART_ASSETS / f"{gene}_opencell.jpg"
        hpa_file = ART_ASSETS / f"{gene}_hpa.jpg"
        oc_file.write_bytes(oc_res["jpeg_bytes"])
        hpa_file.write_bytes(hpa_res["jpeg_bytes"])

        # Top 4 pan-human grassp probabilities
        p_row = probs_idx.loc[uid, prob_cols].sort_values(ascending=False).head(4)
        top_probs = [{"compartment": str(k), "prob": round(float(v), 4)} for k, v in p_row.items()]

        out_records.append(
            {
                "gene": gene,
                "uniprot_id": uid,
                "ensg_id": ensg,
                "modality": modality,
                "role": role,
                "triangulation_class": d["triangulation_class"],
                "triangulation_primary_class": d["triangulation_primary_class"],
                "oc_tagged_terminus": d["oc_tagged_terminus"],
                "oc_raw_g3": d["oc_raw_g3"],
                "oc_raw_g2": d["oc_raw_g2"],
                "oc_full_set": d["oc_full_set"],
                "oc_url": f"https://opencell.sf.czbiohub.org/target/{ensg}",
                "oc_thumb_file": f"report_assets/{gene}_opencell.jpg",
                "oc_thumb_b64": base64.b64encode(oc_res["jpeg_bytes"]).decode("ascii"),
                "oc_fov_id": oc_res["fov_id"],
                "hpa_reliability": d["hpa_reliability"],
                "hpa_raw_main": d["hpa_raw_main"],
                "hpa_raw_add": d["hpa_raw_add"],
                "hpa_full_set": d["hpa_full_set"],
                "hpa_url": f"https://www.proteinatlas.org/{ensg}-{gene}/subcellular",
                "hpa_thumb_file": f"report_assets/{gene}_hpa.jpg",
                "hpa_thumb_b64": base64.b64encode(hpa_res["jpeg_bytes"]).decode("ascii"),
                "hpa_img_cell_line": hpa_res["cell_line"],
                "hpa_img_source_url": hpa_res["source_url"],
                "gp_raw_compact": d["gp_raw_compact"],
                "gp_full_set": d["gp_full_set"],
                "gp_top1_prob": round(float(d["gp_top1_prob"]), 4),
                "gp_top4_probs": top_probs,
                "gp_url": f"https://grassp.apps.biohub.org/proteins/{uid}",
                "hein25_full_set": "" if pd.isna(d["hein25_full_set"]) else str(d["hein25_full_set"]),
                "hein25_prob": None if pd.isna(d["hein25_top1_prob"]) else round(float(d["hein25_top1_prob"]), 3),
                "frank26_full_set": "" if pd.isna(d["frank26_full_set"]) else str(d["frank26_full_set"]),
                "frank26_prob": None if pd.isna(d["frank26_top1_prob"]) else round(float(d["frank26_top1_prob"]), 3),
                "length": int(d["length"]),
                "tm_count": int(d["tm_count"]),
                "isoform_count": int(d["isoform_count"]),
                "is_peripheral_membrane": bool(d["is_peripheral_membrane"]),
                "has_nterm_tm": bool(d["has_nterm_tm"]),
                "has_cterm_tm": bool(d["has_cterm_tm"]),
            }
        )
        print(
            f"OK {gene} ({uid}): OC={len(oc_res['jpeg_bytes'])//1024}KB, "
            f"HPA={len(hpa_res['jpeg_bytes'])//1024}KB ({hpa_res['cell_line']}), "
            f"GP_top1={top_probs[0]['compartment']} ({top_probs[0]['prob']})"
        )

    (PROC / "example_thumbnails.json").write_text(json.dumps(out_records, indent=2))
    total_kb = sum(p.stat().st_size for p in ART_ASSETS.glob("*.jpg")) / 1024
    print(f"Saved 24 thumbnails ({total_kb:.1f} KB total) and example_thumbnails.json")


if __name__ == "__main__":
    main()
