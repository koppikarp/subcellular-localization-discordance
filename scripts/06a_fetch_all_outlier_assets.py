"""Fetch compact 200x200 JPEG microscopy thumbnails from OpenCell and HPA for all 122 strict discordant proteins."""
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

OC_CLIENT = http_client.HttpClient("https://opencell.sf.czbiohub.org", qps=5.0)


def _compress_jpeg(raw_bytes: bytes, max_dim: int = 200, quality: int = 74) -> bytes:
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
            out[ensg] = {"cell_line_id": x["metadata"]["cell_line_id"]}
    return out


def fetch_oc_thumb(ensg: str, oc_map: dict[str, dict]) -> tuple[bool, bytes]:
    info = oc_map.get(ensg)
    if not info:
        return False, b""
    cid = info["cell_line_id"]
    for url in [
        f"https://opencell.sf.czbiohub.org/api/lines/{cid}/fovs?fields=rois&annotatedonly=true",
        f"https://opencell.sf.czbiohub.org/api/lines/{cid}/fovs?fields=rois",
    ]:
        try:
            raw = OC_CLIENT.fetch_bytes(url)
            fovs = json.loads(raw.decode("utf-8"))
            for fov in fovs:
                for roi in fov.get("rois", []):
                    b64 = roi.get("thumbnail", {}).get("data")
                    if b64:
                        return True, _compress_jpeg(base64.b64decode(b64))
        except Exception:
            continue
    return False, b""


def fetch_hpa_thumb(ensg: str) -> tuple[bool, bytes, str]:
    try:
        root = hpa_cli._fetch_xml(ensg)
    except Exception:
        return False, b"", ""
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
            for img in data.findall(".//imageUrl"):
                u = (img.text or "").strip()
                if u:
                    candidates.append((cl_name, u))
        for img in ce.findall("./imageUrl"):
            u = (img.text or "").strip()
            if u:
                candidates.append(("HPA IF", u))

    chosen = None
    for cl, u in candidates:
        if "_blue_red_green.jpg" in u and cl:
            chosen = (cl, u)
            break
    if not chosen:
        for cl, u in candidates:
            if "_selected.jpg" in u or "if_selected.jpg" in u:
                chosen = (cl, u)
                break
    if not chosen and candidates:
        chosen = candidates[0]

    if not chosen:
        return False, b"", ""
    cl, url = chosen
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw_img = resp.read()
        return True, _compress_jpeg(raw_img), cl or "HPA IF"
    except Exception:
        return False, b"", ""


def main() -> None:
    df = pd.read_parquet(RES / "master_triangulation.parquet")
    targets = df[
        df["triangulation_class"].isin(
            ["OpenCell_only_outlier", "HPA_only_outlier", "grassp_only_outlier", "3way_disagreement"]
        )
    ].copy()
    print(f"Fetching thumbnails for {len(targets)} strict discordant proteins...")

    # Pre-seed cell line labels from previous cache if available
    prev_cl = {}
    prev_path = PROC / "example_thumbnails.json"
    if prev_path.exists():
        for rec in json.loads(prev_path.read_text()):
            prev_cl[rec["uniprot_id"]] = rec.get("hpa_img_cell_line", "")

    # Standardize old *_opencell.jpg -> *_oc.jpg by recompressing or renaming
    for old_p in ART_ASSETS.glob("*_opencell.jpg"):
        gene = old_p.name.replace("_opencell.jpg", "")
        new_p = ART_ASSETS / f"{gene}_oc.jpg"
        if not new_p.exists():
            new_p.write_bytes(_compress_jpeg(old_p.read_bytes()))
        old_p.unlink()

    oc_map = fetch_opencell_line_map()
    index: dict[str, dict] = {}
    oc_ok_n = 0
    hpa_ok_n = 0

    for i, d in enumerate(targets.to_dict("records"), 1):
        uid = d["uniprot_id"]
        gene = d["oc_gene"]
        ensg = d["hpa_ensg_id"]

        oc_path = ART_ASSETS / f"{gene}_oc.jpg"
        hpa_path = ART_ASSETS / f"{gene}_hpa.jpg"

        if oc_path.exists() and oc_path.stat().st_size > 100:
            oc_bytes = oc_path.read_bytes()
            oc_ok = True
        else:
            oc_ok, oc_bytes = fetch_oc_thumb(ensg, oc_map)
            if oc_ok:
                oc_path.write_bytes(oc_bytes)

        if hpa_path.exists() and hpa_path.stat().st_size > 100 and uid in prev_cl:
            hpa_bytes = _compress_jpeg(hpa_path.read_bytes())
            hpa_path.write_bytes(hpa_bytes)
            hpa_ok = True
            hpa_cl = prev_cl[uid]
        elif hpa_path.exists() and hpa_path.stat().st_size > 100:
            hpa_bytes = hpa_path.read_bytes()
            hpa_ok = True
            hpa_cl = "HPA IF"
        else:
            hpa_ok, hpa_bytes, hpa_cl = fetch_hpa_thumb(ensg)
            if hpa_ok:
                hpa_path.write_bytes(hpa_bytes)

        if oc_ok:
            oc_ok_n += 1
        if hpa_ok:
            hpa_ok_n += 1

        index[uid] = {
            "gene": gene,
            "oc_ok": oc_ok,
            "hpa_ok": hpa_ok,
            "oc_file": f"report_assets/{gene}_oc.jpg" if oc_ok else "",
            "hpa_file": f"report_assets/{gene}_hpa.jpg" if hpa_ok else "",
            "oc_b64": base64.b64encode(oc_bytes).decode("ascii") if oc_ok else "",
            "hpa_b64": base64.b64encode(hpa_bytes).decode("ascii") if hpa_ok else "",
            "hpa_img_cell_line": hpa_cl,
        }
        if i % 20 == 0 or i == len(targets):
            print(f"Progress {i}/{len(targets)}: oc_ok={oc_ok_n}, hpa_ok={hpa_ok_n}", flush=True)

    (PROC / "all_outlier_thumbs.json").write_text(json.dumps(index))
    total_kb = sum(p.stat().st_size for p in ART_ASSETS.glob("*.jpg")) / 1024
    print(f"Done! oc_ok={oc_ok_n}/{len(targets)}, hpa_ok={hpa_ok_n}/{len(targets)}, total JPEG disk={total_kb:.1f} KB")


if __name__ == "__main__":
    main()
