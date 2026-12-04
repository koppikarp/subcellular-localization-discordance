"""Extract .obs and .obsm['ind_diff_uniprot_coarse_probabilities'] from a grassp .h5ad and delete raw .h5ad."""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd

ROOT = Path("/Users/pratik/Development/Comparison")
PROC = ROOT / "data" / "processed"


def extract_one(h5ad_path: Path, name: str, delete_raw: bool = True) -> None:
    adata = ad.read_h5ad(h5ad_path, backed="r")
    print(f"=== {name}: shape={adata.shape} ===")
    print("  obs index name:", adata.obs.index.name, "sample:", list(adata.obs.index[:5]))
    print("  obs cols:", list(adata.obs.columns))
    print("  obsm keys:", list(adata.obsm.keys()))

    obs = adata.obs.copy()
    # Convert categorical columns to string so Parquet stays clean and portable
    for col in obs.columns:
        if isinstance(obs[col].dtype, pd.CategoricalDtype):
            obs[col] = obs[col].astype(str)
    obs.index.name = "raw_id"
    obs_out = obs.reset_index()
    obs_out.to_parquet(PROC / f"grassp_{name}_obs.parquet", index=False)
    print(f"  Saved grassp_{name}_obs.parquet: {obs_out.shape}")

    # Extract coarse UniProt probability matrix if available
    if "ind_diff_uniprot_coarse_probabilities" in adata.obsm:
        mat = adata.obsm["ind_diff_uniprot_coarse_probabilities"]
        cats = list(adata.uns.get("ind_diff_uniprot_coarse_categories", []))
        if len(cats) == mat.shape[1]:
            cols = [str(c) for c in cats]
        else:
            cols = [f"cat_{i}" for i in range(mat.shape[1])]
        print(f"  coarse categories ({len(cols)}): {cols}")
        prob_df = pd.DataFrame(mat, columns=cols)
        prob_df.insert(0, "raw_id", obs.index.astype(str))
        prob_df.to_parquet(PROC / f"grassp_{name}_probs.parquet", index=False)
        print(f"  Saved grassp_{name}_probs.parquet: {prob_df.shape}")
    elif "comp_diff_panhuman_probabilities" in adata.obsm:
        mat = adata.obsm["comp_diff_panhuman_probabilities"]
        cats = list(adata.uns.get("comp_diff_panhuman_categories", []))
        cols = [str(c) for c in cats] if len(cats) == mat.shape[1] else [f"cat_{i}" for i in range(mat.shape[1])]
        print(f"  comp_diff_panhuman categories ({len(cols)}): {cols}")
        prob_df = pd.DataFrame(mat, columns=cols)
        prob_df.insert(0, "raw_id", obs.index.astype(str))
        prob_df.to_parquet(PROC / f"grassp_{name}_probs.parquet", index=False)
        print(f"  Saved grassp_{name}_probs.parquet: {prob_df.shape}")
    else:
        print("  WARNING: no coarse probability matrix found in .obsm!")

    adata.file.close()
    if delete_raw:
        h5ad_path.unlink()
        print(f"  Deleted raw {h5ad_path}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--path", required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--keep", action="store_true")
    args = p.parse_args()
    extract_one(Path(args.path), args.name, delete_raw=not args.keep)
