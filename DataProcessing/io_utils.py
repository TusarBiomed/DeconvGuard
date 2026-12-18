

"""
Shared I/O utilities for DeconvGuard.

Purpose
----------------
- Load and validate AnnData objects (spatial + reference).
- Save deconvolution results in a consistent table format.
- Resolve paths from the project config.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict

import anndata as ad
import pandas as pd
import yaml


# Load the YAML configuration file.
def load_config(path: str | Path) -> Dict:
    
    with open(path, "r") as f:
        return yaml.safe_load(f)


# Turn relative config paths into absolute Path objects.
def resolve_paths(config: Dict) -> Dict[str, Path]:
    paths = {
        "raw_dir": Path(config["data"]["raw_dir"]),
        "processed_dir": Path(config["data"]["processed_dir"]),
        "output_dir": Path(config["mvp"]["output_dir"]),
    }
    for p in paths.values():
        p.mkdir(parents=True, exist_ok=True)
    return paths


def load_spatial(path: str | Path) -> ad.AnnData:
    """
    Load the spatial AnnData object and validate required fields.

    Required:
    - obsm['spatial']: 2D coordinates of spots
    - obs_names: unique spot identifiers
    """
    adata = ad.read_h5ad(path)
    if "spatial" not in adata.obsm:
        raise ValueError(f"{path}: missing obsm['spatial']")
    if not adata.obs_names.is_unique:
        raise ValueError(f"{path}: spot names are not unique")
    return adata


  
#  Load the scRNA-seq reference and validate the cell-type column.
def load_reference(path: str | Path, cell_type_key: str = "cell_type") -> ad.AnnData:
    
    adata = ad.read_h5ad(path)
    if cell_type_key not in adata.obs.columns:
        raise ValueError(f"{path}: missing obs['{cell_type_key}']")
    return adata


def save_proportions(
    df: pd.DataFrame, method: str, scenario: str, seed: int, out_dir: Path
) -> Path:
    """Save one method's predicted proportions to CSV."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fname = out_dir / f"{method}_{scenario}_seed{seed}.csv"
    df.to_csv(fname)
    return fname
