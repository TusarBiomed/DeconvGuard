"""
Reference perturbation for DeconvGuard.

Removes a fraction of cell types from a scRNA-seq reference to simulate
"reference uncertainty". It is the most common real-world failure mode of
spatial deconvolution.
"""
from __future__ import annotations

from typing import List, Tuple

import anndata as ad
import numpy as np


"""
Remove a fraction of cell types from the reference.

Parameters are:

adata_ref: AnnData
    Single-cell reference with obs[cell_type_key].
missing_fraction: float
    Fraction of cell types to remove, in [0, 1).
    If 0.0, the reference is returned unchanged.
seed: int
    RNG seed for reproducibility.
cell_type_key: str
    Column in adata_ref.obs holding the cell-type label.

Returns:
perturbed: AnnData
    Reference with removed cell types.
removed: list of str
    The cell types that were removed.
"""

def perturb_reference(
    adata_ref: ad.AnnData,
    missing_fraction: float,
    seed: int = 42,
    cell_type_key: str = "cell_type",
) -> Tuple[ad.AnnData, List[str]]:

    if not 0.0 <= missing_fraction < 1.0:
        raise ValueError("missing_fraction must be in [0, 1)")

    cell_types = adata_ref.obs[cell_type_key].unique().tolist()

    if missing_fraction == 0.0:
        return adata_ref.copy(), []

    n_remove = int(len(cell_types) * missing_fraction)
    if n_remove == 0:
        return adata_ref.copy(), []

    rng = np.random.default_rng(seed)
    removed = rng.choice(cell_types, size=n_remove, replace=False).tolist()

    mask = ~adata_ref.obs[cell_type_key].isin(removed)
    perturbed = adata_ref[mask].copy()
    perturbed.uns["removed_cell_types"] = removed

    return perturbed, removed

