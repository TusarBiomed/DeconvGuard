
"""
Abstract base class for deconvolution method wrappers.

Every method wrapper must implement `run` and return a DataFrame with:
    index = spot names (matching spatial.obs_names)
    columns = cell-type names
    values = proportions (rows should sum to ~1)
"""
from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Any, Dict

import anndata as ad
import pandas as pd


class DeconvolutionMethod(ABC):
    # Uniform interface for all deconvolution methods.
    name: str = "base"

    def __init__(self, config: Dict[str, Any] | None = None):
        self.config = config or {}

    @abstractmethod
    def run(
        self,
        spatial: ad.AnnData,
        reference: ad.AnnData,
        cell_type_key: str = "cell_type",
    ) -> pd.DataFrame:
        # Run deconvolution and return a spot × cell-type DataFrame.
        raise NotImplementedError

    @staticmethod
    def _validate_output(df: pd.DataFrame, spatial: ad.AnnData) -> pd.DataFrame:
        
        if not df.index.equals(spatial.obs_names): # Enforce the output contract before returning.
            raise ValueError(
                f"{type(df).__name__}: index does not match spatial.obs_names"
            )
        
        row_sums = df.sum(axis=1)

        if not ((row_sums > 0.9) & (row_sums < 1.1)).all():
            # Warn rather than raise. Some methods return raw counts
            import warnings

            warnings.warn("Predicted proportions do not sum to ~1 per spot.")
        return df
