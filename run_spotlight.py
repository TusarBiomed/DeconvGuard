
# Wrapper for SPOTlight (NNLS-based deconvolution).

from __future__ import annotations

import time
from typing import Any, Dict

import anndata as ad
import numpy as np
import pandas as pd

from .base import DeconvolutionMethod


class SPOTlightMethod(DeconvolutionMethod):
    name = "spotlight"

    def __init__(self, config: Dict[str, Any] | None = None):

        super().__init__(config)
        
        self.nmf_k = self.config.get("nmf_k", 10)
        self.min_prop = self.config.get("min_prop", 0.05)

    def run(
        self,
        spatial: ad.AnnData,
        reference: ad.AnnData,
        cell_type_key: str = "cell_type",
    ) -> pd.DataFrame:
        from spotlight import spotlight_deconvolution

        t0 = time.time()

        # SPOTlight works on raw counts, caller must ensure .X is counts.
        result = spotlight_deconvolution(
            sc_data=reference,
            sc_celltype=reference.obs[cell_type_key].values,
            X=spatial.X,
            nmf_k=self.nmf_k,
        )

        # `result` is a dict with 'mat' (spots × cell types) and 'res_ss'.
        mat = result["mat"]
        
        df = pd.DataFrame(
            mat,
            index=spatial.obs_names,
            columns=result["cell_types"],
        )
        
        df = df.clip(lower=0)
        row_sums = df.sum(axis=1).replace(0, 1)
        
        df = df.div(row_sums, axis=0)
        df.attrs["runtime_sec"] = time.time() - t0
        
        return self._validate_output(df, spatial)
    