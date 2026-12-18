
# Wrapper for RCTD via the rctd-py package (JAX-based reimplementation).

from __future__ import annotations

import time
from typing import Any, Dict

import anndata as ad
import numpy as np
import pandas as pd
import rctd

from .base import DeconvolutionMethod


class RCTDMethod(DeconvolutionMethod):
    name = "rctd"

    def __init__(self, config: Dict[str, Any] | None = None):
        super().__init__(config)

        self.mode = self.config.get("mode", "doublet")  # "full", "doublet", "multi"
        self.max_cores = self.config.get("max_cores", 4)

    def run(
        self,
        spatial: ad.AnnData,
        reference: ad.AnnData,
        cell_type_key: str = "cell_type",
    ) -> pd.DataFrame:

        t0 = time.time()

        # rctd-py expects:
        # reference.X : counts (cells × genes)
        # reference.obs[cell_type_key]
        # spatial.X   : counts (spots × genes)
        # spatial.obsm['spatial'] for optional spatial priors

        rctd.Reference(reference, cell_type_key)
        
        result = rctd.RCTD(
            spatial,
            reference,
            mode=self.mode,
            max_cores=self.max_cores,
        )
        
        result.run()

        # Extract proportions: result.weights is (n_spots, n_cell_types)
        weights = result.weights
        
        df = pd.DataFrame(
            weights,
            index=spatial.obs_names,
            columns=result.cell_types,
        )
        
        df.attrs["runtime_sec"] = time.time() - t0
        
        return self._validate_output(df, spatial)
    