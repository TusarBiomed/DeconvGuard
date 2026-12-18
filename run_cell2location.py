
"""
Wrapper for cell2location.

cell2location fits a hierarchical Bayesian model. The MVP uses a
lightweight configuration: 3,000 epochs on CPU is sufficient for a
sanity check. Production runs should use a GPU.
"""
from __future__ import annotations

import time
from typing import Any, Dict

import anndata as ad
import numpy as np
import pandas as pd

from .base import DeconvolutionMethod


class Cell2LocationMethod(DeconvolutionMethod):
    name = "cell2location"

    def __init__(self, config: Dict[str, Any] | None = None):
        super().__init__(config)
        self.n_cells_per_location = self.config.get("n_cells_per_location", 30)
        self.detection_alpha = self.config.get("detection_alpha", 20)
        self.max_epochs = self.config.get("max_epochs", 3000)

    def run(
        self,
        spatial: ad.AnnData,
        reference: ad.AnnData,
        cell_type_key: str = "cell_type",
    ) -> pd.DataFrame:
        import cell2location
        import scvi

        t0 = time.time()

        # cell2location expects the reference to hold raw counts in .X
        # and the spatial object to hold counts + obsm['spatial'].
        # Pre-processing (QC, normalisation) is the caller's responsibility.

        # Step 1: reference signature 
        cell2location.models.RegressionModel.setup_anndata(
            reference, labels_key=cell_type_key
        )

        reg_model = cell2location.models.RegressionModel(reference)
        reg_model.train(max_epochs=self.max_epochs, batch_size=2500)
        
        reference = reg_model.export_posterior(
            reference,
            sample_kwargs={"num_samples": 1000, "batch_size": 2500},
        )
        
        inf_aver = reference.varm["means_per_cluster_mu_fg"].copy()
        inf_aver.columns = reference.uns["mod"]["factor_names"]

        # Step 2: spatial model
        cell2location.models.Cell2location.setup_anndata(spatial)
        
        sp_model = cell2location.models.Cell2location(
            spatial,
            cell_state_df=inf_aver,
            N_cells_per_location=self.n_cells_per_location,
            detection_alpha=self.detection_alpha,
        )
        
        sp_model.train(max_epochs=self.max_epochs, batch_size=None)
        
        spatial = sp_model.export_posterior(
            spatial,
            sample_kwargs={"num_samples": 1000, "batch_size": None},
        )

        # Mean abundance per spot, normalised to proportions
        abundance = spatial.obsm["q05_cell_abundance_w_sf"]
        abundance = abundance.clip(lower=0)
        
        proportions = abundance.div(abundance.sum(axis=1), axis=0)

        df = pd.DataFrame(
            proportions.values,
            index=spatial.obs_names,
            columns=proportions.columns,
        )
        
        df.attrs["runtime_sec"] = time.time() - t0
        
        return self._validate_output(df, spatial)
    
    