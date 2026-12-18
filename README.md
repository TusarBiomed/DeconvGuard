<div align="center">

# DeconvGuard

**A reproducible benchmarking framework for the robustness of cell-type deconvolution under reference uncertainty**

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![Snakemake](https://img.shields.io/badge/snakemake-7.0%2B-green.svg)](https://snakemake.readthedocs.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Status: MVP](https://img.shields.io/badge/status-MVP-orange.svg)]()

</div>

---

## Overview

Spatial transcriptomics deconvolution methods are routinely benchmarked on datasets where the single-cell reference is assumed to be complete and well-matched. In practice, references are often incomplete: rare cell types are missing, tissue composition differs, or the reference was generated from a different biological condition.

**DeconvGuard** asks a single, focused question:

> *How reliable are existing deconvolution methods when the reference is imperfect?*

The current release is an **MVP** that evaluates three deconvolution methods under controlled reference-perturbation scenarios on DLPFC Visium data.

---

## MVP Scope

| Dimension | MVP choice |
|---|---|
| **Methods** | `cell2location`, `RCTD`, `SPOTlight` |
| **Perturbation** | Missing 0%, 10%, 30%, 50% of cell types |
| **Metrics** | JSD (accuracy), Spearman rank stability, runtime |
| **Data** | DLPFC Visium (sample 151673) |
| **Replicates** | 3 random seeds per scenario |
| **Total runs** | 3 methods × 4 scenarios × 3 seeds = 36 |

---

## LICENSE

- MIT License

