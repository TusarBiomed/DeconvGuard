<div align="center">

# DeconvGuard

**A reproducible benchmarking framework for the robustness of cell-type deconvolution under reference uncertainty**

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![Snakemake](https://img.shields.io/badge/snakemake-7.0%2B-green.svg)](https://snakemake.readthedocs.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Status: MVP](https://img.shields.io/badge/status-MVP-orange.svg)]()

</div>

---

## Table of Contents

- [Overview](#overview)
- [Research Question](#research-question)
- [Objectives](#objectives)
- [Why This Matters](#why-this-matters)
- [Methodology](#methodology)
  - [Study Design](#study-design)
  - [Data](#data)
  - [Reference Perturbation Framework](#reference-perturbation-framework)
  - [Deconvolution Methods](#deconvolution-methods)
  - [Evaluation Metrics](#evaluation-metrics)
  - [Experimental Matrix](#experimental-matrix)
  - [Statistical Analysis](#statistical-analysis)
- [Repository Structure](#repository-structure)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Python Modules](#python-modules)
- [Output Format](#output-format)
- [Known Limitations](#known-limitations)
- [Roadmap](#roadmap)
- [Citation](#citation)
- [License](#license)
- [Contact](#contact)

---

## Overview

Spatial transcriptomics (ST) technologies such as 10x Visium, Slide-seq, and MERFISH measure gene expression across tissue coordinates, but most platforms do not resolve individual cells. **Cell-type deconvolution** — estimating the proportion of each cell type in a multi-cell spot — has therefore become a standard analytical step. A large and growing ecosystem of deconvolution methods exists, and each new method is typically benchmarked on a small number of datasets with a **complete, well-matched single-cell reference**.

In practice, references are rarely ideal. Rare cell types are missing. Reference tissue may differ from the spatial tissue. Batch effects between reference and spatial data are common. When these conditions occur, deconvolution performance can degrade — and, more importantly, **method rankings can change**.

**DeconvGuard** is a benchmarking framework designed to quantify exactly this: how reliable are existing deconvolution methods when the reference is imperfect? The current release is an **MVP** that evaluates three widely used methods under controlled reference-perturbation scenarios on DLPFC Visium data.

---

## Research Question

> **How reliable are existing spatial transcriptomics deconvolution methods when confronted with reference uncertainty?**

The MVP operationalizes this question through a single, testable sub-question:

> **How does the removal of cell types from the single-cell reference affect deconvolution accuracy, method ranking stability, and computational cost?**

---

## Objectives

### Primary objective

Quantify the robustness of cell-type deconvolution methods under systematically controlled reference perturbation.

### Secondary objectives

1. **Accuracy degradation** — measure how prediction accuracy (JSD) changes as an increasing fraction of cell types is removed from the reference.
2. **Ranking stability** — determine whether the relative ordering of methods is preserved under perturbation, or whether the "best method" depends on reference completeness.
3. **Cost–robustness trade-off** — characterize the relationship between computational cost and robustness across methods.
4. **Reproducibility** — deliver a fully reproducible pipeline (Snakemake + Python) so that all results can be regenerated from raw data with a single command.

### Long-term objectives (beyond MVP)

Extend the framework to spatial domain identification, spatially variable gene detection, and spatial statistics, and aggregate all dimensions into a composite **robustness score**.

---

## Why This Matters

- **Method selection.** Practitioners choose deconvolution methods based on published benchmarks. If rankings are fragile under reference perturbation, those choices may be unreliable.
- **Reference construction.** Understanding which reference failures matter most informs how single-cell references should be built and validated.
- **Benchmarking standards.** The field lacks a standard for evaluating robustness. DeconvGuard proposes a concrete, reproducible protocol.
- **Failure-mode documentation.** Explicit characterization of when methods fail is more useful than a single aggregate ranking.

---

## Methodology

### Study Design

DeconvGuard uses a **perturbation-based design** rather than a generative simulator. This choice is deliberate:

- **Realistic.** Removing cell types from a real reference preserves the complex gene-expression structure that a synthetic simulator would have to approximate.
- **Controllable.** The perturbation fraction is the only experimental variable, which makes causal interpretation straightforward.
- **Reproducible.** The same perturbation is applied to all methods, so differences in performance are attributable to the methods themselves.

The design mirrors the most commonly reported real-world failure mode: **cell-type mismatch between reference and spatial data**.


### Data

| Item | MVP choice | Rationale |
|---|---|---|
| **Spatial data** | DLPFC Visium, sample 151673 | Public, widely benchmarked, moderate size |
| **Reference** | Matched scRNA-seq from the same tissue | Standard setup for deconvolution benchmarks |
| **Ground truth** | Pseudo-ground-truth from cell2location baseline | Acknowledged limitation; replaced in v0.2 |

**On ground truth.** Visium does not provide true cell-type proportions. In the MVP, the baseline prediction of the top-performing method (cell2location at 0% missing) serves as **pseudo-ground-truth**. This introduces circularity that is explicitly documented and will be removed in v0.2 by switching to seqFISH+ or MERFISH data where single-cell resolution provides true composition. The MVP's purpose is to validate the framework, not to produce definitive method rankings.

### Reference Perturbation Framework

For each scenario, a fraction *f* of cell types is randomly removed from the reference.

