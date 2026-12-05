# Multivariate Recursive Bayesian Fault Detection & Wave-Adaptive Dispatch for Deep-Sea Subsea RO Pods

**Author:** Efe Özata — B.Sc. Candidate in Electrical & Electronics Engineering, Yaşar University (İzmir, Turkey)  
**Contact:** `23070005041@stu.yasar.edu.tr`

## Overview
Deep-sea Subsea Reverse Osmosis (Subsea RO) pods moored at 400–600 m harness natural hydrostatic pressure (40.3–60.4 bar) to cut specific energy consumption by 30–50% and eliminate pre-treatment chemicals. However, semidiurnal slack-tide bottom-current stalls (1–6 h) can trap rejected brine around the intake, dropping permeate flow by 11.8–23.1% and closely mimicking permanent membrane fouling on univariate flow alarms (73.59% FPR, risking $497.4k–$864.6k per unnecessary IMR vessel + WROV mobilization).

This repository implements an **Exact AR(1) 3D Multivariate Recursive Bayesian Fault Detection** framework coupled with **Weibull lifecycle aging priors** and **Rayleigh significant wave height Waiting-on-Weather (WoW) dispatch optimization**—requiring **zero external MATLAB toolboxes**.

## Key Results (50,000-Scenario Multi-Basin Monte Carlo)
| Offshore Deployment Basin | Wave Scale $\sigma_w$ (m) | $P(H_s > 2\text{ m})$ | $E[\text{WoW}]$ | $E[C_{\text{FP}}]$ | $\tau^*_{\text{th}}$ | Static 10% Cost | Proposed Bayes Min | Opt. FPR | Cost Savings |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Southern California (Santa Monica)** | 0.862 | 6.8% | 0.22 d | $497.4k | 45.2% | $347.7k | **$1.51k** | 0.07% | **99.56%** |
| **SE Aegean Sea (Primary Basin)** | 1.069 | 17.4% | 0.63 d | $530.1k | 46.8% | $369.9k | **$1.53k** | 0.07% | **99.59%** |
| **Northern North Sea (Norway)** | 2.035 | 61.7% | 4.81 d | $864.6k | 58.9% | $596.1k | **$1.76k** | 0.05% | **99.71%** |

* **Diagnostic ROC-AUC:** `0.5224` (Univariate Flow) → `0.9592` (1-h 3D Bayes) → **`0.9994`** (6-h Exact AR(1) Recursive 3D Bayes)
* **Temporal Persistence Stress Test:** Ignoring hourly autocorrelation with a naive i.i.d. Bayes filter inflates expected avoidable cost **1.87×** at $\phi = 0.50$ and **6.29×** ($19.25k vs. $3.06k) at $\phi = 0.85$.
* **Online Complexity:** $O(T_{\text{obs}} d^2)$ (<10 μs per pod on standard SCADA hardware).

## Repository Contents
* `Efe_Ozata_Subsea_RO_Technical_Paper_Portfolio.pdf` — Complete 27-page IEEE-style technical paper (Theorems 1–3, Algorithms 1–2, 35 references).
* `subsea_ro_bayesian_sim_final.m` — Primary 50,000-run multi-basin Monte Carlo simulator (`rng(42)`), reproducing Figs. 1–4 and Table VIII.
* `subsea_ro_sensitivity_ext.m` — Companion verification script (`rng(123)`) for Weibull proxy sensitivity, 3D Mahalanobis covariance check, AR(1) vs. naive i.i.d. stress test, and observation window trade-off.

## How to Run
Open MATLAB (R2020b or newer; no toolboxes required) in the repository directory and run:

    subsea_ro_bayesian_sim_final
    subsea_ro_sensitivity_ext

## Data Provenance & Transparency
Because continuous commercial seabed RO operation commenced in mid-2026, multi-year empirical seabed failure logs and proprietary pod covariance matrices are not publicly disclosed. All simulation parameters are grounded strictly in public commercial datasheets (DuPont FilmTec SW30HRLE-400, Sea-Bird SBE 37-SM, Emerson Rosemount 3251, Omni Subsea), offshore logistics/reliability standards (NREL, DNV, OREDA/BSEE), and peer-reviewed oceanographic benchmarks, with robustness validated across wide sensitivity sweeps.
