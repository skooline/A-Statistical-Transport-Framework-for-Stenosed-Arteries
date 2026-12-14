# Geometry-Induced Deviations from Sigmoidal Pharmacodynamics: A Statistical Transport Framework for Stenosed Arteries

**Author:** Chewin Pinmook  
**Date:** December 2026  
**Status:** Research Manuscript / Synthetic Numerical Benchmark  

---

## Overview

Traditional one-dimensional arterial models often couple hemodynamics with drug action by prescribing a fixed sigmoidal (logistic) decrease in plaque-associated resistance over time. While mathematically convenient, such closures decouple pharmacodynamic timing and response shape from the underlying vascular geometry and molecular transport physics.

This repository accompanies the research manuscript *"Geometry-Induced Deviations from Sigmoidal Pharmacodynamics: A Statistical Transport Framework for Stenosed Arteries"*. The work formulates a bottom-up statistical transport alternative that retains exponential arterial tapering while introducing spatially resolved stenosis, conservative hemodynamics, and species-dependent advection–diffusion–reaction kinetics.

### Key Contributions
* **Conservative Hemodynamics & Stenosis Geometry:** Incorporates both arterial tapering ($e^{-\beta x}$) and localized stenosis $\chi(x)$ within a conservative mass and momentum balance, exposing the area-gradient term in the linearized continuity equation.
* **Statistical-Mechanical Transport Closure:** Derives conditional Maxwellian velocity distributions via constrained entropy maximization and reduces the overdamped dynamics to a 1D Fick–Jacobs-type axial transport equation featuring an **entropic drift** term $D_i (\log A)'$.
* **Arrival–Reaction Response:** Models therapeutic onset via the first-passage time distribution $g_i(t)$ coupled with a stochastic reaction delay $Y_i \sim \text{Exp}(\kappa_i)$, rather than imposing a fixed logistic function.
* **Analytical Diagnostics:** Establishes probability conservation bounds, exact mean transit time expressions, a non-logistic onset obstruction criterion, and a geometry sensitivity equation.
* **Finite-Volume Benchmark:** Provides an independently reproducible numerical experiment demonstrating how varying stenosis severity alters both transit timing and residual deviations from fitted logistic curves.

---

## Mathematical & Numerical Framework

1. **Spatial Stenosis Profile (Synthetic Benchmark):**
   $$A_s(x) = e^{-0.4x}\left[1 - s\,e^{-(x-0.55)^2/(2\cdot 0.13^2)}\right], \quad s \in \{0, 0.3, 0.6, 0.8\}$$
2. **Effective Axial Drift:**
   $$b_i = u + D_i (\log A)' - M_i U_i'$$
3. **Discretization & Integration:**
   * Exponentially fitted (Scharfetter–Gummel) finite-volume spatial scheme across $N$ uniform cells ($N \in \{100, 200, 400\}$).
   * Stiff ODE integration using `scipy.integrate.solve_ivp` (`BDF` method, `rtol=2e-9`, `atol=1e-11`).
   * Bounded nonlinear least squares (log-steepness parametrization) to evaluate residuals against separately fitted logistic curves.

---

## Key Synthetic Benchmark Results ($N = 400$)

As maximum area stenosis $s$ increases from $0\%$ to $80\%$ under fixed pressure drop and transport parameters ($L=1$, $D=0.1$, $U=0$, $\kappa=4$):

| Stenosis Severity ($s$) | Flow Rate ($Q_s$) | Mean Transit Time ($\mathbb{E}\tau$) | Response Median | Geometry Discrepancy ($\mathcal{G}$) | Fitted Logistic RMS Residual |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **0.0 (0%)** | 1.0000 | 0.776641 | 0.958519 | 0.000000 | 0.014561 |
| **0.3 (30%)** | 0.7735 | 0.886687 | 1.056462 | 0.030740 | 0.015970 |
| **0.6 (60%)** | 0.4736 | 1.222519 | 1.333206 | 0.108701 | 0.022362 |
| **0.8 (80%)** | 0.2228 | 2.139616 | 2.011704 | 0.250098 | 0.040984 |

*Note: All reported results are synthetic and derived from dimensionless effective parameters to test geometric sensitivity.*

---

## Repository Structure

```text
├── manuscript/
│   └── Geometry_Induced_Deviations.pdf    # Full research manuscript
├── src/
│   └── benchmark_simulation.py            # Python script reproducing FVM & logistic fits
├── data/
│   └── simulation_results.csv             # Grid convergence and fitted parameter outputs
└── README.md
```

---

## Requirements & Reproduction

### Dependencies
* Python 3.9+
* `numpy`
* `scipy`
* `matplotlib`

### Installation
```bash
git clone https://github.com/<your-username>/<your-repo-name>.git
cd <your-repo-name>
pip install numpy scipy matplotlib
```

### Running the Benchmark
```bash
python src/benchmark_simulation.py
```
Running the script generates:
1. Grid convergence verification tables ($N = 100, 200, 400$) against analytical quadrature solutions.
2. Cumulative arrival–reaction response curves $q_s(t)$ across stenosis severities.
3. Residual profiles comparing $q_s(t)$ against separately fitted logistic curves.

---

## Scope & Limitations

* **Synthetic Study:** No clinical, human-subject, or animal data were used. Parameters are dimensionless effective values rather than measured physiological constants.
* **1D Reduction Assumptions:** Assumes rapid transverse mixing and smoothly varying cross-sections. Severe stenoses involving 3D flow separation, vortex shedding, or recirculation require validation against 3D advection–diffusion and FSI models.
* **Pharmacokinetic Simplifications:** Reversible binding, saturable kinetics, systemic recirculation, and hepatic first-pass metabolism are omitted in the baseline benchmark.

---

## Reference & Context

This framework extends and critically examines the phenomenological logistic plaque-resistance model presented in:
* N. Pochai, *"Mathematical Modeling of One-Dimensional Hemodynamics in Geometrically Tapered Arteries: A Computational Framework for Evaluating Time-Dependent Plaque Resistance Dissipations"*, Mathematics **14** (2026), 4238. DOI: [10.3390/math14224238](https://doi.org/10.3390/math14224238)

---

## Citation

If you use this theoretical framework or benchmark code in your research, please cite:

```bibtex
@unpublished{pinmook2026geometry,
  author = {Pinmook, Chewin},
  title  = {Geometry-Induced Deviations from Sigmoidal Pharmacodynamics: A Statistical Transport Framework for Stenosed Arteries},
  year   = {2026},
  month  = {December},
  note   = {Research manuscript}
}
```