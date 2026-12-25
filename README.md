# Al–Mg CALPHAD Assessment & Bayesian UQ (ESPEI + pycalphad)

A reproducible, open-source computational thermodynamics workflow for building, calibrating, and quantifying parameter uncertainty in a binary **Al–Mg** CALPHAD database (`.tdb`) using **ESPEI**, **pycalphad**, and affine-invariant MCMC (**emcee**).

> **Scope & Design Philosophy:** Built to demonstrate auditable CALPHAD database engineering — combining DFT/SQS formation and mixing energetics, experimental calorimetry, liquid chemical activity, and zero-phase-fraction (ZPF) tie-lines with explicit temperature-dependent excess entropy terms ($a_0 + b_0 T$) and posterior uncertainty propagation.

---

## Key Results

### 1. Al–Mg Binary Phase Diagram with Bayesian Uncertainty Quantification

![Al-Mg Phase Diagram with Bayesian UQ](figures/al_mg_phase_diagram_uq.png)

*Calculated binary Al–Mg phase diagram (MAP estimate from 19-parameter ESPEI MCMC optimization) overlaid with 12 posterior parameter draws (cyan) and 38 experimental ZPF tie-line equilibrium datasets digitized from Murray (1982).*

### 2. Calculated Invariant & Congruent Reactions vs. Literature

| Reaction | Calculated MAP $T$ | Calculated Compositions ($x_{\mathrm{Mg}}$, at.%) | Murray (1982) | Zhong et al. (2005) | $\Delta T$ (MAP − Murray / Zhong) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Al-rich eutectic** ($L = \mathrm{FCC\_A1} + \beta$) | **722.1 K** (448.9 °C) | `L`: 35.03, `FCC`: 17.28, `β`: 40.0 | 723.15 K | 725.1 K | −1.1 K / −3.0 K |
| **Congruent $\beta$** ($L = \mathrm{AL3MG2}$) | **725.0 K** (451.9 °C) | `β`: 40.0 | 724.15 K | 725.7 K | +0.9 K / −0.7 K |
| **Central eutectic** ($L = \beta + \gamma$) | **723.4 K** (450.2 °C) | `β`: 40.0, `L`: 43.10, `γ`: 49.28 | 723.15 K | 725.0 K | +0.3 K / −1.6 K |
| **Congruent $\gamma$** ($L = \mathrm{AL12MG17}$) | **731.8 K** (458.6 °C) | `γ`: 54.0 | 728.15 K | 735.0 K | +3.7 K / −3.2 K |
| **Mg-rich eutectic** ($L = \gamma + \mathrm{HCP\_A3}$) | **710.2 K** (437.1 °C) | `γ`: 61.15, `L`: 70.66, `HCP`: 91.98 | 710.15 K | 712.1 K | +0.1 K / −1.9 K |

All five invariant and congruent temperatures fall within **$\pm 3.7\text{ K}$** of both Murray (1982) and Zhong et al. (2005). Full machine-readable outputs are saved in `output/invariant_reactions.json` and `output/posterior_parameter_summary.csv`.

### 3. Thermochemical & Activity Validation (with 95% Bayesian Credible Intervals)

![Thermochemical and Activity Validation](figures/al_mg_thermochemical_validation.png)

*(a) Liquid mixing enthalpy at 973 K vs. Agarwal & Sommer (1991); (b) FCC\_A1 and HCP\_A3 solid-solution mixing enthalpies at 298 K vs. SQS-DFT from Zhong et al. (2005); (c) 298 K SER enthalpy of formation convex hull vs. DFT endmembers and the $\beta$-phase hull bracket; (d) Liquid Mg activity at 1080 K vs. Juneja et al. (1986).*

### 4. Bayesian MCMC Convergence & Enthalpy–Entropy Correlation

| Walker Convergence (`38 Walkers × 110 Iters`) | Posterior Corner Plot (6 Key Physical Parameters) |
| :---: | :---: |
| ![MCMC Log-Probability Trace](figures/mcmc_lnprob_trace.png) | ![MCMC Corner Plot](figures/mcmc_corner_plot.png) |

Walker median log-probability rises from **−760.6** to a stationary plateau at **−677.6** (MAP = **−670.2** at iteration 84). Discarding the first 50 burn-in iterations yields **2,280 posterior samples** ($38 \times 60$). The corner plot clearly resolves the physical **enthalpy–entropy compensation** between $^0L^{\mathrm{liq}}_H$ and $^0L^{\mathrm{liq}}_S$ as well as for the intermetallic compounds.

---

## Thermodynamic Phase Models (`configs/phases.json`)

Standard SGTE91 unary lattice stabilities (Dinsdale, 1991) are combined with Compound Energy Formalism (CEF) sublattice models aligned with Zhong et al. (2005):

| Phase | Sublattice Model | Site Ratios | Role in Assessment |
| :--- | :--- | :---: | :--- |
| `LIQUID` | `(AL, MG)` | `[1]` | Substitutional liquid ($^0L_H + ^0L_S T$, $^1L_H$) |
| `FCC_A1` | `(AL, MG)(VA)` | `[1, 1]` | Al-rich FCC solid solution (SQS-DFT + ZPF) |
| `HCP_A3` | `(AL, MG)(VA)` | `[1, 0.5]` | Mg-rich HCP solid solution (SQS-DFT + ZPF) |
| `AL12MG17` ($\gamma$) | `(MG)(AL, MG)(AL, MG)` | `[5, 12, 12]` | 3-sublattice $\alpha$-Mn type (29-atom cell; direct DFT mapping) |
| `AL3MG2` ($\beta$) | `(AL)(MG)` | `[3, 2]` | Stoichiometric approximation of the Samson $\beta$ phase |

### Calibrated Key Interaction & Endmember Parameters (MAP vs. Zhong et al., 2005)

| Parameter | This Assessment (MAP, `al_mg_mcmc.tdb`) | Zhong et al. (2005) |
| :--- | :---: | :---: |
| `LIQUID` $^0L_{\mathrm{Al,Mg}}$ ($\mathrm{J/mol}$) | `-9084.9 + 4.82 T` | `-9019.0 + 4.794 T` |
| `AL3MG2` ($\beta$) $\Delta_f G$ ($\mathrm{J/mol\text{-}atom}$) | `-3581.6 + 0.438 T` | `-3508.2 + 0.460 T` |
| `FCC_A1` $^0L_{\mathrm{Al,Mg}}$ ($\mathrm{J/mol}$) | `+1492.3 + 0.97 T` | `+1593.0 + 2.149 T` |
| `HCP_A3` $^0L_{\mathrm{Al,Mg}}$ ($\mathrm{J/mol}$) | `+4740.7 - 1.12 T` | `+4336.0 - 2.863 T` |

---

## Literature Datasets (`datasets/`)

All 7 JSON datasets pass both `espei --check-datasets` and the offline schema/unit/stoichiometry validator (`src/validate_datasets.py`) with zero warnings:

- `datasets/thermochemical/liquid_hm_mix_agarwal_1991.json` — Liquid `HM_MIX` at 973.15 K (Agarwal & Sommer, 1991)
- `datasets/thermochemical/liquid_acr_mg_juneja_1986.json` — Liquid Mg activity `ACR_MG` at 1080 K (Juneja et al., 1986)
- `datasets/thermochemical/fcc_a1_hm_mix_zhong_2005.json` — `FCC_A1` SQS-DFT `HM_MIX` (Zhong et al., 2005)
- `datasets/thermochemical/hcp_a3_hm_mix_zhong_2005.json` — `HCP_A3` SQS-DFT `HM_MIX` (Zhong et al., 2005)
- `datasets/thermochemical/al12mg17_hm_form_zhong_2005.json` — 4 DFT endmembers of 3-sublattice $\gamma$-`AL12MG17` (Zhong et al., 2005)
- `datasets/thermochemical/al3mg2_hm_form_zhong_2005.json` — Constrained `HM_FORM` of $\beta$-`AL3MG2` (Zhong et al., 2005)
- `datasets/phase_equilibria/zpf_al_mg_murray_1982.json` — 38 ZPF equilibrium tie-lines across all phase boundaries (Murray, 1982)

MCMC likelihood weights (`configs/mcmc_optimize.yaml`): `ZPF: 10.0` ($\sigma_{\mathrm{ZPF}} = 100\text{ J/mol}$), `HM: 1.0`, `ACR: 1.0`.

---

## Scientific Limitations & Next Steps

1. **Mg-rich `HCP_A3` solubility:** At the Mg-rich eutectic (710.2 K), maximum Al solubility in `HCP_A3` is predicted as **8.02 at.% Al** ($x_{\mathrm{Mg}} = 91.98\%$) versus the experimental ~11.1–11.6 at.% Al. Introducing a temperature-dependent $^1L^{\mathrm{hcp}}_S T$ term would capture the steeper solvus curvature.
2. **Intermediate $\epsilon$ ($R$, $\mathrm{Al}_{30}\mathrm{Mg}_{23}$) phase:** Intentionally omitted in this 5-phase scope; adding $\epsilon$ (stable ~523–700 K) and a non-stoichiometric $\beta$-$\mathrm{Al}_{140}\mathrm{Mg}_{89}$ sublattice model is a direct extension.
3. **Finite-temperature DFT phonons:** Vibrational entropy terms ($b_0 T$) were learned purely via Bayesian MCMC from ZPF and activity data rather than initialized from quasiharmonic phonon calculations.

---

## Reproducing Locally

Tested with **Python 3.13.0**, **pycalphad 0.12.1**, **espei 0.10.0**, and **emcee 2.2.1**.

```bash
# 1. Setup virtual environment
python -m venv .venv
# Windows PowerShell: .venv\Scripts\activate
# macOS / Linux:      source .venv/bin/activate
pip install -r requirements.txt

# 2. Verify environment, schemas, and 10 offline unit tests
python src/check_env.py
espei --check-datasets datasets
python src/validate_datasets.py
python -m unittest discover -s tests -v

# 3. Stage 1: Generate initial SGTE91 + DFT/calorimetry TDB
python src/run_assessment.py --mode generate

# 4. Stage 2: Run parallel Bayesian MCMC optimization (Dask)
python src/run_assessment.py --mode mcmc

# 5. Stage 3: Generate 600-DPI figures, UQ bands, and invariant tables
python src/plot_assessment.py --tdb output/al_mg_mcmc.tdb

```

---

## References

- Dinsdale, A. T. (1991). *SGTE data for pure elements.* Calphad, 15(4), 317–425.
- Murray, J. L. (1982). *The Al–Mg (Aluminum–Magnesium) system.* Bulletin of Alloy Phase Diagrams, 3(1), 60–74.
- Saunders, N. (1990). *A review and thermodynamic assessment of the Al–Mg and Mg–Li systems.* Calphad, 14(1), 61–70.
- Agarwal, R., & Sommer, F. (1991). *Calorimetric measurements of liquid Al–Mg alloys.* Z. Metallkd., 82, 118–120.
- Juneja, J. M., Abraham, K. P., & Iyengar, G. N. K. (1986). *Thermodynamic properties of liquid Al–Mg alloys.* Scripta Metallurgica, 20(2), 177–180.
- Zhong, Y., Yang, M., & Liu, Z.-K. (2005). *Contribution of first-principles energetics to Al–Mg thermodynamic modeling.* Calphad, 29(4), 303–311. DOI: `10.1016/j.calphad.2005.08.004`.
- Otis, R., & Liu, Z.-K. (2017). *pycalphad: CALPHAD-based computational thermodynamics in Python.* Journal of Open Research Software, 5(1), 1.
- Bocklund, B., Otis, R., Egorov, A., Obaied, A., Roslyakova, I., & Liu, Z.-K. (2019). *ESPEI for efficient thermodynamic database development, modification, and uncertainty quantification.* MRS Communications, 9(2), 618–627.

---

## Author & License

**Ramin Borzouei** — Materials & Metallurgical Engineer | Computational Thermodynamics & Materials Informatics

- **GitHub:** [github.com/Ramin-Borzooei](https://github.com/Ramin-Borzooei)
- **LinkedIn:** [linkedin.com/in/ramin-borzooei](https://www.linkedin.com/in/ramin-borzooei/)
- **Related Repository:** [microstructure-lab-analyzer-demo](https://github.com/Ramin-Borzooei/microstructure-lab-analyzer-demo)

This project is released under the **MIT License** — see the [LICENSE](LICENSE) file for details.

---

## References

- Dinsdale, A. T. (1991). *SGTE data for pure elements.* Calphad, 15(4), 317–425.
- Murray, J. L. (1982). *The Al–Mg (Aluminum–Magnesium) system.* Bulletin of Alloy Phase Diagrams, 3(1), 60–74.
- Saunders, N. (1990). *A review and thermodynamic assessment of the Al–Mg and Mg–Li systems.* Calphad, 14(1), 61–70.
- Agarwal, R., & Sommer, F. (1991). *Calorimetric measurements of liquid Al–Mg alloys.* Z. Metallkd., 82, 118–120.
- Juneja, J. M., Abraham, K. P., & Iyengar, G. N. K. (1986). *Thermodynamic properties of liquid Al–Mg alloys.* Scripta Metallurgica, 20(2), 177–180.
- Zhong, Y., Yang, M., & Liu, Z.-K. (2005). *Contribution of first-principles energetics to Al–Mg thermodynamic modeling.* Calphad, 29(4), 303–311. DOI: `10.1016/j.calphad.2005.08.004`.
- Otis, R., & Liu, Z.-K. (2017). *pycalphad: CALPHAD-based computational thermodynamics in Python.* Journal of Open Research Software, 5(1), 1.
- Bocklund, B., Otis, R., Egorov, A., Obaied, A., Roslyakova, I., & Liu, Z.-K. (2019). *ESPEI for efficient thermodynamic database development, modification, and uncertainty quantification.* MRS Communications, 9(2), 618–627.