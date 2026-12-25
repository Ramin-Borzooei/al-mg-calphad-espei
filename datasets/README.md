# Al-Mg ESPEI Starter Datasets

These JSON files are **open-schema starter templates** designed to show the exact data format expected by `espei` and validated by `src/validate_datasets.py`.

> **Important Scientific Notice:** All numerical values in `*_template.json` are approximate **illustrative placeholders** reflecting the qualitative topology of the Al–Mg binary system. They are **not** digitized experimental measurements, DFT results, or fitted outputs from an executed MCMC run. Before publishing a real thermodynamic assessment, replace or expand these templates with peer-reviewed literature data and cite every source in the `"reference"` field.

## Directory Layout

- `thermochemical/liquid_hm_mix_template.json`: Non-equilibrium mixing enthalpy (`HM_MIX`) schema for `LIQUID` at 1073.15 K (in J/mol-atom).
- `thermochemical/intermetallic_hm_form_template.json`: Endmember formation enthalpy (`HM_FORM`) schema for `AL12MG17` at 298.15 K (in J/mol-atom).
- `phase_equilibria/zpf_al_mg_template.json`: Zero-Phase Fraction (`ZPF`) phase boundary tie-line schema connecting `LIQUID`, `FCC_A1`, `HCP_A3`, `AL12MG17`, and `AL3MG2`.

## Recommended Open Literature Sources for Expansion

1. **Dinsdale, A. T. (1991)** — *SGTE data for pure elements*, **Calphad**, 15(4), 317–425. (Standard unary reference functions `SGTE91`.)
2. **Murray, J. L. (1982)** — *The Al–Mg (Aluminum–Magnesium) system*, **Bulletin of Alloy Phase Diagrams**, 3(1), 60–74. (Classic critical evaluation of experimental phase boundaries.)
3. **Zhong, Y., Yang, M., & Liu, Z.-K. (2005)** — *Contribution of first-principles energetics to Al–Mg thermodynamic modeling*, **Calphad**, 29(4), 303–311. (Combined DFT + CALPHAD modeling of Al–Mg including β-Al₃Mg₂ and γ-Al₁₂Mg₁₇.)
4. **Open DFT Repositories** — Materials Project / OQMD formation enthalpies for `AL3MG2` and `AL12MG17` endmembers (ensure consistent reference states and unit conversion to J/mol-atom).

## Adding a New Dataset File

1. Copy an existing template JSON matching your property (`HM_MIX`, `HM_FORM`, or `ZPF`).
2. Verify all phase names match `configs/phases.json` exactly.
3. Ensure temperatures are in **Kelvin (K)**, pressures in **Pascals (Pa)**, and enthalpies in **J/mol-atom**.
4. Run `python src/validate_datasets.py` to catch schema or unit errors before running ESPEI.
