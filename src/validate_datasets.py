"""Offline validator for ESPEI JSON datasets and phase model definitions.

Runs strictly with the Python standard library (no espei/pycalphad required),
so you can catch structural, unit, mole-fraction, and phase-consistency errors
before launching an expensive parameter generation or MCMC optimization run.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

SUPPORTED_OUTPUTS: Set[str] = {
    "HM_MIX",
    "HM_FORM",
    "HM",
    "SM_MIX",
    "SM_FORM",
    "SM",
    "CPM_MIX",
    "CPM_FORM",
    "CPM",
    "ZPF",
    "ACR", "ACR_AL", "ACR_MG",
}

DEFAULT_PHASES_PATH = Path("configs/phases.json")
DEFAULT_DATASETS_DIR = Path("datasets")


def load_json(path: Path) -> Dict[str, Any]:
    """Load and parse a JSON file as a dictionary."""
    with path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)
    if not isinstance(data, dict):
        raise ValueError(f"{path}: Root JSON object must be a dictionary.")
    return data


def _as_list(val: Any) -> List[Any]:
    return val if isinstance(val, list) else [val]


def validate_phase_models(phase_models: Dict[str, Any]) -> List[str]:
    """Validate configs/phases.json structure and sublattice consistency."""
    errors: List[str] = []
    if "components" not in phase_models or not isinstance(phase_models["components"], list):
        errors.append("phases.json: Missing or invalid 'components' list.")
        return errors
    components = set(phase_models["components"])

    phases = phase_models.get("phases")
    if not isinstance(phases, dict) or not phases:
        errors.append("phases.json: Missing or empty 'phases' mapping.")
        return errors

    for phase_name, model in phases.items():
        if not isinstance(model, dict):
            errors.append(f"phases.json [{phase_name}]: Model must be a dict.")
            continue
        subl = model.get("sublattice_model")
        ratios = model.get("sublattice_site_ratios")
        if not isinstance(subl, list) or not subl:
            errors.append(f"phases.json [{phase_name}]: 'sublattice_model' must be a non-empty list.")
            continue
        if not isinstance(ratios, list) or len(ratios) != len(subl):
            errors.append(
                f"phases.json [{phase_name}]: 'sublattice_site_ratios' length "
                f"must match 'sublattice_model' ({len(subl)})."
            )
            continue
        for idx, ratio in enumerate(ratios):
            if not isinstance(ratio, (int, float)) or ratio <= 0:
                errors.append(
                    f"phases.json [{phase_name}]: Site ratio at sublattice {idx} must be > 0."
                )
        for idx, species_list in enumerate(subl):
            if not isinstance(species_list, list) or not species_list:
                errors.append(
                    f"phases.json [{phase_name}]: Sublattice {idx} must be a non-empty list of species."
                )
                continue
            for sp in species_list:
                if sp not in components:
                    errors.append(
                        f"phases.json [{phase_name}]: Species '{sp}' in sublattice {idx} "
                        f"not listed in top-level components {sorted(components)}."
                    )
    return errors


def _validate_conditions(data: Dict[str, Any], label: str) -> List[str]:
    """Validate temperature (K) and pressure (Pa) conditions."""
    errors: List[str] = []
    conds = data.get("conditions")
    if not isinstance(conds, dict):
        return [f"{label}: Missing or invalid 'conditions' dict."]

    if "P" not in conds or "T" not in conds:
        errors.append(f"{label}: 'conditions' must contain both 'P' (Pa) and 'T' (K).")
        return errors

    for p in _as_list(conds["P"]):
        if not isinstance(p, (int, float)) or p <= 0:
            errors.append(f"{label}: Pressure P must be positive (Pa), got {p!r}.")
    for t in _as_list(conds["T"]):
        if not isinstance(t, (int, float)) or t <= 0:
            errors.append(f"{label}: Temperature T must be positive (K), got {t!r}.")
        elif t > 5000:
            errors.append(
                f"{label}: Suspicious temperature T={t} K (> 5000 K). Confirm units are Kelvin."
            )
    return errors


def _validate_thermochemical(
    data: Dict[str, Any],
    phase_models: Dict[str, Any],
    label: str,
) -> List[str]:
    """Validate non-equilibrium thermochemical dataset (HM_MIX, HM_FORM, etc.)."""
    errors: List[str] = []
    phases = data.get("phases", [])
    if len(phases) != 1:
        errors.append(f"{label}: Non-equilibrium dataset should target 1 phase, got {phases}.")
        return errors
    phase_name = phases[0]
    if phase_name not in phase_models.get("phases", {}):
        errors.append(f"{label}: Phase '{phase_name}' not defined in phases.json.")
        return errors

    solver = data.get("solver")
    if not isinstance(solver, dict):
        errors.append(f"{label}: Missing 'solver' dict for thermochemical dataset.")
        return errors

    if solver.get("mode") != "manual":
        errors.append(f"{label}: Expected solver.mode == 'manual', got {solver.get('mode')!r}.")

    model_ratios = phase_models["phases"][phase_name]["sublattice_site_ratios"]
    ratios = solver.get("sublattice_site_ratios")
    if ratios != model_ratios:
        errors.append(
            f"{label}: solver.sublattice_site_ratios {ratios} does not match "
            f"phases.json for {phase_name} ({model_ratios})."
        )

    configs = solver.get("sublattice_configurations")
    if not isinstance(configs, list) or not configs:
        errors.append(f"{label}: 'sublattice_configurations' must be a non-empty list.")
        return errors

    occupancies = solver.get("sublattice_occupancies")
    if occupancies is not None:
        if not isinstance(occupancies, list) or len(occupancies) != len(configs):
            errors.append(
                f"{label}: 'sublattice_occupancies' length must match 'sublattice_configurations'."
            )
        else:
            for c_idx, (cfg, occ_cfg) in enumerate(zip(configs, occupancies)):
                if len(cfg) != len(occ_cfg):
                    errors.append(
                        f"{label}: Config {c_idx} occupancy sublattice count mismatch."
                    )
                    continue
                for s_idx, (species, occ) in enumerate(zip(cfg, occ_cfg)):
                    if isinstance(occ, list):
                        if not isinstance(species, list) or len(species) != len(occ):
                            errors.append(
                                f"{label}: Config {c_idx}, sublattice {s_idx}: "
                                "species/occupancy length mismatch."
                            )
                            continue
                        total = sum(float(x) for x in occ)
                        if abs(total - 1.0) > 1e-6:
                            errors.append(
                                f"{label}: Config {c_idx}, sublattice {s_idx}: "
                                f"site fractions sum to {total:.6f}, expected 1.0."
                            )
                        if any(x < 0.0 or x > 1.0 for x in occ):
                            errors.append(
                                f"{label}: Config {c_idx}, sublattice {s_idx}: "
                                "site fractions must lie in [0, 1]."
                            )
                    else:
                        if abs(float(occ) - 1.0) > 1e-6:
                            errors.append(
                                f"{label}: Config {c_idx}, sublattice {s_idx}: "
                                f"single-species occupancy must be 1.0, got {occ}."
                            )

    values = data.get("values")
    if not isinstance(values, list) or not values:
        errors.append(f"{label}: Missing or empty 'values' array.")
        return errors

    # Verify nested dimensions align with [P][T][config]
    p_len = len(_as_list(data["conditions"]["P"]))
    t_len = len(_as_list(data["conditions"]["T"]))
    c_len = len(configs)
    if len(values) != p_len:
        errors.append(f"{label}: values outer length ({len(values)}) != len(P) ({p_len}).")
    else:
        for pi, t_slice in enumerate(values):
            if not isinstance(t_slice, list) or len(t_slice) != t_len:
                errors.append(f"{label}: values[{pi}] length != len(T) ({t_len}).")
                continue
            for ti, c_slice in enumerate(t_slice):
                if not isinstance(c_slice, list) or len(c_slice) != c_len:
                    errors.append(
                        f"{label}: values[{pi}][{ti}] length != len(sublattice_configurations) ({c_len})."
                    )
                    continue
                for ci, val in enumerate(c_slice):
                    if not isinstance(val, (int, float)):
                        errors.append(
                            f"{label}: Non-numeric value at values[{pi}][{ti}][{ci}]: {val!r}."
                        )
    return errors


def _validate_zpf(
    data: Dict[str, Any],
    phase_models: Dict[str, Any],
    label: str,
) -> List[str]:
    """Validate ZPF (Zero-Phase Fraction) equilibrium dataset."""
    errors: List[str] = []
    valid_phases = set(phase_models.get("phases", {}).keys())
    components = set(phase_models.get("components", []))

    p_list = _as_list(data["conditions"]["P"])
    t_list = _as_list(data["conditions"]["T"])
    broadcast = data.get("broadcast_conditions", True)
    values = data.get("values")

    if not isinstance(values, list) or not values:
        return [f"{label}: Missing or empty 'values' array for ZPF dataset."]

    if not broadcast:
        if not (len(p_list) == len(t_list) == len(values)):
            errors.append(
                f"{label}: With broadcast_conditions=false, len(P)={len(p_list)}, "
                f"len(T)={len(t_list)}, and len(values)={len(values)} must match."
            )

    for eq_idx, equilibrium in enumerate(values):
        if not isinstance(equilibrium, list) or len(equilibrium) < 1:
            errors.append(f"{label}: Equilibrium {eq_idx} must be a non-empty list of phase entries.")
            continue
        for ph_entry in equilibrium:
            if not isinstance(ph_entry, list) or len(ph_entry) != 3:
                errors.append(
                    f"{label}: Eq {eq_idx} phase entry must be [PHASE, [COMP], [FRAC]], got {ph_entry!r}."
                )
                continue
            ph_name, comps, fracs = ph_entry
            if ph_name not in valid_phases:
                errors.append(
                    f"{label}: Eq {eq_idx} references unknown phase '{ph_name}' "
                    f"(not in phases.json)."
                )
            if not isinstance(comps, list) or not isinstance(fracs, list) or len(comps) != len(fracs):
                errors.append(f"{label}: Eq {eq_idx} [{ph_name}] component/fraction list mismatch.")
                continue
            known_sum = 0.0
            for c, x in zip(comps, fracs):
                if c not in components:
                    errors.append(f"{label}: Eq {eq_idx} [{ph_name}] unknown component '{c}'.")
                if x is not None:
                    if not isinstance(x, (int, float)) or x < 0.0 or x > 1.0:
                        errors.append(
                            f"{label}: Eq {eq_idx} [{ph_name}] mole fraction for '{c}' "
                            f"must be in [0, 1] or null, got {x!r}."
                        )
                    else:
                        known_sum += float(x)
            if known_sum > 1.0 + 1e-6:
                errors.append(
                    f"{label}: Eq {eq_idx} [{ph_name}] mole fractions sum to {known_sum:.6f} > 1.0."
                )
    return errors


def validate_dataset(
    dataset: Dict[str, Any],
    phase_models: Dict[str, Any],
    label: str = "<dataset>",
) -> Tuple[List[str], List[str]]:
    """Validate a single ESPEI dataset dict. Returns (errors, warnings)."""
    errors: List[str] = []
    warnings: List[str] = []

    required_keys = ["components", "phases", "conditions", "output", "values"]
    for key in required_keys:
        if key not in dataset:
            errors.append(f"{label}: Missing required key '{key}'.")
    if errors:
        return errors, warnings

    model_comps = set(phase_models.get("components", []))
    ds_comps = set(dataset["components"])
    unknown_comps = ds_comps - model_comps
    if unknown_comps:
        errors.append(f"{label}: Components {sorted(unknown_comps)} not in phases.json.")

    model_phases = set(phase_models.get("phases", {}).keys())
    ds_phases = dataset["phases"]
    if not isinstance(ds_phases, list) or not ds_phases:
        errors.append(f"{label}: 'phases' must be a non-empty list.")
    else:
        for ph in ds_phases:
            if ph not in model_phases:
                errors.append(f"{label}: Phase '{ph}' not defined in phases.json.")

    output = dataset["output"]
    if output not in SUPPORTED_OUTPUTS:
        warnings.append(f"{label}: Output property '{output}' is outside common template list.")

    errors.extend(_validate_conditions(dataset, label))

    if output == "ZPF":
        errors.extend(_validate_zpf(dataset, phase_models, label))
    elif output in {"HM_MIX", "HM_FORM", "HM", "SM_MIX", "SM_FORM", "SM", "CPM_MIX", "CPM_FORM", "CPM"}:
        errors.extend(_validate_thermochemical(dataset, phase_models, label))

    ref = str(dataset.get("reference", "")).strip()
    if not ref:
        warnings.append(f"{label}: Missing 'reference' citation string.")
    elif "TEMPLATE_ONLY" in ref:
        warnings.append(
            f"{label}: Marked as TEMPLATE_ONLY placeholder — replace with literature data before final assessment."
        )

    return errors, warnings


def validate_all(
    phases_path: Path = DEFAULT_PHASES_PATH,
    datasets_dir: Path = DEFAULT_DATASETS_DIR,
) -> Tuple[int, List[str], List[str]]:
    """Validate phases.json and every JSON file under datasets_dir."""
    all_errors: List[str] = []
    all_warnings: List[str] = []

    phase_models = load_json(phases_path)
    all_errors.extend(validate_phase_models(phase_models))

    json_files = sorted(datasets_dir.rglob("*.json"))
    if not json_files:
        all_errors.append(f"No JSON dataset files found under {datasets_dir}.")

    for jf in json_files:
        try:
            ds = load_json(jf)
        except Exception as exc:
            all_errors.append(f"{jf}: Failed to parse JSON ({exc}).")
            continue
        errs, warns = validate_dataset(ds, phase_models, label=str(jf))
        all_errors.extend(errs)
        all_warnings.extend(warns)

    return len(json_files), all_errors, all_warnings


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Offline validator for ESPEI Al-Mg JSON datasets and phase models."
    )
    parser.add_argument(
        "--phases",
        type=Path,
        default=DEFAULT_PHASES_PATH,
        help="Path to configs/phases.json",
    )
    parser.add_argument(
        "--datasets",
        type=Path,
        default=DEFAULT_DATASETS_DIR,
        help="Root directory containing ESPEI JSON datasets",
    )
    args = parser.parse_args()

    n_files, errors, warnings = validate_all(args.phases, args.datasets)
    print(f"Scanned {n_files} JSON dataset file(s) against {args.phases}.")

    if warnings:
        print(f"\nWarnings ({len(warnings)}):")
        for w in warnings:
            print(f"  [WARN] {w}")

    if errors:
        print(f"\nErrors ({len(errors)}):")
        for e in errors:
            print(f"  [ERR]  {e}")
        print("\nFAILED: Fix the errors above before running ESPEI.")
        return 1

    print("\nPASS: All dataset schemas, units, mole fractions, and phases are valid.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
