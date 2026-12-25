"""CLI wrapper for reproducible ESPEI parameter generation and MCMC optimization.

Usage (locally, after installing requirements.txt):
    # Step 1: Validate datasets offline
    python src/validate_datasets.py

    # Step 2: Generate initial TDB using SGTE91 unary reference state
    python src/run_assessment.py --mode generate

    # Step 3: Run Bayesian MCMC optimization on the generated TDB
    python src/run_assessment.py --mode mcmc

    # Or run both stages sequentially:
    python src/run_assessment.py --mode full
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict

import yaml

from validate_datasets import validate_all


def load_yaml_config(path: Path) -> Dict[str, Any]:
    """Read an ESPEI YAML configuration file."""
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    with path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        raise ValueError(f"Config {path} must contain a YAML mapping.")
    return cfg


def ensure_output_parent(output_path: str | None) -> None:
    """Create parent directory for an output artifact path if specified."""
    if output_path:
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)


def run_espei_stage(config_path: Path, stage_name: str) -> None:
    """Execute an ESPEI run via espei.espei_script.main using the given YAML config."""
    try:
        from espei.espei_script import run_espei
    except ImportError as exc:
        raise RuntimeError(
            "ESPEI is not installed in the current environment. "
            "Run `python src/check_env.py` and install dependencies locally first."
        ) from exc

    cfg = load_yaml_config(config_path)
    out_cfg = cfg.get("output", {})
    ensure_output_parent(out_cfg.get("output_db"))
    ensure_output_parent(out_cfg.get("logfile"))
    ensure_output_parent(out_cfg.get("tracefile"))
    ensure_output_parent(out_cfg.get("probfile"))

    print(f"\n[ESPEI] Starting stage '{stage_name}' with config: {config_path}")
    run_espei(cfg)
    print(f"[ESPEI] Stage '{stage_name}' finished. Output DB: {out_cfg.get('output_db')}")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run Al-Mg CALPHAD assessment stages via ESPEI."
    )
    parser.add_argument(
        "--mode",
        choices=["generate", "mcmc", "full"],
        default="generate",
        help="Assessment stage: 'generate' (paramselect), 'mcmc' (Bayesian opt), or 'full'.",
    )
    parser.add_argument(
        "--generate-config",
        type=Path,
        default=Path("configs/generate_params.yaml"),
        help="YAML config path for parameter generation.",
    )
    parser.add_argument(
        "--mcmc-config",
        type=Path,
        default=Path("configs/mcmc_optimize.yaml"),
        help="YAML config path for MCMC optimization.",
    )
    parser.add_argument(
        "--skip-validation",
        action="store_true",
        help="Skip offline dataset validation before running ESPEI.",
    )
    args = parser.parse_args()

    if not args.skip_validation:
        n_files, errors, warnings = validate_all()
        print(f"Pre-flight validation: scanned {n_files} JSON file(s).")
        for w in warnings:
            print(f"  [WARN] {w}")
        if errors:
            for e in errors:
                print(f"  [ERR]  {e}")
            print("Aborting: fix dataset errors before running ESPEI.")
            return 1

    try:
        if args.mode in {"generate", "full"}:
            run_espei_stage(args.generate_config, "generate_parameters")
        if args.mode in {"mcmc", "full"}:
            run_espei_stage(args.mcmc_config, "mcmc_optimize")
    except RuntimeError as exc:
        print(f"\nERROR: {exc}")
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
