"""Local environment checker for the Al-Mg CALPHAD (ESPEI + pycalphad) workflow.

Verifies Python version (>= 3.11) and presence/versions of required scientific
packages without making network requests or installing anything automatically.
"""

from __future__ import annotations

import importlib
import sys
from typing import Dict, List, Tuple

MIN_PYTHON: Tuple[int, int] = (3, 11)

REQUIRED_PACKAGES: List[Tuple[str, str]] = [
    ("pycalphad", "CALPHAD thermodynamic equilibrium & plotting engine"),
    ("espei", "ESPEI parameter generation & MCMC Bayesian optimization"),
    ("emcee", "Affine-invariant MCMC ensemble sampler"),
    ("corner", "Posterior corner plot visualization"),
    ("numpy", "Numerical array operations"),
    ("scipy", "Scientific optimization & linear algebra"),
    ("matplotlib", "Publication-quality plotting"),
    ("yaml", "YAML config parser (PyYAML)"),
]

OPTIONAL_PACKAGES: List[Tuple[str, str]] = [
    ("pytest", "Unit test runner (built-in unittest also works)"),
]


def check_python_version() -> bool:
    """Return True if the active Python interpreter meets MIN_PYTHON."""
    ok = sys.version_info[:2] >= MIN_PYTHON
    status = "OK" if ok else "FAIL"
    print(
        f"[{status}] Python {sys.version_info.major}.{sys.version_info.minor}."
        f"{sys.version_info.micro} (required >= {MIN_PYTHON[0]}.{MIN_PYTHON[1]})"
    )
    return ok


def check_package(import_name: str, description: str) -> Dict[str, str | bool]:
    """Attempt to import a package and report its version."""
    try:
        module = importlib.import_module(import_name)
        version = getattr(module, "__version__", "unknown")
        return {"name": import_name, "ok": True, "version": str(version), "desc": description}
    except ImportError:
        return {"name": import_name, "ok": False, "version": "missing", "desc": description}


def main() -> int:
    print("=" * 68)
    print("Al-Mg CALPHAD Assessment Environment Check")
    print("=" * 68)

    py_ok = check_python_version()
    print("\nRequired packages:")
    missing_required: List[str] = []
    for pkg, desc in REQUIRED_PACKAGES:
        res = check_package(pkg, desc)
        tag = "OK  " if res["ok"] else "MISS"
        print(f"  [{tag}] {pkg:<12} version={res['version']:<12} | {desc}")
        if not res["ok"]:
            missing_required.append(pkg)

    print("\nOptional packages:")
    for pkg, desc in OPTIONAL_PACKAGES:
        res = check_package(pkg, desc)
        tag = "OK  " if res["ok"] else "OPT "
        print(f"  [{tag}] {pkg:<12} version={res['version']:<12} | {desc}")

    print("\n" + "-" * 68)
    if py_ok and not missing_required:
        print("SUCCESS: Environment is ready to run ESPEI & pycalphad locally.")
        return 0

    if not py_ok:
        print("ERROR: Please upgrade Python to 3.11+ before running this project.")
    if missing_required:
        pkg_names = ["PyYAML" if p == "yaml" else p for p in missing_required]
        print(f"MISSING REQUIRED PACKAGES: {', '.join(pkg_names)}")
        print("Install locally in your virtual environment with:")
        print("    pip install -r requirements.txt")
        print("or via conda-forge:")
        print("    conda install -c conda-forge pycalphad espei emcee corner numpy scipy matplotlib pyyaml")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
