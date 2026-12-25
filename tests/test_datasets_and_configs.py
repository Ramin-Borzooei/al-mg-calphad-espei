"""Offline unit tests for Al-Mg CALPHAD configs, JSON datasets, and validator logic.

Runnable without espei or pycalphad installed:
    python -m unittest discover -s tests -v
or with pytest:
    pytest -v
"""

from __future__ import annotations

import copy
import sys
import unittest
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import validate_datasets as vd  # noqa: E402


class TestConfigsAndPhaseModels(unittest.TestCase):
    def setUp(self) -> None:
        self.phases_path = REPO_ROOT / "configs" / "phases.json"
        self.phase_models = vd.load_json(self.phases_path)

    def test_phases_json_valid(self) -> None:
        errors = vd.validate_phase_models(self.phase_models)
        self.assertEqual(errors, [], f"Unexpected phases.json errors: {errors}")

    def test_expected_al_mg_phases_present(self) -> None:
        expected = {"LIQUID", "FCC_A1", "HCP_A3", "AL12MG17", "AL3MG2"}
        self.assertTrue(expected.issubset(set(self.phase_models["phases"].keys())))

    def test_al12mg17_uses_zhong_2005_sublattice_model(self) -> None:
        gamma = self.phase_models["phases"]["AL12MG17"]
        self.assertEqual(gamma["sublattice_model"], [["MG"], ["AL", "MG"], ["AL", "MG"]])
        self.assertEqual(gamma["sublattice_site_ratios"], [5, 12, 12])

    def test_generate_params_yaml_structure(self) -> None:
        cfg_path = REPO_ROOT / "configs" / "generate_params.yaml"
        with cfg_path.open("r", encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh)
        self.assertIn("system", cfg)
        self.assertIn("generate_parameters", cfg)
        self.assertEqual(cfg["generate_parameters"]["ref_state"], "SGTE91")
        self.assertIn("output_db", cfg["output"])

    def test_mcmc_optimize_yaml_structure(self) -> None:
        cfg_path = REPO_ROOT / "configs" / "mcmc_optimize.yaml"
        with cfg_path.open("r", encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh)
        self.assertIn("system", cfg)
        self.assertIn("mcmc", cfg)
        self.assertGreater(cfg["mcmc"]["iterations"], 0)
        self.assertEqual(cfg["mcmc"]["input_db"], "output/al_mg_init.tdb")
        self.assertIn("output_db", cfg["output"])


class TestLiteratureDatasets(unittest.TestCase):
    def setUp(self) -> None:
        self.phases_path = REPO_ROOT / "configs" / "phases.json"
        self.datasets_dir = REPO_ROOT / "datasets"
        self.phase_models = vd.load_json(self.phases_path)

    def test_all_literature_datasets_pass_validator(self) -> None:
        n_files, errors, _warnings = vd.validate_all(self.phases_path, self.datasets_dir)
        self.assertGreaterEqual(n_files, 6)
        self.assertEqual(errors, [], f"Dataset validation errors: {errors}")

    def test_no_template_only_placeholders_remain(self) -> None:
        _n, _errors, warnings = vd.validate_all(self.phases_path, self.datasets_dir)
        template_warnings = [w for w in warnings if "TEMPLATE_ONLY" in w]
        self.assertEqual(
            template_warnings,
            [],
            f"Found remaining TEMPLATE_ONLY datasets: {template_warnings}",
        )

    def test_validator_rejects_bad_site_fraction_sum(self) -> None:
        liquid_path = self.datasets_dir / "thermochemical" / "liquid_hm_mix_agarwal_1991.json"
        bad_ds = copy.deepcopy(vd.load_json(liquid_path))
        bad_ds["solver"]["sublattice_occupancies"][0][0] = [0.6, 0.6]  # sums to 1.2
        errors, _ = vd.validate_dataset(bad_ds, self.phase_models, label="bad_liquid")
        self.assertTrue(any("sum to" in e for e in errors), f"Expected sum error, got: {errors}")

    def test_validator_rejects_unknown_phase_in_zpf(self) -> None:
        zpf_path = self.datasets_dir / "phase_equilibria" / "zpf_al_mg_murray_1982.json"
        bad_ds = copy.deepcopy(vd.load_json(zpf_path))
        bad_ds["values"][0][0][0] = "UNKNOWN_PHASE"
        errors, _ = vd.validate_dataset(bad_ds, self.phase_models, label="bad_zpf")
        self.assertTrue(any("unknown phase" in e for e in errors), f"Expected phase error, got: {errors}")

    def test_validator_rejects_negative_temperature(self) -> None:
        liquid_path = self.datasets_dir / "thermochemical" / "liquid_hm_mix_agarwal_1991.json"
        bad_ds = copy.deepcopy(vd.load_json(liquid_path))
        bad_ds["conditions"]["T"] = -100.0
        errors, _ = vd.validate_dataset(bad_ds, self.phase_models, label="bad_temp")
        self.assertTrue(any("Temperature T must be positive" in e for e in errors))


if __name__ == "__main__":
    unittest.main()
