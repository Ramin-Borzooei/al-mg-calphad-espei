"""Publication-grade visualization, Bayesian UQ, and invariant analysis for Al-Mg CALPHAD.

Generates 600-DPI figures (Arial typography, closed spines, Paul Tol palette):
1. figures/al_mg_phase_diagram_uq.png         — Binary phase diagram + ZPF data + posterior UQ draws
2. figures/al_mg_thermochemical_validation.png — 2x2 panel: LIQUID/FCC/HCP HM_MIX, HM_FORM, ACR_MG (95% CI)
3. figures/mcmc_lnprob_trace.png              — 38-walker log-probability convergence & burn-in
4. figures/mcmc_corner_plot.png               — 6 key physical parameters posterior corner plot
5. output/posterior_parameter_summary.csv     — Posterior quantiles & MAP for all 19 VV parameters
6. output/invariant_reactions.json            — Calculated invariant reactions vs. Murray (1982) & Zhong (2005)

Usage:
    python src/plot_assessment.py --tdb output/al_mg_mcmc.tdb
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.collections as mcoll
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np


# Paul Tol qualitative palette (colorblind-safe)
TOL = {
    "blue": "#4477AA",
    "red": "#EE6677",
    "green": "#228833",
    "yellow": "#CCBB44",
    "cyan": "#66CCEE",
    "purple": "#AA3377",
    "grey": "#BBBBBB",
    "dark": "#222222",
}

PARAM_LABELS: Dict[str, str] = {
    "VV0000": r"$\Delta_f H^{\gamma}_{\mathrm{Mg:Al:Al}}$",
    "VV0001": r"$\Delta_f H^{\gamma}_{\mathrm{Mg:Al:Mg}}$",
    "VV0002": r"$\Delta_f H^{\gamma}_{\mathrm{Mg:Mg:Al}}$",
    "VV0003": r"$\Delta_f H^{\gamma}_{\mathrm{Mg:Mg:Mg}}$",
    "VV0004": r"$\Delta_f H^{\beta}_{\mathrm{Al}_3\mathrm{Mg}_2}$",
    "VV0005": r"$^2L^{\mathrm{fcc}}_H$",
    "VV0006": r"$^1L^{\mathrm{fcc}}_H$",
    "VV0007": r"$^0L^{\mathrm{fcc}}_H$",
    "VV0008": r"$^2L^{\mathrm{hcp}}_H$",
    "VV0009": r"$^1L^{\mathrm{hcp}}_H$",
    "VV0010": r"$^0L^{\mathrm{hcp}}_H$",
    "VV0011": r"$^1L^{\mathrm{liq}}_H$",
    "VV0012": r"$^0L^{\mathrm{liq}}_H$",
    "VV0013": r"$^0L^{\mathrm{liq}}_S$",
    "VV0014": r"$^0L^{\mathrm{fcc}}_S$",
    "VV0015": r"$^0L^{\mathrm{hcp}}_S$",
    "VV0016": r"$-\Delta_f S^{\beta}$",
    "VV0017": r"$-\Delta_f S^{\gamma}_{\mathrm{Mg:Mg:Al}}$",
    "VV0018": r"$-\Delta_f S^{\gamma}_{\mathrm{Mg:Al:Al}}$",
}


def apply_pub_style() -> None:
    """Configure matplotlib for 600-DPI journal-quality output."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11,
        "axes.linewidth": 1.0,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "legend.fontsize": 8.5,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "figure.dpi": 600,
        "savefig.dpi": 600,
    })


def load_zpf_points(datasets_dir: Path) -> List[Tuple[float, float, str]]:
    """Extract (x_Mg, T_K, phase_name) points from ZPF JSON files."""
    points: List[Tuple[float, float, str]] = []
    for jf in sorted(datasets_dir.rglob("*.json")):
        data = json.loads(jf.read_text(encoding="utf-8"))
        if data.get("output") != "ZPF":
            continue
        temps = data["conditions"]["T"]
        if not isinstance(temps, list):
            temps = [temps]
        for temp, eq in zip(temps, data["values"]):
            for phase_name, comps, fracs in eq:
                if "MG" in comps:
                    x_mg = fracs[comps.index("MG")]
                    if x_mg is not None:
                        points.append((float(x_mg), float(temp), str(phase_name)))
    return points


def load_hm_mix_points(datasets_dir: Path, phase: str) -> Tuple[List[float], List[float], float]:
    """Extract (x_Mg, HM_MIX_J_per_mol, T_K) from manual-mode JSON files."""
    xs: List[float] = []
    hs: List[float] = []
    temp_k = 298.15
    for jf in sorted(datasets_dir.rglob("*.json")):
        data = json.loads(jf.read_text(encoding="utf-8"))
        if data.get("output") != "HM_MIX" or phase not in data.get("phases", []):
            continue
        t_val = data["conditions"]["T"]
        temp_k = float(t_val[0] if isinstance(t_val, list) else t_val)
        configs = data["solver"]["sublattice_configurations"]
        occs = data["solver"].get("sublattice_occupancies", [])
        vals = data["values"][0][0]
        for cfg, occ, h_val in zip(configs, occs, vals):
            species = cfg[0]
            fracs = occ[0]
            if isinstance(species, list) and "MG" in species:
                mg_idx = species.index("MG")
                xs.append(float(fracs[mg_idx]))
                hs.append(float(h_val))
    return xs, hs, temp_k


def load_hm_form_points(datasets_dir: Path) -> List[Tuple[str, float, float]]:
    """Extract (phase, x_Mg, HM_FORM_J_per_mol_atom) from HM_FORM JSON files."""
    pts: List[Tuple[str, float, float]] = []
    for jf in sorted(datasets_dir.rglob("*.json")):
        data = json.loads(jf.read_text(encoding="utf-8"))
        if data.get("output") != "HM_FORM":
            continue
        phase = data["phases"][0]
        ratios = data["solver"]["sublattice_site_ratios"]
        total_sites = float(sum(ratios))
        configs = data["solver"]["sublattice_configurations"]
        vals = data["values"][0][0]
        for cfg, val in zip(configs, vals):
            mg_sites = 0.0
            for r, sp in zip(ratios, cfg):
                s = sp[0] if isinstance(sp, list) else sp
                if s == "MG":
                    mg_sites += float(r)
            pts.append((phase, mg_sites / total_sites, float(val)))
    return pts


def load_acr_points(datasets_dir: Path) -> Tuple[List[float], List[float], float]:
    """Extract (x_Mg, activity_Mg, T_K) from ACR_MG JSON files."""
    xs: List[float] = []
    acts: List[float] = []
    temp_k = 1080.0
    for jf in sorted(datasets_dir.rglob("*.json")):
        data = json.loads(jf.read_text(encoding="utf-8"))
        if data.get("output") != "ACR_MG":
            continue
        t_val = data["conditions"]["T"]
        temp_k = float(t_val[0] if isinstance(t_val, list) else t_val)
        xs = [float(x) for x in data["conditions"]["X_MG"]]
        acts = [float(a) for a in np.asarray(data["values"]).flatten()]
    return xs, acts, temp_k


def make_db_with_params(tdb_text: str, param_dict: Dict[str, float]):
    """Build a pycalphad Database in memory with updated VV symbol values."""
    from pycalphad import Database

    lines: List[str] = []
    for line in tdb_text.splitlines(keepends=True):
        parts = line.split()
        if len(parts) > 2 and parts[0] == "FUNCTION" and parts[1] in param_dict:
            lines.append(f"FUNCTION {parts[1]} 1 {param_dict[parts[1]]:.8g}; 10000 N !\n")
        else:
            lines.append(line)
    return Database.from_string("".join(lines), fmt="tdb")


def sample_posterior_dicts(
    trace: np.ndarray,
    symbols: List[str],
    burn: int,
    n_draws: int,
    seed: int = 42,
) -> List[Dict[str, float]]:
    """Draw deterministic random posterior parameter dicts after burn-in."""
    flat = trace[:, burn:, :].reshape(-1, trace.shape[2])
    rng = np.random.default_rng(seed)
    idx = rng.choice(flat.shape[0], size=min(n_draws, flat.shape[0]), replace=False)
    return [dict(zip(symbols, flat[i])) for i in idx]


def plot_phase_diagram_uq(
    tdb_path: Path,
    datasets_dir: Path,
    out_path: Path,
    trace: Optional[np.ndarray],
    symbols: Optional[List[str]],
    burn: int,
    uq_draws: int,
) -> None:
    """Plot Al-Mg phase diagram (MAP) with posterior UQ boundary draws and ZPF data."""
    from pycalphad import Database, binplot
    import pycalphad.variables as v

    tdb_text = tdb_path.read_text(encoding="utf-8")
    db_map = Database(str(tdb_path))
    comps = ["AL", "MG", "VA"]
    phases = list(db_map.phases.keys())

    fig, ax = plt.subplots(figsize=(7.2, 5.4))

    # 1. Posterior UQ ensemble phase boundaries (translucent cyan)
    has_uq = False
    if trace is not None and symbols is not None and uq_draws > 0:
        draws = sample_posterior_dicts(trace, symbols, burn=burn, n_draws=uq_draws, seed=42)
        print(f"[UQ] Computing {len(draws)} posterior phase diagrams for UQ overlay...")
        for k, pdict in enumerate(draws, start=1):
            db_s = make_db_with_params(tdb_text, pdict)
            n_lines_before = len(ax.lines)
            n_colls_before = len(ax.collections)
            try:
                binplot(
                    db_s,
                    comps,
                    phases,
                    {v.X("MG"): (0, 1, 0.02), v.T: (300, 1000, 8), v.P: 101325, v.N: 1},
                    plot_kwargs={"ax": ax},
                )
            except Exception as exc:
                print(f"  [WARN] Skipping UQ draw {k}: {exc}")
                continue
            for ln in ax.lines[n_lines_before:]:
                ln.set_color(TOL["cyan"])
                ln.set_alpha(0.28)
                ln.set_linewidth(1.1)
                ln.set_zorder(2)
            for col in ax.collections[n_colls_before:]:
                col.set_visible(False)
            has_uq = True

    # 2. MAP phase diagram (crisp navy phase boundaries + subtle grey tie-lines)
    n_lines_before = len(ax.lines)
    n_colls_before = len(ax.collections)
    binplot(
        db_map,
        comps,
        phases,
        {v.X("MG"): (0, 1, 0.01), v.T: (300, 1000, 4), v.P: 101325, v.N: 1},
        plot_kwargs={"ax": ax},
    )
    for ln in ax.lines[n_lines_before:]:
        ln.set_color(TOL["blue"])
        ln.set_alpha(0.95)
        ln.set_linewidth(1.6)
        ln.set_zorder(5)
    for col in ax.collections[n_colls_before:]:
        if isinstance(col, mcoll.LineCollection):
            col.set_color("#C8C8C8")
            col.set_alpha(0.35)
            col.set_linewidth(0.45)
            col.set_zorder(1)
        else:
            col.set_visible(False)

    if ax.get_legend() is not None:
        ax.get_legend().remove()

    # 3. Experimental ZPF points
    zpf_pts = load_zpf_points(datasets_dir)
    if zpf_pts:
        ax.scatter(
            [p[0] for p in zpf_pts],
            [p[1] for p in zpf_pts],
            s=30,
            facecolors="none",
            edgecolors=TOL["red"],
            linewidths=1.25,
            zorder=10,
        )

    # Phase region labels (positioned cleanly inside single-phase fields)
    ax.text(0.50, 880, "LIQUID", ha="center", va="center", fontsize=11, fontweight="bold", color=TOL["dark"])
    ax.text(0.055, 700, "FCC_A1\n(Al)", ha="center", va="center", fontsize=9.2, color=TOL["dark"])
    ax.text(0.955, 650, "HCP_A3\n(Mg)", ha="center", va="center", fontsize=8.8, color=TOL["dark"])
    ax.text(0.382, 430, r"$\beta$ ($\mathrm{Al_3Mg_2}$)", ha="right", va="center", fontsize=9, rotation=90, color=TOL["dark"])
    ax.text(0.56, 520, r"$\gamma$" + "\n" + r"($\mathrm{Al_{12}Mg_{17}}$)", ha="center", va="center", fontsize=9, color=TOL["dark"])

    # Clean custom legend
    handles = [
        mlines.Line2D([], [], color=TOL["blue"], lw=1.8, label="Calculated (MAP, ESPEI MCMC)"),
    ]
    if has_uq:
        handles.append(
            mlines.Line2D([], [], color=TOL["cyan"], lw=2.5, alpha=0.65, label=f"Posterior UQ ({uq_draws} MCMC draws)")
        )
    if zpf_pts:
        handles.append(
            mlines.Line2D([], [], color=TOL["red"], marker="o", mfc="none", ms=5.5, mew=1.25, ls="none", label="Experimental ZPF (Murray 1982)")
        )
    ax.legend(handles=handles, loc="upper right")

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(300.0, 1000.0)
    ax.set_xlabel(r"Mole Fraction of Mg, $x(\mathrm{Mg})$")
    ax.set_ylabel("Temperature (K)")
    ax.set_title("Al–Mg Binary Phase Diagram with Bayesian Uncertainty Quantification")

    # Right y-axis in Celsius
    ax_c = ax.twinx()
    ax_c.set_ylim(300.0 - 273.15, 1000.0 - 273.15)
    ax_c.set_ylabel("Temperature (°C)")
    ax_c.tick_params(direction="in")

    for spine in ax.spines.values():
        spine.set_visible(True)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    print(f"[PLOT] Saved phase diagram to {out_path}")


def plot_thermochemical_panel(
    tdb_path: Path,
    datasets_dir: Path,
    out_path: Path,
    trace: Optional[np.ndarray],
    symbols: Optional[List[str]],
    burn: int,
    uq_draws: int = 40,
) -> None:
    """Plot 2x2 thermochemical validation panel with 95% Bayesian UQ credible bands."""
    from pycalphad import Database, calculate, equilibrium
    import pycalphad.variables as v

    db = Database(str(tdb_path))
    comps = ["AL", "MG", "VA"]
    R = 8.314462618

    draws = sample_posterior_dicts(trace, symbols, burn=burn, n_draws=uq_draws, seed=123) if (trace is not None and symbols is not None) else []

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2))
    ax_liq, ax_sol, ax_form, ax_acr = axes.flat

    # --- Panel (a): LIQUID HM_MIX at 973.15 K ---
    xs_liq_exp, hs_liq_exp, t_liq = load_hm_mix_points(datasets_dir, "LIQUID")
    x_grid = np.linspace(0.0, 1.0, 101)
    pts_2sub = np.column_stack([1.0 - x_grid, x_grid])

    def eval_hm_mix(phase: str, temp: float, params: Optional[Dict[str, float]] = None) -> np.ndarray:
        if phase == "LIQUID":
            pts = pts_2sub
        else:
            pts = np.column_stack([1.0 - x_grid, x_grid, np.ones_like(x_grid)])
        res = calculate(db, comps, phase, P=101325, T=temp, points=pts, output="HM_MIX", parameters=params or {})
        return np.asarray(res.HM_MIX.values).squeeze() / 1000.0

    h_liq_map = eval_hm_mix("LIQUID", t_liq)
    if draws:
        ens = np.array([eval_hm_mix("LIQUID", t_liq, p) for p in draws])
        lo, hi = np.percentile(ens, [2.5, 97.5], axis=0)
        ax_liq.fill_between(x_grid, lo, hi, color=TOL["cyan"], alpha=0.35, label="95% Bayesian CI")
    ax_liq.plot(x_grid, h_liq_map, color=TOL["blue"], lw=2.0, label="Calculated MAP")
    ax_liq.scatter(xs_liq_exp, [h / 1000.0 for h in hs_liq_exp], color=TOL["red"], s=28, zorder=10, label="Agarwal & Sommer (1991)")
    ax_liq.axhline(0.0, color=TOL["grey"], ls="--", lw=0.8)
    ax_liq.set_xlim(0, 1)
    ax_liq.set_xlabel(r"$x(\mathrm{Mg})$")
    ax_liq.set_ylabel(r"$\Delta H_{\mathrm{mix}}^{\mathrm{liq}}$ (kJ/mol-atom)")
    ax_liq.set_title(f"(a) Liquid Mixing Enthalpy ({t_liq:.0f} K)")
    ax_liq.legend(loc="upper center")

    # --- Panel (b): FCC_A1 & HCP_A3 HM_MIX at 298.15 K ---
    xs_fcc, hs_fcc, t_fcc = load_hm_mix_points(datasets_dir, "FCC_A1")
    xs_hcp, hs_hcp, t_hcp = load_hm_mix_points(datasets_dir, "HCP_A3")
    h_fcc_map = eval_hm_mix("FCC_A1", t_fcc)
    h_hcp_map = eval_hm_mix("HCP_A3", t_hcp)
    if draws:
        ens_f = np.array([eval_hm_mix("FCC_A1", t_fcc, p) for p in draws])
        ens_h = np.array([eval_hm_mix("HCP_A3", t_hcp, p) for p in draws])
        ax_sol.fill_between(x_grid, *np.percentile(ens_f, [2.5, 97.5], axis=0), color=TOL["blue"], alpha=0.20)
        ax_sol.fill_between(x_grid, *np.percentile(ens_h, [2.5, 97.5], axis=0), color=TOL["green"], alpha=0.20)
    ax_sol.plot(x_grid, h_fcc_map, color=TOL["blue"], lw=2.0, label="FCC_A1 (MAP ± 95% CI)")
    ax_sol.plot(x_grid, h_hcp_map, color=TOL["green"], lw=2.0, label="HCP_A3 (MAP ± 95% CI)")
    ax_sol.scatter(xs_fcc, [h / 1000.0 for h in hs_fcc], color=TOL["blue"], marker="s", s=36, edgecolor="white", lw=0.5, zorder=10, label="SQS-DFT FCC (Zhong 2005)")
    ax_sol.scatter(xs_hcp, [h / 1000.0 for h in hs_hcp], color=TOL["green"], marker="^", s=44, edgecolor="white", lw=0.5, zorder=10, label="SQS-DFT HCP (Zhong 2005)")
    ax_sol.axhline(0.0, color=TOL["grey"], ls="--", lw=0.8)
    ax_sol.set_xlim(0, 1)
    ax_sol.set_xlabel(r"$x(\mathrm{Mg})$")
    ax_sol.set_ylabel(r"$\Delta H_{\mathrm{mix}}$ (kJ/mol-atom)")
    ax_sol.set_title("(b) Solid Solution Mixing Enthalpy (298 K)")
    ax_sol.legend(loc="upper right")

    # --- Panel (c): Solid-State Enthalpy of Formation at 298.15 K (Convex Hull) ---
    h_al_ser = float(calculate(db, ["AL", "VA"], "FCC_A1", P=101325, T=298.15, output="HM").HM.values.squeeze())
    h_mg_ser = float(calculate(db, ["MG", "VA"], "HCP_A3", P=101325, T=298.15, output="HM").HM.values.squeeze())
    x_hull = np.linspace(0.001, 0.999, 60)
    eq_hull = equilibrium(
        db,
        comps,
        ["FCC_A1", "HCP_A3", "AL3MG2", "AL12MG17"],
        {v.X("MG"): x_hull, v.T: 298.15, v.P: 101325, v.N: 1},
        output="HM",
    )
    hm_eq = np.asarray(eq_hull.HM.values).squeeze()
    hm_form_hull = (hm_eq - ((1.0 - x_hull) * h_al_ser + x_hull * h_mg_ser)) / 1000.0
    ax_form.plot(np.concatenate([[0.0], x_hull, [1.0]]), np.concatenate([[0.0], hm_form_hull, [0.0]]), color=TOL["blue"], lw=2.0, label="Calculated convex hull (MAP)")

    form_pts = load_hm_form_points(datasets_dir)
    # Plot stable DFT / constrained points (<= 0) and convex-hull bracket for beta
    for ph, xm, hv in form_pts:
        if ph == "AL3MG2":
            ax_form.scatter([xm], [hv / 1000.0], color=TOL["red"], marker="D", s=45, zorder=10, label=r"$\beta$ constrained (Zhong 2005)")
            ax_form.errorbar([xm], [-4.344], yerr=[[0.974], [0.974]], fmt="none", ecolor=TOL["red"], capsize=4, lw=1.2, alpha=0.8, label=r"$\beta$ DFT hull bracket")
        elif ph == "AL12MG17" and hv < 0:
            ax_form.scatter([xm], [hv / 1000.0], color=TOL["purple"], marker="s", s=48, zorder=10, label=r"$\gamma$ DFT (Mg:Mg:Al, Zhong 2005)")
    ax_form.axhline(0.0, color=TOL["grey"], ls="--", lw=0.8)
    ax_form.set_xlim(0, 1)
    ax_form.set_ylim(-5.8, 0.8)
    ax_form.set_xlabel(r"$x(\mathrm{Mg})$")
    ax_form.set_ylabel(r"$\Delta_f H^{\circ}_{298}$ (kJ/mol-atom)")
    ax_form.set_title("(c) Enthalpy of Formation Convex Hull (298 K, SER)")
    ax_form.legend(loc="lower right")

    # --- Panel (d): Mg Activity in LIQUID at 1080 K ---
    xs_acr, acr_exp, t_acr = load_acr_points(datasets_dir)
    x_act = np.linspace(0.02, 0.98, 49)

    def eval_activity_mg(params: Optional[Dict[str, float]] = None) -> np.ndarray:
        p = params or {}
        eq_ref = equilibrium(db, ["MG", "VA"], ["LIQUID"], {v.P: 101325, v.T: t_acr, v.N: 1}, parameters=p)
        mu_ref = float(eq_ref.MU.sel(component="MG").values.squeeze())
        eq_s = equilibrium(db, comps, ["LIQUID"], {v.X("MG"): x_act, v.P: 101325, v.T: t_acr, v.N: 1}, parameters=p)
        mu_s = np.asarray(eq_s.MU.sel(component="MG").values).squeeze()
        return np.exp((mu_s - mu_ref) / (R * t_acr))

    acr_map = eval_activity_mg()
    if draws:
        ens_a = np.array([eval_activity_mg(p) for p in draws])
        lo, hi = np.percentile(ens_a, [2.5, 97.5], axis=0)
        ax_acr.fill_between(x_act, lo, hi, color=TOL["cyan"], alpha=0.35, label="95% Bayesian CI")
    ax_acr.plot([0, 1], [0, 1], color=TOL["grey"], ls="--", lw=1.0, label="Ideal Raoult's Law")
    ax_acr.plot(x_act, acr_map, color=TOL["blue"], lw=2.0, label="Calculated MAP")
    ax_acr.scatter(xs_acr, acr_exp, color=TOL["red"], s=32, zorder=10, label="Juneja et al. (1986)")
    ax_acr.set_xlim(0, 1)
    ax_acr.set_ylim(0, 1)
    ax_acr.set_xlabel(r"$x(\mathrm{Mg})$")
    ax_acr.set_ylabel(r"Activity of Mg, $a_{\mathrm{Mg}}$")
    ax_acr.set_title(f"(d) Liquid Mg Activity ({t_acr:.0f} K)")
    ax_acr.legend(loc="upper left")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    print(f"[PLOT] Saved 2x2 thermochemical panel to {out_path}")


def plot_mcmc_diagnostics(
    trace: np.ndarray,
    lnprob: np.ndarray,
    symbols: List[str],
    init_db_path: Path,
    figures_dir: Path,
    output_dir: Path,
    burn: int,
) -> None:
    """Plot lnprob convergence, 6-parameter physical corner plot, and save 19-param CSV."""
    import corner
    from pycalphad import Database

    # 1. Log-probability convergence plot
    iters = np.arange(lnprob.shape[1])
    med = np.median(lnprob, axis=0)
    mx = np.max(lnprob, axis=0)
    bi, bj = np.unravel_index(int(np.argmax(lnprob)), lnprob.shape)

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.plot(iters, lnprob.T, color=TOL["blue"], alpha=0.18, lw=0.7)
    ax.plot(iters, med, color=TOL["red"], lw=2.0, label=f"Walker median (final = {med[-1]:.1f})")
    ax.plot(iters, mx, color=TOL["green"], lw=1.6, ls="--", label=f"Best walker (MAP = {lnprob[bi, bj]:.1f} @ iter {bj})")
    ax.axvline(burn, color=TOL["dark"], ls=":", lw=1.3, label=f"Burn-in cutoff (iter {burn})")
    ax.set_xlim(0, lnprob.shape[1] - 1)
    ax.set_xlabel("MCMC Iteration")
    ax.set_ylabel(r"$\ln P(\theta \mid \mathrm{data})$")
    ax.set_title(f"ESPEI Bayesian MCMC Convergence ({trace.shape[0]} Walkers, {trace.shape[2]} Parameters)")
    ax.legend(loc="lower right")
    fig.tight_layout()
    lnprob_out = figures_dir / "mcmc_lnprob_trace.png"
    fig.savefig(lnprob_out)
    plt.close(fig)
    print(f"[PLOT] Saved MCMC convergence plot to {lnprob_out}")

    # 2. Focused 6-parameter corner plot (enthalpies scaled to kJ/mol for readability)
    flat = trace[:, burn:, :].reshape(-1, trace.shape[2])
    key_syms = ["VV0012", "VV0013", "VV0004", "VV0016", "VV0002", "VV0017"]
    key_idx = [symbols.index(s) for s in key_syms if s in symbols]
    corner_labels_map = {
        "VV0012": r"$^0L^{\mathrm{liq}}_H$ (kJ/mol)",
        "VV0013": r"$^0L^{\mathrm{liq}}_S$ (J/mol·K)",
        "VV0004": r"$\Delta_f H^{\beta}$ (kJ/mol-f.u.)",
        "VV0016": r"$-\Delta_f S^{\beta}$ (J/mol-f.u.·K)",
        "VV0002": r"$\Delta_f H^{\gamma}_{\mathrm{Mg:Mg:Al}}$ (kJ/mol-f.u.)",
        "VV0017": r"$-\Delta_f S^{\gamma}_{\mathrm{Mg:Mg:Al}}$ (J/mol-f.u.·K)",
    }
    enthalpy_syms = {"VV0012", "VV0004", "VV0002"}
    corner_data = flat[:, key_idx].copy()
    key_labels = []
    for col_i, idx in enumerate(key_idx):
        sym = symbols[idx]
        if sym in enthalpy_syms:
            corner_data[:, col_i] /= 1000.0
        key_labels.append(corner_labels_map.get(sym, sym))

    cfig = corner.corner(
        corner_data,
        labels=key_labels,
        quantiles=[0.16, 0.50, 0.84],
        show_titles=True,
        title_fmt=".2f",
        max_n_ticks=4,
        color=TOL["blue"],
        title_kwargs={"fontsize": 9.5},
        label_kwargs={"fontsize": 10},
    )
    corner_out = figures_dir / "mcmc_corner_plot.png"
    cfig.savefig(corner_out, dpi=600)
    plt.close(cfig)
    print(f"[PLOT] Saved 6-parameter MCMC corner plot to {corner_out}")
    
    # 3. Export posterior summary CSV for all 19 VV parameters
    init_vals: Dict[str, float] = {}
    if init_db_path.exists():
        db_init = Database(str(init_db_path))
        for s in symbols:
            try:
                init_vals[s] = float(db_init.symbols[s])
            except Exception:
                init_vals[s] = float("nan")

    csv_out = output_dir / "posterior_parameter_summary.csv"
    with csv_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["symbol", "init_value", "map_value", "posterior_p16", "posterior_median", "posterior_p84"])
        for k, s in enumerate(symbols):
            p16, p50, p84 = np.percentile(flat[:, k], [16, 50, 84])
            writer.writerow([
                s,
                f"{init_vals.get(s, float('nan')):.4f}",
                f"{float(trace[bi, bj, k]):.4f}",
                f"{p16:.4f}",
                f"{p50:.4f}",
                f"{p84:.4f}",
            ])
    print(f"[DATA] Saved 19-parameter posterior table to {csv_out}")


def extract_invariants(tdb_path: Path, out_json: Path) -> Dict[str, dict]:
    """Compute key Al-Mg invariant & congruent reactions via bisection to 0.1 K."""
    from pycalphad import Database, equilibrium
    import pycalphad.variables as v

    db = Database(str(tdb_path))
    comps = ["AL", "MG", "VA"]
    phases = list(db.phases.keys())

    def eq_phases(x_mg: float, temp: float) -> Dict[str, Tuple[float, float]]:
        eq = equilibrium(db, comps, phases, {v.X("MG"): x_mg, v.T: temp, v.P: 101325, v.N: 1})
        p_arr = np.atleast_1d(eq.Phase.values.squeeze())
        f_arr = np.atleast_1d(eq.NP.values.squeeze())
        x_arr = np.atleast_1d(eq.X.sel(component="MG").values.squeeze())
        out: Dict[str, Tuple[float, float]] = {}
        for p, f, x in zip(p_arr, f_arr, x_arr):
            ps = str(p)
            if ps and np.isfinite(f) and f > 1e-4:
                out[ps] = (float(f), float(x))
        return out

    def bisect_liquid_onset(x_mg: float, t_lo: float, t_hi: float, tol: float = 0.1) -> float:
        lo, hi = t_lo, t_hi
        for _ in range(14):
            if hi - lo <= tol:
                break
            mid = 0.5 * (lo + hi)
            if "LIQUID" in eq_phases(x_mg, mid):
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    results: Dict[str, dict] = {}

    # 1. Al-rich eutectic: LIQUID = FCC_A1 + AL3MG2
    t_e1 = bisect_liquid_onset(0.28, 650.0, 760.0)
    below1 = eq_phases(0.28, t_e1 - 0.5)
    above1 = eq_phases(0.28, t_e1 + 0.5)
    results["Eutectic_Al_rich (L = FCC_A1 + AL3MG2)"] = {
        "T_K": round(t_e1, 1),
        "T_C": round(t_e1 - 273.15, 1),
        "xMg_FCC_A1": round(below1["FCC_A1"][1] * 100, 2) if "FCC_A1" in below1 else None,
        "xMg_LIQUID": round(above1["LIQUID"][1] * 100, 2) if "LIQUID" in above1 else None,
        "xMg_AL3MG2": 40.0,
        "ref_Zhong2005_K": 725.1,
        "ref_Murray1982_K": 723.15,
    }

    # 2. Congruent melting of AL3MG2 (beta)
    t_b = bisect_liquid_onset(0.40, 680.0, 760.0)
    results["Congruent_AL3MG2 (L = AL3MG2)"] = {
        "T_K": round(t_b, 1),
        "T_C": round(t_b - 273.15, 1),
        "xMg_at_pct": 40.0,
        "ref_Zhong2005_K": 725.7,
        "ref_Murray1982_K": 724.15,
    }

    # 3. Central eutectic: LIQUID = AL3MG2 + AL12MG17
    t_e2 = bisect_liquid_onset(0.43, 680.0, 760.0)
    below2 = eq_phases(0.43, t_e2 - 0.5)
    above2 = eq_phases(0.43, t_e2 + 0.5)
    results["Eutectic_Central (L = AL3MG2 + AL12MG17)"] = {
        "T_K": round(t_e2, 1),
        "T_C": round(t_e2 - 273.15, 1),
        "xMg_AL3MG2": 40.0,
        "xMg_LIQUID": round(above2["LIQUID"][1] * 100, 2) if "LIQUID" in above2 else None,
        "xMg_AL12MG17": round(below2["AL12MG17"][1] * 100, 2) if "AL12MG17" in below2 else None,
        "ref_Zhong2005_K": 725.0,
        "ref_Murray1982_K": 723.15,
    }

    # 4. Congruent melting of AL12MG17 (gamma)
    best_t_g, best_x_g = 0.0, 0.54
    for xg in np.linspace(0.49, 0.59, 11):
        tg = bisect_liquid_onset(float(xg), 700.0, 780.0)
        if tg > best_t_g:
            best_t_g, best_x_g = tg, float(xg)
    results["Congruent_AL12MG17 (L = AL12MG17)"] = {
        "T_K": round(best_t_g, 1),
        "T_C": round(best_t_g - 273.15, 1),
        "xMg_at_pct": round(best_x_g * 100, 1),
        "ref_Zhong2005_K": 735.0,
        "ref_Murray1982_K": 728.15,
    }

    # 5. Mg-rich eutectic: LIQUID = AL12MG17 + HCP_A3
    t_e3 = bisect_liquid_onset(0.74, 650.0, 750.0)
    below3 = eq_phases(0.74, t_e3 - 0.5)
    above3 = eq_phases(0.78, t_e3 + 0.5)
    results["Eutectic_Mg_rich (L = AL12MG17 + HCP_A3)"] = {
        "T_K": round(t_e3, 1),
        "T_C": round(t_e3 - 273.15, 1),
        "xMg_AL12MG17": round(below3["AL12MG17"][1] * 100, 2) if "AL12MG17" in below3 else None,
        "xMg_LIQUID": round(above3["LIQUID"][1] * 100, 2) if "LIQUID" in above3 else None,
        "xMg_HCP_A3": round(below3["HCP_A3"][1] * 100, 2) if "HCP_A3" in below3 else None,
        "ref_Zhong2005_K": 712.1,
        "ref_Murray1982_K": 710.15,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"[DATA] Saved calculated invariant reactions to {out_json}\n")
    print("=== Calculated Al-Mg Invariant Reactions (MAP) ===")
    for name, info in results.items():
        print(f"  {name}: T = {info['T_K']} K ({info['T_C']} C) | Zhong2005 = {info['ref_Zhong2005_K']} K | {info}")
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate publication plots, UQ bands, and invariants for Al-Mg CALPHAD.")
    parser.add_argument("--tdb", type=Path, default=Path("output/al_mg_mcmc.tdb"), help="Input TDB path.")
    parser.add_argument("--init-tdb", type=Path, default=Path("output/al_mg_init.tdb"), help="Initial TDB path for parameter comparison.")
    parser.add_argument("--datasets", type=Path, default=Path("datasets"), help="ESPEI JSON datasets directory.")
    parser.add_argument("--figures", type=Path, default=Path("figures"), help="Output directory for figures.")
    parser.add_argument("--output", type=Path, default=Path("output"), help="Output directory for tables/JSON.")
    parser.add_argument("--trace", type=Path, default=Path("output/trace.npy"), help="MCMC trace.npy path.")
    parser.add_argument("--lnprob", type=Path, default=Path("output/lnprob.npy"), help="MCMC lnprob.npy path.")
    parser.add_argument("--burn", type=int, default=50, help="MCMC burn-in iterations to discard.")
    parser.add_argument("--uq-samples", type=int, default=12, help="Number of posterior phase diagrams for UQ overlay.")
    args = parser.parse_args()

    if not args.tdb.exists():
        print(f"ERROR: TDB file not found: {args.tdb}")
        return 1

    apply_pub_style()

    trace: Optional[np.ndarray] = None
    lnprob: Optional[np.ndarray] = None
    symbols: Optional[List[str]] = None

    if args.trace.exists() and args.lnprob.exists():
        from pycalphad import Database
        from espei.utils import database_symbols_to_fit

        trace = np.load(args.trace)
        lnprob = np.load(args.lnprob)
        symbols = database_symbols_to_fit(Database(str(args.tdb)))
        if trace.shape[2] != len(symbols):
            print(f"[WARN] trace param count ({trace.shape[2]}) != TDB VV count ({len(symbols)}); disabling UQ.")
            trace, lnprob, symbols = None, None, None

    plot_phase_diagram_uq(
        args.tdb,
        args.datasets,
        args.figures / "al_mg_phase_diagram_uq.png",
        trace=trace,
        symbols=symbols,
        burn=args.burn,
        uq_draws=args.uq_samples,
    )
    plot_thermochemical_panel(
        args.tdb,
        args.datasets,
        args.figures / "al_mg_thermochemical_validation.png",
        trace=trace,
        symbols=symbols,
        burn=args.burn,
        uq_draws=40,
    )
    if trace is not None and lnprob is not None and symbols is not None:
        plot_mcmc_diagnostics(
            trace,
            lnprob,
            symbols,
            args.init_tdb,
            args.figures,
            args.output,
            burn=args.burn,
        )
    extract_invariants(args.tdb, args.output / "invariant_reactions.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())