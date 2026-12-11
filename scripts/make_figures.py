"""Regenerate every report figure and every quoted number.

    python scripts/make_figures.py

Writes figures/*.pdf (3.4 in wide, one REVTeX column) and results/summary.json.
Takes a few minutes, nearly all of it in the Monte Carlo grid. The output is
deterministic: rerunning gives identical files. Exits with an error if the Monte
Carlo disagrees with the analytic variance (docs/derivations.md Sec. 12).

Equation and section numbers refer to docs/derivations.md. No physics is defined
here: formulas come from src/theory.py, parameters from src/config.py.
"""

import json
import logging
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)  # timestamp notices when embedding
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from scripts import make_numbers  # noqa: E402
from src import montecarlo, theory
from src.config import (
    DELTA0_GRID,
    ETA_GRID,
    F_GRID,
    LOSS_SPLIT,
    LOSS_SPLIT_BRACKETS,
    N_MC,
    PARAMS,
    R_GRID,
    SEED,
    THETA_GRID,
)

FIG_DIR = ROOT / "figures"
SUMMARY = ROOT / "results" / "summary.json"

WIDTH = 3.4  # in, one column

# Case shown in Fig. 2 and tabulated in Sec. 9
THETA_REF = 0.030  # rad
ETA_REF = 0.7
R_REF = float(theory.r_opt(THETA_REF))  # 1.7533, i.e. 15.2 dB
F_TABLE = np.array([10.0, 30.0, 100.0, 1000.0, 5000.0])  # Hz

# Published LIGO O4 values compared with the model in Sec. 8.2 (Ganapathy et al.,
# Phys. Rev. X 13, 041021 (2023)); efficiencies are lower bounds.
O4_THETA = 0.020  # rad
O4 = {
    "H1": dict(injected_db=16.9, eta=0.63, squeezing_db=4.0, antisqueezing_db=14.4),
    "L1": dict(injected_db=17.0, eta=0.77, squeezing_db=5.8, antisqueezing_db=15.8),
}

INK, GREY = "#191919", "#8a8a8a"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
BLUES = ["#84b9f3", "#519ced", "#257de0", "#1757ac", "#0e3d7e"]  # light to dark
ORANGES = ["#f0a070", "#e07030", "#b04a12", "#6e2c08"]

STYLE = {
    # Computer Modern, to match REVTeX. cmr10 has no Unicode minus sign, so tick
    # labels must go through mathtext.
    "font.family": "serif",
    "font.serif": ["cmr10"],
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7,
    "legend.frameon": False,
    "legend.handlelength": 2.0,
    "legend.labelspacing": 0.3,
    "axes.linewidth": 0.6,
    "lines.linewidth": 1.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "ytick.right": True,
    "xtick.top": True,
    "figure.constrained_layout.use": True,
    "pdf.fonttype": 42,
}


def mrad(theta):
    return f"{theta * 1e3:.0f}"


def panel_label(ax, text, x=0.02, y=0.96, ha="left"):
    ax.text(x, y, f"({text})", transform=ax.transAxes, ha=ha, va="top", fontsize=8)


def save(fig, name):
    """Save at exact size, without a timestamp so that reruns are byte-identical."""
    path = FIG_DIR / name
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)
    print(f"wrote {path.relative_to(ROOT)}")


# ---------------------------------------------------------------------------
# Fig. 1: variance against squeeze factor
# ---------------------------------------------------------------------------


def fig_variance():
    r = np.linspace(R_GRID[0], R_GRID[-1], 601)

    def to_db(V):
        return 10 * np.log10(V)  # relative to shot noise, negative = quieter

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(WIDTH, 4.3), sharex=True)

    for theta, color in zip(THETA_GRID, BLUES):
        ax_a.plot(r, to_db(theory.mean_variance(r, 1.0, theta)), color=color)
        if theta > 0:
            ax_a.plot(theory.r_opt(theta), to_db(theory.v_min(1.0, theta)), "o",
                      color=color, mec="white", mew=0.6, ms=5, zorder=5)
        ax_a.text(r[-1] + 0.05, to_db(theory.mean_variance(r[-1], 1.0, theta)),
                  mrad(theta), va="center", fontsize=7.5)
    ax_a.text(r[-1] + 0.05, 2.2, r"$\theta_{\rm rms}$ (mrad)", ha="right", va="center",
              fontsize=7.5)
    ax_a.text(0.04, 0.06, r"$\eta = 1$", transform=ax_a.transAxes)
    ax_a.set_ylim(-27.5, 4)

    ax_b.axvline(theory.r_opt(THETA_REF), color=GREY, lw=0.8, ls=":")
    ax_b.text(theory.r_opt(THETA_REF) + 0.05, 0.5, r"$r_{\rm opt}$", va="center")
    nudge = {1.0: -0.3, 0.9: 0.1}  # dB, keeps the two lowest labels apart
    for eta, color in zip(ETA_GRID[::-1], ORANGES):
        ax_b.plot(r, to_db(theory.mean_variance(r, eta, THETA_REF)), color=color)
        ax_b.plot(theory.r_opt(THETA_REF), to_db(theory.v_min(eta, THETA_REF)), "o",
                  color=color, mec="white", mew=0.6, ms=5, zorder=5)
        y = to_db(theory.mean_variance(r[-1], eta, THETA_REF)) + nudge.get(float(eta), 0.0)
        ax_b.text(r[-1] + 0.05, y, f"{eta:.1f}", va="center", fontsize=7.5)
    ax_b.text(r[-1] + 0.05, 0.5, r"$\eta$", va="center")
    ax_b.text(0.04, 0.06, rf"$\theta_{{\rm rms}} = {mrad(THETA_REF)}$ mrad",
              transform=ax_b.transAxes)
    ax_b.set_ylim(-13.5, 1.5)
    ax_b.set_xlabel(r"Squeeze factor $r$")

    for ax, label in ((ax_a, "a"), (ax_b, "b")):
        ax.plot([0, r[-1]], [0, 0], color=GREY, lw=0.6, zorder=0)
        ax.set_xlim(0, 3.35)
        ax.set_xticks(np.arange(0, 3.1, 0.5))
        ax.set_ylabel(r"$\langle V \rangle$ (dB re shot noise)")
        panel_label(ax, label)

    ax_a.tick_params(top=False)
    per_unit_r = float(theory.squeezing_db(1.0))
    top = ax_a.secondary_xaxis("top", functions=(theory.squeezing_db, lambda d: d / per_unit_r))
    top.set_xticks(np.arange(0, 30, 5))
    top.set_xlabel("Injected squeezing (dB)")
    save(fig, "fig1_variance.pdf")


# ---------------------------------------------------------------------------
# Fig. 2: strain noise
# ---------------------------------------------------------------------------


def strain_case(f, mode, eta, theta, s=LOSS_SPLIT, r=R_REF):
    """(sqrt(S_h) in 1/sqrt(Hz), improvement in dB over the same detector unsqueezed)."""
    Omega = 2 * np.pi * np.asarray(f)
    eta_inj, eta_ro = theory.loss_split(eta, s)
    reference = theory.strain_psd_unsqueezed(Omega, PARAMS, eta_ro)
    if mode == "none":
        S = reference
    else:
        S = theory.strain_psd(Omega, PARAMS, r, eta_inj, eta_ro, theta, mode=mode)
    return np.sqrt(S), theory.improvement_db(reference, S)


def fig_strain():
    f = F_GRID
    colors = {"none": INK, "FIS": ORANGE, "FDS": BLUE}
    names = {"none": "No squeezing", "FIS": "Freq.-independent", "FDS": "Freq.-dependent"}
    fig, (ax_a, ax_b) = plt.subplots(
        2, 1, figsize=(WIDTH, 4.6), sharex=True, height_ratios=[1.35, 1]
    )

    ax_a.loglog(f, theory.h_sql(2 * np.pi * f, PARAMS), color=GREY, lw=0.8, ls=":")
    for mode, color in colors.items():
        ideal = strain_case(f, mode, 1.0, 0.0)
        real = strain_case(f, mode, ETA_REF, THETA_REF)
        for ax, i in ((ax_a, 0), (ax_b, 1)):
            if mode == "none" and ax is ax_b:
                continue  # zero by definition
            ax.plot(f, ideal[i], color=color, ls=(0, (4, 2)), lw=1.0)
            ax.plot(f, real[i], color=color, lw=1.4)
        if mode != "none":
            edges = [strain_case(f, mode, ETA_REF, THETA_REF, s)[1] for s in LOSS_SPLIT_BRACKETS]
            ax_b.fill_between(f, *edges, color=color, alpha=0.22, lw=0)

    ax_a.set_ylim(2e-25, 3e-21)
    ax_a.set_ylabel(r"Strain noise $\sqrt{S_h}$ (1/$\sqrt{\rm Hz}$)")
    line = matplotlib.lines.Line2D
    handles = [line([], [], color=c, lw=1.4, label=names[m]) for m, c in colors.items()]
    handles += [
        line([], [], color=GREY, lw=1.4,
             label=rf"$\eta = {ETA_REF}$, $\theta_{{\rm rms}} = {mrad(THETA_REF)}$ mrad"),
        line([], [], color=GREY, lw=1.0, ls=(0, (4, 2)), label="Ideal"),
        line([], [], color=GREY, lw=0.8, ls=":", label=r"$h_{\rm SQL}$"),
    ]
    ax_a.legend(handles=handles, loc="upper right")

    ax_b.axhline(0, color=INK, lw=0.6, zorder=0)
    band = matplotlib.patches.Patch(color=GREY, alpha=0.3, lw=0,
                                    label=r"Loss split $0 \leq s \leq 1$")
    ax_b.legend(handles=[band], loc="center right", bbox_to_anchor=(1.0, 0.3))
    ax_b.set_ylim(-18, 18)
    ax_b.set_yticks(np.arange(-15, 16, 5))
    ax_b.set_ylabel("Improvement (dB)")
    ax_b.set_xlabel("Frequency (Hz)")
    ax_b.set_xlim(f[0], f[-1])
    panel_label(ax_a, "a", x=0.02, y=0.10)
    panel_label(ax_b, "b", x=0.98, y=0.12, ha="right")
    save(fig, "fig2_strain.pdf")


# ---------------------------------------------------------------------------
# Fig. 3: Monte Carlo check
# ---------------------------------------------------------------------------


def run_monte_carlo():
    """Full grid with the streams used in tests/test_montecarlo.py; returns arrays (r, eta, theta)."""
    V_hat, sigma = montecarlo.run_grid(R_GRID, ETA_GRID, THETA_GRID, N_MC, SEED)
    V = theory.mean_variance(*np.meshgrid(R_GRID, ETA_GRID, THETA_GRID, indexing="ij"))
    return dict(V_hat=V_hat, sigma=sigma, V=V, z=(V_hat - V) / sigma)


def fig_montecarlo(mc):
    cases = [(1.0, 0.0, BLUE, "o"), (1.0, 0.030, ORANGE, "s"), (0.7, 0.030, AQUA, "^")]
    fine = np.linspace(R_GRID[0], R_GRID[-1], 601)
    step = 4  # every 0.2 in r
    fig, (ax_a, ax_b, ax_c) = plt.subplots(
        3, 1, figsize=(WIDTH, 5.2), height_ratios=[1.6, 1, 1]
    )

    for n, (eta, theta, color, marker) in enumerate(cases):
        j = int(np.flatnonzero(np.isclose(ETA_GRID, eta))[0])
        k = int(np.flatnonzero(np.isclose(THETA_GRID, theta))[0])
        pick = (slice(None, None, step), j, k)
        points = dict(fmt=marker, color=color, ms=3.2, mew=0, elinewidth=0.8, capsize=1.5,
                      capthick=0.6)
        ax_a.semilogy(fine, theory.mean_variance(fine, eta, theta), color=color, lw=1.0)
        ax_a.errorbar(R_GRID[::step], mc["V_hat"][pick], mc["sigma"][pick], **points,
                      label=rf"$\eta = {eta:.1f}$, $\theta_{{\rm rms}} = {mrad(theta)}$ mrad")
        V = mc["V"][pick]
        ax_b.errorbar(R_GRID[::step] + (n - 1) * 0.045, 100 * (mc["V_hat"][pick] / V - 1),
                      100 * mc["sigma"][pick] / V, **points)

    ax_a.set_ylabel(r"$\langle V \rangle$ (shot-noise units)")
    ax_a.legend(loc="lower left", handlelength=1.2)
    ax_a.tick_params(labelbottom=False)
    ax_b.axhline(0, color=GREY, lw=0.6, zorder=0)
    ax_b.set_ylabel(r"$\hat{V}/\langle V \rangle - 1$ (%)")
    ax_b.set_xlabel(r"Squeeze factor $r$")
    for ax in (ax_a, ax_b):
        ax.set_xlim(-0.1, 3.1)

    z = mc["z"].ravel()
    x = np.linspace(-4.5, 4.5, 300)
    ax_c.hist(z, bins=np.linspace(-4.5, 4.5, 37), density=True, color="#b6d5f8", ec="white",
              lw=0.4, label=f"{z.size} grid points")
    ax_c.plot(x, np.exp(-(x**2) / 2) / np.sqrt(2 * np.pi), color=INK, lw=1.0,
              label=r"$\mathcal{N}(0, 1)$")
    ax_c.set_xlim(-4.5, 4.5)
    ax_c.set_ylim(0, 0.5)
    ax_c.set_xlabel(r"Normalized residual $z = (\hat{V} - \langle V \rangle)/\hat{\sigma}$")
    ax_c.set_ylabel("Density")
    ax_c.legend(loc="upper right")

    panel_label(ax_a, "a", x=0.98, ha="right")
    panel_label(ax_b, "b")
    panel_label(ax_c, "c")
    save(fig, "fig3_montecarlo.pdf")


# ---------------------------------------------------------------------------
# results/summary.json
# ---------------------------------------------------------------------------


def optimum_row(eta, theta, delta0=0.0):
    r = float(theory.r_opt(theta, delta0))
    v = float(theory.v_min(eta, theta, delta0))
    finite = np.isfinite(r)  # no finite optimum without any angle error: null
    return {
        "eta": float(eta),
        "theta_mrad": round(float(theta) * 1e3, 6),
        "delta0_mrad": round(float(delta0) * 1e3, 6),
        "r_opt": r if finite else None,
        "injected_squeezing_db": float(theory.squeezing_db(r)) if finite else None,
        "v_min": v,
        "observed_reduction_db": float(theory.improvement_db(1.0, v)) if v > 0 else None,
    }


def strain_rows():
    cases = [("none", 1.0, 0.0, LOSS_SPLIT)]
    cases += [("none", ETA_REF, 0.0, s) for s in (0.0, 0.5, 1.0)]
    for mode in ("FIS", "FDS"):
        for theta in (0.0, THETA_REF):
            cases.append((mode, 1.0, theta, LOSS_SPLIT))
            cases += [(mode, ETA_REF, theta, s) for s in (0.0, 0.5, 1.0)]
    rows = []
    for mode, eta, theta, s in cases:
        asd, gain = strain_case(F_TABLE, mode, eta, theta, s)
        rows.append({
            "mode": mode,
            "r": 0.0 if mode == "none" else R_REF,
            "eta": eta,
            "s": s,
            "theta_mrad": None if mode == "none" else theta * 1e3,
            "sqrt_Sh_per_rtHz": asd.tolist(),
            "improvement_db": gain.tolist(),
        })
    return rows


def fis_crossover(theta, eta=ETA_REF, s=LOSS_SPLIT):
    """Frequency above which FIS lowers the noise. Independent of eta and s, by (9.6b)."""
    f = brentq(lambda f: strain_case(f, "FIS", eta, theta, s)[1], 50.0, 1000.0, xtol=1e-9)
    return {"f_hz": f, "r": R_REF, "eta": float(eta), "s": float(s), "theta_mrad": theta * 1e3}


def fis_crossover_invariance(theta):
    """The crossover for every eta on the grid and s in {0, 0.5, 1}: its spread should be ~0."""
    rows = [fis_crossover(theta, eta, s) for eta in ETA_GRID for s in (0.0, 0.5, 1.0)]
    f = [row["f_hz"] for row in rows]
    return {"theta_mrad": theta * 1e3, "f_hz_min": min(f), "f_hz_max": max(f),
            "f_hz_spread": max(f) - min(f), "cases": rows}


def loss_split_spread(f_hz, theta):
    """Improvement (dB) with all loss at readout (s = 0) minus all at injection (s = 1), Fig. 2 case."""
    out = {"f_hz": f_hz, "eta": ETA_REF, "theta_mrad": theta * 1e3}
    for mode in ("FIS", "FDS"):
        g0, g1 = (float(strain_case(f_hz, mode, ETA_REF, theta, s)[1]) for s in (0.0, 1.0))
        out[mode] = {"improvement_db_s0": g0, "improvement_db_s1": g1, "spread_db": g0 - g1}
    return out


def o4_row(values):
    r = values["injected_db"] / float(theory.squeezing_db(1.0))
    squeezed = theory.mean_variance(r, values["eta"], O4_THETA)
    antisqueezed = theory.mean_variance(r, values["eta"], O4_THETA, np.pi / 2)
    return {
        "injected_squeezing_db": values["injected_db"],
        "r": r,
        "eta_lower_bound": values["eta"],
        "theta_mrad": O4_THETA * 1e3,
        "model_squeezing_db": float(theory.improvement_db(1.0, squeezed)),
        "measured_squeezing_db": values["squeezing_db"],
        "model_antisqueezing_db": float(-theory.improvement_db(1.0, antisqueezed)),
        "measured_antisqueezing_db": values["antisqueezing_db"],
    }


def monte_carlo_summary(mc):
    """The two agreement checks of Sec. 12."""
    z = mc["z"].ravel()
    n = z.size
    out = {
        "n_grid_points": n,
        "samples_per_point": N_MC,
        "seed": SEED,
        "max_abs_z": float(np.abs(z).max()),
        "max_abs_z_limit": 5.0,
        "mean_z": float(z.mean()),
        "mean_z_limit": 4 / np.sqrt(n),
        "std_z": float(z.std(ddof=1)),
        "std_z_minus_1_limit": 4 / np.sqrt(2 * n),
        "max_relative_standard_error": float((mc["sigma"] / mc["V"]).max()),
        "max_abs_relative_deviation": float(np.abs(mc["V_hat"] / mc["V"] - 1).max()),
    }
    out["passed"] = bool(
        out["max_abs_z"] < out["max_abs_z_limit"]
        and abs(out["mean_z"]) < out["mean_z_limit"]
        and abs(out["std_z"] - 1) < out["std_z_minus_1_limit"]
    )
    return out


def build_summary(mc):
    i_sql = float(theory.i_sql(PARAMS))
    unity = brentq(lambda f: theory.kappa(2 * np.pi * f, PARAMS) - 1, 1.0, 1e4, xtol=1e-9)
    return {
        "parameters": {
            "arm_length_m": PARAMS.L,
            "test_mass_kg": PARAMS.m,
            "wavelength_m": PARAMS.wavelength,
            "arm_half_bandwidth_hz": PARAMS.gamma / (2 * np.pi),
            "input_power_over_I_SQL": PARAMS.power_ratio,
            "I_SQL_W": i_sql,
            "input_mirror_transmissivity": float(theory.mirror_transmissivity(PARAMS)),
            "arm_power_W": float(theory.arm_power(PARAMS)),
            "loss_split_s": LOSS_SPLIT,
        },
        "optimum": [optimum_row(eta, theta) for theta in THETA_GRID for eta in ETA_GRID],
        "static_offset": [
            optimum_row(eta, 0.020, d0) for d0 in DELTA0_GRID for eta in (1.0, 0.7)
        ],
        "ligo_o4": {
            "note": "Consistency check only: the efficiencies were inferred with a similar model.",
            **{name: o4_row(values) for name, values in O4.items()},
        },
        "strain": {
            "f_hz": F_TABLE.tolist(),
            "kappa": theory.kappa(2 * np.pi * F_TABLE, PARAMS).tolist(),
            "h_sql_per_rtHz": theory.h_sql(2 * np.pi * F_TABLE, PARAMS).tolist(),
            "kappa_unity_hz": unity,
            "fis_crossover": [fis_crossover(theta) for theta in (0.0, THETA_REF)],
            "fis_crossover_invariance": fis_crossover_invariance(THETA_REF),
            "loss_split_spread_10hz": loss_split_spread(10.0, THETA_REF),
            "cases": strain_rows(),
        },
        "monte_carlo": monte_carlo_summary(mc),
    }


def main():
    plt.rcParams.update(STYLE)
    FIG_DIR.mkdir(exist_ok=True)
    SUMMARY.parent.mkdir(exist_ok=True)

    fig_variance()
    fig_strain()
    print("running the Monte Carlo grid (a few minutes)...", flush=True)
    mc = run_monte_carlo()
    fig_montecarlo(mc)

    summary = build_summary(mc)
    with open(SUMMARY, "w", encoding="utf-8", newline="\n") as file:
        json.dump(summary, file, indent=2, allow_nan=False)
        file.write("\n")
    print(f"wrote {SUMMARY.relative_to(ROOT)}")
    make_numbers.main()
    if not summary["monte_carlo"]["passed"]:
        sys.exit("Monte Carlo check FAILED: see monte_carlo in results/summary.json")


if __name__ == "__main__":
    main()
