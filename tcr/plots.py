"""
Q1 Journal Publication Plotting Module (600 DPI PNG + Vector PDF).
Generates all 6 canonical project figures exclusively inside figures/:
1. figures/reactor_schematic.png              - Fig 1: Coupled TCR vs. Boiling-Water CMR Schematic
2. figures/reactor_results.png                - Fig 2: OTP Theoretical Ceiling & PR-EOS Audit
3. figures/tcr_multiphysics_profiles.png      - Fig 3: 6-Panel Multiphysics Axial Profiles
4. figures/comparison_coupled_vs_conventional.png - Fig 4: First-Law Energy, Centerline Safety & Hydraulics Audit
5. figures/nsga2_pareto_front.png             - Fig 5: NSGA-II Pareto Front under Thermodynamic Ceilings
6. figures/sensitivity_analysis.png           - Fig 6: 4-Panel Parametric Sensitivity (incl. h_o +/-30%)
"""

from pathlib import Path
from typing import Any, Dict, Optional
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (registers 3D projection)

# ------------------------------------------------------------------------------
# Global Q1 Publication Styling & Colorblind-Safe Okabe-Ito Palette
# ------------------------------------------------------------------------------
PALETTE = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "amber": "#E69F00",
    "purple": "#CC79A7",
    "charcoal": "#333333",
    "skyblue": "#56B4E9",
    "crimson": "#B22222",
    "gray": "#7F7F7F",
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 1.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.fontsize": 9.0,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 4.5,
    "ytick.major.size": 4.5,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "grid.linewidth": 0.7,
    "legend.framealpha": 0.92,
    "legend.edgecolor": "#CCCCCC",
})


def _save_pub_figure(fig: plt.Figure, out_path: str) -> None:
    """
    Save figure at 600 DPI PNG to out_path AND save a matching vector PDF under figures/.
    """
    out_p = Path(out_path)
    if str(out_p.parent) not in ("", "."):
        out_p.parent.mkdir(parents=True, exist_ok=True)

    fig.savefig(str(out_p), dpi=600, bbox_inches="tight", facecolor="white")

    fig_dir = out_p.parent if str(out_p.parent) not in ("", ".") else Path("figures")
    fig_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = fig_dir / f"{out_p.stem}.pdf"
    fig.savefig(str(pdf_path), format="pdf", bbox_inches="tight", facecolor="white")

    plt.close(fig)


def _style_2d_ax(ax: plt.Axes, grid: bool = True) -> None:
    """Apply consistent Q1 2D axes styling."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(True, linestyle="--", alpha=0.25, linewidth=0.7)


def _style_twinx(ax_right: plt.Axes) -> None:
    """Ensure right spine is visible and top spine stays hidden on twinx axes."""
    ax_right.spines["top"].set_visible(False)
    ax_right.spines["left"].set_visible(False)
    ax_right.spines["right"].set_visible(True)
    ax_right.spines["right"].set_edgecolor("#333333")
    ax_right.spines["right"].set_linewidth(1.0)


def _extract_sol_fields(sol: Any) -> Dict[str, Any]:
    """Safely extract tube and shell arrays regardless of 3- vs 4-species shell state vector."""
    y = np.asarray(sol.y, dtype=float)
    z = np.asarray(sol.t, dtype=float)
    n_states = y.shape[0]
    F_exo = y[0:7, :]
    denom_cox = max(float(F_exo[1, 0] + F_exo[2, 0]), 1e-15)
    yield_net_pct = (F_exo[3, :] - F_exo[3, 0]) / denom_cox * 100.0
    X_CO2_pct = (F_exo[1, 0] - F_exo[1, :]) / max(float(F_exo[1, 0]), 1e-15) * 100.0

    if n_states < 14:
        T_exo = y[7, :]
        P_exo = y[8, :]
        return {
            "is_conv": True,
            "z": z,
            "F_exo": F_exo,
            "T_exo": T_exo,
            "P_exo": P_exo,
            "F_endo": None,
            "T_endo": None,
            "P_endo": None,
            "yield_net_pct": yield_net_pct,
            "X_CO2_pct": X_CO2_pct,
        }

    len_endo = n_states - 11
    return {
        "is_conv": False,
        "z": z,
        "F_exo": F_exo,
        "T_exo": y[7 + len_endo, :],
        "P_exo": y[9 + len_endo, :],
        "F_endo": y[7:7 + len_endo, :],
        "T_endo": y[8 + len_endo, :],
        "P_endo": y[10 + len_endo, :],
        "yield_net_pct": yield_net_pct,
        "X_CO2_pct": X_CO2_pct,
    }


def _calc_shell_conv_and_dp(fields: Dict[str, Any], is_counter: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Compute shell C6H12 conversion (%) and cumulative shell pressure drop dP(z) (bar)."""
    F_endo = fields["F_endo"]
    P_endo = fields["P_endo"]
    if is_counter:
        ch_in = max(float(F_endo[0, -1]), 1e-15)
        X_CH = np.clip((ch_in - F_endo[0, :]) / ch_in * 100.0, 0.0, 100.0)
        dP_shell_bar = (P_endo[-1] - P_endo) / 1e5
    else:
        ch_in = max(float(F_endo[0, 0]), 1e-15)
        X_CH = np.clip((ch_in - F_endo[0, :]) / ch_in * 100.0, 0.0, 100.0)
        dP_shell_bar = (P_endo[0] - P_endo) / 1e5
    return X_CH, dP_shell_bar


# ------------------------------------------------------------------------------
# FIGURE 1: Vector Process & Boundary Schematic (TCR vs. CMR)
# ------------------------------------------------------------------------------
def plot_reactor_schematic(
    out_path: str = "figures/reactor_schematic.png",
    results_dict: Optional[Dict[str, Any]] = None,
    cfg: Optional[Any] = None,
) -> None:
    """
    Figure 1 (1x2 vector schematic):
      (a) Thermally Coupled Reactor (TCR) Shell-and-Tube Unit Cell
      (b) Conventional Boiling-Water Reactor (CMR) & Modeling Boundaries
    Reads reactor dimensions, operating parameters, steam credit, and ASME allowable stress
    dynamically from results_dict and cfg when provided (zero stale hardcoded values).
    Saves 600 DPI PNG + vector PDF inside figures/.
    """
    from .config import load_config
    from .geometry import ReactorGeometry
    from .metrics import calc_mechanical_hoop_stress

    res = results_dict or {}
    if cfg is None:
        try:
            cfg = load_config("config.yaml")
        except Exception:
            cfg = None

    D_in_mm = cfg.geometry.D_in * 1000.0 if cfg else 38.0
    D_out_mm = cfg.geometry.D_out * 1000.0 if cfg else 42.0
    L_m = cfg.geometry.L if cfg else 7.022
    N_tubes = cfg.geometry.N_tubes if cfg else 2962
    Kw_val = cfg.geometry.Kw if cfg else 48.0
    eps_sh = cfg.cat_shell.eps if cfg else 0.40
    eta_exo_val = cfg.cat_tube.eta if cfg else 0.35
    F_exo_0 = cfg.feed_tube.F_total0 if cfg else 0.640
    P_exo_bar = cfg.feed_tube.P0 / 1e5 if cfg else 76.98
    h_cool_val = cfg.transport.h_cool if cfg else 6000.0
    y_ch_in_pct = cfg.feed_shell.y0[0] * 100.0 if cfg else 95.0
    y_h2_in_pct = cfg.feed_shell.y0[2] * 100.0 if cfg and len(cfg.feed_shell.y0) > 2 else 5.0
    p_endo_bounds = cfg.optimization.bounds.get("P_endo_0", [2.0e5, 3.0e5]) if cfg else [2.0e5, 3.0e5]
    p_lo_bar, p_hi_bar = float(p_endo_bounds[0]) / 1e5, float(p_endo_bounds[1]) / 1e5
    alpha_pic = cfg.solver.picard_alpha if cfg else 0.70
    rtol_val = cfg.solver.rtol if cfg else 1e-7
    atol_val = cfg.solver.atol if cfg else 1e-9
    z_pts = cfg.solver.z_points if cfg else 300
    dT_pinch = res.get("battery_limit_energy", {}).get("dT_pinch_K", 15.0)

    cmr_opt_blk = res.get("conventional_optimized", {})
    q_steam_opt = cmr_opt_blk.get("cmr_steam_credit_MW")
    knee_blk = res.get("tcr_nsga2_optimum", {})
    s_allow_val = knee_blk.get("hoop_stress", {}).get("S_allow_MPa")
    if s_allow_val is None and cfg is not None:
        s_allow_val = calc_mechanical_hoop_stress(ReactorGeometry(cfg.geometry), cfg.feed_tube.P0, 0.0)["S_allow_MPa"]
    elif s_allow_val is None:
        s_allow_val = 123.0
    c_ratio = res.get("countercurrent_baseline", {}).get("heat_capacity_ratio_C", 0.340)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.2))
    for ax in (ax1, ax2):
        ax.set_xlim(-0.2, 10.2)
        ax.set_ylim(0, 8.8)
        ax.axis("off")

    # ==========================================================================
    # Panel (a): Thermally Coupled Reactor (TCR)
    # ==========================================================================
    ax1.text(
        -0.1, 8.45,
        "(a) Thermally Coupled Reactor (TCR) Unit Cell",
        fontsize=11.8, fontweight="bold", color=PALETTE["charcoal"], ha="left", va="center"
    )

    shell_top = FancyBboxPatch(
        (2.1, 5.18), 5.8, 1.62, boxstyle="round,pad=0.04,rounding_size=0.12",
        facecolor="#FFF3E0", edgecolor=PALETTE["vermilion"], linewidth=1.6, zorder=1
    )
    shell_bot = FancyBboxPatch(
        (2.1, 2.28), 5.8, 1.62, boxstyle="round,pad=0.04,rounding_size=0.12",
        facecolor="#FFF3E0", edgecolor=PALETTE["vermilion"], linewidth=1.6, zorder=1
    )
    ax1.add_patch(shell_top)
    ax1.add_patch(shell_bot)

    ax1.add_patch(Rectangle((2.1, 5.05), 5.8, 0.13, facecolor="#9AA5B1", edgecolor=PALETTE["charcoal"], lw=0.8, zorder=3))
    ax1.add_patch(Rectangle((2.1, 3.90), 5.8, 0.13, facecolor="#9AA5B1", edgecolor=PALETTE["charcoal"], lw=0.8, zorder=3))

    tube_box = Rectangle((2.1, 4.03), 5.8, 1.02, facecolor="#E3F2FD", edgecolor=PALETTE["blue"], lw=1.4, zorder=2)
    ax1.add_patch(tube_box)

    ax1.text(
        5.0, 4.54,
        r"Exothermic Tube: $\mathrm{Cu/ZnO/Al_2O_3}$" + "\n" +
        rf"$\mathrm{{CO_2/CO + H_2 \rightleftharpoons CH_3OH + H_2O}}$ ($\eta_{{\mathrm{{exo}}}} = {eta_exo_val:.2f}$)",
        ha="center", va="center", fontsize=7.8, fontweight="bold", color=PALETTE["blue"], zorder=4
    )
    ax1.text(
        5.0, 6.14,
        rf"Endothermic Annular Shell: $\mathrm{{Pt/Al_2O_3}}$ ($\varepsilon_{{\mathrm{{shell}}}} = {eps_sh:.2f}$)" + "\n" +
        r"$\mathrm{C_6H_{12} \rightleftharpoons C_6H_6 + 3H_2}$ ($\Delta H_{298}^\circ = +206.07\ \mathrm{kJ/mol}$)",
        ha="center", va="center", fontsize=7.6, fontweight="bold", color=PALETTE["vermilion"], zorder=4
    )
    ax1.text(
        5.0, 3.04,
        rf"SA-213 T22 Wall ($D_{{\mathrm{{in}}}}={D_in_mm:.0f}\ \mathrm{{mm}},\ D_{{\mathrm{{out}}}}={D_out_mm:.0f}\ \mathrm{{mm}},\ K_w={Kw_val:.0f}\ \mathrm{{W/(m\cdot K)}}$)" + "\n" +
        r"Bed-Lifting Check: $\mathcal{R}_{\mathrm{lift}} = \Delta P_{\mathrm{shell}} / P_{\mathrm{bed}} \geq 0.85 \Rightarrow$ Hold-Down Grid",
        ha="center", va="center", fontsize=7.2, color=PALETTE["charcoal"], zorder=4
    )

    for x_q in (3.1, 5.0, 6.9):
        arr_up = FancyArrowPatch((x_q, 4.95), (x_q, 5.42), arrowstyle="-|>", mutation_scale=12, lw=1.5, color=PALETTE["crimson"], zorder=5)
        arr_dn = FancyArrowPatch((x_q, 4.13), (x_q, 3.66), arrowstyle="-|>", mutation_scale=12, lw=1.5, color=PALETTE["crimson"], zorder=5)
        ax1.add_patch(arr_up)
        ax1.add_patch(arr_dn)
    ax1.text(
        5.0, 5.45, r"$q''(z) = U(z)(T_{\mathrm{tube}} - T_{\mathrm{shell}})$",
        ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PALETTE["crimson"],
        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.92), zorder=6
    )

    ax1.add_patch(FancyArrowPatch((1.45, 4.54), (2.06, 4.54), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["blue"], zorder=5))
    ax1.text(
        -0.12, 4.54,
        "Syngas Feed\n" + rf"${F_exo_0:.3f}\ \mathrm{{mol/s}}$" + "\n" + rf"${P_exo_bar:.2f}\ \mathrm{{bar}}$" + "\n" + r"$z = 0$",
        ha="left", va="center", fontsize=7.4, color=PALETTE["blue"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["blue"], lw=0.8, alpha=0.96), zorder=6
    )

    ax1.add_patch(FancyArrowPatch((7.94, 4.54), (8.55, 4.54), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["blue"], zorder=5))
    ax1.text(
        10.12, 4.54,
        "MeOH Product\n" + r"$T_{\mathrm{cl,max}} \leq 535.0\ \mathrm{K}$" + "\n" + rf"$z = L\ ({L_m:.3f}\ \mathrm{{m}})$",
        ha="right", va="center", fontsize=7.4, color=PALETTE["blue"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["blue"], lw=0.8, alpha=0.96), zorder=6
    )

    ax1.add_patch(FancyArrowPatch((0.65, 6.25), (2.06, 6.25), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["vermilion"], zorder=5))
    ax1.add_patch(FancyArrowPatch((7.94, 6.25), (9.35, 6.25), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["vermilion"], zorder=5))
    ax1.text(
        0.95, 7.35,
        "Shell Co-Curr. Inlet:\n" + rf"${y_ch_in_pct:.0f}\%\ \mathrm{{C_6H_{{12}}}}\ /\ {y_h2_in_pct:.0f}\%\ \mathrm{{H_2}}$" + "\n" + rf"$P_{{\mathrm{{endo}},0}} = {p_lo_bar:.1f}\mathrm{{-}}{p_hi_bar:.1f}\ \mathrm{{bar}}$",
        ha="center", va="center", fontsize=7.4, color=PALETTE["vermilion"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["vermilion"], lw=0.8, alpha=0.96), zorder=6
    )
    ax1.text(
        9.05, 7.35,
        "Reformate Exit:\n" + r"$\mathrm{C_6H_6 + C_6H_{12} + H_2}$" + "\n" + r"$P_{\mathrm{shell,out}} \geq 1.15\ \mathrm{bar}$",
        ha="center", va="center", fontsize=7.4, color=PALETTE["vermilion"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["vermilion"], lw=0.8, alpha=0.96), zorder=6
    )

    ax1.add_patch(FancyArrowPatch((7.60, 2.48), (2.40, 2.48), arrowstyle="-|>", mutation_scale=12, lw=1.6, ls="--", color=PALETTE["amber"], zorder=5))
    ax1.text(
        5.0, 1.96,
        rf"Counter-Current Mode ($z: L \rightarrow 0$): Under-Relaxed Picard ($\alpha={alpha_pic:.2f}$, $\mathcal{{C}}={float(c_ratio):.3f}$)",
        ha="center", va="center", fontsize=7.6, color="#A66000", fontweight="bold"
    )

    ax1.text(
        5.0, 0.90,
        "Battery-Limit Accounting: $0.0\\ \\mathrm{kW}$ external reaction cooling; charges $\\mathrm{C_6H_{12}}$ vaporization/preheat,\n"
        r"extractive $\mathrm{C_6}$ distillation reboiler ($1.5\mathrm{-}2.5\ \mathrm{MJ/kg_{C_6}}$), FEHE pinch, CW, and $\mathrm{H_2}$ PSA shaft work.",
        ha="center", va="center", fontsize=7.5, color=PALETTE["charcoal"],
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC", lw=0.9)
    )

    # ==========================================================================
    # Panel (b): Conventional Boiling-Water Methanol Reactor (CMR) & Solver Scope
    # ==========================================================================
    ax2.text(
        -0.1, 8.45,
        "(b) Conventional Boiling-Water Reactor (CMR) & Modeling Scope",
        fontsize=11.8, fontweight="bold", color=PALETTE["charcoal"], ha="left", va="center"
    )

    jacket_top = FancyBboxPatch(
        (2.1, 5.18), 5.8, 1.62, boxstyle="round,pad=0.04,rounding_size=0.12",
        facecolor="#E0F2F1", edgecolor=PALETTE["green"], linewidth=1.6, zorder=1
    )
    jacket_bot = FancyBboxPatch(
        (2.1, 2.28), 5.8, 1.62, boxstyle="round,pad=0.04,rounding_size=0.12",
        facecolor="#E0F2F1", edgecolor=PALETTE["green"], linewidth=1.6, zorder=1
    )
    ax2.add_patch(jacket_top)
    ax2.add_patch(jacket_bot)

    ax2.add_patch(Rectangle((2.1, 5.05), 5.8, 0.13, facecolor="#9AA5B1", edgecolor=PALETTE["charcoal"], lw=0.8, zorder=3))
    ax2.add_patch(Rectangle((2.1, 3.90), 5.8, 0.13, facecolor="#9AA5B1", edgecolor=PALETTE["charcoal"], lw=0.8, zorder=3))
    ax2.add_patch(Rectangle((2.1, 4.03), 5.8, 1.02, facecolor="#E3F2FD", edgecolor=PALETTE["blue"], lw=1.4, zorder=2))

    ax2.text(
        5.0, 4.54,
        rf"Identical Exothermic Tube ($N_{{\mathrm{{tubes}}}} = {N_tubes},\ L = {L_m:.3f}\ \mathrm{{m}}$)" + "\n" +
        rf"VBF (1996) Kinetics ($\eta_{{\mathrm{{exo}}}} = {eta_exo_val:.2f}$), Dynamic Bauer-Schl" + "\u00fcnder " + r"$k_{er}(z)$",
        ha="center", va="center", fontsize=7.3, fontweight="bold", color=PALETTE["blue"], zorder=4
    )
    ax2.text(
        5.0, 6.14,
        rf"Isothermal Boiling-Water Jacket ($T_{{\mathrm{{coolant}}}}$, $h_{{\mathrm{{cool}}}} = {h_cool_val:.0f}\ \mathrm{{W/(m^2\cdot K)}}$)" + "\n" +
        r"Recovers Exportable Medium-Pressure Steam Credit ($-\mathrm{MW}_{\mathrm{th}}$)",
        ha="center", va="center", fontsize=7.4, fontweight="bold", color=PALETTE["green"], zorder=4
    )
    ax2.text(
        5.0, 2.98,
        r"Dixon (1996) $6(Bi+4)/(Bi+3)$ + Li & Finlayson (1977) Film" + "\n" +
        rf"Limit: $T_{{\mathrm{{cl,max}}}} \leq 535.0\ \mathrm{{K}}$ | ASME Lamé $S_{{\mathrm{{allow}}}} = {float(s_allow_val):.1f}\ \mathrm{{MPa}}$",
        ha="center", va="center", fontsize=7.3, color=PALETTE["charcoal"], zorder=4
    )

    for x_q in (3.1, 5.0, 6.9):
        ax2.add_patch(FancyArrowPatch((x_q, 4.95), (x_q, 5.42), arrowstyle="-|>", mutation_scale=12, lw=1.5, color=PALETTE["green"], zorder=5))
        ax2.add_patch(FancyArrowPatch((x_q, 4.13), (x_q, 3.66), arrowstyle="-|>", mutation_scale=12, lw=1.5, color=PALETTE["green"], zorder=5))

    ax2.add_patch(FancyArrowPatch((1.45, 4.54), (2.06, 4.54), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["blue"], zorder=5))
    ax2.text(
        -0.12, 4.54,
        "Locked Syngas\n" + rf"${F_exo_0:.3f}\ \mathrm{{mol/s}}$" + "\n" + rf"${P_exo_bar:.2f}\ \mathrm{{bar}}$" + "\n" + r"$(T_{\mathrm{exo},0},\ T_{\mathrm{cool}})$",
        ha="left", va="center", fontsize=7.4, color=PALETTE["blue"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["blue"], lw=0.8, alpha=0.96), zorder=6
    )

    ax2.add_patch(FancyArrowPatch((7.94, 4.54), (8.55, 4.54), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["blue"], zorder=5))
    ax2.text(
        10.12, 4.54,
        "MeOH Effluent\n" + r"Flash @ $308.15\ \mathrm{K}$" + "\n" + "FEHE Pinch\n" + rf"($\Delta T_{{\min}}={float(dT_pinch):.0f}\ \mathrm{{K}}$)",
        ha="right", va="center", fontsize=7.4, color=PALETTE["blue"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["blue"], lw=0.8, alpha=0.96), zorder=6
    )

    ax2.add_patch(FancyArrowPatch((5.0, 6.84), (5.0, 7.50), arrowstyle="-|>", mutation_scale=13, lw=2.0, color=PALETTE["green"], zorder=5))
    steam_lbl = (
        rf"Exportable MP Steam Credit ($Q_{{\mathrm{{wall}}}} = {float(q_steam_opt):.2f}\ \mathrm{{MW}}_{{\mathrm{{th}}}}$ at Opt.)"
        if q_steam_opt is not None
        else r"Exportable MP Steam Credit ($Q_{\mathrm{wall}}$ at Opt. CMR)"
    )
    ax2.text(
        5.0, 7.72,
        steam_lbl,
        ha="center", va="center", fontsize=7.8, color=PALETTE["green"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=PALETTE["green"], lw=0.8, alpha=0.96), zorder=6
    )

    ax2.text(
        5.0, 1.05,
        "Numerical & Optimization Architecture:\n"
        f"• IVP (CMR & Co-Curr.): Radau IIA ($r_{{\\mathrm{{tol}}}}={rtol_val:.0e}$, $a_{{\\mathrm{{tol}}}}={atol_val:.0e}$, {z_pts} nodes)\n"
        "• Counter-Curr. BVP: Picard ($\\Delta T<10^{-3}\\ \\mathrm{K}$, $\\Delta F/F<10^{-6}$, $\\Delta P<1\\ \\mathrm{Pa}$) + collocation check\n"
        "• Ceilings & Audits: 5-node L-BFGS-B OTP | NSGA-II Pareto | Dual PR-EOS ($k_{ij}=0.0$)",
        ha="center", va="center", fontsize=7.4, color=PALETTE["charcoal"],
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC", lw=0.9)
    )

    fig.tight_layout(pad=0.8)
    _save_pub_figure(fig, out_path)


# ------------------------------------------------------------------------------
# FIGURE 2: Hero Figure — OTP Ceiling & PR-EOS Audit
# ------------------------------------------------------------------------------
def plot_reactor_results(
    sol_co: Any,
    geom: Any,
    otp_audit: Optional[Dict[str, Any]] = None,
    metrics_dict: Optional[Dict[str, Any]] = None,
    sol_cmr_opt: Optional[Any] = None,
    sol_knee: Optional[Any] = None,
    out_path: str = "figures/reactor_results.png",
) -> None:
    """
    Figure 2 (1x2):
      (a) Optimal Temperature Profiles T*(z) vs. Realizable Reactors
      (b) Thermodynamic Yield Ceiling & PR-EOS Audit Ladder
    Gracefully falls back to standalone co-current profiles if otp_audit is None.
    """
    if otp_audit is None:
        # Backwards-compatible standalone fallback when called without otp_audit
        f_co = _extract_sol_fields(sol_co)
        z = f_co["z"]
        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))
        ax = axes[0]
        _style_2d_ax(ax)
        ax.plot(z, f_co["T_exo"], "-", color=PALETTE["blue"], lw=2.2, label=r"Tube $T_{\mathrm{exo}}(z)$")
        if not f_co["is_conv"]:
            ax.plot(z, f_co["T_endo"], "--", color=PALETTE["green"], lw=2.2, label=r"Shell $T_{\mathrm{endo}}(z)$")
        ax.axhline(535.0, color=PALETTE["crimson"], ls="--", lw=1.4, label="Cu Sintering Limit (535.0 K)")
        ax.set_xlabel("$z$ (m)")
        ax.set_ylabel("Temperature (K)")
        ax.set_title("(a) Reactor Axial Temperature Profiles", loc="left", pad=8)
        ax.legend(loc="best")

        ax = axes[1]
        _style_2d_ax(ax)
        ax.plot(z, f_co["yield_net_pct"], "-", color=PALETTE["blue"], lw=2.2, label=r"Net $\mathrm{CO}_x$ MeOH Yield")
        if not f_co["is_conv"]:
            x_ch, _ = _calc_shell_conv_and_dp(f_co, is_counter=False)
            ax.plot(z, x_ch, "--", color=PALETTE["vermilion"], lw=2.2, label=r"$\mathrm{C_6H_{12}}$ Conversion")
        ax.set_xlabel("$z$ (m)")
        ax.set_ylabel("Yield / Conversion (%)")
        ax.set_title("(b) Net Methanol Yield & Shell Conversion", loc="left", pad=8)
        ax.legend(loc="best")
        fig.tight_layout()
        _save_pub_figure(fig, out_path)
        return

    otp_035 = otp_audit.get("eta_0.35", {})
    otp_100 = otp_audit.get("eta_1.0", {})
    eos_cmp = otp_audit.get("eos_comparison", {})

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))
    fig.subplots_adjust(wspace=0.30)

    # ── Panel (a): Optimal Temperature Profiles T*(z) vs Realizable Reactors ──
    ax1 = axes[0]
    _style_2d_ax(ax1)
    t_plotted = [535.0]

    nodes_035 = np.asarray(otp_035.get("otp_T_nodes", []), dtype=float)
    if len(nodes_035) > 0:
        z_035 = np.linspace(0.0, float(geom.L), len(nodes_035))
        y_035 = otp_035.get("otp_yield_net")
        lbl_035 = (
            rf"5-Node OTP ($\eta_{{\mathrm{{exo}}}}=0.35$, {float(y_035):.2f}%)"
            if y_035 is not None else r"5-Node OTP ($\eta_{\mathrm{exo}}=0.35$)"
        )
        ax1.plot(z_035, nodes_035, "o-", color=PALETTE["amber"], lw=2.3, ms=6.2, label=lbl_035, zorder=4)
        t_plotted.extend(nodes_035.tolist())

    nodes_100 = np.asarray(otp_100.get("otp_T_nodes", []), dtype=float)
    if len(nodes_100) > 0:
        z_100 = np.linspace(0.0, float(geom.L), len(nodes_100))
        y_100 = otp_100.get("otp_yield_net")
        lbl_100 = (
            rf"5-Node OTP ($\eta_{{\mathrm{{exo}}}}=1.00$, {float(y_100):.2f}%)"
            if y_100 is not None else r"5-Node OTP ($\eta_{\mathrm{exo}}=1.00$)"
        )
        ax1.plot(z_100, nodes_100, "s--", color=PALETTE["purple"], lw=2.0, ms=5.5, label=lbl_100, zorder=3)
        t_plotted.extend(nodes_100.tolist())

    if sol_cmr_opt is not None:
        f_cmr_opt = _extract_sol_fields(sol_cmr_opt)
        cmr_y = metrics_dict.get("conventional_optimized", {}).get("yield_net_COx") if metrics_dict else None
        lbl_cmr = (
            f"Optimized CMR ({float(cmr_y):.2f}%)"
            if cmr_y is not None else "Optimized CMR"
        )
        ax1.plot(f_cmr_opt["z"], f_cmr_opt["T_exo"], "-", color=PALETTE["blue"], lw=2.3, label=lbl_cmr, zorder=4)
        t_plotted.extend([float(np.min(f_cmr_opt["T_exo"])), float(np.max(f_cmr_opt["T_exo"]))])

    if sol_knee is not None:
        f_knee = _extract_sol_fields(sol_knee)
        knee_y = metrics_dict.get("tcr_nsga2_optimum", {}).get("yield_net_COx") if metrics_dict else None
        lbl_knee = (
            f"TCR NSGA-II Knee ({float(knee_y):.2f}%)"
            if knee_y is not None else "TCR NSGA-II Knee"
        )
        ax1.plot(f_knee["z"], f_knee["T_exo"], "-.", color=PALETTE["green"], lw=2.3, label=lbl_knee, zorder=5)
        t_plotted.extend([float(np.min(f_knee["T_exo"])), float(np.max(f_knee["T_exo"]))])
    elif sol_co is not None:
        f_co = _extract_sol_fields(sol_co)
        ax1.plot(f_co["z"], f_co["T_exo"], "-.", color=PALETTE["green"], lw=2.2, label="TCR Co-Current Baseline")
        t_plotted.extend([float(np.min(f_co["T_exo"])), float(np.max(f_co["T_exo"]))])

    ax1.axhline(535.0, color=PALETTE["crimson"], ls="--", lw=1.4, label="Cu Sintering Limit (535.0 K)", zorder=2)
    t_min, t_max = min(t_plotted), max(t_plotted)
    ax1.set_xlim(0.0, float(geom.L))
    ax1.set_ylim(t_min - 18.0, max(540.0, t_max + 4.5))
    ax1.set_xlabel("$z$ (m)")
    ax1.set_ylabel(r"$T_{\mathrm{exo}}$ (K)")
    ax1.set_title(r"(a) Optimal Temperature Profiles $T^*(z)$ vs. Reactors", loc="left", pad=8)
    ax1.legend(loc="lower left", ncol=2, frameon=True, fontsize=7.6)

    # ── Panel (b): Thermodynamic Yield Ceiling & PR-EOS Audit Ladder ──
    ax2 = axes[1]
    _style_2d_ax(ax2)

    m = metrics_dict or {}
    cmr_base_y = m.get("conventional_baseline", {}).get("yield_net_COx")
    tcr_knee_y = m.get("tcr_nsga2_optimum", {}).get("yield_net_COx")
    max_meoh_y = m.get("nsga2_pareto_max_meoh", {}).get("yield_net_COx")
    cmr_opt_ideal_y = eos_cmp.get("yield_net_ideal", m.get("conventional_optimized", {}).get("yield_net_COx"))
    best_iso_y = otp_035.get("best_isothermal_yield_net")
    otp_cl_y = otp_035.get("otp_cl_constrained_yield_net")
    otp_ceil_y = otp_035.get("otp_yield_net")

    tcr_knee_eos_y = eos_cmp.get("tcr_knee", {}).get("pr_eos_full_fugacity", {}).get("yield_net_COx")
    cmr_opt_eos_reopt_y = eos_cmp.get("yield_net_real_eos_full_fug_reopt", eos_cmp.get("yield_net_real_eos"))

    ideal_items = []
    if cmr_base_y is not None:
        ideal_items.append(("CMR Baseline (Ideal)", float(cmr_base_y), PALETTE["gray"], ""))
    if tcr_knee_y is not None:
        ideal_items.append(("TCR NSGA-II Knee (Ideal)", float(tcr_knee_y), PALETTE["green"], ""))
    if best_iso_y is not None:
        ideal_items.append((r"Best Isothermal ($\eta=0.35$)", float(best_iso_y), PALETTE["purple"], ""))
    if otp_cl_y is not None:
        ideal_items.append((r"OTP ($T_{\mathrm{cl}}\leq 535\ \mathrm{K}$)", float(otp_cl_y), PALETTE["vermilion"], ""))
    if max_meoh_y is not None:
        ideal_items.append(("Pareto Max-MeOH (Ideal)", float(max_meoh_y), "#40B0A6", ""))
    if cmr_opt_ideal_y is not None:
        ideal_items.append(("CMR Opt. (Ideal Gas)", float(cmr_opt_ideal_y), PALETTE["blue"], ""))
    if otp_ceil_y is not None:
        ideal_items.append((r"Bulk OTP Ceiling ($T_b\leq 535\ \mathrm{K}$)", float(otp_ceil_y), PALETTE["amber"], ""))

    eos_items = []
    if tcr_knee_eos_y is not None:
        eos_items.append((r"TCR Knee (PR-EOS $T_{\mathrm{cl}}\leq 535$)", float(tcr_knee_eos_y), PALETTE["green"], "//"))
    if cmr_opt_eos_reopt_y is not None:
        eos_items.append((r"CMR Opt. (PR-EOS $T_{\mathrm{cl}}\leq 535$)", float(cmr_opt_eos_reopt_y), PALETTE["skyblue"], "//"))

    ladder_items = ideal_items + eos_items
    labels = [item[0] for item in ladder_items]
    values = [item[1] for item in ladder_items]
    colors = [item[2] for item in ladder_items]
    hatches = [item[3] for item in ladder_items]

    # Separate Ideal-Gas ladder from PR-EOS bars by adding a subtle y-offset gap
    n_ideal = len(ideal_items)
    y_pos = np.array([float(i) if i < n_ideal else float(i) + 0.55 for i in range(len(ladder_items))])
    bars = ax2.barh(y_pos, values, height=0.62, color=colors, edgecolor="#222222", linewidth=0.8, zorder=3)
    for bar, h in zip(bars, hatches):
        if h:
            bar.set_hatch(h)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.4)
    ax2.invert_yaxis()

    max_val = max(values) if values else 36.0
    ax2.set_xlim(0.0, max_val * 1.24)
    y_bottom = float(y_pos[-1]) + 0.65 if len(y_pos) > 0 else 8.0
    ax2.set_ylim(y_bottom, -1.75)
    ax2.set_xlabel(r"Net $\mathrm{CO}_x$ Methanol Yield (%)")
    ax2.set_title("(b) Yield Ladder: Ideal-Gas Ceiling vs. PR-EOS", loc="left", pad=8)

    if n_ideal > 0 and len(eos_items) > 0:
        sep_y = float(n_ideal) - 0.22
        ax2.axhline(sep_y, color="#555555", ls="--", lw=1.2, zorder=2)
        ax2.text(
            max_val * 0.02, sep_y - 0.14,
            "Ideal-Gas Kinetics Basis", ha="left", va="bottom", fontsize=7.6, fontweight="bold", color="#444444"
        )
        ax2.text(
            max_val * 0.02, sep_y + 0.18,
            r"Full-Fugacity PR-EOS ($T_{\mathrm{rad,max}} \leq 535\ \mathrm{K}$)",
            ha="left", va="top", fontsize=7.6, fontweight="bold", color="#005588"
        )

    if cmr_opt_ideal_y is not None and n_ideal > 0:
        ax2.plot([float(cmr_opt_ideal_y), float(cmr_opt_ideal_y)], [-0.45, float(n_ideal) - 0.55], color=PALETTE["blue"], ls=":", lw=1.4, zorder=2)

    for bar, val in zip(bars, values):
        ax2.text(
            val + max_val * 0.015,
            bar.get_y() + bar.get_height() / 2.0,
            f"{val:.2f}%",
            va="center",
            ha="left",
            fontsize=8.3,
            fontweight="bold",
            color="#222222",
        )

    # Dynamic callout box (zero hardcoded numbers) in dedicated top whitespace band
    callout_lines = []
    if otp_cl_y is not None and cmr_opt_ideal_y is not None:
        cl_gap = float(cmr_opt_ideal_y) - float(otp_cl_y)
        callout_lines.append(rf"CMR Opt. vs. $T_{{\mathrm{{cl}}}}$-OTP: {cl_gap:+.2f} pp")
    if otp_ceil_y is not None and cmr_opt_ideal_y is not None:
        headroom_pp = float(otp_ceil_y) - float(cmr_opt_ideal_y)
        callout_lines.append(f"Bulk OTP Headroom: {headroom_pp:+.2f} pp")
    if "diff_reopt_vs_ideal_pp" in eos_cmp:
        callout_lines.append(rf"Constrained PR-EOS Shift: {float(eos_cmp['diff_reopt_vs_ideal_pp']):+.2f} pp")
    elif "diff_pct_points" in eos_cmp:
        callout_lines.append(rf"PR-EOS Shift: {float(eos_cmp['diff_pct_points']):+.2f} pp")
    if callout_lines:
        ax2.text(
            0.98,
            0.97,
            "\n".join(callout_lines),
            transform=ax2.transAxes,
            ha="right",
            va="top",
            fontsize=8.0,
            color="#222222",
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8F9FA", edgecolor="#999999", linewidth=0.8),
            zorder=5,
        )

    fig.tight_layout()
    _save_pub_figure(fig, out_path)


# ------------------------------------------------------------------------------
# FIGURE 3: 6-Panel Multiphysics Axial Profiles
# ------------------------------------------------------------------------------
def plot_multiphysics_profiles(
    sol_co: Any,
    sol_ct: Any,
    sol_cv: Any,
    geom: Any,
    sol_knee: Optional[Any] = None,
    sol_cmr_opt: Optional[Any] = None,
    metrics_dict: Optional[Dict[str, Any]] = None,
    rho_b_shell: Optional[float] = None,
    is_knee_counter: Optional[bool] = None,
    cfg: Optional[Any] = None,
    out_path: str = "figures/tcr_multiphysics_profiles.png",
) -> None:
    """
    Figure 3 (2x3 Multiphysics Axial Profiles):
      Comparing Optimized CMR (or baseline CMR fallback), Co-Current Baseline,
      Counter-Current Baseline, and NSGA-II TCR Knee along axial coordinate z:
        (a) Tube & Shell Temperature Profiles (K) with 535.0 K sintering ceiling
        (b) Tube Net COx Methanol Yield (%) along z
        (c) Shell Cyclohexane Conversion X_CH (%) along z
        (d) Local Wall Heat Flux q'' (kW/m^2) along z
        (e) Tube & Shell Pressure Drops dP(z) (bar) with P_bed lifting line
        (f) Local Overall U(z) (W/(m^2*K)) [or shell molar flows fallback]
    """
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.2))
    fig.subplots_adjust(hspace=0.32, wspace=0.28)

    f_co = _extract_sol_fields(sol_co)
    f_ct = _extract_sol_fields(sol_ct)
    f_cv_ref = _extract_sol_fields(sol_cmr_opt if sol_cmr_opt is not None else sol_cv)
    cv_label = "Optimized CMR" if sol_cmr_opt is not None else "CMR Baseline"
    f_knee = _extract_sol_fields(sol_knee) if sol_knee is not None else None

    c_cmr = PALETTE["blue"]
    c_co = PALETTE["amber"]
    c_ct = PALETTE["vermilion"]
    c_knee = PALETTE["green"]

    # ── (a) Tube & Shell Temperature Profiles (K) ──
    ax = axes[0, 0]
    _style_2d_ax(ax)
    ax.plot(f_cv_ref["z"], f_cv_ref["T_exo"], "-", color=c_cmr, lw=2.2, label=f"{cv_label} (Tube)")
    ax.plot(f_co["z"], f_co["T_exo"], "-.", color=c_co, lw=2.0, label="Co-Curr. Base (Tube)")
    ax.plot(f_co["z"], f_co["T_endo"], ":", color=c_co, lw=1.6, label="Co-Curr. Base (Shell)")
    ax.plot(f_ct["z"], f_ct["T_exo"], "--", color=c_ct, lw=2.0, label="Ctr-Curr. Base (Tube)")
    ax.plot(f_ct["z"], f_ct["T_endo"], ":", color=c_ct, lw=1.6, label="Ctr-Curr. Base (Shell)")
    t_all_a = [
        f_cv_ref["T_exo"], f_co["T_exo"], f_co["T_endo"], f_ct["T_exo"], f_ct["T_endo"], np.array([535.0])
    ]
    if f_knee is not None:
        ax.plot(f_knee["z"], f_knee["T_exo"], "-", color=c_knee, lw=2.3, label="TCR Knee (Tube)")
        ax.plot(f_knee["z"], f_knee["T_endo"], "--", color=c_knee, lw=1.8, label="TCR Knee (Shell)")
        t_all_a.extend([f_knee["T_exo"], f_knee["T_endo"]])
    ax.axhline(535.0, color=PALETTE["crimson"], ls="--", lw=1.3, label="Cu Limit (535.0 K)")
    t_min_a = min(float(np.min(arr)) for arr in t_all_a)
    t_max_a = max(float(np.max(arr)) for arr in t_all_a)
    ax.set_xlim(0.0, float(geom.L))
    ax.set_ylim(t_min_a - 24.0, t_max_a + 5.0)
    ax.set_xlabel("$z$ (m)")
    ax.set_ylabel("Temperature (K)")
    ax.set_title("(a) Tube & Shell Temperature Profiles", loc="left", pad=8)
    ax.legend(loc="lower center", fontsize=7.4, ncol=2)

    # ── (b) Tube Net COx Methanol Yield (%) along z ──
    ax = axes[0, 1]
    _style_2d_ax(ax)
    ax.plot(f_cv_ref["z"], f_cv_ref["yield_net_pct"], "-", color=c_cmr, lw=2.2, label=cv_label)
    ax.plot(f_co["z"], f_co["yield_net_pct"], "-.", color=c_co, lw=2.0, label="TCR Co-Curr. Base")
    ax.plot(f_ct["z"], f_ct["yield_net_pct"], "--", color=c_ct, lw=2.0, label="TCR Ctr-Curr. Base")
    if f_knee is not None:
        ax.plot(f_knee["z"], f_knee["yield_net_pct"], "-", color=c_knee, lw=2.3, label="TCR NSGA-II Knee")
    ax.set_xlim(0.0, float(geom.L))
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel("$z$ (m)")
    ax.set_ylabel(r"Net $\mathrm{CO}_x$ Methanol Yield (%)")
    ax.set_title(r"(b) Net $\mathrm{CO}_x$ Methanol Yield Along $z$", loc="left", pad=8)
    ax.legend(loc="lower right", fontsize=8.5)

    # ── (c) Shell Cyclohexane Conversion X_CH (%) along z ──
    ax = axes[0, 2]
    _style_2d_ax(ax)
    xch_co, dp_shell_co = _calc_shell_conv_and_dp(f_co, is_counter=False)
    xch_ct, dp_shell_ct = _calc_shell_conv_and_dp(f_ct, is_counter=True)
    ax.plot(f_co["z"], xch_co, "-.", color=c_co, lw=2.1, label=r"TCR Co-Curr. Base ($z: 0 \to L$)")
    ax.plot(f_ct["z"], xch_ct, "--", color=c_ct, lw=2.1, label=r"TCR Ctr-Curr. Base ($z: L \to 0$)")
    max_xch = max(float(np.max(xch_co)), float(np.max(xch_ct)))
    if f_knee is not None:
        if is_knee_counter is None:
            knee_mode_str = str((metrics_dict or {}).get("tcr_nsga2_optimum", {}).get("mode", "")).lower()
            if knee_mode_str == "countercurrent":
                knee_ct_flag = True
            elif knee_mode_str == "cocurrent":
                knee_ct_flag = False
            else:
                # Infer flow direction from Ergun shell pressure gradient (pressure drops in flow direction)
                knee_ct_flag = bool(f_knee["P_endo"][-1] > f_knee["P_endo"][0])
        else:
            knee_ct_flag = bool(is_knee_counter)
        xch_knee, dp_shell_knee = _calc_shell_conv_and_dp(f_knee, is_counter=knee_ct_flag)
        knee_dir_lbl = r"($z: L \to 0$)" if knee_ct_flag else r"($z: 0 \to L$)"
        ax.plot(f_knee["z"], xch_knee, "-", color=c_knee, lw=2.3, label=rf"TCR NSGA-II Knee {knee_dir_lbl}")
        max_xch = max(max_xch, float(np.max(xch_knee)))
    ax.set_xlim(0.0, float(geom.L))
    ax.set_ylim(0.0, max_xch * 1.18)
    ax.set_xlabel("$z$ (m)")
    ax.set_ylabel(r"$\mathrm{C_6H_{12}}$ Conversion (%)")
    ax.set_title(r"(c) Shell $\mathrm{C_6H_{12}}$ Conversion Along $z$", loc="left", pad=8)
    ax.legend(loc="upper right", fontsize=8.3)

    # ── (d) Local Wall Heat Flux q'' (kW/m^2) along z ──
    ax = axes[1, 0]
    _style_2d_ax(ax)
    sol_cmr_ref = sol_cmr_opt if sol_cmr_opt is not None else sol_cv
    for s_obj, fields, col, ls, lw, lbl in [
        (sol_cmr_ref, f_cv_ref, c_cmr, "-", 2.2, cv_label),
        (sol_co, f_co, c_co, "-.", 2.0, "TCR Co-Curr. Base"),
        (sol_ct, f_ct, c_ct, "--", 2.0, "TCR Ctr-Curr. Base"),
    ]:
        q_arr = np.asarray(s_obj.Q_wall_arr, dtype=float) / (float(geom.a_H) * 1000.0) if hasattr(s_obj, "Q_wall_arr") else np.zeros_like(fields["z"])
        ax.plot(fields["z"], q_arr, ls, color=col, lw=lw, label=lbl)
    if sol_knee is not None and f_knee is not None:
        q_kn = np.asarray(sol_knee.Q_wall_arr, dtype=float) / (float(geom.a_H) * 1000.0) if hasattr(sol_knee, "Q_wall_arr") else np.zeros_like(f_knee["z"])
        ax.plot(f_knee["z"], q_kn, "-", color=c_knee, lw=2.3, label="TCR NSGA-II Knee")
    ax.axhline(0.0, color=PALETTE["charcoal"], ls=":", lw=0.9)
    ax.set_xlim(0.0, float(geom.L))
    ax.set_xlabel("$z$ (m)")
    ax.set_ylabel(r"Local Wall Heat Flux $q''$ ($\mathrm{kW/m^2}$)")
    ax.set_title("(d) Inter-Stream Wall Heat Flux", loc="left", pad=8)
    ax.legend(loc="best", fontsize=8.3)

    # ── (e) Tube & Shell Pressure Drops dP(z) (bar) ──
    ax = axes[1, 1]
    _style_2d_ax(ax)
    dp_tube_cmr = (f_cv_ref["P_exo"][0] - f_cv_ref["P_exo"]) / 1e5
    dp_tube_co = (f_co["P_exo"][0] - f_co["P_exo"]) / 1e5
    ax.plot(f_cv_ref["z"], dp_tube_cmr, "-", color=c_cmr, lw=2.0, label=f"{cv_label} (Tube)")
    ax.plot(f_co["z"], dp_tube_co, ":", color=PALETTE["charcoal"], lw=1.8, label="TCR Co-Curr. (Tube)")
    ax.plot(f_co["z"], dp_shell_co, "-.", color=c_co, lw=2.1, label="TCR Co-Curr. (Shell)")
    ax.plot(f_ct["z"], dp_shell_ct, "--", color=c_ct, lw=2.1, label="TCR Ctr-Curr. (Shell)")
    if f_knee is not None:
        ax.plot(f_knee["z"], dp_shell_knee, "-", color=c_knee, lw=2.3, label="TCR Knee (Shell)")

    # Static shell bed weight read dynamically from JSON metrics or cfg/rho_b_shell
    p_bed_json = (metrics_dict or {}).get("tcr_nsga2_optimum", {}).get("bed_weight_bar")
    if p_bed_json is not None:
        P_bed_bar = float(p_bed_json)
    else:
        if rho_b_shell is not None:
            rho_b_val = float(rho_b_shell)
        elif cfg is not None:
            rho_b_val = float(cfg.cat_shell.rho_b)
        else:
            from .config import load_config
            rho_b_val = float(load_config("config.yaml").cat_shell.rho_b)
        P_bed_bar = float(rho_b_val * 9.80665 * float(geom.L) / 1e5)
    ax.axhline(
        P_bed_bar,
        color=PALETTE["crimson"],
        ls="--",
        lw=1.4,
        label=f"Shell Bed Weight = {P_bed_bar:.3f} bar",
    )
    ax.set_xlim(0.0, float(geom.L))
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel("$z$ (m)")
    ax.set_ylabel(r"Cumulative Pressure Drop $\Delta P(z)$ (bar)")
    ax.set_title("(e) Packed-Bed Pressure Drop & Bed Weight", loc="left", pad=8)
    ax.legend(loc="upper left", fontsize=7.8, ncol=1)

    # ── (f) Local Overall U(z) (or shell molar flows fallback) ──
    ax = axes[1, 2]
    _style_2d_ax(ax)
    has_u_arr = all(
        hasattr(obj, "U_arr") and getattr(obj, "U_arr", None) is not None
        for obj in [sol_cmr_ref, sol_co, sol_ct]
    )
    if has_u_arr:
        ax.plot(f_cv_ref["z"], np.asarray(sol_cmr_ref.U_arr, dtype=float), "-", color=c_cmr, lw=2.2, label=cv_label)
        ax.plot(f_co["z"], np.asarray(sol_co.U_arr, dtype=float), "-.", color=c_co, lw=2.0, label="TCR Co-Curr. Base")
        ax.plot(f_ct["z"], np.asarray(sol_ct.U_arr, dtype=float), "--", color=c_ct, lw=2.0, label="TCR Ctr-Curr. Base")
        if sol_knee is not None and f_knee is not None and hasattr(sol_knee, "U_arr") and sol_knee.U_arr is not None:
            ax.plot(f_knee["z"], np.asarray(sol_knee.U_arr, dtype=float), "-", color=c_knee, lw=2.3, label="TCR NSGA-II Knee")
        ax.set_xlabel("$z$ (m)")
        ax.set_ylabel(r"Overall Heat Transfer $U(z)$ ($\mathrm{W/(m^2\cdot K)}$)")
        ax.set_title(r"(f) Local Overall Heat Transfer $U(z)$", loc="left", pad=8)
        ax.legend(loc="center right", fontsize=8.3)
    else:
        src = f_knee if f_knee is not None else f_co
        z_src = src["z"]
        F_sh = src["F_endo"] * 1000.0
        ax.plot(z_src, F_sh[0, :], "-", color=PALETTE["blue"], lw=2.2, label=r"$\mathrm{C_6H_{12}}$")
        ax.plot(z_src, F_sh[1, :], "--", color=PALETTE["vermilion"], lw=2.2, label=r"$\mathrm{C_6H_6}$")
        ax.plot(z_src, F_sh[2, :], "-.", color=PALETTE["green"], lw=2.2, label=r"$\mathrm{H_2}$")
        ax.set_xlabel("$z$ (m)")
        ax.set_ylabel(r"Shell Molar Flow (mmol/s$\cdot$tube)")
        ax.set_title("(f) Shell Effluent Molar Flow Profiles", loc="left", pad=8)
        ax.legend(loc="best", fontsize=8.5)

    ax.set_xlim(0.0, float(geom.L))
    fig.tight_layout()
    _save_pub_figure(fig, out_path)


# ------------------------------------------------------------------------------
# FIGURE 4: Engineering Audit — Energy, Centerline Safety & Hydraulics
# ------------------------------------------------------------------------------
def plot_comparison_coupled_vs_conventional(
    sol_co: Any,
    sol_cv: Any,
    metrics_dict: Optional[Dict[str, Any]] = None,
    battery_limit: Optional[Dict[str, Any]] = None,
    out_path: str = "figures/comparison_coupled_vs_conventional.png",
) -> None:
    """
    Figure 4 (Engineering Audit, 1x3):
      (a) First-Law Battery-Limit Heating Duties (MW_th) with separated MW_cw & MW_e note
      (b) Bulk vs. Radial Centerline Peak Temperature (K) across all 5 regimes
      (c) Shell Hydraulic Bed-Lifting Ratio (dP_shell / P_bed)
    Falls back to simple 1x2 comparison if neither metrics_dict nor battery_limit is provided.
    """
    if metrics_dict is None and battery_limit is None:
        f_co = _extract_sol_fields(sol_co)
        f_cv = _extract_sol_fields(sol_cv)
        fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.0))
        ax = axes[0]
        _style_2d_ax(ax)
        ax.plot(f_co["z"], f_co["T_exo"], "-", color=PALETTE["vermilion"], lw=2.2, label="TCR Co-Current (Tube)")
        if not f_co["is_conv"]:
            ax.plot(f_co["z"], f_co["T_endo"], "--", color=PALETTE["amber"], lw=2.0, label="TCR Co-Current (Shell)")
        ax.plot(f_cv["z"], f_cv["T_exo"], "-", color=PALETTE["blue"], lw=2.2, label="Conventional CMR")
        ax.axhline(535.0, color=PALETTE["crimson"], ls="--", lw=1.3, label="Cu Limit (535.0 K)")
        ax.set_xlabel("$z$ (m)")
        ax.set_ylabel("Temperature (K)")
        ax.set_title("(a) Reactor Axial Temperature Profiles", loc="left", pad=8)
        ax.legend(loc="best")

        ax = axes[1]
        _style_2d_ax(ax)
        ax.plot(f_co["z"], f_co["yield_net_pct"], "-", color=PALETTE["vermilion"], lw=2.2, label="TCR Co-Current")
        ax.plot(f_cv["z"], f_cv["yield_net_pct"], "-", color=PALETTE["blue"], lw=2.2, label="Conventional CMR")
        ax.set_xlabel("$z$ (m)")
        ax.set_ylabel(r"Net $\mathrm{CO}_x$ Methanol Yield (%)")
        ax.set_title("(b) Net Methanol Yield Comparison", loc="left", pad=8)
        ax.legend(loc="best")
        fig.tight_layout()
        _save_pub_figure(fig, out_path)
        return

    fig, axes = plt.subplots(1, 3, figsize=(17.6, 5.5))
    fig.subplots_adjust(wspace=0.28)

    m = metrics_dict or {}
    ble = battery_limit or m.get("battery_limit_energy") or {}
    ble_cmr = ble.get("cmr_optimized", {})
    ble_tcr = ble.get("tcr_nsga2_optimum", {})

    # ── (a) First-Law Battery-Limit Heating Duties (MW_th): Unpinched vs. Pinched ──
    ax1 = axes[0]
    _style_2d_ax(ax1)
    if ble_cmr and ble_tcr:
        cmr_pre = float(ble_cmr.get("syngas_preheat_duty_MW", 0.0))
        cmr_steam = -abs(float(ble_cmr.get("cmr_steam_credit_MW", 0.0)))
        cmr_net_unpinched = float(ble_cmr.get("net_external_thermal_duty_MW", cmr_pre + cmr_steam))
        cmr_net_pinched = float(ble_cmr.get("cmr_pinched_net_heating_MW", cmr_net_unpinched - float(ble_cmr.get("fehe_recovered_cmr_MW", 0.0))))

        tcr_syngas = float(ble_tcr.get("syngas_preheat_duty_MW", 0.0))
        tcr_ch = float(ble_tcr.get("ch_vaporization_preheat_duty_MW", 0.0))
        tcr_reb = float(ble_tcr.get("extractive_distillation_duty_MW", 0.0))
        tcr_net_unpinched = float(ble_tcr.get("net_external_thermal_duty_MW", tcr_syngas + tcr_ch + tcr_reb))
        tcr_net_pinched = float(ble_tcr.get("tcr_pinched_net_heating_MW", tcr_net_unpinched - float(ble_tcr.get("fehe_recovered_tcr_MW", 0.0))))

        x_pos = np.array([0.0, 0.90, 1.80, 2.70, 3.95, 4.85, 5.75, 6.65, 7.55])
        vals_mw = [
            cmr_pre, cmr_steam, cmr_net_unpinched, cmr_net_pinched,
            tcr_syngas, tcr_ch, tcr_reb, tcr_net_unpinched, tcr_net_pinched,
        ]
        bar_cols = [
            PALETTE["skyblue"], PALETTE["green"], PALETTE["blue"], "#004D40",
            PALETTE["skyblue"], PALETTE["amber"], PALETTE["vermilion"], PALETTE["charcoal"], "#5A3E85",
        ]
        x_tick_labels = [
            "Syngas\nPreheat", "Steam\nCredit", "CMR Net\nUnpinch", "CMR Net\nPinched",
            "Syngas\nPreheat", "CH Vap.+\nPreheat", "Extractive\nReboiler", "TCR Net\nUnpinch", "TCR Net\nPinched",
        ]

        bars1 = ax1.bar(x_pos, vals_mw, width=0.72, color=bar_cols, edgecolor="#222222", linewidth=0.8, zorder=3)
        bars1[2].set_hatch("//")
        bars1[3].set_hatch("xx")
        bars1[7].set_hatch("//")
        bars1[8].set_hatch("xx")

        ax1.axhline(0.0, color="#222222", lw=1.0, zorder=2)
        ax1.axvline(3.32, color="#888888", ls=":", lw=1.1, zorder=2)

        y_min_a = min(min(cmr_steam, cmr_net_pinched) * 1.75, -12.0)
        y_max_a = max(vals_mw) * 1.28
        ax1.set_ylim(y_min_a, y_max_a)
        ax1.set_xticks(x_pos)
        ax1.set_xticklabels(x_tick_labels, fontsize=7.0)
        ax1.set_ylabel(r"Thermal Heating Duty ($\mathrm{MW_{th}}$)")
        ax1.set_title("(a) Battery-Limit Heating: Unpinched vs. PTA", loc="left", pad=8)

        for bar, v in zip(bars1, vals_mw):
            va = "bottom" if v >= 0 else "top"
            dy = y_max_a * 0.02 if v >= 0 else -y_max_a * 0.025
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                v + dy,
                f"{v:+.2f}" if v < 0 else f"{v:.2f}",
                ha="center",
                va=va,
                fontsize=7.0,
                fontweight="bold",
                color="#222222",
            )

        # Group header labels cleanly centered above clusters
        ax1.text(1.35, y_max_a * 0.95, "Optimized CMR", ha="center", va="top", fontsize=9.0, fontweight="bold", color=PALETTE["blue"])
        ax1.text(5.75, y_max_a * 0.95, "TCR NSGA-II Knee", ha="center", va="top", fontsize=9.0, fontweight="bold", color=PALETTE["charcoal"])

        # Separated First-Law qualities note (Cooling Water unpinched/pinched + Dry/Wet PSA Electrical Shaft Work)
        cmr_cw_unp = float(ble_cmr.get("Q_flash_unpinched_MW", ble_cmr.get("Q_flash_condenser_MW", 0.0)))
        cmr_cw_pin = float(ble_cmr.get("Q_flash_pinched_MW", cmr_cw_unp))
        tcr_cw_unp = float(ble_tcr.get("Q_flash_unpinched_MW", ble_tcr.get("Q_flash_condenser_MW", 0.0)))
        tcr_cw_pin = float(ble_tcr.get("Q_flash_pinched_MW", tcr_cw_unp))
        psa_iso = float(ble_tcr.get("psa_compression_power_MW", 0.0))
        psa_dry = float(ble_tcr.get("psa_3stage_adiabatic_full_cofeed_MW", psa_iso))
        psa_wet = float(ble_tcr.get("psa_3stage_adiabatic_wet_offgas_MW", psa_dry))
        note_txt = (
            "Separated First-Law Qualities:\n"
            rf"CMR CW: ${cmr_cw_unp:.2f}$ unp. / ${cmr_cw_pin:.2f}\ \mathrm{{MW_{{cw}}}}$ pinch" + "\n"
            rf"TCR CW: ${tcr_cw_unp:.2f}$ unp. / ${tcr_cw_pin:.2f}\ \mathrm{{MW_{{cw}}}}$ pinch" + "\n"
            rf"PSA: ${psa_iso:.2f}$ iso / ${psa_dry:.2f}$ dry / ${psa_wet:.2f}\ \mathrm{{MW_e}}$ wet"
        )
        ax1.text(
            0.02,
            0.84,
            note_txt,
            transform=ax1.transAxes,
            ha="left",
            va="top",
            fontsize=7.0,
            color="#222222",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8F9FA", edgecolor="#999999", linewidth=0.75),
            zorder=5,
        )
    else:
        ax1.text(0.5, 0.5, "Battery-limit data not provided", transform=ax1.transAxes, ha="center", va="center")
        ax1.set_title("(a) Battery-Limit Heating Duties", loc="left", pad=8)

    # ── (b) Bulk vs. Radial Centerline Peak Temperature (K) ──
    ax2 = axes[1]
    _style_2d_ax(ax2)
    regime_keys = [
        ("conventional_baseline", "CMR\nBase"),
        ("conventional_optimized", "CMR\nOpt."),
        ("cocurrent_baseline", "Co-Curr.\nBase"),
        ("countercurrent_baseline", "Ctr-Curr.\nBase"),
        ("tcr_nsga2_optimum", "TCR\nKnee"),
    ]
    names_b, t_bulk_list, t_cl_list = [], [], []
    for key, label in regime_keys:
        if key in m and isinstance(m[key], dict):
            names_b.append(label)
            t_b = float(m[key].get("T_max_exo", 0.0))
            t_c = float(m[key].get("T_centerline_max", t_b))
            t_bulk_list.append(t_b)
            t_cl_list.append(t_c)

    if names_b:
        x_b = np.arange(len(names_b))
        w = 0.36
        bulk_colors = [PALETTE["crimson"] if v > 535.0 else PALETTE["blue"] for v in t_bulk_list]
        cl_colors = [PALETTE["crimson"] if v > 535.0 else PALETTE["amber"] for v in t_cl_list]
        b_bulk = ax2.bar(x_b - w / 2.0, t_bulk_list, width=w, color=bulk_colors, edgecolor="#222222", lw=0.8, zorder=3)
        b_cl = ax2.bar(x_b + w / 2.0, t_cl_list, width=w, color=cl_colors, edgecolor="#222222", lw=0.8, zorder=3)
        ax2.axhline(535.0, color=PALETTE["crimson"], ls="--", lw=1.4, zorder=1)

        y_low_b = max(480.0, min(t_bulk_list) - 12.0)
        y_high_b = max(max(t_cl_list), 535.0) + 18.0
        ax2.set_ylim(y_low_b, y_high_b)
        ax2.set_xticks(x_b)
        ax2.set_xticklabels(names_b, fontsize=8.8)
        ax2.set_ylabel("Peak Tube Temperature (K)")
        ax2.set_title("(b) Bulk vs. Centerline Peak Temperature", loc="left", pad=8)
        legend_handles_b = [
            Patch(facecolor=PALETTE["blue"], edgecolor="#222222", label=r"Peak Bulk $T_{\mathrm{max,exo}}$"),
            Patch(facecolor=PALETTE["amber"], edgecolor="#222222", label=r"Peak Centerline $T_{\mathrm{cl,max}}$"),
            Patch(facecolor=PALETTE["crimson"], edgecolor="#222222", label=r"Exceeds $535.0\ \mathrm{K}$"),
            Line2D([0], [0], color=PALETTE["crimson"], ls="--", lw=1.4, label="Cu Sintering Limit (535.0 K)"),
        ]
        ax2.legend(handles=legend_handles_b, loc="upper left", fontsize=7.6)

        label_bbox = dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.90)
        for bar, val in zip(b_bulk, t_bulk_list):
            col_txt = PALETTE["crimson"] if val > 535.0 else "#222222"
            fw_txt = "bold" if val > 535.0 else "normal"
            ax2.text(
                bar.get_x() + bar.get_width() / 2.0,
                val + 0.9,
                f"{val:.1f}",
                ha="center",
                va="bottom",
                fontsize=7.3,
                fontweight=fw_txt,
                rotation=90,
                color=col_txt,
                bbox=label_bbox,
                zorder=6,
            )
        for bar, val in zip(b_cl, t_cl_list):
            col_txt = PALETTE["crimson"] if val > 535.0 else "#222222"
            ax2.text(
                bar.get_x() + bar.get_width() / 2.0,
                val + 0.9,
                f"{val:.1f}",
                ha="center",
                va="bottom",
                fontsize=7.3,
                fontweight="bold",
                rotation=90,
                color=col_txt,
                bbox=label_bbox,
                zorder=6,
            )
    else:
        ax2.text(0.5, 0.5, "Regime metrics not provided", transform=ax2.transAxes, ha="center", va="center")
        ax2.set_title("(b) Bulk vs. Centerline Peak Temperature", loc="left", pad=8)

    # ── (c) Shell Hydraulic Bed-Lifting Ratio (dP_shell / P_bed) ──
    ax3 = axes[2]
    _style_2d_ax(ax3)
    hyd_keys = [
        ("cocurrent_baseline", "Co-Curr.\nBase", PALETTE["amber"]),
        ("countercurrent_baseline", "Ctr-Curr.\nBase", PALETTE["vermilion"]),
        ("tcr_nsga2_optimum", "TCR NSGA-II\nKnee", PALETTE["green"]),
    ]
    h_names, h_vals, h_cols = [], [], []
    for key, label, col in hyd_keys:
        if key in m and isinstance(m[key], dict) and "bed_lifting_ratio" in m[key]:
            h_names.append(label)
            h_vals.append(float(m[key]["bed_lifting_ratio"]))
            h_cols.append(col)

    if h_names:
        x_h = np.arange(len(h_names))
        bars_h = ax3.bar(x_h, h_vals, width=0.52, color=h_cols, edgecolor="#222222", lw=0.9, zorder=3)
        ax3.axhline(0.85, color=PALETTE["amber"], ls="--", lw=1.5, label="Hold-Down Threshold (0.85)", zorder=4)
        ax3.axhline(1.00, color=PALETTE["crimson"], ls="--", lw=1.5, label="Fluidization Limit (1.00)", zorder=4)
        y_top_h = max(max(h_vals) * 1.22, 1.30)
        ax3.set_ylim(0.0, y_top_h)
        ax3.set_xticks(x_h)
        ax3.set_xticklabels(h_names, fontsize=9.0)
        ax3.set_ylabel(r"Bed-Lifting Ratio $\Delta P_{\mathrm{shell}} / P_{\mathrm{bed}}$ (-)")
        ax3.set_title("(c) Shell Hydraulic Bed-Lifting Audit", loc="left", pad=8)
        ax3.legend(loc="upper left", fontsize=8.3)

        for bar, val in zip(bars_h, h_vals):
            if 0.65 <= val <= 1.05:
                # Place value inside bar below horizontal threshold lines to prevent overlap
                ax3.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    min(val * 0.55, 0.62),
                    f"{val:.2f}",
                    ha="center",
                    va="center",
                    fontsize=9.5,
                    fontweight="bold",
                    color="#111111",
                    zorder=5,
                )
            else:
                ax3.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    val + y_top_h * 0.03,
                    f"{val:.2f}",
                    ha="center",
                    va="bottom",
                    fontsize=9.5,
                    fontweight="bold",
                    color="#222222",
                    zorder=5,
                )
    else:
        ax3.text(0.5, 0.5, "Hydraulic metrics not provided", transform=ax3.transAxes, ha="center", va="center")
        ax3.set_title("(c) Shell Hydraulic Bed-Lifting Audit", loc="left", pad=8)

    fig.tight_layout()
    _save_pub_figure(fig, out_path)


# ------------------------------------------------------------------------------
# FIGURE 5: NSGA-II Pareto Front under Thermodynamic Ceilings
# ------------------------------------------------------------------------------
def plot_pareto_frontier(
    opt_res: Dict[str, Any],
    metrics_dict: Optional[Dict[str, Any]] = None,
    otp_audit: Optional[Dict[str, Any]] = None,
    out_path: str = "figures/nsga2_pareto_front.png",
) -> None:
    """
    Figure 5 (NSGA-II Pareto Front under Thermodynamic Ceilings, 1x2):
      (a) 2D Pareto Front: Net COx Methanol Yield (%) vs Plant Benzene Rate (mol/s),
          colored by T_exo_0 (K), overlaid with 5-node OTP Ceiling & Opt. CMR references
      (b) 3D Objective Space with corrected z-axis 'Peak Tube Temp T_max (K)'
          colored by shell inlet pressure P_endo_0 (bar)
    """
    F_raw = np.atleast_2d(np.asarray(opt_res["F_pareto"], dtype=float))
    X_raw = np.atleast_2d(np.asarray(opt_res["X_pareto"], dtype=float))

    # Filter feasible objective points so penalty values never distort axis limits
    valid_mask = (F_raw[:, 0] < 0.0) & (F_raw[:, 1] < 0.0) & (F_raw[:, 2] < 600.0)
    if np.any(valid_mask):
        F_plot = F_raw[valid_mask]
        X_plot = X_raw[valid_mask]
    else:
        F_plot = F_raw
        X_plot = X_raw

    meoh_yields = -F_plot[:, 0]
    benzene_rates = -F_plot[:, 1]
    peak_temps = F_plot[:, 2]

    # Use verified high-res knee_results coordinates when available (safe against index subsetting)
    knee_res = opt_res.get("knee_results")
    if isinstance(knee_res, dict) and "yield_net_COx" in knee_res and "Benzene_rate_plant" in knee_res:
        knee_y = float(knee_res["yield_net_COx"])
        knee_b = float(knee_res["Benzene_rate_plant"])
        knee_t = float(knee_res.get("T_max_exo", peak_temps[0]))
    else:
        k_idx = int(opt_res.get("knee_idx", 0))
        F_all = np.atleast_2d(np.asarray(opt_res.get("F_valid", F_plot), dtype=float))
        k_idx = min(max(k_idx, 0), len(F_all) - 1)
        knee_y = float(-F_all[k_idx, 0])
        knee_b = float(-F_all[k_idx, 1])
        knee_t = float(F_all[k_idx, 2])

    fig = plt.figure(figsize=(14.5, 5.4))

    # ── Panel (a): 2D Pareto Frontier with OTP & Opt CMR Ceilings ──
    ax1 = fig.add_subplot(1, 2, 1)
    _style_2d_ax(ax1)

    t_in_K = X_plot[:, 0]
    sc = ax1.scatter(
        benzene_rates,
        meoh_yields,
        c=t_in_K,
        cmap="viridis",
        s=58,
        edgecolors="#222222",
        linewidths=0.6,
        alpha=0.92,
        zorder=4,
    )
    cbar1 = fig.colorbar(sc, ax=ax1, fraction=0.046, pad=0.03)
    cbar1.set_label(r"Tube Inlet $T_{\mathrm{exo},0}$ (K)")

    y_refs = [float(np.min(meoh_yields)), float(np.max(meoh_yields)), knee_y]

    # Reference lines dynamically read from metrics_dict and otp_audit
    otp_y = otp_audit.get("eta_0.35", {}).get("otp_yield_net") if otp_audit else None
    if otp_y is not None:
        otp_y = float(otp_y)
        ax1.axhline(
            otp_y,
            color=PALETTE["amber"],
            ls="--",
            lw=1.8,
            label=rf"5-Node OTP Ceiling ($\eta=0.35$: {otp_y:.2f}%)",
            zorder=3,
        )
        y_refs.append(otp_y)

    cmr_opt_y = None
    if metrics_dict and "conventional_optimized" in metrics_dict:
        cmr_opt_y = metrics_dict["conventional_optimized"].get("yield_net_COx")
    elif otp_audit and "eos_comparison" in otp_audit:
        cmr_opt_y = otp_audit["eos_comparison"].get("yield_net_ideal")
    if cmr_opt_y is not None:
        cmr_opt_y = float(cmr_opt_y)
        ax1.axhline(
            cmr_opt_y,
            color=PALETTE["blue"],
            ls="--",
            lw=1.7,
            label=f"Optimized CMR ({cmr_opt_y:.2f}%)",
            zorder=3,
        )
        y_refs.append(cmr_opt_y)

    # Knee Star Marker + crisp arrow annotation
    ax1.scatter(
        [knee_b],
        [knee_y],
        marker="*",
        s=260,
        color=PALETTE["vermilion"],
        edgecolors="#111111",
        linewidths=0.9,
        label=f"NSGA-II Knee ({knee_b:.2f} mol/s, {knee_y:.2f}%)",
        zorder=6,
    )

    x_span = max(float(np.max(benzene_rates) - np.min(benzene_rates)), 1.0)
    y_span = max(max(y_refs) - min(y_refs), 0.5)
    ax1.set_ylim(min(y_refs) - 0.14 * y_span, max(y_refs) + 0.16 * y_span)
    ax1.set_xlim(float(np.min(benzene_rates)) - 0.08 * x_span, float(np.max(benzene_rates)) + 0.08 * x_span)

    ax1.annotate(
        f"NSGA-II Knee\n({knee_b:.2f} mol/s, {knee_y:.2f}%)",
        xy=(knee_b, knee_y),
        xytext=(knee_b - 0.05 * x_span, knee_y - 0.28 * y_span),
        fontsize=8.6,
        fontweight="bold",
        color="#222222",
        ha="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["vermilion"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=PALETTE["vermilion"], lw=1.2, shrinkA=2, shrinkB=6),
        zorder=7,
    )

    ax1.set_xlabel(r"Plant Benzene Production Rate $\dot{n}_{\mathrm{C_6H_6}}$ (mol/s)")
    ax1.set_ylabel(r"Net $\mathrm{CO}_x$ Methanol Yield (%)")
    ax1.set_title("(a) 2D Pareto Front Bounded by Ceilings", loc="left", pad=8)
    ax1.legend(loc="lower right", fontsize=8.0)

    # ── Panel (b): 3D Objective Space (Fixed Peak Tube Temp z-axis!) ──
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    c_p3d = X_plot[:, 3] / 1e5 if float(np.mean(X_plot[:, 3])) > 1e3 else X_plot[:, 3]
    p3d = ax2.scatter(
        benzene_rates,
        meoh_yields,
        peak_temps,
        c=c_p3d,
        cmap="plasma",
        s=52,
        edgecolors="#222222",
        linewidths=0.5,
        alpha=0.92,
    )
    ax2.scatter(
        [knee_b],
        [knee_y],
        [knee_t],
        marker="*",
        s=240,
        color=PALETTE["vermilion"],
        edgecolors="#111111",
        linewidths=0.8,
        label=f"NSGA-II Knee ({knee_b:.2f} mol/s, {knee_y:.2f}%)",
        zorder=6,
    )
    ax2.legend(loc="upper left", fontsize=8.0)
    cbar2 = fig.colorbar(p3d, ax=ax2, fraction=0.042, pad=0.10, shrink=0.82)
    cbar2.set_label(r"$P_{\mathrm{endo},0}$ (bar)")

    # Clean 3D pane styling
    for axis_pane in (ax2.xaxis.pane, ax2.yaxis.pane, ax2.zaxis.pane):
        axis_pane.fill = True
        axis_pane.set_facecolor((0.97, 0.98, 0.99, 0.85))
        axis_pane.set_edgecolor("#CCCCCC")
    ax2.grid(True, linestyle="--", alpha=0.25)
    ax2.view_init(elev=22, azim=-128)

    ax2.set_xlabel(r"Benzene (mol/s)", labelpad=8)
    ax2.set_ylabel(r"Net MeOH Yield (%)", labelpad=8)
    ax2.set_zlabel(r"Peak Tube Temp $T_{\max}$ (K)", labelpad=10)
    ax2.set_title("(b) 3D Objective Space", loc="left", pad=10)

    fig.subplots_adjust(wspace=0.24)
    _save_pub_figure(fig, out_path)


# ------------------------------------------------------------------------------
# FIGURE 6: 4-Panel Parametric Sensitivity Analysis
# ------------------------------------------------------------------------------
def plot_sensitivity_analysis(
    sens_results: Dict[str, Any],
    metrics_dict: Optional[Dict[str, Any]] = None,
    out_path: str = "figures/sensitivity_analysis.png",
) -> None:
    """
    Figure 6 (2x2 Parametric Sensitivity Analysis):
      (a) Tube Inlet Temperature Sweep (T_exo_0 vs X_CO2 & X_CH)
      (b) Shell Feed Flow Rate Sweep (F_endo_0 vs X_CO2 & X_CH)
      (c) Catalyst Effectiveness Factor Sweep (eta_exo vs Net MeOH Yield & X_CO2)
      (d) Shell Effective Coefficient Sweep (ho_factor = 0.70, 1.00, 1.30 on h_o,eff: Yield vs T_max_exo)
    """
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.2))
    fig.subplots_adjust(hspace=0.32, wspace=0.30)

    # ── (a) Tube Inlet Temperature Sweep ──
    ax = axes[0, 0]
    _style_2d_ax(ax)
    t_sweep = sens_results.get("T_exo_sweep", {})
    if t_sweep:
        ax.plot(t_sweep["T_vals"], t_sweep["X_CO2"], "o-", color=PALETTE["blue"], lw=2.2, ms=6, label=r"$\mathrm{CO_2}$ Conversion")
        ax.plot(t_sweep["T_vals"], t_sweep["X_CH"], "s--", color=PALETTE["vermilion"], lw=2.2, ms=6, label=r"$\mathrm{C_6H_{12}}$ Conversion")
    ax.set_xlabel(r"Tube Inlet Temperature $T_{\mathrm{exo},0}$ (K)")
    ax.set_ylabel("Conversion (%)")
    ax.set_title("(a) Effect of Tube Inlet Temperature", loc="left", pad=8)
    ax.legend(loc="best")

    # ── (b) Shell Feed Flow Rate Sweep ──
    ax = axes[0, 1]
    _style_2d_ax(ax)
    f_sweep = sens_results.get("F_endo_sweep", {})
    if f_sweep:
        f_mmol = np.asarray(f_sweep["F_vals"], dtype=float) * 1000.0
        ax.plot(f_mmol, f_sweep["X_CO2"], "o-", color=PALETTE["blue"], lw=2.2, ms=6, label=r"$\mathrm{CO_2}$ Conversion")
        ax.plot(f_mmol, f_sweep["X_CH"], "s--", color=PALETTE["vermilion"], lw=2.2, ms=6, label=r"$\mathrm{C_6H_{12}}$ Conversion")
    ax.set_xlabel(r"Shell Feed Flow $F_{\mathrm{endo},0}$ ($\mathrm{mmol/(s\cdot tube)}$)")
    ax.set_ylabel("Conversion (%)")
    ax.set_title("(b) Effect of Shell Feed Flow Rate", loc="left", pad=8)
    ax.legend(loc="best")

    # ── (c) Catalyst Effectiveness Factor Sweep (list-of-dicts & legacy dict support) ──
    ax = axes[1, 0]
    _style_2d_ax(ax)
    eta_sweep = sens_results.get("eta_sweep")
    if eta_sweep:
        if isinstance(eta_sweep, list):
            eta_vals = [float(r["eta"]) for r in eta_sweep]
            x_co2_vals = [float(r["X_CO2"]) for r in eta_sweep]
            y_meoh_vals = [float(r["yield_meoh"]) for r in eta_sweep]
            x_ch_vals = [float(r["X_CH"]) for r in eta_sweep if "X_CH" in r]
        else:
            eta_vals = eta_sweep["eta_vals"]
            x_co2_vals = eta_sweep["X_CO2"]
            y_meoh_vals = eta_sweep["yield_meoh"]
            x_ch_vals = []
        ax.plot(eta_vals, y_meoh_vals, "^-", color=PALETTE["green"], lw=2.2, ms=6.5, label=r"Net MeOH Yield (%)")
        ax.plot(eta_vals, x_co2_vals, "o-", color=PALETTE["blue"], lw=2.2, ms=6, label=r"$\mathrm{CO_2}$ Conversion (%)")
        if len(x_ch_vals) == len(eta_vals):
            ax.plot(eta_vals, x_ch_vals, "s--", color=PALETTE["vermilion"], lw=2.0, ms=5.5, label=r"$\mathrm{C_6H_{12}}$ Conversion (%)")
    ax.set_xlabel(r"Pellet Effectiveness Factor $\eta_{\mathrm{exo}}$ (-)")
    ax.set_ylabel("Yield / Conversion (%)")
    ax.set_title(r"(c) Effect of Catalyst Effectiveness $\eta_{\mathrm{exo}}$", loc="left", pad=8)
    ax.legend(loc="lower right")

    # ── (d) Shell Effective Heat-Transfer Scaling (+/-30% h_o,eff) ──
    ax = axes[1, 1]
    _style_2d_ax(ax)
    ho_sweep = sens_results.get("ho_sensitivity")
    if isinstance(ho_sweep, list) and len(ho_sweep) > 0:
        hf_vals = np.array([float(r["ho_factor"]) for r in ho_sweep])
        y_net_ho = np.array([float(r["yield_net_COx"]) for r in ho_sweep])
        t_max_ho = np.array([float(r["T_max_exo"]) for r in ho_sweep])

        l1 = ax.plot(hf_vals, y_net_ho, "o-", color=PALETTE["green"], lw=2.3, ms=7.0, label="TCR Knee Net MeOH Yield (%)", zorder=4)

        cmr_opt_y = None
        if metrics_dict and "conventional_optimized" in metrics_dict:
            cmr_opt_y = metrics_dict["conventional_optimized"].get("yield_net_COx")
        elif "cmr_opt_yield_net" in sens_results:
            cmr_opt_y = sens_results["cmr_opt_yield_net"]

        l_ref = []
        if cmr_opt_y is not None:
            cmr_opt_y = float(cmr_opt_y)
            line_cmr = ax.axhline(
                cmr_opt_y,
                color=PALETTE["blue"],
                ls="--",
                lw=1.6,
                label=f"Optimized CMR Yield ({cmr_opt_y:.2f}%)",
                zorder=3,
            )
            l_ref.append(line_cmr)

        # Anchor Yield band cleanly in lower-middle [0.25..0.46] with whitespace at bottom for legend
        y_lo = float(np.min(y_net_ho)) - 2.6
        y_hi_anchor = max(float(np.max(y_net_ho)), float(cmr_opt_y) if cmr_opt_y is not None else float(np.max(y_net_ho)))
        ax.set_ylim(y_lo, y_hi_anchor + 4.8)

        lbl_bbox_5d = dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.88)
        for x_v, y_v in zip(hf_vals, y_net_ho):
            ax.text(x_v, y_v - 0.16, f"{y_v:.2f}%", ha="center", va="top", fontsize=8.4, fontweight="bold", color=PALETTE["green"], bbox=lbl_bbox_5d, zorder=6)

        ax_r = ax.twinx()
        _style_twinx(ax_r)
        l2 = ax_r.plot(hf_vals, t_max_ho, "s--", color=PALETTE["vermilion"], lw=2.3, ms=6.8, label=r"Peak Bulk Temp $T_{\mathrm{max,exo}}$ (K)", zorder=4)
        l_lim = ax_r.axhline(535.0, color=PALETTE["crimson"], ls=":", lw=1.6, label="Cu Sintering Limit (535.0 K)", zorder=3)

        # Anchor T_max band cleanly in upper [0.64..0.92] so 31.27% CMR line never crosses 526.0 K marker
        t_lo = float(np.min(t_max_ho)) - 22.0
        t_hi = max(float(np.max(t_max_ho)), 535.0) + 2.8
        ax_r.set_ylim(t_lo, t_hi)

        for x_v, t_v in zip(hf_vals, t_max_ho):
            ax_r.text(x_v, t_v + 0.55, f"{t_v:.1f} K", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=PALETTE["vermilion"], bbox=lbl_bbox_5d, zorder=6)

        ax.set_xticks(hf_vals)
        ax.set_xticklabels([f"{v:.2f}x" for v in hf_vals])
        ax.set_xlim(float(np.min(hf_vals)) - 0.08, float(np.max(hf_vals)) + 0.08)
        ax.set_xlabel(r"$h_{o,\mathrm{eff}}$ Scaling Factor (-)")
        ax.set_ylabel("Net MeOH Yield (%)", color=PALETTE["green"])
        ax_r.set_ylabel(r"Peak Bulk Temp $T_{\mathrm{max,exo}}$ (K)", color=PALETTE["vermilion"])
        ax.set_title(r"(d) Sensitivity to $h_{o,\mathrm{eff}}$ Scaling ($\pm 30\%$)", loc="left", pad=8)

        combined_lines = l1 + l_ref + l2 + [l_lim]
        ax.legend(combined_lines, [ln.get_label() for ln in combined_lines], loc="lower left", fontsize=7.8, ncol=2)
    else:
        ax.text(0.5, 0.5, r"$h_{o,\mathrm{eff}}$ scaling sensitivity data not provided", transform=ax.transAxes, ha="center", va="center")
        ax.set_title(r"(d) Sensitivity to $h_{o,\mathrm{eff}}$ Scaling ($\pm 30\%$)", loc="left", pad=8)

    fig.tight_layout()
    _save_pub_figure(fig, out_path)
