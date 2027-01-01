"""Zero-hand-copy LaTeX table, metric macro, and publication vector PDF generator (`make figures`)."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

RESULTS_DIR = Path(__file__).parent / "results"
PAPER_DIR = Path(__file__).parent.parent / "paper"
TABLES_DIR = PAPER_DIR / "tables"
FIGURES_DIR = PAPER_DIR / "figures"

# Publication typography: TrueType Type 42 fonts, 8-9 pt at 1:1 print width (7.0 in figure*)
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.size": 8.5,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.3,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.3,
        "axes.linewidth": 0.7,
        "figure.dpi": 150,
    }
)


def _read_csv(name: str) -> list[dict[str, str]]:
    with (RESULTS_DIR / name).open("r", newline="") as f:
        return list(csv.DictReader(f))


def _find(rows: list[dict[str, str]], **cond: str) -> dict[str, str]:
    for r in rows:
        if all(r.get(k) == v for k, v in cond.items()):
            return r
    raise KeyError(f"Row not found for {cond}")


def _clean_method_tex(raw: str) -> str:
    mapping = {
        "Laplace (u_H)": r"Laplace ($u_H$)",
        "Dir-0 Raw (eps=20D)": r"Dir-0 Raw ($\epsilon=20D$)",
        "Neu-0 Raw (eps=0.08D)": r"Neu-0 Raw ($\epsilon=0.08D$)",
        "H1 De-warped (eps=20D)": r"Slab-Inverse ($\epsilon=20D$)",
        "H2 Box-Cox (eps=20D)": r"Box-Cox $q$-Log ($\epsilon=20D$)",
        "H2 Box-Cox (eps=0.08D)": r"Box-Cox $q$-Log ($\epsilon=0.08D$)",
        "Godunov-Newton (eps=1e-5 D)": r"Godunov-Newton ($\epsilon=10^{-5}D$)",
        "Godunov-Newton (eps=0)": r"Godunov-Newton ($\epsilon=0$)",
        "Oberman 16-dir AMLE": r"Graph 16-dir AMLE",
        "H3 Weighted Elliptic": r"Weighted Elliptic",
        "H5 Exact-DMP (eps=0.08D)": r"Unlogged Ratio ($\epsilon=0.08D$)",
        "p-Harmonic (p=8)": r"$p$-Harmonic ($p=8$)",
        "Heat Method (2-wall)": r"Heat Method (2-wall)",
        "Exact v_E (EDT)": r"Exact $v_E$ (EDT)",
    }
    return mapping.get(raw, raw)


def _clean_domain_tex(raw: str) -> str:
    mapping = {
        "eccentric_square_annulus": "Eccentric Annulus",
        "solid_l_bracket": "L-Bracket ($N_h=0$)",
        "solid_stadium": "Solid Stadium ($N_h=0$)",
        "u_shape": "U-Shape ($N_h=0$)",
        "dumbbell_alcove": "Dumbbell Alcove",
        "multi_hole_collinear_3": "Collinear 3-Hole",
        "multi_hole_disparate_2": "Disparate 2-Hole",
        "multi_hole_asymmetric_3": "Asymmetric 3-Hole",
        "concentric_annulus": "Concentric Annulus",
        "naca0012_airfoil": "NACA 0012 Airfoil",
        "tube_bank_3cyl": "3-Cyl. Tube Bank",
    }
    return mapping.get(raw, raw)


def _sci_tex(val_str: str) -> str:
    v = float(val_str)
    if v == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(v))))
    mant = v / (10.0 ** exp)
    return f"{mant:.2f}\\times 10^{{{exp}}}"


def _clean_cpu_tex(raw: str) -> str:
    return raw.replace("_", r"\_")


def generate_latex_macros_and_tables() -> None:
    """Read strictly from benchmarks/results/*.csv and emit paper/tables/metrics.tex & tab_*.tex."""
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    conv = _read_csv("convergence_annulus.csv")
    abl = _read_csv("solver_ablation.csv")
    scale = _read_csv("solver_scaling.csv")
    hdiag = _read_csv("homotopy_diagnostics.csv")
    am = _read_csv("am_kinematics.csv")
    fin = _read_csv("tapering_fin_10to1.csv")
    stack = _read_csv("stack_25d_speedup.csv")
    mh = _read_csv("multi_hole_atlas.csv")
    meta = _read_csv("metamaterial_homogenization.csv")
    glat = _read_csv("brps_graded_lattice.csv")
    gmsh = _read_csv("external_gmsh_baseline.csv")
    slicer = _read_csv("external_slicer_baseline.csv")
    wfc = _read_csv("wfc_connectivity.csv")

    r_lap_ecc = _find(abl, domain="eccentric_square_annulus", method="Laplace (u_H)")
    r_dir0 = _find(abl, domain="eccentric_square_annulus", method="Dir-0 Raw (eps=20D)")
    r_boxcox = _find(abl, domain="eccentric_square_annulus", method="H2 Box-Cox (eps=20D)")
    r_h2_08 = _find(abl, domain="eccentric_square_annulus", method="H2 Box-Cox (eps=0.08D)")
    r_gn5 = _find(abl, domain="eccentric_square_annulus", method="Godunov-Newton (eps=1e-5 D)")
    r_gn0 = _find(abl, domain="eccentric_square_annulus", method="Godunov-Newton (eps=0)")
    r_amle_ecc = _find(abl, domain="eccentric_square_annulus", method="Oberman 16-dir AMLE")
    r_p8 = _find(abl, domain="eccentric_square_annulus", method="p-Harmonic (p=8)")
    r_heat = _find(abl, domain="eccentric_square_annulus", method="Heat Method (2-wall)")

    r_lb_gn0 = _find(abl, domain="solid_l_bracket", method="Godunov-Newton (eps=0)")
    r_lb_h2 = _find(abl, domain="solid_l_bracket", method="H2 Box-Cox (eps=20D)")

    r_db_ve = _find(abl, domain="dumbbell_alcove", method="Exact v_E (EDT)")
    r_db_gn0 = _find(abl, domain="dumbbell_alcove", method="Godunov-Newton (eps=0)")
    r_db_amle = _find(abl, domain="dumbbell_alcove", method="Oberman 16-dir AMLE")
    r_db_h3 = _find(abl, domain="dumbbell_alcove", method="H3 Weighted Elliptic")
    r_db_h5 = _find(abl, domain="dumbbell_alcove", method="H5 Exact-DMP (eps=0.08D)")
    r_db_heat = _find(abl, domain="dumbbell_alcove", method="Heat Method (2-wall)")

    # Homotopy switching jump & Jacobian positivity diagnostics
    r_hd_ecc0 = _find(hdiag, domain="eccentric_square_annulus", eps_label="0")
    r_hd_lb0 = _find(hdiag, domain="solid_l_bracket", eps_label="0")
    r_hd_db08 = _find(hdiag, domain="dumbbell_alcove", eps_label="0.08D")
    r_hd_db0 = _find(hdiag, domain="dumbbell_alcove", eps_label="0")

    # Scaling finest V (~8940) across ALL 5 solvers
    max_v = max(int(r["vertices"]) for r in scale)
    r_sc_h2 = _find(scale, vertices=str(max_v), method="H2 Box-Cox (eps=0.08D)")
    r_sc_heat = _find(scale, vertices=str(max_v), method="Heat Method (2-wall)")
    r_sc_p8 = _find(scale, vertices=str(max_v), method="p-Harmonic (p=8)")
    r_sc_amle = _find(scale, vertices=str(max_v), method="Oberman 16-dir AMLE")
    r_sc_gn = _find(scale, vertices=str(max_v), method="Godunov-Newton (eps=0)")
    sc_vs_heat = float(r_sc_heat["time_ms"]) / max(float(r_sc_h2["time_ms"]), 1e-6)
    sc_vs_p8 = float(r_sc_p8["time_ms"]) / max(float(r_sc_h2["time_ms"]), 1e-6)

    # AM 4 geometries + External PrusaSlicer Arachne
    r_lb_sp = _find(am, geometry="Solid L-Bracket (h=0)", strategy="BRPS Single-Stroke Spiral")
    r_lb_co = _find(am, geometry="Solid L-Bracket (h=0)", strategy="Classic Concentric Loops")
    r_ab_sp = _find(am, geometry="Annular Bracket", strategy="BRPS Single-Stroke Spiral")
    r_ab_co = _find(am, geometry="Annular Bracket", strategy="Classic Concentric Loops")
    r_sq_sp = _find(am, geometry="Square Bracket (90° Corners)", strategy="BRPS Single-Stroke Spiral")
    r_sq_co = _find(am, geometry="Square Bracket (90° Corners)", strategy="Classic Concentric Loops")
    r_ec_sp = _find(am, geometry="Eccentric Annulus", strategy="BRPS Single-Stroke Spiral")
    r_ec_co = _find(am, geometry="Eccentric Annulus", strategy="Classic Concentric Loops")

    r_sl_brps = next(r for r in slicer if "BRPS" in r["tool"])
    r_sl_ar = next(r for r in slicer if "Arachne" in r["tool"])
    ar_saved_pct = (
        100.0 * (float(r_sl_ar["layer_time_s"]) - float(r_sl_brps["layer_time_s"])) / float(r_sl_ar["layer_time_s"])
        if r_sl_ar["layer_time_s"]
        else 0.0
    )

    r_fin_fix = fin[0]
    r_fin_mat = _find(fin, strategy="MAT Nearest-Int (Smooth)")
    r_fin_mat_w = _find(fin, strategy="MAT Nearest-Int (Wavy)")
    r_fin_tb = _find(fin, strategy="BRPS Hysteresis (Smooth)")
    r_fin_tb_w = _find(fin, strategy="BRPS Hysteresis (Wavy)")
    r_st_base = stack[0]
    r_st_acc = stack[1]
    r_st_f_base = stack[2] if len(stack) >= 4 else stack[0]
    r_st_f_acc = stack[3] if len(stack) >= 4 else stack[1]

    r_mh_c_u = _find(mh, domain="multi_hole_collinear_3", mode="Unconstrained Capacity")
    r_mh_c_l = _find(mh, domain="multi_hole_collinear_3", mode="Monotone-Collar Cone LP")
    r_mh_c_v = _find(mh, domain="multi_hole_collinear_3", mode="Voronoi-Screened Atlas")
    r_mh_d_u = _find(mh, domain="multi_hole_disparate_2", mode="Unconstrained Capacity")
    r_mh_d_l = _find(mh, domain="multi_hole_disparate_2", mode="Monotone-Collar Cone LP")
    r_mh_d_v = _find(mh, domain="multi_hole_disparate_2", mode="Voronoi-Screened Atlas")
    r_mh_a_u = _find(mh, domain="multi_hole_asymmetric_3", mode="Unconstrained Capacity")
    r_mh_a_l = _find(mh, domain="multi_hole_asymmetric_3", mode="Monotone-Collar Cone LP")
    r_mh_a_v = _find(mh, domain="multi_hole_asymmetric_3", mode="Voronoi-Screened Atlas")

    r_m75 = _find(meta, alpha_deg="75.0")
    r_m65 = _find(meta, alpha_deg="65.0")
    r_m60 = _find(meta, alpha_deg="60.0")
    r_m55 = _find(meta, alpha_deg="55.0")
    r_m50 = _find(meta, alpha_deg="50.0")
    r_m45 = _find(meta, alpha_deg="45.0")

    r_gl_ecc = _find(glat, domain="eccentric_bracket_eikonal")
    r_gl_lb = _find(glat, domain="solid_l_bracket")

    r_ca_brps = _find(gmsh, domain="concentric_annulus", tool="BRPS O-Grid")
    r_ca_gmsh = _find(gmsh, domain="concentric_annulus", tool="Gmsh BoundaryLayer")
    r_af_brps = _find(gmsh, domain="naca0012_airfoil", tool="BRPS O-Grid")
    r_af_gmsh = _find(gmsh, domain="naca0012_airfoil", tool="Gmsh BoundaryLayer")
    r_tb_brps = _find(gmsh, domain="tube_bank_3cyl", tool="BRPS Voronoi-Atlas O-Grid")
    r_tb_gmsh = _find(gmsh, domain="tube_bank_3cyl", tool="Gmsh BoundaryLayer")

    exact_ca_energy = 2.0 * math.pi / math.log(1.0 / 0.3)
    ca_brps_err_pct = 100.0 * abs(float(r_ca_brps["fem_energy"]) - exact_ca_energy) / exact_ca_energy
    ca_gmsh_err_pct = 100.0 * abs(float(r_ca_gmsh["fem_energy"]) - exact_ca_energy) / exact_ca_energy
    af_energy_diff_pct = (
        100.0 * abs(float(r_af_brps["fem_energy"]) - float(r_af_gmsh["fem_energy"])) / float(r_af_gmsh["fem_energy"])
    )

    conv_rate = math.log(float(conv[0]["l2_error"]) / float(conv[-1]["l2_error"])) / math.log(
        float(conv[-1]["N"]) / float(conv[0]["N"])
    )
    speedup_h2_vs_p8 = float(r_p8["time_ms"]) / max(float(r_h2_08["time_ms"]), 1e-6)
    ratio_amle_vs_h2 = float(r_amle_ecc["time_ms"]) / max(float(r_h2_08["time_ms"]), 1e-6)

    macros = [
        "% Auto-generated by benchmarks/generate_figures.py - DO NOT HAND-EDIT",
        f"\\newcommand{{\\metricCpuLabel}}{{{_clean_cpu_tex(r_lap_ecc['cpu'])}}}",
        f"\\newcommand{{\\metricEccVerts}}{{{r_lap_ecc['vertices']}}}",
        f"\\newcommand{{\\metricEccFaces}}{{{r_lap_ecc['faces']}}}",
        f"\\newcommand{{\\metricLbVerts}}{{{r_lb_gn0['vertices']}}}",
        f"\\newcommand{{\\metricLbFaces}}{{{r_lb_gn0['faces']}}}",
        f"\\newcommand{{\\metricLbBoxCoxLinf}}{{{r_lb_h2['linf_to_uH']}}}",
        f"\\newcommand{{\\metricLbGnVeErr}}{{{r_lb_gn0['linf_to_vE']}}}",
        f"\\newcommand{{\\metricLbGnRatio}}{{{r_lb_gn0['p95_p5_ratio']}}}",
        f"\\newcommand{{\\metricDbVerts}}{{{r_db_ve['vertices']}}}",
        f"\\newcommand{{\\metricDbFaces}}{{{r_db_ve['faces']}}}",
        f"\\newcommand{{\\metricConvRate}}{{{conv_rate:.2f}}}",
        f"\\newcommand{{\\metricConvFinestLtwo}}{{{_sci_tex(conv[-1]['l2_error'])}}}",
        f"\\newcommand{{\\metricLaplaceEccMs}}{{{r_lap_ecc['time_ms']}}}",
        f"\\newcommand{{\\metricBoxCoxLinf}}{{{r_boxcox['linf_to_uH']}}}",
        f"\\newcommand{{\\metricDirZeroSat}}{{{r_dir0['linf_to_uH']}}}",
        f"\\newcommand{{\\metricHtwoZeroEightMs}}{{{r_h2_08['time_ms']}}}",
        f"\\newcommand{{\\metricGodunovItersZero}}{{{r_gn0['iters']}}}",
        f"\\newcommand{{\\metricGodunovItersFive}}{{{r_gn5['iters']}}}",
        f"\\newcommand{{\\metricGodunovEccMs}}{{{r_gn0['time_ms']}}}",
        f"\\newcommand{{\\metricGodunovEccVeErr}}{{{r_gn0['linf_to_vE']}}}",
        f"\\newcommand{{\\metricGodunovDbVeErr}}{{{r_db_gn0['linf_to_vE']}}}",
        f"\\newcommand{{\\metricHeatEccVeErr}}{{{r_heat['linf_to_vE']}}}",
        f"\\newcommand{{\\metricHeatDbVeErr}}{{{r_db_heat['linf_to_vE']}}}",
        f"\\newcommand{{\\metricAmleEccMs}}{{{r_amle_ecc['time_ms']}}}",
        f"\\newcommand{{\\metricAmleDbMs}}{{{r_db_amle['time_ms']}}}",
        f"\\newcommand{{\\metricPHarmonicMs}}{{{r_p8['time_ms']}}}",
        f"\\newcommand{{\\metricPHarmonicIters}}{{{r_p8['iters']}}}",
        f"\\newcommand{{\\metricHeatEccLinf}}{{{r_heat['linf_to_uH']}}}",
        f"\\newcommand{{\\metricHeatEccMs}}{{{r_heat['time_ms']}}}",
        f"\\newcommand{{\\metricSpeedupVsPHarmonic}}{{{speedup_h2_vs_p8:.1f}\\times}}",
        f"\\newcommand{{\\metricAmleSlowdownVsHtwo}}{{{ratio_amle_vs_h2:.1f}\\times}}",
        f"\\newcommand{{\\metricScaleMaxV}}{{{max_v:,}}}",
        f"\\newcommand{{\\metricScaleBoxCoxMs}}{{{r_sc_h2['time_ms']}}}",
        f"\\newcommand{{\\metricScaleHeatMs}}{{{r_sc_heat['time_ms']}}}",
        f"\\newcommand{{\\metricScalePHarmMs}}{{{r_sc_p8['time_ms']}}}",
        f"\\newcommand{{\\metricScaleAmleSec}}{{{float(r_sc_amle['time_ms'])/1000.0:.1f}}}",
        f"\\newcommand{{\\metricScaleGnSec}}{{{float(r_sc_gn['time_ms'])/1000.0:.1f}}}",
        f"\\newcommand{{\\metricScaleVsHeat}}{{{sc_vs_heat:.1f}\\times}}",
        f"\\newcommand{{\\metricScaleVsPHarm}}{{{sc_vs_p8:.1f}\\times}}",
        f"\\newcommand{{\\metricSwitchEccEps}}{{{float(r_hd_ecc0['eps_star_over_D']):.3f}D}}",
        f"\\newcommand{{\\metricSwitchEccJump}}{{{float(r_hd_ecc0['switch_linf_jump']):.4f}}}",
        f"\\newcommand{{\\metricBlendEccJump}}{{{float(r_hd_ecc0['blended_linf_jump']):.5f}}}",
        f"\\newcommand{{\\metricSwitchDbEps}}{{{float(r_hd_db0['eps_star_over_D']):.3f}D}}",
        f"\\newcommand{{\\metricSwitchDbJump}}{{{float(r_hd_db0['switch_linf_jump']):.4f}}}",
        f"\\newcommand{{\\metricJacLbPosPct}}{{{float(r_hd_lb0['pos_det_pct']):.1f}\\%}}",
        f"\\newcommand{{\\metricJacDbZeroEightPosPct}}{{{float(r_hd_db08['pos_det_pct']):.1f}\\%}}",
        f"\\newcommand{{\\metricJacDbZeroPosPct}}{{{float(r_hd_db0['pos_det_pct']):.2f}\\%}}",
        f"\\newcommand{{\\metricJacDbZeroMinAng}}{{{r_hd_db0['min_shear_angle_deg']}^\\circ}}",
        f"\\newcommand{{\\metricDumbbellExtremaVE}}{{{r_db_ve['interior_extrema']}}}",
        f"\\newcommand{{\\metricDumbbellExtremaGN}}{{{r_db_gn0['interior_extrema']}}}",
        f"\\newcommand{{\\metricDumbbellExtremaAMLE}}{{{r_db_amle['interior_extrema']}}}",
        f"\\newcommand{{\\metricDumbbellExtremaHthree}}{{{r_db_h3['interior_extrema']}}}",
        f"\\newcommand{{\\metricDumbbellExtremaHfive}}{{{r_db_h5['interior_extrema']}}}",
        f"\\newcommand{{\\metricLbSpiralSavedPct}}{{{r_lb_sp['time_saved_pct']}\\%}}",
        f"\\newcommand{{\\metricLbConcRetractions}}{{{int(float(r_lb_co['retractions']))}}}",
        f"\\newcommand{{\\metricSpiralTime}}{{{r_ab_sp['layer_time_s']}}}",
        f"\\newcommand{{\\metricConcTime}}{{{r_ab_co['layer_time_s']}}}",
        f"\\newcommand{{\\metricSpiralTimeSavedPct}}{{{r_ab_sp['time_saved_pct']}\\%}}",
        f"\\newcommand{{\\metricConcRetractions}}{{{int(float(r_ab_co['retractions']))}}}",
        f"\\newcommand{{\\metricSqSpiralSavedPct}}{{{r_sq_sp['time_saved_pct']}\\%}}",
        f"\\newcommand{{\\metricSqConcRetractions}}{{{int(float(r_sq_co['retractions']))}}}",
        f"\\newcommand{{\\metricEcSpiralSavedPct}}{{{r_ec_sp['time_saved_pct']}\\%}}",
        f"\\newcommand{{\\metricEcConcRetractions}}{{{int(float(r_ec_co['retractions']))}}}",
        f"\\newcommand{{\\metricArachneBrpsTime}}{{{float(r_sl_brps['layer_time_s']):.2f}}}",
        f"\\newcommand{{\\metricArachneBrpsVoid}}{{{r_sl_brps['void_pct']}\\%}}",
        f"\\newcommand{{\\metricArachneBrpsOverfill}}{{{r_sl_brps['overfill_pct']}\\%}}",
        f"\\newcommand{{\\metricArachneTime}}{{{float(r_sl_ar['layer_time_s']):.2f}}}",
        f"\\newcommand{{\\metricArachneRetractions}}{{{r_sl_ar['retractions']}}}",
        f"\\newcommand{{\\metricArachneTravel}}{{{float(r_sl_ar['travel_mm']):.1f}}}",
        f"\\newcommand{{\\metricArachneVoid}}{{{r_sl_ar['void_pct']}\\%}}",
        f"\\newcommand{{\\metricArachneOverfill}}{{{r_sl_ar['overfill_pct']}\\%}}",
        f"\\newcommand{{\\metricArachneSavedPct}}{{{ar_saved_pct:.1f}\\%}}",
        f"\\newcommand{{\\metricFinFixedPrintable}}{{{r_fin_fix['printable_pct']}\\%}}",
        f"\\newcommand{{\\metricFinFixedVoid}}{{{r_fin_fix['void_area_pct']}\\%}}",
        f"\\newcommand{{\\metricFinMatTransitions}}{{{r_fin_mat['transitions']}}}",
        f"\\newcommand{{\\metricFinMatWavyTransitions}}{{{r_fin_mat_w['transitions']}}}",
        f"\\newcommand{{\\metricFinTBWavyTransitions}}{{{r_fin_tb_w['transitions']}}}",
        f"\\newcommand{{\\metricFinTBPrintable}}{{{r_fin_tb['printable_pct']}\\%}}",
        f"\\newcommand{{\\metricFinTBVoid}}{{{r_fin_tb['void_area_pct']}\\%}}",
        f"\\newcommand{{\\metricFinTransitions}}{{{r_fin_tb['transitions']}}}",
        f"\\newcommand{{\\metricFinTBMinW}}{{{r_fin_tb['min_width_mm']}}}",
        f"\\newcommand{{\\metricFinTBMaxW}}{{{r_fin_tb['max_width_mm']}}}",
        f"\\newcommand{{\\metricStackVerts}}{{{r_st_base['vertices_per_layer']}}}",
        f"\\newcommand{{\\metricStackBaseMs}}{{{r_st_base['total_time_ms']}}}",
        f"\\newcommand{{\\metricStackAccelMs}}{{{r_st_acc['total_time_ms']}}}",
        f"\\newcommand{{\\metricStackSpeedup}}{{{r_st_acc['speedup']}\\times}}",
        f"\\newcommand{{\\metricStackPcgIters}}{{{r_st_acc['mean_pcg_iters']}}}",
        f"\\newcommand{{\\metricStackFineVerts}}{{{int(r_st_f_base['vertices_per_layer']):,}}}",
        f"\\newcommand{{\\metricStackFineBaseMs}}{{{r_st_f_base['total_time_ms']}}}",
        f"\\newcommand{{\\metricStackFineAccelMs}}{{{r_st_f_acc['total_time_ms']}}}",
        f"\\newcommand{{\\metricStackFineSpeedup}}{{{r_st_f_acc['speedup']}\\times}}",
        f"\\newcommand{{\\metricStackFinePcgIters}}{{{r_st_f_acc['mean_pcg_iters']}}}",
        f"\\newcommand{{\\metricMHColUnconSpan}}{{{float(r_mh_c_u['collar_u_span_pct']):.0f}\\%}}",
        f"\\newcommand{{\\metricMHDispUnconSpan}}{{{float(r_mh_d_u['collar_u_span_pct']):.0f}\\%}}",
        f"\\newcommand{{\\metricMHAsymUnconSpan}}{{{float(r_mh_a_u['collar_u_span_pct']):.0f}\\%}}",
        f"\\newcommand{{\\metricGradedEccCells}}{{{r_gl_ecc['cells']}}}",
        f"\\newcommand{{\\metricGradedEccPas}}{{{r_gl_ecc['passive_cells']}}}",
        f"\\newcommand{{\\metricGradedEccVart}}{{{r_gl_ecc['vart_cells']}}}",
        f"\\newcommand{{\\metricGradedEccMinAlpha}}{{{r_gl_ecc['min_alpha_deg']}^\\circ}}",
        f"\\newcommand{{\\metricGradedEccMeanExPas}}{{{r_gl_ecc['passive_mean_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricGradedEccMeanExVart}}{{{r_gl_ecc['vart_mean_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricGradedEccMinExPas}}{{{r_gl_ecc['passive_min_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricGradedEccMinExVart}}{{{r_gl_ecc['vart_min_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricGradedEccEtaPas}}{{{r_gl_ecc['passive_mean_eta']}}}",
        f"\\newcommand{{\\metricGradedEccEtaVart}}{{{r_gl_ecc['vart_mean_eta']}}}",
        f"\\newcommand{{\\metricGradedLbCells}}{{{r_gl_lb['cells']}}}",
        f"\\newcommand{{\\metricGradedLbWarn}}{{{r_gl_lb['warn_cells']}}}",
        f"\\newcommand{{\\metricGradedLbMinAlpha}}{{{r_gl_lb['min_alpha_deg']}^\\circ}}",
        f"\\newcommand{{\\metricGradedLbMinExPas}}{{{r_gl_lb['passive_min_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricGradedLbMinExVart}}{{{r_gl_lb['vart_min_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricMHColUnconDn}}{{{r_mh_c_u['min_dn_u']}}}",
        f"\\newcommand{{\\metricMHColLpDn}}{{{r_mh_c_l['min_dn_u']}}}",
        f"\\newcommand{{\\metricMHDispUnconDn}}{{{r_mh_d_u['min_dn_u']}}}",
        f"\\newcommand{{\\metricMHDispLpDn}}{{{r_mh_d_l['min_dn_u']}}}",
        f"\\newcommand{{\\metricMHAsymUnconDn}}{{{r_mh_a_u['min_dn_u']}}}",
        f"\\newcommand{{\\metricMHAsymLpDn}}{{{r_mh_a_l['min_dn_u']}}}",
        f"\\newcommand{{\\metricMHVorSaddles}}{{{r_mh_c_v['patch_saddles']}}}",
        f"\\newcommand{{\\metricMHColBimdf}}{{{r_mh_c_v['bimdf_seams']}}}",
        f"\\newcommand{{\\metricMHDispBimdf}}{{{r_mh_d_v['bimdf_seams']}}}",
        f"\\newcommand{{\\metricMHAsymBimdf}}{{{r_mh_a_v['bimdf_seams']}}}",
        f"\\newcommand{{\\metricVarTSeventyFiveEx}}{{{r_m75['vart_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSeventyFiveSpecEx}}{{{r_m75['vart_spec_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSeventyFiveEy}}{{{r_m75['vart_Ey_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSeventyFiveNu}}{{{r_m75['vart_nu_xy']}}}",
        f"\\newcommand{{\\metricVarTSeventyFiveEta}}{{{r_m75['vart_eta']}}}",
        f"\\newcommand{{\\metricVarTSixtyFiveMu}}{{{r_m65['beltrami_mu']}}}",
        f"\\newcommand{{\\metricVarTSixtyFiveEx}}{{{r_m65['vart_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSixtyFiveSpecEx}}{{{r_m65['vart_spec_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSixtyFiveEy}}{{{r_m65['vart_Ey_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSixtyFiveNu}}{{{r_m65['vart_nu_xy']}}}",
        f"\\newcommand{{\\metricVarTSixtyFiveEta}}{{{r_m65['vart_eta']}}}",
        f"\\newcommand{{\\metricVarTSixtyFiveRho}}{{{r_m65['vart_rho_ratio']}}}",
        f"\\newcommand{{\\metricVarTSixtyFiveGap}}{{{r_m65['vart_min_gap']}}}",
        f"\\newcommand{{\\metricVarTSixtyFiveAng}}{{{r_m65['vart_min_angle_deg']}^\\circ}}",
        f"\\newcommand{{\\metricVarTSixtyEx}}{{{r_m60['vart_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSixtySpecEx}}{{{r_m60['vart_spec_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSixtyEy}}{{{r_m60['vart_Ey_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTSixtyNu}}{{{r_m60['vart_nu_xy']}}}",
        f"\\newcommand{{\\metricVarTSixtyEta}}{{{r_m60['vart_eta']}}}",
        f"\\newcommand{{\\metricVarTSixtyRho}}{{{r_m60['vart_rho_ratio']}}}",
        f"\\newcommand{{\\metricVarTSixtyGap}}{{{r_m60['vart_min_gap']}}}",
        f"\\newcommand{{\\metricVarTSixtyAng}}{{{r_m60['vart_min_angle_deg']}^\\circ}}",
        f"\\newcommand{{\\metricVarTFiftyFiveEx}}{{{r_m55['vart_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTFiftyEx}}{{{r_m50['vart_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTFiftySpecEx}}{{{r_m50['vart_spec_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTFiftyRho}}{{{r_m50['vart_rho_ratio']}}}",
        f"\\newcommand{{\\metricPassiveFiftyEx}}{{{r_m50['passive_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTFiftyFiveAng}}{{{r_m55['vart_min_angle_deg']}^\\circ}}",
        f"\\newcommand{{\\metricVarTFiftyAng}}{{{r_m50['vart_min_angle_deg']}^\\circ}}",
        f"\\newcommand{{\\metricPassiveSixtyFiveEx}}{{{r_m65['passive_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricPassiveSixtyEx}}{{{r_m60['passive_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricPassiveFortyFiveEx}}{{{r_m45['passive_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTFortyFiveEx}}{{{r_m45['vart_Ex_pct']}\\%}}",
        f"\\newcommand{{\\metricVarTFortyFiveGap}}{{{r_m45['vart_min_gap']}}}",
        f"\\newcommand{{\\metricOgridCaBrpsMinSJ}}{{{r_ca_brps['min_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridCaBrpsMeanSJ}}{{{r_ca_brps['mean_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridCaBrpsSkew}}{{{r_ca_brps['max_skewness']}}}",
        f"\\newcommand{{\\metricOgridCaGmshMinSJ}}{{{r_ca_gmsh['min_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridCaBrpsEnergy}}{{{r_ca_brps['fem_energy']}}}",
        f"\\newcommand{{\\metricOgridCaGmshEnergy}}{{{r_ca_gmsh['fem_energy']}}}",
        f"\\newcommand{{\\metricOgridCaExactEnergy}}{{{exact_ca_energy:.4f}}}",
        f"\\newcommand{{\\metricOgridCaBrpsErrPct}}{{{ca_brps_err_pct:.2f}\\%}}",
        f"\\newcommand{{\\metricOgridCaGmshErrPct}}{{{ca_gmsh_err_pct:.2f}\\%}}",
        f"\\newcommand{{\\metricOgridAfBrpsMinSJ}}{{{r_af_brps['min_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridAfBrpsMeanSJ}}{{{r_af_brps['mean_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridAfGmshMinSJ}}{{{r_af_gmsh['min_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridAfBrpsEnergy}}{{{r_af_brps['fem_energy']}}}",
        f"\\newcommand{{\\metricOgridAfGmshEnergy}}{{{r_af_gmsh['fem_energy']}}}",
        f"\\newcommand{{\\metricOgridAfEnergyDiffPct}}{{{af_energy_diff_pct:.2f}\\%}}",
        f"\\newcommand{{\\metricOgridTbBrpsMinSJ}}{{{r_tb_brps['min_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridTbBrpsMeanSJ}}{{{r_tb_brps['mean_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridTbGmshMinSJ}}{{{r_tb_gmsh['min_scaled_jacobian']}}}",
        f"\\newcommand{{\\metricOgridTbGmshEnergy}}{{{r_tb_gmsh['fem_energy']}}}",
        f"\\newcommand{{\\metricWfcZeroIslandPct}}{{{wfc[0]['zero_island_rate_pct']}\\%}}",
    ]
    (TABLES_DIR / "metrics.tex").write_text("\n".join(macros) + "\n")

    # Table 1: Full-width Solver Ablation (core solvers + justified baselines; drops scattershot H3/H5)
    iterative_methods = {"Godunov-Newton (eps=1e-5 D)", "Godunov-Newton (eps=0)", "Oberman 16-dir AMLE", "p-Harmonic (p=8)"}
    keep_methods_full = (
        "Laplace (u_H)",
        "Dir-0 Raw (eps=20D)",
        "H2 Box-Cox (eps=20D)",
        "H2 Box-Cox (eps=0.08D)",
        "Godunov-Newton (eps=1e-5 D)",
        "Godunov-Newton (eps=0)",
        "Oberman 16-dir AMLE",
        "p-Harmonic (p=8)",
        "Heat Method (2-wall)",
        "Exact v_E (EDT)",
    )
    keep_methods_lb = (
        "H2 Box-Cox (eps=20D)",
        "H2 Box-Cox (eps=0.08D)",
        "Godunov-Newton (eps=0)",
        "Oberman 16-dir AMLE",
        "Heat Method (2-wall)",
    )
    t1 = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\footnotesize",
        r"\caption{Cold-run solver comparison on Eccentric Annulus ($V="
        + r_lap_ecc["vertices"]
        + r"$), non-convex Solid L-Bracket ($N_h=0$, $V="
        + r_lb_gn0["vertices"]
        + r"$, five core solvers), and Dumbbell Alcove ($V="
        + r_db_ve["vertices"]
        + r"$) on \metricCpuLabel{}. Times are medians of three runs after an LU cache flush; ``-'' marks direct solvers. Width metrics use local strip width $w=1/\|\nabla v\|$: coefficient of variation (CV), 95th-to-5th percentile ratio (P95/P5), and interior local extrema count (Ext.).}",
        r"\label{tab:solver_ablation}",
        r"\setlength{\tabcolsep}{4.6pt}",
        r"\begin{tabular}{llrrrrrrr}",
        r"\toprule",
        r"Domain & Method & Time (ms) & Iters & $\|v-u_H\|_\infty$ & $\|v-v_E\|_\infty$ & CV & P95/P5 & Ext. \\",
        r"\midrule",
    ]
    dom_order = [
        ("eccentric_square_annulus", "Ecc. Annulus", keep_methods_full),
        ("solid_l_bracket", r"L-Bracket ($N_h=0$)", keep_methods_lb),
        ("dumbbell_alcove", "Dumbbell Alcove", keep_methods_full),
    ]
    for di, (dkey, dlbl, mlist) in enumerate(dom_order):
        if di > 0:
            t1.append(r"\midrule")
        for r in abl:
            if r["domain"] == dkey and r["method"] in mlist:
                it_str = r["iters"] if r["method"] in iterative_methods else "-"
                t1.append(
                    f"{dlbl} & {_clean_method_tex(r['method'])} & {float(r['time_ms']):.2f} & {it_str} & "
                    f"{r['linf_to_uH']} & {r['linf_to_vE']} & {float(r['width_cv']):.3f} & {float(r['p95_p5_ratio']):.2f}$\\times$ & {r['interior_extrema']} \\\\"
                )
    t1 += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
    (TABLES_DIR / "tab_solver_ablation.tex").write_text("\n".join(t1) + "\n")

    # Table 2 (in Sec 5.1): Compact single-column Multi-Hole Atlas
    mh_dom_short = {
        "multi_hole_collinear_3": "Collinear 3",
        "multi_hole_disparate_2": "Disparate 2",
        "multi_hole_asymmetric_3": "Asymmetric 3",
    }
    mh_mode_short = {
        "Unconstrained Capacity": "Unconstrained",
        "Monotone-Collar Cone LP": "Collar Cone LP",
        "Voronoi-Screened Atlas": "Voronoi Atlas",
    }
    t3_mh = [
        r"\begin{table}[!ht]",
        r"\centering",
        r"\footnotesize",
        r"\caption{Multi-hole collar normal flux ($\min\partial_n u$), flux imbalance ratio (Imb., $\max q_j / \min q_j$), interior saddles (Sad.), and monotone collar coverage (Span).}",
        r"\label{tab:multihole}",
        r"\setlength{\tabcolsep}{2.6pt}",
        r"\begin{tabular}{llrrrr}",
        r"\toprule",
        r"Plate & Mode & $\min\partial_n u$ & Imb. & Sad. & Span \\",
        r"\midrule",
    ]
    prev_d = None
    for r in mh:
        if prev_d is not None and r["domain"] != prev_d:
            t3_mh.append(r"\midrule")
        prev_d = r["domain"]
        dn_tex = "$>0$" if ">" in r["min_dn_u"] else f"{float(r['min_dn_u']):+.3f}"
        imb_tex = f"{float(r['flux_imbalance']):.2f}"
        sp_tex = f"{float(r['collar_u_span_pct']):.0f}\\%"
        t3_mh.append(
            f"{mh_dom_short[r['domain']]} & {mh_mode_short[r['mode']]} & {dn_tex} & "
            f"{imb_tex} & {r['patch_saddles']} & {sp_tex} \\\\"
        )
    t3_mh += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    (TABLES_DIR / "tab_multihole.tex").write_text("\n".join(t3_mh) + "\n")

    # Table 3 (in Sec 5.2): Compact single-column AM Kinematics (physically matched 0.40 mm nozzle tracks + PrusaSlicer Arachne)
    part_short = {
        "Solid L-Bracket (h=0)": r"L-Brkt ($N_h=0$)",
        "Annular Bracket": "Annular",
        "Square Bracket (90° Corners)": r"Square $90^\circ$",
        "Eccentric Annulus": "Eccentric",
    }
    t2_am = [
        r"\begin{table}[!ht]",
        r"\centering",
        r"\footnotesize",
        r"\caption{Simulated Klipper kinematics ($0.40$\,mm nozzle, $150$\,mm/s, $5000$\,mm/s$^2$, $0.14$\,s seam overhead) with sealed boundary rings on a non-convex L-bracket (L-Brkt, $N_h=0$), three brackets, and external (Ext.) PrusaSlicer 2.7.2 Arachne ($0.20$\,mm layer, $M=36$, matched $0.16\%$ void). Columns report tracks ($M$), layer time, savings (Save), retractions (Ret.), travel in mm (Trv.), and self-intersections (Int.).}",
        r"\label{tab:am_kinematics}",
        r"\setlength{\tabcolsep}{2.2pt}",
        r"\begin{tabular}{lrlrrrrr}",
        r"\toprule",
        r"Part & $M$ & Path & Time (s) & Save & Ret. & Trv. & Int. \\",
        r"\midrule",
    ]
    prev_g = None
    for r in am:
        if prev_g is not None and r["geometry"] != prev_g:
            t2_am.append(r"\midrule")
        prev_g = r["geometry"]
        g_lbl = part_short.get(r["geometry"], r["geometry"])
        s_lbl = "Spiral" if "BRPS" in r["strategy"] else "Loops"
        t_s = f"{float(r['layer_time_s']):.2f}"
        sv = f"{float(r['time_saved_pct']):.1f}\\%"
        trv = f"{float(r['travel_distance_mm']):.1f}"
        t2_am.append(
            f"{g_lbl} & {r['tracks']} & {s_lbl} & {t_s} & "
            f"{sv} & {int(float(r['retractions']))} & {trv} & {r['self_intersections']} \\\\"
        )
    if r_sl_ar["layer_time_s"]:
        t2_am.append(r"\midrule")
        t2_am.append(
            f"Annular (Ext.) & 36 & BRPS & {float(r_sl_brps['layer_time_s']):.2f} & "
            f"{ar_saved_pct:.1f}\\% & {int(float(r_sl_brps['retractions']))} & {float(r_sl_brps['travel_mm']):.1f} & 0 \\\\"
        )
        t2_am.append(
            f"Annular (Ext.) & 36 & Arachne & {float(r_sl_ar['layer_time_s']):.2f} & "
            f"0.0\\% & {int(float(r_sl_ar['retractions']))} & {float(r_sl_ar['travel_mm']):.1f} & 0 \\\\"
        )
    t2_am += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    (TABLES_DIR / "tab_am_kinematics.tex").write_text("\n".join(t2_am) + "\n")

    # Table 4: Full-width Metamaterial VAR-T with Specific Stiffness Ex/rho & 2-decimal angle
    t4_meta = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\footnotesize",
        r"\caption{Passive pullback versus Polar-Frame VAR-T on isolated periodic auxetic cells across shear angles $\alpha$ (lengths normalized to vertical strut $h_c=1$, $|\eta|\equiv|\eta_{xy,x}|$, relative density $\rho/\rho_0$, minimum joint angle $\angle_{\min}$, fabrication guard status Feas.). Guards require $3\times 3$ gap $\ge 0.04$, length $\ge 0.22$, angle $\ge 22.00^\circ$, and $t \in [0.042, 0.095]$. At $55^\circ$ and $50^\circ$, the active $22.00^\circ$ bound cuts $E_x$ to $44.1\%$ and $23.8\%$; at $45^\circ$, struts collide ($\text{Gap}=-0.095$).}",
        r"\label{tab:metamaterial}",
        r"\setlength{\tabcolsep}{3.8pt}",
        r"\begin{tabular}{rrrrrrrrrrrrr}",
        r"\toprule",
        r" & & \multicolumn{2}{c}{Passive} & \multicolumn{8}{c}{Polar-Frame VAR-T} & \\",
        r"\cmidrule(lr){3-4}\cmidrule(lr){5-12}",
        r"$\alpha$ ($^\circ$) & $|\mu|$ & $E_x$ & $|\eta|$ & $E_x$ & $E_x/\rho$ & $E_y$ & $\nu_{xy}$ & $|\eta|$ & $\rho/\rho_0$ & Gap & $\angle_{\min}$ & Feas. \\",
        r"\midrule",
    ]
    for r in meta:
        feas = "Yes" if r["vart_feasible"] == "True" else "No"
        ang_tex = f"{float(r['vart_min_angle_deg']):.2f}$^\\circ$"
        t4_meta.append(
            f"{float(r['alpha_deg']):.0f} & {r['beltrami_mu']} & "
            f"{r['passive_Ex_pct']}\\% & {r['passive_eta']} & "
            f"{r['vart_Ex_pct']}\\% & {r['vart_spec_Ex_pct']}\\% & {r['vart_Ey_pct']}\\% & {r['vart_nu_xy']} & {r['vart_eta']} & "
            f"{r['vart_rho_ratio']} & {r['vart_min_gap']} & {ang_tex} & {feas} \\\\"
        )
    t4_meta += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
    (TABLES_DIR / "tab_metamaterial.tex").write_text("\n".join(t4_meta) + "\n")

    # Table 5: Full-width O-Grid vs Gmsh BoundaryLayer + Q1/P1 FEM Energy
    t5_og = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\footnotesize",
        r"\caption{Pure-quad BRPS O-grid quality versus hybrid quad-triangle (q/t) Gmsh \texttt{BoundaryLayer}, reporting minimum and mean Scaled Jacobian (SJ), maximum equiangular skewness (Max Skew), and $Q_1$/$P_1$ finite-element Laplace energy ($E_{\text{FEM}}$). Exact concentric energy is $\metricOgridCaExactEnergy{}$. $^\dagger$Omitted because Voronoi patches impose Dirichlet cut walls inside the domain.}",
        r"\label{tab:ogrid}",
        r"\setlength{\tabcolsep}{6pt}",
        r"\begin{tabular}{llrrrrr}",
        r"\toprule",
        r"Domain & Tool & Elements & Min SJ & Mean SJ & Max Skew & $E_{\text{FEM}}$ \\",
        r"\midrule",
    ]
    order_doms = ["concentric_annulus", "naca0012_airfoil", "tube_bank_3cyl"]
    first = True
    for dkey in order_doms:
        sub = [r for r in gmsh if r["domain"] == dkey]
        if not sub:
            continue
        if not first:
            t5_og.append(r"\midrule")
        first = False
        for r in sub:
            q_cnt = int(r["quads"])
            t_cnt = int(r["tris"])
            elem_tex = f"{q_cnt} quads" if t_cnt == 0 else f"{q_cnt}q + {t_cnt}t"
            min_sj = f"{float(r['min_scaled_jacobian']):.4f}"
            mean_sj = f"{float(r['mean_scaled_jacobian']):.4f}"
            skew = f"{float(r['max_skewness']):.3f}"
            e_tex = f"{float(r['fem_energy']):.4f}" if r["fem_energy"] != "" else r"-$^\dagger$"
            t5_og.append(
                f"{_clean_domain_tex(r['domain'])} & {r['tool']} & {elem_tex} & "
                f"{min_sj} & {mean_sj} & {skew} & {e_tex} \\\\"
            )
    t5_og += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
    (TABLES_DIR / "tab_ogrid.tex").write_text("\n".join(t5_og) + "\n")


def _draw_auxetic_cell(
    ax: plt.Axes,
    nodes: np.ndarray,
    a1: np.ndarray,
    a2: np.ndarray,
    t_vec: np.ndarray,
    title: str,
    accent: str,
) -> None:
    """Draw one periodic re-entrant auxetic unit cell with true beam widths and lattice parallelogram."""
    beams = [
        (0, 1, 0, 0),
        (1, 2, 0, 0),
        (2, 1, 1, 0),
        (2, 3, 0, 1),
        (3, 0, 0, 0),
        (3, 0, 1, 0),
    ]
    origin = np.array([0.0, 0.0])
    box = np.vstack([origin, a1, a1 + a2, a2, origin])
    ax.plot(box[:, 0], box[:, 1], "--", color="#64748b", linewidth=0.9, zorder=1)
    for sx, sy in ((-1, 0), (1, 0), (0, 1), (0, -1)):
        shift_c = sx * a1 + sy * a2
        for (i, j, bx, by), tw in zip(beams, t_vec):
            p0 = nodes[i] + shift_c
            p1 = nodes[j] + bx * a1 + by * a2 + shift_c
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color="#cbd5e1", linewidth=max(1.2, tw * 32.0), solid_capstyle="round", zorder=2)
    for (i, j, bx, by), tw in zip(beams, t_vec):
        p0 = nodes[i]
        p1 = nodes[j] + bx * a1 + by * a2
        ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=accent, linewidth=max(1.8, tw * 42.0), solid_capstyle="round", zorder=3)
    ax.scatter(nodes[:, 0], nodes[:, 1], s=14, color="#0f172a", zorder=4)
    pts_all = np.vstack([box, nodes])
    cx, cy = 0.5 * (pts_all[:, 0].min() + pts_all[:, 0].max()), 0.5 * (pts_all[:, 1].min() + pts_all[:, 1].max())
    half = 0.95
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=8.3)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color("#cbd5e1")


def generate_figures() -> None:
    """Generate 7 crisp vector PDFs sized 1:1 to figure* width (7.0 in)."""
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    conv = _read_csv("convergence_annulus.csv")
    scale = _read_csv("solver_scaling.csv")
    meta = _read_csv("metamaterial_homogenization.csv")
    stack = _read_csv("stack_25d_speedup.csv")
    gmsh = _read_csv("external_gmsh_baseline.csv")
    mh = _read_csv("multi_hole_atlas.csv")

    from backends.metamaterial import precompensate_auxetic_cell, synthesize_graded_var_t_lattice
    from backends.ogrid import generate_ogrid
    from backends.spiralizer import generate_spiral_path, hysteresis_t_branching, mat_nearest_quantization
    from core.hygiene import sanitize_domain
    from core.jacobian import PullbackMap
    from core.mesh import triangulate_domain
    from core.pipeline import run_brps
    from core.retract import build_voronoi_screened_atlas, double_cover_slit_polygon, extract_medial_retract
    from core.solver import solve_amle_oberman, solve_field
    from datasets.presets import get_presets

    presets = get_presets()

    # =========================================================================
    # Fig 1: 4-Panel Mechanical-Part Walkthrough on Fine Mesh (Zero Corner Chord!)
    # =========================================================================
    p_ecc = presets["eccentric_square_annulus"]
    outer_mm = (np.asarray(p_ecc["outer"], dtype=np.float64) * 15.0).tolist()
    holes_mm = [(np.asarray(h, dtype=np.float64) * 15.0).tolist() for h in p_ecc["holes"]]
    res_b = run_brps(outer_mm, holes_mm, lam=0.5, h_max=1.1)
    assert res_b.pullback is not None and res_b.solution is not None
    m_b = res_b.mesh
    v_b = res_b.solution.v
    u_cut = res_b.solution.u_cut
    cut_verts = res_b.solution.cut_vertices
    cut_faces = res_b.solution.cut_faces
    cut_path = res_b.solution.cut_path or []
    sp_b = generate_spiral_path(res_b.pullback, n_tracks=10, samples_per_turn=160)

    fig, axes = plt.subplots(1, 4, figsize=(7.0, 2.08), constrained_layout=True)

    ax = axes[0]
    op = np.asarray(outer_mm + [outer_mm[0]])
    hp = np.asarray(holes_mm[0] + [holes_mm[0][0]])
    ax.fill(op[:, 0], op[:, 1], color="#e2e8f0", zorder=1)
    ax.fill(hp[:, 0], hp[:, 1], color="white", zorder=2)
    ax.plot(op[:, 0], op[:, 1], color="#0f172a", lw=1.4, zorder=3)
    ax.plot(hp[:, 0], hp[:, 1], color="#0284c7", lw=1.4, zorder=3)
    if len(cut_path) >= 2:
        cp = m_b.vertices[cut_path]
        ax.plot(cp[:, 0], cp[:, 1], color="#ef4444", lw=1.5, ls="--", zorder=4)
    ax.text(-13.5, 11.2, r"$\Gamma_0$", fontsize=8.0, color="#0f172a", fontweight="bold")
    ax.text(float(hp[:, 0].mean()) - 2.3, float(hp[:, 1].mean()) - 1.0, r"$\Gamma_1$", fontsize=8.0, color="#0284c7", fontweight="bold")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("(a) Part & Seam Cut")
    ax.set_aspect("equal")
    ax.set_xlim(-17, 17)
    ax.set_ylim(-17, 17)

    ax = axes[1]
    tcf = ax.tricontourf(m_b.vertices[:, 0], m_b.vertices[:, 1], m_b.faces, v_b, levels=16, cmap="viridis")
    ax.tricontour(m_b.vertices[:, 0], m_b.vertices[:, 1], m_b.faces, v_b, levels=8, colors="white", linewidths=0.45, alpha=0.85)
    if u_cut is not None and cut_verts is not None and cut_faces is not None:
        ax.tricontour(cut_verts[:, 0], cut_verts[:, 1], cut_faces, np.cos(2.0 * np.pi * u_cut), levels=5, colors="#fef08a", linewidths=0.45, alpha=0.8)
    cb = fig.colorbar(tcf, ax=ax, fraction=0.048, pad=0.03)
    cb.set_ticks([0.0, 0.5, 1.0])
    cb.ax.tick_params(labelsize=6.8)
    ax.set_xlabel("x (mm)")
    ax.set_yticks([])
    ax.set_title(r"(b) Field $v$ & $(u,v)$")
    ax.set_aspect("equal")
    ax.set_xlim(-17, 17)
    ax.set_ylim(-17, 17)

    ax = axes[2]
    ax.set_facecolor("#f8fafc")
    for ug in np.linspace(0, 1, 6):
        ax.axvline(ug, color="#cbd5e1", lw=0.6)
    for vg in np.linspace(0, 1, 6):
        ax.axhline(vg, color="#cbd5e1", lw=0.6)
    n_t = 10
    for k in range(n_t):
        v0 = 0.05 + 0.90 * k / n_t
        v1 = 0.05 + 0.90 * (k + 1) / n_t
        ax.plot([0.0, 1.0], [v0, v1], color="#0284c7", lw=1.0)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xticks([0, 0.5, 1])
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("u (periodic)")
    ax.set_ylabel("v (wall to hole)")
    ax.set_title(r"(c) Square $[0,1]^2$")
    ax.set_aspect("equal")

    ax = axes[3]
    ax.plot(op[:, 0], op[:, 1], color="#94a3b8", lw=0.9)
    ax.plot(hp[:, 0], hp[:, 1], color="#94a3b8", lw=0.9)
    ax.plot(sp_b.points[:, 0], sp_b.points[:, 1], color="#0284c7", lw=0.9)
    ax.scatter([sp_b.points[0, 0]], [sp_b.points[0, 1]], s=16, color="#10b981", zorder=5)
    ax.scatter([sp_b.points[-1, 0]], [sp_b.points[-1, 1]], s=16, color="#ef4444", zorder=5)
    ax.set_xlabel("x (mm)")
    ax.set_yticks([])
    ax.set_title("(d) Spiral (0 retr.)")
    ax.set_aspect("equal")
    ax.set_xlim(-17, 17)
    ax.set_ylim(-17, 17)

    fig.savefig(FIGURES_DIR / "fig1_pipeline.pdf")
    plt.close(fig)

    # =========================================================================
    # Fig 2: O(h^2) Convergence & Asymptotic Runtime Scaling (V up to 8,940)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.30), constrained_layout=True)
    hs = np.array([float(r["h"]) for r in conv])
    l2s = np.array([float(r["l2_error"]) for r in conv])
    linfs = np.array([float(r["linf_error"]) for r in conv])
    ax1.loglog(hs, l2s, "o-", label=r"$L_2$ error", color="#0284c7", markersize=4.5)
    ax1.loglog(hs, linfs, "s--", label=r"$L_\infty$ error", color="#f97316", markersize=4.0)
    ref_line = l2s[0] * (hs / hs[0]) ** 2
    ax1.loglog(hs, ref_line, "k:", label=r"$O(h^2)$ slope", lw=1.2)
    ax1.set_xticks([5e-3, 1e-2, 2e-2, 4e-2])
    ax1.set_xticklabels([r"$5\times10^{-3}$", r"$10^{-2}$", r"$2\times10^{-2}$", r"$4\times10^{-2}$"])
    ax1.xaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_xlabel(r"Radial mesh spacing $h$")
    ax1.set_ylabel("Error vs. exact harmonic")
    ax1.set_title("(a) Concentric Annulus Convergence")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax1.grid(True, which="both", alpha=0.25)

    series_cfg = [
        ("H2 Box-Cox (eps=0.08D)", "Box-Cox q-Log", "o-", "#0284c7"),
        ("Heat Method (2-wall)", "Heat (2-wall)", "s--", "#8b5cf6"),
        ("p-Harmonic (p=8)", "p-Harmonic (p=8)", "^-.", "#f97316"),
        ("Oberman 16-dir AMLE", "Graph AMLE", "d:", "#ef4444"),
        ("Godunov-Newton (eps=0)", "Godunov-Newton", "v-", "#10b981"),
    ]
    for mkey, lbl, fmt, col in series_cfg:
        sub = [r for r in scale if r["method"] == mkey]
        vs = [int(r["vertices"]) for r in sub]
        ts = [float(r["time_ms"]) for r in sub]
        ax2.loglog(vs, ts, fmt, label=lbl, color=col, markersize=4.2, lw=1.25)
    ax2.set_xlabel("Mesh vertices V (log scale)")
    ax2.set_ylabel("Cold-run time (ms)")
    ax2.set_title("(b) Asymptotic Solver Scaling")
    ax2.legend(loc="upper left", ncol=2, fontsize=6.4, frameon=True, framealpha=0.94)
    ax2.set_ylim(1.5, 450000.0)
    ax2.grid(True, which="both", alpha=0.25)
    fig.savefig(FIGURES_DIR / "fig2_convergence_and_walls.pdf")
    plt.close(fig)

    # =========================================================================
    # Fig 3: Non-Convex Solid L-Bracket (h=0) Q-MAT Pruning + Dumbbell Alcove
    # =========================================================================
    p_lb = presets["solid_l_bracket"]
    dom_lb = sanitize_domain(p_lb["outer"], ())
    # Raw unpruned Voronoi skeleton (spike_thresh=0, radius_ratio=0) vs Q-MAT pruned bent L-spine
    tree_raw = extract_medial_retract(dom_lb, sample_density=160, spike_thresh=0.0, radius_ratio=0.0)
    tree_lb = extract_medial_retract(dom_lb, sample_density=160)
    slit_lb = double_cover_slit_polygon(tree_lb, half_width=0.45)
    res_lb = run_brps(p_lb["outer"], [slit_lb.tolist()], lam=0.5, h_max=1.1)
    assert res_lb.pullback is not None
    sp_lb = generate_spiral_path(res_lb.pullback, n_tracks=8, samples_per_turn=128)

    p_db = presets["dumbbell_alcove"]
    dom_db = sanitize_domain(p_db["outer"], p_db["holes"])
    mesh_db = triangulate_domain(dom_db, h_max=dom_db.diag / 36.0)
    outer_dom_db = sanitize_domain(p_db["outer"], ())
    d0_ex = outer_dom_db.dist_to_boundary(mesh_db.vertices)
    hole_pts_db = mesh_db.vertices[mesh_db.inner_nodes]
    d1_ex = np.sqrt(np.min(np.sum((mesh_db.vertices[:, None, :] - hole_pts_db[None, :, :]) ** 2, axis=2), axis=1))
    v_ve = np.where(d0_ex + d1_ex > 1e-12, d0_ex / (d0_ex + d1_ex), 0.0)
    v_ve[mesh_db.outer_nodes] = 0.0
    v_ve[mesh_db.inner_nodes] = 1.0
    v_amle, _ = solve_amle_oberman(mesh_db)

    adj: list[set[int]] = [set() for _ in range(len(mesh_db.vertices))]
    for a, b, c in mesh_db.faces:
        adj[a].update((b, c))
        adj[b].update((a, c))
        adj[c].update((a, b))
    max_pts = [
        i for i in range(len(mesh_db.vertices))
        if (not mesh_db.boundary_mask[i]) and adj[i] and all(v_ve[i] > v_ve[j] + 1e-10 for j in adj[i])
    ]

    fig, (ax0, ax1, ax2) = plt.subplots(1, 3, figsize=(7.0, 2.20), constrained_layout=True)

    # Panel (a): Non-convex Solid L-Bracket (h=0) with Q-MAT spur pruning + 0-retraction spiral
    lb_o = np.asarray(p_lb["outer"] + [p_lb["outer"][0]])
    ax0.plot(lb_o[:, 0], lb_o[:, 1], color="#0f172a", lw=1.2, zorder=4)
    for u_e, v_e_idx in tree_raw.edges:
        pa, pb = tree_raw.vertices[u_e], tree_raw.vertices[v_e_idx]
        ax0.plot([pa[0], pb[0]], [pa[1], pb[1]], color="#cbd5e1", lw=0.75, zorder=2)
    ax0.plot(sp_lb.points[:, 0], sp_lb.points[:, 1], color="#0284c7", lw=0.75, zorder=3)
    # Highlight the principal diameter spine (red) used for double-cover slit inflation
    adj_lb: dict[int, list[int]] = {i: [] for i in range(len(tree_lb.vertices))}
    for u_e, v_e_idx in tree_lb.edges:
        adj_lb[u_e].append(v_e_idx)
        adj_lb[v_e_idx].append(u_e)
    def _far_lb(src: int) -> tuple[int, dict[int, int]]:
        par = {src: -1}; q = [src]; last = src
        for u_n in q:
            last = u_n
            for w_n in adj_lb[u_n]:
                if w_n not in par:
                    par[w_n] = u_n; q.append(w_n)
        return last, par
    lvs_lb = [i for i, nbs in adj_lb.items() if len(nbs) == 1]
    a_lb, _ = _far_lb(lvs_lb[0] if lvs_lb else 0)
    b_lb, par_lb = _far_lb(a_lb)
    diam_lb = []
    cur_lb = b_lb
    while cur_lb != -1:
        diam_lb.append(cur_lb); cur_lb = par_lb[cur_lb]
    sp_pts_red = tree_lb.vertices[diam_lb[::-1]]
    ax0.plot(sp_pts_red[:, 0], sp_pts_red[:, 1], color="#ef4444", lw=1.45, zorder=5)
    ax0.set_aspect("equal")
    ax0.set_xlabel("x (mm)")
    ax0.set_ylabel("y (mm)")
    ax0.set_title(r"(a) Solid L-Bracket ($N_h=0$)")

    # Panels (b) & (c): Dumbbell Alcove Exact v_E vs Oberman AMLE
    last_cf = None
    for ax, fld, title in zip(
        (ax1, ax2),
        (v_ve, v_amle),
        [r"(b) Exact $v_E$: bulb max", r"(c) Graph AMLE: 0 ext."],
    ):
        last_cf = ax.tricontourf(mesh_db.vertices[:, 0], mesh_db.vertices[:, 1], mesh_db.faces, fld, levels=16, vmin=0.0, vmax=1.0, cmap="magma")
        ax.tricontour(mesh_db.vertices[:, 0], mesh_db.vertices[:, 1], mesh_db.faces, fld, levels=9, colors="white", linewidths=0.4, alpha=0.8)
        ax.set_aspect("equal")
        ax.set_title(title)
        ax.set_xlabel("x")
    ax1.set_ylabel("y")
    ax2.set_yticks([])
    if max_pts:
        idx_m = max_pts[0]
        xm, ym = mesh_db.vertices[idx_m]
        ax1.add_patch(Circle((xm, ym), 0.065, fill=False, edgecolor="#38bdf8", linewidth=1.6, zorder=6))
        ax1.annotate(
            f"Max ({v_ve[idx_m]:.3f})",
            (xm, ym),
            xytext=(xm - 0.72, ym + 0.34),
            fontsize=6.8,
            color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#38bdf8", lw=0.75, alpha=0.92),
            arrowprops=dict(arrowstyle="->", color="#38bdf8", lw=1.0),
        )
    cb = fig.colorbar(last_cf, ax=[ax1, ax2], fraction=0.032, pad=0.02)
    cb.set_label(r"Field $v$", fontsize=7.6)
    fig.savefig(FIGURES_DIR / "fig3_dumbbell_alcove.pdf")
    plt.close(fig)

    # =========================================================================
    # Fig 4: Multi-Hole Collar Flux Flip + Unified-Colormap Voronoi Atlas
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.25), constrained_layout=True)
    doms_mh = ["multi_hole_collinear_3", "multi_hole_disparate_2", "multi_hole_asymmetric_3"]
    x_pos = np.arange(len(doms_mh))
    uncon_vals = [float(next(r["min_dn_u"] for r in mh if r["domain"] == d and r["mode"] == "Unconstrained Capacity")) for d in doms_mh]
    con_vals = [float(next(r["min_dn_u"] for r in mh if r["domain"] == d and r["mode"] == "Monotone-Collar Cone LP")) for d in doms_mh]
    b1 = ax1.bar(x_pos - 0.19, uncon_vals, width=0.36, label="Unconstrained", color="#ef4444")
    b2 = ax1.bar(x_pos + 0.19, con_vals, width=0.36, label="Collar Cone LP", color="#10b981")
    ax1.axhline(0.0, color="#0f172a", linewidth=0.9)
    for bar, val in list(zip(b1, uncon_vals)) + list(zip(b2, con_vals)):
        va = "top" if val < 0 else "bottom"
        dy = -0.012 if val < 0 else 0.008
        ax1.text(bar.get_x() + bar.get_width() / 2, val + dy, f"{val:+.3f}", ha="center", va=va, fontsize=6.7)
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(["Collinear 3", "Disparate 2", "Asymmetric 3"])
    ax1.set_ylim(-0.33, 0.20)
    ax1.set_ylabel(r"$\min_{\Gamma_j}\partial_n u$")
    ax1.set_title("(a) Collar Normal Flux Sign Flip")
    ax1.legend(loc="upper center", ncol=2, fontsize=6.9, frameon=True, framealpha=0.92)
    ax1.grid(True, axis="y", alpha=0.25)

    p_mh = presets["multi_hole_collinear_3"]
    dom_mh = sanitize_domain(p_mh["outer"], p_mh["holes"])
    atlas = build_voronoi_screened_atlas(dom_mh)
    tcf_v = None
    for patch in atlas.patches:
        tcf_v = ax2.tricontourf(
            patch.mesh.vertices[:, 0],
            patch.mesh.vertices[:, 1],
            patch.mesh.faces,
            patch.field_v,
            levels=np.linspace(0.0, 1.0, 13),
            vmin=0.0,
            vmax=1.0,
            cmap="viridis",
        )
        ax2.tricontour(
            patch.mesh.vertices[:, 0],
            patch.mesh.vertices[:, 1],
            patch.mesh.faces,
            patch.field_v,
            levels=6,
            colors="white",
            linewidths=0.4,
            alpha=0.8,
        )
        bp = np.vstack([patch.domain.outer, patch.domain.outer[0:1]])
        ax2.plot(bp[:, 0], bp[:, 1], color="#f8fafc", lw=1.2, ls="--")
    if tcf_v is not None:
        cb4 = fig.colorbar(tcf_v, ax=ax2, fraction=0.042, pad=0.02)
        cb4.set_ticks([0.0, 0.5, 1.0])
        cb4.set_label(r"$v$", fontsize=7.6)
    ax2.set_aspect("equal")
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_title("(b) Voronoi-Screened Atlas (0 saddles)")
    fig.savefig(FIGURES_DIR / "fig4_multihole_atlas.pdf")
    plt.close(fig)

    # =========================================================================
    # Fig 5: 10:1 Tapering Fin + Wavy-Channel Inset & 2.5D Stack Speedup
    # =========================================================================
    xs = np.linspace(0.0, 30.0, 301)
    span = 8.0 + (0.8 - 8.0) * (xs / 30.0)
    span_wavy = 3.40 + 0.14 * np.sin(2.0 * math.pi * 6.0 * xs / 30.0)
    tb = hysteresis_t_branching(span, x_coords_mm=xs)
    mat_tb = mat_nearest_quantization(span, x_coords_mm=xs)
    tb_wavy = hysteresis_t_branching(span_wavy, x_coords_mm=xs)
    mat_wavy = mat_nearest_quantization(span_wavy, x_coords_mm=xs)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.35), constrained_layout=True)
    ax1.axhspan(0.30, 0.65, color="#10b981", alpha=0.14, label="Corridor [0.30, 0.65] mm")
    ax1.plot(xs, span / tb.fixed_m, "--", color="#ef4444", lw=1.1, label=f"Fixed-M (M={tb.fixed_m})")
    ax1.plot(xs, mat_tb.bead_widths_mm, ":", color="#f97316", lw=1.3, label=f"MAT ({mat_tb.transitions} drops)")
    ax1.plot(xs, tb.bead_widths_mm, "-", color="#0284c7", lw=1.2, label=f"Hysteresis ({tb.transitions} drops)")
    ax1.set_xlabel("Fin position x (mm)")
    ax1.set_ylabel("Realized bead width (mm)")
    ax1.set_title("(a) 1D Tapering Fin & Wavy Channel")
    ax1.set_ylim(0.0, 1.12)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=2, fontsize=6.2, frameon=True, framealpha=0.92)
    ax1.grid(True, alpha=0.25)

    # Inset showing wavy-channel chatter suppression (MAT 12 swaps vs Hysteresis 0 swaps), clear of main curves
    ins = ax1.inset_axes([0.05, 0.05, 0.42, 0.25])
    ins.plot(xs, mat_wavy.bead_widths_mm, ":", color="#f97316", lw=0.95)
    ins.plot(xs, tb_wavy.bead_widths_mm, "-", color="#0284c7", lw=0.95)
    ins.text(
        0.5,
        0.92,
        f"Wavy: MAT {mat_wavy.transitions} vs Hyst. {tb_wavy.transitions}",
        transform=ins.transAxes,
        ha="center",
        va="top",
        fontsize=5.6,
        color="#0f172a",
    )
    ins.set_ylim(0.38, 0.56)
    ins.set_xticks([])
    ins.set_yticks([0.40, 0.50])
    ins.tick_params(labelsize=5.3)
    ins.set_facecolor("white")
    for sp_in in ins.spines.values():
        sp_in.set_linewidth(0.6)

    if len(stack) >= 4:
        x_s = np.arange(2)
        w_s = 0.34
        base_ms = [float(stack[0]["total_time_ms"]), float(stack[2]["total_time_ms"])]
        acc_ms = [float(stack[1]["total_time_ms"]), float(stack[3]["total_time_ms"])]
        b1 = ax2.bar(x_s - w_s / 2, base_ms, width=w_s, color="#64748b", label="Fresh CDT + LU")
        b2 = ax2.bar(x_s + w_s / 2, acc_ms, width=w_s, color="#0284c7", label="Morphed + PCG")
        for b, val in zip(b1, base_ms):
            ax2.text(b.get_x() + b.get_width() / 2, val * 1.08, f"{val/1000.0:.2f} s", ha="center", va="bottom", fontsize=6.6)
        for b, val, sp_lbl in zip(b2, acc_ms, [stack[1]["speedup"], stack[3]["speedup"]]):
            ax2.text(b.get_x() + b.get_width() / 2, val * 1.08, f"{val/1000.0:.2f} s\n({sp_lbl}x)", ha="center", va="bottom", fontsize=6.3, color="#0369a1", fontweight="bold")
        ax2.set_yscale("log")
        ax2.set_ylim(100, max(base_ms) * 4.5)
        ax2.set_xticks(x_s)
        ax2.set_xticklabels([f"Coarse\n(V={stack[0]['vertices_per_layer']}/layer)", f"Fine\n(V={int(stack[2]['vertices_per_layer']):,}/layer)"], fontsize=7.2)
        ax2.set_ylabel("20-layer solve time (ms, log)")
        ax2.set_title("(b) 2.5D Stack Speedup vs. Mesh Size")
        ax2.legend(loc="upper left", fontsize=6.5, frameon=True, framealpha=0.92)
        ax2.grid(True, axis="y", which="both", alpha=0.22)
    else:
        modes_s = ["Fresh CDT + LU", "Morphed + PCG"]
        times_s = [float(stack[0]["total_time_ms"]), float(stack[1]["total_time_ms"])]
        bars = ax2.bar(modes_s, times_s, color=["#64748b", "#0284c7"], width=0.46)
        for b, val in zip(bars, times_s):
            ax2.text(b.get_x() + b.get_width() / 2, val + max(times_s) * 0.03, f"{val:.0f} ms", ha="center", va="bottom", fontsize=7.6)
        ax2.set_ylim(0, max(times_s) * 1.18)
        ax2.set_ylabel("20-layer stack solve time (ms)")
        ax2.set_title(f"(b) 2.5D Stack (V={stack[0]['vertices_per_layer']}/layer, {stack[1]['speedup']}x)")
        ax2.grid(True, axis="y", alpha=0.25)
    fig.savefig(FIGURES_DIR / "fig5_am_tapering_and_stack.pdf")
    plt.close(fig)

    # =========================================================================
    # Fig 6: Matched-Angle (65 deg) Cells + Real BRPS-Mapped Graded Bracket + Curves
    # =========================================================================
    fig = plt.figure(figsize=(7.0, 3.85), constrained_layout=True)
    gs = fig.add_gridspec(2, 4, height_ratios=[0.98, 1.22])

    ax_c1 = fig.add_subplot(gs[0, 0])
    ax_c2 = fig.add_subplot(gs[0, 1])
    ax_c3 = fig.add_subplot(gs[0, 2])
    ax_c4 = fig.add_subplot(gs[0, 3])
    ax_ex = fig.add_subplot(gs[1, 0:2])
    ax_et = fig.add_subplot(gs[1, 2:4])

    def _shear_F(alpha_deg: float) -> np.ndarray:
        phi = math.radians((90.0 - alpha_deg) / 2.0)
        return np.array([[math.cos(phi), math.sin(phi)], [math.sin(phi), math.cos(phi)]])

    r90 = precompensate_auxetic_cell(_shear_F(90.0), mode="passive")
    r65p = precompensate_auxetic_cell(_shear_F(65.0), mode="passive")
    r65v = precompensate_auxetic_cell(_shear_F(65.0), mode="var_t")

    _draw_auxetic_cell(ax_c1, r90.compensated_nodes, r90.lattice_vectors[0], r90.lattice_vectors[1], r90.strut_widths, r"(a) Ref. $90^\circ$ ($t_0=0.060$)", "#0f172a")
    _draw_auxetic_cell(ax_c2, r65p.compensated_nodes, r65p.lattice_vectors[0], r65p.lattice_vectors[1], r65p.strut_widths, r"(b) Passive $65^\circ$", "#ef4444")
    _draw_auxetic_cell(ax_c3, r65v.compensated_nodes, r65v.lattice_vectors[0], r65v.lattice_vectors[1], r65v.strut_widths, r"(c) VAR-T $65^\circ$", "#0284c7")

    # Panel (d): Actual Stage 1-5 BRPS-mapped spatially graded VAR-T Eccentric Bracket
    res_gl = run_brps(outer_mm, holes_mm, lam=1.0, h_max=1.3)
    assert res_gl.pullback is not None
    gl_ecc = synthesize_graded_var_t_lattice(res_gl.pullback, nu_cells=16, nv_cells=4)
    ax_c4.plot(op[:, 0], op[:, 1], color="#64748b", lw=0.8)
    ax_c4.plot(hp[:, 0], hp[:, 1], color="#64748b", lw=0.8)
    for st_pts, tw in zip(gl_ecc.struts, gl_ecc.strut_widths):
        col_s = "#0284c7" if abs(tw - 0.06) > 0.002 else "#0f172a"
        ax_c4.plot(st_pts[:, 0], st_pts[:, 1], color=col_s, lw=max(0.55, tw * 14.0), solid_capstyle="round")
    ax_c4.plot([], [], color="#0f172a", lw=1.4, label="Passive")
    ax_c4.plot([], [], color="#0284c7", lw=1.6, label="VAR-T")
    ax_c4.legend(loc="lower left", fontsize=5.8, frameon=True, framealpha=0.92, handlelength=1.1, borderpad=0.25)
    ax_c4.set_aspect("equal")
    ax_c4.set_xlim(-17, 17)
    ax_c4.set_ylim(-17, 17)
    ax_c4.set_xticks([])
    ax_c4.set_yticks([])
    ax_c4.set_title("(d) BRPS Graded Bracket", fontsize=8.3)
    for sp in ax_c4.spines.values():
        sp.set_color("#cbd5e1")

    alphas = np.array([float(r["alpha_deg"]) for r in meta])
    pas_ex = np.array([float(r["passive_Ex_pct"]) for r in meta])
    vt_ex = np.array([float(r["vart_Ex_pct"]) for r in meta])
    vt_spx = np.array([float(r["vart_spec_Ex_pct"]) for r in meta])
    pas_eta = np.array([float(r["passive_eta"]) for r in meta])
    vt_eta = np.array([float(r["vart_eta"]) for r in meta])

    ax_ex.axvspan(45, 65, color="#ef4444", alpha=0.10)
    ax_ex.axvspan(65, 84, color="#10b981", alpha=0.09)
    ax_ex.axvspan(84, 90, color="#64748b", alpha=0.10)
    ax_ex.plot(alphas, pas_ex, "o--", color="#ef4444", markersize=3.6, label=r"Passive $E_x$")
    ax_ex.plot(alphas, vt_ex, "s-", color="#0284c7", markersize=3.6, label=r"VAR-T $E_x$")
    ax_ex.plot(alphas, vt_spx, "^-.", color="#10b981", markersize=3.6, label=r"VAR-T $E_x/\rho$")
    ax_ex.axhline(100.0, color="#0f172a", linestyle=":", linewidth=0.8)
    ax_ex.set_xlabel(r"Shear angle $\alpha$ ($^\circ$)")
    ax_ex.set_ylabel("Relative stiffness (%)")
    ax_ex.set_title("(e) Raw & Specific Axial Stiffness")
    ax_ex.set_ylim(0, 145)
    ax_ex.legend(loc="upper left", ncol=2, fontsize=6.2, frameon=True, framealpha=0.94)
    ax_ex.grid(True, alpha=0.25)

    ax_et.axvspan(45, 65, color="#ef4444", alpha=0.10, label=r"Warn ($<65^\circ$)")
    ax_et.axvspan(65, 84, color="#10b981", alpha=0.09, label=r"VAR-T ($65$-$84^\circ$)")
    ax_et.axvspan(84, 90, color="#64748b", alpha=0.10, label=r"Passive ($84$-$90^\circ$)")
    ax_et.plot(alphas, pas_eta, "o--", color="#ef4444", markersize=3.6, label=r"Passive $|\eta_{xy,x}|$")
    ax_et.plot(alphas, vt_eta, "s-", color="#10b981", markersize=3.6, label=r"VAR-T $|\eta_{xy,x}|$")
    ax_et.set_xlabel(r"Shear angle $\alpha$ ($^\circ$)")
    ax_et.set_ylabel(r"Coupling $|\eta_{xy,x}|$")
    ax_et.set_title("(f) Shear-Extension Coupling")
    ax_et.set_ylim(-0.15, 4.75)
    ax_et.legend(loc="upper center", ncol=2, fontsize=5.9, frameon=True, framealpha=0.94)
    ax_et.grid(True, alpha=0.25)
    fig.savefig(FIGURES_DIR / "fig6_metamaterial_vart.pdf")
    plt.close(fig)

    # =========================================================================
    # Fig 7: Zoomed NACA 0012 O-Grid + Min & Mean SJ (Legend Clear of Bars!)
    # =========================================================================
    p_af = presets["airfoil_ogrid"]
    dom_af = sanitize_domain(p_af["outer"], p_af["holes"])
    m_af = triangulate_domain(dom_af, h_max=0.22, h_inner=0.05)
    sol_af = solve_field(m_af, lam=0.0, compute_conjugate=True)
    og_af = generate_ogrid(PullbackMap(sol_af), n_u=56, n_v=12, growth_rate=1.18, cluster_inner=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.35), constrained_layout=True)

    for q in og_af.quads:
        pts = og_af.nodes[q]
        ax1.plot(
            [pts[0, 0], pts[1, 0], pts[2, 0], pts[3, 0], pts[0, 0]],
            [pts[0, 1], pts[1, 1], pts[2, 1], pts[3, 1], pts[0, 1]],
            color="#0284c7",
            linewidth=0.38,
            alpha=0.85,
        )
    af_h = np.asarray(p_af["holes"][0] + [p_af["holes"][0][0]])
    ax1.fill(af_h[:, 0], af_h[:, 1], color="#cbd5e1", edgecolor="#0f172a", lw=0.9, zorder=5)
    ax1.set_xlim(-0.85, 0.85)
    ax1.set_ylim(-0.65, 0.65)
    ax1.set_aspect("equal")
    ax1.set_xlabel("x (chord units)")
    ax1.set_ylabel("y (chord units)")
    ax1.set_title(f"(a) NACA 0012 Pure-Quad O-Grid (Min SJ = {float(np.min(og_af.scaled_jacobians)):+.3f})")

    dom_order = [
        ("concentric_annulus", "Concentric"),
        ("naca0012_airfoil", "NACA 0012"),
        ("tube_bank_3cyl", "3-Cyl. Bank"),
    ]
    x = np.arange(len(dom_order))
    w = 0.19
    b_min_sj = [float(next(r["min_scaled_jacobian"] for r in gmsh if r["domain"] == d and "BRPS" in r["tool"])) for d, _ in dom_order]
    b_mean_sj = [float(next(r["mean_scaled_jacobian"] for r in gmsh if r["domain"] == d and "BRPS" in r["tool"])) for d, _ in dom_order]
    g_min_sj = [float(next(r["min_scaled_jacobian"] for r in gmsh if r["domain"] == d and "Gmsh" in r["tool"])) for d, _ in dom_order]
    g_mean_sj = [float(next(r["mean_scaled_jacobian"] for r in gmsh if r["domain"] == d and "Gmsh" in r["tool"])) for d, _ in dom_order]

    ax2.bar(x - 1.5 * w, b_min_sj, width=w, color="#0284c7", label="BRPS Min SJ")
    ax2.bar(x - 0.5 * w, b_mean_sj, width=w, color="#7dd3fc", label="BRPS Mean SJ")
    ax2.bar(x + 0.5 * w, g_min_sj, width=w, color="#ea580c", label="Gmsh Min SJ")
    ax2.bar(x + 1.5 * w, g_mean_sj, width=w, color="#fdba74", label="Gmsh Mean SJ")
    ax2.axhline(0.0, color="#0f172a", lw=0.8)
    ax2.set_xticks(x)
    ax2.set_xticklabels([lbl for _, lbl in dom_order])
    ax2.set_ylim(0.0, 1.38)
    ax2.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax2.set_ylabel("Scaled Jacobian")
    ax2.set_title("(b) Min & Mean Scaled Jacobian")
    ax2.legend(loc="upper center", ncol=2, fontsize=6.6, frameon=True, framealpha=0.94)
    ax2.grid(True, axis="y", alpha=0.25)

    fig.savefig(FIGURES_DIR / "fig7_feasibility_map.pdf")
    plt.close(fig)


def main() -> None:
    generate_latex_macros_and_tables()
    generate_figures()
    print(f"Generated LaTeX tables/macros in {TABLES_DIR} and 7 vector PDFs in {FIGURES_DIR}")


if __name__ == "__main__":
    main()
