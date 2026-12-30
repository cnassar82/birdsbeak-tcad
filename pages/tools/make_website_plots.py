#!/usr/bin/env python3
"""Generate publication-style website and README figures in pages/img/ from Wafer Fab runs.

Uses one unified visual theme matching pages/index.html:
  - Solid lines = Simulated (blue #2456a6, secondary ember #e0622b)
  - Filled dark circles = Measured silicon data
  - Open markers = Reference TCAD simulation (UCB TSUPREM-4, RIT Victory Device)

Usage:
    python3 pages/tools/make_website_plots.py \
        --ucb161 /path/to/projects/ucbcmos161 \
        --ucb180 /path/to/projects/ucbcmos180 \
        [--finfet /path/to/projects/rit_finfet10nm] \
        [--metrics-out metrics.json]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.tri import Triangulation
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "workbench"), str(ROOT / "suprem_viewer")]

import curves as curves_io  # noqa: E402
import deck_report  # noqa: E402
import doping  # noqa: E402
import electrical  # noqa: E402
import fab_doe  # noqa: E402
import fab_electrical  # noqa: E402
import fab_results  # noqa: E402
import fab_run  # noqa: E402
import suprem_viewer  # noqa: E402

# Palette matching pages/index.html CSS variables
BLUE = "#2456a6"
EMBER = "#e0622b"
INK = "#1c2230"
MUTED = "#5a6478"
GRID = "#dfe3ea"
BORDER = "#b8c0ce"
BROWN = "#8b4a1f"

W_NMOS = 2.29  # UCB electrical width (µm) for W_drawn = 2.5 µm
W_PMOS = 2.07


def apply_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Liberation Sans", "Arial"],
        "font.size": 10.5,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "axes.edgecolor": BORDER,
        "axes.linewidth": 0.9,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "axes.labelcolor": INK,
        "text.color": INK,
        "legend.frameon": False,
        "legend.fontsize": 10,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 180,
    })


def style_axes(ax, *, grid_both: bool = True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(BORDER)
    ax.spines["bottom"].set_color(BORDER)
    ax.tick_params(direction="out", length=3.5, width=0.8, color=BORDER)
    if grid_both:
        ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def load_ref(json_path: Path) -> dict[str, dict]:
    data = json.loads(json_path.read_text(encoding="utf-8"))
    return {it["id"]: it for it in data["items"]}


def project_finders(project_dir: Path) -> dict[str, callable]:
    """Build per-device file finders for a finished Wafer Fab project."""
    deck = project_dir / "process.in"
    text = deck.read_text(encoding="utf-8")
    design = fab_doe.load_design(deck)
    tree = fab_doe.build_tree(deck, text, design)
    fab_root = fab_run.fab_root(deck)
    by_wafer: dict[int, list[dict]] = {}
    for node in tree.get("nodes", []):
        for number in node["wafers"]:
            by_wafer.setdefault(number, []).append(node)
    finders: dict[str, callable] = {}
    for w in tree.get("wafers", []):
        dev = w["choice"].get("device")
        if not dev or dev in finders:
            continue
        nodes = sorted(by_wafer.get(w["number"], []), key=lambda n: n["row"], reverse=True)
        folders = [folder for n in nodes if (folder := fab_results._node_dir(fab_root, n)) is not None]
        finders[dev] = fab_results._finder(folders)
    return finders


def draw_cross_section(str_path: Path, out_path: Path, depth: float = 1.25):
    """Render a clean 2D cross-section: flat films + smooth signed-log net chemical doping."""
    struct = doping.load_structure(str_path)
    panel = deck_report.step_panel(struct, depth)
    films = sorted(panel["films"], key=lambda n: deck_report.FILM_ORDER.get(n.casefold(), 99))
    palette = [deck_report.FILM_COLOURS.get(n.casefold(), "#d9d9d9") for n in films]

    fig, ax = plt.subplots(figsize=(8.4, 3.25), layout="constrained")
    coords, triangles, doped = panel["coords"], panel["triangles"], panel["doped"]
    if films:
        idx = np.array([films.index(n) if not d else 0 for n, d in zip(panel["names"], doped)], float)
        ax.tripcolor(Triangulation(coords[:, 0], coords[:, 1], triangles, mask=doped),
                     facecolors=idx, cmap=ListedColormap(palette),
                     vmin=-0.5, vmax=len(films) - 0.5, shading="flat")

    top = float(np.nanmax(np.abs(panel["net"])))
    colours = suprem_viewer.field_colour_map(panel["net"], "NetDoping", True, vmin=-top, vmax=top)
    masked = ~doped | ~np.isfinite(colours.values)
    artist = ax.tripcolor(Triangulation(coords[:, 0], coords[:, 1], triangles, mask=masked),
                          facecolors=np.where(masked, 0.0, colours.values),
                          cmap=colours.cmap, vmin=colours.vmin, vmax=colours.vmax, shading="flat")
    if panel["terms"]:
        suprem_viewer.draw_smooth_field(ax, panel["structure"], None, colours, True,
                                        keep=~masked, terms=panel["terms"])
    ax.add_collection(panel["edges"])

    ax.set_xlim(*panel["xlim"])
    ax.set_ylim(panel["ylim"][1], panel["ylim"][0])
    width = abs(panel["xlim"][1] - panel["xlim"][0])
    height = abs(panel["ylim"][1] - panel["ylim"][0])
    stretch = max(width / height / 4.5, 1.0) if height > 0 else 1.0
    ax.set_aspect(stretch, adjustable="box")
    ax.set_xlabel("X (µm)")
    ax.set_ylabel("Depth (µm)")
    for sp in ax.spines.values():
        sp.set_color(BORDER)
        sp.set_linewidth(0.9)
    ax.tick_params(direction="out", length=3.5, width=0.8, color=BORDER)

    bar = fig.colorbar(artist, ax=ax, orientation="horizontal", location="bottom",
                       shrink=0.76, aspect=40, pad=0.05)
    bar.set_label(panel["label"], fontsize=9.5, color=INK)
    bar.ax.tick_params(labelsize=8.8, colors=MUTED)
    bar.outline.set_edgecolor(BORDER)
    if colours.ticks:
        bar.set_ticks(colours.ticks)
        bar.set_ticklabels(colours.ticklabels)

    if films:
        ax.legend(
            handles=[Patch(facecolor=c, edgecolor="#475569", lw=0.6,
                           label=deck_report.FILM_LABELS.get(n.casefold(), n))
                     for n, c in zip(films, palette)],
            loc="lower right", bbox_to_anchor=(1.0, 1.02),
            ncols=min(6, len(films)), fontsize=9.5, frameon=False,
            borderaxespad=0, handlelength=1.2, columnspacing=1.1,
        )

    fig.savefig(out_path, dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)


def extract_profile_silicon(str_path: Path, x: float, depth_max: float, field: str = "NetActive",
                            start: str = "silicon"):
    """Sample a vertical cut along x using suprem_viewer.sample_line_profile, masking out
    non-silicon cap layers (e.g. TiSi2) so log plots have no vertical drop at depth = 0."""
    struct = doping.load_structure(str_path)
    rows = suprem_viewer.material_thickness_rows(struct, [x])
    si_tops = [r["top_y_um"] for r in rows if r["material_id"] == 3]
    all_tops = [r["top_y_um"] for r in rows]
    if not si_tops:
        raise RuntimeError(f"No silicon at x={x} in {str_path}")
    y_si = min(si_tops)
    y_ref = y_si if start == "silicon" else min(all_tops)
    dist, values, _, _, _ = suprem_viewer.sample_line_profile(
        struct, field, False, x, y_ref, x, y_ref + depth_max, 1200
    )
    si_offset = max(0.0, y_si - y_ref)
    vals = np.abs(np.asarray(values, float))
    d = np.asarray(dist, float)
    keep = np.isfinite(vals) & (d >= si_offset + 1e-4) & (vals > 1e10)
    return d[keep], vals[keep]


def _col_index(columns: list[str], wanted: str, fallback: int) -> int:
    for i, c in enumerate(columns):
        if c == wanted or c.strip() == wanted.strip():
            return i
    import re as _re
    m = _re.match(r"^([A-Za-z]+)\(([^)\[]+)\)", wanted.strip())
    if m:
        kind, elec = m.group(1), m.group(2)
        pat = _re.compile(rf"^{_re.escape(kind)}\({_re.escape(elec)}(?:[\[\)])")
        for i, c in enumerate(columns):
            if pat.match(c.strip()):
                return i
    return fallback


def load_curve_xy(meas_path: Path, role: str | None = None, vbs: float | None = None):
    """Return (data_dict, list of (meta, x_array, y_array)) from a *.measurement.json file."""
    data = json.loads(meas_path.read_text(encoding="utf-8"))
    xcol = data.get("x", "")
    ycol = data.get("y", "")
    out = []
    for c in data.get("curves", []):
        if role is not None and c.get("role") != role:
            continue
        if vbs is not None:
            cv = c.get("vbs")
            if cv is None or abs(abs(float(cv)) - abs(vbs)) > 1e-3:
                continue
        fpath = meas_path.parent / c["file"]
        cols, table = curves_io.read_table(fpath)
        xi = _col_index(cols, xcol, 0)
        yi = _col_index(cols, ycol, 1)
        x = np.asarray(table[xi], float)
        y = np.asarray(table[yi], float)
        out.append((c, x, y))
    return data, out


def _thin(arr: np.ndarray, target: int) -> np.ndarray:
    """Thin dense digitized reference series for clean, readable markers while keeping endpoints."""
    n = len(arr)
    if n <= target:
        return arr
    idx = np.unique(np.round(np.linspace(0, n - 1, target)).astype(int))
    return arr[idx]


def _extract_vt_lin(x: np.ndarray, y: np.ndarray) -> float:
    """Linear-extrapolation VT (maximum transconductance tangent) on |y| vs |x|."""
    ax = np.abs(x)
    ay = np.abs(y)
    ord_i = np.argsort(ax)
    ax, ay = ax[ord_i], ay[ord_i]
    # Remove duplicate x
    _, uniq = np.unique(ax, return_index=True)
    ax, ay = ax[uniq], ay[uniq]
    dy = np.gradient(ay, ax)
    i_max = int(np.argmax(dy))
    gm = float(dy[i_max])
    return float(ax[i_max] - ay[i_max] / gm) - 0.025  # -Vds/2 for Vds=50 mV


def interp_err_pct(x_sim, y_sim, x_ref, y_ref, x_lo=None, x_hi=None):
    order = np.argsort(x_sim)
    xs, ys = x_sim[order], y_sim[order]
    mask = np.ones(len(x_ref), dtype=bool)
    if x_lo is not None:
        mask &= x_ref >= x_lo
    if x_hi is not None:
        mask &= x_ref <= x_hi
    xr, yr = x_ref[mask], y_ref[mask]
    if len(xr) == 0:
        return float("nan")
    yi = np.interp(xr, xs, ys)
    good = np.abs(yr) > 0
    return float(np.mean((yi[good] - yr[good]) / yr[good]) * 100.0)


def build_ucb161(proj_dir: Path, out_dir: Path) -> dict:
    find = project_finders(proj_dir)
    ref = load_ref(ROOT / "decks/ucbcmos161/reference/ucbcmos161.json")
    m: dict = {}

    # 1. Cross-section
    draw_cross_section(find["nmos_l04"]("silicide.str"), out_dir / "ucb161_nmos_l04_cross_section.png", depth=1.25)

    # 2. Channel SRP (NMOS & PMOS side-by-side)
    dn, yn = extract_profile_silicon(find["nmos_l04"]("study-device.str"), 4.25, 2.5, "NetActive", "silicon")
    dp, yp = extract_profile_silicon(find["pmos_l04"]("study-device.str"), 4.25, 2.5, "NetActive", "silicon")
    rn = np.asarray(ref["nmos_channel_srp"]["series"], float)
    rp = np.asarray(ref["pmos_channel_srp"]["series"], float)

    # Compute dose ratios (0.25 to 2.45 um for p-well, 0.25 to 2.0 um for n-well)
    def dose_ratio(ds, ys, r):
        lo, hi = 0.25, min(2.45, float(r[:, 0].max()))
        mask_r = (r[:, 0] >= lo) & (r[:, 0] <= hi)
        xr, yr = r[mask_r, 0], r[mask_r, 1]
        order = np.argsort(xr)
        xr, yr = xr[order], yr[order]
        yi = np.interp(xr, ds, ys)
        return float(np.trapezoid(yi, xr) / np.trapezoid(yr, xr))

    m["pwell_dose_ratio"] = dose_ratio(dn, yn, rn)
    m["nwell_dose_ratio"] = dose_ratio(dp, yp, rp)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.3), sharey=True, layout="constrained")
    for ax, ds, ys, r, title in (
        (ax1, dn, yn, rn, "Under the NMOS gate"),
        (ax2, dp, yp, rp, "Under the PMOS gate"),
    ):
        ax.semilogy(ds, ys, color=BLUE, lw=2.1, label="Simulated")
        ax.semilogy(r[:, 0], r[:, 1], "o", color=INK, ms=3.8, linestyle="none", label="Measured (SRP)")
        ax.set_xlim(0, 2.5)
        ax.set_ylim(1e13, 1e18)
        ax.set_xlabel("Depth below the silicon surface (µm)")
        ax.set_title(title, loc="left", fontsize=11, pad=6)
        style_axes(ax)
    ax1.set_ylabel("Net active doping (cm⁻³)")
    ax1.legend(loc="lower left")
    fig.savefig(out_dir / "ucb161_channel_srp.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    # 3. NMOS S/D SRP (for README.md — unified clean style, no surface plunge!)
    dsd, ysd = extract_profile_silicon(find["nmos_l04"]("study-device.str"), 2.75, 1.5, "NetActive", "top")
    rsd_meas = np.asarray(ref["nmos_sd_srp"]["series"], float)
    rsd_tsup = np.asarray(ref["nmos_sd_tsuprem4"]["series"], float)
    fig, ax = plt.subplots(figsize=(6.8, 3.9), layout="constrained")
    ax.semilogy(dsd, ysd, color=BLUE, lw=2.1, label="Simulated")
    ax.semilogy(rsd_meas[:, 0], rsd_meas[:, 1], "o", color=INK, ms=3.8, linestyle="none", label="Measured (SRP)")
    ax.semilogy(rsd_tsup[:, 0], rsd_tsup[:, 1], "^--", color=BROWN, mfc="none", mec=BROWN,
                ms=4.5, lw=1.0, mew=1.1, label="UCB TSUPREM-4")
    ax.set_xlim(0, 1.5)
    ax.set_ylim(1e14, 1e21)
    ax.set_xlabel("Depth below the top surface (µm)")
    ax.set_ylabel("|Net active doping| (cm⁻³)")
    style_axes(ax)
    ax.legend(loc="upper right")
    fig.savefig(out_dir / "ucb161_nmos_sd_srp.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    # 4. NMOS Gate C-V
    cv_data, cv_curves = load_curve_xy(find["nmos_cap"]("cv.measurement.json"))
    _, cv_x, cv_y = cv_curves[0]
    cv_ref = np.asarray(ref["cv_measured"]["series"], float)
    # Sort simulated
    ord_cv = np.argsort(cv_x)
    cv_x, cv_y = cv_x[ord_cv], cv_y[ord_cv]
    m["cv_max_sim"] = float(cv_data["result"]["C_max_fF_um2"])
    m["cv_inv_2p8_sim"] = float(np.interp(2.8, cv_x, cv_y))
    m["cv_inv_2p8_ref"] = float(np.interp(2.8, cv_ref[:, 0], cv_ref[:, 1]))
    # Turn-on shift at 2.0 and 2.8 fF/um2 on rising inversion branch (V > 0.4)
    inv_s = cv_x >= 0.35
    inv_r = cv_ref[:, 0] >= 0.35
    for lvl, key in ((2.0, "cv_shift_2p0"), (2.8, "cv_shift_2p8")):
        vs = float(np.interp(lvl, cv_y[inv_s], cv_x[inv_s]))
        vr = float(np.interp(lvl, cv_ref[inv_r, 1], cv_ref[inv_r, 0]))
        m[key] = vs - vr

    fig, ax = plt.subplots(figsize=(7.6, 4.2), layout="constrained")
    ax.plot(cv_x, cv_y, color=BLUE, lw=2.2, label="Simulated, quasi-static")
    ax.plot(cv_ref[:, 0], cv_ref[:, 1], "o", color=INK, ms=3.8, linestyle="none", label="Measured (Fig. 10)")
    ax.set_xlim(-4.05, 4.05)
    ax.set_ylim(0, 4.45)
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("Gate capacitance (fF/µm²)")
    style_axes(ax)
    ax.legend(loc="lower left")
    fig.savefig(out_dir / "ucb161_nmos_cv.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    # 5. Combined CMOS L=0.4 um ID-VG (log)
    nt_data, nt_lin = load_curve_xy(find["nmos_l04"]("transfer.measurement.json"), role="linear", vbs=0.0)
    _, nt_hi = load_curve_xy(find["nmos_l04"]("transfer.measurement.json"), role="high")
    pt_data, pt_lin = load_curve_xy(find["pmos_l04"]("transfer.measurement.json"), role="linear", vbs=0.0)
    _, pt_hi = load_curve_xy(find["pmos_l04"]("transfer.measurement.json"), role="high")

    _, nx_l, ny_l = nt_lin[0]
    _, nx_h, ny_h = nt_hi[0]
    _, px_l, py_l = pt_lin[0]
    _, px_h, py_h = pt_hi[0]

    r_nl = np.asarray(ref["nmos_idvg_measured_vd0.05"]["series"], float)
    r_nh = np.asarray(ref["nmos_idvg_measured_vd3.3"]["series"], float)
    r_pl = np.asarray(ref["pmos_idvg_measured_vd0.05"]["series"], float)
    r_ph = np.asarray(ref["pmos_idvg_measured_vd3.3"]["series"], float)

    fig, ax = plt.subplots(figsize=(9.2, 4.7), layout="constrained")
    ax.axvline(0.0, color=BORDER, lw=0.9)
    # NMOS (positive Vg)
    r_nl_p, r_nh_p = _thin(r_nl, 48), _thin(r_nh, 48)
    r_pl_p, r_ph_p = _thin(r_pl, 48), _thin(r_ph, 48)
    ax.semilogy(nx_l, np.abs(ny_l) * W_NMOS, color=BLUE, lw=2.1, label="Simulated, |V$_{DS}$| = 0.05 V")
    ax.semilogy(r_nl_p[:, 0], np.abs(r_nl_p[:, 1]), "o", color=BLUE, ms=3.8, linestyle="none", label="Measured, |V$_{DS}$| = 0.05 V")
    ax.semilogy(nx_h, np.abs(ny_h) * W_NMOS, color=EMBER, lw=2.1, label="Simulated, |V$_{DS}$| = 3.3 V")
    ax.semilogy(r_nh_p[:, 0], np.abs(r_nh_p[:, 1]), "o", color=EMBER, ms=3.8, linestyle="none", label="Measured, |V$_{DS}$| = 3.3 V")
    # PMOS (negative Vg)
    ax.semilogy(-np.abs(px_l), np.abs(py_l) * W_PMOS, color=BLUE, lw=2.1)
    ax.semilogy(-np.abs(r_pl_p[:, 0]), np.abs(r_pl_p[:, 1]), "o", color=BLUE, ms=3.8, linestyle="none")
    ax.semilogy(-np.abs(px_h), np.abs(py_h) * W_PMOS, color=EMBER, lw=2.1)
    ax.semilogy(-np.abs(r_ph_p[:, 0]), np.abs(r_ph_p[:, 1]), "o", color=EMBER, ms=3.8, linestyle="none")

    ax.set_xlim(-3.45, 3.45)
    ax.set_ylim(1e-14, 1e-2)
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("|Drain current| (A), drawn W = 2.5 µm")
    ax.text(-3.32, 3.2e-3, "PMOS, L = 0.4 µm", fontsize=11, fontweight="bold", color=INK)
    ax.text(3.32, 3.2e-3, "NMOS, L = 0.4 µm", fontsize=11, fontweight="bold", color=INK, ha="right")
    style_axes(ax)
    ax.legend(loc="lower right", bbox_to_anchor=(0.99, 0.03))
    fig.savefig(out_dir / "ucb161_cmos_l04_idvg.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    # 6. NMOS & PMOS L=0.4 um ID-VD
    def plot_idvd(dev_name: str, width: float, sign: int, prefix_ref: str, out_name: str):
        _, curves = load_curve_xy(find[dev_name]("output.measurement.json"))
        # Group by |Vgs|
        by_vg = {}
        for meta, x, y in curves:
            import re as _re
            m_vg = _re.search(r"([+-]?\d+(?:\.\d+)?)", str(meta.get("name", "")))
            vg = round(abs(float(m_vg.group(1)))) if m_vg else 0
            if vg in (1, 2, 3, 4):
                ax_s = np.abs(x)
                ay_s = np.abs(y) * width * 1e3
                ord_s = np.argsort(ax_s)
                by_vg[vg] = (ax_s[ord_s], ay_s[ord_s])
        fig, ax = plt.subplots(figsize=(7.6, 4.2), layout="constrained")
        errs = {}
        ymax = 0.0
        for i, vg in enumerate((1, 2, 3, 4)):
            xs, ys = by_vg[vg]
            r = np.asarray(ref[f"{prefix_ref}_vg{vg}"]["series"], float)
            xr, yr = np.abs(r[:, 0]), np.abs(r[:, 1]) * 1e3
            r_p = _thin(r[np.argsort(np.abs(r[:, 0]))], 26)
            ax.plot(xs, ys, color=BLUE, lw=2.1, label="Simulated" if i == 0 else None)
            ax.plot(np.abs(r_p[:, 0]), np.abs(r_p[:, 1]) * 1e3, "o", color=INK, ms=3.6, linestyle="none", label="Measured" if i == 0 else None)
            lbl = f"V$_{{GS}}$ = {'−' if sign < 0 else ''}{vg} V"
            ax.text(4.06, float(ys[-1]), lbl, va="center", ha="left", fontsize=10, color=INK)
            ymax = max(ymax, float(ys.max()), float(yr.max()))
            errs[vg] = interp_err_pct(xs, ys, xr, yr, x_lo=0.5, x_hi=4.0)
        ax.set_xlim(0, 4.78)
        ax.set_ylim(0, ymax * 1.09)
        ax.set_xlabel("Drain voltage (V)" if sign > 0 else "Drain voltage, magnitude (V)")
        ax.set_ylabel("Drain current (mA), drawn W = 2.5 µm" if sign > 0 else "|Drain current| (mA), drawn W = 2.5 µm")
        style_axes(ax)
        ax.legend(loc="upper left")
        fig.savefig(out_dir / out_name, dpi=180, bbox_inches="tight", pad_inches=0.1)
        plt.close(fig)
        return errs, by_vg

    m["nmos_l04_idvd_err_pct"], n_out = plot_idvd("nmos_l04", W_NMOS, +1, "nmos_idvd", "ucb161_nmos_l04_idvd.png")
    m["pmos_l04_idvd_err_pct"], p_out = plot_idvd("pmos_l04", W_PMOS, -1, "pmos_idvd", "ucb161_pmos_l04_idvd.png")

    # Collect scalar metrics for tables
    for dev in ("nmos_l04", "pmos_l04", "nmos_l1", "pmos_l1", "nmos_l2", "pmos_l2"):
        td = json.loads(find[dev]("transfer.measurement.json").read_text(encoding="utf-8"))
        m[dev] = td["result"]
    # Drain currents at VD=3.5V, VG=4V (uA)
    m["nmos_id_3p5_4"] = float(np.interp(3.5, n_out[4][0], n_out[4][1]) * 1e3)
    m["pmos_id_3p5_4"] = float(np.interp(3.5, p_out[4][0], p_out[4][1]) * 1e3)
    # ID at 3.3V drain at |VG| = 1, 2, 3.3 V vs measured Fig 11/12
    m["nmos_id_vd3p3_err_pct"] = {}
    m["pmos_id_vd3p3_err_pct"] = {}
    for vg in (1.0, 2.0, 3.3):
        sim_n = float(np.interp(vg, nx_h, np.abs(ny_h) * W_NMOS))
        ord_rn = np.argsort(r_nh[:, 0])
        ref_n = float(np.interp(vg, r_nh[ord_rn, 0], np.abs(r_nh[ord_rn, 1])))
        m["nmos_id_vd3p3_err_pct"][str(vg)] = (sim_n - ref_n) / ref_n * 100.0
        ord_p = np.argsort(np.abs(px_h))
        sim_p = float(np.interp(vg, np.abs(px_h)[ord_p], np.abs(py_h)[ord_p] * W_PMOS))
        ord_rp = np.argsort(np.abs(r_ph[:, 0]))
        ref_p = float(np.interp(vg, np.abs(r_ph[:, 0])[ord_rp], np.abs(r_ph[:, 1])[ord_rp]))
        m["pmos_id_vd3p3_err_pct"][str(vg)] = (sim_p - ref_p) / ref_p * 100.0

    # Deck checks (gate oxide, sheet resistances) via extracted.check_row
    import extracted
    m["tox_nm"] = float(extracted.check_row("tox", "gate_oxide.str", '{"kind":"Film thickness","settings":["4.25","SiO2"]}', {}, find["nmos_l04"], lambda _: (None, "")).value) * 1000.0
    m["rs_nplus"] = float(extracted.check_row("rs_n", "rta.str", '{"kind":"Sheet resistance","settings":["2.75","Si","n","junction"]}', {}, find["nmos_l04"], lambda _: (None, "")).value)
    m["rs_pplus"] = float(extracted.check_row("rs_p", "rta.str", '{"kind":"Sheet resistance","settings":["2.75","Si","p","junction"]}', {}, find["pmos_l04"], lambda _: (None, "")).value)
    m["rs_nwell"] = float(extracted.check_row("rs_nw", "wells.str", '{"kind":"Sheet resistance","settings":["4.25","Si","n","junction"]}', {}, find["pmos_l04"], lambda _: (None, "")).value)
    # K = beta * factor (3.664e5 NMOS, 3.312e5 PMOS)
    m["nmos_K"] = m["nmos_l04"]["beta_A_V2"] * 3.664e5
    m["pmos_K"] = m["pmos_l04"]["beta_A_V2"] * 3.312e5
    return m


def build_ucb180(proj_dir: Path, out_dir: Path) -> dict:
    find = project_finders(proj_dir)
    ref = load_ref(ROOT / "decks/ucbcmos180/reference/ucbcmos180.json")
    m: dict = {}

    draw_cross_section(find["nmos_l03"]("silicide.str"), out_dir / "ucb180_nmos_l03_cross_section.png", depth=1.25)
    draw_cross_section(find["pmos_l03"]("silicide.str"), out_dir / "ucb180_pmos_l03_cross_section.png", depth=1.25)

    # Combined ID-VG (log)
    nt_data, nt_lin = load_curve_xy(find["nmos_l03"]("transfer.measurement.json"), role="linear", vbs=0.0)
    _, nt_hi = load_curve_xy(find["nmos_l03"]("transfer.measurement.json"), role="high")
    pt_data, pt_lin = load_curve_xy(find["pmos_l03"]("transfer.measurement.json"), role="linear", vbs=0.0)
    _, pt_hi = load_curve_xy(find["pmos_l03"]("transfer.measurement.json"), role="high")

    _, nx_l, ny_l = nt_lin[0]
    _, nx_h, ny_h = nt_hi[0]
    _, px_l, py_l = pt_lin[0]
    _, px_h, py_h = pt_hi[0]

    r_nl = np.asarray(ref["nmos_idvg_vd0.05"]["series"], float)
    r_nh = np.asarray(ref["nmos_idvg_vd3.3"]["series"], float)
    r_pl = np.asarray(ref["pmos_idvg_vd0.05"]["series"], float)
    r_ph = np.asarray(ref["pmos_idvg_vd3.3"]["series"], float)

    fig, ax = plt.subplots(figsize=(9.2, 4.7), layout="constrained")
    ax.axvline(0.0, color=BORDER, lw=0.9)
    r_nl_p, r_nh_p = _thin(r_nl, 48), _thin(r_nh, 48)
    r_pl_p, r_ph_p = _thin(r_pl, 48), _thin(r_ph, 48)
    ax.semilogy(nx_l, np.abs(ny_l) * W_NMOS, color=BLUE, lw=2.1, label="Simulated, |V$_{DS}$| = 0.05 V")
    ax.semilogy(r_nl_p[:, 0], np.abs(r_nl_p[:, 1]), "o", color=BLUE, ms=3.8, linestyle="none", label="Measured, |V$_{DS}$| = 0.05 V")
    ax.semilogy(nx_h, np.abs(ny_h) * W_NMOS, color=EMBER, lw=2.1, label="Simulated, |V$_{DS}$| = 3.3 V")
    ax.semilogy(r_nh_p[:, 0], np.abs(r_nh_p[:, 1]), "o", color=EMBER, ms=3.8, linestyle="none", label="Measured, |V$_{DS}$| = 3.3 V")
    ax.semilogy(-np.abs(px_l), np.abs(py_l) * W_PMOS, color=BLUE, lw=2.1)
    ax.semilogy(-np.abs(r_pl_p[:, 0]), np.abs(r_pl_p[:, 1]), "o", color=BLUE, ms=3.8, linestyle="none")
    ax.semilogy(-np.abs(px_h), np.abs(py_h) * W_PMOS, color=EMBER, lw=2.1)
    ax.semilogy(-np.abs(r_ph_p[:, 0]), np.abs(r_ph_p[:, 1]), "o", color=EMBER, ms=3.8, linestyle="none")

    ax.set_xlim(-3.62, 3.62)
    ax.set_ylim(1e-14, 1e-2)
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("|Drain current| (A), drawn W = 2.5 µm")
    ax.text(-3.48, 3.2e-3, "PMOS, L = 0.3 µm drawn", fontsize=11, fontweight="bold", color=INK)
    ax.text(3.48, 3.2e-3, "NMOS, L = 0.3 µm drawn", fontsize=11, fontweight="bold", color=INK, ha="right")
    style_axes(ax)
    ax.legend(loc="lower right", bbox_to_anchor=(0.99, 0.03))
    fig.savefig(out_dir / "ucb180_cmos_l03_idvg.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    def plot_idvd(dev_name: str, width: float, sign: int, prefix_ref: str, out_name: str):
        _, curves = load_curve_xy(find[dev_name]("output.measurement.json"))
        by_vg = {}
        for meta, x, y in curves:
            import re as _re
            m_vg = _re.search(r"([+-]?\d+(?:\.\d+)?)", str(meta.get("name", "")))
            vg = round(abs(float(m_vg.group(1)))) if m_vg else 0
            if vg in (1, 2, 3, 4):
                ax_s = np.abs(x)
                ay_s = np.abs(y) * width * 1e3
                ord_s = np.argsort(ax_s)
                by_vg[vg] = (ax_s[ord_s], ay_s[ord_s])
        fig, ax = plt.subplots(figsize=(7.6, 4.2), layout="constrained")
        errs = {}
        ymax = 0.0
        for i, vg in enumerate((1, 2, 3, 4)):
            xs, ys = by_vg[vg]
            r = np.asarray(ref[f"{prefix_ref}_vg{vg}"]["series"], float)
            xr, yr = np.abs(r[:, 0]), np.abs(r[:, 1]) * 1e3
            r_p = _thin(r[np.argsort(np.abs(r[:, 0]))], 26)
            ax.plot(xs, ys, color=BLUE, lw=2.1, label="Simulated" if i == 0 else None)
            ax.plot(np.abs(r_p[:, 0]), np.abs(r_p[:, 1]) * 1e3, "o", color=INK, ms=3.6, linestyle="none", label="Measured" if i == 0 else None)
            lbl = f"V$_{{GS}}$ = {'−' if sign < 0 else ''}{vg} V"
            ax.text(4.06, float(ys[-1]), lbl, va="center", ha="left", fontsize=10, color=INK)
            ymax = max(ymax, float(ys.max()), float(yr.max()))
            errs[vg] = interp_err_pct(xs, ys, xr, yr, x_lo=0.5, x_hi=4.0)
        ax.set_xlim(0, 4.78)
        ax.set_ylim(0, ymax * 1.09)
        ax.set_xlabel("Drain voltage (V)" if sign > 0 else "Drain voltage, magnitude (V)")
        ax.set_ylabel("Drain current (mA), drawn W = 2.5 µm" if sign > 0 else "|Drain current| (mA), drawn W = 2.5 µm")
        style_axes(ax)
        ax.legend(loc="upper left")
        fig.savefig(out_dir / out_name, dpi=180, bbox_inches="tight", pad_inches=0.1)
        plt.close(fig)
        return errs, by_vg

    m["nmos_l03_idvd_err_pct"], n_out = plot_idvd("nmos_l03", W_NMOS, +1, "nmos_idvd", "ucb180_nmos_l03_idvd.png")
    m["pmos_l03_idvd_err_pct"], p_out = plot_idvd("pmos_l03", W_PMOS, -1, "pmos_idvd", "ucb180_pmos_l03_idvd.png")

    m["nmos_l03"] = nt_data["result"]
    m["pmos_l03"] = pt_data["result"]
    m["nmos_id_3p5_4"] = float(np.interp(3.5, n_out[4][0], n_out[4][1]) * 1e3)
    m["pmos_id_3p5_4"] = float(np.interp(3.5, p_out[4][0], p_out[4][1]) * 1e3)
    m["nmos_id_50mV_2"] = float(np.interp(2.0, nx_l, np.abs(ny_l) * W_NMOS) * 1e6)
    ord_pl = np.argsort(np.abs(px_l))
    m["pmos_id_50mV_2"] = float(np.interp(2.0, np.abs(px_l)[ord_pl], np.abs(py_l)[ord_pl] * W_PMOS) * 1e6)

    import extracted
    m["tox_nm"] = float(extracted.check_row("tox", "gate_oxide.str", '{"kind":"Film thickness","settings":["4.20","SiO2"]}', {}, find["nmos_l03"], lambda _: (None, "")).value) * 1000.0
    m["rs_nplus"] = float(extracted.check_row("rs_n", "rta.str", '{"kind":"Sheet resistance","settings":["2.775","Si","n","junction"]}', {}, find["nmos_l03"], lambda _: (None, "")).value)
    m["rs_pplus"] = float(extracted.check_row("rs_p", "rta.str", '{"kind":"Sheet resistance","settings":["2.775","Si","p","junction"]}', {}, find["pmos_l03"], lambda _: (None, "")).value)

    # High-VD transfer errors at |VG| = 1, 2, 3.3 V
    m["nmos_id_vd3p3_err_pct"] = {}
    m["pmos_id_vd3p3_err_pct"] = {}
    for vg in (1.0, 2.0, 3.3):
        sim_n = float(np.interp(vg, nx_h, np.abs(ny_h) * W_NMOS))
        ord_rn = np.argsort(r_nh[:, 0])
        ref_n = float(np.interp(vg, r_nh[ord_rn, 0], np.abs(r_nh[ord_rn, 1])))
        m["nmos_id_vd3p3_err_pct"][str(vg)] = (sim_n - ref_n) / ref_n * 100.0
        ord_p = np.argsort(np.abs(px_h))
        sim_p = float(np.interp(vg, np.abs(px_h)[ord_p], np.abs(py_h)[ord_p] * W_PMOS))
        ord_rp = np.argsort(np.abs(r_ph[:, 0]))
        ref_p = float(np.interp(vg, np.abs(r_ph[:, 0])[ord_rp], np.abs(r_ph[:, 1])[ord_rp]))
        m["pmos_id_vd3p3_err_pct"][str(vg)] = (sim_p - ref_p) / ref_p * 100.0
    return m


def build_subcmos(proj_dir: Path, out_dir: Path) -> dict:
    find = project_finders(proj_dir)
    ref = load_ref(ROOT / "decks/rit_subcmos2014/reference/rit_subcmos2014.json")
    w_um = 4.0  # John Galt measured NMOS L/W = 2/4 µm
    m: dict = {}

    # 1. NMOS cross-section after metal 1
    draw_cross_section(find["nmos_l2"]("device.str"), out_dir / "subcmos_nmos_l2_cross_section.png", depth=1.5)

    # 2. Transfer curves (log & linear)
    nt_data, nt_lin = load_curve_xy(find["nmos_l2"]("transfer.measurement.json"), role="linear")
    _, nt_hi = load_curve_xy(find["nmos_l2"]("transfer.measurement.json"), role="high")
    _, nx_l, ny_l = nt_lin[0]
    _, nx_h, ny_h = nt_hi[0]
    ord_l = np.argsort(nx_l)
    nx_l, ny_l = nx_l[ord_l], np.abs(ny_l[ord_l]) * w_um
    ord_h = np.argsort(nx_h)
    nx_h, ny_h = nx_h[ord_h], np.abs(ny_h[ord_h]) * w_um

    r_log_l = np.asarray(ref["nmos_l2_idvg_vd0p1_log"]["series"], float)
    r_log_h = np.asarray(ref["nmos_l2_idvg_vd5_log"]["series"], float)
    r_lin = np.asarray(ref["nmos_l2_idvg_vd0p1_lin"]["series"], float)

    # 2a. Log ID-VG
    fig, ax = plt.subplots(figsize=(7.6, 4.3), layout="constrained")
    r_ll_p = _thin(r_log_l, 42)
    r_lh_p = _thin(r_log_h, 42)
    ax.semilogy(nx_l, ny_l, color=BLUE, lw=2.1, label="Simulated, V$_{DS}$ = 0.1 V")
    ax.semilogy(r_ll_p[:, 0], np.abs(r_ll_p[:, 1]), "o", color=BLUE, ms=3.8, linestyle="none",
                label="Measured, V$_{DS}$ = 0.1 V")
    ax.semilogy(nx_h, ny_h, color=EMBER, lw=2.1, label="Simulated, V$_{DS}$ = 4 V")
    ax.semilogy(r_lh_p[:, 0], np.abs(r_lh_p[:, 1]), "o", color=EMBER, ms=3.8, linestyle="none",
                label="Measured, V$_{DS}$ = 5 V")
    ax.set_xlim(0.0, 5.05)
    ax.set_ylim(1e-11, 2e-3)
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("Drain current (A), W = 4 µm")
    style_axes(ax)
    ax.legend(loc="lower right")
    fig.savefig(out_dir / "subcmos_nmos_l2_idvg_log.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    # 2b. Linear ID-VG at VDS = 0.1 V
    fig, ax = plt.subplots(figsize=(7.6, 4.3), layout="constrained")
    r_lin_p = _thin(r_lin, 42)
    ax.plot(nx_l, ny_l * 1e6, color=BLUE, lw=2.1, label="Simulated, V$_{DS}$ = 0.1 V")
    ax.plot(r_lin_p[:, 0], np.abs(r_lin_p[:, 1]) * 1e6, "o", color=INK, ms=3.8, linestyle="none",
            label="Measured (p. 26)")
    ax.set_xlim(0.0, 5.05)
    ymax_lin = max(float((ny_l * 1e6).max()), float((np.abs(r_lin[:, 1]) * 1e6).max()))
    ax.set_ylim(0.0, ymax_lin * 1.1)
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("Drain current (µA), W = 4 µm")
    style_axes(ax)
    ax.legend(loc="upper left")
    fig.savefig(out_dir / "subcmos_nmos_l2_idvg_lin.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    m["idvg_lin_err_2_to_5_pct"] = interp_err_pct(nx_l, ny_l, r_lin[:, 0], np.abs(r_lin[:, 1]), x_lo=2.0, x_hi=5.0)

    # 3. Output ID-VD family (VGS = 2, 3, 4, 5 V)
    _, curves = load_curve_xy(find["nmos_l2"]("output.measurement.json"))
    by_vg = {}
    for meta, x, y in curves:
        import re as _re
        m_vg = _re.search(r"([+-]?\d+(?:\.\d+)?)", str(meta.get("name", "")))
        vg = round(abs(float(m_vg.group(1)))) if m_vg else 0
        if vg in (2, 3, 4, 5):
            ax_s = np.abs(x)
            ay_s = np.abs(y) * w_um * 1e6  # µA for W = 4 µm
            ord_s = np.argsort(ax_s)
            by_vg[vg] = (ax_s[ord_s], ay_s[ord_s])

    fig, ax = plt.subplots(figsize=(8.2, 4.3), layout="constrained")
    errs = {}
    ymax = 0.0
    for i, vg in enumerate((2, 3, 4, 5)):
        xs, ys = by_vg[vg]
        r = np.asarray(ref[f"nmos_l2_idvd_vg{vg}"]["series"], float)
        xr, yr = np.abs(r[:, 0]), np.abs(r[:, 1]) * 1e6
        r_p = _thin(r[np.argsort(np.abs(r[:, 0]))], 28)
        ax.plot(xs, ys, color=BLUE, lw=2.1, label="Simulated" if i == 0 else None)
        ax.plot(np.abs(r_p[:, 0]), np.abs(r_p[:, 1]) * 1e6, "o", color=INK, ms=3.6, linestyle="none",
                label="Measured (p. 25)" if i == 0 else None)
        ax.text(5.08, float(ys[-1]), f"V$_{{GS}}$ = {vg} V", va="center", ha="left", fontsize=10, color=INK)
        ymax = max(ymax, float(ys.max()), float(yr.max()))
        errs[vg] = interp_err_pct(xs, ys, xr, yr, x_lo=1.0, x_hi=4.95)

    ax.set_xlim(0.0, 5.95)
    ax.set_ylim(0.0, ymax * 1.1)
    ax.set_xlabel("Drain voltage (V)")
    ax.set_ylabel("Drain current (µA), W = 4 µm")
    style_axes(ax)
    ax.legend(loc="upper left")
    fig.savefig(out_dir / "subcmos_nmos_l2_idvd.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)

    m["nmos_l2_idvd_err_pct"] = errs
    m["nmos_l2"] = nt_data["result"]
    m["nmos_idrive_uA_um"] = float(nt_data["result"]["Ion_A"]) * 1e6
    m["nmos_K_uA_V2"] = float(nt_data["result"]["beta_A_V2"]) * 2e6

    import extracted
    m["tox_nm"] = float(extracted.check_row(
        "tox", "gate_oxide.str", '{"kind":"Film thickness","settings":["8.5","SiO2"]}',
        {}, find["nmos_l2"], lambda _: (None, ""),
    ).value) * 1000.0
    m["field_oxide_um"] = float(extracted.check_row(
        "fox", "locos.str", '{"kind":"Film thickness","settings":["0.5","SiO2"]}',
        {}, find["nmos_l2"], lambda _: (None, ""),
    ).value)
    return m


def build_finfet(proj_dir: Path, out_dir: Path) -> dict:
    find = project_finders(proj_dir)
    ref = load_ref(ROOT / "decks/rit_finfet10nm/reference/rit_finfet10nm.json")
    td, lin = load_curve_xy(find["fin_t6"]("transfer.measurement.json"), role="linear")
    _, hi = load_curve_xy(find["fin_t6"]("transfer.measurement.json"), role="high")
    _, x_l, y_l = lin[0]
    _, x_h, y_h = hi[0]
    scale = 23.256 * 1e6  # per µm of fin perimeter -> µA/µm

    r34_l = np.asarray(ref["idvg_validation_vd0.05"]["series"], float)
    r34_h = np.asarray(ref["idvg_validation_vd0.75"]["series"], float)
    r57_h = np.asarray(ref["idvg_ol1_vd0.75"]["series"], float)

    fig, ax = plt.subplots(figsize=(8.6, 4.5), layout="constrained")
    ax.semilogy(x_l, np.abs(y_l) * scale, color=BLUE, lw=2.1, label="Simulated, V$_{DS}$ = 0.05 V")
    ax.semilogy(r34_l[:, 0], np.abs(r34_l[:, 1]) * 1e6, "o", mfc="none", mec=BLUE, mew=1.2, ms=4.5,
                linestyle="none", label="RIT thesis simulation, V$_{DS}$ = 0.05 V (Fig. 3.4)")
    ax.semilogy(x_h, np.abs(y_h) * scale, color=EMBER, lw=2.1, label="Simulated, V$_{DS}$ = 0.75 V")
    ax.semilogy(r34_h[:, 0], np.abs(r34_h[:, 1]) * 1e6, "o", mfc="none", mec=EMBER, mew=1.2, ms=4.5,
                linestyle="none", label="RIT thesis simulation, V$_{DS}$ = 0.75 V (Fig. 3.4)")
    ax.semilogy(r57_h[:, 0], np.abs(r57_h[:, 1]) * 1e6, "D", mfc="none", mec=EMBER, mew=1.2, ms=4.5,
                linestyle="none", label="RIT thesis simulation, V$_{DS}$ = 0.75 V (Fig. 5.7)")

    ax.set_xlim(-0.4, 0.77)
    ax.set_ylim(1e-7, 2e3)
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("Drain current (µA per µm of fin perimeter)")
    style_axes(ax)
    ax.legend(loc="lower right")
    fig.savefig(out_dir / "finfet10nm_idvg.png", dpi=180, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)
    return td["result"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ucb161", type=Path, help="Finished Wafer Fab project directory for ucbcmos161")
    ap.add_argument("--ucb180", type=Path, help="Finished Wafer Fab project directory for ucbcmos180")
    ap.add_argument("--subcmos", type=Path, help="Finished Wafer Fab project directory for rit_subcmos2014")
    ap.add_argument("--finfet", type=Path, help="Finished Wafer Fab project directory for rit_finfet10nm")
    ap.add_argument("--out", type=Path, default=ROOT / "pages/img")
    ap.add_argument("--metrics-out", type=Path, default=None)
    args = ap.parse_args()

    apply_style()
    args.out.mkdir(parents=True, exist_ok=True)
    summary: dict = {}
    if args.ucb161:
        summary["ucbcmos161"] = build_ucb161(args.ucb161, args.out)
    if args.ucb180:
        summary["ucbcmos180"] = build_ucb180(args.ucb180, args.out)
    if args.subcmos:
        summary["rit_subcmos2014"] = build_subcmos(args.subcmos, args.out)
    if args.finfet:
        summary["rit_finfet10nm"] = build_finfet(args.finfet, args.out)

    text = json.dumps(summary, indent=2)
    if args.metrics_out:
        args.metrics_out.write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
