#!/usr/bin/env python3
r"""
Generate PNG figures for the PubChemQC wB97X-D data set from the per-molecule
CSV summary. This script is the single figure-generation entry point; the old
analyze.py PNG generator has been removed to avoid duplicate plotting paths.
Dense per-molecule plots are rendered as hexbins rather than raw points.

Generated figures:

  molecular_weight_hist.png
  molecular_atom_count.png
  elements_count.png
  IP_vs_minusHOMO.png
  S1_vs_2T1.png
  DeltaEST_vs_dipole.png
  gap_vs_sbright.png                  Kohn-Sham HOMO-LUMO gap vs. Sbright
  fundamental_gap_vs_sbright_fosc.png IP-EA gap vs. Sbright, colored by oscillator strength
  fundamental_gap_vs_sbright_dipole.png IP-EA gap vs. Sbright, colored by dipole moment
  trajectory_count.png
  chemical_space_umap.png
  chemical_space_tsne.png
  tanimoto_similarity_distribution.png
  murcko_scaffold_frequency.png

Optional inputs:

  --csv PATH       per-molecule CSV (default: csvs/PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_gs_td_min_set.1.0.0.1f34a5b642a41f43538c7f95c6351670.csv.xz under this data_process directory; used by most molecular-property figures)
  --trajectory-csv PATH per-molecule TD-DFT-success CSV containing optimization_trajectory_steps
                   (default: base PubChemQC_wb97xd_def2svp__wb97xd_def2svpd CSV under this data_process directory;
                   used by trajectory_count.png)
  --figures LIST   comma-separated subset of {mw, natom, elements,
                   koopmans, sf, tadf, gap, fundamental_gap, trajectory,
                   diversity, umap, tsne, tanimoto, scaffold, all}
                   default: all
  --diversity-sample N number of molecules sampled for the UMAP and
                   Tanimoto figures (default: 200000); the scaffold
                   figure always uses the full dataset
  --tsne-sample N number of molecules sampled for the t-SNE figure
                   (default: 100000)
  --diversity-seed N deterministic seed for chemical diversity sampling
                   (default: 1)
  --tanimoto-pairs N number of random fingerprint pairs for the Tanimoto
                   distribution (default: 1000000)
  --outdir PATH    directory to write the PNGs (default: figures under this data_process directory)
  --dpi N          output PNG DPI (default: 300)

Implementation notes:

  * Polars is used for streaming CSV ingestion at 10M-row scale.
  * Matplotlib is forced into Agg mode so the script runs headless.
  * Hexbin plots use a logarithmic color scale because the per-cell
    counts span several orders of magnitude.
  * Marginal histograms are added to the Koopmans figure but not to SF/TADF,
    where the message is the diagonal threshold rather than the marginals.
  * No legends are placed inside the data area for the dense plots;
    annotations sit in the corner with a translucent background to
    avoid hiding density.
  * Energy values stored in hartree are converted to eV for plotting
    where physically appropriate.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import subprocess
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter
import numpy as np

try:
    import polars as pl
except ImportError:
    sys.stderr.write("ERROR: requires polars. Install with: pip install polars\n")
    sys.exit(1)


HARTREE_TO_EV = 27.211386245988
N_EXCITED = 10
OSC_THRESH = 0.01
MW_XMAX = 450
NATOM_XMAX = 51
DEFAULT_DIVERSITY_SAMPLE = 200_000
DEFAULT_TANIMOTO_PAIRS = 1_000_000
DEFAULT_TSNE_SAMPLE = 100_000
DEFAULT_TSNE_SVD_COMPONENTS = 50
DEFAULT_TSNE_PERPLEXITY = 30
DEFAULT_TSNE_MAX_ITER = 1_000
DATA_PROCESS_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CSV_BASENAME = "PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_gs_td_min_set.1.0.0.1f34a5b642a41f43538c7f95c6351670.csv.xz"
DEFAULT_CSV_PATH = os.path.join(DATA_PROCESS_DIR, "csvs", DEFAULT_CSV_BASENAME)
GS_TD_MIN_SET_SIZE = 11_297_779
DEFAULT_TRAJECTORY_CSV_BASENAME = "PubChemQC_wb97xd_def2svp__wb97xd_def2svpd.1.0.0.c51f37be660f81b2256b14f52f851c23.csv.xz"
DEFAULT_TRAJECTORY_CSV_PATH = os.path.join(DATA_PROCESS_DIR, "csvs", DEFAULT_TRAJECTORY_CSV_BASENAME)
DEFAULT_OUTDIR = os.path.join(DATA_PROCESS_DIR, "figures")
FINGERPRINT_BITS = 2048
FINGERPRINT_RADIUS = 2

# ── Style configuration ──────────────────────────────────────────────────────
# Conservative serif style suitable for ACS/JCIM figures, with sizing tuned
# so that single-column figures (~3.3 in wide) and double-column (~7 in wide)
# both remain readable when scaled.
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 100,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "pdf.fonttype": 42,    # embed TrueType, not Type 3 (ACS requirement)
    "ps.fonttype": 42,
})


# ── Element parsing (mirrors aggregate_csv_stats.py) ─────────────────────────
_ELEMENT_RE = re.compile(r"([A-Z][a-z]?)(\d*)")
_PERIODIC_Z = {
    "H":1,"He":2,"Li":3,"Be":4,"B":5,"C":6,"N":7,"O":8,"F":9,"Ne":10,
    "Na":11,"Mg":12,"Al":13,"Si":14,"P":15,"S":16,"Cl":17,"Ar":18,
    "K":19,"Ca":20,"Sc":21,"Ti":22,"V":23,"Cr":24,"Mn":25,"Fe":26,
    "Co":27,"Ni":28,"Cu":29,"Zn":30,"Ga":31,"Ge":32,"As":33,"Se":34,
    "Br":35,"Kr":36,
}


def _ensure_outdir(path: str) -> None:
    if path and not os.path.isdir(path):
        os.makedirs(path, exist_ok=True)


def _resolve_data_process_path(path: str | None) -> str | None:
    """Resolve relative CLI paths against this data_process directory."""
    if not path or os.path.isabs(path):
        return path
    return os.path.join(DATA_PROCESS_DIR, path)


def _materialize_csv_if_needed(csv_path: str) -> str:
    """Return a plain CSV path, materializing .xz input into /tmp if needed."""
    if not csv_path.endswith(".xz"):
        return csv_path

    src = os.path.abspath(csv_path)
    cache_dir = os.environ.get("MAKE_FIGURES_CACHE_DIR", "/tmp")
    cache_path = os.path.join(cache_dir, os.path.basename(csv_path[:-3]))
    src_mtime = os.path.getmtime(src)
    if (os.path.isfile(cache_path) and os.path.getsize(cache_path) > 0 and
            os.path.getmtime(cache_path) >= src_mtime):
        print(f"[main] using decompressed cache: {cache_path}", file=sys.stderr)
        return cache_path

    tmp_path = f"{cache_path}.{os.getpid()}.tmp"
    print(f"[main] decompressing {csv_path} -> {cache_path}", file=sys.stderr)
    try:
        with open(tmp_path, "wb") as out:
            subprocess.run(["xz", "-dc", "--", src], stdout=out, check=True)
        os.replace(tmp_path, cache_path)
    except Exception:
        try:
            if os.path.exists(tmp_path):
                os.remove(tmp_path)
        finally:
            raise
    return cache_path


def _stream_columns(csv_path: str, columns: list[str],
                    extra_filter: pl.Expr | None = None,
                    cast_to_float: list[str] | None = None) -> pl.DataFrame:
    """Stream-read a subset of CSV columns, optionally with a filter and casts."""
    lf = pl.scan_csv(csv_path, infer_schema_length=10_000, low_memory=True)
    select_exprs: list[Any] = []
    cast_set = set(cast_to_float or [])
    for c in columns:
        if c in cast_set:
            select_exprs.append(pl.col(c).cast(pl.Float64, strict=False).alias(c))
        else:
            select_exprs.append(pl.col(c))
    lf = lf.select(select_exprs)
    if extra_filter is not None:
        lf = lf.filter(extra_filter)
    return lf.collect(engine="streaming")





def _format_count_axis(ax: plt.Axes) -> None:
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:,.0f}"))
    ax.yaxis.get_offset_text().set_visible(False)


def _save_png(fig: plt.Figure, outpath: str, dpi: int) -> None:
    fig.savefig(outpath, dpi=dpi)
    plt.close(fig)


def _first_bright_singlet(df: pl.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    energies = np.column_stack([
        df.get_column(f"singlet_exc_energy_{i}_ev").to_numpy()
        for i in range(1, N_EXCITED + 1)
    ])
    osc = np.column_stack([
        df.get_column(f"singlet_osc_strength_{i}").to_numpy()
        for i in range(1, N_EXCITED + 1)
    ])
    sbright = np.full(len(df), np.nan)
    fbright = np.full(len(df), np.nan)
    for i in range(N_EXCITED):
        mask = np.isnan(sbright) & np.isfinite(energies[:, i]) & np.isfinite(osc[:, i]) & (osc[:, i] >= OSC_THRESH)
        sbright[mask] = energies[mask, i]
        fbright[mask] = osc[mask, i]
    return sbright, fbright


# ── Figure 1: Molecular-weight distribution ───────────────────────────────────
def fig_mw_distribution(csv_path: str, outpath: str, dpi: int = 300) -> None:
    df = _stream_columns(csv_path, ["molecular_weight"],
                         cast_to_float=["molecular_weight"])
    mw = df.get_column("molecular_weight").drop_nulls().to_numpy()
    print(f"[mw] {len(mw):,} molecules with molecular_weight",
          file=sys.stderr)

    fig, ax = plt.subplots(figsize=(3.3, 2.6))
    bins = np.linspace(0, max(700, np.percentile(mw, 99.9)), 80)
    n, edges, patches = ax.hist(mw, bins=bins, color="#3b528b",
                                edgecolor="white", linewidth=0.3)
    ax.set_xlabel("Molecular weight (Da)")
    ax.set_ylabel("Number of molecules")
    ax.set_xlim(0, MW_XMAX)
    _format_count_axis(ax)
    # Annotation: median
    med = float(np.median(mw))
    ax.axvline(med, color="#fde725", linestyle="--", linewidth=1.0)
    ax.annotate(f"median {med:.0f} Da", xy=(med, 1.0),
                xycoords=("data", "axes fraction"), xytext=(0, 8),
                textcoords="offset points", ha="center", va="bottom",
                fontsize=8, color="black", clip_on=False,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                          edgecolor="none", alpha=0.9))
    ax.text(0.97, 0.95, f"$N = {len(mw):,}$",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=13,
            clip_on=False,
            bbox=dict(boxstyle="round,pad=0.30",
                      facecolor="white", edgecolor="none", alpha=0.8))
    _save_png(fig, outpath, dpi)
    print(f"[mw] wrote {outpath}", file=sys.stderr)


# ── Figure 2: Atom-count distribution ─────────────────────────────────────────
def fig_natom_distribution(csv_path: str, outpath: str, dpi: int = 300) -> None:
    df = _stream_columns(csv_path, ["natom", "heavy_atom_count"],
                         cast_to_float=["natom", "heavy_atom_count"])
    natom = df.get_column("natom").drop_nulls().to_numpy()
    heavy = df.get_column("heavy_atom_count").drop_nulls().to_numpy()
    print(f"[natom] {len(natom):,} molecules", file=sys.stderr)

    fig, ax = plt.subplots(figsize=(3.3, 2.6))
    nat_max = int(np.percentile(natom, 99.9)) + 1
    bins = np.arange(0, nat_max + 1) - 0.5
    ax.hist(natom, bins=bins, color="#3b528b", alpha=0.85,
            edgecolor="white", linewidth=0.2, label="all atoms")
    ax.hist(heavy, bins=bins, color="#fde725", alpha=0.7,
            edgecolor="white", linewidth=0.2, label="heavy atoms only")
    ax.set_xlabel("Atoms per molecule")
    ax.set_ylabel("Number of molecules")
    ax.set_xlim(0, NATOM_XMAX)
    _format_count_axis(ax)
    ax.legend(loc="upper right", frameon=False)
    ax.text(0.97, 0.78,
            f"$N = {GS_TD_MIN_SET_SIZE:,}$\n"
            f"all atoms: median {int(np.median(natom))}\n"
            f"heavy: median {int(np.median(heavy))}",
            transform=ax.transAxes, ha="right", va="top", fontsize=9,
            bbox=dict(boxstyle="round,pad=0.25",
                      facecolor="white", edgecolor="none", alpha=0.9))
    _save_png(fig, outpath, dpi)
    print(f"[natom] wrote {outpath}", file=sys.stderr)


# ── Figure 3: Element occurrence ──────────────────────────────────────────────
def fig_element_counts(csv_path: str, outpath: str, dpi: int = 300) -> None:
    """Count molecules containing each element, then plot a bar chart with
    a log y-axis (counts span ~10^7 to ~10^0 across the periodic table)."""
    df = _stream_columns(csv_path, ["svp_formula", "pubchem_molecular_formula"])
    formulas = (
        df.with_columns(
            pl.when(pl.col("svp_formula").is_null() |
                    (pl.col("svp_formula").cast(pl.Utf8) == ""))
              .then(pl.col("pubchem_molecular_formula"))
              .otherwise(pl.col("svp_formula"))
              .alias("formula")
        ).get_column("formula").to_list()
    )

    from collections import Counter
    counter: Counter[str] = Counter()
    for formula in formulas:
        if not formula:
            continue
        seen: set[str] = set()
        for symbol, _ in _ELEMENT_RE.findall(str(formula)):
            if symbol:
                seen.add(symbol)
        for symbol in seen:
            counter[symbol] += 1

    # Sort by atomic number; missing Z get pushed to the end.
    items = sorted(counter.items(),
                   key=lambda kv: (_PERIODIC_Z.get(kv[0], 999), kv[0]))
    symbols = [k for k, _ in items]
    counts = [v for _, v in items]

    fig, ax = plt.subplots(figsize=(13.5, 5.8))
    colors = ["#440154" if c >= 1000 else "#bbbbbb" for c in counts]
    bars = ax.bar(range(len(symbols)), counts, color=colors,
                  edgecolor="white", linewidth=0.35)
    ax.set_yscale("log")
    ax.set_xticks(range(len(symbols)))
    ax.set_xticklabels(symbols, fontsize=12)
    ax.set_ylabel("Number of molecules containing element", fontsize=18)
    ax.yaxis.set_label_coords(-0.085, 0.54)
    ax.tick_params(axis="y", labelsize=13)
    ax.set_xlim(-0.6, len(symbols) - 0.4)
    ax.axhline(1000, color="#888", linestyle=":", linewidth=0.6)
    ax.text(0.58, 1450, "1,000-molecule threshold",
            transform=ax.get_yaxis_transform(), ha="left", va="bottom",
            fontsize=18, color="#555", clip_on=True,
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                      edgecolor="none", alpha=0.85))
    n_above = sum(1 for c in counts if c >= 1000)
    ax.text(0.56, 1.035,
            f"$N = {len(formulas):,}$\n"
            f"{len(symbols)} elements; {n_above} with " r"$\geq$" f"1,000 molecules",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=20,
            clip_on=False,
            bbox=dict(boxstyle="round,pad=0.30",
                      facecolor="white", edgecolor="none", alpha=0.9))
    _save_png(fig, outpath, dpi)
    print(f"[elements] {len(symbols)} elements; {n_above} with >=1000 mol",
          file=sys.stderr)
    print(f"[elements] wrote {outpath}", file=sys.stderr)


# ── Figure 4: Koopmans IP vs -eps_HOMO with marginals ────────────────────────
def fig_koopmans(csv_path: str, outpath: str, dpi: int = 300) -> None:
    df = _stream_columns(
        csv_path,
        ["alpha_homo_hartree", "ionization_potential_hartree",
         "cation_calculation_status"],
        extra_filter=pl.col("cation_calculation_status") == "success",
        cast_to_float=["alpha_homo_hartree", "ionization_potential_hartree"],
    )
    df = df.drop_nulls(subset=["alpha_homo_hartree",
                               "ionization_potential_hartree"])
    neg_homo = -df.get_column("alpha_homo_hartree").to_numpy() * HARTREE_TO_EV
    ip = df.get_column("ionization_potential_hartree").to_numpy() * HARTREE_TO_EV
    n = len(neg_homo)
    print(f"[koopmans] {n:,} molecules", file=sys.stderr)

    # OLS regression
    xbar, ybar = neg_homo.mean(), ip.mean()
    var_x = ((neg_homo - xbar) ** 2).mean()
    cov_xy = ((neg_homo - xbar) * (ip - ybar)).mean()
    slope = cov_xy / var_x
    intercept = ybar - slope * xbar
    var_y = ((ip - ybar) ** 2).mean()
    r2 = (cov_xy ** 2) / (var_x * var_y)
    res = ip - neg_homo
    mae = np.mean(np.abs(res))

    # Plot range
    lo = float(np.percentile(np.r_[neg_homo, ip], 0.1))
    hi = float(np.percentile(np.r_[neg_homo, ip], 99.9))

    # Joint figure with marginals using GridSpec; reserve a column for the
    # vertical colorbar so it does not overlap the right marginal histogram.
    fig = plt.figure(figsize=(4.8, 4.4))
    gs = fig.add_gridspec(2, 3, width_ratios=[4, 1, 0.18],
                          height_ratios=[1, 4],
                          wspace=0.05, hspace=0.05)
    ax_main = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_main)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax_main)
    cax = fig.add_subplot(gs[1, 2])

    # Hexbin density
    hb = ax_main.hexbin(neg_homo, ip, gridsize=80, bins="log",
                        cmap="viridis", mincnt=1, extent=(lo, hi, lo, hi))
    # Identity line
    ax_main.plot([lo, hi], [lo, hi], color="white", linestyle="--",
                 linewidth=1.0, alpha=0.9, label="$y = x$")
    # Regression line
    xs = np.linspace(lo, hi, 100)
    ax_main.plot(xs, slope * xs + intercept, color="#fde725",
                 linestyle="-", linewidth=1.0,
                 label=f"OLS: $a={slope:.3f}$, $b={intercept:+.2f}$ eV")
    ax_main.set_xlabel(r"$-\varepsilon_{\mathrm{HOMO}}$ (eV)")
    ax_main.set_ylabel(r"IP $= E(\mathrm{cation}) - E(\mathrm{neutral})$ (eV)")
    ax_main.set_xlim(lo, hi)
    ax_main.set_ylim(lo, hi)
    ax_main.legend(loc="lower right", frameon=False, fontsize=7)
    ax_main.text(0.03, 0.97,
                 f"$N={n:,}$\n$R^2={r2:.4f}$\nMAE = {mae:.3f} eV",
                 transform=ax_main.transAxes, ha="left", va="top", fontsize=7,
                 bbox=dict(boxstyle="round,pad=0.25",
                           facecolor="black", edgecolor="none", alpha=0.55),
                 color="white")

    # Marginal histograms
    bins = np.linspace(lo, hi, 80)
    ax_top.hist(neg_homo, bins=bins, color="#3b528b", edgecolor="none")
    ax_top.set_yticks([])
    ax_top.tick_params(axis="x", labelbottom=False)
    ax_top.spines["left"].set_visible(False)

    ax_right.hist(ip, bins=bins, orientation="horizontal",
                  color="#3b528b", edgecolor="none")
    ax_right.set_xticks([])
    ax_right.tick_params(axis="y", labelleft=False)
    ax_right.spines["bottom"].set_visible(False)

    # Vertical colorbar in its own dedicated column.
    cbar = fig.colorbar(hb, cax=cax)
    cbar.set_label("Molecules per hex (log scale)", fontsize=7)
    cbar.ax.tick_params(labelsize=7)

    _save_png(fig, outpath, dpi)
    print(f"[koopmans] wrote {outpath} "
          f"(slope={slope:.3f}, intercept={intercept:+.3f} eV, "
          f"R^2={r2:.4f}, MAE={mae:.3f} eV)", file=sys.stderr)


# ── Figure 5: Singlet fission E(S1) vs 2*E(T1) ────────────────────────────────
def fig_sf(csv_path: str, outpath: str, dpi: int = 300) -> None:
    df = _stream_columns(
        csv_path,
        ["singlet_exc_energy_1_ev", "triplet_exc_energy_1_ev"],
        cast_to_float=["singlet_exc_energy_1_ev", "triplet_exc_energy_1_ev"],
    )
    df = df.drop_nulls()
    s1 = df.get_column("singlet_exc_energy_1_ev").to_numpy()
    t1 = df.get_column("triplet_exc_energy_1_ev").to_numpy()
    n = len(s1)
    n_sf = int(np.sum(s1 >= 2 * t1))
    n_sf_margin = int(np.sum(s1 >= 2 * t1 + 0.1))
    print(f"[sf] {n:,} molecules; SF candidates {n_sf:,} ({100*n_sf/n:.2f}%)",
          file=sys.stderr)

    # Plot E(S1) on x and 2*E(T1) on y so the SF-allowed region is below
    # the diagonal: 2E(T1) <= E(S1).
    two_t1 = 2 * t1
    lo = 0.0
    hi = float(np.percentile(np.r_[s1, two_t1], 99.5))

    fig, ax = plt.subplots(figsize=(3.6, 3.4))
    hb = ax.hexbin(s1, two_t1, gridsize=70, bins="log", cmap="viridis",
                   mincnt=1, extent=(lo, hi, lo, hi))
    ax.plot([lo, hi], [lo, hi], color="#d62728", linestyle="--",
            linewidth=1.6, label=r"$E(\mathrm{S}_1) = 2 E(\mathrm{T}_1)$")
    ax.set_xlabel(r"$E(\mathrm{S}_1)$ (eV)")
    ax.set_ylabel(r"$2 E(\mathrm{T}_1)$ (eV)")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.legend(loc="lower right", frameon=True, fontsize=8,
              facecolor="white", edgecolor="none", framealpha=0.85)
    ax.text(0.03, 0.97,
            f"$N={n:,}$\n"
            f"SF condition: $2E(T_1) \\leq E(S_1)$\n"
            f"below red diagonal\n"
            f"SF candidates: {n_sf:,} ({100*n_sf/n:.2f}%)\n"
            f"with $\\geq$0.1 eV margin: {n_sf_margin:,}",
            transform=ax.transAxes, ha="left", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.25",
                      facecolor="black", edgecolor="none", alpha=0.55),
            color="white")
    cbar = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Molecules per hex (log)", fontsize=7)
    cbar.ax.tick_params(labelsize=7)
    _save_png(fig, outpath, dpi)
    print(f"[sf] wrote {outpath}", file=sys.stderr)


# ── Figure 6: TADF Delta E_ST vs ground-state dipole ──────────────────────────
def fig_tadf(csv_path: str, outpath: str, dpi: int = 300) -> None:
    df = _stream_columns(
        csv_path,
        ["singlet_exc_energy_1_ev", "triplet_exc_energy_1_ev",
         "total_dipole_moment_debye"],
        cast_to_float=["singlet_exc_energy_1_ev", "triplet_exc_energy_1_ev",
                       "total_dipole_moment_debye"],
    )
    df = df.drop_nulls()
    s1 = df.get_column("singlet_exc_energy_1_ev").to_numpy()
    t1 = df.get_column("triplet_exc_energy_1_ev").to_numpy()
    dip = df.get_column("total_dipole_moment_debye").to_numpy()
    dst = s1 - t1
    n = len(dst)
    n_tadf = int(np.sum(np.abs(dst) <= 0.1))
    print(f"[tadf] {n:,} molecules; TADF |dE_ST| <= 0.1 eV: {n_tadf:,} "
          f"({100*n_tadf/n:.2f}%)", file=sys.stderr)

    x_lo = 0.0
    x_hi = float(np.percentile(dip, 99.5))
    y_lo = float(np.percentile(dst, 0.5))
    y_hi = float(np.percentile(dst, 99.5))

    fig, ax = plt.subplots(figsize=(3.8, 3.0))
    hb = ax.hexbin(dip, dst, gridsize=80, bins="log", cmap="viridis",
                   mincnt=1, extent=(x_lo, x_hi, y_lo, y_hi))
    # TADF threshold band
    ax.axhspan(-0.1, 0.1, color="#fde725", alpha=0.18,
               label=r"TADF $|\Delta E_{\mathrm{ST}}| \leq 0.1$ eV")
    ax.axhline(0.0, color="white", linestyle=":", linewidth=0.6)
    ax.set_xlabel(r"Ground-state dipole moment $\mu$ (Debye)")
    ax.set_ylabel(r"$\Delta E_{\mathrm{ST}} = E(\mathrm{S}_1) - E(\mathrm{T}_1)$ (eV)")
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.legend(loc="lower right", frameon=False, fontsize=7)
    ax.text(0.03, 0.97,
            f"$N={n:,}$\n"
            f"TADF candidates: {n_tadf:,} ({100*n_tadf/n:.2f}%)",
            transform=ax.transAxes, ha="left", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.25",
                      facecolor="black", edgecolor="none", alpha=0.55),
            color="white")
    cbar = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Molecules per hex (log)", fontsize=7)
    cbar.ax.tick_params(labelsize=7)
    _save_png(fig, outpath, dpi)
    print(f"[tadf] wrote {outpath}", file=sys.stderr)



# -- Additional PNG figures formerly generated by analyze.py -------------------
def fig_gap_vs_sbright(csv_path: str, outpath: str, dpi: int = 300) -> None:
    """Plot the Kohn-Sham HOMO-LUMO gap against the lowest bright singlet.

    The input is gs_td_min_set by default. The plotted N is smaller than the
    input row count because rows without a finite HOMO-LUMO gap or first bright
    singlet are dropped.
    """
    cols = ["alpha_gap_hartree"]
    cols += [f"singlet_exc_energy_{i}_ev" for i in range(1, N_EXCITED + 1)]
    cols += [f"singlet_osc_strength_{i}" for i in range(1, N_EXCITED + 1)]
    df = _stream_columns(csv_path, cols, cast_to_float=cols)
    sbright, _ = _first_bright_singlet(df)
    gap = df.get_column("alpha_gap_hartree").to_numpy() * HARTREE_TO_EV
    mask = np.isfinite(gap) & np.isfinite(sbright)
    gap = gap[mask]
    sbright = sbright[mask]
    n = len(gap)
    print(f"[gap] {n:,} molecules with first bright singlet", file=sys.stderr)

    x_lo = 0.0
    y_lo = 0.0
    x_hi = float(np.percentile(gap, 99.5))
    y_hi = float(np.percentile(sbright, 99.5))
    fig, ax = plt.subplots(figsize=(3.6, 3.4))
    hb = ax.hexbin(gap, sbright, gridsize=80, bins="log", cmap="viridis",
                   mincnt=1, extent=(x_lo, x_hi, y_lo, y_hi))
    ax.set_xlabel("Kohn-Sham HOMO-LUMO gap (eV)")
    ax.set_ylabel(r"Lowest bright singlet energy, $S_{\mathrm{bright}}$ (eV)")
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.text(0.03, 0.97, f"gs_td_min_set subset\nHOMO-LUMO gap, $S_{{bright}}$\n$N={n:,}$", transform=ax.transAxes,
            ha="left", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="black",
                      edgecolor="none", alpha=0.55), color="white")
    cbar = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Molecules per hex (log)", fontsize=7)
    cbar.ax.tick_params(labelsize=7)
    _save_png(fig, outpath, dpi)
    print(f"[gap] wrote {outpath}", file=sys.stderr)


def fig_fundamental_gap_vs_sbright(csv_path: str, outpaths: dict[str, str], dpi: int = 300) -> None:
    """Plot IP-EA fundamental gap against the lowest bright singlet.

    The input is gs_td_min_set by default. The plotted N is the subset with
    finite IP, EA, first bright singlet, oscillator strength, and dipole moment.
    """
    cols = ["ionization_potential_hartree", "electron_affinity_hartree", "total_dipole_moment_debye"]
    cols += [f"singlet_exc_energy_{i}_ev" for i in range(1, N_EXCITED + 1)]
    cols += [f"singlet_osc_strength_{i}" for i in range(1, N_EXCITED + 1)]
    df = _stream_columns(csv_path, cols, cast_to_float=cols)
    sbright, fbright = _first_bright_singlet(df)
    ip = df.get_column("ionization_potential_hartree").to_numpy() * HARTREE_TO_EV
    ea = df.get_column("electron_affinity_hartree").to_numpy() * HARTREE_TO_EV
    fundamental_gap = ip - ea
    dip = df.get_column("total_dipole_moment_debye").to_numpy()
    mask = np.isfinite(fundamental_gap) & np.isfinite(sbright) & np.isfinite(fbright) & np.isfinite(dip)
    x = fundamental_gap[mask]
    y = sbright[mask]
    fbright = fbright[mask]
    dip = dip[mask]
    n = len(x)
    print(f"[fundamental_gap] {n:,} molecules", file=sys.stderr)

    lo = 0.0
    hi = float(np.percentile(np.r_[x, y], 99.5))
    for color_arr, clabel, key in [
        (fbright, "Mean oscillator strength", "fosc"),
        (dip, "Mean ground-state dipole moment (Debye)", "dipole"),
    ]:
        fig, ax = plt.subplots(figsize=(3.6, 3.4))
        hb = ax.hexbin(x, y, C=color_arr, reduce_C_function=np.mean,
                       gridsize=80, cmap="viridis", mincnt=1,
                       extent=(lo, hi, lo, hi))
        ax.plot([lo, hi], [lo, hi], color="white", linestyle="--",
                linewidth=1.0, label=r"$E_{bright}=E_g^{fund}$")
        ax.set_xlabel("Fundamental gap = IP - EA (eV)")
        ax.set_ylabel("First bright singlet energy (eV)")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.legend(loc="lower right", frameon=False, fontsize=7)
        ax.text(0.03, 0.97, f"gs_td_min_set subset\nIP/EA, dipole, $S_{{bright}}$\n$N={n:,}$", transform=ax.transAxes,
                ha="left", va="top", fontsize=7,
                bbox=dict(boxstyle="round,pad=0.25", facecolor="black",
                          edgecolor="none", alpha=0.55), color="white")
        cbar = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
        cbar.set_label(clabel, fontsize=7)
        cbar.ax.tick_params(labelsize=7)
        _save_png(fig, outpaths[key], dpi)
        print(f"[fundamental_gap] wrote {outpaths[key]}", file=sys.stderr)


# ── Figure 7: Trajectory step-count distribution ──────────────────────────────
def fig_trajectory(csv_path: str, outpath: str, dpi: int = 300) -> None:
    """Read optimization_trajectory_steps from the molecule CSV and plot it."""
    csv_path = _materialize_csv_if_needed(csv_path)
    lf = pl.scan_csv(csv_path, infer_schema_length=10_000, low_memory=True)
    col = "optimization_trajectory_steps"
    if col not in lf.collect_schema().names():
        print(f"[trajectory] expected {col} column in {csv_path}", file=sys.stderr)
        return

    steps_expr = pl.col(col).cast(pl.Int64, strict=False).alias("steps")
    summary = lf.select([
        pl.len().alias("input_rows"),
        (steps_expr.is_not_null() & (steps_expr > 0)).sum().alias("readable_rows"),
    ]).collect(engine="streaming")
    input_rows = int(summary.get_column("input_rows")[0])
    readable_rows = int(summary.get_column("readable_rows")[0])
    unreadable_rows = input_rows - readable_rows

    n_steps = (
        lf.select(steps_expr)
        .filter(pl.col("steps").is_not_null() & (pl.col("steps") > 0))
        .collect(engine="streaming")
        .get_column("steps")
        .to_numpy()
    )
    if len(n_steps) == 0:
        print(f"[trajectory] no readable {col} values in {csv_path}", file=sys.stderr)
        return

    median = int(np.median(n_steps))
    p90 = int(np.percentile(n_steps, 90))
    p99 = int(np.percentile(n_steps, 99))
    total = int(n_steps.sum())
    print(f"[trajectory] input {input_rows:,}; readable {readable_rows:,}; "
          f"unreadable {unreadable_rows:,}; median {median}, p90 {p90}, "
          f"p99 {p99}, total {total:,}", file=sys.stderr)

    fig, (ax_left, ax_right) = plt.subplots(1, 2, figsize=(7.0, 2.8),
                                            gridspec_kw={"wspace": 0.3})

    cap = max(p99 + 5, 80)
    bins = np.arange(1, cap + 2) - 0.5
    ax_left.hist(np.clip(n_steps, 1, cap), bins=bins, color="#3b528b",
                 edgecolor="white", linewidth=0.2)
    ax_left.set_xlabel("DFT optimization steps per molecule")
    ax_left.set_ylabel("Number of molecules")
    ax_left.set_xlim(0, cap)
    ax_left.axvline(median, color="#fde725", linestyle="--", linewidth=1.0)
    ax_left.text(median + 1, ax_left.get_ylim()[1] * 0.95,
                 f"median {median}", ha="left", va="top", fontsize=8)
    ax_left.text(0.97, 0.95,
                 f"input rows = {input_rows:,}\nreadable = {readable_rows:,}\nunreadable = {unreadable_rows:,}\np90 = {p90}\np99 = {p99}\nmax = {n_steps.max()}",
                 transform=ax_left.transAxes, ha="right", va="top", fontsize=7,
                 bbox=dict(boxstyle="round,pad=0.25",
                           facecolor="white", edgecolor="none", alpha=0.85))

    sorted_steps = np.sort(n_steps)
    cumulative_frac = np.arange(1, readable_rows + 1) / readable_rows
    ax_right.plot(sorted_steps, cumulative_frac, color="#3b528b", linewidth=1.2)
    ax_right.set_xlabel("DFT optimization steps per molecule")
    ax_right.set_ylabel("Cumulative fraction of readable trajectories")
    ax_right.set_xlim(0, cap)
    ax_right.set_ylim(0, 1.02)
    ax_right.axhline(0.9, color="#888", linestyle=":", linewidth=0.6)
    ax_right.axhline(0.99, color="#888", linestyle=":", linewidth=0.6)
    ax_right.text(0.03, 0.97,
                  f"Total trajectory points: {total/1e6:.1f} M",
                  transform=ax_right.transAxes, ha="left", va="top", fontsize=7,
                  bbox=dict(boxstyle="round,pad=0.25",
                            facecolor="white", edgecolor="none", alpha=0.85))

    _save_png(fig, outpath, dpi)
    print(f"[trajectory] wrote {outpath}", file=sys.stderr)



# -- Chemical diversity figures ------------------------------------------------
def _load_structure_sample(csv_path: str, sample_size: int, seed: int) -> pl.DataFrame:
    """Load a deterministic SMILES sample for RDKit-based diversity figures."""
    lf = pl.scan_csv(csv_path, infer_schema_length=10_000, low_memory=True)
    smiles_expr = (
        pl.when(pl.col("svp_canonical_smiles").is_null() |
                (pl.col("svp_canonical_smiles").cast(pl.Utf8) == ""))
          .then(pl.col("pubchem_smiles"))
          .otherwise(pl.col("svp_canonical_smiles"))
          .alias("smiles")
    )
    df = (
        lf.select([
            pl.col("compound_id"),
            smiles_expr,
            pl.col("molecular_weight").cast(pl.Float64, strict=False),
            pl.col("heavy_atom_count").cast(pl.Float64, strict=False),
        ])
        .filter(pl.col("smiles").is_not_null() & (pl.col("smiles").cast(pl.Utf8) != ""))
        .collect(engine="streaming")
    )
    n = min(sample_size, len(df))
    if n < len(df):
        df = df.sample(n=n, seed=seed, shuffle=True)
    return df


def _fingerprints_and_scaffolds(smiles: list[str]) -> tuple[list[Any], np.ndarray, list[str], list[int]]:
    try:
        from rdkit import Chem, DataStructs, RDLogger
        from rdkit.Chem import rdFingerprintGenerator
        from rdkit.Chem.Scaffolds import MurckoScaffold
    except ImportError:
        sys.stderr.write("ERROR: diversity figures require RDKit in the active Python environment\n")
        raise

    RDLogger.DisableLog("rdApp.*")
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=FINGERPRINT_RADIUS, fpSize=FINGERPRINT_BITS
    )
    fps: list[Any] = []
    bit_rows: list[np.ndarray] = []
    scaffolds: list[str] = []
    keep_idx: list[int] = []
    skipped = 0

    for idx, smi in enumerate(smiles):
        try:
            mol = Chem.MolFromSmiles(str(smi))
            if mol is None:
                skipped += 1
                continue
            fp = generator.GetFingerprint(mol)
            arr = np.zeros((FINGERPRINT_BITS,), dtype=np.uint8)
            DataStructs.ConvertToNumpyArray(fp, arr)
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
            if not scaffold:
                scaffold = "acyclic"
        except Exception:
            skipped += 1
            continue
        fps.append(fp)
        bit_rows.append(arr)
        scaffolds.append(scaffold)
        keep_idx.append(idx)

    if skipped:
        print(f"[diversity] skipped {skipped:,} SMILES that failed RDKit parsing/scaffold generation", file=sys.stderr)

    if not bit_rows:
        raise ValueError("no valid RDKit molecules found in SMILES sample")
    return fps, np.vstack(bit_rows), scaffolds, keep_idx


def _prepare_diversity_data(csv_path: str, sample_size: int, seed: int) -> dict[str, Any]:
    df = _load_structure_sample(csv_path, sample_size, seed)
    smiles = df.get_column("smiles").to_list()
    fps, bits, scaffolds, keep_idx = _fingerprints_and_scaffolds(smiles)
    keep = np.asarray(keep_idx, dtype=int)
    mw = df.get_column("molecular_weight").to_numpy()[keep]
    heavy = df.get_column("heavy_atom_count").to_numpy()[keep]
    print(f"[diversity] sampled {len(df):,} rows; {len(fps):,} valid RDKit molecules", file=sys.stderr)
    return {"fps": fps, "bits": bits, "scaffolds": scaffolds, "mw": mw, "heavy": heavy}


def fig_chemical_space_umap(diversity: dict[str, Any], outpath: str, dpi: int = 300,
                            seed: int = 1) -> None:
    try:
        import umap
    except ImportError:
        sys.stderr.write("ERROR: UMAP figure requires umap-learn. Install with: pip install umap-learn\n")
        raise

    bits = diversity["bits"].astype(bool)
    mw = np.asarray(diversity["mw"], dtype=float)
    n = bits.shape[0]
    print(f"[umap] fitting UMAP for {n:,} fingerprints", file=sys.stderr)
    reducer = umap.UMAP(
        n_neighbors=30,
        min_dist=0.1,
        n_components=2,
        metric="jaccard",
        random_state=seed,
        low_memory=True,
    )
    coords = reducer.fit_transform(bits)

    color = np.clip(mw, 0, np.nanpercentile(mw, 99.5))
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    sc = ax.scatter(coords[:, 0], coords[:, 1], c=color, s=2.0, alpha=0.55,
                    cmap="viridis", linewidths=0, rasterized=True)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.text(0.03, 0.97,
            f"Morgan fingerprint, radius {FINGERPRINT_RADIUS}\n"
            f"{FINGERPRINT_BITS} bits; sample $N={n:,}$",
            transform=ax.transAxes, ha="left", va="top", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                      edgecolor="none", alpha=0.85))
    cbar = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Molecular weight (Da)", fontsize=8)
    cbar.ax.tick_params(labelsize=8)
    _save_png(fig, outpath, dpi)
    print(f"[umap] wrote {outpath}", file=sys.stderr)


def fig_chemical_space_tsne(diversity: dict[str, Any], outpath: str, dpi: int = 300,
                             seed: int = 1,
                             svd_components: int = DEFAULT_TSNE_SVD_COMPONENTS,
                             perplexity: float = DEFAULT_TSNE_PERPLEXITY,
                             max_iter: int = DEFAULT_TSNE_MAX_ITER) -> None:
    try:
        from sklearn.decomposition import TruncatedSVD
        from sklearn.manifold import TSNE
    except ImportError:
        sys.stderr.write("ERROR: t-SNE figure requires scikit-learn. Install with: pip install scikit-learn\n")
        raise

    bits = diversity["bits"].astype(np.float32)
    mw = np.asarray(diversity["mw"], dtype=float)
    n = bits.shape[0]
    n_svd = min(svd_components, bits.shape[1] - 1, n - 1)
    if n_svd < 2:
        raise ValueError("t-SNE figure requires at least 3 valid molecules")
    tsne_perplexity = min(float(perplexity), max(1.0, (n - 1) / 3.0))

    print(
        f"[tsne] reducing {n:,} fingerprints to {n_svd} SVD components",
        file=sys.stderr,
    )
    reduced = TruncatedSVD(n_components=n_svd, random_state=seed).fit_transform(bits)

    import inspect
    tsne_kwargs: dict[str, Any] = {
        "n_components": 2,
        "perplexity": tsne_perplexity,
        "init": "pca",
        "learning_rate": "auto",
        "random_state": seed,
    }
    if "max_iter" in inspect.signature(TSNE).parameters:
        tsne_kwargs["max_iter"] = max_iter
    else:
        tsne_kwargs["n_iter"] = max_iter

    print(
        f"[tsne] fitting t-SNE for {n:,} fingerprints; perplexity={tsne_perplexity:g}",
        file=sys.stderr,
    )
    coords = TSNE(**tsne_kwargs).fit_transform(reduced)

    color = np.clip(mw, 0, np.nanpercentile(mw, 99.5))
    fig, ax = plt.subplots(figsize=(4.8, 4.5))
    fig.subplots_adjust(top=0.82)
    sc = ax.scatter(coords[:, 0], coords[:, 1], c=color, s=2.0, alpha=0.55,
                    cmap="viridis", linewidths=0, rasterized=True)
    ax.set_xlabel("t-SNE 1")
    ax.set_ylabel("t-SNE 2")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.text(0.12, 0.97,
             f"Morgan fingerprint, radius {FINGERPRINT_RADIUS}; {FINGERPRINT_BITS} bits; "
             f"sample $N={n:,}$\n"
             f"{n_svd}-component truncated SVD to t-SNE",
             ha="left", va="top", fontsize=8,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                       edgecolor="none", alpha=0.90))
    cbar = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Molecular weight (Da)", fontsize=8)
    cbar.ax.tick_params(labelsize=8)
    _save_png(fig, outpath, dpi)
    print(f"[tsne] wrote {outpath}", file=sys.stderr)


def fig_tanimoto_distribution(diversity: dict[str, Any], outpath: str, dpi: int = 300,
                              n_pairs: int = DEFAULT_TANIMOTO_PAIRS,
                              seed: int = 1) -> None:
    from rdkit import DataStructs

    fps = diversity["fps"]
    n = len(fps)
    rng = np.random.default_rng(seed)
    i = rng.integers(0, n, size=n_pairs)
    j = rng.integers(0, n - 1, size=n_pairs)
    j = j + (j >= i)
    sims = np.empty(n_pairs, dtype=float)
    for k, (a, b) in enumerate(zip(i, j)):
        sims[k] = DataStructs.TanimotoSimilarity(fps[int(a)], fps[int(b)])

    median = float(np.median(sims))
    p90 = float(np.percentile(sims, 90))
    print(f"[tanimoto] {n_pairs:,} random pairs; median={median:.3f}; p90={p90:.3f}", file=sys.stderr)

    fig, ax = plt.subplots(figsize=(3.8, 2.8))
    ax.hist(sims, bins=np.linspace(0, 1, 51), color="#3b528b",
            edgecolor="white", linewidth=0.25)
    ax.axvline(median, color="#fde725", linestyle="--", linewidth=1.0)
    ax.set_xlabel("Pairwise Tanimoto similarity")
    ax.set_ylabel("Number of molecule pairs")
    ax.set_xlim(0, 0.31)
    _format_count_axis(ax)
    ax.text(0.97, 0.95,
            f"sample molecules: {n:,}\nrandom pairs: {n_pairs:,}\nmedian = {median:.3f}\np90 = {p90:.3f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                      edgecolor="none", alpha=0.85))
    _save_png(fig, outpath, dpi)
    print(f"[tanimoto] wrote {outpath}", file=sys.stderr)


def _full_scaffold_counts(csv_path: str, progress_every: int = 1_000_000) -> dict[str, Any]:
    """Tally Bemis-Murcko scaffolds over *all* valid molecules in the dataset.

    Unlike the fingerprint-based diversity figures, which operate on a random
    sample, the scaffold statistics are computed on the full catalog (every
    SMILES streamed through RDKit) so that the reported scaffold counts and
    top-N coverage describe the dataset as a whole.
    """
    from collections import Counter
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem.Scaffolds import MurckoScaffold
    except ImportError:
        sys.stderr.write("ERROR: scaffold figure requires RDKit in the active Python environment\n")
        raise

    RDLogger.DisableLog("rdApp.*")
    smiles_expr = (
        pl.when(pl.col("svp_canonical_smiles").is_null() |
                (pl.col("svp_canonical_smiles").cast(pl.Utf8) == ""))
          .then(pl.col("pubchem_smiles"))
          .otherwise(pl.col("svp_canonical_smiles"))
          .alias("smiles")
    )
    df = (
        pl.scan_csv(csv_path, infer_schema_length=10_000, low_memory=True)
          .select([smiles_expr])
          .collect(engine="streaming")
    )
    input_rows = df.height

    counter: Counter[str] = Counter()
    n_valid = 0
    skipped = 0
    for idx, smi in enumerate(df.get_column("smiles").to_list()):
        if smi is None or str(smi) == "":
            skipped += 1
            continue
        try:
            mol = Chem.MolFromSmiles(str(smi))
            if mol is None:
                skipped += 1
                continue
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        except Exception:
            skipped += 1
            continue
        if not scaffold:
            scaffold = "acyclic"
        counter[scaffold] += 1
        n_valid += 1
        if progress_every and (idx + 1) % progress_every == 0:
            print(f"[scaffold] processed {idx + 1:,} molecules", file=sys.stderr)

    if skipped:
        print(f"[scaffold] skipped {skipped:,} SMILES that failed RDKit parsing/scaffold generation",
              file=sys.stderr)
    if not counter:
        raise ValueError("no valid RDKit molecules found for scaffold analysis")

    counts = np.asarray(sorted(counter.values(), reverse=True), dtype=np.int64)
    return {
        "counts": counts,
        "input_rows": input_rows,
        "n": n_valid,
        "skipped": skipped,
        "unique": len(counter),
        "acyclic": counter.get("acyclic", 0),
    }


def fig_scaffold_frequency(csv_path: str, outpath: str, dpi: int = 300,
                           progress_every: int = 1_000_000) -> None:
    stats = _full_scaffold_counts(csv_path, progress_every=progress_every)
    counts = stats["counts"]
    input_rows = stats["input_rows"]
    n = stats["n"]
    skipped = stats["skipped"]
    unique = stats["unique"]
    acyclic = stats["acyclic"]
    ranks = np.arange(1, len(counts) + 1)
    top10 = counts[:10].sum() / n if len(counts) >= 10 else counts.sum() / n
    top100 = counts[:100].sum() / n if len(counts) >= 100 else counts.sum() / n
    top1000 = counts[:1000].sum() / n if len(counts) >= 1000 else counts.sum() / n
    print(f"[scaffold] {unique:,} unique scaffolds in {n:,} valid molecules", file=sys.stderr)

    fig, ax = plt.subplots(figsize=(4.0, 3.0))
    ax.plot(ranks, counts, color="#3b528b", linewidth=1.2)
    ax.scatter(ranks[:100], counts[:100], s=8, color="#3b528b", linewidths=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Murcko scaffold rank")
    ax.set_ylabel("Molecules per scaffold")
    ax.text(0.97, 0.95,
            f"gs_td_min_set: {input_rows:,}\n"
            f"skipped SMILES: {skipped:,}\n"
            f"valid molecules: {n:,}\nunique scaffolds: {unique:,}\n"
            f"acyclic: {acyclic:,} ({100*acyclic/n:.1f}%)\n"
            f"top 10 coverage: {100*top10:.1f}%\n"
            f"top 100 coverage: {100*top100:.1f}%\n"
            f"top 1000 coverage: {100*top1000:.1f}%",
            transform=ax.transAxes, ha="right", va="top", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                      edgecolor="none", alpha=0.85))
    _save_png(fig, outpath, dpi)
    print(f"[scaffold] wrote {outpath}", file=sys.stderr)


# ── Main ──────────────────────────────────────────────────────────────────────
ALL_FIGURES = [
    "mw", "natom", "elements", "koopmans", "sf", "tadf", "gap",
    "fundamental_gap", "trajectory", "umap", "tsne", "tanimoto", "scaffold",
]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate all main-text figures for the PubChemQC paper.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--csv", default=DEFAULT_CSV_PATH,
                        help="Path to per-molecule CSV. Relative paths are resolved from data_process.")
    parser.add_argument("--trajectory-csv", default=DEFAULT_TRAJECTORY_CSV_PATH,
                        help="Path to per-molecule CSV containing optimization_trajectory_steps. Relative paths are resolved from data_process.")
    parser.add_argument("--figures", default="all",
                        help=f"Comma-separated subset of {ALL_FIGURES} or 'all'")
    parser.add_argument("--diversity-sample", type=int,
                        default=DEFAULT_DIVERSITY_SAMPLE,
                        help="Molecule sample size for the UMAP and Tanimoto figures "
                             "(the scaffold figure always uses the full dataset)")
    parser.add_argument("--tsne-sample", type=int,
                        default=DEFAULT_TSNE_SAMPLE,
                        help="Molecule sample size for the t-SNE figure")
    parser.add_argument("--tsne-svd-components", type=int,
                        default=DEFAULT_TSNE_SVD_COMPONENTS,
                        help="Number of truncated SVD components before t-SNE")
    parser.add_argument("--tsne-perplexity", type=float,
                        default=DEFAULT_TSNE_PERPLEXITY,
                        help="t-SNE perplexity")
    parser.add_argument("--tsne-max-iter", type=int,
                        default=DEFAULT_TSNE_MAX_ITER,
                        help="Maximum t-SNE iterations")
    parser.add_argument("--diversity-seed", type=int, default=1,
                        help="Deterministic random seed for diversity sampling")
    parser.add_argument("--tanimoto-pairs", type=int,
                        default=DEFAULT_TANIMOTO_PAIRS,
                        help="Random fingerprint-pair count for the Tanimoto distribution")
    parser.add_argument("--outdir", default=DEFAULT_OUTDIR,
                        help="Output directory for PNG files. Relative paths are resolved from data_process.")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Output PNG DPI")
    args = parser.parse_args()
    args.csv = _resolve_data_process_path(args.csv)
    args.trajectory_csv = _resolve_data_process_path(args.trajectory_csv)
    args.outdir = _resolve_data_process_path(args.outdir)

    diversity_aliases = {"diversity"}
    valid_figures = set(ALL_FIGURES) | diversity_aliases
    if args.figures == "all":
        requested = ALL_FIGURES
    else:
        requested = [f.strip() for f in args.figures.split(",") if f.strip()]
        bad = set(requested) - valid_figures
        if bad:
            print(f"ERROR: unknown figure name(s): {sorted(bad)}", file=sys.stderr)
            print(f"valid choices: {sorted(valid_figures)}", file=sys.stderr)
            sys.exit(1)

    _ensure_outdir(args.outdir)
    main_csv_figures = set(ALL_FIGURES) - {"trajectory"}
    needs_main_csv = any(fig in main_csv_figures or fig == "diversity" for fig in requested)
    csv_path = None
    if needs_main_csv:
        csv_path = _materialize_csv_if_needed(args.csv)
        print(f"[main] csv     : {args.csv}", file=sys.stderr)
        if csv_path != args.csv:
            print(f"[main] csv work: {csv_path}", file=sys.stderr)
    print(f"[main] trajectory_csv: {args.trajectory_csv}", file=sys.stderr)
    print(f"[main] outdir  : {args.outdir}", file=sys.stderr)
    print(f"[main] figures : {requested}", file=sys.stderr)

    diversity_cache: dict[str, Any] | None = None
    tsne_cache: dict[str, Any] | None = None

    for fig_name in requested:
        outpath_map = {
            "mw":         os.path.join(args.outdir, "molecular_weight_hist.png"),
            "natom":      os.path.join(args.outdir, "molecular_atom_count.png"),
            "elements":   os.path.join(args.outdir, "elements_count.png"),
            "koopmans":   os.path.join(args.outdir, "IP_vs_minusHOMO.png"),
            "sf":         os.path.join(args.outdir, "S1_vs_2T1.png"),
            "tadf":       os.path.join(args.outdir, "DeltaEST_vs_dipole.png"),
            "gap":        os.path.join(args.outdir, "gap_vs_sbright.png"),
            "fundamental_gap_fosc": os.path.join(args.outdir, "fundamental_gap_vs_sbright_fosc.png"),
            "fundamental_gap_dipole": os.path.join(args.outdir, "fundamental_gap_vs_sbright_dipole.png"),
            "trajectory": os.path.join(args.outdir, "trajectory_count.png"),
            "umap": os.path.join(args.outdir, "chemical_space_umap.png"),
            "tsne": os.path.join(args.outdir, "chemical_space_tsne.png"),
            "tanimoto": os.path.join(args.outdir, "tanimoto_similarity_distribution.png"),
            "scaffold": os.path.join(args.outdir, "murcko_scaffold_frequency.png"),
        }
        outpath = outpath_map.get(fig_name)

        try:
            if fig_name == "mw":
                fig_mw_distribution(csv_path, outpath, dpi=args.dpi)
            elif fig_name == "natom":
                fig_natom_distribution(csv_path, outpath, dpi=args.dpi)
            elif fig_name == "elements":
                fig_element_counts(csv_path, outpath, dpi=args.dpi)
            elif fig_name == "koopmans":
                fig_koopmans(csv_path or args.csv, outpath, dpi=args.dpi)
            elif fig_name == "sf":
                fig_sf(csv_path, outpath, dpi=args.dpi)
            elif fig_name == "tadf":
                fig_tadf(csv_path, outpath, dpi=args.dpi)
            elif fig_name == "gap":
                fig_gap_vs_sbright(csv_path or args.csv, outpath, dpi=args.dpi)
            elif fig_name == "fundamental_gap":
                fig_fundamental_gap_vs_sbright(
                    csv_path or args.csv,
                    {"fosc": outpath_map["fundamental_gap_fosc"],
                     "dipole": outpath_map["fundamental_gap_dipole"]},
                    dpi=args.dpi,
                )
            elif fig_name == "trajectory":
                if not os.path.isfile(args.trajectory_csv):
                    print(f"[trajectory] skipped: {args.trajectory_csv} not found",
                          file=sys.stderr)
                    continue
                fig_trajectory(args.trajectory_csv, outpath, dpi=args.dpi)
            elif fig_name in {"diversity", "umap", "tsne", "tanimoto", "scaffold"}:
                if fig_name in {"diversity", "umap", "tanimoto"}:
                    if diversity_cache is None:
                        diversity_cache = _prepare_diversity_data(
                            csv_path or args.csv, args.diversity_sample, args.diversity_seed
                        )
                    if fig_name in {"diversity", "umap"}:
                        fig_chemical_space_umap(
                            diversity_cache, outpath_map["umap"], dpi=args.dpi,
                            seed=args.diversity_seed,
                        )
                    if fig_name in {"diversity", "tanimoto"}:
                        fig_tanimoto_distribution(
                            diversity_cache, outpath_map["tanimoto"], dpi=args.dpi,
                            n_pairs=args.tanimoto_pairs, seed=args.diversity_seed,
                        )
                if fig_name in {"diversity", "scaffold"}:
                    fig_scaffold_frequency(
                        csv_path, outpath_map["scaffold"], dpi=args.dpi
                    )
                if fig_name in {"diversity", "tsne"}:
                    if tsne_cache is None:
                        if diversity_cache is not None and args.tsne_sample == args.diversity_sample:
                            tsne_cache = diversity_cache
                        else:
                            tsne_cache = _prepare_diversity_data(
                                csv_path, args.tsne_sample, args.diversity_seed
                            )
                    fig_chemical_space_tsne(
                        tsne_cache, outpath_map["tsne"], dpi=args.dpi,
                        seed=args.diversity_seed,
                        svd_components=args.tsne_svd_components,
                        perplexity=args.tsne_perplexity,
                        max_iter=args.tsne_max_iter,
                    )
        except Exception as exc:
            print(f"[{fig_name}] FAILED: {exc}", file=sys.stderr)
            import traceback
            traceback.print_exc(file=sys.stderr)


if __name__ == "__main__":
    main()
