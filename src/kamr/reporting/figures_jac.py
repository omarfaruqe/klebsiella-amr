"""Journal-spec figures for the JAC submission.

Separate from reporting/figures.py, which produces the README and Microbial Genomics figures and
is deliberately left untouched: those carry a bold headline and a footnote baked into the image,
which is right for a README but wrong for a journal, where the manuscript supplies the caption
and the image would otherwise be titled twice.

Differences from the README figures:
  - sized to JAC's column widths (88 mm single, 180 mm double) rather than arbitrary inches;
  - Times lettering, falling back through metric-compatible clones when Times New Roman is
    absent, as it is in the project environment;
  - no in-image title and no in-image footnote;
  - pure white background and light theme only, for print;
  - emitted as both PDF (vector, for the submission) and PNG at 600 dpi (for the .docx build).

Figure 1 (colistin_mgrb): colistin sensitivity and specificity with 95% Wilson intervals for each
rule, with and without the targeted mgrB check.
Figure 2 (colistin_transfer): sensitivity of the unfitted mgrB disruption rule per held-out study.

Outputs: docs/jac/figures/<name>.pdf and <name>.png
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from kamr.reporting.figures import colistin_table, transfer_table  # noqa: E402

MM = 1 / 25.4
SINGLE = 88 * MM
DOUBLE = 180 * MM

# Times New Roman first for environments that have it; the rest are metric-compatible clones
# (Liberation Serif matches Times New Roman, Nimbus Roman and TeX Gyre Termes match Times), so
# the lettering is indistinguishable from Times at print size whichever one resolves.
SERIF = ["Times New Roman", "Liberation Serif", "Nimbus Roman", "TeX Gyre Termes", "DejaVu Serif"]

INK = "#000000"
INK2 = "#333333"
MUTED = "#666666"
GRID = "#d9d9d9"
AXIS = "#000000"
ACCENT = "#1f5fa8"

BASE = 8.0  # body lettering, points at final size
SMALL = 7.0  # value annotations


def gene(label: str) -> str:
    """Italicise gene names in an axis label, as the journal requires in figures as in text.

    Rendered through mathtext, which main() points at the same serif face as the rest of the
    lettering, so the italic matches rather than falling back to a different font.
    """
    for name in ("mgrB", "mcr", "pmrAB", "phoPQ"):
        label = label.replace(name, rf"$\mathit{{{name}}}$")
    return label


def style(ax) -> None:
    ax.set_facecolor("white")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.tick_params(colors=INK2, labelsize=SMALL, length=2, width=0.6)
    ax.set_axisbelow(True)


def colistin_figure(table, out_stem: Path) -> None:
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(DOUBLE, 2.5),
        sharey=True,
        gridspec_kw={"width_ratios": [3, 2]},
        layout="constrained",
    )
    fig.patch.set_facecolor("white")
    ys = list(range(len(table)))[::-1]
    panels = [
        ("sensitivity", "sens_lo", "sens_hi", "Sensitivity", (0, 1.08)),
        ("specificity", "spec_lo", "spec_hi", "Specificity (axis from 85%)", (0.85, 1.025)),
    ]
    for ax, (metric, lo, hi, title, xlim) in zip(axes, panels, strict=True):
        style(ax)
        ax.grid(axis="x", color=GRID, linewidth=0.5)
        for y, (_, row) in zip(ys, table.iterrows(), strict=True):
            ax.plot([row[lo], row[hi]], [y, y], color=ACCENT, linewidth=1.3, solid_capstyle="round")
            ax.plot(
                row[metric],
                y,
                "o",
                color=ACCENT,
                markersize=4.5,
                markeredgecolor="white",
                markeredgewidth=0.8,
            )
            ax.annotate(
                f"{row[metric]:.1%}",
                (row[hi], y),
                xytext=(4, 0),
                textcoords="offset points",
                va="center",
                fontsize=SMALL,
                color=INK2,
            )
        ax.set_title(title, color=INK, fontsize=BASE, loc="left", pad=5)
        ax.set_xlim(*xlim)
        lo_tick = 0.0 if xlim[0] == 0 else xlim[0]
        step = 0.2 if xlim[0] == 0 else 0.05
        ax.set_xticks(
            [round(lo_tick + i * step, 2) for i in range(int(round((1 - lo_tick) / step)) + 1)]
        )
        ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    axes[0].set_yticks(ys, [gene(r) for r in table["rule"].tolist()])
    axes[0].tick_params(axis="y", colors=INK, labelsize=BASE)
    save(fig, out_stem)


def transfer_figure(studies, pooled: float, out_stem: Path) -> None:
    fig, ax = plt.subplots(figsize=(DOUBLE, 2.4), layout="constrained")
    fig.patch.set_facecolor("white")
    style(ax)
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    d = studies.sort_values("sens")
    ys = range(len(d))
    ax.axvline(pooled, color=MUTED, linewidth=0.9, linestyle=(0, (4, 3)), zorder=1)
    ax.annotate(
        f"pooled {pooled:.1%}",
        (pooled, len(d) - 0.35),
        xytext=(4, 0),
        textcoords="offset points",
        fontsize=SMALL,
        color=MUTED,
    )
    for y, r in zip(ys, d.itertuples(), strict=True):
        ax.plot([0, r.sens], [y, y], color=GRID, linewidth=1.0, zorder=1)
        ax.plot(
            r.sens,
            y,
            "o",
            color=ACCENT,
            markersize=5,
            markeredgecolor="white",
            markeredgewidth=0.8,
            zorder=3,
        )
        ax.annotate(
            f"{r.sens:.1%}",
            (r.sens, y),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            fontsize=SMALL,
            color=INK2,
        )
    ax.set_yticks(list(ys), [f"{r.study} (n = {r.n_R} R)" for r in d.itertuples()])
    ax.tick_params(axis="y", colors=INK, labelsize=BASE)
    ax.set_xlabel(
        gene("Sensitivity of mgrB disruption alone"), color=INK, fontsize=BASE, labelpad=4
    )
    ax.set_xlim(0, 0.88)
    ax.set_ylim(-0.6, len(d) - 0.1)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    save(fig, out_stem)


def save(fig, out_stem: Path) -> None:
    # No bbox_inches="tight": it crops to the drawn content and so changes the output width away
    # from the column width the figure was sized to. The layout engine fits the content inside
    # the fixed canvas instead, keeping the width exactly 88 mm or 180 mm as the journal asks.
    for suffix, dpi in ((".pdf", None), (".png", 600)):
        kw = {"dpi": dpi} if dpi else {}
        fig.savefig(out_stem.with_suffix(suffix), facecolor="white", **kw)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colistin", type=Path, default=Path("reports/review/colistin_mgrb.md"))
    parser.add_argument(
        "--robustness", type=Path, default=Path("reports/review/mgrb_robustness.md")
    )
    parser.add_argument("--out", type=Path, default=Path("docs/jac/figures"))
    args = parser.parse_args()

    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = SERIF
    # Point mathtext at whichever serif actually resolved, so italicised gene names are set in
    # the same face as the surrounding lettering instead of matplotlib's default.
    resolved = matplotlib.font_manager.FontProperties(family="serif").get_name()
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = resolved
    plt.rcParams["mathtext.it"] = f"{resolved}:italic"
    plt.rcParams["mathtext.bf"] = f"{resolved}:bold"
    plt.rcParams["mathtext.cal"] = resolved  # unused, but silences a cursive-fallback warning
    plt.rcParams["pdf.fonttype"] = 42  # embed as TrueType, not Type 3, which journals reject
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["axes.linewidth"] = 0.6

    args.out.mkdir(parents=True, exist_ok=True)
    colistin_figure(colistin_table(args.colistin), args.out / "figure1_colistin_mgrb")
    studies, pooled = transfer_table(args.robustness)
    transfer_figure(studies, pooled, args.out / "figure2_colistin_transfer")
    print(f"wrote 2 figures (PDF + PNG) to {args.out}/ using {resolved}")


if __name__ == "__main__":
    main()
