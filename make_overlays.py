"""Draw Table S5 on the published Figure 2 (overlays/figure_2_overlay.png).

Figure 2 of the article is a raster image in the article PDF (page 13). Panels A-C plot, for each
of the ten residues, the water value (blue circle) and the ChCl:EG value (brown square) of one
Table S5 descriptor; panel D is a heat map of z scores of the ChCl:EG-minus-water changes.

  - Panels A-C: a red ring at each Table S5 value (all 60 are reproduced by replay.py), placed
    with the panel's own tick marks. The centre of each published marker is also measured from
    the image (pixels of the marker colour in the residue's row) and converted back to axis
    units with the same tick marks; the differences go to figure_comparison.csv.
  - Panel D: below each printed label, in red, the z score recomputed from Table S5
    ((change - mean) / SD over the ten residues, SD with denominator n, as checks.py shows).

Needs PyMuPDF, NumPy and matplotlib. The article PDF is not redistributed: put it in
sources/10.3390--microorganisms14112452.pdf (PMC Open Access, PMC13806112).
Pixel coordinates below are positions in the embedded figure image (3620 x 2465 pixels).
"""
import csv
import sys
from pathlib import Path

import fitz
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3390--microorganisms14112452.pdf"
OUT = HERE / "overlays"
PAGE = 13

# x calibration: pixel x of the two outermost labelled ticks of each panel (the vertical grid
# lines drawn at the tick values), as (pixel, value).
PANELS = {
    "A": dict(cols=("BetaT_Water", "BetaT_DES"), x=((362.5, 4.0), (1677.5, 18.0)),
              rows=(176.5, 1007.5), xlim=(250, 1760), units="Mbar^-1"),
    "B": dict(cols=("SASA_Water", "SASA_DES"), x=((2057.5, 30.0), (3381.5, 100.0)),
              rows=(176.5, 1007.5), xlim=(1960, 3520), units="A^2"),
    "C": dict(cols=("RDF_Peak_Water", "RDF_Peak_DES"), x=((415.5, 1.0), (1658.5, 3.5)),
              rows=(1419.5, 2249.5), xlim=(250, 1760), units="(dimensionless)"),
}
# Residue rows: y pixel of the first (141) and last (415) residue, read from the grey line that
# joins each pair of markers; the ten rows are equally spaced.
# Panel D: x pixel of the centre of each heat-map column, rows as panel C.
D_COLS = {"dBetaT": 2228.5, "dSASA": 2697.5, "dRDF": 3167.5}
D_ROWS = (1419.5, 2249.5)
DRAW_TICK_CHECK = "--ticks" in sys.argv    # short marks at every labelled tick (calibration check)
TICKS = {"A": [4, 6, 8, 10, 12, 14, 16, 18], "B": [30, 40, 50, 60, 70, 80, 90, 100],
         "C": [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]}
ROW_BAND = 22       # pixels above and below a row centre searched for marker colour


def figure_image():
    doc = fitz.open(PDF)
    page = doc[PAGE - 1]
    xref = max(page.get_images(), key=lambda im: im[2] * im[3])[0]
    pix = fitz.Pixmap(doc, xref)
    if pix.n - pix.alpha != 3:
        pix = fitz.Pixmap(fitz.csRGB, pix)
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]


def to_px(v, cal):
    (p0, v0), (p1, v1) = cal
    return p0 + (v - v0) * (p1 - p0) / (v1 - v0)


def to_val(p, cal):
    (p0, v0), (p1, v1) = cal
    return v0 + (p - p0) * (v1 - v0) / (p1 - p0)


def row_y(rows, i):
    return rows[0] + i * (rows[1] - rows[0]) / 9


def marker_centre(img, y, x0, x1, kind):
    """Mean x of the marker-coloured pixels in a row band (blue circle or brown square)."""
    band = img[int(y - ROW_BAND):int(y + ROW_BAND) + 1, x0:x1].astype(int)
    r, g, b = band[..., 0], band[..., 1], band[..., 2]
    if kind == "water":
        mask = (b - r > 50) & (b > 150)
    else:
        mask = (r - b > 60) & (r > 150)
    ys, xs = np.nonzero(mask)
    return (xs.mean() + x0, len(xs)) if len(xs) else (np.nan, 0)


def main():
    rows = list(csv.DictReader(open(HERE / "table_s5.csv", encoding="utf-8")))
    cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    labels = list(csv.DictReader(open(HERE / "figure_2d_labels.csv", encoding="utf-8")))
    img = figure_image()
    h, w, _ = img.shape

    # reproduced = published text equals the generated value as printed (replay.py's test)
    def reproduced(i, col):
        g = float(cmp_rows[i][f"{col}_generated"])
        d = len(str(int(abs(g))))
        return f"{g:.{10 - d}f}".rstrip("0") == cmp_rows[i][f"{col}_published"]

    fig, axes = plt.subplots(1, 2, figsize=(2 * w / 300 * 1.01, h / 300 / 0.84), dpi=150)
    for ax in axes:
        ax.imshow(img, interpolation="lanczos")
        ax.set_xlim(0, w)
        ax.set_ylim(h, 0)
        ax.axis("off")
    axes[0].set_title("Figure 2 as published", fontsize=12)
    ax = axes[1]

    comp, n_rep, n_all = [], 0, 0
    for name, p in PANELS.items():
        found, within, worst = 0, 0, 0.0
        px_per_unit = abs((p["x"][1][0] - p["x"][0][0]) / (p["x"][1][1] - p["x"][0][1]))
        tol = 3.0 / px_per_unit                       # 3 pixels in axis units
        for i, r in enumerate(rows):
            y = row_y(p["rows"], i)
            for col, kind in zip(p["cols"], ("water", "des")):
                v = float(r[col])
                rep = reproduced(i, col)
                n_all += 1
                n_rep += rep
                ax.scatter([to_px(v, p["x"])], [y], s=70, facecolors="none",
                           edgecolors="red" if rep else "blue", linewidths=0.9, zorder=5)
                cx, npx = marker_centre(img, y, p["xlim"][0], p["xlim"][1], kind)
                if npx:
                    found += 1
                    diff = to_val(cx, p["x"]) - v
                    worst = max(worst, abs(diff))
                    within += abs(diff) <= tol
        comp.append(dict(panel=f"2{name}", table_values=20, markers_found=found, within_tolerance=within,
                         tolerance=f"{tol:.3g}", max_abs_diff=f"{worst:.3g}", units=p["units"]))
        if DRAW_TICK_CHECK:
            for t in TICKS[name]:
                xp = to_px(t, p["x"])
                y_axis = p["rows"][1] + 70
                ax.plot([xp, xp], [y_axis - 25, y_axis + 25], color="lime", lw=1)

    d_ok = 0
    deltas = {}
    for key, a, b in (("dBetaT", "BetaT_DES", "BetaT_Water"), ("dSASA", "SASA_DES", "SASA_Water"),
                      ("dRDF", "RDF_Peak_DES", "RDF_Peak_Water")):
        d = np.array([float(r[a]) - float(r[b]) for r in rows])
        deltas[key] = (d - d.mean()) / d.std(ddof=0)
    for i, lab in enumerate(labels):
        y = row_y(D_ROWS, i)
        for key, xc in D_COLS.items():
            z = deltas[key][i]
            d_ok += round(z, 1) == float(lab[f"{key}_label"])
            ax.text(xc + 160, y + 28, f"{z:+.2f}", color="red", fontsize=5.5, ha="center", va="center",
                    zorder=6, bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.8))
    comp.append(dict(panel="2D", table_values=30, markers_found=30, within_tolerance=d_ok, tolerance="0.05",
                     max_abs_diff="", units="z (printed label vs recomputed, 1 decimal)"))

    ax.scatter([], [], s=70, facecolors="none", edgecolors="red", label="Table S5 value reproduced by "
               "R set.seed(888); rnorm()")
    ax.plot([], [], " ", label="D: red number = z score recomputed from Table S5")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, -0.075), fontsize=10, frameon=False, ncol=2)
    ab = sum(int(c["within_tolerance"]) for c in comp[:3])
    ax.set_title(f"Fig. 2A-C: {ab} of {n_all} Table S5 values on a plotted marker (within 3 px); "
                 f"{n_rep} of {n_all} reproduced by R set.seed(888); rnorm()\n"
                 f"Fig. 2D: {d_ok} of 30 labels equal the z score recomputed from Table S5",
                 fontsize=12)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.9, bottom=0.06, wspace=0.01)
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "figure_2_overlay.png", dpi=190)
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, list(comp[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(comp)
    for c in comp:
        print(c)


if __name__ == "__main__":
    main()
