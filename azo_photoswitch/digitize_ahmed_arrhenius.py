"""Read the Arrhenius points of Ahmed et al. 2017 ESI (Figs. S22, S24, S26, S30, S35) and refit them.

Usage:  python -I digitize_ahmed_arrhenius.py /path/to/c7cc07308a1_suppl.pdf
(The PDF is not committed; pass the path of the copy you have.)

Figs. S22, S24, S26 and S35 are vector graphics: the axis ticks and the marker strokes are read from the PDF
drawing commands, so the coordinates carry no pixel error. Fig. S30 (compound 5) is an embedded raster image
(MATLAB style): blue marker pixels are located and calibrated against the axes box, so its points carry
about +-1 px of reading error (reported in the output).

Output: data/primary/ahmed2017_arrhenius_points.csv  (one row per point)
        results/ahmed_arrhenius_refit.csv            (one row per compound)
"""
import csv
import sys
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy import ndimage, stats

ROOT = Path(__file__).resolve().parent
R_GAS = 8.314462618  # J mol-1 K-1
KB_OVER_H = 2.083661912e10  # s-1 K-1
T25 = 298.15

# axis labels as printed in each figure (read from the rendered pages): first tick value and step
FIGS = {
    "1": dict(page=37, fig="S22", kind="vector", x0=2.8, dx=0.1, nx=8, y0=-13.0, dy=1.0, ny=9),
    "2": dict(page=38, fig="S24", kind="vector", x0=2.8, dx=0.1, nx=8, y0=-13.0, dy=1.0, ny=8),
    "3": dict(page=39, fig="S26", kind="vector", x0=2.8, dx=0.2, nx=5, y0=-15.0, dy=1.0, ny=8),
    "9": dict(page=44, fig="S35", kind="vector", x0=2.8, dx=0.1, nx=8, y0=-14.0, dy=1.0, ny=9),
    "5": dict(page=41, fig="S30", kind="raster", xlim=(2.8, 3.5), ylim=(-12.0, -4.0), legend_x_min=3.2,
              legend_y_min=-5.0, image_index=1),
}
GRAY = 0.30
BLUE = (0.0, 0.0, 1.0)
BLACK = (0.0, 0.0, 0.0)


def _close(a, b, tol=0.02):
    return a is not None and len(a) == len(b) and all(abs(x - y) < tol for x, y in zip(a, b))


def vector_points(page, cfg):
    """Axis ticks (gray filled rects) calibrate the plot; blue X strokes are the data, black X the plotted
    extrapolation. Legend markers are excluded by the legend box."""
    dr = page.get_drawings()
    gray = [d for d in dr if d.get("fill") and all(abs(c - GRAY) < 0.01 for c in d["fill"]) and d["items"][0][0] == "re"]
    horiz = [d["rect"] for d in gray if d["rect"].width > 100 and d["rect"].height < 1.5]
    vert = [d["rect"] for d in gray if d["rect"].height > 100 and d["rect"].width < 1.5]
    bottom = max(r.y1 for r in horiz)
    left = min(r.x0 for r in vert)
    xt = sorted({round((d["rect"].x0 + d["rect"].x1) / 2, 2) for d in gray
                 if d["rect"].width < 1.5 and 3 < d["rect"].height < 7 and d["rect"].y0 >= bottom - 1})
    yt = sorted({round((d["rect"].y0 + d["rect"].y1) / 2, 2) for d in gray
                 if d["rect"].height < 1.5 and 3 < d["rect"].width < 7 and d["rect"].x1 <= left + 1}, reverse=True)
    assert len(xt) == cfg["nx"] and len(yt) == cfg["ny"], (cfg["fig"], len(xt), len(yt))
    xv = [cfg["x0"] + i * cfg["dx"] for i in range(cfg["nx"])]
    yv = [cfg["y0"] + i * cfg["dy"] for i in range(cfg["ny"])]
    fx, fy = np.polyfit(xt, xv, 1), np.polyfit(yt, yv, 1)
    resid_tick = max(np.abs(np.polyval(fx, xt) - xv).max() / cfg["dx"], np.abs(np.polyval(fy, yt) - yv).max())
    legend = next(d["rect"] for d in dr if d.get("color") and abs(d["color"][0] - 0.149) < 0.01 and d["items"][0][0] == "re")

    def centre(r):
        return (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2

    def inside(r):
        cx, cy = centre(r)
        return legend.x0 <= cx <= legend.x1 and legend.y0 <= cy <= legend.y1

    blue = [d["rect"] for d in dr if _close(d.get("color"), BLUE) and len(d["items"]) == 2 and not inside(d["rect"])]
    black = [d["rect"] for d in dr if _close(d.get("color"), BLACK) and len(d["items"]) == 2 and not inside(d["rect"])
             and d["rect"].width > 3 and d["rect"].height > 3]
    pts = [(np.polyval(fx, centre(r)[0]), np.polyval(fy, centre(r)[1])) for r in blue]
    ext = [(np.polyval(fx, centre(r)[0]), np.polyval(fy, centre(r)[1])) for r in black]
    return sorted(pts), ext, dict(reading="vector", tick_fit_max_resid=resid_tick, reading_sd_x=0.0, reading_sd_y=0.0)


def raster_points(doc, page, cfg):
    import pymupdf
    img = page.get_images(full=True)[cfg["image_index"]]
    pix = pymupdf.Pixmap(doc, img[0])
    if pix.alpha or pix.n > 3:
        pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
    a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n).astype(int)
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    line = (abs(r - g) < 15) & (abs(g - b) < 15) & (r < 200)  # anti-aliased dark-gray axes box
    cols, rows = line.sum(axis=0), line.sum(axis=1)
    vcols = np.where(cols > 0.6 * cols.max())[0]
    hrows = np.where(rows > 0.6 * rows.max())[0]

    def edge(idx, lo):
        ref = idx.min() if lo else idx.max()
        return idx[abs(idx - ref) <= 2].mean()  # centre of a 1-2 px wide line

    xl, xr, yt_, yb = edge(vcols, True), edge(vcols, False), edge(hrows, True), edge(hrows, False)
    (x_lo, x_hi), (y_lo, y_hi) = cfg["xlim"], cfg["ylim"]

    def to_data(px, py):
        return x_lo + (px - xl) / (xr - xl) * (x_hi - x_lo), y_hi - (py - yt_) / (yb - yt_) * (y_hi - y_lo)

    blue = (b > 150) & (b - np.maximum(r, g) > 80)
    # the red fit line cuts each X marker in two: join the halves before labelling, take centroids on the raw mask
    lab, n = ndimage.label(ndimage.binary_dilation(blue, iterations=4))
    pts = []
    for i in range(1, n + 1):
        ys, xs = np.where((lab == i) & blue)
        if len(xs) < 10:
            continue
        x, y = to_data(xs.mean(), ys.mean())
        if x > cfg["legend_x_min"] and y > cfg["legend_y_min"]:
            continue
        pts.append((x, y))
    sd_x = (x_hi - x_lo) / (xr - xl)  # one pixel in data units
    sd_y = (y_hi - y_lo) / (yb - yt_)
    return sorted(pts), [], dict(reading="raster", tick_fit_max_resid=np.nan, reading_sd_x=sd_x, reading_sd_y=sd_y)


def refit(pts):
    x = np.array([p[0] for p in pts]) * 1e-3  # 1/T in K-1
    y = np.array([p[1] for p in pts])
    n = len(x)
    fit = stats.linregress(x, y)
    resid = y - (fit.intercept + fit.slope * x)
    s = sqrt((resid ** 2).sum() / (n - 2)) if n > 2 else np.nan
    x0 = 1 / T25
    sxx = ((x - x.mean()) ** 2).sum()
    se_mean = s * sqrt(1 / n + (x0 - x.mean()) ** 2 / sxx)
    lnk25 = fit.intercept + fit.slope * x0
    tau_h = exp(-lnk25) / 3600
    half_range_1se = (exp(-(lnk25 - se_mean)) - exp(-(lnk25 + se_mean))) / 2 / 3600
    Ea = -fit.slope * R_GAS / 1000
    # Eyring at the mean temperature of the data (single-temperature-independent estimate)
    dH = Ea - R_GAS * (1 / x.mean()) / 1000
    dS = R_GAS * (fit.intercept - log(KB_OVER_H * (1 / x.mean())) - 1)
    return dict(n_points=n, T_points_C=";".join(f"{1 / xi - 273.15:.1f}" for xi in x), Ea_kJ_mol=Ea,
                se_Ea_kJ_mol=fit.stderr * R_GAS / 1000, lnA=fit.intercept, resid_sd_lnk=s,
                lnk_25C=lnk25, tau_25C_h=tau_h, se_lnk_25C_mean_line=se_mean, tau_half_range_1se_h=half_range_1se,
                extrapolation_over_data_span=(x0 - x.max()) / (x.max() - x.min()),
                dH_act_kJ_mol=dH, dS_act_J_mol_K=dS, dG_act_25C_kJ_mol=R_GAS * T25 * (log(KB_OVER_H * T25) - lnk25) / 1000)


def fixed_ea_extrapolation(pts, Ea_kJ_mol):
    """tau(25 °C) in h when the slope is fixed at Ea and only the level is fitted (through the data centroid)."""
    x = np.array([p[0] for p in pts]) * 1e-3
    y = np.array([p[1] for p in pts])
    lnk25 = y.mean() - Ea_kJ_mol * 1000 / R_GAS * (1 / T25 - x.mean())
    return exp(-lnk25) / 3600


VECTOR_50_70 = ("1", "2", "9")  # compounds read exactly and measured over 50-70 °C


def main(pdf):
    import pymupdf  # only needed for reading the PDF

    doc = pymupdf.open(pdf)
    esi = {r["ahmed_compound"]: r for r in csv.DictReader(open(ROOT / "data/primary/ahmed2017_esi.csv", encoding="utf-8"))}
    point_rows, fit_rows = [], []
    for cpd, cfg in FIGS.items():
        page = doc[cfg["page"] - 1]
        pts, ext, meta = vector_points(page, cfg) if cfg["kind"] == "vector" else raster_points(doc, page, cfg)
        assert len(pts) == 3, (cpd, pts)
        for x, y in pts:
            point_rows.append(dict(ahmed_compound=cpd, figure=cfg["fig"], inv_T_1e3_per_K=round(x, 5),
                                   T_C=round(1e3 / x - 273.15, 2), ln_k_per_s=round(y, 4), reading=meta["reading"],
                                   reading_sd_inv_T_1e3=meta["reading_sd_x"], reading_sd_ln_k=meta["reading_sd_y"]))
        f = refit(pts)
        e = esi[cpd]
        tau_esi_h = float(e["tau_esi_value"]) * {"h": 1, "min": 1 / 60, "s": 1 / 3600}[e["tau_esi_unit"]]
        pm_esi_h = float(e["tau_esi_pm"]) * {"h": 1, "min": 1 / 60, "s": 1 / 3600}[e["tau_esi_unit"]]
        rec = dict(ahmed_compound=cpd, kuntze_label=e["kuntze_label"], figure=cfg["fig"], reading=meta["reading"],
                   tick_fit_max_resid=meta["tick_fit_max_resid"], **f, tau_esi_h=tau_esi_h, pm_esi_h=pm_esi_h,
                   tau_ratio_refit_over_esi=f["tau_25C_h"] / tau_esi_h,
                   pm_ratio_1se_over_esi=f["tau_half_range_1se_h"] / pm_esi_h)
        if ext:
            rec["plotted_extrapolation_ln_k"] = ext[0][1]
            rec["plotted_extrapolation_inv_T_1e3"] = ext[0][0]
        fit_rows.append(rec)
    pts_by = {c: [(r["inv_T_1e3_per_K"], r["ln_k_per_s"]) for r in point_rows if r["ahmed_compound"] == c] for c in FIGS}
    ea_ref = [r["Ea_kJ_mol"] for r in fit_rows if r["ahmed_compound"] in VECTOR_50_70]
    ea_mean, ea_sd = float(np.mean(ea_ref)), float(np.std(ea_ref, ddof=1))
    for r in fit_rows:
        p = pts_by[r["ahmed_compound"]]
        r["Ea_reference_kJ_mol"] = ea_mean
        r["tau_25C_h_at_reference_Ea"] = fixed_ea_extrapolation(p, ea_mean)
        r["tau_25C_h_at_reference_Ea_minus_2sd"] = fixed_ea_extrapolation(p, ea_mean - 2 * ea_sd)
        r["tau_25C_h_at_reference_Ea_plus_2sd"] = fixed_ea_extrapolation(p, ea_mean + 2 * ea_sd)
    _write(ROOT / "data/primary/ahmed2017_arrhenius_points.csv", point_rows)
    _write(ROOT / "results/ahmed_arrhenius_refit.csv", fit_rows)
    return point_rows, fit_rows


def _write(path, rows):
    fields = []
    for r in rows:
        fields += [k for k in r if k not in fields]
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    pts, fits = main(sys.argv[1])
    for r in pts:
        print(r)
    for r in fits:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
