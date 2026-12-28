#!/usr/bin/env python3
"""Map frames, movie, line-temperature and tower-temperature plots of one demo run.

    fire_lines_plot.py <case> <run_dir> <basemap.tif> <out_dir> --domain <case_domain.json> [--title T]
                       [--every N] [--crop x0,x1,y0,y1] [--trange lo,hi] [--attribution TEXT]

<case> is a short label used in file names. --crop is a zoom window in km; --trange the conductor colour range
in deg F (fit it to the run). <case_domain.json> is the Real_Terrain domain file (UTM zone, SW corner, size).
--attribution is the credit of the basemap; without it the tool prints the GeoTIFF's attribution tag, or that
the source is not stated.

Reads plt_fire_*, fire_stats.csv (for the end of the run), ignitions_spinup.csv, conductors/conductor_temperature.dat,
conductors/tower_temperature.dat, conductors/tower_*_member_temperature.dat and lines_meta.json in run_dir, and stops
when they do not fit together (fire_lines_run.py). Writes into out_dir:
  <case>_map_final.png   burned area by arrival time over imagery, the lines coloured by their peak temperature
  <case>_map.mp4         the same through the run, the lines coloured by their current temperature
  <case>_line_T.png      hottest span of each line and hottest tower member against time, with the lines' damage
                         limits (wire_limit_C, steel_limit_C in lines_meta.json; fire_lines_limits.py)
  <case>_spans.csv       per span: case, line, span, length_m, peak_T_C, peak_fire_flux_W_m2, closest_burn_m,
                         fire_dx_m (the fire cell size)
  <case>_towers.csv      per tower: case, line, tower, x, y, peak_steel_T_C, closest_burn_m, peak_fire_flux_W_m2
                         (on the tower's most exposed member)
                         Peaks are the largest logged values; the logs have a row every conductors.diagnostics_int steps.
"""
import argparse, glob, json, os, shutil, subprocess, sys
import numpy as np
import yt
yt.set_log_level(50)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import reproject, Resampling
from pyproj import Transformer
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))     # also under python -I
import fire_lines_limits, fire_lines_run

ap = argparse.ArgumentParser()
ap.add_argument("case"); ap.add_argument("run"); ap.add_argument("basemap"); ap.add_argument("out")
ap.add_argument("--domain", required=True, help="Real_Terrain <case>_domain.json")
ap.add_argument("--title", default="", help="figure title (default: the case label)")
ap.add_argument("--every", type=int, default=4, help="use every N-th plt_fire for the movie (N >= 1)")
ap.add_argument("--crop", default="")
ap.add_argument("--trange", default="32,300", help="conductor colour range lo,hi in deg F (fit it to the run)")
ap.add_argument("--attribution", default="", help="credit of the basemap imagery")
a = ap.parse_args()
if a.every < 1:
    ap.error("--every must be at least 1")
try:
    TLO_F, TMAX_F = (float(v) for v in a.trange.split(","))
except ValueError:
    ap.error("--trange must be two numbers lo,hi in deg F")
if not TLO_F < TMAX_F:
    ap.error("--trange must have lo < hi")
try:
    crop = [float(c) for c in a.crop.split(",")] if a.crop else None
except ValueError:
    ap.error("--crop must be four numbers x0,x1,y0,y1 in km")
if crop and not (len(crop) == 4 and crop[0] < crop[1] and crop[2] < crop[3]):
    ap.error("--crop must be four numbers x0,x1,y0,y1 in km with x0 < x1 and y0 < y1")
os.makedirs(a.out, exist_ok=True)
TITLE = a.title or a.case
for what, fn in (("basemap", a.basemap), ("domain file", a.domain)):
    if not os.path.isfile(fn):
        sys.exit(f"{fn}: no such {what}")
DOM = json.load(open(a.domain))
L = float(DOM["domain_m"])
try:
    meta, LIMITS = fire_lines_limits.load(os.path.join(a.run, "lines_meta.json"))
    IGNITIONS = fire_lines_run.ignitions(a.run)
    ct = fire_lines_run.conductor_log(a.run, meta)
    towers = fire_lines_run.tower_logs(a.run, meta)
    files = fire_lines_run.fire_plotfiles(a.run)
    T_IGN = fire_lines_run.after_ignition(a.run, fire_lines_run.plotfile_time(files[-1]))
except ValueError as e:
    sys.exit(str(e))

# ---------------------------------------------------------------- basemap on the model square
zone = DOM["utm_zone"]; utm = f"EPSG:{(32600 if zone.upper().endswith('N') else 32700) + int(zone[:-1])}"
x0, y0 = Transformer.from_crs("EPSG:4326", utm, always_xy=True).transform(*DOM["sw_corner_lonlat"])
res = 10.0; nb = int(round(L / res)); rgb = np.zeros((3, nb, nb), np.uint8)
try:
    src = rasterio.open(a.basemap)
except rasterio.errors.RasterioIOError as e:
    sys.exit(f"{a.basemap}: not a GeoTIFF ({e})")
with src:
    if src.count < 3 or src.crs is None:
        sys.exit(f"{a.basemap}: needs three bands (RGB) and a coordinate system")
    credit = a.attribution or src.tags().get("attribution") or "Imagery: source not stated"
    for b in range(3):
        reproject(source=src.read(b + 1), destination=rgb[b], src_transform=src.transform, src_crs=src.crs,
                  dst_transform=from_origin(x0, y0 + L, res, res), dst_crs=utm, resampling=Resampling.bilinear)
if not rgb.any():
    sys.exit(f"{a.basemap} does not cover the model domain")
rgb = rgb.transpose(1, 2, 0)
credit += "; lines (c) OpenStreetMap contributors; fuel: LANDFIRE; wind: NOAA HRRR"

# ---------------------------------------------------------------- conductor temperatures
def span_T(t, field="Tx"):
    """{(line, span): value} at the diagnostics time closest to t (and at or before)."""
    ts = np.unique(ct["t"]); tt = ts[max(0, np.searchsorted(ts, t, side="right") - 1)]
    sel = ct[ct["t"] == tt]
    return {(r["line"], int(r["span"])): r[field] for r in sel}


peak = {}
for m in meta:
    of_line = ct[ct["line"] == m["name"]]
    for k in range(len(m["pts"]) - 1):
        of_span = of_line[of_line["span"] == k]
        peak[m["name"], k] = of_span["Tx"].max(), of_span["Ex"].max()

# ---------------------------------------------------------------- fire plotfiles
FIRE_MIN = max(5.0, round((float(yt.load(files[-1]).current_time) - T_IGN) / 60.0))
def miles_axes(ax):
    """Label a km-coordinate map in miles (US audience); the data stay in km."""
    MI = 1.609344
    for get, setl, sett, lab in ((ax.get_xlim, ax.set_xlim, ax.set_xticks, ax.set_xlabel),
                                 (ax.get_ylim, ax.set_ylim, ax.set_yticks, ax.set_ylabel)):
        lo, hi = get(); step = 1 if (hi - lo) / MI <= 8 else 2
        t = np.arange(np.ceil(lo / MI / step) * step, hi / MI + 1e-9, step)
        sett(t * MI, [f"{v:g}" for v in t]); setl(lo, hi)
    ax.set_xlabel("miles east"); ax.set_ylabel("miles north")


def F(c):
    """deg C -> deg F (plots are in F for a US audience; the run and the csv files stay in C)."""
    return np.asarray(c) * 9.0 / 5.0 + 32.0
norm = plt.Normalize(TLO_F, TMAX_F); cmapL = plt.get_cmap("plasma")
ext = [0, L / 1000, 0, L / 1000]


def segs():
    out = []
    for m in meta:
        p = np.array(m["pts"]) / 1000.0
        for k in range(len(p) - 1):
            out.append(((m["name"], k), [p[k], p[k + 1]]))
    return out


SEG = segs()


def draw(ds, Tmap, fn, label, what):
    g = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
    at = np.array(g["fire_arrival_time"])[:, :, 0]; phi = np.array(g["fire_phi"])[:, :, 0]
    t = float(ds.current_time); nx = at.shape[0]; dx = L / nx
    xc = (np.arange(nx) + 0.5) * dx / 1000.0
    fig, ax = plt.subplots(figsize=(8.0, 6.6))
    ax.imshow(rgb, origin="upper", extent=ext, interpolation="bilinear")
    burned = np.ma.masked_where(at < 0, (at - T_IGN) / 60.0)
    im = ax.imshow(burned.T, cmap="YlOrRd_r", origin="lower", extent=ext, vmin=0, vmax=FIRE_MIN, alpha=0.65)
    if (phi < 0).any():
        ax.contour(xc, xc, phi.T, levels=[0.0], colors="red", linewidths=1.4)
    lc = LineCollection([s for _, s in SEG], colors=[cmapL(norm(F(Tmap[k]))) for k, _ in SEG], linewidths=3.2,
                        path_effects=None)
    ax.add_collection(lc)
    for m in meta:
        p = np.array(m["pts"]) / 1000.0
        ax.plot(p[1:-1, 0], p[1:-1, 1], "s", ms=3.2, mfc="w", mec="k", mew=0.5)
        ax.text(p[0, 0], p[0, 1], " " + m["name"], color="w", fontsize=9, fontweight="bold")
    for _, xi, yi in IGNITIONS:
        ax.plot(xi / 1000, yi / 1000, "*", color="cyan", ms=13, mec="k")
    if crop:
        ax.set_xlim(crop[0], crop[1]); ax.set_ylim(crop[2], crop[3])
    n_b = int((at >= 0).sum()); ha = n_b * dx * dx / 1e4
    ax.set_title(f"{TITLE}   {label}   burned {ha * 2.47105:,.0f} acres", fontsize=10)
    miles_axes(ax)
    ax.text(0.99, 0.01, credit, transform=ax.transAxes, ha="right", va="bottom", fontsize=5.5, color="w",
            bbox=dict(facecolor="k", alpha=0.5, pad=1.2, linewidth=0))
    c1 = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.01); c1.solids.set_alpha(1); c1.set_label("fire arrival [min after ignition]")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmapL)
    lo, hi = F(min(Tmap.values())) < TLO_F, F(max(Tmap.values())) > TMAX_F      # an arrow where the scale is exceeded
    c2 = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.035, pad=0.09,
                      extend={(0, 0): "neither", (1, 0): "min", (0, 1): "max", (1, 1): "both"}[int(lo), int(hi)])
    c2.set_label(f"conductor {what} temperature [°F]")
    fig.tight_layout(); fig.savefig(fn, dpi=130); plt.close(fig)
    return at, dx


fr = os.path.join(a.out, f"frames_{a.case}"); os.makedirs(fr, exist_ok=True)
for old in glob.glob(glob.escape(fr) + "/f_*.png"):
    os.remove(old)
k = 0
for pf in files[::a.every]:
    ds = yt.load(pf); t = float(ds.current_time)
    if t < T_IGN:
        continue
    draw(ds, span_T(t), f"{fr}/f_{k:04d}.png", f"{(t - T_IGN) / 60:4.0f} min after ignition", "current"); k += 1
n_frames = k
ds = yt.load(files[-1])
at, dx = draw(ds, {kk: v[0] for kk, v in peak.items()}, os.path.join(a.out, f"{a.case}_map_final.png"),
              "lines: peak temperature", "peak")

# ---------------------------------------------------------------- distances from the burned area
bi, bj = np.where(at >= 0)
bx, by = (bi + 0.5) * dx, (bj + 0.5) * dx
with open(os.path.join(a.out, f"{a.case}_spans.csv"), "w") as f:
    f.write("case,line,span,length_m,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n")
    for m in meta:
        p = np.array(m["pts"])
        for k in range(len(p) - 1):
            Tx, Ex = peak[m["name"], k]
            f.write(f"{a.case},{m['name']},{k},{np.hypot(*(p[k + 1] - p[k])):.0f},{Tx:.2f},{Ex:.1f},{fire_lines_run.segment_distance(p[k], p[k + 1], bx, by):.1f},{dx:.1f}\n")
with open(os.path.join(a.out, f"{a.case}_towers.csv"), "w") as f:
    f.write("case,line,tower,x,y,peak_steel_T_C,closest_burn_m,peak_fire_flux_W_m2\n")
    for (ln, k), (tt, Tm, Ex) in sorted(towers.items()):
        m = next(m for m in meta if m["name"] == ln); p = np.array(m["pts"][k])
        d = fire_lines_run.segment_distance(p, p, bx, by)
        f.write(f"{a.case},{ln},{k},{p[0]:.0f},{p[1]:.0f},{Tm.max():.2f},{d:.1f},{Ex:.1f}\n")

# ---------------------------------------------------------------- temperatures against time
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
COLOUR = {m["name"]: f"C{n % 10}" for n, m in enumerate(meta)}
for m in meta:
    sel = ct[ct["line"] == m["name"]]
    ts, at_time = np.unique(sel["t"], return_inverse=True)
    Tx = np.full(len(ts), -np.inf); np.maximum.at(Tx, at_time, sel["Tx"])
    axs[0].plot((ts - T_IGN) / 60, F(Tx), color=COLOUR[m["name"]], label=f"{m['name']}: hottest span")
    tw = [v for (ln, _), v in towers.items() if ln == m["name"]]
    if tw:
        t0 = tw[0][0]; Tt = np.max([np.interp(t0, tt, Tm) for tt, Tm, _ in tw], axis=0)
        axs[1].plot((t0 - T_IGN) / 60, F(Tt), color=COLOUR[m["name"]], label=f"{m['name']}: hottest tower member")
wire_flags = fire_lines_limits.distinct(LIMITS, "wire_limit_C")
axs[0].set_ylim(top=max(axs[0].get_ylim()[1], F(wire_flags[-1][0]) * 1.08))
room = 0.07 * (axs[0].get_ylim()[1] - axs[0].get_ylim()[0])       # the height of a label
for n, (v, names) in enumerate(wire_flags):
    several = len(wire_flags) > 1
    col = COLOUR[names[0]] if several and len(names) == 1 else "k"        # a line's own limit in the line's colour
    names = f" ({', '.join(names)})" if several else ""
    below = n + 1 < len(wire_flags) and F(wire_flags[n + 1][0]) - F(v) < room       # the next flag would cross the label
    axs[0].axhline(F(v), color=col, ls="--", lw=1.2)
    axs[0].text(0.02, F(v), f" damage flag{names} {F(v):.0f} °F (chosen, not a rating)", transform=axs[0].get_yaxis_transform(),
                va="top" if below else "bottom", fontsize=8, color=col)
steel_default = fire_lines_limits.KEYS["steel_limit_C"][0]
steel = [f"steel loses strength above {F(steel_default):.0f} °F (EN 1993-1-2)"]
steel_flags = fire_lines_limits.distinct({m["name"]: LIMITS[m["name"]] for m in meta if m.get("frames")}, "steel_limit_C")
if any(v != steel_default for v, _ in steel_flags):
    steel += [f"steel damage flag ({', '.join(names)}) {F(v):.0f} °F" for v, names in steel_flags]
axs[1].text(0.02, 0.97, "\n".join(steel), transform=axs[1].transAxes, va="top", fontsize=8)
axs[0].set_ylabel("conductor temperature [°F]"); axs[1].set_ylabel("tower steel temperature [°F]")
for x in axs:
    x.set_xlabel("minutes after ignition"); x.set_xlim(left=-5); x.grid(alpha=0.3)
    # one flag leaves room beside the curves; with several the legend would cover a flag's label
    if x.get_legend_handles_labels()[0]:
        x.legend(fontsize=8, **(dict(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4) if len(wire_flags) > 1 else dict(loc="center left")))
fig.suptitle(TITLE, fontsize=10); fig.tight_layout()
fig.savefig(os.path.join(a.out, f"{a.case}_line_T.png"), dpi=150)

# ---------------------------------------------------------------- movie (optional: needs ffmpeg)
made = False
if shutil.which("ffmpeg") and n_frames > 0:
    made = subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "4", "-i", f"{fr.replace('%', '%%')}/f_%04d.png",
                           "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
                           os.path.join(a.out, f"{a.case}_map.mp4")], check=False).returncode == 0
if not made:
    print(f"no movie (ffmpeg not found or failed, or no frame after ignition); frames in {fr}", file=sys.stderr)
print("peak conductor T", max(v[0] for v in peak.values()), "peak steel T", max(v[1].max() for v in towers.values()) if towers else None)
