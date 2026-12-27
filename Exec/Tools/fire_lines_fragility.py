#!/usr/bin/env python3
"""Illustrative fire-exposure fragility from the demo runs, plus the numbers for the deck.

    fire_lines_fragility.py <figs_dir> <case>=<run_dir> [<case>=<run_dir> ...]

Inputs per case (from fire_lines_plot.py): <figs>/<case>_spans.csv, <case>_towers.csv; <run_dir>/fire_stats.csv,
ignitions_spinup.csv and lines_meta.json.
IM: peak fire radiation reaching the item (kW/m^2). For a tower, the larger peak of the two spans it carries.
Damage flags: each wire and tower against its own line's limits in lines_meta.json (wire_limit_C, steel_limit_C;
fire_lines_limits.py). Defaults: wire T > 100 C (chosen), tower steel T > 400 C (EN 1993-1-2 Table 3.1: k_y < 1
above 400 C). Wires, and towers, with different limits are fitted and coloured apart, one group per limit: a curve
through both would lie between them and be too wide.
Fit: lognormal CDF by maximum likelihood (Baker 2015), when both outcomes occur; otherwise the figure shows
peak temperature against exposure with the two flags. Writes fragility_fire.png and
summary.json (per case: burned_ha [ha], head_ros_median_ms [m/s, median of fire_stats head_ros_ms from 15 min after
ignition on; a front speed, not the head distance over time], fire_min [min], peak_cond_T and peak_steel_T [C],
spans_burned, spans_total, peak_flux_kW [kW/m^2]; head_km is added by fire_head_distance.py; pool: n, fits, flagged,
and limits_C when a line has a limit other than the default. A key of fits is wire or tower, with the limit
appended, as in "wire 200 C", when there are several).
"""
import csv, json, os, sys
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))     # also under python -I
import fire_lines_limits

if len(sys.argv) < 3 or any("=" not in arg for arg in sys.argv[2:]):
    sys.exit(__doc__.split("\n\n")[1])
FIG = sys.argv[1]
RUNS = dict(arg.split("=", 1) for arg in sys.argv[2:])
cases = list(RUNS)
F = lambda c: c * 9.0 / 5.0 + 32.0       # the limits are in deg C; the margin plot shows deg F
summ, items = {}, []
limits = {"wire": {}, "tower": {}}         # of the lines with items of that kind, by (case, line)
for c in cases:
    sp = list(csv.DictReader(open(os.path.join(FIG, f"{c}_spans.csv"))))
    tw = list(csv.DictReader(open(os.path.join(FIG, f"{c}_towers.csv"))))
    fs = np.genfromtxt(os.path.join(RUNS[c], "fire_stats.csv"), delimiter=",", names=True)
    t_ign = float([l for l in open(os.path.join(RUNS[c], "ignitions_spinup.csv")) if not l.startswith("#")][0].split()[0])
    after = fs[fs["time_s"] >= t_ign]
    # head speed: burned-area-weighted is noisy; report the median of head_ros from 15 min after ignition on
    late = after[after["time_s"] >= t_ign + 900]
    head = float(np.median(late["head_ros_ms"])) if len(late) else None
    fn = os.path.join(RUNS[c], "lines_meta.json")
    try:
        _, lim = fire_lines_limits.load(fn)
    except ValueError as e:
        sys.exit(str(e))
    unknown = sorted({r["line"] for r in sp + tw} - set(lim))
    if unknown:
        sys.exit(f"{fn}: no line named {', '.join(unknown)}, which {c}_spans.csv or {c}_towers.csv has")
    flux = {}
    for r in sp:
        flux[(r["line"], int(r["span"]))] = float(r["peak_fire_flux_W_m2"]) / 1000.0
        items.append(("wire", c, flux[(r["line"], int(r["span"]))], float(r["peak_T_C"]) > lim[r["line"]]["wire_limit_C"], float(r["peak_T_C"]), r["line"]))
        limits["wire"][c, r["line"]] = lim[r["line"]]
    for r in tw:
        k = int(r["tower"]); ln = r["line"]
        im = max(flux.get((ln, k - 1), 0.0), flux.get((ln, k), 0.0))
        items.append(("tower", c, im, float(r["peak_steel_T_C"]) > lim[ln]["steel_limit_C"], float(r["peak_steel_T_C"]), ln))
        limits["tower"][c, ln] = lim[ln]
    # a span counts as reached when burned cells lie within one fire cell of it
    dx_burn = float(sp[0]["fire_dx_m"])
    summ[c] = dict(burned_ha=float(fs["burned_area_ha"][-1]), head_ros_median_ms=head,
                   fire_min=round((float(fs["time_s"][-1]) - t_ign) / 60.0),
                   peak_cond_T=max(float(r["peak_T_C"]) for r in sp),
                   peak_steel_T=max((float(r["peak_steel_T_C"]) for r in tw), default=None),
                   spans_burned=sum(float(r["closest_burn_m"]) <= dx_burn for r in sp), spans_total=len(sp),
                   peak_flux_kW=max(flux.values()))


def fit(x, y):
    x, y = np.asarray(x), np.asarray(y, bool)
    if y.all() or (~y).all() or (x <= 0).any():
        return None
    def nll(p):
        th, b = np.exp(p)
        P = np.clip(norm.cdf(np.log(x / th) / b), 1e-12, 1 - 1e-12)
        return -np.sum(np.where(y, np.log(P), np.log(1 - P)))
    r = minimize(nll, [np.log(np.median(x)), np.log(0.5)], method="Nelder-Mead")
    th, b = np.exp(r.x)
    return dict(median_kW=float(th), beta=float(b))


# one group per kind and distinct limit: (kind, limit, name in the fits, lines in brackets, colour, items)
LIMIT_KEY = {"wire": "wire_limit_C", "tower": "steel_limit_C"}
COLOURS = {"wire": ("#c0392b", "#e67e22", "#8e44ad", "#7f8c8d"), "tower": ("#2f6b55", "#2980b9", "#7d8c1f", "#7f8c8d")}
groups = []
for kind, key in LIMIT_KEY.items():
    by_limit = fire_lines_limits.distinct(limits[kind], key)
    for n, (v, lines) in enumerate(by_limit):
        several = len(by_limit) > 1
        groups.append((kind, v, f"{kind} {v:g} C" if several else kind,
                       f" ({', '.join(f'{c.capitalize()} {ln}' for c, ln in lines)})" if several else "",
                       COLOURS[kind][n % 4], [i for i in items if i[0] == kind and (i[1], i[5]) in lines]))
pool = dict(n=len(items))
if any(v != fire_lines_limits.KEYS[LIMIT_KEY[kind]][0] for kind, v, *_ in groups):
    pool["limits_C"] = {kind: {f"{c} {ln}": lim[LIMIT_KEY[kind]] for (c, ln), lim in limits[kind].items()} for kind in limits}
fits = {name: fit([max(i[2], 1e-3) for i in sel], [i[3] for i in sel]) for _, _, name, _, _, sel in groups}
if not any(fits.values()):
    # Nothing (or everything) passed a flag, so no curve can be fitted: show how close each item came instead.
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.95), sharex=True)
    for ax, kind in zip(axs, LIMIT_KEY):
        default = fire_lines_limits.KEYS[LIMIT_KEY[kind]][0]
        own = [g for g in groups if g[0] == kind] or [(kind, default, kind, "", "k", [])]
        several = len(own) > 1
        top = F(max(g[1] for g in own))
        for _, v, _, names, col, its in own:
            for c, mk in zip(cases, "os^"):
                sel = [i for i in its if i[1] == c]
                if sel:
                    ax.semilogx([max(i[2], 0.1) for i in sel], [F(i[4]) for i in sel], mk, ms=4.5, color=col, alpha=0.7,
                                mfc=col if mk == "o" else "none",
                                label=f"{c.capitalize()} ({len(sel)}{f', limit {F(v):.0f} °F' if several else ''})")
            lab = "steel flag (EN 1993-1-2)" if kind == "tower" and v == default else f"{'steel' if kind == 'tower' else 'wire'} flag (chosen)"
            ax.axhline(F(v), color=col if several else "k", ls="--", lw=1.2)
            if several:      # each limit in the colour of its items, named just above its line
                ax.text(350, F(v), f"{lab}{names}: {F(v):.0f} °F", fontsize=7, va="bottom", ha="right", color=col)
            else:
                ax.text(0.12, F(v) * 0.93, f"{lab}: {F(v):.0f} °F", fontsize=7, va="top")
        top = max([top] + [F(i[4]) for g in own for i in g[5]])      # no item outside the axes
        ax.set_ylim(0, top * 1.08); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7, loc="center left")
        ax.set_xlabel("peak fire radiation reaching it [kW/m²]")
        ax.set_title({"wire": "Wires: peak temperature", "tower": "Tower steel: peak temperature"}[kind], fontsize=9)
    axs[0].set_ylabel("°F"); axs[0].set_xlim(0.08, 400)
    fig.text(0.01, 0.005, "Items the fire did not reach are drawn at 0.1 kW/m².", fontsize=6.5, color="0.4")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fragility_fire.png"), dpi=170)
    summ["pool"] = dict(pool, fits=fits, flagged={k: int(sum(i[3] for i in items if i[0] == k)) for k in ("wire", "tower")})
    json.dump(summ, open(os.path.join(FIG, "summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1)); sys.exit(0)
fig, ax = plt.subplots(figsize=(6.6, 3.95))
for kind, v, name, names, col, sel in groups:
    x = np.array([max(i[2], 1e-3) for i in sel]); y = np.array([i[3] for i in sel])
    jit = (np.random.default_rng(1).random(len(y)) - 0.5) * 0.04
    ax.semilogx(x, y + jit, "o", ms=4, color=col, alpha=0.6, label=f"{kind}s{f' above {F(v):.0f} °F{names}' if names else ''}: {y.sum()} of {len(y)} flagged")
    f = fits[name]
    if f:
        xx = np.logspace(np.log10(max(x.min(), 0.1) / 2), np.log10(x.max() * 2), 200)
        ax.semilogx(xx, norm.cdf(np.log(xx / f["median_kW"]) / f["beta"]), "-", color=col, lw=2,
                    label=f"fit: median {f['median_kW']:.1f} kW/m², dispersion {f['beta']:.2f}")
ax.set_xlabel("peak fire radiation reaching the span or tower [kW/m²]")
ax.set_ylabel("chance of passing the flag")
ax.set_ylim(-0.08, 1.08); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7.5, loc="center right")
ax.set_title("Illustrative fire fragility, " + " and ".join(c.capitalize() for c in cases) + " runs pooled", fontsize=9.5)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fragility_fire.png"), dpi=170)
summ["pool"] = dict(pool, fits=fits,
                    flagged={k: int(sum(i[3] for i in items if i[0] == k)) for k in ("wire", "tower")})
json.dump(summ, open(os.path.join(FIG, "summary.json"), "w"), indent=1)
print(json.dumps(summ, indent=1))
