#!/usr/bin/env python3
"""Palisades Fire and two transmission lines: prepare the run directory, or post-process a finished run.

    python3 case.py prepare [--run DIR] [--tiles DIR]   # terrain, LANDFIRE fuel map, decks and small files into DIR
    python3 case.py post --basemap TIF [--run DIR] [--figs DIR]   # maps, movie, line temperatures, fragility, head distance

DIR defaults to ./run. 'prepare' copies this folder's decks and small files into DIR, copies the terrain files from the Real_Terrain
folder (or, when they are missing there, runs gen_palisades.py inside DIR, so no tracked file changes; it needs
the SRTM1 tiles; --tiles is passed on to it),
fetches the LANDFIRE LF2024 FBFM40 window and maps it at 30 m (make_landfire_fuel_map.py; fetched again if
the map in DIR was made from another edition or cell size), and checks that the conductor block of the deck
and lines_meta.json are the ones fire_lines_towers.py builds from lines_config.json and osm_lines.json over
the terrain (exit 1 if not), and that the deck's erf.most.pot_surf_temp is the surface theta of sounding_hrrr.txt.
It stops when DIR already holds the output of a run: FLARE would append to its fire_stats.csv and leave its
plotfiles among the new ones. 'post' checks that lines_config.json and DIR/lines_meta.json have the same lines
with the same damage limits, and runs fire_lines_plot.py (the movie needs ffmpeg; skipped without it),
fire_lines_fragility.py and fire_head_distance.py. The basemap is any RGB GeoTIFF over the domain, for
example basemap_palisades_z14.tif, which Exec/Tools/make_map_movie.py --fetch usgs writes in the directory it runs
in. --attribution is the credit printed on the map; without it the GeoTIFF's attribution tag is used.
"""
import argparse, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
FLARE = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TOOLS = os.path.join(FLARE, "Exec", "Tools")
RT = os.path.join(FLARE, "Exec", "CanonicalTests", "Fire", "Real_Terrain", "Palisades_Fire")
sys.path.insert(0, TOOLS)
import fire_lines_run

CASE, TITLE = "palisades", "Palisades Fire, 7 Jan 2025"
EDITION, DX = "LF2024", "30"
TERRAIN = ["terrain_palisades.txt", "terrain_palisades_fire.txt"]              # files the decks read, from the Real_Terrain folder
SMALL = ["inputs", "inflow_hrrr.txt", "sounding_hrrr.txt", "ignitions_spinup.csv", "lines_meta.json"]
CROP, TRANGE = "5.0,13.5,4.8,13.3", "40,115"


def sh(*cmd, cwd):
    print("+", " ".join(cmd), flush=True)
    code = subprocess.run(cmd, cwd=cwd, check=False).returncode
    if code:
        sys.exit(code)          # the tool has said why


ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("step", choices=["prepare", "post"])
ap.add_argument("--run", default=os.path.join(HERE, "run"))
ap.add_argument("--basemap", default="")
ap.add_argument("--figs", default="")
ap.add_argument("--attribution", default="", help="credit of the basemap (post)")
ap.add_argument("--tiles", default="", help="SRTM1 tile directory, passed to gen_palisades.py --tiles")
a = ap.parse_args()
run = os.path.abspath(a.run)
dom = os.path.join(RT, f"{CASE}_domain.json")

def movie_every(run, frame_s=120.0):
    """Movie stride: one frame per frame_s of the run's erf.fire.plot_per (the last setting, as ParmParse reads it)."""
    per = None
    for line in open(os.path.join(run, "inputs")):
        k, _, v = line.split("#")[0].partition("=")
        if k.strip() == "erf.fire.plot_per":
            per = float(v.split()[0])
    if per is None:
        sys.exit("post: erf.fire.plot_per not found in the run's inputs")
    if not per > 0:
        sys.exit(f"post: erf.fire.plot_per must be > 0 for the movie (found {per:g})")
    return max(1, round(frame_s / per))


if a.step == "prepare":
    old = fire_lines_run.previous_output(run)
    if old:
        sys.exit(f"{run} holds the output of a run ({', '.join(old[:4])}{', ...' if len(old) > 4 else ''}): "
                 "use another --run, or move that output away first")
    os.makedirs(run, exist_ok=True)
    if all(os.path.exists(os.path.join(RT, t)) for t in TERRAIN):
        for t in TERRAIN:
            shutil.copy(os.path.join(RT, t), run)
    elif not all(os.path.exists(os.path.join(run, t)) for t in TERRAIN):
        tiles = ["--tiles", os.path.abspath(a.tiles)] if a.tiles else []
        sh(sys.executable, os.path.join(RT, "gen_palisades.py"), *tiles, cwd=run)     # writes into run/ only
    for t in TERRAIN:
        if not os.path.exists(os.path.join(run, t)):
            sys.exit(f"missing {os.path.join(run, t)}")
    for f in SMALL:
        shutil.copy(os.path.join(HERE, f), run)
    shutil.copy(dom, run)
    fuel = f"fuel_{CASE}_fbfm40.asc"
    stamp = os.path.join(run, fuel + ".source")         # edition and cell size the map was made with
    want = f"{EDITION} {DX}\n"
    if not (os.path.exists(os.path.join(run, fuel)) and os.path.exists(stamp) and open(stamp).read() == want):
        sh(sys.executable, os.path.join(TOOLS, "make_landfire_fuel_map.py"), "--fetch", EDITION, "--dx", DX,
           "--domain", os.path.basename(dom), cwd=run)
        open(stamp, "w").write(want)
    sh(sys.executable, os.path.join(TOOLS, "fire_lines_towers.py"), os.path.join(HERE, "lines_config.json"),
       "--osm", os.path.join(HERE, "osm_lines.json"), "--terrain", TERRAIN[0], "--fire-terrain", TERRAIN[1],
       "--deck", "inputs", "--meta", "lines_meta.json", "--check", cwd=run)
    try:
        fire_lines_run.check_surface_theta(run)
    except fire_lines_run.RunError as e:
        sys.exit(str(e))
    print(f"ready: cd {run} && mpiexec -n 4 <FLARE build>/flare inputs")
else:
    if not a.basemap:
        sys.exit("post needs --basemap <RGB GeoTIFF over the domain>")
    if not os.path.isdir(run):
        sys.exit(f"post: no run directory {run}")
    if not os.path.isfile(a.basemap):
        sys.exit(f"post: no basemap {a.basemap}")
    sh(sys.executable, os.path.join(TOOLS, "fire_lines_limits.py"), os.path.join(HERE, "lines_config.json"),
       "lines_meta.json", cwd=run)
    figs = os.path.abspath(a.figs or os.path.join(run, "figs"))
    os.makedirs(figs, exist_ok=True)
    sh(sys.executable, os.path.join(TOOLS, "fire_lines_plot.py"), CASE, run, os.path.abspath(a.basemap), figs,
       "--domain", dom, "--title", TITLE, "--every", str(movie_every(run)), "--crop", CROP, "--trange", TRANGE, *(["--attribution", a.attribution] if a.attribution else []), cwd=run)
    sh(sys.executable, os.path.join(TOOLS, "fire_lines_fragility.py"), figs, f"{CASE}={run}", cwd=run)
    sh(sys.executable, os.path.join(TOOLS, "fire_head_distance.py"), figs, f"{CASE}={run}", cwd=run)
