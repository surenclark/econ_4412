"""
03_maps.py -- Maps of water-polluting facilities on rivers near international borders.

Run on the login node, after 02_build_panel.py:
    python code/03_maps.py

Picks config.MAP_N facilities whose river crosses a border within
CROSS_THRESHOLD_KM (one of each crossing type where possible, the rest at
random with RANDOM_SEED) and draws, for each:
    - population density in the background (GHSL, grey, log scale)
    - the HydroRIVERS network (blue, width by Strahler order)
    - the facility's traced downstream path (orange) and the 5 km population
      buffer around its first POP_WINDOW_KM (orange outline)
    - international land borders, country codes, the crossing point, and
      other E-PRTR water facilities in view
Saves one PNG per facility to output/maps/.

Optional arguments, e.g. to inspect 8 random boundary_downstream cases
without redrawing the histograms:
    python code/03_maps.py boundary_downstream 8 --no-hist
or the facilities whose classification changed since the previous run of 02:
    python code/03_maps.py changed 10 --no-hist

Also draws one histogram of discharges per pollutant (log10 kg, positive
reports only) to output/histograms/.
"""

import re
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyproj  # noqa: E402
import rasterio  # noqa: E402
import shapely  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from rasterio.warp import Resampling, reproject  # noqa: E402
from shapely.ops import substring  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

# Colours (reference categorical palette; text in neutral inks).
INK = "#191919"
INK_2 = "#666666"
RIVER = "#257de0"
PATH = "#f47230"
CROSS_MARK = "#6a4ce2"


def pop_raster_path():
    p = C.find_file(C.MISC_DIR, [f"GHS_POP_{C.POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.tif"])
    if p is None:
        z = C.find_file(C.MISC_DIR, [f"GHS_POP_{C.POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.zip"])
        p = f"/vsizip/{z}/GHS_POP_{C.POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.tif"
    return p


def population_grid(bounds):
    """GHSL population re-projected onto a 1 km EPSG:3035 grid covering `bounds`."""
    xmin, ymin, xmax, ymax = bounds
    w, h = int(np.ceil((xmax - xmin) / 1000)), int(np.ceil((ymax - ymin) / 1000))
    dst = np.zeros((h, w), dtype="float32")
    transform = rasterio.transform.from_origin(xmin, ymax, 1000, 1000)
    with rasterio.open(pop_raster_path()) as src:
        reproject(source=rasterio.band(src, 1), destination=dst, dst_transform=transform,
                  dst_crs=C.WORK_CRS, resampling=Resampling.bilinear, src_nodata=src.nodata, dst_nodata=0)
    return dst, (xmin, xmin + w * 1000, ymax - h * 1000, ymax)


def choose_facilities(fac, only_type=None, n=None):
    """Pick facilities to map. With only_type (e.g. "boundary_downstream"), draw n of that type at random."""
    rng = np.random.default_rng(C.RANDOM_SEED)
    pool = fac[fac["cross"] == 1]
    n = n or C.MAP_N
    if only_type == "changed":
        # Facilities whose classification changed since the previous run of 02
        # (from output/classification_changes.csv), including any now Cross = 0.
        chg = C.OUTPUT_DIR / "classification_changes.csv"
        if not chg.exists():
            sys.exit(f"{chg} not found: rerun 02_build_panel.py with a previous facilities.csv in output/.")
        ids = pd.read_csv(chg)["FacilityID"].to_numpy(copy=True)
        ids = ids[np.isin(ids, fac["FacilityID"])]
        rng.shuffle(ids)
        return list(ids[:n])
    if only_type is not None:
        ids = pool.loc[pool["cross_type"] == only_type, "FacilityID"].to_numpy(copy=True)
        rng.shuffle(ids)
        return list(ids[:n])
    chosen = []
    for t in ["crossing", "boundary_river", "boundary_downstream"]:
        sub = pool[(pool["cross_type"] == t) & ~pool["FacilityID"].isin(chosen)]
        if len(sub) and len(chosen) < C.MAP_N:
            chosen.append(sub["FacilityID"].values[rng.integers(len(sub))])
    rest = pool[~pool["FacilityID"].isin(chosen)]["FacilityID"].to_numpy(copy=True)
    rng.shuffle(rest)
    chosen += list(rest[: max(C.MAP_N - len(chosen), 0)])
    return chosen


def draw(fid, fac, paths, countries, borders, rivers_all, title=None, out=None):
    """Map one facility. `title` replaces the default title; `out` the output path."""
    f = fac.set_index("FacilityID").loc[fid]
    path = paths.loc[paths["FacilityID"] == fid, "geometry"].iloc[0]
    show_km = max((f["cross_dist_km"] if pd.notna(f["cross_dist_km"]) else 0) + 15, 30)
    shown = substring(path, 0, min(path.length, show_km * 1000))
    m = C.MAP_MARGIN_KM * 1000
    xmin, ymin, xmax, ymax = shown.bounds
    # Square-ish extent so the map isn't a sliver.
    span = max(xmax - xmin, ymax - ymin) + 2 * m
    cx, cy = (xmin + xmax) / 2, (ymin + ymax) / 2
    bounds = (cx - span / 2, cy - span / 2, cx + span / 2, cy + span / 2)
    box = shapely.box(*bounds)

    fig, ax = plt.subplots(figsize=(8, 8), dpi=200)
    fig.patch.set_facecolor("white")

    # Population background (grey, log scale).
    pop, extent = population_grid(bounds)
    pop = np.where(pop > 0, pop, np.nan)
    im = ax.imshow(pop, extent=extent, cmap="Greys", norm=LogNorm(vmin=10, vmax=max(np.nanmax(pop), 100)),
                   alpha=0.55, zorder=0, interpolation="nearest")

    # Countries: outline only, with codes.
    cn = countries[countries.intersects(box)]
    cn.boundary.plot(ax=ax, color=INK_2, linewidth=0.3, zorder=1)
    for _, r in cn.iterrows():
        p = r.geometry.intersection(box).representative_point()
        ax.text(p.x, p.y, r["CNTR_ID"], color=INK_2, fontsize=14, fontweight="bold",
                ha="center", va="center", alpha=0.6, zorder=1)
    b = gpd.GeoSeries([borders.intersection(box)], crs=C.WORK_CRS)
    b.plot(ax=ax, color=INK, linewidth=1.4, linestyle=(0, (5, 2)), zorder=4)

    # River network, width by Strahler order.
    rv = rivers_all[rivers_all.intersects(box)]
    rv.plot(ax=ax, color=RIVER, linewidth=0.3 + 0.35 * (rv["ORD_STRA"].clip(1, 8) - 1), alpha=0.8, zorder=2)

    # Population buffer and traced path.
    win = substring(path, 0, min(path.length, C.POP_WINDOW_KM * 1000))
    gpd.GeoSeries([win.buffer(C.POP_BUFFER_KM * 1000)], crs=C.WORK_CRS).boundary.plot(
        ax=ax, color=PATH, linewidth=0.8, linestyle=":", zorder=3)
    gpd.GeoSeries([shown], crs=C.WORK_CRS).plot(ax=ax, color=PATH, linewidth=2.5, zorder=5)

    # Other facilities in view, then the focal facility and the crossing point.
    others = fac[(fac["FacilityID"] != fid)
                 & fac["x_3035"].between(bounds[0], bounds[2]) & fac["y_3035"].between(bounds[1], bounds[3])]
    ax.scatter(others["x_3035"], others["y_3035"], s=14, color=INK_2, edgecolor="white", linewidth=0.5, zorder=6)
    ax.scatter([f["x_3035"]], [f["y_3035"]], s=180, marker="*", color=INK, edgecolor="white",
               linewidth=1, zorder=7)
    if pd.notna(f["cross_dist_km"]):
        cp = path.interpolate(f["cross_dist_km"] * 1000)
        ax.scatter([cp.x], [cp.y], s=70, marker="X", color=CROSS_MARK, edgecolor="white", linewidth=1, zorder=7)

    ax.set_xlim(bounds[0], bounds[2])
    ax.set_ylim(bounds[1], bounds[3])
    ax.set_aspect("equal")
    ax.set_xticks([]), ax.set_yticks([])
    ax.set_xlabel(""), ax.set_ylabel("")
    for s in ax.spines.values():
        s.set_color("#cccccc")

    # Scale bar (10 km).
    sx, sy = bounds[0] + 0.05 * span, bounds[1] + 0.05 * span
    ax.plot([sx, sx + 10000], [sy, sy], color=INK, linewidth=2, zorder=8)
    ax.text(sx + 5000, sy + 0.015 * span, "10 km", ha="center", fontsize=8, color=INK, zorder=8)

    ctype = {"crossing": "river crosses the border", "boundary_river": "facility on a boundary river",
             "boundary_downstream": "river becomes a boundary river"}.get(f["cross_type"], f["cross_type"])
    if pd.notna(f["cross_dist_km"]):
        default_title = (f"Facility {fid} ({f['country']} → {f['cross_country']}): {ctype}, "
                 f"{f['cross_dist_km']:.1f} km downstream")
    else:
        default_title = f"Facility {fid} ({f['country']}): no border event within {C.TRACE_MAX_KM} km"
    run = f.get("boundary_run_km", np.nan)
    if pd.notna(run):
        default_title += (f"\nLongest stretch within {C.BOUNDARY_BUFFER_M} m of a border: {run:.1f} km "
                  f"(boundary river if ≥ {C.BOUNDARY_MIN_RUN_KM:g} km)")
    ax.set_title(title if title is not None else default_title, fontsize=10, color=INK, loc="left")

    handles = [
        Line2D([], [], marker="*", color="none", markerfacecolor=INK, markeredgecolor="white", markersize=13,
               label="Facility"),
        Line2D([], [], marker="o", color="none", markerfacecolor=INK_2, markeredgecolor="white", markersize=6,
               label="Other E-PRTR water facilities"),
        Line2D([], [], color=PATH, linewidth=2.5, label="Traced downstream path"),
        Line2D([], [], color=PATH, linewidth=0.8, linestyle=":",
               label=f"{C.POP_BUFFER_KM} km population buffer (first {C.POP_WINDOW_KM} km)"),
        Line2D([], [], marker="X", color="none", markerfacecolor=CROSS_MARK, markeredgecolor="white",
               markersize=9, label="Border crossing"),
        Line2D([], [], color=RIVER, linewidth=1.2, label="Rivers (HydroRIVERS)"),
        Line2D([], [], color=INK, linewidth=1.4, linestyle=(0, (5, 2)), label="International border"),
    ]
    ax.legend(handles=handles, loc="upper right", fontsize=7, frameon=True, framealpha=0.9, edgecolor="#cccccc")
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.01)
    cbar.set_label(f"Population per km² (GHSL {C.POP_EPOCH[1:]})", fontsize=7, color=INK_2)
    cbar.ax.tick_params(labelsize=6, colors=INK_2)

    # DuckDB facility IDs contain "/" and ":"; keep only filename-safe characters.
    if out is None:
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", str(fid)).strip("_")
        out = C.MAP_DIR / f"map_facility_{safe}.png"
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def _kg_label(v, _pos=None):
    """Tick label in plain kg: 0.001, 0.1, 10, 1,000, 1,000,000."""
    if v >= 1:
        return f"{v:,.0f}"
    return f"{v:.10f}".rstrip("0").rstrip(".")


def pollutant_histograms():
    """One histogram of discharge per pollutant, saved to output/histograms/.

    Releases span many orders of magnitude, so the x-axis is logarithmic (bins of
    equal width on the log scale) but labelled in plain kilograms. Only positive
    reports are plotted (years below the reporting threshold are zeros in the panel).
    """
    C.HIST_DIR.mkdir(parents=True, exist_ok=True)
    p = pd.read_csv(C.PANEL_CSV, usecols=["facility_id", "pollutant", "releases_kg"])
    n_written = 0
    for pol, g in p.groupby("pollutant"):
        pos = g.loc[g["releases_kg"] > 0, "releases_kg"]
        if pos.empty:
            continue
        lo, hi = np.log10(pos.min()), np.log10(pos.max())
        if hi - lo < 1e-9:                       # all reports equal: give the single bar some width
            lo, hi = lo - 0.25, hi + 0.25
        n_bins = min(40, max(10, len(pos) // 5))
        fig, ax = plt.subplots(figsize=(7, 4.2), dpi=150)
        ax.hist(pos, bins=np.logspace(lo, hi, n_bins + 1), color=RIVER, edgecolor="white", linewidth=0.6)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(mticker.LogLocator(base=10))
        ax.xaxis.set_major_formatter(mticker.FuncFormatter(_kg_label))
        ax.xaxis.set_minor_formatter(mticker.NullFormatter())
        med = pos.median()
        ax.axvline(med, color=INK, linewidth=1, linestyle="--")
        med_txt = f"{med:,.0f}" if med >= 10 else f"{med:.3g}"
        ax.text(med, ax.get_ylim()[1] * 0.95, f"  median {med_txt} kg", fontsize=8, color=INK, va="top")
        ax.set_title(pol, fontsize=11, color=INK, loc="left", pad=20)
        ax.text(0, 1.02, f"{len(pos):,} positive reports from "
                         f"{g.loc[g['releases_kg'] > 0, 'facility_id'].nunique():,} facilities",
                transform=ax.transAxes, fontsize=8, color=INK_2, va="bottom", ha="left")
        ax.set_xlabel("Releases to water per facility-year (kg, log scale)", fontsize=9, color=INK)
        ax.set_ylabel("Facility-years", fontsize=9, color=INK)
        ax.tick_params(labelsize=8, colors=INK_2)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
        ax.set_axisbelow(True)
        for s_ in ["top", "right"]:
            ax.spines[s_].set_visible(False)
        safe = "".join(ch if ch.isalnum() else "_" for ch in pol).strip("_")
        fig.savefig(C.HIST_DIR / f"hist_{safe}.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        n_written += 1
    print(f"Wrote {n_written} pollutant histograms to {C.HIST_DIR}")


def main():
    # Optional command-line arguments:  python code/03_maps.py [TYPE] [N] [--no-hist | --hist-only]
    #   TYPE = crossing | boundary_river | boundary_downstream  (map only that type)
    #          changed  (facilities whose classification changed since the previous run of 02)
    #   N    = number of maps (default config.MAP_N)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    only_type = args[0] if args else None
    n_maps = int(args[1]) if len(args) > 1 else None
    if "--no-hist" not in sys.argv:
        pollutant_histograms()
    if "--hist-only" in sys.argv:          # histograms only, no maps
        return
    C.MAP_DIR.mkdir(parents=True, exist_ok=True)
    fac = pd.read_csv(C.FACILITY_CSV)
    paths = gpd.read_file(C.PATHS_GPKG)
    countries = gpd.read_file(C.find_file(C.MISC_DIR, ["CNTR_RG_01M_2024_3035.gpkg"])).to_crs(C.WORK_CRS)
    countries = C.merge_microstates(countries)

    # Land borders: recompute from polygons for the countries we need (as in 02).
    chosen = choose_facilities(fac, only_type, n_maps)
    if not chosen:
        sys.exit("No facilities to map (none with Cross = 1 of that type, "
                 "or no changes in classification_changes.csv).")
    print(f"Drawing maps for facilities: {chosen}")

    to_ll = pyproj.Transformer.from_crs(C.WORK_CRS, C.WGS84, always_xy=True)
    sub = fac[fac["FacilityID"].isin(chosen)]
    pad = 150_000
    x0, x1 = sub["x_3035"].min() - pad, sub["x_3035"].max() + pad
    y0, y1 = sub["y_3035"].min() - pad, sub["y_3035"].max() + pad
    lons, lats = to_ll.transform([x0, x1, x0, x1], [y0, y0, y1, y1])
    rivers = gpd.read_file(C.HYDRO_DIR / "HydroRIVERS_v10_eu.shp", columns=["ORD_STRA"],
                           bbox=(min(lons), min(lats), max(lons), max(lats))).to_crs(C.WORK_CRS)

    for fid in chosen:
        f = fac.set_index("FacilityID").loc[fid]
        box = shapely.box(f["x_3035"] - pad, f["y_3035"] - pad, f["x_3035"] + pad, f["y_3035"] + pad)
        near = countries[countries.intersects(box)].reset_index(drop=True)
        tree = shapely.STRtree(near.geometry.values)
        parts = []
        for i, g in enumerate(near.geometry.values):
            nb = [j for j in tree.query(g, predicate="intersects") if j != i]
            if nb:
                parts.append(g.boundary.intersection(shapely.union_all(near.geometry.values[nb]).buffer(50)))
        borders = shapely.union_all(parts) if parts else shapely.GeometryCollection()
        out = draw(fid, fac, paths, countries, borders, rivers)
        print(f"  wrote {out}")


if __name__ == "__main__":
    main()
