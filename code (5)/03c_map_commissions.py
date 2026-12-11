"""
03c_map_commissions.py -- Map of international river commissions and the river
reaches each one covers, with land borders overlaid.

Uses exactly the commission assignment of 02_build_panel.py (the same function,
commission_membership, reading code/river_commissions.csv), so the map shows
what enters the basin characteristics.

Run on the login node, from the project folder:
    python code/03c_map_commissions.py
Writes:
    output/maps/river_commissions.png                 Europe-wide view
    output/maps/river_commissions_central.png         Rhine / Meuse / Scheldt / Alps close-up
    output/maps/river_commissions_basins.png          Europe-wide, with level-5 basins shaded
    output/maps/river_commissions_basins_central.png  close-up, with level-5 basins shaded
Options:
    --no-basins   only the two maps without basin shading (skips loading HydroBASINS)

Basin shading: every HydroBASINS level-5 basin (the unit of the basin fixed
effects and of SE clustering) is filled by the share of its river length
covered by any commission -- the same quantity as basin_commission_share in
02_build_panel.py (river length of all HydroRIVERS reaches in the basin,
reaches assigned to basins via HYBAS_L12 -> level 5 Pfafstetter code). It is
computed here for ALL basins, not only those with panel facilities, so the
map is complete; for panel basins it equals the value in
basin_characteristics.csv. Shading is one neutral (slate) hue in four classes
so it never competes with the commission colours; basins with no commission
coverage keep the plain land colour. Thin white lines outline every basin.
Basins carry no labels.

Colour: eight fixed colour groups (a validated categorical palette; more than
eight colours would not be distinguishable). The six neighbouring Central
European basins get their own colour, the five Spanish-Portuguese Albufeira
rivers share one, and the remaining, geographically separate commissions
(Nordic, Baltic, Alpine lakes) share "Other commissions". Every commission is
also labelled on the map, so identity never rests on colour alone. Commissions
nested in a larger basin (Moselle-Saar and Lake Constance in the Rhine, Sava in
the Danube) take the parent basin's colour and their own label.
"""

import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import geopandas as gpd  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyproj  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

# Reuse 02's loaders and the commission assignment (02 starts with a digit: load by path).
_spec = importlib.util.spec_from_file_location("build02", Path(__file__).resolve().parent / "02_build_panel.py")
bp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bp)

INK, INK_2 = "#191919", "#666666"
LAND, LAND_EDGE, CONTEXT_RIVER = "#f3f3f3", "#ffffff", "#c4cdd6"
MIN_ORDER = 3            # draw commission reaches of Strahler order >= 3
CONTEXT_MIN_ORDER = 5    # grey background rivers outside any commission

# Colour groups, in the fixed categorical order of the validated palette.
GROUPS = [
    ("Rhine (ICPR, with IKSMS and IGKB)", "#257de0", ["ICPR", "IKSMS", "IGKB"]),
    ("Danube (ICPDR, with ISRBC)",        "#f47230", ["ICPDR", "ISRBC"]),
    ("Elbe (ICPE)",                       "#00b894", ["ICPE"]),
    ("Oder (ICPO)",                       "#f2a600", ["ICPO"]),
    ("Meuse (IMC)",                       "#ee7fac", ["IMC"]),
    ("Scheldt (ISC)",                     "#008a17", ["ISC"]),
    ("Albufeira Convention (ES-PT)",      "#6a4ce2", ["CADC-Douro", "CADC-Tagus", "CADC-Guadiana",
                                                      "CADC-Minho", "CADC-Lima"]),
    ("Other commissions",                 "#ec4647", ["EE-RU", "FI-SE", "FI-RU", "CIPEL", "CIPAIS"]),
]
# When a reach falls in two groups (e.g. the Meuse joins the Rhine delta in
# HydroRIVERS), the more specific group wins: everything before the two large
# whole-river commissions.
PRIORITY = ["Meuse (IMC)", "Scheldt (ISC)", "Elbe (ICPE)", "Oder (ICPO)",
            "Albufeira Convention (ES-PT)", "Other commissions",
            "Danube (ICPDR, with ISRBC)", "Rhine (ICPR, with IKSMS and IGKB)"]

# Label text per commission, and an offset (km east, km north) from its marker
# so labels in dense areas do not overlap; a thin leader line joins them.
LABELS = {
    "ICPR": ("ICPR\nRhine", (110, 60)), "IKSMS": ("IKSMS\nMoselle-Saar", (-150, -40)),
    "IGKB": ("IGKB\nLake Constance", (90, 40)), "ICPDR": ("ICPDR\nDanube", (60, 90)),
    "ISRBC": ("ISRBC\nSava", (-60, -110)), "ICPE": ("ICPE\nElbe", (-40, 110)),
    "ICPO": ("ICPO\nOder", (110, 30)), "IMC": ("IMC\nMeuse", (60, 110)),
    "ISC": ("ISC\nScheldt", (-150, 70)), "CADC-Douro": ("Douro", (0, 70)),
    "CADC-Tagus": ("Tagus", (0, 70)), "CADC-Guadiana": ("Guadiana", (0, -70)),
    "CADC-Minho": ("Minho", (-60, 70)), "CADC-Lima": ("Lima", (-110, -10)),
    "EE-RU": ("EE-RU\nNarva / Peipsi", (110, -60)), "FI-SE": ("FI-SE\nTorne", (-120, 40)),
    "FI-RU": ("FI-RU\nVuoksi", (110, 40)), "CIPEL": ("CIPEL\nLake Geneva", (-140, -30)),
    "CIPAIS": ("CIPAIS\nL. Maggiore & Lugano", (80, -90)),
}
HALO = [pe.withStroke(linewidth=2.5, foreground="white")]

# Basin shading: share of the basin's river length covered by any commission.
# Classes (lower bound exclusive, upper inclusive); share = 0 keeps LAND.
# One slate hue, light -> dark, distinct from every commission colour.
SHARE_BINS = [(0.0, 0.25, "#dbe1e8"), (0.25, 0.5, "#b7c1ce"),
              (0.5, 0.75, "#8d9bae"), (0.75, 1.0, "#62738b")]
BASIN_EDGE = "#ffffff"
CONTEXT_RIVER_ON_BASINS = "#a3adb9"   # a little darker, so it stays visible on shaded basins


def reach_groups(rv, member):
    """Colour group of every reach (None = no commission), applying PRIORITY."""
    by_name = {name: (colour, abbrevs) for name, colour, abbrevs in GROUPS}
    group = np.full(len(rv), None, dtype=object)
    for name in PRIORITY:
        inside = np.zeros(len(rv), bool)
        for a in by_name[name][1]:
            if a in member:
                inside |= member[a][0]
        group[inside & (group == None)] = name  # noqa: E711
    return group


def basin_commission_shares(rv, group, basin_map, basins05):
    """Share of each level-5 basin's river length covered by any commission
    (as basin_commission_share in 02, but for every basin). Returns basins05
    with a 'share' column (0 for basins with rivers but no coverage, NaN for
    basins without any HydroRIVERS reach)."""
    rv_basin = pd.Series(rv["HYBAS_L12"].astype(np.int64).values).map(basin_map).values
    length_km = rv.geometry.length.values / 1000
    df = pd.DataFrame({"basin": rv_basin, "len": length_km,
                       "com_len": length_km * (group != None)})  # noqa: E711
    s = df.dropna(subset=["basin"]).groupby("basin")[["len", "com_len"]].sum()
    share = (s["com_len"] / s["len"]).rename("share")
    share.index = share.index.astype(np.int64)
    out = basins05.merge(share, left_on="HYBAS_ID", right_index=True, how="left")
    return out


def share_colour(x):
    if not np.isfinite(x) or x <= 0:
        return None
    for lo, hi, col in SHARE_BINS:
        if lo < x <= hi + 1e-9:
            return col
    return SHARE_BINS[-1][2]


def draw(rv, group, countries, borders, coast, com, extent, out, title, label_set, basins=None):
    x0, x1, y0, y1 = extent
    fig, ax = plt.subplots(figsize=(12.5, 9.5 * (y1 - y0) / (x1 - x0) + 0.8), dpi=200)
    countries.plot(ax=ax, color=LAND, edgecolor=LAND_EDGE, linewidth=0.6, zorder=1)
    if basins is not None:
        # Fill by commission share (unshaded = no coverage), then outline every basin.
        cols = basins["share"].map(share_colour)
        shaded = basins[cols.notna()]
        if len(shaded):
            shaded.plot(ax=ax, color=cols[cols.notna()].values, linewidth=0, zorder=1.4)
        basins.boundary.plot(ax=ax, color=BASIN_EDGE, linewidth=0.35, zorder=1.5)
    ctx = rv[(group == None) & (rv["ORD_STRA"] >= CONTEXT_MIN_ORDER)]  # noqa: E711
    if len(ctx):
        ctx.plot(ax=ax, color=CONTEXT_RIVER if basins is None else CONTEXT_RIVER_ON_BASINS,
                 linewidth=0.4, zorder=2)
    for name, colour, _ in GROUPS:
        sel = rv[(group == name) & (rv["ORD_STRA"] >= MIN_ORDER)]
        if len(sel):
            sel.plot(ax=ax, color=colour, linewidth=0.35 + 0.3 * (sel["ORD_STRA"].clip(3, 9) - 3), zorder=3)
    gpd.GeoSeries([borders], crs=C.WORK_CRS).plot(ax=ax, color=INK, linewidth=0.7, linestyle=(0, (4, 2)), zorder=4)

    tr = pyproj.Transformer.from_crs(C.WGS84, C.WORK_CRS, always_xy=True)
    for _, c in com.iterrows():
        if c["abbrev"] not in label_set:
            continue
        x, y = tr.transform(c["marker_lon"], c["marker_lat"])
        if not (x0 <= x <= x1 and y0 <= y <= y1):
            continue
        text, (dx, dy) = LABELS.get(c["abbrev"], (c["abbrev"], (60, 60)))
        # Keep the label inside the frame (5% margin), whatever the offset.
        tx = min(max(x + dx * 1000, x0 + 0.05 * (x1 - x0)), x1 - 0.05 * (x1 - x0))
        ty = min(max(y + dy * 1000, y0 + 0.04 * (y1 - y0)), y1 - 0.04 * (y1 - y0))
        ax.plot(x, y, "o", ms=3.5, color=INK, zorder=6)
        ax.annotate(text, (x, y), xytext=(tx, ty), fontsize=7, color=INK,
                    ha="center", va="center", zorder=7, path_effects=HALO,
                    arrowprops=dict(arrowstyle="-", color=INK_2, linewidth=0.6, shrinkA=2, shrinkB=2))

    handles = [Line2D([], [], color=colour, linewidth=2.2, label=name) for name, colour, _ in GROUPS]
    handles += [Line2D([], [], color=CONTEXT_RIVER if basins is None else CONTEXT_RIVER_ON_BASINS,
                       linewidth=1.2, label="Other rivers (order ≥ 5)"),
                Line2D([], [], color=INK, linewidth=0.9, linestyle=(0, (4, 2)), label="International land border"),
                Line2D([], [], color=INK, marker="o", ms=4, linewidth=0, label="Commission marker (main stem)")]
    # Legend outside the map, so it never covers rivers or labels.
    leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=7, frameon=False,
                    title="River commission", title_fontsize=7.5, alignment="left")
    if basins is not None:
        ax.add_artist(leg)
        bh = [Patch(facecolor=LAND, edgecolor="#bbbbbb", linewidth=0.5, label="0 (no coverage)")]
        bh += [Patch(facecolor=col, edgecolor="#bbbbbb", linewidth=0.5,
                     label=f"{int(lo * 100)}–{int(hi * 100)}%") for lo, hi, col in SHARE_BINS]
        ax.legend(handles=bh, loc="upper left", bbox_to_anchor=(1.01, 0.42), fontsize=7, frameon=False,
                  title="Level-5 basin: share of river\nlength covered by a commission",
                  title_fontsize=7.5, alignment="left")
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(""); ax.set_ylabel("")
    for s in ax.spines.values():
        s.set_color("#cccccc")
    ax.set_title(title, fontsize=11, color=INK, loc="left", pad=18)
    sub = (f"Reaches covered by each commission (HydroRIVERS, Strahler order ≥ {MIN_ORDER}); "
           "assignment as in 02_build_panel.py")
    if basins is not None:
        sub += "; HydroBASINS level-5 basins shaded by commission coverage"
    ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=7.5, color=INK_2, va="bottom")
    # Scale bar: 200 km (Europe) or 100 km (close-up).
    sb = 200_000 if (x1 - x0) > 1_500_000 else 100_000
    bx, by = x0 + 0.04 * (x1 - x0), y0 + 0.04 * (y1 - y0)
    ax.plot([bx, bx + sb], [by, by], color=INK, linewidth=2, zorder=8)
    ax.text(bx + sb / 2, by + 0.012 * (y1 - y0), f"{sb // 1000:,} km", ha="center", fontsize=7, color=INK)
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote {out}")


def main():
    C.MAP_DIR.mkdir(parents=True, exist_ok=True)
    countries, borders, coast = bp.load_countries()
    rv = bp.load_rivers()
    member = bp.commission_membership(rv)
    group = reach_groups(rv, member)
    com = pd.read_csv(C.RIVER_COMMISSIONS_CSV)
    n = pd.Series(group[group != None]).value_counts()  # noqa: E711
    print("Reaches per colour group:\n" + n.to_string())

    tr = pyproj.Transformer.from_crs(C.WGS84, C.WORK_CRS, always_xy=True)
    ex = tr.transform_bounds(-10.5, 36.0, 32.0, 69.0)          # Europe, all commissions
    draw(rv, group, countries, borders, coast, com, (ex[0], ex[2], ex[1], ex[3]),
         C.MAP_DIR / "river_commissions.png", "International river commissions", set(com["abbrev"]))
    cx = tr.transform_bounds(2.0, 45.3, 12.5, 52.6)            # Rhine / Meuse / Scheldt / Alps
    draw(rv, group, countries, borders, coast, com, (cx[0], cx[2], cx[1], cx[3]),
         C.MAP_DIR / "river_commissions_central.png",
         "International river commissions: Rhine, Meuse, Scheldt and the Alpine lakes", set(com["abbrev"]))

    if "--no-basins" in sys.argv:
        return
    basin_map, basins05 = bp.load_basins()
    basins = basin_commission_shares(rv, group, basin_map, basins05)
    has = basins["share"].notna()
    print(f"Level-5 basins: {len(basins)}; with rivers {has.sum()}; with any commission coverage "
          f"{(basins['share'] > 0).sum()}; fully covered (>= 99%) {(basins['share'] >= 0.99).sum()}")
    # Draw only basins that touch the map frame (faster, and nothing outside matters).
    for ext, fname, title in [
            (ex, "river_commissions_basins.png", "International river commissions and level-5 basins"),
            (cx, "river_commissions_basins_central.png",
             "International river commissions and level-5 basins: Rhine, Meuse, Scheldt and the Alpine lakes")]:
        b = basins.cx[ext[0]:ext[2], ext[1]:ext[3]]
        draw(rv, group, countries, borders, coast, com, (ext[0], ext[2], ext[1], ext[3]),
             C.MAP_DIR / fname, title, set(com["abbrev"]), basins=b)


if __name__ == "__main__":
    main()
