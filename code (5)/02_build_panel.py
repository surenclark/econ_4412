"""
02_build_panel.py -- Build the regression panel (one row per facility x pollutant x year).

Run on the login node:
    python code/02_build_panel.py

What it does
------------
 1. Loads E-PRTR, keeps direct releases to WATER, and detects the year range
    in the file (years before config.MIN_YEAR are dropped).
 2. Gives each facility one location: its most common reported coordinates,
    converted from the CRS each national report declares to EPSG:3035.
 3. Snaps each facility to the nearest HydroRIVERS reach (within SNAP_TOL_KM,
    Strahler order >= SNAP_MIN_ORDER) and traces the river downstream.
 4. For every facility, in parallel over N_CORES processes, computes:
      - along-river distance to the first international border event (a
        genuine crossing, or the start of a stretch of at least
        BOUNDARY_MIN_RUN_KM where the river forms the border), whether the
        facility itself sits on such a boundary stretch, and which country
        the water reaches first;
      - whether the river reaches the sea within SEA_WINDOW_KM;
      - total and domestic population within POP_BUFFER_KM of the river
        along the first POP_WINDOW_KM downstream (N = total), and foreign
        population within POP_BUFFER_KM of the river from the first border
        event to POP_WINDOW_KM (phi = foreign / total, the continuous
        foreign share; 0 if no border event within POP_WINDOW_KM).
 5. Adds straight-line distance to the nearest land border and to the coast,
    river size, basin IDs, facility size, GDP per capita and SDG 6.3.1.
 6. Builds the panel: every facility-pollutant pair reported to water at
    least once, crossed with every year the facility appears in the register;
    releases are 0 in years with no report.

Outputs (in output/)
--------------------
    panel.csv               one row per facility x pollutant x year, all covariates
    facilities.csv          one row per facility (geography and covariates)
    dropped_facilities.csv  water-reporting facilities removed, with the reason
    downstream_paths.gpkg   traced river paths (used by 03_maps.py)
    classification_changes.csv  facilities whose Cross / cross_type changed
                            relative to the previous run (only if a previous
                            facilities.csv existed)

The regression script chooses which columns enter each of the seven models.
"""

import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import rasterio
import rasterio.mask
import shapely
from shapely.geometry import LineString, Point
from shapely.ops import substring

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)

# Spacing of the points used to classify where a river path is (inside the
# home country, inside the border buffer, inside another country). Smaller =
# more precise but slower. 100 m is well below the 500 m border buffer.
SAMPLE_STEP_M = 100

T0 = time.time()


def _coord_fn(transformer):
    """Wrap a pyproj Transformer for shapely.transform (which passes an (n, 2) array of x, y)."""
    def f(xy):
        x, y = transformer.transform(xy[:, 0], xy[:, 1])
        return np.column_stack([x, y])
    return f


def say(msg):
    """Print a timestamped progress message (flushed so it shows up in logs)."""
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


# =============================================================================
# 1. LOADERS
# =============================================================================

def load_converted():
    """Read the E-PRTR source selected in config.py, as converted by 02a_convert.py.

    Returns (facility-year table, water releases by facility-pollutant-year,
    facility table with employee counts, years). Column names are mapped to the
    names used below (FacilityID, CountryCode, Lat, Long, PollutantCode).
    """
    src = C.converted_dir()
    files = {k: src / f"{k}.csv" for k in ["facility_years", "water_releases", "facilities"]}
    missing = [f.name for f in files.values() if not f.exists()]
    if missing:
        sys.exit(f"Converted files for EPRTR_SOURCE = '{C.EPRTR_SOURCE}' not found in {src} "
                 f"({', '.join(missing)}). Run: python code/02a_convert.py")
    say(f"E-PRTR source: {C.EPRTR_SOURCE} (converted files in {src})")
    ids = {"facility_id": str}
    fr = pd.read_csv(files["facility_years"], dtype=ids)
    rel = pd.read_csv(files["water_releases"], dtype=ids)
    emp = pd.read_csv(files["facilities"], dtype=ids)
    for name, df in [("facility_years", fr), ("water_releases", rel), ("facilities", emp)]:
        say(f"Loaded {name}.csv: {len(df):,} rows")

    years_in_file = sorted(fr["year"].dropna().astype(int).unique())
    years = [y for y in years_in_file if C.MIN_YEAR is None or y >= C.MIN_YEAR]
    say(f"Years in source: {years_in_file[0]}-{years_in_file[-1]}; using {years[0]}-{years[-1]} "
        f"({len(years)} years)")
    fr = fr[fr["year"].isin(years)].rename(columns={
        "facility_id": "FacilityID", "country": "CountryCode", "lat": "Lat", "lon": "Long"})
    rel = rel[rel["year"].isin(years)].rename(columns={"facility_id": "FacilityID", "pollutant": "PollutantCode"})
    emp = emp.rename(columns={"facility_id": "FacilityID"})
    say(f"Water releases in sample years: {len(rel):,} facility-pollutant-year reports, "
        f"{rel['FacilityID'].nunique():,} facilities, {rel['PollutantCode'].nunique()} pollutants")
    return fr, rel, emp, years


def modal_location(fr):
    """One location per facility: its most common reported (lat, lon, CRS).

    Coordinates are rounded to 6 decimals (~0.1 m) before counting so that
    tiny formatting differences don't split the mode. Ties go to the most
    recent year. Each location is then converted from its declared CRS
    (EPSG:4326 or EPSG:4258) to EPSG:3035; ETRS89 and WGS 84 differ by less
    than a metre in this period, but each is converted with its own CRS.
    """
    f = fr[["FacilityID", "year", "Lat", "Long", "crs"]].copy()
    f["valid"] = f["Lat"].notna() & f["Long"].notna() & ~((f["Lat"] == 0) & (f["Long"] == 0))
    f = f[f["valid"]]
    f["lat_r"] = f["Lat"].round(6)
    f["lon_r"] = f["Long"].round(6)
    counts = (f.groupby(["FacilityID", "lat_r", "lon_r", "crs"])
                .agg(n=("year", "size"), last_year=("year", "max")).reset_index()
                .sort_values(["FacilityID", "n", "last_year"], ascending=[True, False, False]))
    loc = counts.drop_duplicates("FacilityID")[["FacilityID", "lat_r", "lon_r", "crs"]]
    loc = loc.rename(columns={"lat_r": "lat", "lon_r": "lon"})

    loc["x_3035"] = np.nan
    loc["y_3035"] = np.nan
    for crs, idx in loc.groupby("crs").groups.items():
        tr = pyproj.Transformer.from_crs(crs, C.WORK_CRS, always_xy=True)
        x, y = tr.transform(loc.loc[idx, "lon"].values, loc.loc[idx, "lat"].values)
        loc.loc[idx, "x_3035"] = x
        loc.loc[idx, "y_3035"] = y
    return loc


def load_countries():
    """GISCO country polygons (EPSG:3035), clipped to a generous box around Europe.

    Returns (countries GeoDataFrame, land-border lines, coastline lines).
    Land borders are polygon edges shared with another country; coastline is
    the remaining edge, excluding the artificial edge created by clipping.
    """
    path = C.find_file(C.MISC_DIR, ["CNTR_RG_01M_2024_3035.gpkg"])
    cn = gpd.read_file(path)
    cn = cn.set_crs(C.WORK_CRS, allow_override=True) if cn.crs is None else cn.to_crs(C.WORK_CRS)
    say(f"Loaded GISCO country polygons: {len(cn)} countries")
    cn = C.merge_microstates(cn)
    say(f"Merged microstates into neighbours: {C.MERGE_INTO_NEIGHBOUR}")

    # Clip box: Europe plus a wide margin (so no facility is near the clip edge).
    clip_ll = shapely.box(-35, 25, 75, 78)
    clip = shapely.transform(shapely.segmentize(clip_ll, 0.5),
                             _coord_fn(pyproj.Transformer.from_crs(C.WGS84, C.WORK_CRS, always_xy=True)))
    cn = cn[cn.intersects(clip)].copy()
    cn["geometry"] = cn.geometry.intersection(clip).buffer(0)
    cn = cn[~cn.geometry.is_empty].reset_index(drop=True)

    # Shared edges = land borders. A 50 m tolerance absorbs tiny topology gaps.
    borders, coasts = [], []
    tree = shapely.STRtree(cn.geometry.values)
    clip_edge = clip.boundary.buffer(1000)
    for i, geom in enumerate(cn.geometry.values):
        nb = [j for j in tree.query(geom, predicate="intersects") if j != i]
        bnd = geom.boundary
        if nb:
            others = shapely.union_all(cn.geometry.values[nb]).buffer(50)
            borders.append(bnd.intersection(others))
            coasts.append(bnd.difference(others).difference(clip_edge))
        else:
            coasts.append(bnd.difference(clip_edge))
    border_lines = shapely.line_merge(shapely.union_all([b for b in borders if not b.is_empty]))
    coast_lines = shapely.union_all([c for c in coasts if not c.is_empty])
    say("Built land-border and coastline lines from country polygons")
    return cn, border_lines, coast_lines


def read_hydro_shapefile(stem, columns, bbox_ll=None):
    """Read a HydroSHEDS shapefile from its folder, or from the HydroBASINS zip."""
    for folder in (C.HYDRO_DIR, C.MISC_DIR):
        p = Path(folder) / f"{stem}.shp"
        if p.exists():
            return gpd.read_file(p, columns=columns, bbox=bbox_ll)
        z = C.find_file(folder, ["hybas_eu_lev01-12_v1c.zip"]) if stem.startswith("hybas") else None
        if z is not None:
            return gpd.read_file(f"zip://{z}!{stem}.shp", columns=columns, bbox=bbox_ll)
    sys.exit(f"Could not find {stem}.shp")


def load_rivers():
    """HydroRIVERS reaches in EPSG:3035, each oriented upstream -> downstream."""
    cols = ["HYRIV_ID", "NEXT_DOWN", "MAIN_RIV", "UPLAND_SKM", "ENDORHEIC",
            "DIS_AV_CMS", "ORD_STRA", "HYBAS_L12"]
    bbox = (C.EUROPE_BBOX["lon_min"] - 5, C.EUROPE_BBOX["lat_min"] - 5,
            C.EUROPE_BBOX["lon_max"] + 5, C.EUROPE_BBOX["lat_max"] + 5)
    rv = read_hydro_shapefile("HydroRIVERS_v10_eu", cols, bbox_ll=bbox)
    rv = rv.to_crs(C.WORK_CRS).reset_index(drop=True)          # HydroRIVERS is WGS 84
    rv["geometry"] = shapely.line_merge(rv.geometry.values)    # MultiLineString -> LineString where possible
    say(f"Loaded HydroRIVERS: {len(rv):,} reaches")

    # Orientation. Each reach must run upstream -> downstream so that distances
    # along the path are measured in the direction of flow. A reach is
    # reversed if its first vertex is closer to the next-downstream reach than
    # its last vertex is; reaches with no downstream neighbour are checked
    # against one of their upstream neighbours instead.
    geoms = rv.geometry.values
    id_to_idx = pd.Series(np.arange(len(rv)), index=rv["HYRIV_ID"].values)
    next_idx = rv["NEXT_DOWN"].map(id_to_idx).fillna(-1).astype(int).values
    first = shapely.get_point(geoms, 0)
    last = shapely.get_point(geoms, -1)
    reverse = np.zeros(len(rv), bool)

    has_next = next_idx >= 0
    nxt = geoms[next_idx[has_next]]
    reverse[has_next] = shapely.distance(first[has_next], nxt) < shapely.distance(last[has_next], nxt)

    up = (pd.DataFrame({"child": next_idx, "parent": np.arange(len(rv))})
            .query("child >= 0").drop_duplicates("child").set_index("child")["parent"])
    no_next = np.where(~has_next)[0]
    with_up = no_next[np.isin(no_next, up.index)]
    upg = geoms[up.loc[with_up].values]
    reverse[with_up] = shapely.distance(last[with_up], upg) < shapely.distance(first[with_up], upg)

    rv.loc[reverse, "geometry"] = shapely.reverse(geoms[reverse])
    say(f"Oriented reaches downstream ({reverse.sum():,} reversed)")
    rv["next_idx"] = next_idx
    return rv


def load_basins():
    """HydroBASINS: map level-12 IDs to level-5 basin IDs via the nested Pfafstetter
    code; also return the level-5 polygons (EPSG:3035) for basin characteristics."""
    b12 = read_hydro_shapefile("hybas_eu_lev12_v1c", ["HYBAS_ID", "PFAF_ID"])
    b05 = read_hydro_shapefile("hybas_eu_lev05_v1c", ["HYBAS_ID", "PFAF_ID"])
    pf5_to_id = dict(zip(b05["PFAF_ID"].astype(np.int64).astype(str), b05["HYBAS_ID"].astype(np.int64)))
    b12["pf5"] = b12["PFAF_ID"].astype(np.int64).astype(str).str[:5]
    out = dict(zip(b12["HYBAS_ID"].astype(np.int64), b12["pf5"].map(pf5_to_id)))
    b05 = b05.to_crs(C.WORK_CRS)
    b05["HYBAS_ID"] = b05["HYBAS_ID"].astype(np.int64)
    say(f"Loaded HydroBASINS: {len(b12):,} level-12 and {len(b05)} level-5 basins")
    return out, b05[["HYBAS_ID", "geometry"]]


def load_gdp(years):
    """GDP per capita (PPP, constant $) at GDP_YEAR, by ISO3. Falls back to the nearest available year."""
    p = C.find_file(C.MISC_DIR, ["API_NY.GDP.PCAP.PP.KD*.csv"])
    g = pd.read_csv(p, skiprows=4)
    target = C.GDP_YEAR if C.GDP_YEAR is not None else years[0]
    ycols = [c for c in g.columns if str(c).isdigit()]
    out = {}
    for _, row in g.iterrows():
        vals = row[ycols].astype(float).dropna()
        if len(vals):
            yr = min(vals.index, key=lambda y: (abs(int(y) - target), int(y)))
            out[row["Country Code"]] = (float(vals[yr]), int(yr))
    say(f"Loaded World Bank GDP per capita (target year {target}) for {len(out)} countries")
    return out


# SDG files name countries in full; these spellings differ from GISCO's NAME_ENGL.
SDG_NAME_TO_ISO3 = {
    "United Kingdom of Great Britain and Northern Ireland": "GBR", "Türkiye": "TUR",
    "Republic of Moldova": "MDA", "Russian Federation": "RUS", "Czechia": "CZE",
    "North Macedonia": "MKD", "Bosnia and Herzegovina": "BIH", "Netherlands (Kingdom of the)": "NLD",
    "Kosovo": "XKX",
}


def load_sdg(countries):
    p = C.find_file(C.MISC_DIR, ["sdg6data_download*.csv"])
    s = pd.read_csv(p, low_memory=False)
    s = s[(s["SeriesCode"] == C.SDG_SERIES) & (s["TimePeriod"] == C.SDG_YEAR) & (s["Location"].isna())]
    name_to_iso = dict(zip(countries["NAME_ENGL"], countries["ISO3_CODE"]))
    name_to_iso.update(SDG_NAME_TO_ISO3)
    s["iso3"] = s["GeoAreaName"].map(name_to_iso)
    out = s.dropna(subset=["iso3"]).drop_duplicates("iso3").set_index("iso3")["Value"].astype(float).to_dict()
    say(f"Loaded SDG 6.3.1 ({C.SDG_SERIES}, {C.SDG_YEAR}) for {len(out)} countries")
    return out


# =============================================================================
# 1b. RIVER-SYSTEM AND BASIN CHARACTERISTICS (test 6 of 04e_basin_diagnostics.R)
# =============================================================================

def _upstream_set(next_idx, start):
    """Indices of all reaches upstream of reach `start` (inclusive)."""
    order = np.argsort(next_idx, kind="stable")
    sorted_next = next_idx[order]
    seen = np.zeros(len(next_idx), bool)
    stack = [start]
    seen[start] = True
    while stack:
        r = stack.pop()
        lo, hi = np.searchsorted(sorted_next, [r, r + 1])
        for c in order[lo:hi]:
            if not seen[c]:
                seen[c] = True
                stack.append(c)
    return seen


def commission_membership(rv, facility_reaches=None):
    """Reaches covered by each river commission in RIVER_COMMISSIONS_CSV.

    Each commission's marker snaps to the largest-discharge reach within
    MARKER_SEARCH_KM; scope "system" covers every reach with that reach's outlet
    (MAIN_RIV), scope "upstream" every reach upstream of it. Logs the snapped
    discharge and warns if it is more than MARKER_Q_TOLERANCE off the expected
    value. Returns {abbrev: (bool array over reaches, founding year)}.
    Also used by 03c_map_commissions.py, so the map shows exactly this assignment.
    """
    com = pd.read_csv(C.RIVER_COMMISSIONS_CSV)
    tr = pyproj.Transformer.from_crs(C.WGS84, C.WORK_CRS, always_xy=True)
    rtree = shapely.STRtree(rv.geometry.values)
    q_all = rv["DIS_AV_CMS"].values
    main_riv = rv["MAIN_RIV"].values
    next_idx = rv["next_idx"].values
    member = {}
    for _, c in com.iterrows():
        x, y = tr.transform(c["marker_lon"], c["marker_lat"])
        cand = rtree.query(shapely.Point(x, y), predicate="dwithin", distance=C.MARKER_SEARCH_KM * 1000)
        if len(cand) == 0:
            say(f"  WARNING {c['abbrev']}: no river within {C.MARKER_SEARCH_KM} km of the marker "
                f"({c['marker_place']}); commission not assigned")
            continue
        m = cand[np.argmax(q_all[cand])]
        q, ratio = q_all[m], q_all[m] / c["expected_q_cms"]
        flag = "" if 1 / C.MARKER_Q_TOLERANCE <= ratio <= C.MARKER_Q_TOLERANCE else \
            "   <-- WARNING: discharge far from expected; check the marker"
        if c["scope"] == "system":
            inside = main_riv == main_riv[m]
        elif c["scope"] == "upstream":
            inside = _upstream_set(next_idx, m)
        else:
            sys.exit(f"river_commissions.csv: unknown scope '{c['scope']}' for {c['abbrev']}")
        member[c["abbrev"]] = (inside, int(c["founded"]))
        n_fac = f", {int(inside[facility_reaches].sum()):,} panel facilities" if facility_reaches is not None else ""
        say(f"  {c['abbrev']:<14} marker on reach {rv['HYRIV_ID'].values[m]} "
            f"(discharge {q:,.0f} m3/s, expected ~{c['expected_q_cms']:,}); "
            f"{int(inside.sum()):,} reaches{n_fac}{flag}")
    return member


def basin_characteristics(rv, fac, basin_map, basins05, countries, gdp, fr):
    """River-commission membership, international status, economy and industrial
    mix, at the facility / river-system level and the level-5 basin level.

    Facility level (from the facility's snapped reach):
      commission            ';'-joined abbreviations of the commissions covering it
      commission_any        1 if any commission covers it
      commission_founded    earliest founding year among them (panel: commission_active)
      system_international  1 if its river system (MAIN_RIV) has >= INTL_MIN_RIVER_KM
                            of river in at least two countries
    Level-5 basin (basin_*; written to BASIN_CHAR_CSV, one row per basin):
      basin_commission_share  share of the basin's river length covered by a commission
      basin_intl_system_share share of its river length in international river systems
      basin_international     1 if the basin itself has >= INTL_MIN_RIVER_KM of river
                              in at least two countries
      basin_area_km2, basin_pop, basin_log_pop_density (GHSL people per km2)
      basin_log_gdp           log GDP per capita, population-weighted over the
                              countries the basin spans (World Bank, GDP_YEAR)
      basin_n_facilities, basin_log_fac_density (panel facilities per 1,000 km2)
      basin_share_<sector>    sector shares of the basin's panel facilities
                              (E-PRTR Annex I sector of the main activity)
    The industrial-mix variables use the facilities in this panel (those
    reporting releases to water), not every industrial site in the basin.
    """
    say("Basin characteristics: commissions, international status, economy, industry ...")
    rv_len = rv.geometry.length.values / 1000
    rv_basin = pd.Series(rv["HYBAS_L12"].astype(np.int64).values).map(basin_map).values
    main_riv = rv["MAIN_RIV"].values
    next_idx = rv["next_idx"].values
    panel_basins = set(fac["basin_l5"].dropna().astype(np.int64))
    rel_mask = np.isin(main_riv, fac["MAIN_RIV"].unique()) | np.isin(rv_basin, list(panel_basins))

    # --- Country of every relevant reach (by its midpoint) -------------------
    mid = shapely.line_interpolate_point(rv.geometry.values[rel_mask], 0.5, normalized=True)
    tree = shapely.STRtree(countries.geometry.values)
    pi, ci = tree.query(mid, predicate="within")
    reach_cty = np.full(rel_mask.sum(), None, dtype=object)
    reach_cty[pi] = countries["CNTR_ID"].values[ci]
    R = pd.DataFrame({"idx": np.where(rel_mask)[0], "main_riv": main_riv[rel_mask],
                      "basin_l5": rv_basin[rel_mask], "len_km": rv_len[rel_mask], "country": reach_cty})

    def n_countries(df, key):
        km = df.dropna(subset=["country"]).groupby([key, "country"])["len_km"].sum()
        return (km >= C.INTL_MIN_RIVER_KM).groupby(level=0).sum()
    sys_n = n_countries(R, "main_riv")
    bas_n = n_countries(R, "basin_l5")
    R["system_international"] = R["main_riv"].map(sys_n).fillna(0).ge(2).astype(int)

    # --- Commission membership of every relevant reach -----------------------
    member = commission_membership(rv, fac["reach_i"].values)
    any_com = np.zeros(len(rv), bool)
    for inside, _ in member.values():
        any_com |= inside
    R["commission_any"] = any_com[R["idx"].values].astype(int)

    # --- Facility level --------------------------------------------------------
    ri = fac["reach_i"].values
    names = [";".join(k for k, (inside, _) in member.items() if inside[r]) for r in ri]
    founded = [min([f for k, (inside, f) in member.items() if inside[r]], default=np.nan) for r in ri]
    out = pd.DataFrame({"FacilityID": fac["FacilityID"].values,
                        "commission": [n if n else "none" for n in names],
                        "commission_any": any_com[ri].astype(int),
                        "commission_founded": founded,
                        "system_international": fac["MAIN_RIV"].map(sys_n).fillna(0).ge(2).astype(int).values})

    # --- Level-5 basin: river-length shares and international status ----------
    Rb = R.dropna(subset=["basin_l5"])
    B = (Rb.assign(cl=Rb["len_km"] * Rb["commission_any"], il=Rb["len_km"] * Rb["system_international"])
           .groupby("basin_l5")[["len_km", "cl", "il"]].sum())
    B["basin_commission_share"] = B["cl"] / B["len_km"]
    B["basin_intl_system_share"] = B["il"] / B["len_km"]
    B["basin_international"] = pd.Series(B.index.map(bas_n), index=B.index).fillna(0).ge(2).astype(int)
    B = B[B.index.isin(panel_basins)].drop(columns=["len_km", "cl", "il"])
    B.index = B.index.astype(np.int64)

    # --- Level-5 basin: area, population, population-weighted GDP ------------
    poly = basins05[basins05["HYBAS_ID"].isin(panel_basins)]
    pieces = gpd.overlay(poly, countries[["CNTR_ID", "ISO3_CODE", "geometry"]], how="intersection",
                         keep_geom_type=True)
    pieces["pop"] = [_pop_sum(g) for g in pieces.geometry.values]
    pieces["gdp"] = pieces["ISO3_CODE"].map(lambda i: gdp.get(i, (np.nan, np.nan))[0])
    g_ok = pieces.dropna(subset=["gdp"])
    econ = pd.DataFrame({
        "basin_area_km2": poly.set_index("HYBAS_ID").geometry.area / 1e6,
        "basin_pop": pieces.groupby("HYBAS_ID")["pop"].sum(),
        "basin_log_gdp": np.log((g_ok["pop"] * g_ok["gdp"]).groupby(g_ok["HYBAS_ID"]).sum()
                                / g_ok.groupby("HYBAS_ID")["pop"].sum()),
    })
    econ["basin_log_pop_density"] = np.log1p(econ["basin_pop"] / econ["basin_area_km2"])

    # --- Level-5 basin: industrial mix of the panel's facilities --------------
    act = (fr.groupby("FacilityID")["activity"].agg(lambda a: a.mode().iloc[0] if a.notna().any() else None))
    sector = fac["FacilityID"].map(act).str.extract(r"^(\d+)")[0].astype(float)
    ind = pd.DataFrame({"basin_l5": fac["basin_l5"].values, "sector": sector.map(C.SECTOR_NAMES).fillna("unknown")})
    shares = pd.crosstab(ind["basin_l5"], ind["sector"], normalize="index").add_prefix("basin_share_")
    for nm in C.SECTOR_NAMES.values():
        if f"basin_share_{nm}" not in shares:
            shares[f"basin_share_{nm}"] = 0.0
    shares["basin_n_facilities"] = ind.groupby("basin_l5").size()
    shares.index = shares.index.astype(np.int64)

    basin = B.join(econ, how="outer").join(shares, how="outer")
    basin["basin_log_fac_density"] = np.log(basin["basin_n_facilities"] / basin["basin_area_km2"] * 1000)
    basin.index.name = "basin_l5"
    basin = basin.reset_index()
    basin.to_csv(C.BASIN_CHAR_CSV, index=False)
    say(f"Wrote {C.BASIN_CHAR_CSV.name}: {len(basin)} basins; facilities covered by a commission: "
        f"{int(out['commission_any'].sum()):,} of {len(out):,}; in international river systems: "
        f"{int(out['system_international'].sum()):,}; international level-5 basins: "
        f"{int(basin['basin_international'].sum())} of {len(basin)}")
    return out, basin


# =============================================================================
# 2. PER-FACILITY GEOGRAPHY (runs in worker processes)
# =============================================================================
# The large objects below are set in the parent process before the worker pool
# is created; with the "fork" start method each worker shares them read-only.
G = {}


def _sample(line, step=SAMPLE_STEP_M):
    """Points every `step` metres along a line, with their distance along it."""
    n = max(int(np.ceil(line.length / step)), 1)
    d = np.linspace(0, line.length, n + 1)
    return shapely.line_interpolate_point(line, d), d


def _country_of(points):
    """Index (into G['countries']) of the country containing each point; -1 if none (sea)."""
    out = np.full(len(points), -1)
    pi, ci = G["ctree"].query(points, predicate="within")
    out[pi] = ci
    return out


def _neighbour_country(geom, home_i):
    """Nearest country other than `home_i` to a geometry (for boundary rivers)."""
    cand = [c for c in G["ctree"].query(geom.buffer(2 * C.BOUNDARY_BUFFER_M), predicate="intersects")
            if c != home_i]
    if not cand:
        return -1
    return min(cand, key=lambda c: geom.distance(G["countries"].geometry.values[c]))


def _boundary_runs(in_band, dist):
    """Stretches of a sampled path that run along a border.

    in_band : bool array, True where the sample lies within BOUNDARY_BUFFER_M of a land border
    dist    : distance (m) of each sample along the path
    Returns a list of (start_m, end_m), in downstream order. Consecutive in-band
    samples belong to the same stretch unless more than BOUNDARY_GAP_M of
    out-of-band river separates them.
    """
    idx = np.flatnonzero(in_band)
    if len(idx) == 0:
        return []
    d = dist[idx]
    breaks = np.flatnonzero(np.diff(d) > C.BOUNDARY_GAP_M + SAMPLE_STEP_M)
    starts = np.r_[0, breaks + 1]
    ends = np.r_[breaks, len(d) - 1]
    return [(float(d[s]), float(d[e])) for s, e in zip(starts, ends)]


def _pop_sum(geom_3035):
    """Population inside a polygon (EPSG:3035), summed from the GHSL raster (Mollweide)."""
    if geom_3035.is_empty:
        return 0.0
    if "ras" not in G:
        G["ras"] = rasterio.open(G["pop_path"])
    g = shapely.transform(geom_3035, G["to_moll"])
    try:
        arr, _ = rasterio.mask.mask(G["ras"], [g], crop=True, filled=True, nodata=0)
    except ValueError:            # polygon does not overlap the raster
        return 0.0
    arr = arr[0]
    return float(arr[arr > 0].sum())


def trace_path(reach_i, snap_pt):
    """Downstream path from the snap point, up to TRACE_MAX_KM.

    Returns (path LineString, list of (reach index, start distance along path),
    terminal info dict).
    """
    geoms, nxt = G["rv_geom"], G["rv_next"]
    max_m = C.TRACE_MAX_KM * 1000
    g0 = geoms[reach_i]
    piece = substring(g0, g0.project(snap_pt), g0.length)
    coords = list(piece.coords) if piece.length > 0 else [snap_pt.coords[0]]
    reaches = [(reach_i, 0.0)]
    length = piece.length
    term = {"terminal": False, "sea": False, "dist_terminal_m": np.nan}
    cur = reach_i
    while length < max_m:
        n = nxt[cur]
        if n < 0:                                    # no downstream reach in the data
            if G["rv_nextdown"][cur] == 0:           # true outlet (sea or inland sink)
                term = {"terminal": True, "sea": G["rv_endo"][cur] == 0, "dist_terminal_m": length}
            break
        g = geoms[n]
        reaches.append((n, length))
        c = list(g.coords)
        coords.extend(c[1:] if np.allclose(c[0], coords[-1]) else c)
        length += g.length
        cur = n
    path = LineString(coords) if len(coords) > 1 else LineString([coords[0], coords[0]])
    if path.length > max_m:
        path = substring(path, 0, max_m)
    return path, reaches, term


def facility_geography(task):
    """Compute all river-based variables for one facility. `task` = (facility_id, reach index, x, y, home index)."""
    fid, reach_i, x, y, home_i = task
    snap_pt = G["rv_geom"][reach_i].interpolate(G["rv_geom"][reach_i].project(Point(x, y)))
    path, reaches, term = trace_path(reach_i, snap_pt)
    home_geom = G["countries"].geometry.values[home_i] if home_i >= 0 else None
    out = {"FacilityID": fid, "path_wkb": shapely.to_wkb(path), "path_len_km": path.length / 1000}

    # Sample the downstream path once; used for boundary stretches and crossings.
    pts, dist = _sample(path)
    ctry = _country_of(pts)
    in_buf = shapely.contains_xy(G["border_buf"], shapely.get_x(pts), shapely.get_y(pts))

    # --- (a) Boundary rivers --------------------------------------------------
    # Stretches of the path that run along a border for at least
    # BOUNDARY_MIN_RUN_KM (see config.py). Only the path DOWNSTREAM of the
    # snap point is used, so a reach that follows the border only upstream of
    # the facility does not count (upstream stretches carry none of its pollution).
    runs = _boundary_runs(in_buf, dist)
    out["boundary_run_km"] = max((e - s for s, e in runs), default=0.0) / 1000   # longest stretch (diagnostic)
    # A stretch qualifies if it is long enough, or (BOUNDARY_RUN_TO_END_COUNTS)
    # if it continues to the end of a path that stops before TRACE_MAX_KM.
    path_ends_early = path.length < C.TRACE_MAX_KM * 1000 - SAMPLE_STEP_M
    long_runs = [(s, e) for s, e in runs
                 if e - s >= C.BOUNDARY_MIN_RUN_KM * 1000
                 or (C.BOUNDARY_RUN_TO_END_COUNTS and path_ends_early and e >= dist[-1] - 1e-6)]
    out["boundary_run_start_km"] = long_runs[0][0] / 1000 if long_runs else np.nan
    out["boundary_river"] = int(bool(long_runs) and long_runs[0][0] <= C.BOUNDARY_GAP_M)
    cand = []   # (distance along path in m, type, country index)
    if long_runs:
        s, e = long_runs[0]
        neighbour = _neighbour_country(substring(path, s, e), home_i)
        if out["boundary_river"]:
            cand.append((0.0, "boundary_river", neighbour))
        elif C.BOUNDARY_DOWNSTREAM_COUNTS_AS_CROSSING:
            cand.append((s, "boundary_downstream", neighbour))

    # --- (b) Genuine crossings ------------------------------------------------
    # First point on the path that lies in another country AND outside the
    # border buffer (so small wiggles of the river across a border line, from
    # mismatched map scales, are not counted). The crossing distance is then
    # the last point where the path left the home country before that point.
    # Whichever event (boundary stretch or crossing) comes first downstream
    # sets cross_dist_km and cross_type.
    foreign = (ctry >= 0) & (ctry != home_i) & ~in_buf
    if foreign.any():
        k = int(np.argmax(foreign))
        d_k = dist[k]
        d_cross = d_k
        if home_geom is not None:
            hits = path.intersection(home_geom.boundary)
            hp = [path.project(p) for p in shapely.get_parts(shapely.extract_unique_points(hits))]
            before = [d for d in hp if d <= d_k]
            if before:
                d_cross = max(before)
        cand.append((d_cross, "crossing", int(ctry[k])))

    if cand:
        d, ctype, c_i = min(cand, key=lambda t: t[0])
        out["cross_dist_km"] = d / 1000
        out["cross_type"] = ctype
        out["cross_country"] = G["countries"]["CNTR_ID"].values[c_i] if c_i >= 0 else None
    else:
        out["cross_dist_km"] = np.nan
        out["cross_type"] = "none"
        out["cross_country"] = None

    # --- (c) Sea --------------------------------------------------------------
    out["reaches_sea"] = int(term["sea"])
    out["dist_sea_km"] = term["dist_terminal_m"] / 1000 if term["sea"] else np.nan

    # --- (d) Downstream population ---------------------------------------------
    d_ev = out["cross_dist_km"] * 1000 if pd.notna(out["cross_dist_km"]) else np.inf
    total, foreign, domestic = _exposed_population(path, d_ev, home_geom, C.POP_BUFFER_KM,
                                                   C.POP_WINDOW_KM, with_domestic=True)
    out["pop_total"] = total          # N_i: everyone within POP_BUFFER_KM of the first POP_WINDOW_KM
    out["pop_domestic"] = domestic    # home-country residents in that same buffer
    out["pop_foreign"] = foreign
    out["phi"] = foreign / total if total > 0 else 0.0   # 0 if nobody lives along the river

    # Robustness versions (other buffers / windows), each with its own N.
    for b_km, w_km in C.PHI_ROBUST_SPECS:
        sfx = C.phi_suffix(b_km, w_km)
        t_v, f_v, _ = _exposed_population(path, d_ev, home_geom, b_km, w_km)
        out["pop_total" + sfx] = t_v
        out["pop_foreign" + sfx] = f_v
        out["phi" + sfx] = f_v / t_v if t_v > 0 else 0.0
    return out


def _exposed_population(path, d_ev, home_geom, buffer_km, window_km, with_domestic=False):
    """Population exposed to a facility's discharges.

    total    everyone within buffer_km of the river along the first window_km
             downstream (both sides of any border).
    foreign  foreign residents within buffer_km of the river only FROM THE FIRST
             BORDER EVENT ONWARD (crossing point, or start of the boundary
             stretch; 0 for boundary rivers) to window_km. Foreign residents next
             to the river before it reaches the border are not counted: the water
             never reaches them (e.g. a domestic river running parallel to a border
             a few km inside it). No border event within window_km -> 0.
    domestic home-country residents in the total buffer (main version only).
    """
    win = substring(path, 0, min(path.length, window_km * 1000)) if path.length > 0 else path
    total = _pop_sum(win.buffer(buffer_km * 1000))
    domestic = np.nan
    if with_domestic and home_geom is not None:
        domestic = _pop_sum(win.buffer(buffer_km * 1000).intersection(home_geom))
    if d_ev < win.length and home_geom is not None:
        after = substring(win, d_ev, win.length)
        foreign = _pop_sum(after.buffer(buffer_km * 1000).difference(home_geom))
    else:
        foreign = 0.0
    return total, min(foreign, total), domestic


# =============================================================================
# 3. MAIN
# =============================================================================

def _indent(text, pad="    "):
    """Indent every line of a printed table."""
    return "\n".join(pad + line for line in text.splitlines())


def bin_values(x, edges, labels, right=False):
    return pd.cut(x, bins=edges, labels=labels, right=right, include_lowest=True).astype(object)


def main():
    C.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    say(f"Project folder: {C.BASE_DIR}; {C.N_CORES} cores")

    # Keep the previous run's classification (if any) so changes can be reported at the end.
    prev = None
    if C.FACILITY_CSV.exists():
        try:
            prev = pd.read_csv(C.FACILITY_CSV, usecols=["FacilityID", "cross", "cross_type", "cross_dist_km"],
                               dtype={"FacilityID": str})
            say(f"Found previous {C.FACILITY_CSV.name} ({len(prev):,} facilities); changes will be reported")
        except (ValueError, KeyError):
            prev = None

    # ---------------- E-PRTR ----------------
    fr, rel, emp_src, years = load_converted()
    water_ids = set(rel["FacilityID"])
    dropped = []   # (FacilityID, CountryCode, reason)

    fac_country = (fr.groupby("FacilityID")["CountryCode"]
                     .agg(lambda s: s.mode().iloc[0]).rename("country"))
    loc = modal_location(fr[fr["FacilityID"].isin(water_ids)])
    fac = pd.DataFrame({"FacilityID": sorted(water_ids)}).merge(fac_country, on="FacilityID", how="left")

    excl = fac["country"].isin(C.EXCLUDE_COUNTRIES)
    dropped += [(f, c, "excluded_country") for f, c in fac.loc[excl, ["FacilityID", "country"]].values]
    fac = fac[~excl].merge(loc, on="FacilityID", how="left")

    nocoord = fac["lat"].isna()
    dropped += [(f, c, "missing_coordinates") for f, c in fac.loc[nocoord, ["FacilityID", "country"]].values]
    fac = fac[~nocoord]
    bb = C.EUROPE_BBOX
    outside = ~fac["lon"].between(bb["lon_min"], bb["lon_max"]) | ~fac["lat"].between(bb["lat_min"], bb["lat_max"])
    dropped += [(f, c, "outside_mainland_europe") for f, c in fac.loc[outside, ["FacilityID", "country"]].values]
    fac = fac[~outside].reset_index(drop=True)
    say(f"Facilities with water releases and a usable location: {len(fac):,}")

    # Facility size (robustness variable only; not in any model): earliest positive
    # employee count from either source, as matched by 02a_convert.py.
    emp_cols = ["FacilityID", "employees", "employees_year", "employees_source", "employees_match"]
    fac = fac.merge(emp_src[emp_cols], on="FacilityID", how="left")
    fac["size_cat"] = bin_values(fac["employees"], C.SIZE_BIN_EDGES, C.SIZE_BIN_LABELS)
    fac["size_cat"] = fac["size_cat"].fillna("missing")
    nuts = (fr.dropna(subset=["nuts2"]).groupby("FacilityID")["nuts2"]
              .agg(lambda s: s.mode().iloc[0]).rename("nuts2"))
    fac = fac.merge(nuts, on="FacilityID", how="left")

    # ---------------- Geography ----------------
    countries, border_lines, coast_lines = load_countries()
    rv = load_rivers()
    basin_l5, basins05 = load_basins()
    gdp = load_gdp(years)
    sdg = load_sdg(countries)
    pop_path = C.find_file(C.MISC_DIR, [f"GHS_POP_{C.POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.tif"])
    if pop_path is None:
        z = C.find_file(C.MISC_DIR, [f"GHS_POP_{C.POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.zip"])
        pop_path = f"/vsizip/{z}/GHS_POP_{C.POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.tif"
    with rasterio.open(pop_path) as r:
        say(f"Opened GHSL population raster {C.POP_EPOCH} ({r.width}x{r.height}, CRS {r.crs})")

    pts = shapely.points(fac["x_3035"].values, fac["y_3035"].values)

    # Home country polygon index and distance from the facility to it (diagnostic).
    cid_to_i = {c: i for i, c in enumerate(countries["CNTR_ID"].values)}
    fac["home_i"] = fac["country"].map(cid_to_i).fillna(-1).astype(int)
    # A facility whose country code is not in the border file would make every
    # country look "foreign" (a false crossing at 0 km), so it is dropped.
    nohome = fac["home_i"] < 0
    dropped += [(f, c, "country_not_in_border_file") for f, c in fac.loc[nohome, ["FacilityID", "country"]].values]
    fac = fac[~nohome].reset_index(drop=True)
    pts = shapely.points(fac["x_3035"].values, fac["y_3035"].values)
    fac["dist_to_home_country_km"] = [
        p.distance(countries.geometry.values[h]) / 1000 if h >= 0 else np.nan
        for p, h in zip(pts, fac["home_i"])]

    # Straight-line distance to nearest land border and to the coast.
    btree = shapely.STRtree(shapely.get_parts(border_lines))
    _, d_b = btree.query_nearest(pts, return_distance=True, all_matches=False)
    fac["dist_border_km"] = d_b / 1000
    ctree_coast = shapely.STRtree(shapely.get_parts(coast_lines))
    _, d_c = ctree_coast.query_nearest(pts, return_distance=True, all_matches=False)
    fac["dist_coast_km"] = d_c / 1000
    say("Computed straight-line distances to border and coast")

    # Snap to rivers: nearest reach with Strahler order >= SNAP_MIN_ORDER within SNAP_TOL_KM.
    big = np.where(rv["ORD_STRA"].values >= C.SNAP_MIN_ORDER)[0]
    rtree = shapely.STRtree(rv.geometry.values[big])
    (pi, ri), d = rtree.query_nearest(pts, max_distance=C.SNAP_TOL_KM * 1000,
                                      return_distance=True, all_matches=False)
    fac["reach_i"] = -1
    fac.loc[pi, "reach_i"] = big[ri]
    fac["snap_dist_m"] = np.nan
    fac.loc[pi, "snap_dist_m"] = d
    nosnap = fac["reach_i"] < 0
    dropped += [(f, c, f"no_reach_order{C.SNAP_MIN_ORDER}_within_{C.SNAP_TOL_KM:g}km")
                for f, c in fac.loc[nosnap, ["FacilityID", "country"]].values]
    fac = fac[~nosnap].reset_index(drop=True)
    say(f"Snapped {len(fac):,} facilities to rivers ({nosnap.sum():,} with no qualifying reach)")

    for col, src in [("HYRIV_ID", "HYRIV_ID"), ("MAIN_RIV", "MAIN_RIV"), ("dis_av_cms", "DIS_AV_CMS"),
                     ("ord_stra", "ORD_STRA"), ("upland_skm", "UPLAND_SKM"), ("HYBAS_L12", "HYBAS_L12")]:
        fac[col] = rv[src].values[fac["reach_i"].values]
    fac["basin_l5"] = fac["HYBAS_L12"].astype(np.int64).map(basin_l5)

    # ---------------- Parallel per-facility geography ----------------
    border_buf = border_lines.buffer(C.BOUNDARY_BUFFER_M)
    shapely.prepare(border_buf)
    G.update(rv_geom=rv.geometry.values, rv_next=rv["next_idx"].values,
             rv_nextdown=rv["NEXT_DOWN"].values, rv_endo=rv["ENDORHEIC"].values,
             countries=countries, ctree=shapely.STRtree(countries.geometry.values),
             border_buf=border_buf, pop_path=str(pop_path),
             to_moll=_coord_fn(pyproj.Transformer.from_crs(C.WORK_CRS, C.GHSL_CRS, always_xy=True)))

    # Number of panel trios each facility carries (for progress messages).
    trios_per_fac = (rel.groupby("FacilityID")["PollutantCode"].nunique()
                     * fr.groupby("FacilityID")["year"].nunique()).reindex(fac["FacilityID"]).fillna(0)
    total_trios = int(trios_per_fac.sum())
    trios_lookup = dict(zip(fac["FacilityID"], trios_per_fac.values.astype(int)))

    tasks = list(zip(fac["FacilityID"], fac["reach_i"], fac["x_3035"], fac["y_3035"], fac["home_i"]))
    say(f"Computing river geography for {len(tasks):,} facilities "
        f"(~{total_trios:,} facility-pollutant-year trios) on {C.N_CORES} cores")
    results, done_trios, next_pct = [], 0, 10
    ctx = mp.get_context("fork")
    with ctx.Pool(C.N_CORES) as pool:
        for res in pool.imap_unordered(facility_geography, tasks, chunksize=8):
            results.append(res)
            done_trios += trios_lookup[res["FacilityID"]]
            while len(results) / len(tasks) * 100 >= next_pct:
                say(f"  {next_pct}% of facilities done ({len(results):,}/{len(tasks):,}; "
                    f"covariates ready for {done_trios:,}/{total_trios:,} trios)")
                next_pct += 10
    geo = pd.DataFrame(results)
    fac = fac.merge(geo.drop(columns=["path_wkb"]), on="FacilityID", how="left")

    # River-system and basin characteristics (commissions, international status,
    # economy, industrial mix); also written to output/basin_characteristics.csv.
    fac_chars, basin_chars = basin_characteristics(rv, fac, basin_l5, basins05, countries, gdp, fr)
    fac = fac.merge(fac_chars, on="FacilityID", how="left")
    basin_chars_cols = [c for c in basin_chars.columns if c != "basin_l5"]
    fac = fac.merge(basin_chars, on="basin_l5", how="left")

    paths = gpd.GeoDataFrame(geo[["FacilityID", "path_len_km"]],
                             geometry=shapely.from_wkb(geo["path_wkb"].values), crs=C.WORK_CRS)
    paths.to_file(C.PATHS_GPKG, driver="GPKG")

    # ---------------- Derived facility covariates ----------------
    fac["dist_bin"] = bin_values(fac["dist_border_km"], C.DIST_BIN_EDGES_KM, C.DIST_BIN_LABELS)
    fac["order_bin"] = bin_values(fac["ord_stra"], C.ORDER_BIN_EDGES, C.ORDER_BIN_LABELS, right=True)
    fac["log_Q"] = np.log(fac["dis_av_cms"].clip(lower=0.001))      # HydroRIVERS rounds to 0.001 m3/s
    fac["log_upland"] = np.log(fac["upland_skm"].clip(lower=1))
    fac["log_N"] = np.log1p(fac["pop_total"])
    for b_km, w_km in C.PHI_ROBUST_SPECS:
        sfx = C.phi_suffix(b_km, w_km)
        fac["log_N" + sfx] = np.log1p(fac["pop_total" + sfx])
    fac["sea_25"] = ((fac["reaches_sea"] == 1) & (fac["dist_sea_km"] <= C.SEA_WINDOW_KM)).astype(int)

    cd = fac["cross_dist_km"]
    fac["cross"] = (cd <= C.CROSS_THRESHOLD_KM).astype(int)
    for t in C.CROSS_ALT_THRESHOLDS_KM + [C.CROSS_THRESHOLD_KM]:
        fac[f"cross_{t}"] = (cd <= t).astype(int)
    e = C.CROSS_DIST_BIN_EDGES_KM
    fac["cross_bin"] = bin_values(cd, e, [f"{a}-{b}" for a, b in zip(e[:-1], e[1:])], right=True)
    fac["cross_bin"] = fac["cross_bin"].fillna("none")

    # Country moderators. Home country from the facility; downstream country = first crossed.
    cid_to_iso = dict(zip(countries["CNTR_ID"], countries["ISO3_CODE"]))
    for side, col in [("home", "country"), ("down", "cross_country")]:
        iso = fac[col].map(cid_to_iso)
        fac[f"gdp_{side}"] = iso.map(lambda i: gdp.get(i, (np.nan, np.nan))[0])
        fac[f"gdp_year_{side}"] = iso.map(lambda i: gdp.get(i, (np.nan, np.nan))[1])
        fac[f"stringency_{side}"] = iso.map(sdg)
    # Mechanism moderators, for the phi x moderator interactions (models 4-6):
    # defined for facilities with phi > 0 (some foreign population downstream),
    # demeaned over those facilities (one value per facility), 0 where phi = 0.
    # Demeaning makes the phi coefficient the effect at the average moderator.
    exposed = fac["phi"] > 0
    fac["gdp_gap"] = np.where(exposed, np.log(fac["gdp_home"]) - np.log(fac["gdp_down"]), np.nan)
    fac["gdp_gap_c"] = np.where(exposed, fac["gdp_gap"] - fac.loc[exposed, "gdp_gap"].mean(), 0.0)
    fac["stringency_c"] = np.where(exposed, fac["stringency_down"] - fac.loc[exposed, "stringency_down"].mean(), 0.0)

    fac.drop(columns=["reach_i", "home_i"]).to_csv(C.FACILITY_CSV, index=False)
    drop_df = pd.DataFrame(dropped, columns=["FacilityID", "country", "reason"])
    drop_df.to_csv(C.DROPPED_CSV, index=False)
    say(f"Wrote {C.FACILITY_CSV.name} ({len(fac):,} facilities) and {C.DROPPED_CSV.name} "
        f"({len(drop_df):,} dropped: {drop_df['reason'].value_counts().to_dict()})")

    # ---------------- Panel ----------------
    pairs = rel[rel["FacilityID"].isin(fac["FacilityID"])][["FacilityID", "PollutantCode"]].drop_duplicates()
    fy = fr[fr["FacilityID"].isin(fac["FacilityID"])].sort_values("year")
    fy = (fy.groupby(["FacilityID", "year"], as_index=False)
            .agg(activity=("activity", "first")))
    panel = pairs.merge(fy, on="FacilityID")                         # pair x years present
    panel = panel.merge(rel, on=["FacilityID", "PollutantCode", "year"], how="left")
    panel["releases_kg"] = panel["releases_kg"].fillna(0.0)

    # Internal_it: both the facility's country and the first downstream country are EU members in year t.
    panel = panel.merge(fac[["FacilityID", "country", "cross_country", "cross"]], on="FacilityID")
    panel["internal"] = [int(cr == 1 and cc is not None and isinstance(cc, str)
                             and C.is_eu(h, y) and C.is_eu(cc, y))
                         for cr, h, cc, y in zip(panel["cross"], panel["country"],
                                                 panel["cross_country"], panel["year"])]
    # eu_pair_it: the facility's country and the first downstream foreign country
    # (any border event within TRACE_MAX_KM) are both EU members in year t.
    # Same as internal but without requiring Cross = 1; used for phi x EUpair
    # in every model (phi > 0 also for border events beyond 25 km).
    panel["eu_pair"] = [int(isinstance(cc, str) and C.is_eu(h, y) and C.is_eu(cc, y))
                        for h, cc, y in zip(panel["country"], panel["cross_country"], panel["year"])]
    panel = panel.drop(columns=["country", "cross_country", "cross"])

    keep = ["FacilityID", "country", "nuts2", "lat", "lon", "x_3035", "y_3035",
            "HYRIV_ID", "MAIN_RIV", "basin_l5", "snap_dist_m", "dist_to_home_country_km",
            "dist_border_km", "dist_bin", "dist_coast_km",
            "dis_av_cms", "log_Q", "ord_stra", "order_bin", "upland_skm", "log_upland",
            "reaches_sea", "dist_sea_km", "sea_25",
            "cross", *[f"cross_{t}" for t in sorted(set(C.CROSS_ALT_THRESHOLDS_KM + [C.CROSS_THRESHOLD_KM]))],
            "cross_dist_km", "cross_bin", "cross_type", "cross_country",
            "boundary_river", "boundary_run_km", "boundary_run_start_km",
            "pop_total", "pop_domestic", "pop_foreign", "phi", "log_N",
            *[c + C.phi_suffix(b, w) for b, w in C.PHI_ROBUST_SPECS for c in ("phi", "log_N")],
            "employees", "size_cat",          # robustness only; not in the models
            "gdp_home", "gdp_down", "gdp_gap", "gdp_gap_c",
            "stringency_home", "stringency_down", "stringency_c",
            "commission", "commission_any", "commission_founded", "system_international",
            *basin_chars_cols]
    panel = panel.merge(fac[keep], on="FacilityID", how="left")
    # Commission in force in year t (all coded commissions predate 2007, so this
    # equals commission_any in the current sample; kept for other year ranges).
    panel["commission_active"] = ((panel["commission_founded"] <= panel["year"])).astype(int)

    # Water reporting threshold for each pollutant (model 10's outcome is
    # releases_kg / threshold_kg). Pollutants with no water threshold get NaN
    # and drop out of model 10 only.
    thr = pd.read_csv(C.THRESHOLD_CSV)[["PollutantCode", "threshold_kg"]]
    panel = panel.merge(thr, on="PollutantCode", how="left")
    no_thr = panel.loc[panel["threshold_kg"].isna(), "PollutantCode"].unique()
    say(f"Water thresholds matched for {panel['threshold_kg'].notna().mean():.1%} of rows; "
        f"no threshold for: {sorted(no_thr) if len(no_thr) else 'none'}")

    panel = panel.rename(columns={"FacilityID": "facility_id", "PollutantCode": "pollutant"})
    first = ["facility_id", "pollutant", "year", "releases_kg", "activity", "internal", "eu_pair"]
    panel = panel[first + [c for c in panel.columns if c not in first]]
    panel = panel.sort_values(["facility_id", "pollutant", "year"])
    panel.to_csv(C.PANEL_CSV, index=False)
    # EU membership by country and year (for recomputing Internal under
    # randomization inference in 04c_ri.R).
    ctys = sorted(set(fac["country"]) | set(fac["cross_country"].dropna()))
    yrs = sorted(panel["year"].unique())
    pd.DataFrame([(c, y, int(C.is_eu(c, y))) for c in ctys for y in yrs],
                 columns=["country", "year", "eu"]).to_csv(C.EU_MEMBERSHIP_CSV, index=False)

    say(f"Wrote {C.PANEL_CSV} : {len(panel):,} rows x {panel.shape[1]} columns "
        f"({panel['facility_id'].nunique():,} facilities, {panel['pollutant'].nunique()} pollutants, "
        f"{(panel['releases_kg'] > 0).mean():.1%} nonzero)")

    # ---------------- Summary ----------------
    say(f"Crossing facilities (within {C.CROSS_THRESHOLD_KM} km): {fac['cross'].sum():,} "
        f"of {len(fac):,}; boundary rivers: {fac['boundary_river'].sum():,}; "
        f"by type: {fac.loc[fac['cross'] == 1, 'cross_type'].value_counts().to_dict()}")
    far = (fac["dist_to_home_country_km"] > 1).sum()
    if far:
        say(f"NOTE: {far} facilities lie more than 1 km outside their own country's polygon "
            "(coastal or coordinate errors); see dist_to_home_country_km in facilities.csv.")
    exposed = fac["phi"] > 0
    miss = fac.loc[exposed, ["gdp_down", "stringency_down"]].isna().sum().to_dict()
    say(f"Facilities with phi > 0 missing downstream GDP / stringency: {miss}")

    # ---------------- Changes relative to the previous run ----------------
    if prev is not None:
        cmp_ = prev.merge(fac[["FacilityID", "cross", "cross_type", "cross_dist_km",
                               "boundary_run_km", "country", "cross_country"]],
                          on="FacilityID", how="inner", suffixes=("_prev", ""))
        if cmp_.empty:
            say("Previous facilities.csv shares no facility IDs with this run "
                "(it was probably built from the other E-PRTR source); no comparison.")
            prev = None
    if prev is not None:
        cmp_["cross_type_prev"] = cmp_["cross_type_prev"].fillna("none")
        say(f"Changes vs previous run ({len(cmp_):,} facilities in both runs):")
        print("  Cross (25 km), previous (rows) x new (columns):")
        print(_indent(pd.crosstab(cmp_["cross_prev"], cmp_["cross"]).to_string()), flush=True)
        print("  cross_type, previous (rows) x new (columns):")
        print(_indent(pd.crosstab(cmp_["cross_type_prev"], cmp_["cross_type"]).to_string()), flush=True)
        changed = cmp_[(cmp_["cross_prev"] != cmp_["cross"]) | (cmp_["cross_type_prev"] != cmp_["cross_type"])]
        out_chg = C.OUTPUT_DIR / "classification_changes.csv"
        changed.to_csv(out_chg, index=False)
        say(f"Wrote {out_chg.name}: {len(changed):,} facilities changed type or Cross "
            f"({int((changed['cross_prev'] != changed['cross']).sum()):,} changed Cross)")

    # ---------------- Final counts ----------------
    reasons = drop_df["reason"].value_counts()
    lines = [
        "=" * 64,
        "FINAL SUMMARY",
        f"E-PRTR source                        {C.EPRTR_SOURCE}",
        "-" * 64,
        f"Years                                {panel['year'].min()}-{panel['year'].max()} "
        f"({panel['year'].nunique()} years)",
        f"Facilities reporting water releases  {len(water_ids):>10,}",
        *[f"  dropped: {r:<27}{n:>10,}" for r, n in reasons.items()],
        f"Facilities in final panel            {panel['facility_id'].nunique():>10,}",
        f"  of which Cross = 1 ({C.CROSS_THRESHOLD_KM} km)          {int(fac['cross'].sum()):>10,}",
        f"  of which boundary rivers           {int(fac['boundary_river'].sum()):>10,}",
        f"  with foreign share phi > 0         {int((fac['phi'] > 0).sum()):>10,} "
        f"(phi among them: mean {fac.loc[fac['phi'] > 0, 'phi'].mean():.2f}, "
        f"quartiles {', '.join(f'{q:.2f}' for q in fac.loc[fac['phi'] > 0, 'phi'].quantile([.25, .5, .75]))})",
        *[f"    robustness phi{C.phi_suffix(b, w):<9} > 0    {int((fac['phi' + C.phi_suffix(b, w)] > 0).sum()):>10,}"
          for b, w in C.PHI_ROBUST_SPECS],
        f"  with an employee count (robustness) {int(fac['employees'].notna().sum()):>9,}",
        f"Countries                            {panel['country'].nunique():>10,}",
        f"Pollutants                           {panel['pollutant'].nunique():>10,}",
        f"Rows (facility x pollutant x year)   {len(panel):>10,}",
        f"Columns                              {panel.shape[1]:>10,}",
        f"Rows with positive releases          {int((panel['releases_kg'] > 0).sum()):>10,} "
        f"({(panel['releases_kg'] > 0).mean():.1%})",
        f"Output file                          {C.PANEL_CSV}",
        "=" * 64,
    ]
    print("\n".join(lines), flush=True)
    print(bin_size_report(fac, panel), flush=True)
    # Record which source built these outputs (04_regressions.R prints it).
    (C.OUTPUT_DIR / "data_source.txt").write_text(
        f"{C.EPRTR_SOURCE}\n{panel['year'].min()}-{panel['year'].max()}\n")
    say("Done.")


def bin_size_report(fac, panel):
    """Table of how many facilities and panel rows fall in each distance bin.

    Two sets of bins:
      dist_bin   straight-line distance to the nearest land border (DIST_BIN_EDGES_KM),
                 the control in every model; small bins mean thin border-region cells.
      cross_bin  along-river distance to the first border event (CROSS_DIST_BIN_EDGES_KM),
                 'none' = no border event within TRACE_MAX_KM.
    """
    rows_per_fac = panel.groupby("facility_id").size()
    pos_per_fac = panel.groupby("facility_id")["releases_kg"].apply(lambda x: (x > 0).sum())
    f = fac.assign(rows=fac["FacilityID"].map(rows_per_fac).fillna(0),
                   pos=fac["FacilityID"].map(pos_per_fac).fillna(0))
    e = C.CROSS_DIST_BIN_EDGES_KM
    cross_labels = [f"{a}-{b}" for a, b in zip(e[:-1], e[1:])] + ["none"]
    out = ["=" * 64, "DISTANCE BIN SIZES", "-" * 64]
    for col, labels, title in [
            ("dist_bin", C.DIST_BIN_LABELS, "Distance to nearest land border (km, straight line)"),
            ("cross_bin", cross_labels, "Distance along the river to the first border event (km)")]:
        g = f.groupby(col).agg(facilities=("FacilityID", "size"), cross_1=("cross", "sum"),
                               rows=("rows", "sum"), pos=("pos", "sum")).reindex(labels).fillna(0)
        out.append(title)
        out.append(f"  {'bin':<10}{'facilities':>12}{'Cross = 1':>12}{'rows':>12}{'% positive':>12}")
        for lab, r in g.iterrows():
            share = f"{r['pos'] / r['rows']:.1%}" if r["rows"] else "-"
            out.append(f"  {lab:<10}{int(r['facilities']):>12,}{int(r['cross_1']):>12,}"
                       f"{int(r['rows']):>12,}{share:>12}")
        out.append("")
    out.append("=" * 64)
    return "\n".join(out)


if __name__ == "__main__":
    main()
