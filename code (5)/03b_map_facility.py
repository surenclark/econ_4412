"""
03b_map_facility.py -- Map chosen facilities, titled with the facility's name and ID.

Same map as 03_maps.py (population background, rivers, borders, traced
downstream path, 5 km population buffer, border crossing), but for facilities
you pick, with the title "<facility name> (<facility ID>)".

Run on the login node, from the project folder, after 02_build_panel.py:
    python code/03b_map_facility.py "FR.CAED/11113.FACILITY"
    python code/03b_map_facility.py ID1 ID2 ID3          # several maps
    python code/03b_map_facility.py --row 1234           # by row number in output/facilities.csv
    python code/03b_map_facility.py --random 5           # 5 random facilities with phi > 0

Facility names come from the E-PRTR source selected in config.py (EPRTR_SOURCE):
the DuckDB file's facility name, or the CSV export's FacilityName (latest report).
Maps are written to output/maps/named_<facility ID>.png.
"""

import importlib.util
import re
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import shapely

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

# 03_maps.py starts with a digit, so load it by path to reuse its drawing code.
_spec = importlib.util.spec_from_file_location("maps03", Path(__file__).resolve().parent / "03_maps.py")
maps03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(maps03)


def facility_names(ids):
    """Facility name for each ID, from the selected E-PRTR source."""
    ids = [str(i) for i in ids]
    if C.EPRTR_SOURCE == "duckdb":
        import duckdb
        con = duckdb.connect(str(C.find_file(C.POLLUTANT_DIR, C.DUCKDB_PATTERNS)), read_only=True)
        df = con.execute('select Facility_INSPIRE_ID as id, nameOfFeature as name from "2_ProductionFacility" '
                         'where Facility_INSPIRE_ID in (select unnest(?))', [ids]).df()
        con.close()
    else:
        fr = pd.read_csv(C.find_file(C.POLLUTANT_DIR, C._eprtr("FACILITYREPORT")), encoding="latin1",
                         usecols=["FacilityID", "FacilityName"], low_memory=False)
        fr["id"] = fr["FacilityID"].astype(str)
        df = fr[fr["id"].isin(ids)].drop_duplicates("id", keep="last").rename(columns={"FacilityName": "name"})
    names = dict(zip(df["id"], df["name"]))
    return {i: (str(names[i]).strip() if pd.notna(names.get(i)) and str(names.get(i)).strip()
                else "Name not reported") for i in ids}


def borders_near(countries, x, y, pad):
    """Land-border lines among the countries within `pad` metres (as in 02 and 03)."""
    box = shapely.box(x - pad, y - pad, x + pad, y + pad)
    near = countries[countries.intersects(box)].reset_index(drop=True)
    tree = shapely.STRtree(near.geometry.values)
    parts = []
    for i, g in enumerate(near.geometry.values):
        nb = [j for j in tree.query(g, predicate="intersects") if j != i]
        if nb:
            parts.append(g.boundary.intersection(shapely.union_all(near.geometry.values[nb]).buffer(50)))
    return shapely.union_all(parts) if parts else shapely.GeometryCollection()


def main():
    args = sys.argv[1:]
    fac = pd.read_csv(C.FACILITY_CSV, dtype={"FacilityID": str})
    if not args:
        sys.exit(__doc__)
    if args[0] == "--row":
        chosen = [fac["FacilityID"].iloc[int(r)] for r in args[1:]]
    elif args[0] == "--random":
        n = int(args[1]) if len(args) > 1 else 3
        pool = fac.loc[fac["phi"] > 0, "FacilityID"].to_numpy(copy=True)
        np.random.default_rng(C.RANDOM_SEED).shuffle(pool)
        chosen = list(pool[:n])
    else:
        chosen = args
    missing = [i for i in chosen if i not in set(fac["FacilityID"])]
    if missing:
        sys.exit(f"Not in {C.FACILITY_CSV.name} (dropped, or built from the other E-PRTR source?): {missing}")

    names = facility_names(chosen)
    paths = gpd.read_file(C.PATHS_GPKG)
    paths["FacilityID"] = paths["FacilityID"].astype(str)
    countries = gpd.read_file(C.find_file(C.MISC_DIR, ["CNTR_RG_01M_2024_3035.gpkg"])).to_crs(C.WORK_CRS)
    countries = C.merge_microstates(countries)

    # Rivers for the area around all chosen facilities (HydroRIVERS is in WGS 84).
    pad = 150_000
    sub = fac[fac["FacilityID"].isin(chosen)]
    to_ll = pyproj.Transformer.from_crs(C.WORK_CRS, C.WGS84, always_xy=True)
    x0, x1 = sub["x_3035"].min() - pad, sub["x_3035"].max() + pad
    y0, y1 = sub["y_3035"].min() - pad, sub["y_3035"].max() + pad
    lons, lats = to_ll.transform([x0, x1, x0, x1], [y0, y0, y1, y1])
    rivers = gpd.read_file(C.HYDRO_DIR / "HydroRIVERS_v10_eu.shp", columns=["ORD_STRA"],
                           bbox=(min(lons), min(lats), max(lons), max(lats))).to_crs(C.WORK_CRS)

    C.MAP_DIR.mkdir(parents=True, exist_ok=True)
    for fid in chosen:
        f = fac.set_index("FacilityID").loc[fid]
        borders = borders_near(countries, f["x_3035"], f["y_3035"], pad)
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", fid).strip("_")
        out = maps03.draw(fid, fac, paths, countries, borders, rivers,
                          title=f"{names[fid]} ({fid})", out=C.MAP_DIR / f"named_{safe}.png")
        print(f"  {names[fid]} ({fid}) -> {out}")


if __name__ == "__main__":
    main()
