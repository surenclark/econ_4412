"""
02a_convert.py -- Convert the E-PRTR data sources into one common format.

Run on the login node, after 01_check_files.py and before 02_build_panel.py:
    python code/02a_convert.py

Two sources can sit side by side in pollutants/:
    csv2017  the E-PRTR CSV export (dbo.PUBLISH_*.csv), 2007-2017
    duckdb   the EEA Industrial Reporting database (eprtr_v*_2007-*.duckdb),
             the successor to E-PRTR; used through config.DUCKDB_MAX_YEAR
Every source that is present is converted. config.EPRTR_SOURCE picks which
one 02_build_panel.py uses, so switching sources means changing one setting
and re-running 02 (no need to re-run this script).

Output, one folder per source (output/converted/<source>/):
    facility_years.csv   one row per facility x year in which the facility
                         reported to E-PRTR (any release, pollutant transfer or
                         waste transfer). Columns: facility_id, year, country,
                         lat, lon, crs, activity, nuts2. These years define the
                         panel: a facility-pollutant pair gets a zero in every
                         reporting year in which that pollutant is below threshold.
    water_releases.csv   facility_id, pollutant, year, releases_kg
                         (releases to water, summed within facility-pollutant-year)
    facilities.csv       one row per facility: facility_id, employees,
                         employees_year, employees_source (csv2017 / duckdb),
                         employees_match (own / facility_id / national_id /
                         location), matched_id, match_dist_m
and, when both sources are present:
    output/converted/crosswalk_csv2017_duckdb.csv
                         old FacilityID <-> new facility ID, with the match
                         step and the distance between the two locations

Common conventions (all set in config.py):
    country    GISCO codes (UK, EL); DuckDB's GB, GR are translated (COUNTRY_CODE_MAP)
    pollutant  CSV-export codes, e.g. "ZN AND COMPOUNDS" (POLLUTANT_CODE_MAP)
    activity   Annex I code at the letter level, e.g. "2(c)" (canon_activity)
    lat/lon    as reported, with the CRS they are in (crs column); 02 projects them

Employee counts (facility size, a robustness variable only) are matched across
sources so that a facility gets its earliest positive count from either one:
the CSV export has counts for 2007-2017, the DuckDB file only from 2018.
Matching order: facility ID, then national ID, then location within
MATCH_LOCATION_M metres (see config.py).
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyproj
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

T0 = time.time()


def say(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


FY_COLS = ["facility_id", "year", "country", "lat", "lon", "crs", "activity", "nuts2"]
REL_COLS = ["facility_id", "pollutant", "year", "releases_kg"]


def _clean_nuts2(s):
    s = s.astype("string").str.strip().str[:4]
    return s.where(~s.isin(["UNKN", "", "-"]))


# =============================================================================
# Source 1: the 2007-2017 CSV export
# =============================================================================

def csv2017_path(table):
    return C.find_file(C.POLLUTANT_DIR, C._eprtr(table))


def convert_csv2017():
    """Read the CSV export. Returns (facility_years, water_releases, ids, employees)."""
    def read(table, usecols, **kw):
        df = pd.read_csv(csv2017_path(table), encoding="latin1", usecols=usecols, low_memory=False, **kw)
        say(f"  csv2017: loaded {table} ({len(df):,} rows)")
        return df

    reports = read("POLLUTANTRELEASEANDTRANSFERREPORT",
                   ["PollutantReleaseAndTransferReportID", "ReportingYear", "CoordinateSystemCode"])
    fr = read("FACILITYREPORT",
              ["FacilityReportID", "PollutantReleaseAndTransferReportID", "FacilityID", "NationalID",
               "CountryCode", "Lat", "Long", "NUTSRegionGeoCode", "MainIAActivityCode",
               "TotalEmployeeQuantity"], dtype={"NationalID": str})
    rel = read("POLLUTANTRELEASE",
               ["FacilityReportID", "ReleaseMediumCode", "PollutantCode", "TotalQuantity", "UnitCode"])
    annex = read("EPER2EPRTR_ANNEXIACTIVITY", ["EPER_Code", "EPRTR_Code"])

    fr = fr.merge(reports, on="PollutantReleaseAndTransferReportID", how="left")
    fr = fr.dropna(subset=["ReportingYear"])
    fr["year"] = fr["ReportingYear"].astype(int)
    fr["facility_id"] = fr["FacilityID"].astype(str)

    # Activity: EPER-era codes (2001, 2004) mapped onto E-PRTR codes, then standardised.
    eper_map = dict(zip("EPER_" + annex["EPER_Code"].astype(str), annex["EPRTR_Code"].astype(str)))
    fr["activity"] = fr["MainIAActivityCode"].map(lambda a: eper_map.get(a, a)).map(C.canon_activity)

    fy = pd.DataFrame({
        "facility_id": fr["facility_id"], "year": fr["year"],
        "country": fr["CountryCode"].map(C.canon_country),
        "lat": fr["Lat"], "lon": fr["Long"], "crs": fr["CoordinateSystemCode"],
        "activity": fr["activity"], "nuts2": _clean_nuts2(fr["NUTSRegionGeoCode"]),
    })
    # One row per facility-year (a facility has one report per year).
    fy = fy.sort_values(["facility_id", "year"]).drop_duplicates(["facility_id", "year"])

    to_kg = {"KGM": 1.0, "TNE": 1000.0, "GRM": 0.001}
    rel = rel[rel["ReleaseMediumCode"] == C.RELEASE_MEDIUM].copy()
    unknown = set(rel["UnitCode"].unique()) - set(to_kg)
    if unknown:
        sys.exit(f"Unknown release units in the CSV export: {unknown}. Add them to to_kg.")
    rel["releases_kg"] = rel["TotalQuantity"] * rel["UnitCode"].map(to_kg)
    rel = rel.merge(fr[["FacilityReportID", "facility_id", "year"]], on="FacilityReportID", how="inner")
    rel = (rel.rename(columns={"PollutantCode": "pollutant"})
              .groupby(["facility_id", "pollutant", "year"], as_index=False)["releases_kg"].sum())

    # For matching: every national ID the facility has used; one location per facility
    # (median of its reported coordinates, ignoring 0/0 placeholders).
    zero = (fr["Lat"] == 0) & (fr["Long"] == 0)
    fr.loc[zero, ["Lat", "Long"]] = np.nan
    ids = (fr.groupby("facility_id")
             .agg(country=("CountryCode", lambda s: C.canon_country(s.mode().iloc[0])),
                  lat=("Lat", "median"), lon=("Long", "median"))
             .reset_index())
    nat = (fr.dropna(subset=["NationalID"])[["facility_id", "NationalID"]]
             .drop_duplicates().rename(columns={"NationalID": "national_id"}))
    emp = (fr.loc[fr["TotalEmployeeQuantity"] > 0, ["facility_id", "year", "TotalEmployeeQuantity"]]
             .rename(columns={"TotalEmployeeQuantity": "employees"}))
    return fy[FY_COLS], rel[REL_COLS], ids, nat, emp


# =============================================================================
# Source 2: the EEA Industrial Reporting DuckDB file
# =============================================================================

def convert_duckdb(path):
    """Read the DuckDB file (read-only). Returns (facility_years, water_releases, ids, employees)."""
    import duckdb
    con = duckdb.connect(str(path), read_only=True)
    q = lambda sql: con.execute(sql).df()
    ymax = int(C.DUCKDB_MAX_YEAR)

    fac = q('''select Facility_INSPIRE_ID as facility_id, countryCode as country,
                      pointGeometryLat as lat, pointGeometryLon as lon,
                      mainActivityCode as activity, NUTSRegionSourceCode as nuts,
                      ProductionFacility_thematicId as thematic_id
               from "2_ProductionFacility"''')
    say(f"  duckdb: loaded 2_ProductionFacility ({len(fac):,} facilities)")
    if fac["facility_id"].duplicated().any():
        sys.exit("DuckDB: a facility appears twice in 2_ProductionFacility; conversion assumes one row each.")
    fac["country"] = fac["country"].map(C.canon_country)
    fac["activity"] = fac["activity"].map(C.canon_activity)
    fac["nuts2"] = _clean_nuts2(fac["nuts"])

    # Reporting years: any E-PRTR record that year (the equivalent of a facility
    # report in the CSV export). From 2018 the file also lists every facility in
    # the EU Registry, so registry-only years are NOT counted unless the facility
    # submitted E-PRTR data (fileId_EPRTR_LCP set).
    fy = q(f'''select distinct Facility_INSPIRE_ID as facility_id, reportingYear as year from (
                 select Facility_INSPIRE_ID, reportingYear from "2f_PollutantRelease"
                 union select Facility_INSPIRE_ID, reportingYear from "2g_OffsitePollutantTransfer"
                 union select Facility_INSPIRE_ID, reportingYear from "2h_OffsiteWasteTransfer"
                 union select Facility_INSPIRE_ID, reportingYear from "2a_ProductionFacilityDetails"
                       where fileId_EPRTR_LCP is not null)
               where reportingYear <= {ymax}''')
    say(f"  duckdb: {len(fy):,} facility-years with E-PRTR records, {fy['year'].min()}-{fy['year'].max()}")
    fy = fy.merge(fac[["facility_id", "country", "lat", "lon", "activity", "nuts2"]], on="facility_id", how="left")
    fy["crs"] = C.DUCKDB_CRS
    fy["year"] = fy["year"].astype(int)
    # A few records point to facility IDs missing from 2_ProductionFacility (no
    # location; 02 drops them as missing_coordinates). Take their country from
    # the ID prefix ("GB.EEA/...") so the drop list says where they are.
    orphan = fy["country"].isna()
    # IDs are either "<CC>.<agency>/..." or a URI such as
    # "https://registry.gdi-de.org/id/de.he.../..." (German states).
    ids = fy.loc[orphan, "facility_id"]
    cc = ids.str.extract(r"/id/([A-Za-z]{2})\.")[0].fillna(ids.str.extract(r"^([A-Za-z]{2})\.")[0])
    fy.loc[orphan, "country"] = cc.str.upper().map(C.canon_country)
    say(f"  duckdb: {fy.loc[orphan, 'facility_id'].nunique():,} facility IDs with records but no facility entry")

    rel = q(f'''select Facility_INSPIRE_ID as facility_id, pollutantCode as code, reportingYear as year,
                       totalPollutantQuantityKg as releases_kg
                from "2f_PollutantRelease" where medium = '{C.RELEASE_MEDIUM}' and reportingYear <= {ymax}''')
    unmapped = sorted(set(rel["code"]) - set(C.POLLUTANT_CODE_MAP))
    if unmapped:
        say(f"  WARNING duckdb: pollutant codes not in POLLUTANT_CODE_MAP, kept as is: {unmapped}")
    rel["pollutant"] = rel["code"].map(lambda c: C.POLLUTANT_CODE_MAP.get(c, c))
    rel["year"] = rel["year"].astype(int)
    rel = rel.groupby(["facility_id", "pollutant", "year"], as_index=False)["releases_kg"].sum()
    say(f"  duckdb: {len(rel):,} water releases through {ymax}")

    ids = fac[["facility_id", "country", "lat", "lon", "thematic_id"]].copy()
    ids["caed_code"] = ids["facility_id"].str.extract(r"(?i)\.CAED/(.+)\.FACILITY$")[0]
    emp = q('''select Facility_INSPIRE_ID as facility_id, reportingYear as year, numberOfEmployees as employees
               from "2a_ProductionFacilityDetails" where numberOfEmployees > 0''')
    con.close()
    return fy[FY_COLS], rel[REL_COLS], ids, emp


# =============================================================================
# Matching old (CSV export) and new (DuckDB) facilities
# =============================================================================

def _xy(lat, lon):
    """Project WGS 84 lat/lon to EPSG:3035 metres (for distances)."""
    tr = pyproj.Transformer.from_crs(C.WGS84, C.WORK_CRS, always_xy=True)
    x, y = tr.transform(np.asarray(lon, float), np.asarray(lat, float))
    return np.column_stack([x, y])


def _norm_id(s):
    """Compare IDs as text, ignoring case, surrounding spaces and leading zeros."""
    return s.astype("string").str.strip().str.upper().str.lstrip("0")


def match_sources(old_ids, old_nat, new_ids):
    """Crosswalk old FacilityID <-> new facility ID (one-to-one).

    Steps, each only among facilities not matched by an earlier step:
      facility_id  new thematic ID or CAED code == old FacilityID, same country,
                   locations within MATCH_ID_GUARD_KM
      national_id  new thematic ID or CAED code == an old national ID, same country
      location     nearest facility in the same country within MATCH_LOCATION_M
    Within a step, candidate pairs are taken closest first, so each facility is
    used at most once.
    """
    old = old_ids.dropna(subset=["lat", "lon"]).copy()
    new = new_ids.dropna(subset=["lat", "lon"]).copy()
    old_xy = dict(zip(old["facility_id"], map(tuple, _xy(old["lat"], old["lon"]))))
    new_xy = dict(zip(new["facility_id"], map(tuple, _xy(new["lat"], new["lon"]))))

    # New-side keys: thematic ID and CAED code, both normalised.
    keys = pd.concat([
        new[["facility_id", "country"]].assign(key=_norm_id(new["thematic_id"])),
        new[["facility_id", "country"]].assign(key=_norm_id(new["caed_code"])),
    ]).dropna(subset=["key"])
    keys = keys[keys["key"] != ""].drop_duplicates().rename(columns={"facility_id": "new_id"})

    def dist_m(pairs):
        a = np.array([old_xy.get(i, (np.nan, np.nan)) for i in pairs["old_id"]])
        b = np.array([new_xy.get(i, (np.nan, np.nan)) for i in pairs["new_id"]])
        return np.hypot(*(a - b).T) if len(pairs) else np.array([])

    matched_old, matched_new, out = set(), set(), []

    def take(pairs, step):
        """Greedy one-to-one assignment, closest pairs first."""
        pairs = pairs.sort_values("dist_m", na_position="last")
        n = 0
        for o, nw, d in pairs[["old_id", "new_id", "dist_m"]].itertuples(index=False):
            if o in matched_old or nw in matched_new:
                continue
            matched_old.add(o); matched_new.add(nw)
            out.append((o, nw, step, d)); n += 1
        say(f"  match step '{step}': {n:,} pairs")

    # 1. Facility ID.
    cand = old[["facility_id", "country"]].assign(key=_norm_id(old["facility_id"])).rename(
        columns={"facility_id": "old_id"})
    p = cand.merge(keys, on=["key", "country"])
    p["dist_m"] = dist_m(p)
    take(p[p["dist_m"] <= C.MATCH_ID_GUARD_KM * 1000], "facility_id")

    # 2. National ID.
    nat = old_nat.merge(old[["facility_id", "country"]], on="facility_id")
    cand = nat.assign(key=_norm_id(nat["national_id"])).rename(columns={"facility_id": "old_id"})
    p = cand[["old_id", "country", "key"]].drop_duplicates().merge(keys, on=["key", "country"])
    p = p[~p["old_id"].isin(matched_old) & ~p["new_id"].isin(matched_new)].drop_duplicates(["old_id", "new_id"])
    p["dist_m"] = dist_m(p)
    take(p, "national_id")

    # 3. Location, within each country.
    rows = []
    for ctry, o in old[~old["facility_id"].isin(matched_old)].groupby("country"):
        nw = new[(new["country"] == ctry) & ~new["facility_id"].isin(matched_new)]
        if nw.empty:
            continue
        tree = cKDTree(np.array([new_xy[i] for i in nw["facility_id"]]))
        d, j = tree.query(np.array([old_xy[i] for i in o["facility_id"]]),
                          distance_upper_bound=C.MATCH_LOCATION_M)
        ok = np.isfinite(d)
        rows.append(pd.DataFrame({"old_id": o["facility_id"].values[ok],
                                  "new_id": nw["facility_id"].values[j[ok]], "dist_m": d[ok]}))
    take(pd.concat(rows) if rows else pd.DataFrame(columns=["old_id", "new_id", "dist_m"]), "location")

    return pd.DataFrame(out, columns=["old_id", "new_id", "match", "dist_m"])


def facility_table(fy, own_emp, own_source, other_emp, other_source, xw, own_col, other_col):
    """One row per facility of a source: earliest positive employee count from either source."""
    fac = pd.DataFrame({"facility_id": fy["facility_id"].unique()})
    e = own_emp.assign(employees_source=own_source, employees_match="own")
    if xw is not None and other_emp is not None:
        link = xw.rename(columns={own_col: "facility_id", other_col: "matched_id"})
        oe = (other_emp.rename(columns={"facility_id": "matched_id"})
                .merge(link[["facility_id", "matched_id", "match"]], on="matched_id"))
        oe = oe.assign(employees_source=other_source).rename(columns={"match": "employees_match"})
        e = pd.concat([e, oe[["facility_id", "year", "employees", "employees_source", "employees_match"]]])
        fac = fac.merge(link[["facility_id", "matched_id", "match", "dist_m"]], on="facility_id", how="left")
        fac = fac.rename(columns={"match": "matched_by", "dist_m": "match_dist_m"})
    else:
        fac["matched_id"] = pd.NA; fac["matched_by"] = pd.NA; fac["match_dist_m"] = np.nan
    first = (e.sort_values(["facility_id", "year"]).drop_duplicates("facility_id")
               .rename(columns={"year": "employees_year"}))
    fac = fac.merge(first[["facility_id", "employees", "employees_year", "employees_source", "employees_match"]],
                    on="facility_id", how="left")
    return fac


def write(source, fy, rel, fac):
    out = C.converted_dir(source)
    out.mkdir(parents=True, exist_ok=True)
    fy.to_csv(out / "facility_years.csv", index=False)
    rel.to_csv(out / "water_releases.csv", index=False)
    fac.to_csv(out / "facilities.csv", index=False)
    yrs = sorted(fy["year"].unique())
    water_fac = rel["facility_id"].nunique()
    has_emp = fac.loc[fac["facility_id"].isin(rel["facility_id"]), "employees"].notna().mean()
    say(f"Wrote {out}: {len(fy):,} facility-years ({yrs[0]}-{yrs[-1]}), {len(rel):,} water releases, "
        f"{water_fac:,} facilities with water releases ({has_emp:.0%} of them with an employee count)")


def main():
    have_csv = all(csv2017_path(t) is not None for t in C.CSV2017_TABLES)
    duck = C.find_file(C.POLLUTANT_DIR, C.DUCKDB_PATTERNS)
    say(f"Sources found: csv2017 = {have_csv}; duckdb = {duck.name if duck else False}; "
        f"selected in config.py: {C.EPRTR_SOURCE}")
    if C.EPRTR_SOURCE == "csv2017" and not have_csv or C.EPRTR_SOURCE == "duckdb" and duck is None:
        sys.exit(f"The selected source ({C.EPRTR_SOURCE}) is missing from pollutants/. Run 01_check_files.py.")

    old = new = None
    if have_csv:
        say("Converting csv2017 ...")
        old = convert_csv2017()
    if duck is not None:
        say(f"Converting duckdb (through {C.DUCKDB_MAX_YEAR}) ...")
        new = convert_duckdb(duck)

    xw = None
    if old is not None and new is not None:
        say("Matching facilities across sources (for employee counts) ...")
        xw = match_sources(old[2], old[3], new[2])
        xw_path = C.CONVERTED_DIR / "crosswalk_csv2017_duckdb.csv"
        C.CONVERTED_DIR.mkdir(parents=True, exist_ok=True)
        xw.to_csv(xw_path, index=False)
        far = (xw["dist_m"] > 1000).mean()
        say(f"Wrote {xw_path.name}: {len(xw):,} matched facilities "
            f"({xw['match'].value_counts().to_dict()}); {far:.1%} of matches are more than 1 km apart")

    # Missing activity codes in the DuckDB file: take the matched CSV-export
    # facility's activity (its most common one from 2007 on) where there is a match.
    if xw is not None:
        fy_new = new[0]
        miss = fy_new["activity"].isna()
        old_fy = old[0][old[0]["year"] >= 2007].dropna(subset=["activity"])
        old_act = old_fy.groupby("facility_id")["activity"].agg(lambda a: a.mode().iloc[0])
        fill = fy_new.loc[miss, "facility_id"].map(xw.set_index("new_id")["old_id"]).map(old_act)
        fy_new.loc[miss, "activity"] = fill
        say(f"  duckdb: activity code missing for {miss.sum():,} facility-years; "
            f"{fill.notna().sum():,} filled from the matched CSV-export facility")
    for src in [old, new]:
        if src is not None:
            src[0]["activity"] = src[0]["activity"].fillna("unknown")   # kept as its own activity group

    if old is not None:
        fy, rel, _, _, emp = old
        fac = facility_table(fy, emp, "csv2017", new[3] if new is not None else None, "duckdb",
                             xw, "old_id", "new_id")
        write("csv2017", fy, rel, fac)
    if new is not None:
        fy, rel, _, emp = new
        fac = facility_table(fy, emp, "duckdb", old[4] if old is not None else None, "csv2017",
                             xw, "new_id", "old_id")
        write("duckdb", fy, rel, fac)
    say("Done. Next: python code/02_build_panel.py  (uses EPRTR_SOURCE = %s)" % C.EPRTR_SOURCE)


if __name__ == "__main__":
    main()
