"""
config.py -- Shared settings for the transboundary water pollution pipeline.

Every script in code/ imports this file, so each setting lives in exactly one
place. Change a value here and re-run the scripts that use it.

Folder layout (relative to BASE_DIR):
    hydrorivers/   HydroRIVERS v1.0, Europe tile, shapefile (HydroRIVERS_v10_eu.*)
    pollutants/    E-PRTR data, two interchangeable sources (EPRTR_SOURCE below):
                     - 2007-2017 CSV export (dbo.PUBLISH_*.csv)
                     - EEA Industrial Reporting DuckDB, 2007-2024 (eprtr_v*_2007-*.duckdb)
    misc_data/     population rasters, country polygons, GDP, SDG 6.3.1, HydroBASINS
    output/        everything the pipeline writes
    code/          these scripts

All distances are in kilometres unless the name ends in _M (metres).
"""

import os
import re
from pathlib import Path

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
# BASE_DIR defaults to the folder that contains code/ (i.e. 4412_final).
# Override with an environment variable if needed:  export PROJECT_DIR=/path/4412_final
BASE_DIR = Path(os.environ.get("PROJECT_DIR", Path(__file__).resolve().parents[1]))

HYDRO_DIR = BASE_DIR / "hydrorivers"
POLLUTANT_DIR = BASE_DIR / "pollutants"
MISC_DIR = BASE_DIR / "misc_data"
OUTPUT_DIR = BASE_DIR / "output"

PANEL_CSV = OUTPUT_DIR / "panel.csv"                  # one row per facility x pollutant x year
FACILITY_CSV = OUTPUT_DIR / "facilities.csv"          # one row per facility (geography)
DROPPED_CSV = OUTPUT_DIR / "dropped_facilities.csv"   # facilities removed, with the reason
PATHS_GPKG = OUTPUT_DIR / "downstream_paths.gpkg"     # traced river paths, used by the maps

# E-PRTR water reporting thresholds (Regulation (EC) 166/2006, Annex II), kg/year,
# one row per PollutantCode; blank = no water threshold. Used for model 10, whose
# outcome is releases_kg / threshold_kg. Hand-transcribed: verify before publishing.
THRESHOLD_CSV = MISC_DIR / "eprtr_water_thresholds.csv"
# EU membership by country and year, written by 02 for the randomization inference.
EU_MEMBERSHIP_CSV = OUTPUT_DIR / "eu_membership.csv"

# ---------------------------------------------------------------------------
# Basin characteristics (built by 02; used by test 6 in 04e_basin_diagnostics.R)
# ---------------------------------------------------------------------------
# International river commissions, one row each, hand-coded (verify before
# publishing). Each is anchored by a marker point on its river's main stem:
#   scope "system"   -> every reach draining to the same outlet as the marker
#                       (HydroRIVERS MAIN_RIV), e.g. the whole Rhine or Danube;
#   scope "upstream" -> every reach upstream of the marker, for sub-basin and
#                       lake commissions (Moselle-Saar, Sava, Lake Constance ...).
# A reach can belong to several commissions (e.g. the Moselle: IKSMS and ICPR).
RIVER_COMMISSIONS_CSV = MISC_DIR / "river_commissions.csv"
# A marker snaps to the reach with the largest mean discharge within this
# distance (so it lands on the main stem, not a tributary) ...
MARKER_SEARCH_KM = 5
# ... and 02 warns if that reach's discharge differs from the table's rough
# expected_q_cms by more than this factor (a sign it snapped to the wrong river).
MARKER_Q_TOLERANCE = 4
# A river system or level-5 basin counts as international if at least two
# countries each hold at least this much of its river length (km). Avoids
# counting a river that only touches a border.
INTL_MIN_RIVER_KM = 10
# E-PRTR Annex I sectors (first number of the activity code), for the basin
# industrial-mix shares.
SECTOR_NAMES = {1: "energy", 2: "metals", 3: "minerals", 4: "chemicals", 5: "waste_water",
                6: "paper_wood", 7: "livestock_aquaculture", 8: "food", 9: "other"}
BASIN_CHAR_CSV = OUTPUT_DIR / "basin_characteristics.csv"
MAP_DIR = OUTPUT_DIR / "maps"
HIST_DIR = OUTPUT_DIR / "histograms"                  # one discharge histogram per pollutant
REG_DIR = OUTPUT_DIR / "regressions"

# ---------------------------------------------------------------------------
# E-PRTR data source
# ---------------------------------------------------------------------------
# Two sources can feed the pipeline. 02a_convert.py converts whichever are
# present in pollutants/ into one common format (output/converted/<source>/);
# 02_build_panel.py then reads the converted files of EPRTR_SOURCE:
#   "csv2017" -- the E-PRTR CSV export (dbo.PUBLISH_*.csv), 2007-2017
#   "duckdb"  -- the EEA Industrial Reporting database (E-PRTR successor),
#                2007-2024 in the file; used through DUCKDB_MAX_YEAR
# Override for one run with:  EPRTR_SOURCE=csv2017 python code/02_build_panel.py
EPRTR_SOURCE = os.environ.get("EPRTR_SOURCE", "duckdb")
DUCKDB_PATTERNS = ["eprtr_v*_2007-*.duckdb", "*.duckdb"]
# Last year used from the DuckDB file. 2023-2024 are incomplete (no 2023 data
# for CH, CZ, SK, LT, IS, MT; no 2024 data for CY either), so stop at 2022.
DUCKDB_MAX_YEAR = 2022
# The DuckDB file stores one latitude/longitude per facility, in WGS 84.
DUCKDB_CRS = "EPSG:4326"

CONVERTED_DIR = OUTPUT_DIR / "converted"


def converted_dir(source=None):
    """Folder holding the converted files of one source (default: EPRTR_SOURCE)."""
    return CONVERTED_DIR / (source or EPRTR_SOURCE)


# Old <-> new facility matching (02a_convert.py), used only to carry employee
# counts across sources (facility size is kept as a robustness variable):
#   1. facility ID: an ID in the new database equals the old FacilityID, same
#      country, and the two locations are within MATCH_ID_GUARD_KM (the guard
#      rejects coincidentally equal numbers);
#   2. national ID: the new thematic ID or the code inside the new facility ID
#      (".../CAED/<code>.FACILITY") equals one of the facility's old national
#      IDs, same country (nearest candidate if several);
#   3. location: nearest still-unmatched facility in the same country within
#      MATCH_LOCATION_M metres (one-to-one).
MATCH_ID_GUARD_KM = 1.0
MATCH_LOCATION_M = 500

# Country codes: the pipeline uses GISCO / Eurostat codes (UK, EL), as in the
# border file and the CSV export. The DuckDB file uses ISO codes for these two.
COUNTRY_CODE_MAP = {"GB": "UK", "GR": "EL"}


def canon_country(code):
    """Pipeline (GISCO) country code for any source code."""
    return COUNTRY_CODE_MAP.get(code, code)


# Pollutant codes: the pipeline uses the CSV export's codes (which the
# water-threshold table is keyed on). DuckDB code -> pipeline code:
POLLUTANT_CODE_MAP = {
    "ALACHLOR": "ALACHLOR",
    "ALDRIN": "ALDRIN",
    "ANTHRACENE": "ANTHRACENE",
    "ASANDCOMPOUNDS": "AS AND COMPOUNDS",
    "ASBESTOS": "ASBESTOS",
    "ATRAZINE": "ATRAZINE",
    "BENZENE": "BENZENE",
    "BENZO(G,H,I)PERYLENE": "BENZO(G,H,I)PERYLENE",
    "CDANDCOMPOUNDS": "CD AND COMPOUNDS",
    "CFCS": "CFCS",
    "CH4": "CH4",
    "CHLORDECONE": "CHLORDECONE",
    "CHLORFENVINPHOS": "CHLORFENVINPHOS",
    "CHLORIDES": "CHLORIDES",
    "CHLORINEANDINORGANICCOMPOUNDS": "CHLORINE AND INORGANIC COMPOUNDS",
    "CHLORO-ALKANES(C10-13)": "CHLORO-ALKANES (C10-13)",
    "CHLORPYRIFOS": "CHLORPYRIFOS",
    "CLORDANE": "CLORDANE",
    "CO": "CO",
    "CO2": "CO2",
    "CO2EXCLBIOMASS": "CO2 EXCL BIOMASS",
    "CONFIDENTIAL": "CONFIDENTIAL",
    "CRANDCOMPOUNDS": "CR AND COMPOUNDS",
    "CUANDCOMPOUNDS": "CU AND COMPOUNDS",
    "CYANIDES": "CYANIDES",
    "DCE-1,2": "DICHLOROETHANE-1,2 (DCE)",
    "DCM": "DICHLOROMETHANE (DCM)",
    "DDT": "DDT",
    "DEHP": "DEHP",
    "DIELDRIN": "DIELDRIN",
    "DIURON": "DIURON",
    "ENDOSULPHAN": "ENDOSULPHAN",
    "ENDRIN": "ENDRIN",
    "ETHYLBENZENE": "ETHYLBENZENE",
    "ETHYLENEOXIDE": "ETHYLENE OXIDE",
    "FLUORANTHENE": "FLUORANTHENE",
    "FLUORIDES": "FLUORIDES",
    "FLUORINEANDINORGANICCOMPOUNDS": "FLUORINE AND INORGANIC COMPOUNDS",
    "HALOGENATEDORGANICCOMPOUNDS": "HALOGENATED ORGANIC COMPOUNDS",
    "HALONS": "HALONS",
    "HCB": "HEXACHLOROBENZENE (HCB)",
    "HCBD": "HEXACHLOROBUTADIENE (HCBD)",
    "HCFCS": "HCFCS",
    "HCH": "HEXACHLOROCYCLOHEXANE(HCH)",
    "HCN": "HCN",
    "HEPTACHLOR": "HEPTACHLOR",
    "HEXABROMOBIPHENYL": "HEXABROMOBIPHENYL",
    "HFCS": "HFCS",
    "HGANDCOMPOUNDS": "HG AND COMPOUNDS",
    "ISODRIN": "ISODRIN",
    "ISOPROTURON": "ISOPROTURON",
    "LINDANE": "LINDANE",
    "MIREX": "MIREX",
    "N2O": "N2O",
    "NAPHTHALENE": "NAPHTHALENE",
    "NH3": "NH3",
    "NIANDCOMPOUNDS": "NI AND COMPOUNDS",
    "NMVOC": "NMVOC",
    "NOX": "NOX",
    "NPANDNPES": "NP/NPES",
    "OCTYLPHENOLSANDOCTYLPHENOLETHOXYLATES": "OCTYLPHENOLS AND OCTYLPHENOL ETHOXYLATES",
    "ORGANOTINCOMPOUNDS": "ORGANOTIN - COMPOUNDS",
    "PAHS": "POLYCYCLIC AROMATIC HYDROCARBONS",
    "PBANDCOMPOUNDS": "PB AND COMPOUNDS",
    "PBDE": "BROMINATED DIPHENYLETHER",
    "PCBS": "POLYCHLORINATED BIPHENYLS (PCBS)",
    "PCDD+PCDF(DIOXINS+FURANS)": "PCDD+PCDF (DIOXINS+FURANS)",
    "PCP": "PENTACHLOROPHENOL (PCP)",
    "PENTACHLOROBENZENE": "PENTACHLOROBENZENE",
    "PER": "TETRACHLOROETHYLENE (PER)",
    "PFCS": "PFCS",
    "PHENOLS": "PHENOLS",
    "PM10": "PM10",
    "PM2.5": "PM2.5",
    "SF6": "SF6",
    "SIMAZINE": "SIMAZINE",
    "SOX": "SOX",
    "TCB": "TRICHLOROBENZENES (TCB)",
    "TCE-1,1,1": "TRICHLOROETHANE-1,1,1 (TCE)",
    "TCM": "TETRACHLOROMETHANE (TCM)",
    "TETRACHLOROETHANE-1,1,2,2": "TETRACHLOROETHANE-1,1,2,2",
    "TOC": "TOTAL ORGANIC CARBON (TOC)",
    "TOLUENE": "TOLUENE",
    "TOTALNITROGEN": "TOTAL - NITROGEN",
    "TOTALPHOSPHORUS": "TOTAL - PHOSPHORUS",
    "TOXAPHENE": "TOXAPHENE",
    "TRI": "TRICHLOROETHYLENE (TRI)",
    "TRIBUTYLTINANDCOMPOUNDS": "TRIBUTYLTIN AND COMPOUNDS",
    "TRICHLOROMETHANE": "TRICHLOROMETHANE",
    "TRIFLURALIN": "TRIFLURALIN",
    "TRIPHENYLTINANDCOMPOUNDS": "TRIPHENYLTIN AND COMPOUNDS",
    "VINYLCHLORIDE": "VINYL CHLORIDE",
    "XYLENES": "XYLENES",
    "ZNANDCOMPOUNDS": "ZN AND COMPOUNDS",
}


def canon_activity(code):
    """Pipeline E-PRTR Annex I activity code: number + first letter level.

    The CSV export writes "2.(c)", the DuckDB file "2(c)" or finer "2(c)(iii)";
    all become "2(c)", so activity x year fixed effects mean the same thing
    in both sources. Codes that do not look like Annex I codes are returned as is.
    """
    if not isinstance(code, str):
        return None
    m = re.match(r"\s*(\d+)\.?\s*(\([a-z]\))?", code)
    return (m.group(1) + (m.group(2) or "")) if m else code


# ---------------------------------------------------------------------------
# Computing
# ---------------------------------------------------------------------------
N_CORES = int(os.environ.get("N_CORES", 20))   # worker processes for the per-facility geography step
RANDOM_SEED = 4412  # used by the map script when choosing facilities

# Maps (03_maps.py): how many maps to draw, and the margin around each traced
# river path. The script tries to show one facility of each crossing type
# (crossing, boundary_river, boundary_downstream) and fills the rest at random.
MAP_N = 3
MAP_MARGIN_KM = 12

# ---------------------------------------------------------------------------
# Sample
# ---------------------------------------------------------------------------
# E-PRTR starts in 2007; the 2001 and 2004 rows are the older EPER register
# (different thresholds, pollutant lists and activity codes). Set to None to
# keep every year in the file. The last year is always detected from the data.
MIN_YEAR = 2007

# Countries dropped entirely (islands with no international land border).
EXCLUDE_COUNTRIES = ["CY", "MT", "IS"]

# Facilities outside this longitude/latitude box (WGS84) are dropped as
# "outside mainland Europe" (e.g. French overseas departments, Canary
# Islands, Azores, Madeira).
EUROPE_BBOX = dict(lon_min=-11.0, lon_max=45.0, lat_min=35.0, lat_max=72.0)

# Release medium used as the outcome (direct releases to water).
RELEASE_MEDIUM = "WATER"

# ---------------------------------------------------------------------------
# Coordinate reference systems
# ---------------------------------------------------------------------------
# All distance and length calculations are done in ETRS89 / LAEA Europe
# (EPSG:3035), an equal-area projection in metres. E-PRTR coordinates are
# converted from the CRS each national report declares (EPSG:4326 WGS 84 or
# EPSG:4258 ETRS89). Population rasters are in World Mollweide (ESRI:54009),
# so buffers are re-projected into that CRS before population is summed.
WORK_CRS = "EPSG:3035"
WGS84 = "EPSG:4326"
GHSL_CRS = "ESRI:54009"

# ---------------------------------------------------------------------------
# Snapping facilities to rivers
# ---------------------------------------------------------------------------
SNAP_TOL_KM = 3.0     # snap to the nearest reach within this distance...
SNAP_MIN_ORDER = 2    # ...among reaches with Strahler order >= this (order 3, 2 km kept as robustness)

# ---------------------------------------------------------------------------
# Border crossing
# ---------------------------------------------------------------------------
CROSS_THRESHOLD_KM = 25                      # main Cross_i definition
CROSS_ALT_THRESHOLDS_KM = [10, 50, 100]      # robustness versions of Cross_i
CROSS_DIST_BIN_EDGES_KM = [0, 10, 25, 50, 100]  # crossing-distance bins (0-10, 10-25, 25-50, 50-100)

# Boundary rivers (rivers that FORM the border). Rule, applied to the traced
# downstream path (sampled every 100 m), starting at the facility's snap point:
#   1. mark every path point within BOUNDARY_BUFFER_M of an international land
#      border (the "border band");
#   2. join consecutive marked points into stretches, bridging gaps shorter
#      than BOUNDARY_GAP_M (river and border lines come from maps at different
#      scales, so a true boundary river weaves in and out of the band);
#   3. a stretch counts as a boundary stretch only if it is at least
#      BOUNDARY_MIN_RUN_KM long. A river crossing the border at angle theta
#      spends about (2 * BOUNDARY_BUFFER_M) / sin(theta) in the band: ~1 km at
#      90 deg, ~1.4 km at 45 deg, 2 km at 30 deg. So with 500 m and 2 km,
#      anything steeper than ~30 deg is a crossing, not a boundary river.
# If the first boundary stretch starts at the snap point (within
# BOUNDARY_GAP_M), the facility is on a boundary river: Cross = 1 at
# distance 0 and boundary_river = 1. If it starts further downstream, see
# BOUNDARY_DOWNSTREAM_COUNTS_AS_CROSSING below.
# (Replaces the earlier rule "at least 50% of a reach within 500 m", which
#  flagged short reaches cutting straight across a border.)
BOUNDARY_BUFFER_M = 500
BOUNDARY_GAP_M = 300
BOUNDARY_MIN_RUN_KM = 2.0
# A border stretch that runs all the way to the END of the traced path counts
# as a boundary stretch even if shorter than BOUNDARY_MIN_RUN_KM, provided the
# path ends before TRACE_MAX_KM (i.e. the river reaches its outlet, or the end
# of the river data, while still on the border -- e.g. a plant near the mouth
# of the Minho, Bidasoa or Narva). Paths cut at TRACE_MAX_KM still need the
# full minimum, since we cannot see whether the river leaves the border.
BOUNDARY_RUN_TO_END_COUNTS = True

# Microstates that do NOT count as separate countries: each is merged into
# the surrounding country before borders are computed, so a river entering
# it is not a crossing. (Andorra and Liechtenstein stay as countries.)
MERGE_INTO_NEIGHBOUR = {"VA": "IT", "SM": "IT", "MC": "FR"}


def merge_microstates(countries):
    """Fold the microstates in MERGE_INTO_NEIGHBOUR into their neighbour (GeoDataFrame with CNTR_ID)."""
    import shapely
    cn = countries.copy()
    for small, big in MERGE_INTO_NEIGHBOUR.items():
        s, b = cn["CNTR_ID"] == small, cn["CNTR_ID"] == big
        if s.any() and b.any():
            merged = shapely.union_all(cn.loc[s | b].geometry.values).buffer(0)
            cn.at[cn.index[b][0], "geometry"] = merged
            cn = cn[~s]
    return cn.reset_index(drop=True)


# If the river becomes a boundary river further downstream (e.g. a German
# tributary that joins the Rhine where it forms the French-German border),
# count that as a crossing at the point where the boundary stretch begins.
# Set to False to count only rivers that physically enter another country.
BOUNDARY_DOWNSTREAM_COUNTS_AS_CROSSING = True

# How far downstream to trace each river (must cover every threshold above
# and the population window below).
TRACE_MAX_KM = 100

# ---------------------------------------------------------------------------
# Distance to border (straight line) bins
# ---------------------------------------------------------------------------
# Bins: 0-5, 5-10, 10-25, 25-50, 50-100, over 100 km (reference).
DIST_BIN_EDGES_KM = [0, 5, 10, 25, 50, 100, float("inf")]
DIST_BIN_LABELS = ["0-5", "5-10", "10-25", "25-50", "50-100", "100+"]

# ---------------------------------------------------------------------------
# River size
# ---------------------------------------------------------------------------
# Strahler order bins: 1-3, 4-5, 6+
ORDER_BIN_EDGES = [0, 3, 5, float("inf")]
ORDER_BIN_LABELS = ["1-3", "4-5", "6+"]

# ---------------------------------------------------------------------------
# Sea
# ---------------------------------------------------------------------------
# sea_25 = 1 if the river reaches the sea (HydroRIVERS NEXT_DOWN = 0 and
# ENDORHEIC = 0) within this along-river distance.
SEA_WINDOW_KM = 25

# ---------------------------------------------------------------------------
# Downstream population
# ---------------------------------------------------------------------------
# Total population living within POP_BUFFER_KM of the river along the first
# POP_WINDOW_KM downstream of the facility, counting both sides of any
# border. No distance decay. Split into domestic and foreign to get phi.
POP_BUFFER_KM = 5
POP_WINDOW_KM = 50
# Robustness versions of the foreign share phi (and of N, so that phi and N
# always describe the same population). Each (buffer_km, window_km) pair adds
# columns pop_total_b{B}_w{W}, pop_foreign_b{B}_w{W}, phi_b{B}_w{W} and
# log_N_b{B}_w{W}; used by the robustness models in models_spec.R.
#   window 25 / 100 km downstream (buffer 5 km), buffer 3 / 10 km (window 50 km)
PHI_ROBUST_SPECS = [(5, 25), (5, 100), (3, 50), (10, 50)]


def phi_suffix(buffer_km, window_km):
    """Column suffix for one robustness version of phi, e.g. '_b5_w25'."""
    return f"_b{buffer_km:g}_w{window_km:g}"

# ---------------------------------------------------------------------------
# Facility size
# ---------------------------------------------------------------------------
# NOT used in any model (dropped 2 Dec 2026: employee counts cover only about a
# third of facilities). Kept in facilities.csv / panel.csv as a robustness
# variable. Bins of the facility's earliest positive employee count, from
# either source (matched across sources by 02a_convert.py); "missing" otherwise.
SIZE_BIN_EDGES = [1, 50, 250, float("inf")]
SIZE_BIN_LABELS = ["1-49", "50-249", "250+"]

# ---------------------------------------------------------------------------
# Country-level moderators
# ---------------------------------------------------------------------------
# GDP per capita (World Bank NY.GDP.PCAP.PP.KD). Fixed at one year per
# country. None = use the first sample year (pre-period value).
GDP_YEAR = None

# Stringency = SDG 6.3.1, share of domestic wastewater safely treated
# (series EN_WWT_WWDS). 2020 is the earliest year available.
SDG_SERIES = "EN_WWT_WWDS"
SDG_YEAR = 2020

# EU membership (accession year; exit year for the UK). Internal_it = 1 when
# both the facility's country and the downstream country are EU members in
# year t. Croatia (2013) therefore switches from external to internal.
EU_ACCESSION = {
    "BE": 1958, "DE": 1958, "FR": 1958, "IT": 1958, "LU": 1958, "NL": 1958,
    "DK": 1973, "IE": 1973, "UK": 1973,
    "EL": 1981,
    "ES": 1986, "PT": 1986,
    "AT": 1995, "FI": 1995, "SE": 1995,
    "CY": 2004, "CZ": 2004, "EE": 2004, "HU": 2004, "LT": 2004, "LV": 2004,
    "MT": 2004, "PL": 2004, "SI": 2004, "SK": 2004,
    "BG": 2007, "RO": 2007,
    "HR": 2013,
}
# Exits: the United Kingdom (Great Britain and Northern Ireland) was a member
# through 2019; Brexit took effect 31 Jan 2020. Listed under both its GISCO
# code (UK) and its ISO code (GB, used by the DuckDB file).
EU_EXIT = {"UK": 2020, "GB": 2020}


def is_eu(cntr_id, year):
    """True if the country (GISCO, E-PRTR or ISO two-letter code) was an EU member in `year`."""
    cntr_id = canon_country(cntr_id)
    start = EU_ACCESSION.get(cntr_id)
    if start is None or year < start:
        return False
    end = EU_EXIT.get(cntr_id)
    return end is None or year < end


# ---------------------------------------------------------------------------
# Expected input files (used by 01_check_files.py and by the build script)
# ---------------------------------------------------------------------------
# Each entry: (folder, list of glob patterns; ANY match satisfies the pattern).
# E-PRTR exports sometimes name files "dbo.PUBLISH_X.csv" and sometimes
# "dbo_PUBLISH_X.csv", so both separators are accepted.
def _eprtr(table):
    return [f"dbo.PUBLISH_{table}.csv", f"dbo_PUBLISH_{table}.csv"]


# Population epoch used by the build (2005 = pre-period).
POP_EPOCH = "E2005"

# CSV-export tables that 02a_convert.py reads.
CSV2017_TABLES = ["FACILITYREPORT", "POLLUTANTRELEASE", "POLLUTANTRELEASEANDTRANSFERREPORT",
                  "EPER2EPRTR_ANNEXIACTIVITY"]
_EPRTR_FILES = {
    "csv2017": ("E-PRTR CSV export, 2007-2017 (EPRTR_SOURCE = csv2017)",
                [(POLLUTANT_DIR, _eprtr(t)) for t in CSV2017_TABLES]),
    "duckdb": ("E-PRTR / Industrial Reporting DuckDB, 2007-2024 (EPRTR_SOURCE = duckdb)",
               [(POLLUTANT_DIR, DUCKDB_PATTERNS)]),
}

EXPECTED_FILES = {
    # Only the selected source is required; the other is optional (if present,
    # 02a_convert.py converts it too and uses it to fill in employee counts).
    _EPRTR_FILES[EPRTR_SOURCE][0]: _EPRTR_FILES[EPRTR_SOURCE][1],
    "HydroRIVERS (river network shapefile)": [
        (HYDRO_DIR, [f"HydroRIVERS_v10_eu.{ext}"]) for ext in ["shp", "shx", "dbf", "prj"]
    ],
    "HydroBASINS (basin IDs, levels 5 and 12)": [
        (MISC_DIR, [f"hybas_eu_lev{lev}_v1c.{ext}", "hybas_eu_lev01-12_v1c.zip"])
        for lev in ["05", "12"] for ext in ["shp", "shx", "dbf"]
    ],
    # Only the epoch the build uses (POP_EPOCH, set below) is required.
    "Population (GHSL)": [
        (MISC_DIR, [f"GHS_POP_{POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.tif",
                    f"GHS_POP_{POP_EPOCH}_GLOBE_R2023A_54009_1000_V1_0.zip"])
    ],
    "Borders (GISCO country polygons)": [
        (MISC_DIR, ["CNTR_RG_01M_2024_3035.gpkg"]),
    ],
    "SDG 6.3.1 (stringency)": [
        (MISC_DIR, ["sdg6data_download*.csv"]),
    ],
    "GDP per capita (World Bank)": [
        (MISC_DIR, ["API_NY.GDP.PCAP.PP.KD*.csv"]),
    ],
    "River commission table (shipped with the code)": [
        (RIVER_COMMISSIONS_CSV.parent, [RIVER_COMMISSIONS_CSV.name]),
    ],
    "E-PRTR water thresholds (shipped with the code)": [
        (THRESHOLD_CSV.parent, [THRESHOLD_CSV.name]),
    ],
}


def find_file(folder, patterns):
    """Return the first existing, non-empty file in `folder` matching any glob pattern, else None."""
    for pat in patterns:
        for p in sorted(Path(folder).glob(pat)):
            if p.is_file() and p.stat().st_size > 0:
                return p
    return None
