"""
02b_pair_composition.py -- Which borders identify the non-EU coefficient?

Run on the LOGIN NODE after 02_build_panel.py (no estimation; reads panel.csv):
    python code/02b_pair_composition.py

Why
---
In every model the phi coefficient (beta1) is the effect of foreign exposure
when the downstream neighbour is NOT an EU partner (EUpair = 0); the
interaction beta2 is the EU - non-EU difference. beta1 is therefore identified
only by exposed facilities in non-EU pairs, and it matters which borders those
are. This script counts them, with particular attention to EU facilities whose
water flows into Switzerland (the largest non-EU land border in the
industrial core; robustness check R9 drops it).

Definitions (same as the panel and the models)
----------------------------------------------
    exposed       phi > 0 (border event within POP_WINDOW_KM, foreign residents
                  within POP_BUFFER_KM of the river); also reported for
                  Cross = 1 (border event within 25 km, check R1)
    downstream    cross_country: the first foreign country the water reaches
    home EU       the facility's country is an EU member in that year
                  (config.is_eu, so the UK leaves in 2020)
    pair type     EU pair       both EU in that year (eu_pair = 1)
                  EU -> non-EU  home EU, downstream not EU (e.g. DE -> CH)
                  non-EU -> EU  home not EU, downstream EU (e.g. CH -> DE)
                  non-EU -> non-EU
    rows          facility x pollutant x year rows; "regression rows" are
                  those with a water threshold (the outcome y_thr is defined),
                  i.e. the rows the models actually use (before fepois drops
                  all-zero fixed-effect groups)

Writes to output/pair_composition/:
    summary.csv        the headline shares (EU -> CH among non-EU-pair rows,
                       facilities and phi mass), for phi > 0 and for Cross = 1
    by_pair_type.csv   rows, facilities and phi mass by pair type
    by_downstream.csv  the same by pair type x home country x downstream country
    by_year.csv        non-EU-pair rows by year and pair type (shows the UK
                       switching from EU pair to non-EU pair in 2020)
    report.txt         everything above, printed
"""

from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

OUT_DIR = C.OUTPUT_DIR / "pair_composition"
FOCUS_COUNTRY = "CH"          # downstream country of interest (Switzerland)
COLS = ["facility_id", "pollutant", "year", "country", "cross_country", "eu_pair",
        "phi", "cross", "threshold_kg"]


def pair_type(home_eu, down_eu):
    if home_eu and down_eu:
        return "EU pair"
    if home_eu:
        return "EU -> non-EU"
    if down_eu:
        return "non-EU -> EU"
    return "non-EU -> non-EU"


def counts(df, by):
    """Rows, regression rows, facilities and phi mass by the columns in `by`."""
    g = df.groupby(by, dropna=False)
    out = pd.DataFrame({
        "rows": g.size(),
        "regression_rows": g["reg_row"].sum(),
        "facilities": g["facility_id"].nunique(),
        "phi_mass": g["phi"].sum(),                 # sum of phi over rows: a rough identification weight
    }).reset_index()
    return out


def main():
    lines = []

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg)
        lines.append(msg)

    hdr = pd.read_csv(C.PANEL_CSV, nrows=0).columns
    missing = [c for c in COLS if c not in hdr]
    if missing:
        sys.exit(f"panel.csv lacks {missing}; rerun python code/02_build_panel.py")
    p = pd.read_csv(C.PANEL_CSV, usecols=COLS, low_memory=False)
    p["reg_row"] = p["threshold_kg"].notna()
    say(f"Panel: {len(p):,} rows ({p['reg_row'].sum():,} with a water threshold), "
        f"{p['facility_id'].nunique():,} facilities, years {p['year'].min()}-{p['year'].max()}")

    # EU status of each side, year by year (config.is_eu handles GB/UK, GR/EL codes and Brexit).
    p["home_eu"] = [C.is_eu(c, y) for c, y in zip(p["country"], p["year"])]
    p["down_eu"] = [isinstance(cc, str) and C.is_eu(cc, y) for cc, y in zip(p["cross_country"], p["year"])]
    p["pair_type"] = [pair_type(h, d) if isinstance(cc, str) else "no foreign country downstream"
                      for h, d, cc in zip(p["home_eu"], p["down_eu"], p["cross_country"])]
    p["down"] = p["cross_country"].map(lambda x: C.canon_country(x) if isinstance(x, str) else x)
    p["home"] = p["country"].map(C.canon_country)

    # Consistency check against the panel's own eu_pair.
    bad = ((p["pair_type"] == "EU pair").astype(int) != p["eu_pair"]) & p["cross_country"].notna()
    if bad.any():
        say(f"WARNING: {bad.sum():,} rows where the recomputed EU pair differs from panel eu_pair "
            f"(e.g. {p.loc[bad, ['country', 'cross_country', 'year', 'eu_pair']].head(3).to_dict('records')})")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary, by_type_all, by_down_all, by_year_all = [], [], [], []

    for label, mask in [("phi > 0 (main treatment)", p["phi"] > 0),
                        ("Cross = 1 (25 km, check R1)", p["cross"] == 1)]:
        x = p[mask].copy()
        x["exposure"] = label
        say("")
        say("=" * 90)
        say(f"Exposed facilities: {label}")
        say("=" * 90)

        bt = counts(x, ["exposure", "pair_type"])
        by_type_all.append(bt)
        say(bt.drop(columns="exposure").to_string(index=False, float_format=lambda v: f"{v:,.1f}"))

        non = x[x["pair_type"] != "EU pair"]                     # rows that identify beta1
        eu_to = non[non["pair_type"] == "EU -> non-EU"]
        focus = eu_to[eu_to["down"] == FOCUS_COUNTRY]
        any_focus = non[non["down"] == FOCUS_COUNTRY]

        def share(a, b, col=None):
            if col is None:
                return len(a) / len(b) if len(b) else float("nan")
            if col == "facility_id":
                return a[col].nunique() / b[col].nunique() if len(b) else float("nan")
            return a[col].sum() / b[col].sum() if b[col].sum() else float("nan")

        for base_name, base in [("all non-EU-pair exposed", non), ("EU -> non-EU exposed", eu_to)]:
            rb = base[base["reg_row"]]
            rf = focus[focus["reg_row"]]
            summary.append({
                "exposure": label,
                "denominator": base_name,
                "numerator": f"EU -> {FOCUS_COUNTRY}",
                "rows": len(focus), "rows_denominator": len(base),
                "share_rows": share(focus, base),
                "regression_rows": len(rf), "regression_rows_denominator": len(rb),
                "share_regression_rows": share(rf, rb),
                "facilities": focus["facility_id"].nunique(),
                "facilities_denominator": base["facility_id"].nunique(),
                "share_facilities": share(focus, base, "facility_id"),
                "share_phi_mass": share(focus, base, "phi"),
            })
        # Any facility draining into the focus country (EU and non-EU homes; CH -> CH cannot occur).
        summary.append({
            "exposure": label, "denominator": "all non-EU-pair exposed",
            "numerator": f"any -> {FOCUS_COUNTRY}",
            "rows": len(any_focus), "rows_denominator": len(non), "share_rows": share(any_focus, non),
            "regression_rows": any_focus["reg_row"].sum(), "regression_rows_denominator": non["reg_row"].sum(),
            "share_regression_rows": share(any_focus[any_focus["reg_row"]], non[non["reg_row"]]),
            "facilities": any_focus["facility_id"].nunique(), "facilities_denominator": non["facility_id"].nunique(),
            "share_facilities": share(any_focus, non, "facility_id"), "share_phi_mass": share(any_focus, non, "phi"),
        })
        # And the reverse direction: Swiss facilities draining into the EU.
        from_focus = non[(non["home"] == FOCUS_COUNTRY)]
        summary.append({
            "exposure": label, "denominator": "all non-EU-pair exposed",
            "numerator": f"{FOCUS_COUNTRY} -> any",
            "rows": len(from_focus), "rows_denominator": len(non), "share_rows": share(from_focus, non),
            "regression_rows": from_focus["reg_row"].sum(), "regression_rows_denominator": non["reg_row"].sum(),
            "share_regression_rows": share(from_focus[from_focus["reg_row"]], non[non["reg_row"]]),
            "facilities": from_focus["facility_id"].nunique(), "facilities_denominator": non["facility_id"].nunique(),
            "share_facilities": share(from_focus, non, "facility_id"), "share_phi_mass": share(from_focus, non, "phi"),
        })

        say("")
        say(f"Non-EU-pair exposed rows (these identify beta1): {len(non):,} rows "
            f"({non['reg_row'].sum():,} regression rows), {non['facility_id'].nunique():,} facilities")
        for s in summary[-4:]:
            say(f"  {s['numerator']:>10} among {s['denominator']:<24}: "
                f"{s['rows']:>7,} of {s['rows_denominator']:>7,} rows ({100 * s['share_rows']:5.1f}%), "
                f"regression rows {100 * s['share_regression_rows']:5.1f}%, "
                f"{s['facilities']:>4,} of {s['facilities_denominator']:>4,} facilities "
                f"({100 * s['share_facilities']:5.1f}%), phi mass {100 * s['share_phi_mass']:5.1f}%")

        bd = counts(non, ["exposure", "pair_type", "home", "down"]).sort_values("rows", ascending=False)
        by_down_all.append(bd)
        say("")
        say("Non-EU-pair exposed rows by direction (top 20):")
        say(bd.drop(columns="exposure").head(20).to_string(index=False, float_format=lambda v: f"{v:,.1f}"))

        by = counts(non, ["exposure", "year", "pair_type"]).sort_values(["year", "pair_type"])
        by_year_all.append(by)

    pd.DataFrame(summary).to_csv(OUT_DIR / "summary.csv", index=False)
    pd.concat(by_type_all).to_csv(OUT_DIR / "by_pair_type.csv", index=False)
    pd.concat(by_down_all).to_csv(OUT_DIR / "by_downstream.csv", index=False)
    pd.concat(by_year_all).to_csv(OUT_DIR / "by_year.csv", index=False)
    say("")
    say("Notes: 'phi mass' = sum of phi over rows, a rough guide to how much each group weighs in")
    say("identifying beta1. Rows by year are in by_year.csv (the UK moves to non-EU pairs in 2020).")
    say(f"Wrote summary.csv, by_pair_type.csv, by_downstream.csv, by_year.csv, report.txt to {OUT_DIR}")
    (OUT_DIR / "report.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
