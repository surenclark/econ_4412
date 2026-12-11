import pandas as pd
p = pd.read_csv("output/panel.csv", low_memory=False)
p["y_thr"] = p.releases_kg / p.threshold_kg
ids = ["RS.EEA/124105.FACILITY", "RS.SEPA.NRIZ/FACILITY.000000029",
       "RS.EEA/124106.FACILITY", "RS.SEPA.NRIZ/FACILITY.000000030",
       "RS.EEA/159622.FACILITY", "RS.SEPA.NRIZ/FACILITY.000000031"]
s = p[p.facility_id.isin(ids) & p.y_thr.notna()]

# 1. Duplicates: which years does each ID report, and where is it?
print(s.groupby("facility_id").agg(first_year=("year", "min"), last_year=("year", "max"),
                                   years=("year", "nunique"), lat=("lat", "first"), lon=("lon", "first")))

# 2. What drives the totals: pollutant x year for the two big plants
big = s[s.facility_id.isin(ids[:4])]
print(big.pivot_table(index=["facility_id", "pollutant"], columns="year", values="y_thr",
                      aggfunc="sum").round(0).to_string())

# 3. Their share of ALL exposed non-EU-pair releases in the whole panel
ex = p[(p.phi > 0) & (p.eu_pair == 0) & p.y_thr.notna()]
print("share:", ex[ex.facility_id.isin(ids)].y_thr.sum() / ex.y_thr.sum())