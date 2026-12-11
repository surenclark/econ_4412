library(data.table)
d <- fread("output/panel.csv")
f <- unique(d[, .(facility_id, country, cross, cross_type, cross_country, basin_l5, internal, year)])
fx <- f[, .(internal_any = max(internal)), by = .(facility_id, country, cross, cross_type, cross_country, basin_l5)]
cr <- fx[cross == 1]

cr[, .N, by = cross_type]                                # crossing / boundary_river / boundary_downstream
cr[, .N, by = .(internal_any)]                            # internal vs external crossers
cr[, .N, by = .(country, cross_country)][order(-N)][1:15] # main country pairs
cr[, .N, by = basin_l5][order(-N)][, .(basins = .N, top5_share = sum(head(N, 5)) / sum(N))]
# countries with BOTH internal and external crossers (these identify beta_2 under country x year FE)
cr[, .(int = sum(internal_any == 1), ext = sum(internal_any == 0)), by = country][int > 0 & ext > 0]

print(cr[is.na(cross_country) | cross_country == ""])
print(cr[internal_any == 0, .N, by = .(country, cross_country)][order(-N)])