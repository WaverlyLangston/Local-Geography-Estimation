# Publish tables: industry and occupation estimates for ZCTA, tract and county x ZCTA with reliability flags and sensitivity
# ranges across the variants; harmonized 2019-2023 ZCTA series (NAICS 2017/2022 and SOC hybrid/2018 components).
source("R/utils.R")
w <- function(...) p(WORK, ...)
LEVELS <- c(total = 0L, sector = 3L, naics3 = 4L, naics4 = 5L, naics5 = 6L, naics6 = 7L)
GEOS <- list(zcta = "zcta", tract = "tract", county_zcta = c("county", "zcta"))
code_map <- function(codes) { m <- rbind(data.table(k = codes, a = codes, d = 0L), ancestors(codes))[nlevel(a) %in% LEVELS]
  m[, .(k, K = a, lvl = nlevel(a))] }
bins <- function(x) cut(x, c(1, 10, 50, 250, 1000, Inf), right = FALSE, labels = c("1-9", "10-49", "50-249", "250-999", "1000+"))
ranges <- function(t, vc) {                                 # lo/hi across base and variants, half-width h relative to base
  for (c in vc) set(t, which(is.na(t[[c]])), c, 0)
  t[, `:=`(lo = do.call(pmin, .SD), hi = do.call(pmax, .SD)), .SDcols = vc]
  t[, `:=`(h = fifelse(E > 0, (hi - lo) / (2 * E), NA_real_), flags = fifelse(E < 10, "U", fifelse(E < 50, "L", "")))]
}
partial_zctas <- function() {
  rel <- fread(p(RAW, "census/tab20_zcta520_county20_natl.txt"), sep = "|", colClasses = "character", encoding = "UTF-8")
  rel <- rel[GEOID_ZCTA5_20 != ""][, `:=`(st = substr(GEOID_COUNTY_20, 1, 2), land = fcoalesce(suppressWarnings(as.numeric(AREALAND_PART)), 0))]
  unique(rel[st != "36" & GEOID_ZCTA5_20 %in% rel[st == "36", GEOID_ZCTA5_20] & land > 0, GEOID_ZCTA5_20])
}

publish_ind <- function(y, variants = character(0), out = OUT) {
  ctl <- readRDS(w(sprintf("s1/controls_%d.rds", y)))[grepl("^36[0-9]{3}$", area), .(county = area, own, K = ind, D)]
  partial <- partial_zctas(); load <- function(tag) readRDS(w(sprintf("s2/%s/pieces_%d.rds", tag, y)))
  base <- load("base"); cmap <- code_map(sort(unique(base$k)))
  agg <- function(pc, keys, flags) {
    cols <- if (flags) c("E", "E_fb") else "E"
    g <- pc[, lapply(.SD, sum), by = c(unique(c("county", keys)), "own", "k"), .SDcols = cols][cmap, on = "k", nomatch = 0, allow.cartesian = TRUE]
    if (flags) { g <- ctl[g, on = .(county, own, K)]; g[, E_s := fifelse(fcoalesce(as.numeric(D), 1) == 0, E, 0)]; cols <- c(cols, "E_s") }
    o <- g[, lapply(.SD, sum), by = c(keys, "own", "K", "lvl"), .SDcols = cols]
    rbind(o, o[, lapply(.SD, sum), by = c(keys, "K", "lvl"), .SDcols = cols][, own := 0L], use.names = TRUE)
  }
  vs <- lapply(setNames(nm = variants), load); diag <- list(year = y, variants = variants, partial_zctas = length(partial))
  for (geo in names(GEOS)) { keys <- GEOS[[geo]]; t <- agg(base, keys, TRUE)
    for (v in variants) t <- merge(t, setnames(agg(vs[[v]], keys, FALSE), "E", paste0("E_", v)), by = c(keys, "own", "K", "lvl"), all = TRUE)
    for (c in c("E_fb", "E_s")) set(t, which(is.na(t[[c]])), c, 0)
    ranges(t, c("E", sprintf("E_%s", variants)))
    t[, `:=`(phi = fifelse(E > 0, E_s / E, 0), psi = fifelse(E > 0, E_fb / E, 0))]
    t[, flags := paste0(flags, fifelse(phi > 0.5, "S", ""), fifelse(psi > 0.5, "F", ""))]
    if ("zcta" %in% keys) t[, `:=`(flags = paste0(flags, fifelse(zcta == "99999", "Z", "")), partial = zcta %in% partial)]
    t <- t[E > 0 | hi > 0][, `:=`(year = y, level = names(LEVELS)[match(lvl, LEVELS)], est = round(E))]
    t <- t[, c("year", keys, "own", "level", "K", "est", "E", "flags", "phi", "psi", "lo", "hi", "h", if ("zcta" %in% keys) "partial"), with = FALSE]
    setnames(t, c("K", "E"), c("naics", "est_unrounded"))
    t[, `:=`(phi = round(phi, 4), psi = round(psi, 4), h = round(h, 4), est_unrounded = round(est_unrounded, 2), lo = round(lo, 2), hi = round(hi, 2))]
    setorderv(t, c(keys, "own", "naics")); write_tab(t, p(out, sprintf("ind_%s_%d", geo, y)))
    tt <- t[level == "total" & own == 0]; d6 <- t[level == "naics6" & own == 0]
    dg <- list(rows = nrow(t), total_own0 = sum(tt$est_unrounded))
    for (fl in c("U", "L", "S", "F")) dg[[paste0("share_cells_", fl)]] <- mean(grepl(fl, t$flags))
    for (fl in c("U", "L", "S", "F")) dg[[paste0("share_jobs_naics6_", fl)]] <- d6[grepl(fl, flags), sum(est_unrounded)] / sum(d6$est_unrounded)
    if (length(variants)) { dh <- t[own == 0 & est_unrounded >= 1]; dg$median_h_by_bin <- as.list(dh[, .(m = median(h)), keyby = .(b = bins(est_unrounded))][, setNames(m, b)]) }
    diag[[geo]] <- dg }
  # statewide unknown-county rows (QCEW area 36999), kept out of every ZCTA
  u <- readRDS(w(sprintf("s2/base/unknown_county_%d.rds", y)))[, .(own, k = ind, x, D)]
  u <- u[code_map(sort(unique(u$k))), on = "k", nomatch = 0, allow.cartesian = TRUE][, E_s := fifelse(D == 0, x, 0)]
  uo <- u[, .(x = sum(x), E_s = sum(E_s)), by = .(own, K, lvl)]; u <- rbind(uo, uo[, .(x = sum(x), E_s = sum(E_s), own = 0L), by = .(K, lvl)], use.names = TRUE)
  u <- u[, .(year = y, geo = "unknown_county", own, level = names(LEVELS)[match(lvl, LEVELS)], naics = K, est = round(x), est_unrounded = x,
             phi = round(fifelse(x > 0, E_s / x, 0), 4))]
  write_tab(u, p(out, sprintf("ind_unknown_county_%d", y)))
  diag$unknown_county_total <- u[own == 0 & level == "total", sum(est_unrounded)]
  write_json(diag, p(out, sprintf("publish_diag_%d.json", y))); invisible(diag)
}

publish_occ <- function(y, variants = character(0), out = OUT) {
  src <- c(zcta = "occ_pieces", county_zcta = "occ_pieces", tract = "occ_tract")
  load <- function(tag, fn, keys) { o <- readRDS(w(sprintf("s3/%s/%s_%d.rds", tag, fn, y)))
    rbind(o[, .(E = sum(E), level = "detailed"), by = c(keys, "occ")],
          copy(o)[, occ := paste0(substr(occ, 1, 2), "-0000")][, .(E = sum(E), level = "major"), by = c(keys, "occ")],
          o[, .(occ = "00-0000", E = sum(E), level = "total"), by = keys], use.names = TRUE) }
  diag <- list(year = y, variants = variants)
  for (geo in names(src)) { keys <- GEOS[[geo]]; t <- load("base", src[[geo]], keys)
    for (v in variants) t <- merge(t, setnames(load(v, src[[geo]], keys), "E", paste0("E_", v)), by = c(keys, "occ", "level"), all = TRUE)
    ranges(t, c("E", sprintf("E_%s", variants)))
    if ("zcta" %in% keys) t[, flags := paste0(flags, fifelse(zcta == "99999", "Z", ""))]
    t <- t[E > 0 | hi > 0][, `:=`(year = y, est = round(E))]
    t <- t[, c("year", keys, "level", "occ", "est", "E", "flags", "lo", "hi", "h"), with = FALSE]; setnames(t, c("occ", "E"), c("soc", "est_unrounded"))
    t[, `:=`(est_unrounded = round(est_unrounded, 2), lo = round(lo, 2), hi = round(hi, 2), h = round(h, 4))]
    setorderv(t, c(keys, "soc")); write_tab(t, p(out, sprintf("occ_%s_%d", geo, y)))
    dt <- t[level == "detailed" & est_unrounded >= 1]
    diag[[geo]] <- list(rows = nrow(t), total = t[level == "total", sum(est_unrounded)], share_detailed_cells_U = t[level == "detailed", mean(grepl("U", flags))],
                        median_h_by_bin = if (length(variants)) as.list(dt[, .(m = median(h)), keyby = .(b = bins(est_unrounded))][, setNames(m, b)]) else list()) }
  u <- readRDS(w(sprintf("s3/base/occ_unknown_county_%d.rds", y)))[, .(soc = occ, est_unrounded = E, year = y, geo = "unknown_county", est = round(E))]
  write_tab(u, p(out, sprintf("occ_unknown_county_%d", y)))
  write_json(diag, p(out, sprintf("publish_occ_diag_%d.json", y))); invisible(diag)
}

components <- function(edges, nodes) {                       # connected components; label = members joined by "+"
  nodes <- sort(unique(c(nodes, edges[[1]], edges[[2]])), method = "radix"); a <- match(edges[[1]], nodes); b <- match(edges[[2]], nodes)
  lab <- seq_along(nodes)
  repeat { m <- pmin(lab[a], lab[b]); u <- data.table(i = c(a, b), m = c(m, m))[, .(m = min(m)), by = i]; old <- lab
    lab[u$i] <- pmin(lab[u$i], u$m); lab <- lab[lab]; if (identical(lab, old)) break }
  h <- ave(nodes, lab, FUN = function(x) paste(sort(x, method = "radix"), collapse = "+")); setNames(h, nodes)
}
harmonize <- function(years = YEARS, out = OUT) {
  nv <- fread(w("naics_v.csv"), colClasses = "character")
  ind <- rbindlist(lapply(years, function(y) { pc <- readRDS(w(sprintf("s2/base/pieces_%d.rds", y)))
    g <- pc[, .(E = sum(E)), by = .(zcta, own, k)]; rbind(g, g[, .(own = 0L, E = sum(E)), by = .(zcta, k)], use.names = TRUE)[, year := y] }))
  nl <- components(list(nv$k17, nv$k22), unique(c(ind$k, nv$k17, nv$k22))); ind[, h := nl[k]]
  hz <- ind[, .(est_unrounded = sum(E)), by = .(zcta, own, naics_h = h, year)][, est := round(est_unrounded)]
  write_tab(hz, p(out, sprintf("ind_zcta_harmonized_%d_%d", min(years), max(years))))
  nc <- data.table(naics = names(nl), naics_h = unname(nl))
  nc[, `:=`(in_2017 = naics %in% c(nv$k17, ind[year <= 2021, k]), in_2022 = naics %in% c(nv$k22, ind[year >= 2022, k]))]
  fwrite(nc, p(out, "naics_harmonized_components.csv"))
  hy <- as.data.table(readxl::read_excel(p(RAW, "misc/oes_2019_hybrid_structure.xlsx"), sheet = "OES2019 Hybrid", col_names = FALSE, col_types = "text", .name_repair = "minimal"))
  hr <- which(grepl("OES 2019 Estimates Code", hy[[1]]))[1]; setnames(hy, trimws(unlist(hy[hr]))); hy <- hy[-(1:hr)]
  hy <- hy[!is.na(`OES 2019 Estimates Code`) & !is.na(`2018 SOC Code`)]; e <- list(trimws(hy$`OES 2019 Estimates Code`), trimws(hy$`2018 SOC Code`))
  occ <- rbindlist(lapply(years, function(y) readRDS(w(sprintf("s3/base/occ_pieces_%d.rds", y)))[, .(E = sum(E)), by = .(zcta, occ)][, year := y]))
  sl <- components(e, unique(occ$occ)); occ[, h := sl[occ]]
  ho <- occ[, .(est_unrounded = sum(E)), by = .(zcta, soc_h = h, year)][, est := round(est_unrounded)]
  write_tab(ho, p(out, sprintf("occ_zcta_harmonized_%d_%d", min(years), max(years))))
  sc <- data.table(soc = names(sl), soc_h = unname(sl))[soc %in% occ$occ]; fwrite(sc, p(out, "soc_harmonized_components.csv"))
  chk <- list(naics_components_multi = sum(grepl("+", nc$naics_h, fixed = TRUE)), naics_h_count = uniqueN(hz$naics_h), soc_h_count = uniqueN(ho$soc_h),
              soc_components_multi_codes = sum(grepl("+", sc$soc_h, fixed = TRUE)))
  for (y in years) { chk[[paste0("ind_total_", y)]] <- hz[year == y & own == 0, sum(est_unrounded)]; chk[[paste0("occ_total_", y)]] <- ho[year == y, sum(est_unrounded)] }
  pr <- hz[own == 0, uniqueN(year), by = naics_h]; chk$naics_h_not_all_years <- sum(pr$V1 < length(years))
  pr <- ho[, uniqueN(year), by = soc_h]; chk$soc_h_not_all_years <- sum(pr$V1 < length(years))
  chk$soc_h_not_all_years_list <- head(sort(pr[V1 < length(years), soc_h]), 40)
  write_json(chk, p(out, "harmonize_diag.json")); invisible(chk)
}
