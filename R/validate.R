# Validation: V1 hold-out rectangles, V2 ZBP ZIP totals, V3 LODES coverage, V4 CTPP tract mixes (with a sampling-noise floor),
# V5 OEWS state totals (computed in stage 3), V6 year-to-year change.
source("R/utils.R")
w <- function(...) p(WORK, ...)
LAB <- c("1-9", "10-49", "50-249", "250-999", "1000+")
binof <- function(x) cut(x, c(1, 10, 50, 250, 1000, Inf), right = FALSE, labels = LAB)
metrics <- function(e, t) { ape <- abs(e - t) / t
  list(n = length(t), wape = sum(abs(e - t)) / sum(t), p10 = mean(ape <= .1), p25 = mean(ape <= .25), mdape = median(ape)) }
by_list <- function(d, by, f) { s <- split(d, by, drop = TRUE); lapply(s, f) }
rd <- function(f) { x <- if (file.exists(f)) readRDS(f) else stop(f, " missing"); x }

# V1 design: rectangles of two sibling 6-digit private industries x two counties, all four published, stratified by size bin
# and split into batches with no shared (county, 5-digit parent). Uses R's random numbers (seed 1000 + year).
v1_design <- function(y, per_bin = 50, nb = 10) {
  set.seed(1000 + y)
  q <- readRDS(w("qcew.rds"))[year == y & own == 5 & agglvl == 78 & grepl("^36[0-9]{3}$", area) & !area %in% c("36000", "36999") & D == 1 & Y > 0]
  q[, par := substr(ind, 1, 5)]; val <- setNames(q$Y, paste(q$area, q$ind)); cand <- list()
  for (g in split(q, by = "par", sorted = TRUE)) { kids <- sort(unique(g$ind), method = "radix"); if (length(kids) < 2) next
    byc <- split(g$ind, g$area); cs <- sort(names(byc), method = "radix")
    for (i in seq_len(min(200, length(cs) * length(kids)))) { k <- sample(kids, 2)
      have <- cs[vapply(byc[cs], function(s) all(k %in% s), TRUE)]; if (length(have) < 2) next
      cand[[length(cand) + 1]] <- c(g$par[1], sort(k, method = "radix"), sort(sample(have, 2), method = "radix")) } }
  cand <- unique(as.data.table(do.call(rbind, cand))); setnames(cand, c("par", "k1", "k2", "c1", "c2")); setorder(cand)
  cand[, bin := as.character(binof((val[paste(c1, k1)] + val[paste(c1, k2)] + val[paste(c2, k1)] + val[paste(c2, k2)]) / 4))]
  ch <- rbindlist(lapply(LAB, function(l) { d <- cand[bin == l]; head(d[sample(.N)], per_bin) }))[sample(.N)]
  used <- vector("list", nb); n <- integer(nb); ch[, `:=`(batch = NA_integer_, j = NA_integer_)]
  for (i in seq_len(nrow(ch))) { ky <- paste(c(ch$c1[i], ch$c2[i]), ch$par[i])
    for (b in order(n)) if (!any(ky %in% used[[b]])) { used[[b]] <- c(used[[b]], ky); n[b] <- n[b] + 1L; set(ch, i, c("batch", "j"), list(b - 1L, n[b] - 1L)); break } }
  ch <- ch[!is.na(batch)]
  d <- rbindlist(lapply(c("c1", "c2"), function(cc) rbindlist(lapply(c("k1", "k2"), function(kk)
    ch[, .(batch, rect = paste0(batch, "_", j), bin, area = get(cc), own = 5L, ind = get(kk))]))))[, Y := val[paste(area, ind)]]
  setorder(d, batch, rect); fwrite(d, w(sprintf("v1/v1_design_%d.csv", y)) |> (\(f) { mk(dirname(f)); f })())
  msg("V1 design ", y, ": ", nrow(cand), " candidates, ", nrow(ch), " rectangles"); invisible(d)
}

validate <- function(years = YEARS, out = p(OUT, "validation")) {
  mk(out); R <- list()
  v1 <- rbindlist(lapply(years, function(y) { f <- w(sprintf("v1/v1_design_%d.csv", y)); if (!file.exists(f)) return(NULL)
    des <- fread(f, colClasses = list(character = c("area", "ind")))
    rbindlist(lapply(split(des, by = "batch"), function(d) { cf <- w(sprintf("s1/controls_%d_ho%d.rds", y, d$batch[1])); if (!file.exists(cf)) return(NULL)
      readRDS(cf)[, .(area, own, ind, x, rule)][d, on = .(area, own, ind)][, year := y] })) }))
  if (nrow(v1)) { fwrite(v1, p(out, "v1_cells.csv"))
    R$V1 <- list(all = metrics(v1$x, v1$Y), by_bin = by_list(v1, binof(v1$Y), function(g) metrics(g$x, g$Y)),
                 by_year = by_list(v1, v1$year, function(g) metrics(g$x, g$Y)), seed_rules = as.list(table(v1$rule)),
                 batches_used = uniqueN(v1[, .(year, batch)])) }
  zb <- readRDS(w("zbp_ny_totals.rds")); pcs <- lapply(setNames(nm = years), function(y) readRDS(w(sprintf("s2/base/pieces_%d.rds", y))))
  R$V2 <- lapply(setNames(nm = years), function(y) {
    e <- pcs[[as.character(y)]][own == 5 & zcta != "99999", .(est = sum(E)), by = zcta]
    m <- zb[year == y, .(zcta = zip, zbp = as.numeric(emp))][e, on = "zcta", nomatch = 0][zbp > 0 & est > 0][, lr := log(est / zbp)]
    if (y == years[1]) fwrite(m, p(out, sprintf("v2_zcta_%d.csv", y)))
    list(zctas = nrow(m), wape = m[, sum(abs(est - zbp)) / sum(zbp)], spearman = cor(m$est, m$zbp, method = "spearman"),
         median_log_ratio = median(m$lr), iqr_log_ratio = unname(diff(quantile(m$lr, c(.25, .75)))), `share_abs_log_ratio_gt_0.5` = mean(abs(m$lr) > .5),
         by_bin_wape = by_list(m, binof(m$zbp), function(g) sum(abs(g$est - g$zbp)) / sum(g$zbp))) })
  S <- readRDS(w("lodes_seeds.rds")); S[, county := substr(block, 1, 5)]; v3rows <- list()
  R$V3 <- lapply(setNames(nm = years), function(y) {
    c1 <- readRDS(w(sprintf("s1/controls_%d.rds", y)))[grepl("^36[0-9]{3}$", area) & !area %in% c("36000", "36999") & ind %in% names(CNS) & own %in% c(1, 2, 3, 5)]
    c1 <- c1[, .(ctl = sum(x)), by = .(area, group = unname(GRP[as.character(own)]), sector = unname(CNS[ind]))]
    m <- merge(c1, S[year == y, .(lodes = sum(W)), by = .(area = county, group, sector)], all = TRUE)
    for (c in c("ctl", "lodes")) set(m, which(is.na(m[[c]])), c, 0)
    m <- m[ctl > 0][, kappa := fifelse(lodes > 0, ctl / lodes, Inf)][, flag := kappa < .67 | kappa > 1.5]
    v3rows[[as.character(y)]] <<- m[, year := y]
    list(cells = nrow(m), flagged_cells = sum(m$flag), flagged_share_jobs = m[flag == TRUE, sum(ctl)] / sum(m$ctl),
         no_lodes_cells = sum(m$lodes == 0), no_lodes_jobs = m[lodes == 0, sum(ctl)], median_kappa = median(m$kappa[is.finite(m$kappa)]),
         kappa_total_by_group = as.list(m[, sum(ctl) / sum(lodes), keyby = group][, setNames(V1, group)])) })
  fwrite(rbindlist(v3rows), p(out, "v3_kappa.csv"))
  R$V5 <- lapply(setNames(nm = years), function(y) jsonlite::read_json(w(sprintf("s3/base/diag_%d.json", y)))$v5_wape_state_detailed)
  tot <- lapply(pcs, function(x) x[, .(E = sum(E)), by = .(county, zcta)]); v6rows <- list(); R$V6 <- list()
  for (y in years[-1]) { a <- merge(tot[[as.character(y - 1)]], tot[[as.character(y)]], by = c("county", "zcta"), all = TRUE, suffixes = c("0", "1"))
    a[is.na(E0), E0 := 0]; a[is.na(E1), E1 := 0]; a <- a[E0 >= 50 | E1 >= 50]
    a[, g_county := sum(E1) / sum(E0) - 1, by = county][, g := fifelse(E0 > 0, E1 / E0 - 1, Inf)][, flag := abs(g - g_county) > .5]
    per <- paste0(y - 1, "-", y); v6rows[[per]] <- a[flag == TRUE][, period := per]
    R$V6[[per]] <- list(pieces = nrow(a), flagged = sum(a$flag), flagged_share = mean(a$flag), flagged_jobs_share = a[flag == TRUE, sum(E1)] / sum(a$E1),
                        median_abs_gap = a[is.finite(g), median(abs(g - g_county))]) }
  if (length(v6rows)) fwrite(setorder(rbindlist(v6rows), -E1), p(out, "v6_flagged.csv"))
  write_json(R, p(out, "validation_summary.json")); summary_md(R, years, pcs); invisible(R)
}
# One row per year of headline numbers, printed to the log and written to output/summary.md (the workflow shows it on the run page)
summary_md <- function(R, years, pcs, out = OUT) {
  g <- function(x, ...) { for (k in c(...)) x <- if (is.null(x[[k]])) return(NA_real_) else x[[k]]; as.numeric(x) }
  s <- rbindlist(lapply(years, function(y) { k <- as.character(y)
    data.table(year = y, jobs = round(sum(pcs[[k]]$E)), V1_wape = g(R$V1, "by_year", k, "wape"), V2_wape = g(R$V2, k, "wape"),
               V2_spearman = g(R$V2, k, "spearman"), V3_flagged_jobs = g(R$V3, k, "flagged_share_jobs"), V5_wape = g(R$V5, k),
               V6_flagged_jobs = g(R$V6, paste0(y - 1, "-", y), "flagged_jobs_share")) }))
  num <- names(s)[-(1:2)]; s[, (num) := lapply(.SD, round, 4), .SDcols = num]; print(s)
  md <- c(paste0("| ", paste(names(s), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(s))),
          apply(s, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
  writeLines(c("## Headline checks", "", md), p(out, "summary.md")); invisible(s)
}

# V4: 2019-2021 average tract estimates vs CTPP 2017-2021 workplace tables (B202104 industry, B202106 occupation).
read_ctpp <- function(f, pre) {
  h <- fread(f, header = FALSE, nrows = 2, colClasses = "character"); d <- fread(f, header = FALSE, skip = 2, colClasses = "character")
  setnames(d, unlist(h[2])); nc <- (ncol(d) - 3) %/% 2
  num <- function(s) suppressWarnings(as.numeric(trimws(gsub("+/-", "", gsub(",", "", s), fixed = TRUE))))
  E <- sapply(1:nc, function(i) num(d[[sprintf("%s_e%d", pre, i)]])); M <- sapply(1:nc, function(i) num(d[[sprintf("%s_m%d", pre, i)]]))
  tr <- substring(d$geoid, nchar(d$geoid) - 10); rownames(E) <- rownames(M) <- tr
  list(E = E, M = M, labels = sub(" !! Estimate", "", unlist(h[1])[2 * (1:nc) + 1], fixed = TRUE))
}
V4_IND <- c(`11` = 2, `21` = 2, `23` = 3, `31-33` = 4, `42` = 5, `44-45` = 6, `48-49` = 7, `22` = 7, `51` = 8, `52` = 9, `53` = 9, `54` = 10, `55` = 10,
            `56` = 10, `61` = 11, `62` = 11, `71` = 12, `72` = 12, `81` = 13, `92` = 14)
V4_OCC <- c(`11` = 2, `13` = 2, `15` = 3, `17` = 3, `19` = 3, `21` = 4, `23` = 4, `25` = 4, `27` = 4, `29` = 5, `31` = 6, `33` = 7, `35` = 8, `37` = 9,
            `39` = 10, `41` = 11, `43` = 12, `45` = 13, `47` = 14, `49` = 15, `51` = 16, `55` = 19)
v4_ctpp <- function(ctpp_dir = p(RAW, "ctpp"), pub = OUT, out = p(OUT, "validation"), reps = 50) {
  mk(out); wide <- function(t) { m <- dcast(t, tract ~ g, value.var = "E", fun.aggregate = sum); x <- as.matrix(m[, -1]) / 3; rownames(x) <- m$tract; x }
  oi <- wide(rbindlist(lapply(2019:2021, function(y) read_tab(p(pub, sprintf("ind_tract_%d", y)))[own == 0 & level == "sector", .(tract, g = V4_IND[naics], E = est_unrounded)]))[!is.na(g)])
  oo <- wide(rbindlist(lapply(2019:2021, function(y) { t <- read_tab(p(pub, sprintf("occ_tract_%d", y)))
    rbind(t[level == "major", .(tract, g = V4_OCC[substr(soc, 1, 2)], E = est_unrounded)],
          t[level == "detailed" & startsWith(soc, "53-"), .(tract, g = fifelse(startsWith(soc, "53-7"), 18, 17), E = est_unrounded)]) }))[!is.na(g)])
  cmp <- function(O, ct, name) {
    gr <- intersect(setdiff(seq_len(ncol(ct$E)), 1), as.integer(colnames(O))); tr <- intersect(rownames(O), rownames(ct$E))
    O <- O[tr, as.character(gr), drop = FALSE]; E <- ct$E[tr, , drop = FALSE]; M <- ct$M[tr, , drop = FALSE]; Eg <- E[, gr, drop = FALSE]
    Xc <- rowSums(Eg, na.rm = TRUE); Xo <- rowSums(O); k <- Xc > 0 & Xo > 0
    so <- O[k, ] / Xo[k]; sc <- Eg[k, ] / Xc[k]; D <- 0.5 * rowSums(abs(so - sc), na.rm = TRUE)
    cty <- substr(rownames(O)[k], 1, 5); Cm <- rowsum(O[k, ], cty)[cty, ]; scm <- Cm / rowSums(Cm); Dcm <- 0.5 * rowSums(abs(scm - sc), na.rm = TRUE)
    sx <- M[k, gr] / 1.645; sX <- M[k, 1] / 1.645; X <- Xc[k]
    v <- sx^2 - sc^2 * sX^2; v <- ifelse(v > 0, v, sx^2 + sc^2 * sX^2); se <- sqrt(v) / X; se[se == 0] <- NA
    z <- (so - sc) / se; zc <- (scm - sc) / se; wt <- X
    b <- cut(X, c(0, 250, 1000, 5000, Inf), labels = c("<250", "250-999", "1000-4999", "5000+"), right = FALSE); lr <- log(Xo[k] / Xc[k])
    st <- data.table(group = ct$labels[gr], ours_share = colSums(O) / sum(O), ctpp_share = colSums(Eg, na.rm = TRUE) / sum(Eg, na.rm = TRUE),
                     ours_jobs = colSums(O), ctpp_workers = colSums(Eg, na.rm = TRUE))[, ratio := ours_jobs / ctpp_workers]
    st[, `:=`(`share_abs_z_le_1.96` = colSums(abs(z) <= 1.96, na.rm = TRUE) / colSums(!is.na(z)), median_share_gap = apply(so - sc, 2, median, na.rm = TRUE))]
    fwrite(st, p(out, sprintf("v4_%s_groups.csv", name)))
    fwrite(data.table(tract = rownames(O)[k], D, D_county_mix = Dcm, ctpp_total = X, ours_total = Xo[k]), p(out, sprintf("v4_%s_tracts.csv", name)))
    list(tracts_compared = sum(k), tracts_ctpp = nrow(ct$E), tracts_ours = nrow(O), D_median = median(D), D_weighted_mean = sum(D * wt) / sum(wt),
         D_county_mix_median = median(Dcm), D_county_mix_weighted_mean = sum(Dcm * wt) / sum(wt),
         `share_abs_z_le_1.96` = sum(abs(z) <= 1.96, na.rm = TRUE) / sum(!is.na(z)), `share_abs_z_le_1.96_county_mix` = sum(abs(zc) <= 1.96, na.rm = TRUE) / sum(!is.na(zc)),
         D_median_by_ctpp_size = as.list(tapply(D, b, median)), tracts_by_ctpp_size = as.list(table(b)), total_ours = sum(O), total_ctpp_groups = sum(Eg, na.rm = TRUE),
         tract_total_spearman = cor(Xo[k], Xc[k], method = "spearman"), tract_total_median_log_ratio = median(lr),
         tract_total_iqr_log_ratio = unname(diff(quantile(lr, c(.25, .75)))), ours_zero_ctpp_positive = sum(Xo == 0 & Xc > 0), groups = st) }
  ci <- read_ctpp(p(ctpp_dir, "B202104_industry_tract_ny.csv"), "b202104"); co <- read_ctpp(p(ctpp_dir, "B202106_occupation_tract_ny.csv"), "b202106")
  R <- list(industry = cmp(oi, ci, "industry"), occupation = cmp(oo, co, "occupation"))
  # noise floor: CTPP's own sampling error (normal draws, MOE / 1.645, floored at 0), mean over reps replicates
  set.seed(20261211)
  R$noise <- lapply(list(industry = ci, occupation = co), function(ct) { g <- 2:(ncol(ct$E) - 1)
    E <- ct$E[, g]; E[is.na(E)] <- 0; S <- ct$M[, g] / 1.645; S[is.na(S)] <- 0; X <- rowSums(E); k <- X > 0
    r <- replicate(reps, { Rr <- pmax(E + matrix(rnorm(length(E)), nrow(E)) * S, 0); ok <- k & rowSums(Rr) > 0
      D <- 0.5 * rowSums(abs(Rr[ok, ] / rowSums(Rr[ok, ]) - E[ok, ] / X[ok])); c(median(D), sum(D * X[ok]) / sum(X[ok])) })
    list(noise_D_median = mean(r[1, ]), noise_D_weighted_mean = mean(r[2, ])) })
  write_json(R, p(out, "v4_ctpp.json")); invisible(R)
}
