# Stage 3: occupations from OEWS staffing patterns. National patterns with suppressed detailed occupations filled from the parent
# industry's pattern; ACS PUMS patterns for NAICS 111, 112, 814; optional rake to New York research estimates (state x industry);
# regional IPF of (ownership, 6-digit) x occupation matrices to OEWS area occupation totals scaled to the QCEW total;
# patterns applied to county x ZCTA pieces and tracts from stage 2.
source("R/utils.R")
library(Matrix)
w <- function(...) p(WORK, ...)
ACS_IND <- c("111", "112", "814")
mg <- function(c) paste0(substr(c, 1, 2), "-0000")
wts <- function(par, occs) { v <- unname(par[occs]); v[is.na(v)] <- 0; if (sum(v) > 0) v / sum(v) else rep(1 / length(occs), length(occs)) }
oews <- function(f, y, cols) { d <- readRDS(w(sprintf("oews/%s_%d.rds", f, y)))[, ..cols]; d[, T := suppressWarnings(as.numeric(tot_emp))]; d }
nv <- function(d, grp) with(d[o_group == grp], setNames(T, occ_code))

# Rake rows (named vector H) x occupations so occupation columns meet published targets (detailed occupations; others pooled by
# major group, or all together where the major is suppressed), scaled to the row total. Returns row-normalised patterns.
rake <- function(H, pats, det, maj, tot) {
  occs <- sort(unique(unlist(lapply(pats[names(H)], names))), method = "radix")
  R0 <- matrix(0, length(H), length(occs))
  for (n in seq_along(H)) { pt <- pats[[names(H)[n]]]; R0[n, match(names(pt), occs)] <- H[[n]] * pt }
  pub <- det[is.finite(det)]
  col <- ifelse(occs %in% names(pub), occs, ifelse(is.finite(maj[mg(occs)]), paste0("pool ", mg(occs)), "pool ALL"))
  cols <- unique(col); tg <- setNames(numeric(length(cols)), cols)
  d <- cols[!startsWith(cols, "pool")]; tg[d] <- pub[d]
  for (G in sub("pool ", "", setdiff(cols[startsWith(cols, "pool")], "pool ALL"))) tg[paste0("pool ", G)] <- max(maj[[G]] - sum(pub[mg(names(pub)) == G]), 0)
  if ("pool ALL" %in% cols) tg["pool ALL"] <- max(tot - sum(tg[names(tg) != "pool ALL"]), 0)
  ci <- match(col, cols); Agg <- sparseMatrix(seq_along(occs), ci, x = 1, dims = c(length(occs), length(cols)))
  S0 <- as.matrix(R0 %*% Agg); ct <- if (sum(tg) > 0) tg * sum(H) / sum(tg) else tg
  f <- ipf(S0, unname(H), unname(ct))
  fac <- ifelse(S0 > 0, f$M / ifelse(S0 > 0, S0, 1), 0)
  R <- R0 * fac[, ci, drop = FALSE]; bad <- rowSums(R) < 1e-9 * pmax(H, 1); R[bad, ] <- R0[bad, ]
  list(occs = occs, ph = R / pmax(rowSums(R), 1e-300),
       diag = list(rows = length(H), occs = length(occs), cols = length(cols), iters = f$it, err = f$err, target_total = tot, qcew_total = sum(H),
                   published_occ_without_seed_jobs = sum(pub[!names(pub) %in% occs]), zero_cols_with_target = sum(colSums(S0) == 0 & ct > 0),
                   rows_kept_national = sum(bad)))
}

stage3 <- function(y, tag = "base", ctl = w(sprintf("s1/controls_%d.rds", y)), state = TRUE, otag = tag) {
  t0 <- Sys.time()
  # ---- national OEWS cells keyed "level|naics|own"
  nat <- rbindlist(lapply(c("natsector", "nat3d", "nat3d_owner", "nat4d", "nat4d_owner", "nat5d_6d", "national_owner"), oews, y = y,
                          cols = c("naics", "i_group", "own_code", "occ_code", "o_group", "tot_emp")))
  nat[, `:=`(lev = sub(",.*", "", i_group))][, key := paste(lev, naics, own_code, sep = "|")]
  cells <- split(nat, by = "key", keep.by = FALSE)
  ck <- setorder(unique(nat[, .(lev, naics, own_code)]))  # mirrors Python's sorted groupby keys
  owns_of <- split(ck$own_code, paste(ck$lev, ck$naics, sep = "|"))
  candidates <- function(o, k) {
    so <- as.character(o)
    if (o == 1) return(if (startsWith(k, "491")) c("4-digit|491100|1", "3-digit|491000|1") else "4-digit|999100|1")
    if (o %in% c(2, 3) && !sector_of(k) %in% c("61", "62")) return(sprintf("4-digit|%s|%s", if (o == 2) "999200" else "999300", so))
    tr <- c(paste0("6-digit|", k), paste0("5-digit|", substr(k, 1, 5), "0"), paste0("4-digit|", substr(k, 1, 4), "00"),
            paste0("3-digit|", substr(k, 1, 3), "000"), paste0("sector|", sector_of(k)))
    out <- unlist(lapply(tr, function(t) { ow <- owns_of[[t]]; if (is.null(ow)) return(NULL)
      cont <- ow[grepl(so, ow, fixed = TRUE) & ow != so]; paste(t, c(ow[ow == so], cont[order(nchar(cont))]), sep = "|") }))
    c(out, sprintf("cross-industry|%s|%s", c(`5` = "000001", `2` = "999201", `3` = "999301")[[so]], so))
  }
  memo <- new.env()
  pattern <- function(key, chain) {
    if (!is.null(memo[[key]])) return(memo[[key]])
    g <- cells[[key]]; tot <- if (any(g$o_group == "total")) g$T[g$o_group == "total"][1] else NA
    det <- nv(g, "detailed"); maj <- nv(g, "major"); vals <- det; sup <- names(det)[is.na(det)]
    if (length(sup)) {
      par <- if (length(chain)) pattern(chain[1], chain[-1]) else numeric(0); G <- mg(sup); pool <- character(0)
      for (gg in sort(unique(G))) { occs <- sup[G == gg]; MG <- maj[match(gg, names(maj))]
        if (is.finite(MG)) vals[occs] <- max(MG - sum(det[mg(names(det)) == gg], na.rm = TRUE), 0) * wts(par, occs) else pool <- c(pool, occs) }
      if (length(pool)) { known <- sum(vals[!names(vals) %in% pool], na.rm = TRUE)
        vals[pool] <- max((if (is.finite(tot)) tot else known) - known, 0) * wts(par, pool) }
    }
    vals[is.na(vals)] <- 0; pt <- if (sum(vals) > 0) vals / sum(vals) else vals
    assign(key, pt, envir = memo); pt
  }
  nat_pattern <- function(o, k) { ch <- candidates(o, k); ch <- ch[ch %in% names(cells)]; list(cell = ch[1], p = pattern(ch[1], ch[-1])) }

  # ---- ACS patterns for 111, 112, 814 (PUMS SOC codes mapped onto OEWS detailed codes, aggregates split by the private pattern)
  pums <- readRDS(w("pums_sub.rds"))[, ind := substr(NAICSP, 1, 3)]
  priv <- pattern("cross-industry|000001|5", character(0)); dc <- names(priv)
  acs <- lapply(setNames(nm = ACS_IND), function(a) {
    s <- pums[ind == a, .(wt = sum(PWGTP)), keyby = SOCP]; fm <- paste0(substr(s$SOCP, 1, 2), "-", substring(s$SOCP, 3))
    hx <- grepl("X", s$SOCP, fixed = TRUE); ex <- fm[!hx]
    acc <- rbindlist(lapply(seq_along(fm), function(i) {
      if (!hx[i] && fm[i] %in% dc) return(data.table(o = fm[i], e = s$wt[i]))
      pre <- if (hx[i]) sub("X.*", "", fm[i]) else sub("0+$", "", fm[i])
      cand <- dc[startsWith(dc, pre) & !dc %in% ex]
      if (!length(cand)) { cand <- dc[startsWith(dc, substr(pre, 1, 4))]; if (!length(cand)) cand <- "99-9999" }
      data.table(o = cand, e = s$wt[i] * wts(priv, cand)) }))[, .(e = sum(e)), by = o]
    setNames(acc$e / sum(acc$e), acc$o) })

  # ---- rows: (own, 6-digit) cells by county and OEWS area
  c1 <- readRDS(ctl); oa <- fread(w("oews_area.csv"), colClasses = "character")
  cty <- c1[L == 7 & own %in% c(1, 2, 3, 5) & x > 0 & area %in% oa$county, .(area, own, ind, x)]
  cty[, `:=`(r = oa$r[match(area, oa$county)], acs = substr(ind, 1, 3) %in% ACS_IND, l = paste(own, ind))]
  u0 <- unique(cty[!(acs & own == 5), .(own, ind, l)])
  lk <- setNames(lapply(seq_len(nrow(u0)), function(i) nat_pattern(u0$own[i], u0$ind[i])$p), u0$l)
  msg("national patterns ", length(lk))
  core <- cty[!(acs & own == 5)]

  # ---- optional: New York state x industry research estimates
  diag_state <- list()
  if (state) {
    sr <- unique(readRDS(w(sprintf("oews/research_ny_%d.rds", y))), by = c("naics", "occ_code"))
    sr[, T := suppressWarnings(as.numeric(tot_emp))]; sc <- split(sr, by = "naics")
    state_cell <- function(o, k) {
      cand <- if (o == 1) "999100" else if (o %in% c(2, 3) && !sector_of(k) %in% c("61", "62")) if (o == 2) "999200" else "999300" else
        c(k, paste0(substr(k, 1, 5), "0"), paste0(substr(k, 1, 4), "00"), paste0(substr(k, 1, 3), "000"), sector_of(k))
      cand[cand %in% names(sc)][1] }
    Hs <- core[, .(x = sum(x)), keyby = .(own, ind)][, l := paste(own, ind)]
    Hs[, h := mapply(state_cell, own, ind)]
    for (hh in unique(na.omit(Hs$h))) {
      g <- sc[[hh]]; tot <- if (any(g$o_group == "total")) g$T[g$o_group == "total"][1] else NA
      if (!is.finite(tot) || tot <= 0) next
      H <- Hs[h == hh, setNames(x, l)]; rk <- rake(H, lk, nv(g, "detailed"), nv(g, "major"), tot)
      for (n in seq_along(H)) { v <- setNames(rk$ph[n, ], rk$occs); lk[[names(H)[n]]] <- v[v > 0] }
      diag_state[[length(diag_state) + 1]] <- c(rk$diag, naics = hh)
    }
    msg("state patterns ", length(diag_state), " groups")
  }

  # ---- regional IPF to OEWS area occupation totals
  ar <- rbind(oews("MSA", y, c("area", "occ_code", "o_group", "tot_emp")), oews("BOS", y, c("area", "occ_code", "o_group", "tot_emp")))[area %in% oa$r]
  phat <- list(); diag_r <- list()
  for (rr in sort(unique(core$r))) {
    H <- core[r == rr, .(x = sum(x)), keyby = .(own, ind)][, setNames(x, paste(own, ind))]
    a <- ar[area == rr]; rk <- rake(H, lk, nv(a, "detailed"), nv(a, "major"), a$T[a$o_group == "total"][1])
    phat[[rr]] <- list(rows = names(H), occs = rk$occs, ph = rk$ph)
    dg <- rk$diag; names(dg)[names(dg) == "target_total"] <- "oews_total"; diag_r[[rr]] <- c(r = rr, dg)
  }
  msg("regional IPF done")

  # ---- apply to pieces and tracts
  pcs <- readRDS(w(sprintf("s2/%s/pieces_%d.rds", tag, y)))[, r := oa$r[match(county, oa$county)]]
  allocc <- sort(unique(c(unlist(lapply(phat, `[[`, "occs")), unlist(lapply(acs, names)))), method = "radix")
  um <- sort(unique(substr(allocc, 1, 2)), method = "radix"); Mg <- sparseMatrix(seq_along(allocc), match(substr(allocc, 1, 2), um), x = 1)
  pcs[, sec := sector_of(k)]
  res <- list(op = list(), ot = list(), sp = list(), st = list())
  for (rr in sort(unique(pcs$r))) {
    ph <- phat[[rr]]; nr <- length(ph$rows)
    Pm <- matrix(0, nr + 3, length(allocc)); Pm[seq_len(nr), match(ph$occs, allocc)] <- ph$ph
    for (n in 1:3) Pm[nr + n, match(names(acs[[n]]), allocc)] <- acs[[n]]
    Pm <- Matrix(Pm, sparse = TRUE)
    g <- pcs[r == rr]; ri <- match(paste(g$own, g$k), ph$rows)
    ia <- g$own == 5 & substr(g$k, 1, 3) %in% ACS_IND; ri[is.na(ri) & ia] <- nr + match(substr(g$k, 1, 3), ACS_IND)[is.na(ri) & ia]
    stopifnot(!anyNA(ri)); g[, ri := ri]; PmM <- Pm %*% Mg
    one <- function(by, P, colname, cl) {
      a <- g[, .(E = sum(E)), by = c(by, "ri")]; gk <- unique(a[, ..by]); a[gk[, gi := .I], gi := i.gi, on = by]
      O <- summary(as(sparseMatrix(a$gi, a$ri, x = a$E, dims = c(nrow(gk), nrow(Pm))) %*% P, "TsparseMatrix"))
      O <- as.data.table(O)[x != 0]; cbind(gk[O$i, ..by], setNames(data.table(cl[O$j], O$x), c(colname, "E"))) }
    res$op[[rr]] <- one(c("county", "zcta"), Pm, "occ", allocc); res$ot[[rr]] <- one("tract", Pm, "occ", allocc)
    res$sp[[rr]] <- one(c("sec", "county", "zcta"), PmM, "major", um); res$st[[rr]] <- one(c("sec", "tract"), PmM, "major", um)
  }
  res <- lapply(res, rbindlist); for (n in c("sp", "st")) setnames(res[[n]], "sec", "sector")
  od <- mk(w("s3", otag)); f <- function(n) p(od, sprintf("%s_%d.rds", n, y))
  save_rds(res$op, f("occ_pieces")); save_rds(res$ot, f("occ_tract"))
  save_rds(res$sp, f("occ_sector_major_pieces")); save_rds(res$st, f("occ_sector_major_tract"))
  # ---- unknown-county area: national (or state-raked) patterns
  u <- c1[area == "36999" & L == 7 & own %in% c(1, 2, 3, 5) & x > 0]
  uo <- rbindlist(lapply(seq_len(nrow(u)), function(i) { o <- u$own[i]; k <- u$ind[i]
    pt <- if (o == 5 && substr(k, 1, 3) %in% ACS_IND) acs[[substr(k, 1, 3)]] else if (!is.null(lk[[paste(o, k)]])) lk[[paste(o, k)]] else nat_pattern(o, k)$p
    data.table(occ = names(pt), E = u$x[i] * unname(pt)) }))[, .(E = sum(E)), by = occ]
  save_rds(uo, f("occ_unknown_county"))
  # ---- V5: compare with OEWS New York state totals for detailed occupations
  st <- oews("state", y, c("area", "occ_code", "o_group", "tot_emp"))[area == "36" & o_group == "detailed" & is.finite(T)]
  est <- rbind(res$op[, .(occ, E)], uo)[, .(E = sum(E)), by = occ]
  cmp <- data.table(occ = st$occ_code, oews = st$T)[, est := fcoalesce(est$E[match(occ, est$occ)], 0)]
  cmp[, oews_s := oews * sum(est) / sum(oews)]; wape <- cmp[, sum(abs(est - oews_s)) / sum(oews_s)]
  fwrite(cmp, p(od, sprintf("v5_state_%d.csv", y)))
  diag <- list(year = y, total_jobs_pieces = sum(res$op$E), total_jobs_tracts = sum(res$ot$E), stage2_total = sum(pcs$E),
               unknown_county_jobs = sum(uo$E), occupations = length(allocc), v5_wape_state_detailed = wape, v5_occs_compared = nrow(cmp),
               state_patterns = state, state_groups = diag_state, areas = unname(diag_r),
               seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write_json(diag, p(od, sprintf("diag_%d.json", y))); msg("stage 3 ", y, " ", otag, " done; V5 WAPE ", round(wape, 4))
  invisible(diag)
}
