# Stage 2: allocate county controls to 2020 blocks with LODES (by ownership group and sector), split private sectors into
# 6-digit industries with ZBP mixes raked by IPF on ZCTAs, government by the county mix; output county x ZCTA x tract pieces.
# IPF on ZCTAs within county x sector equals block-level IPF because all blocks of a ZCTA start from the same mix.
source("R/utils.R")
w <- function(...) p(WORK, ...)
MID <- c(2, 7, 14.5, 34.5, 74.5, 174.5, 374.5, 749.5, 1500)
cns_of <- function(k) { j <- unname(CNS[sector_of(k)]); ifelse(is.na(j), "S99", j) }
stage2 <- function(y, delta = 0.02, lodes = "year", tag = "base", ctl = w(sprintf("s1/controls_%d.rds", y))) {
  t0 <- Sys.time(); out <- list(); nout <- 0L; add <- function(d) { nout <<- nout + 1L; out[[nout]] <<- d }
  c1 <- readRDS(ctl)
  cty <- c1[grepl("^36[0-9]{3}$", area) & !area %in% c("36000", "36999")]
  C6 <- cty[L == 7 & own %in% c(1, 2, 3, 5) & x > 0, .(county = area, own, k = ind, x, D)]
  C6[, `:=`(g = unname(GRP[as.character(own)]), j = cns_of(k))]
  Cgj <- C6[, .(C = sum(x)), by = .(county, g, j)]
  unk_county <- c1[area == "36999" & L == 7 & own %in% c(1, 2, 3, 5) & x > 0, .(own, ind, x, D)]

  # ---- 2.2 block allocation with LODES seeds; fallback levels 0 group x sector this year, 1 all years, 2 all owners, 3 all sectors
  xw <- readRDS(w("xwalk.rds")); S <- readRDS(w("lodes_seeds.rds"))
  Sy <- if (lodes == "avg3") { yrs <- intersect((y - 1):(y + 1), 2017:2023)
    S[year %in% yrs, .(W = sum(W) / length(yrs)), by = .(block, sector, group)] } else S[year == y, .(block, sector, group, W)]
  Sall <- S[, .(W = sum(W)), by = .(block, sector, group)]
  Sy[, county := xw$county[match(block, xw$block)]]; Sall[, county := xw$county[match(block, xw$block)]]
  s0 <- Sy[, .(W = sum(W)), by = .(county, group, sector)]; s1 <- Sall[, .(W = sum(W)), by = .(county, group, sector)]
  pos <- function(s, c, g, j) { v <- s$W[match(paste(c, g, j), paste(s$county, s$group, s$sector))]; !is.na(v) & v > 0 }
  Cgj[, fb := fifelse(j != "S99" & pos(s0, county, g, j), 0L, fifelse(j != "S99" & pos(s1, county, g, j), 1L,
              fifelse(j != "S99" & pos(s0, county, "ALL", j), 2L, fifelse(pos(s0, county, g, "C000"), 3L, 4L))))]
  Cgj[, `:=`(sg = fifelse(fb %in% c(2L, 4L), "ALL", g), sj = fifelse(fb >= 3L, "C000", j), sy = fifelse(fb == 1L, "all", "y"))]
  Eb <- rbind(Cgj[sy == "y"][Sy, on = .(county, sg = group, sj = sector), nomatch = 0, allow.cartesian = TRUE],
              Cgj[sy == "all"][Sall, on = .(county, sg = group, sj = sector), nomatch = 0, allow.cartesian = TRUE])
  Eb[, E := C * W / sum(W), by = .(county, g, j)]
  stopifnot(abs(sum(Eb$E) - sum(Cgj$C)) < 1e-3 * sum(Cgj$C), nrow(unique(Eb[, .(county, g, j)])) == nrow(Cgj))
  Eb[, `:=`(zcta = xw$zcta[match(block, xw$block)], tract = xw$tract[match(block, xw$block)])]
  P <- Eb[, .(E = sum(E), fb = max(fb)), by = .(county, zcta, tract, g, j)]
  msg("2.2 done; fallbacks ", paste(names(table(Cgj$fb)), table(Cgj$fb), collapse = " "))

  # ---- ZBP industry profiles on ZCTAs: establishments by size x national mean size (CBP U.S.), placed by ZIP weights
  cu <- readRDS(w("cbp_us.rds"))[year == y]; cu6 <- cu[nchar(k) == 6]
  mu <- rbindlist(lapply(seq_along(SC), function(s) cu[, .(k, s, n = get(paste0("N", SC[s])), e = get(paste0("E", SC[s])))]))
  mu <- unique(mu[is.finite(n) & n > 0 & is.finite(e), .(k, s, mu = e / n)], by = c("k", "s"), fromLast = TRUE)
  zd <- readRDS(w("zbp_ny_detail.rds"))[year == y & nchar(k) == 6]
  zpl <- readRDS(w("zip_place.rds"))[year == y]; zd <- zd[zip %in% zpl$zip]
  n <- as.matrix(zd[, paste0("n", SC), with = FALSE]); known <- is.finite(n)
  rem <- pmax(zd$est - rowSums(n, na.rm = TRUE), 0)
  natN <- as.matrix(cu6[match(zd$k, cu6$k), paste0("N", SC), with = FALSE]); natN[!is.finite(natN)] <- 0
  wm <- ifelse(known, 0, natN); ws <- rowSums(wm)[row(wm)]; nk <- rowSums(!known)[row(wm)]
  share <- ifelse(ws > 0, wm / ifelse(ws > 0, ws, 1), (!known) / pmax(nk, 1))
  nfull <- ifelse(known, n, 0) + share * rem
  codes <- unique(zd$k); ch <- rbind(data.table(k = codes, a = codes, d = 0L), ancestors(codes)[nlevel(a) >= 3])
  mum <- sapply(seq_along(SC), function(s) {                # nearest ancestor (level >= 3) with a national mean, else class midpoint
    ss <- s; m <- mu[s == ss][ch, on = .(k = a), nomatch = 0][order(i.k, d)][!duplicated(i.k)]   # i.k = original code
    v <- m$mu[match(zd$k, m$i.k)]; ifelse(is.na(v), MID[s], v) })
  zd[, e := rowSums(nfull * mum)]
  if (y >= 2022) { v <- fread(w("naics_v.csv"), colClasses = list(character = c("k17", "k22")))
    zd <- v[, .(k17, k22, v)][zd, on = .(k17 = k), allow.cartesian = TRUE][, `:=`(k = fcoalesce(k22, k17), e = e * fcoalesce(v, 1))] }
  zz <- zd[, .(zip, k, e)][zpl, on = "zip", allow.cartesian = TRUE, nomatch = 0][, e := e * w]
  egk <- zz[level != "county", .(e = sum(e)), by = .(zcta, k)][, j := cns_of(k)]
  pool <- zz[level == "county", .(e = sum(e)), by = .(cfips, k)][, j := cns_of(k)]
  zip_diag <- lapply(setNames(nm = c("zcta", "tiger", "county")), function(l) sum(zz[level == l, e]))
  scope <- cu6[est > 0, k]
  if (y >= 2022) scope <- union(v[k17 %in% scope, k22], setdiff(scope, v$k17))
  setkey(egk, j, zcta); setkey(pool, cfips, j)

  # ---- 2.3-2.4 private: county mix outside ZBP scope; inside, blended local mix raked to ZCTA and industry totals
  ipf_log <- list(); CP <- C6[g == "P"]; Pp <- P[g == "P"]; setkey(Pp, county, j)
  for (gr in split(CP, by = c("county", "j"))) {
    c <- gr$county[1]; jj <- gr$j[1]; pcs <- Pp[.(c, jj), nomatch = 0]
    if (!nrow(pcs)) next
    Cj <- sum(gr$x); inz <- gr$k %in% scope; kz <- gr[inz]; ko <- gr[!inz]
    for (r in seq_len(nrow(ko))) { e <- pcs$E * ko$x[r] / Cj
      add(data.table(county = c, zcta = pcs$zcta, tract = pcs$tract, own = 5L, k = ko$k[r], E = e, E_fb = e, Dctl = ko$D[r])) }
    if (!nrow(kz)) next
    EZ <- pcs$E * sum(kz$x) / Cj; ug <- unique(pcs$zcta); gi <- match(pcs$zcta, ug)
    rowt <- as.vector(tapply(EZ, factor(gi, levels = seq_along(ug)), sum)); rowt[is.na(rowt)] <- 0
    ks <- kz$k; colt <- kz$x; pic <- colt / sum(colt)
    loc <- matrix(0, length(ug), length(ks))
    ee <- egk[.(jj, ug[ug != "99999"]), nomatch = 0][k %in% ks]
    if (nrow(ee)) loc[cbind(match(ee$zcta, ug), match(ee$k, ks))] <- ee$e
    pv <- numeric(length(ks)); pl <- pool[.(c, jj), nomatch = 0]; pv[match(pl$k, ks, 0)] <- pl$e[pl$k %in% ks]
    pshare <- if (sum(rowt) > 0) rowt / sum(rowt) else rowt * 0
    own_ <- rowSums(loc) > 0; loc <- loc + outer(pshare, pv); tot <- rowSums(loc)
    has <- tot > 0 & (own_ | ug != "99999"); cmix <- !has | !own_
    seed <- matrix(pic, length(ug), length(ks), byrow = TRUE)
    if (any(has)) seed[has, ] <- (1 - delta) * loc[has, , drop = FALSE] / tot[has] + delta * matrix(pic, sum(has), length(ks), byrow = TRUE)
    kr <- rowt > 0; f <- ipf(seed[kr, , drop = FALSE] * rowt[kr], rowt[kr], colt)
    ipf_log[[length(ipf_log) + 1]] <- data.table(county = c, j = jj, rows = sum(kr), cols = length(ks), iters = f$it, err = f$err)
    shape <- matrix(0, length(ug), length(ks)); shape[kr, ] <- f$M / rowt[kr]
    vals <- EZ * shape[gi, , drop = FALSE]; fbm <- (pcs$fb > 0) | cmix[gi]
    add(data.table(county = c, zcta = rep(pcs$zcta, length(ks)), tract = rep(pcs$tract, length(ks)), own = 5L,
                   k = rep(ks, each = nrow(pcs)), E = as.vector(vals), E_fb = as.vector(vals * fbm), Dctl = rep(kz$D, each = nrow(pcs))))
  }
  msg("2.4 done")
  # ---- 2.5 government: county mix within ownership group x sector
  setkey(P, county, g, j)
  for (gr in split(C6[g != "P"], by = c("county", "g", "j"))) {
    pcs <- P[.(gr$county[1], gr$g[1], gr$j[1]), nomatch = 0]; if (!nrow(pcs)) next
    Cj <- sum(gr$x); np_ <- nrow(pcs); e <- outer(pcs$E, gr$x / Cj)
    add(data.table(county = gr$county[1], zcta = rep(pcs$zcta, nrow(gr)), tract = rep(pcs$tract, nrow(gr)), own = rep(as.integer(gr$own), each = np_),
                   k = rep(gr$k, each = np_), E = as.vector(e), E_fb = as.vector(e * (pcs$fb > 0)), Dctl = rep(gr$D, each = np_)))
  }
  R <- rbindlist(out)[E > 1e-9]
  save_rds(R, w(sprintf("s2/%s/pieces_%d.rds", tag, y))); save_rds(unk_county, w(sprintf("s2/%s/unknown_county_%d.rds", tag, y)))
  il <- rbindlist(ipf_log)
  chk <- merge(R[, .(E = sum(E)), by = .(county, own, k)], C6[, .(county, own, k, x)], by = c("county", "own", "k"), all = TRUE)
  diag <- list(year = y, delta = delta, lodes = lodes, rows = nrow(R), E_total = sum(R$E), control_total_counties = sum(C6$x),
               unknown_county_jobs = sum(unk_county$x), max_abs_control_gap = chk[, max(abs(fcoalesce(E, 0) - fcoalesce(x, 0)))],
               fallback_levels = as.list(table(Cgj$fb)), fallback_jobs = as.list(Cgj[, .(C = sum(C)), keyby = fb][, setNames(C, fb)]),
               ipf_blocks = nrow(il), ipf_not_converged = sum(il$err >= 1e-6), ipf_max_iters = max(il$iters),
               share_E_fb = sum(R$E_fb) / sum(R$E), jobs_no_zcta = sum(R[zcta == "99999", E]), zbp_emp_by_zip_level = zip_diag,
               seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write_json(diag, w(sprintf("s2/%s/diag_%d.json", tag, y))); msg("stage 2 ", y, " ", tag, " done in ", diag$seconds, " s")
  invisible(diag)
}
