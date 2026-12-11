# Stage 1: fill suppressed QCEW cells (62 counties, unknown county 36999, state 36000, metros wholly in NY), one program per year.
# Seeds (CBP, QWI, establishments x average size; state cells from the national mix) -> weighted L1 LP (HiGHS) or quadratic
# (Clarabel) that keeps the industry tree, the county/state/metro sums and the ownership sums within rounding, with CBP size-class
# soft bounds. Output WORK/s1/controls_YEAR[variant].rds and diag json.
source("R/utils.R")
w <- function(...) p(WORK, ...); r <- function(...) p(RAW, ...)
sumNA <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
# rows (id, o, k, a, d): k and its ancestors a, nearest first (d = 0 is k itself when self = TRUE)
chain <- function(id, o, k, self = TRUE) {
  t <- data.table(id, o, k); an <- ancestors(k)
  ch <- an[t, on = "k", allow.cartesian = TRUE, nomatch = 0][, .(id, o, k, a, d)]
  if (self) ch <- rbind(t[, .(id, o, k, a = k, d = 0L)], ch)
  setorder(ch, id, d)[]
}
first_ok <- function(ch, ok, val, id) {          # value at the first ancestor where ok holds; NA if none
  s <- which(ok & !is.na(ok)); s <- s[!duplicated(ch$id[s])]
  out <- rep(NA_real_, length(id)); out[match(ch$id[s], id)] <- val[s]; out
}
# 2022 codes whose composition differs from NAICS 2017 (CBP bounds and CBP parent values are not used for them)
changed_nodes <- function(v, nodes) {
  cover <- function(k) { an <- ancestors(k); rbind(data.table(k = unique(k), a = unique(k)), an[, .(k, a)]) }
  c17 <- cover(v$k17)[data.table(pid = seq_len(nrow(v)), k = v$k17), on = "k", allow.cartesian = TRUE][, .(pid, node = a, f17 = TRUE)]
  c22 <- cover(v$k22)[data.table(pid = seq_len(nrow(v)), k = v$k22), on = "k", allow.cartesian = TRUE][, .(pid, node = a, f22 = TRUE)]
  m <- merge(c17, c22, by = c("pid", "node"), all = TRUE)
  ch <- unique(m[is.na(f17) | is.na(f22), node])
  lv7 <- setdiff(intersect(v$k22, nodes[nlevel(nodes) == 7]), v$k22[v$type == "DIRECT"])
  intersect(nodes, union(ch, lv7))
}
# CBP county employment moved to NAICS 2022 with weights v (2022+): changed nodes get sums of converted 6-digit codes
cbp_2022 <- function(cbp, v, changed, y) {
  six <- v[, .(k17, k22, v)][cbp[nchar(k) == 6], on = .(k17 = k), allow.cartesian = TRUE]
  six[, `:=`(k22 = fcoalesce(k22, k17), emp = emp * fcoalesce(v, 1))]
  conv <- six[, .(emp = sumNA(emp)), by = .(county, k = k22)]
  an <- ancestors(conv$k)[nlevel(a) >= 3]
  agg <- rbind(conv, an[conv, on = "k", allow.cartesian = TRUE, nomatch = 0][, .(county, k = a, emp)])[, .(emp = sumNA(emp)), by = .(county, k)]
  keep <- cbp[!k %in% changed & nlevel(k) >= 3]
  ren <- v[type == "DIRECT", .(k17, k22)]
  rn <- ren[cbp, on = .(k17 = k), nomatch = 0][, k := k22][, c("k17", "k22") := NULL]
  chg <- agg[k %in% changed][, year := y]
  rbind(keep[!k %in% ren$k17], rn, chg, cbp[k == "10"], fill = TRUE)
}
stage1 <- function(y, objective = "l1", qwi_first = FALSE, holdout = NULL, holdout_tag = NULL, naics_v = w("naics_v.csv")) {
  t0 <- Sys.time(); LAM_L <- 0.75; LAM_U <- 1.33; KAPPA <- 10; PEN <- 100
  variant <- if (objective == "l1" && !qwi_first) "" else paste0("_", objective, if (qwi_first) "_qwifirst" else "")
  if (!is.null(holdout)) variant <- paste0(variant, "_", holdout_tag)
  q <- readRDS(w("qcew.rds"))[year == y & own %in% c(0, 1, 2, 3, 5)]
  mt <- readRDS(w("metros.rds")); metros <- sort(unique(mt$msa), method = "radix")
  counties <- sort(unique(q$area[startsWith(q$area, "36") & !q$area %in% c("36000", "36999")]), method = "radix")
  stopifnot(length(counties) == 62)
  cells <- q[area %in% c(counties, "36999", "36000", metros)]; us <- q[area == "US000"]
  cells[, `:=`(L = nlevel(ind), i = .I)]
  if (!is.null(holdout)) {                                  # V1: hide these published cells
    m <- match(key3(holdout$area, holdout$own, holdout$ind), key3(cells$area, cells$own, cells$ind))
    stopifnot(!anyNA(m), all(cells$D[m] == 1)); cells[m, `:=`(D = 0L, Y = 0)]
  }
  kk <- key3(cells$area, cells$own, cells$ind); idx <- function(a, o, k) match(key3(a, o, k), kk)
  usi <- function(o, k) match(paste(o, k), paste(us$own, us$ind))
  Y <- as.numeric(cells$Y); D <- cells$D; N <- as.numeric(cells$N); O <- cells$own; K <- cells$ind; A <- cells$area
  unk <- which(D == 0); msg(y, variant, ": cells ", nrow(cells), ", unknown ", length(unk))

  # ---- CBP in this year's NAICS; employment values up the tree from sectors
  cbp <- readRDS(w("cbp_co_ny.rds"))[year == y]
  v <- fread(naics_v, colClasses = list(character = c("k17", "k22")))
  changed <- if (y >= 2022) changed_nodes(v, unique(K[cells$L >= 3])) else character()
  if (y >= 2022) cbp <- cbp_2022(cbp, v, changed, y)
  cbp <- cbp[nlevel(k) >= 3]
  sec <- cbp[nlevel(k) == 3, .(county, k, emp)]
  up <- ancestors(sec$k)[sec, on = "k", allow.cartesian = TRUE, nomatch = 0][, .(emp = sumNA(emp)), by = .(county, k = a)]
  ce <- unique(rbind(cbp[, .(county, k, emp)], up), by = c("county", "k"), fromLast = TRUE)
  cemp <- function(c, k) ce$emp[match(paste(c, k), paste(ce$county, ce$k))]
  cbn <- unique(cbp, by = c("county", "k"))

  # ---- QWI annual average employment, county x 4-digit (private), summed up the tree
  qw <- fread(r("qwi/qwi_ny_county_n4.csv"), colClasses = list(character = c("geography", "industry", "ind_level")))
  qb <- qw[year == y & nchar(industry) == 4 & ind_level == "4", .(e = mean(Emp, na.rm = TRUE)), by = .(c = geography, h = industry)][is.finite(e)]
  qb <- rbind(qb[, .(c, k = h, e)], ancestors(qb$h)[qb, on = .(k = h), allow.cartesian = TRUE, nomatch = 0][, .(c, k = a, e)])[, .(e = sum(e)), by = .(c, k)]
  qbar <- function(c, k) qb$e[match(paste(c, k), paste(qb$c, qb$k))]

  # ---- seeds
  sigma <- rep(NA_real_, nrow(cells)); rule <- rep("", nrow(cells))
  us_avg <- function(id) { ch <- chain(id, O[id], K[id]); j <- usi(ch$o, ch$a)
    fcoalesce(first_ok(ch, !is.na(j) & us$D[j] == 1 & us$N[j] > 0, us$Y[j] / us$N[j], id), 0) }
  su <- unk[A[unk] == "36000"]                              # state: published state parent x national mix, else N x avg size
  ch <- chain(su, O[su], K[su], self = FALSE); ja <- idx("36000", ch$o, ch$a); jua <- usi(ch$o, ch$a); juk <- usi(ch$o, ch$k)
  s <- first_ok(ch, !is.na(ja) & D[ja] == 1 & !is.na(jua) & us$D[jua] == 1 & us$Y[jua] > 0 & !is.na(juk) & us$D[juk] == 1,
                Y[ja] * us$Y[juk] / us$Y[jua], su)
  sigma[su] <- ifelse(is.na(s), N[su] * us_avg(su), s); rule[su] <- ifelse(is.na(s), "S-avgsize", "S-natmix")
  jst <- function(o, k) idx("36000", o, k)
  state_val <- function(o, k) { j <- jst(o, k); ifelse(is.na(j), NA, ifelse(D[j] == 1, Y[j], sigma[j])) }
  rule3 <- function(id) { j <- jst(O[id], K[id]); ok <- !is.na(j) & D[j] == 1 & N[j] > 0
    ifelse(ok, N[id] * Y[j] / N[j], N[id] * us_avg(id)) }
  cp <- unk[A[unk] %in% counties & O[unk] == 5]
  r1 <- { e <- cemp(A[cp], K[cp]); ch <- chain(cp, O[cp], K[cp], self = FALSE); ch[, c := A[id]]
    ja <- idx(ch$c, 5, ch$a); ea <- cemp(ch$c, ch$a)
    ifelse(is.finite(e), first_ok(ch, !is.na(ja) & D[ja] == 1 & is.finite(ea) & ea > 0, Y[ja] / ea, cp) * e, NA) }
  r2 <- { L <- nlevel(K[cp]); h <- ifelse(L >= 5, substr(K[cp], 1, 4), K[cp]); qh <- qbar(A[cp], h)
    okh <- L >= 3 & !(h %in% changed) & !is.na(qh) & qh != 0
    ch <- chain(cp, O[cp], K[cp], self = FALSE)[nlevel(a) <= 5]; ch[, c := A[id]]
    ja <- idx(ch$c, 5, ch$a); qa <- qbar(ch$c, ch$a)
    rho <- first_ok(ch, !is.na(ja) & D[ja] == 1 & !is.na(qa) & qa > 0, Y[ja] / qa, cp)
    sk <- state_val(5, K[cp]); sh <- state_val(5, h)
    f <- ifelse(L <= 5, 1, ifelse(!is.na(sk) & !is.na(sh) & sh != 0, sk / sh, 0))
    ifelse(okh, rho * qh * f, NA) }
  first <- if (qwi_first) r2 else r1; second <- if (qwi_first) r1 else r2
  nm <- if (qwi_first) c("QWI", "CBP") else c("CBP", "QWI")
  sigma[cp] <- ifelse(is.finite(first), first, ifelse(is.finite(second), second, NA))
  rule[cp] <- ifelse(is.finite(first), nm[1], ifelse(is.finite(second), nm[2], ""))
  r3 <- unk[!A[unk] %in% c("36000", metros) & !(unk %in% cp & is.finite(sigma[unk]))]
  sigma[r3] <- rule3(r3); rule[r3] <- "ESTxSIZE"
  um <- unk[A[unk] %in% metros]                             # metro: sum of its counties
  mm <- mt[data.table(id = um, msa = A[um]), on = "msa", allow.cartesian = TRUE]
  j <- idx(mm$county, O[mm$id], K[mm$id]); mm[, val := ifelse(is.na(j), 0, ifelse(D[j] == 1, Y[j], sigma[j]))]
  sigma[um] <- mm[, .(s = sum(val)), by = id][match(um, id), s]; rule[um] <- "METROSUM"
  sigma <- ifelse(is.finite(sigma), pmax(sigma, 0), 0)
  msg("seeds: ", paste(names(table(rule[unk])), table(rule[unk]), collapse = " "))

  # ---- constraints: rows of (cell, coef); each row  -eps <= sum coef x <= eps,  eps = (terms + 1) / 2
  cells[, par := nparent(ind)]
  tr <- cells[!is.na(par)][, j := idx(area, own, par)][!is.na(j)]
  tr[, g := .GRP, keyby = .(area, own, par)]
  rows_tree <- rbind(tr[, .(i = j[1], cf = 1), by = g], tr[, .(g, i, cf = -1)])[, `:=`(g1 = g, g2 = 0L, g3 = 0L, kind = "tree")]
  ok <- unique(cells[, .(own, ind)])[, js := idx("36000", own, ind)][!is.na(js)]
  setorder(ok, own, ind); ok[, g := .I]
  geo <- rbind(ok[, .(own, ind, a = c(counties, "36999")), by = g][, .(g, i = idx(a, own, ind), cf = 1)], ok[, .(g, i = js, cf = -1)])
  geo <- geo[!is.na(i)][, `:=`(g1 = g, g2 = 0L, g3 = 0L, kind = "geo")]
  msub <- data.table(msa = metros, m = seq_along(metros))
  met <- ok[, .(msa = metros), by = .(g, own, ind)][, jm := idx(msa, own, ind)][!is.na(jm)][msub, on = "msa", nomatch = 0]
  metr <- rbind(mt[met, on = "msa", allow.cartesian = TRUE][, .(g, m, i = idx(county, own, ind), cf = 1)], met[, .(g, m, i = jm, cf = -1)])
  metr <- metr[!is.na(i)][, `:=`(g1 = g, g2 = m, g3 = 0L, kind = "metro")][, m := NULL]
  ar <- data.table(a = unique(A), ga = seq_along(unique(A)))[, j0 := idx(a, 0, "10")][!is.na(j0)]
  own <- rbind(ar[, .(o = c(1, 2, 3, 5)), by = .(a, ga, j0)][, .(ga, i = idx(a, o, "10"), cf = 1)], ar[, .(ga, i = j0, cf = -1)])
  own <- own[!is.na(i)][, `:=`(g1 = ga, g2 = 0L, g3 = 0L, kind = "own")][, ga := NULL]
  allr <- rbind(rows_tree[, .(kind, g1, g2, i, cf)], rbind(geo, metr)[, .(kind = "geo", g1, g2, i, cf)], own[, .(kind, g1, g2, i, cf)])
  allr[, kord := match(kind, c("tree", "geo", "own"))]; setorder(allr, kord, g1, g2)
  allr[, row := rleid(kord, g1, g2)]
  allr[, `:=`(pub = D[i] == 1)]
  rs <- allr[, .(const = sum(cf * Y[i] * pub), nu = sum(!pub), eps = 0.5 * (.N + 1), kind = kind[1]), by = row]
  viol <- rs[nu == 0 & abs(const) > eps]
  rs <- rs[nu > 0][, r := .I]
  uidx <- match(seq_len(nrow(cells)), unk)
  terms <- allr[pub == FALSE][rs, on = "row", nomatch = 0][, .(r, u = uidx[i], cf)]
  R <- nrow(rs); nU <- length(unk); msg("rows ", R, ", published-only violations ", nrow(viol))

  # ---- CBP soft bounds on unknown private county cells: lambda_L * A <= x <= lambda_U * B from establishments by size class
  LO <- c(0, 5, 10, 20, 50, 100, 250, 500, 1000); HI <- c(4, 9, 19, 49, 99, 249, 499, 999, Inf)
  bi <- cp[!(K[cp] %in% changed)]; br <- cbn[match(paste(A[bi], K[bi]), paste(cbn$county, cbn$k))]
  keepb <- !is.na(br$county) & is.finite(br$est); bi <- bi[keepb]; br <- br[keepb]
  nmat <- as.matrix(br[, paste0("n", SC), with = FALSE]); known <- is.finite(nmat)
  rem <- pmax(br$est - rowSums(nmat, na.rm = TRUE), 0)
  Ab <- rowSums(sweep(ifelse(known, nmat, 0), 2, LO, `*`)); Bb <- rowSums(sweep(ifelse(known, nmat, 0), 2, ifelse(is.finite(HI), HI, 0), `*`))
  minlo <- apply(ifelse(known, Inf, matrix(LO, nrow(nmat), 9, byrow = TRUE)), 1, min)
  maxhi <- apply(ifelse(known, -Inf, matrix(HI, nrow(nmat), 9, byrow = TRUE)), 1, max)
  Ab <- Ab + ifelse(rem > 0, rem * minlo, 0); Bb <- Bb + ifelse(rem > 0, rem * maxhi, 0)
  Bb[known[, 9] & nmat[, 9] > 0] <- Inf
  bnd <- data.table(u = uidx[bi], A = LAM_L * Ab, B = LAM_U * Bb); nb <- nrow(bnd); msg("bounded cells ", nb)

  # ---- program. variables: x (nU), t (nU), s+ (R), s- (R), e- (nb), e+ (nb)
  sig <- sigma[unk]; wt <- 1 / pmax(sig, 1)
  ox <- 0; ot <- nU; osp <- 2 * nU; osm <- 2 * nU + R; oel <- 2 * nU + 2 * R; oeu <- oel + nb; nv <- oeu + nb
  ii <- c(terms$r, seq_len(R), seq_len(R)); jj <- c(ox + terms$u, osp + seq_len(R), osm + seq_len(R)); vv <- c(terms$cf, rep(1, R), rep(-1, R))
  lo <- -rs$eps - rs$const; hi <- rs$eps - rs$const; nr <- R
  if (objective == "l1") { n <- seq_len(nU); r1_ <- R + 2 * n - 1; r2_ <- R + 2 * n   # t - x >= -sigma ; t + x >= sigma
    ii <- c(ii, r1_, r1_, r2_, r2_); jj <- c(jj, ot + n, ox + n, ot + n, ox + n); vv <- c(vv, rep(1, nU), rep(-1, nU), rep(1, nU), rep(1, nU))
    lo <- c(lo, as.vector(rbind(-sig, sig))); hi <- c(hi, rep(Inf, 2 * nU)); nr <- R + 2 * nU }
  fin <- is.finite(bnd$B); nbr <- 1 + fin; rb <- nr + cumsum(nbr) - nbr + 1           # x + e- >= A ; x - e+ <= B
  ii <- c(ii, rb, rb, (rb + 1)[fin], (rb + 1)[fin]); jj <- c(jj, ox + bnd$u, oel + seq_len(nb), (ox + bnd$u)[fin], (oeu + seq_len(nb))[fin])
  vv <- c(vv, rep(1, 2 * nb), rep(1, sum(fin)), rep(-1, sum(fin)))
  blo <- rep(NA_real_, sum(nbr)); pos <- rb - nr
  blo[pos] <- bnd$A; blo[(pos + 1)[fin]] <- -Inf; bhi <- rep(Inf, sum(nbr)); bhi[(pos + 1)[fin]] <- bnd$B[fin]
  lo <- c(lo, blo); hi <- c(hi, bhi); nr <- nr + sum(nbr)
  Am <- Matrix::sparseMatrix(i = ii, j = jj, x = vv, dims = c(nr, nv))
  if (objective == "quadratic") { PEN <- 1e5; KAPPA <- 1e4 }   # keep slack dearer than fit in the quadratic
  cost <- numeric(nv); cost[osp + seq_len(2 * R)] <- PEN; cost[oel + seq_len(2 * nb)] <- KAPPA
  if (objective == "l1") {
    cost[ot + seq_len(nU)] <- wt
    s <- highs::highs_solve(L = cost, lower = rep(0, nv), upper = rep(Inf, nv), A = Am, lhs = lo, rhs = hi)
    st <- s$status_message; sol <- s$primal_solution
  } else {                                                  # interior-point QP, solved in thousands of jobs (x = 1000 y)
    SCL <- 1000; qv <- cost; qv[seq_len(nU)] <- -2 * wt * sig
    P <- Matrix::sparseMatrix(i = seq_len(nU), j = seq_len(nU), x = 2 * wt * SCL, dims = c(nv, nv))
    fh <- is.finite(hi); fl <- is.finite(lo)
    Acl <- rbind(Am[fh, , drop = FALSE], -Am[fl, , drop = FALSE], -Matrix::Diagonal(nv))
    bcl <- c(hi[fh], -lo[fl], numeric(nv)) / SCL
    s <- clarabel::clarabel(A = methods::as(Acl, "CsparseMatrix"), b = bcl, q = qv, P = methods::as(P, "CsparseMatrix"),
                            cones = list(l = nrow(Acl)), control = clarabel::clarabel_control(max_iter = 500L, verbose = FALSE))
    st <- tryCatch(names(clarabel::solver_status_descriptions())[s$status], error = function(e) as.character(s$status)); sol <- SCL * s$x
  }
  msg("solve ", st)
  x <- Y; x[unk] <- pmax(sol[seq_len(nU)], 0)
  slk <- sol[osp + seq_len(R)] + sol[osm + seq_len(R)]
  eL <- eU <- numeric(nrow(cells)); eL[unk[bnd$u]] <- sol[oel + seq_len(nb)]; eU[unk[bnd$u]] <- sol[oeu + seq_len(nb)]
  cells[, `:=`(seed = ifelse(D == 0, sigma, NA_real_), rule = ifelse(D == 0, rule, "published"), x = x, e_lo = eL, e_hi = eU, par = NULL)]
  res <- as.vector(Am[seq_len(R), seq_len(nU)] %*% sol[seq_len(nU)])
  over <- pmax(res - hi[seq_len(R)], lo[seq_len(R)] - res)
  inc <- A[unk] %in% counties
  diag <- list(year = y, objective = objective, qwi_first = qwi_first, status = st, cells = nrow(cells), unknown = nU, rows = R,
               published_only_rows_over_tol = nrow(viol), rows_needing_slack = sum(slk > 1e-6), total_slack_jobs = sum(slk),
               max_violation_after_slack = max(0, over - slk), seed_rules = as.list(table(rule[unk])), bounded_cells = nb,
               bounds_with_slack = sum(eL > 1e-6 | eU > 1e-6), unknown_jobs_county = sum(x[unk][inc]),
               unknown_jobs_seed_county = sum(sigma[unk][inc]), cells_filled_zero = sum(x[unk] < 0.5),
               seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  save_rds(cells, w(sprintf("s1/controls_%d%s.rds", y, variant))); write_json(diag, w(sprintf("s1/diag_%d%s.json", y, variant)))
  msg("stage 1 ", y, variant, " done in ", diag$seconds, " s"); invisible(cells)
}
