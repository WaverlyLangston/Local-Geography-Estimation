# Step 0b: turn the raw downloads into the input tables the stages read (all in WORK).
source("R/utils.R")
w <- function(...) p(WORK, ...); r <- function(...) p(RAW, ...)
build_inputs <- function(years = YEARS) {
  # QCEW annual averages, size class 0: area, own, ind, agglvl, year, N (establishments), Y (jobs), D (1 = published)
  fs <- sort(list.files(r("qcew"), "\\.csv$", full.names = TRUE), method = "radix")
  q <- rbindlist(lapply(fs, fread, select = c("area_fips", "own_code", "industry_code", "agglvl_code", "size_code", "year", "qtr",
                                             "disclosure_code", "annual_avg_estabs", "annual_avg_emplvl"),
                        colClasses = list(character = c("area_fips", "industry_code", "disclosure_code", "qtr"))))
  q <- q[qtr == "A" & size_code == 0, .(area = area_fips, own = own_code, ind = industry_code, agglvl = agglvl_code, year,
                                         N = annual_avg_estabs, Y = annual_avg_emplvl, D = as.integer(disclosure_code != "N" | is.na(disclosure_code)))]
  save_rds(q, w("qcew.rds"))
  save_rds(ny_metros(), w("metros.rds"))
  build_cbp(years); build_naics_v(); build_zip_place(years); build_lodes(); build_oews(years)
  oa <- as.data.table(readxl::read_excel(r("oews/area_definitions_m2019.xlsx"), col_types = "text"))
  fwrite(oa[`FIPS code` == "36", .(county = paste0("36", `County code`), r = `May 2019 MSA code`)], w("oews_area.csv"))
  msg("inputs built")
}
# CBP county (NY) and U.S. by size class; ZBP New York detail (establishments by size) and totals; NAICS 2017 codes as tree nodes
cbp_code <- function(c) { c <- trimws(c); s <- sub("[-/]+$", "", c)
  ifelse(c == "------", "10", ifelse(nchar(s) == 2, ifelse(s %in% names(SECMAP), SECMAP[s], s), s)) }
build_cbp <- function(years) {
  co <- us <- zd <- zt <- list()
  for (y in years) { yy <- substr(y, 3, 4); f <- function(n) r("cbp", sprintf("%s%s%s.zip", substr(n, 1, 3), yy, substring(n, 4)))
    d <- read_zip_txt(f("cbpco"))[fipstate == "36"]
    x <- d[, .(county = paste0("36", fipscty), year = y, k = cbp_code(naics), emp = num(emp), emp_nf, est = num(est))]
    x[emp_nf == "N", emp := NA]; for (s in SC) x[, (paste0("n", s)) := num(d[[paste0("n", s)]])]; co[[length(co) + 1]] <- x
    u <- read_zip_txt(f("cbpus"))[lfo == "-"]
    x <- u[, .(year = y, k = cbp_code(naics), emp = num(emp), est = num(est))]
    for (s in SC) { x[, (paste0("E", s)) := num(u[[paste0("e", s)]])]; x[, (paste0("N", s)) := num(u[[paste0("n", s)]])] }
    us[[length(us) + 1]] <- x
    d <- read_zip_txt(f("zbpdetail"))[stabbr == "NY"]
    x <- d[, .(zip, year = y, k = cbp_code(naics), est = num(est), cty_name)]
    for (s in SC) x[, (paste0("n", s)) := num(d[[paste0("n", s)]])]; zd[[length(zd) + 1]] <- x
    d <- read_zip_txt(f("zbptotals"))[stabbr == "NY"]
    zt[[length(zt) + 1]] <- d[, .(zip, year = y, emp = num(emp), emp_nf, est = num(est), cty_name)]
  }
  save_rds(rbindlist(co), w("cbp_co_ny.rds")); save_rds(rbindlist(us), w("cbp_us.rds"))
  save_rds(rbindlist(zd), w("zbp_ny_detail.rds")); save_rds(rbindlist(zt), w("zbp_ny_totals.rds"))
}
# NAICS 2017 -> 2022 weights v (national): v = 2022 employment of each linked 2022 code / sum over the 2017 code's links
build_naics_v <- function() {
  d <- tempfile(); unzip(r("misc/naics2022.zip"), exdir = d); f <- list.files(d, "\\.xlsx?$", full.names = TRUE, recursive = TRUE)[1]
  x <- as.data.table(readxl::read_excel(f, sheet = "NAICS Comparison Table ", col_names = FALSE, skip = 3, col_types = "text"))
  x <- x[, c(1, 2, 4, 6, 8, 11)]; setnames(x, c("type", "k17", "k22", "comp", "e17", "e22"))
  x <- x[!is.na(k17) & !is.na(k22)][, `:=`(k17 = as.character(as.integer(as.numeric(k17))), k22 = as.character(as.integer(as.numeric(k22))))]
  x <- unique(x, by = c("k17", "k22"))[, e := fcoalesce(suppressWarnings(as.numeric(e22)), 0)]
  x[, v := if (sum(e) > 0) e / sum(e) else 1 / .N, by = k17]
  fwrite(x[, .(type, k17, k22, v)], w("naics_v_national.csv")); unlink(d, recursive = TRUE)
}
# NAICS weights for New York: split each 2017 code by New York's 2022 statewide employment in its linked 2022 codes
# (stage 1 fills for 2022); national weights where those codes have no New York jobs.
build_naics_v_ny <- function(ctl22) {
  v <- fread(w("naics_v_national.csv"), colClasses = list(character = c("k17", "k22")))
  c <- ctl22[area == "36000" & own %in% c(1, 2, 3, 5) & nchar(ind) == 6, .(e = sum(x)), by = .(k22 = ind)]
  v <- c[v, on = "k22"][, e := fcoalesce(e, 0)][, g := sum(e), by = k17]
  v[, v := fifelse(g > 0, e / fifelse(g > 0, g, 1), v)]
  fwrite(v[, .(type, k17, k22, v)], w("naics_v.csv"))
}
# ZIP placement (Census sources only): 1 ZIP code is a 2020 ZCTA in New York -> that ZCTA; 2 else ZIP has TIGER 2020 address
# ranges -> ZCTAs by share of ranges; 3 else the county ZBP gives (spread later by LODES jobs).
build_zip_place <- function(years) {
  rel <- fread(r("census/tab20_zcta520_county20_natl.txt"), sep = "|", colClasses = "character", na.strings = "")
  zny <- unique(rel[!is.na(GEOID_ZCTA5_20) & startsWith(GEOID_COUNTY_20, "36"), GEOID_ZCTA5_20])
  cou <- fread(r("census/st36_ny_cou2020.txt"), sep = "|", colClasses = "character")
  nm <- c(setNames(paste0("36", cou$COUNTYFP), toupper(sub(" County", "", cou$COUNTYNAME, fixed = TRUE))),
          "SAINT LAWRENCE" = "36089", "ST LAWRENCE" = "36089", "ST. LAWRENCE" = "36089")
  t <- readRDS(w("zbp_ny_totals.rds"))[, .(zip, year, cfips = unname(nm[trimws(toupper(cty_name))]))]
  t[, kind := fifelse(zip %in% zny, "zcta", "county")]
  T <- fread(r("census/tiger_zip.csv"), colClasses = "character", na.strings = "")[!is.na(zcta) & st == "36"]
  T <- T[, .(w = sum(as.numeric(w))), by = .(zip, zcta)][, w := w / sum(w), by = zip]
  a <- t[kind == "zcta", .(year, zip, level = "zcta", zcta = zip, cfips, w = 1)]
  rest <- t[kind != "zcta"]
  b <- T[rest, on = "zip", nomatch = 0][, .(year, zip, level = "tiger", zcta, cfips, w)]
  cc <- rest[!zip %in% b$zip, .(year, zip, level = "county", zcta = "", cfips, w = 1)]
  save_rds(rbind(a, b, cc), w("zip_place.rds"))
}
# LODES seeds: block x ownership group (P = JT02, F = JT04, L = JT00 - JT02 - JT04 floored at 0, ALL = JT00) x sector (CNS, C000)
build_lodes <- function() {
  cols <- c("w_geocode", "C000", sprintf("CNS%02d", 1:20))
  S <- rbindlist(lapply(2017:2023, function(y) {
    d <- lapply(c("JT00", "JT02", "JT04"), function(jt) melt(fread(r(sprintf("lodes/ny_wac_S000_%s_%d.csv.gz", jt, y)), select = cols,
                colClasses = list(character = "w_geocode")), id.vars = "w_geocode", variable.name = "sector", value.name = jt, variable.factor = FALSE))
    m <- Reduce(function(a, b) merge(a, b, by = c("w_geocode", "sector"), all = TRUE), d)
    for (j in c("JT00", "JT02", "JT04")) set(m, which(is.na(m[[j]])), j, 0)
    m[, L := pmax(JT00 - JT02 - JT04, 0)]
    melt(m[, .(block = w_geocode, sector, P = JT02, F = JT04, L, ALL = JT00)], id.vars = c("block", "sector"),
         variable.name = "group", value.name = "W", variable.factor = FALSE)[W > 0][, year := y]
  }))
  save_rds(S, w("lodes_seeds.rds"))
  xw <- fread(r("lodes/ny_xwalk.csv.gz"), select = c("tabblk2020", "cty", "trct", "zcta"), colClasses = "character", na.strings = NULL)
  save_rds(xw[, .(block = tabblk2020, county = cty, tract = trct, zcta)], w("xwalk.rds"))
}
# OEWS tables (all columns as text, names lower case); New York rows of the state-by-industry research estimates; ACS PUMS subset
OEWS_FILES <- c(in4 = "natsector|nat3d|nat3d_owner|nat4d|nat4d_owner|nat5d_6d|national_owner", ma = "MSA|BOS", st = "state")
read_xl <- function(f, ...) { x <- as.data.table(readxl::read_excel(f, col_types = "text", .name_repair = "minimal", ...)); setnames(x, tolower(names(x))); x }
build_oews <- function(years) {
  for (y in years) { yy <- substr(y, 3, 4)
    for (z in names(OEWS_FILES)) {
      zf <- r(sprintf("oews/oesm%s%s.zip", yy, z)); inside <- unzip(zf, list = TRUE)$Name
      for (f in strsplit(OEWS_FILES[[z]], "|", fixed = TRUE)[[1]]) {
        n <- grep(sprintf("(^|/)%s_M%d_dl\\.xlsx$", f, y), inside, value = TRUE, ignore.case = TRUE)
        if (length(n) != 1) stop("OEWS file ", f, " ", y, " not found in ", zf)
        d <- tempfile(); unzip(zf, files = n, exdir = d, junkpaths = TRUE)
        save_rds(read_xl(list.files(d, full.names = TRUE)), w(sprintf("oews/%s_%d.rds", f, y))); unlink(d, recursive = TRUE)
      } }
    keep <- c("area", "area_title", "naics", "naics_title", "i_group", "occ_code", "occ_title", "o_group", "tot_emp", "emp_prse", "pct_total")
    sr <- rbindlist(lapply(sort(Sys.glob(r(sprintf("oews/research/oes_research_%d_sec_*.xlsx", y)))), function(f) {
      x <- read_xl(f); setnames(x, gsub(" ", "_", trimws(names(x)))); x[sprintf("%02d", as.integer(area)) == "36", ..keep] }))
    save_rds(sr[, year := y], w(sprintf("oews/research_ny_%d.rds", y)))
  }
  save_rds(fread(r("pums/pums_sub.csv"), colClasses = "character")[, PWGTP := as.integer(PWGTP)], w("pums_sub.rds"))
}
