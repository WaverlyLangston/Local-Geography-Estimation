# Step 0a: download every public input into RAW. Re-runs skip files already present.
# BLS asks automated clients for a contact e-mail in the User-Agent; it is read from BLS_CONTACT_EMAIL and sent to BLS only.
source("R/utils.R")
CENSUS <- "https://www2.census.gov"; LEHD <- "https://lehd.ces.census.gov/data"; BLS <- "https://www.bls.gov"
fetch <- function(url, dest, tries = 3) {
  if (file.exists(dest) && file.size(dest) > 0) return(invisible(TRUE))
  mk(dirname(dest)); bls <- grepl("^https://(www|data)\\.bls\\.gov/", url)
  ua <- if (bls) c("-A", sprintf("'Mozilla/5.0 (research; contact: %s)'", Sys.getenv("BLS_CONTACT_EMAIL"))) else character()
  for (i in seq_len(tries)) {
    code <- system2("curl", c("-sSL", "--retry", "2", "--max-time", "1800", ua, "-o", shQuote(paste0(dest, ".part")),
                              "-w", "'%{http_code}'", shQuote(url)), stdout = TRUE)
    if (identical(code, "200")) { file.rename(paste0(dest, ".part"), dest); if (bls) Sys.sleep(0.3); return(invisible(TRUE)) }
    unlink(paste0(dest, ".part")); Sys.sleep(5 * i)
  }
  stop("download failed (HTTP ", code, "): ", url)
}
download_all <- function(years = YEARS) {
  if (Sys.getenv("BLS_CONTACT_EMAIL") == "") stop("Set BLS_CONTACT_EMAIL (BLS requires a contact address in the User-Agent).")
  r <- function(...) p(RAW, ...)
  # geography and classification
  fetch(p(CENSUS, "geo/docs/maps-data/data/rel2020/zcta520/tab20_zcta520_county20_natl.txt"), r("census/tab20_zcta520_county20_natl.txt"))
  fetch(p(CENSUS, "geo/docs/reference/codes2020/cou/st36_ny_cou2020.txt"), r("census/st36_ny_cou2020.txt"))
  fetch(p(BLS, "cew/classifications/areas/qcew-county-msa-csa-crosswalk.xlsx"), r("misc/qcew_cw.xlsx"))
  fetch("https://data.bls.gov/cew/apps/bls_naics/naics2022.zip", r("misc/naics2022.zip"))
  fetch(p(BLS, "oes/oes_2019_hybrid_structure.xlsx"), r("misc/oes_2019_hybrid_structure.xlsx"))
  fetch(p(BLS, "oes/2019/may/area_definitions_m2019.xlsx"), r("oews/area_definitions_m2019.xlsx"))
  # QCEW annual averages by area (counties, unknown county 36999, state, U.S., metros wholly in New York)
  cty <- fread(r("census/st36_ny_cou2020.txt"), colClasses = "character")[, paste0("36", COUNTYFP)]
  areas <- c(cty, "36999", "36000", "US000", unique(ny_metros()$msa))
  for (y in years) for (a in areas) fetch(sprintf("https://data.bls.gov/cew/data/api/%d/a/area/%s.csv", y, a), r(sprintf("qcew/%d_%s.csv", y, a)))
  # CBP and ZBP
  for (y in years) { yy <- substr(y, 3, 4)
    for (f in c(sprintf("cbp%sco", yy), sprintf("cbp%sus", yy), sprintf("zbp%sdetail", yy), sprintf("zbp%stotals", yy)))
      fetch(sprintf("%s/programs-surveys/cbp/datasets/%d/%s.zip", CENSUS, y, f), r("cbp", paste0(f, ".zip"))) }
  # LODES 8 workplace area characteristics; 2017-2023 (earlier/later years are fallback seeds)
  for (y in 2017:2023) for (jt in c("JT00", "JT02", "JT04"))
    fetch(sprintf("%s/lodes/LODES8/ny/wac/ny_wac_S000_%s_%d.csv.gz", LEHD, jt, y), r(sprintf("lodes/ny_wac_S000_%s_%d.csv.gz", jt, y)))
  fetch(p(LEHD, "lodes/LODES8/ny/ny_xwalk.csv.gz"), r("lodes/ny_xwalk.csv.gz"))
  # QWI county x 4-digit private employment: keep all-sex/all-age rows only (the 0.9 GB file is deleted after filtering)
  qf <- r("qwi/qwi_ny_county_n4.csv")
  if (!file.exists(qf)) {
    g <- r("qwi/qwi_ny_sa_f_gc_n4_op_u.csv.gz"); fetch(p(LEHD, "qwi/latest_release/ny/qwi_ny_sa_f_gc_n4_op_u.csv.gz"), g)
    x <- fread(cmd = sprintf("gzip -dc '%s' | awk -F, 'NR==1 || ($3==\"C\" && $8==\"0\" && $9==\"A00\")'", g),
               select = c("geo_level", "geography", "ind_level", "industry", "ownercode", "year", "quarter", "Emp", "EmpS"),
               colClasses = list(character = c("geography", "industry", "ind_level")))
    fwrite(x[year >= 2017], qf); unlink(g)
  }
  # OEWS: national industry, metro/nonmetro, state files; New York state-by-industry research estimates
  for (y in years) { yy <- substr(y, 3, 4)
    for (f in c("in4", "ma", "st")) fetch(sprintf("%s/oes/special-requests/oesm%s%s.zip", BLS, yy, f), r(sprintf("oews/oesm%s%s.zip", yy, f)))
    for (s in c("11-81", "21-22-23", "31-32-33", "42-44-45", "48-49", "51-54", "52-53", "55-56", "61", "62", "71-72", "99"))
      fetch(sprintf("%s/oes/special-requests/oes_research_%d_sec_%s.xlsx", BLS, y, s), r(sprintf("oews/research/oes_research_%d_sec_%s.xlsx", y, s))) }
  # ACS PUMS 2019-2023 5-year persons: kept only as the subset stage 3 uses (crop, animal production, private households)
  pf <- r("pums/pums_sub.csv")
  if (!file.exists(pf)) {
    z <- r("pums/csv_pus.zip"); fetch(p(CENSUS, "programs-surveys/acs/data/pums/2023/5-Year/csv_pus.zip"), z)
    x <- rbindlist(lapply(grep("\\.csv$", unzip(z, list = TRUE)$Name, value = TRUE), function(n)
      fread(cmd = sprintf("unzip -p '%s' '%s'", z, n), select = c("NAICSP", "SOCP", "COW", "ESR", "PWGTP"), colClasses = "character")))
    x <- x[COW %in% c("1", "2") & ESR %in% c("1", "2", "4", "5") & substr(NAICSP, 1, 3) %in% c("111", "112", "814")]
    fwrite(x, pf); unlink(z)
  }
  # TIGER/Line 2020 address ranges, edges and faces by county (for ZIPs that are not ZCTA codes); reduced to one table
  tz <- r("census/tiger_zip.csv")
  if (!file.exists(tz)) { tiger_zip(cty, tz) }
  # CTPP 2017-2021 workplace tables (need a CTPP account): from CTPP_URL (zip with the two CSVs) or already in RAW/ctpp
  if (Sys.getenv("CTPP_URL") != "" && !file.exists(r("ctpp/B202104_industry_tract_ny.csv"))) {
    fetch(Sys.getenv("CTPP_URL"), r("ctpp/ctpp.zip")); unzip(r("ctpp/ctpp.zip"), exdir = r("ctpp"), junkpaths = TRUE); unlink(r("ctpp/ctpp.zip"))
  }
  msg("downloads complete")
}
# ZIP -> (state, county, tract, ZCTA) address-range counts from TIGER/Line 2020 ADDR -> EDGES -> FACES (by street side).
tiger_zip <- function(cty, out) {
  rd <- function(c, t, f) {
    z <- p(RAW, sprintf("tiger/tl_2020_%s_%s.zip", c, t))
    fetch(sprintf("%s/geo/tiger/TIGER2020/%s/tl_2020_%s_%s.zip", CENSUS, toupper(t), c, t), z)
    d <- tempfile(); unzip(z, files = sprintf("tl_2020_%s_%s.dbf", c, t), exdir = d)
    x <- as.data.table(foreign::read.dbf(p(d, sprintf("tl_2020_%s_%s.dbf", c, t)), as.is = TRUE))[, ..f]
    unlink(d, recursive = TRUE); x[, (f) := lapply(.SD, as.character)]
  }
  res <- rbindlist(lapply(cty, function(c) {
    a <- tryCatch({
      a <- rd(c, "addr", c("TLID", "SIDE", "ZIP")); e <- rd(c, "edges", c("TLID", "TFIDL", "TFIDR"))
      f <- rd(c, "faces", c("TFID", "STATEFP20", "COUNTYFP20", "TRACTCE20", "ZCTA5CE20"))
      a <- e[a, on = "TLID"][, TFID := fifelse(SIDE == "L", TFIDL, TFIDR)]
      f[a, on = "TFID"][, .(w = .N), by = .(zip = ZIP, st = STATEFP20, cf = COUNTYFP20, tract = TRACTCE20, zcta = ZCTA5CE20)]
    }, error = function(e) { msg("TIGER county ", c, " skipped: ", conditionMessage(e)); NULL })
    unlink(Sys.glob(p(RAW, sprintf("tiger/tl_2020_%s_*.zip", c)))); a
  }))
  fwrite(res[, .(w = sum(w)), by = .(zip, st, cf, tract, zcta)], out)
}
