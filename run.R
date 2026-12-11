#!/usr/bin/env Rscript
# Pipeline driver. Usage: Rscript run.R STEP [YEAR ...]
#   download  fetch public inputs into data/raw (needs BLS_CONTACT_EMAIL)      inputs  build data/work tables
#   naics     NAICS 2017->2022 weights for New York (stage 1 for 2022 with national weights, then New York weights)
#   year      every stage, variant and V1 hold-out run for the given years       final   harmonized series and validation
#   all       everything above in order                                         compare DIR_A DIR_B  differences between two output folders
for (f in c("utils", "download", "inputs", "stage1", "stage2", "stage3", "publish", "validate")) source(file.path("R", paste0(f, ".R")))
w <- function(...) p(WORK, ...)
VARIANTS <- c("qwifirst", "d10", "avg3", "quad")            # sensitivity runs behind lo/hi/h in the published tables
run_naics <- function() {
  stage1(2022, naics_v = w("naics_v_national.csv")); build_naics_v_ny(readRDS(w("s1/controls_2022.rds")))
}
run_year <- function(y) {
  ctl <- function(v = "") w(sprintf("s1/controls_%d%s.rds", y, v))
  stage1(y); stage1(y, objective = "quadratic"); stage1(y, qwi_first = TRUE)
  d <- v1_design(y)
  for (b in sort(unique(d$batch))) stage1(y, holdout = d[batch == b, .(area, own, ind)], holdout_tag = paste0("ho", b))
  stage2(y); stage2(y, delta = 0.10, tag = "d10"); stage2(y, lodes = "avg3", tag = "avg3")
  stage2(y, tag = "qwifirst", ctl = ctl("_l1_qwifirst")); stage2(y, tag = "quad", ctl = ctl("_quadratic"))
  for (t in c("base", "d10", "avg3")) stage3(y, t)
  stage3(y, "qwifirst", ctl("_l1_qwifirst")); stage3(y, "quad", ctl("_quadratic"))
  publish_ind(y, VARIANTS); publish_occ(y, VARIANTS)
}
run_final <- function(years) {
  harmonize(years); validate(years)
  if (all(file.exists(p(RAW, "ctpp", c("B202104_industry_tract_ny.csv", "B202106_occupation_tract_ny.csv")))) && all(2019:2021 %in% years)) v4_ctpp()
  else msg("V4 skipped: CTPP tables not in ", p(RAW, "ctpp"), " or 2019-2021 not all run")
}
compare_runs <- function(a, b) {                            # how much two output folders differ, table by table (all-ownership rows)
  fs <- intersect(sub("\\.(parquet|csv\\.gz)$", "", list.files(a, "^(ind|occ)_(zcta|tract|county_zcta)_[0-9]{4}\\.")),
                  sub("\\.(parquet|csv\\.gz)$", "", list.files(b, "^(ind|occ)_(zcta|tract|county_zcta)_[0-9]{4}\\.")))
  r <- rbindlist(lapply(fs, function(f) { x <- lapply(c(a, b), function(d) { t <- read_tab(p(d, f)); if ("own" %in% names(t)) t <- t[own == 0]
    t[, c(intersect(c("county", "zcta", "tract", "level", "naics", "soc"), names(t)), "est_unrounded"), with = FALSE] })
    m <- merge(x[[1]], x[[2]], by = setdiff(names(x[[1]]), "est_unrounded"), all = TRUE); m[is.na(m)] <- 0
    m[, .(table = f, cells = .N, total_a = sum(est_unrounded.x), total_b = sum(est_unrounded.y),
          wape = sum(abs(est_unrounded.x - est_unrounded.y)) / sum(est_unrounded.x), max_abs_diff = max(abs(est_unrounded.x - est_unrounded.y))), by = level] }))
  print(r); fwrite(r, "comparison.csv"); invisible(r)
}
a <- commandArgs(TRUE); step <- a[1]; years <- if (length(a) > 1 && step != "compare") as.integer(a[-1]) else YEARS
switch(step, download = download_all(years), inputs = build_inputs(years), naics = run_naics(),
       year = for (y in years) run_year(y), final = run_final(years),
       compare = compare_runs(a[2], a[3]),
       all = { download_all(years); build_inputs(years); run_naics(); for (y in years) run_year(y); run_final(years) },
       stop("unknown step: ", step))
