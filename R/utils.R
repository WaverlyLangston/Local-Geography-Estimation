# Shared helpers: paths, I/O, NAICS tree, IPF.
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(0)
YEARS <- 2019:2023
RAW  <- Sys.getenv("LGE_RAW",  "data/raw")
WORK <- Sys.getenv("LGE_WORK", "data/work")
OUT  <- Sys.getenv("LGE_OUT",  "output")
SC   <- c("<5", "5_9", "10_19", "20_49", "50_99", "100_249", "250_499", "500_999", "1000")
CNS  <- setNames(sprintf("CNS%02d", 1:20), c("11", "21", "22", "23", "31-33", "42", "44-45", "48-49", "51", "52", "53",
                                             "54", "55", "56", "61", "62", "71", "72", "81", "92"))
GRP  <- c("5" = "P", "1" = "F", "2" = "L", "3" = "L")      # ownership -> LODES group
p <- function(...) file.path(...)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
mk <- function(d) { dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
save_rds <- function(x, f) { mk(dirname(f)); saveRDS(x, f, compress = FALSE) }
# Published tables are parquet (nanoparquet); without it they fall back to csv.gz.
write_tab <- function(x, f) {
  mk(dirname(f))
  if (requireNamespace("nanoparquet", quietly = TRUE)) nanoparquet::write_parquet(as.data.frame(x), paste0(f, ".parquet"))
  else fwrite(x, paste0(f, ".csv.gz"))
}
read_tab <- function(f) {                                   # f without extension: .parquet if present, else .csv.gz
  if (file.exists(paste0(f, ".parquet"))) return(as.data.table(nanoparquet::read_parquet(paste0(f, ".parquet"))))
  cc <- intersect(c("county", "zcta", "tract", "naics", "soc", "naics_h", "soc_h"), names(fread(paste0(f, ".csv.gz"), nrows = 0)))
  fread(paste0(f, ".csv.gz"), colClasses = list(character = cc))
}
write_json <- function(x, f) { mk(dirname(f)); jsonlite::write_json(x, f, auto_unbox = TRUE, pretty = TRUE, digits = NA) }
read_zip_txt <- function(z, ...) {                         # first .txt/.csv inside a zip, all columns character
  inner <- grep("\\.(txt|csv)$", unzip(z, list = TRUE)$Name, value = TRUE)[1]
  fread(cmd = sprintf("unzip -p '%s' '%s'", z, inner), colClasses = "character", encoding = "Latin-1", ...)
}
num <- function(s) suppressWarnings(as.numeric(ifelse(s == "N", NA, s)))
key3 <- function(a, o, k) paste(a, o, k, sep = "|")

# ---- QCEW industry tree: 10 total, 101/102 domain, 10xx supersector, sector (31-33 style), 3- to 6-digit
SECMAP <- c("31" = "31-33", "32" = "31-33", "33" = "31-33", "44" = "44-45", "45" = "44-45", "48" = "48-49", "49" = "48-49")
SUPER  <- c("11" = "1011", "21" = "1011", "23" = "1012", "31-33" = "1013", "22" = "1021", "42" = "1021", "44-45" = "1021",
            "48-49" = "1021", "51" = "1022", "52" = "1023", "53" = "1023", "54" = "1024", "55" = "1024", "56" = "1024",
            "61" = "1025", "62" = "1025", "71" = "1026", "72" = "1026", "81" = "1027", "92" = "1028", "99" = "1029")
sec2 <- function(k) { s <- substr(k, 1, 2); ifelse(s %in% names(SECMAP), SECMAP[s], s) }
nlevel <- function(k) fifelse(k == "10", 0L, fifelse(k %in% c("101", "102"), 1L,
          fifelse(nchar(k) == 4 & startsWith(k, "10"), 2L, fifelse(k %in% names(SUPER), 3L, nchar(k) + 1L))))
nparent <- function(k) {
  L <- nlevel(k); out <- substr(k, 1, nchar(k) - 1)
  out[L == 4L] <- sec2(k[L == 4L]); out[L == 3L] <- SUPER[k[L == 3L]]
  out[L == 2L] <- ifelse(k[L == 2L] %in% c("1011", "1012", "1013"), "101", "102")
  out[L == 1L] <- "10"; out[L == 0L] <- NA; unname(out)
}
sector_of <- function(k) { L <- nlevel(k); unname(fifelse(L < 3, NA_character_, fifelse(L == 3, k, sec2(k)))) }
# long table of (k, a, d): every ancestor a of k at distance d = 1, 2, ... (nearest first)
ancestors <- function(codes) {
  codes <- unique(codes); out <- list(); cur <- data.table(k = codes, a = codes); d <- 0L
  repeat { cur[, a := nparent(a)]; cur <- cur[!is.na(a)]; if (!nrow(cur)) break; d <- d + 1L
           out[[d]] <- cur[, .(k, a, d = d)] }
  rbindlist(out)
}
# Iterative proportional fitting of M (rows x cols) to row targets rt and column targets ct.
ipf <- function(M, rt, ct, tol = 1e-6, maxit = 1000L) {
  it <- 0L; err <- Inf
  while (it < maxit) {
    rs <- rowSums(M); M <- M * ifelse(rs > 0, rt / rs, 0)
    cs <- colSums(M); M <- sweep(M, 2, ifelse(cs > 0, ct / cs, 0), `*`)
    err <- max(abs(rowSums(M) - rt) / pmax(rt, 1), abs(colSums(M) - ct) / pmax(ct, 1)); it <- it + 1L
    if (err < tol) break
  }
  list(M = M, it = it, err = err)
}
# Metro areas wholly in New York (QCEW codes) and their counties, from the Feb. 2013 delineation sheet QCEW uses for 2019-2023.
ny_metros <- function() {
  x <- as.data.table(readxl::read_excel(p(RAW, "misc/qcew_cw.xlsx"), sheet = "Feb. 2013 Crosswalk", col_types = "text"))
  x <- x[, .(county = `County Code`, msa = `MSA Code`)][!is.na(msa)]
  x[, all_ny := all(substr(county, 1, 2) == "36"), by = msa][all_ny == TRUE, .(county, msa)]
}
