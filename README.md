# Local geography estimation

Estimates of UI-covered jobs by industry (NAICS, to 6 digits, by ownership) and by occupation (SOC) for New York
ZCTAs, census tracts and county × ZCTA pieces, 2019–2023, built only from public U.S. government data. This is the
R version of the New York pilot; [docs/method.md](docs/method.md) gives every step and parameter.

## Run it on GitHub (no local setup)

1. In **Settings → Secrets and variables → Actions**, add the secret `BLS_CONTACT_EMAIL`. BLS asks automated
   clients for a contact address; it is sent in the User-Agent to `www.bls.gov` and `data.bls.gov` only.
2. Optional, for check V4: add the secret `CTPP_URL`, a private download link to a zip holding the CTPP 2017–2021
   tables `B202104_industry_tract_ny.csv` and `B202106_occupation_tract_ny.csv`. CTPP needs an account, so the
   tables are not in this repository. Without the secret, V4 is skipped. With it, `validation/v4_ctpp.json` holds CTPP tract totals, so check the CTPP terms
   before ticking *release* in a public repository.
3. **Actions → estimate → Run workflow**. Pick the years (default 2019–2023).

The run downloads the inputs (cached for later runs), builds the input tables, runs every year in parallel and
then the harmonized series and validation. The run's page shows a table of headline checks for each year, and the
tables are in the run's **estimates** artifact. Tick *release* to
also attach them to a GitHub release.

## Run it locally

R ≥ 4.1 with the packages in `DESCRIPTION`. From the repository root:

```sh
export BLS_CONTACT_EMAIL=you@example.org
Rscript run.R all                 # or step by step:
Rscript run.R download            # public inputs -> data/raw (re-runs skip files already there)
Rscript run.R inputs              # input tables -> data/work
Rscript run.R naics               # NAICS 2017 -> 2022 weights for New York
Rscript run.R year 2019 2020      # stages 1-3, variants, hold-outs and tables for those years -> output
Rscript run.R final 2019 2020     # harmonized series and validation -> output, output/validation
Rscript run.R compare runA runB   # how far two output folders differ, table by table
```

`LGE_RAW`, `LGE_WORK` and `LGE_OUT` move the three folders.

## Trying a change to the method

Change the R code on a branch, run the workflow on that branch, download both runs' **estimates** artifacts and run
`Rscript run.R compare <old> <new>`. `output/validation/validation_summary.json` and `v4_ctpp.json` give the
checks for each run.

## Code

| File | What it does |
|---|---|
| `R/download.R` | Every source address; downloads into `data/raw` |
| `R/inputs.R` | QCEW, CBP/ZBP, NAICS weights, ZIP placement, LODES seeds, OEWS and PUMS tables |
| `R/stage1.R` | Fills suppressed QCEW cells (weighted L1 LP with HiGHS, or a quadratic with Clarabel) |
| `R/stage2.R` | County controls → 2020 blocks (LODES) → 6-digit industries on ZCTAs (ZBP + IPF) |
| `R/stage3.R` | Occupations from OEWS staffing patterns raked to New York and to OEWS areas |
| `R/publish.R` | Published tables, flags, sensitivity ranges, harmonized 2019–2023 series |
| `R/validate.R` | Checks V1–V6 |
| `run.R` | Runs the steps |

## Outputs (`output/`)

- `ind_{zcta,tract,county_zcta}_{year}`: `own` (0 all, 1 federal, 2 state, 3 local, 5 private), `level`, `naics`,
  `est`, `est_unrounded`, `flags`, `phi` (share from suppressed cells), `psi` (share placed by fallback), `lo`/`hi`
  (range across the base run and its four variants), `h` (half-range ÷ estimate), `partial` (ZCTA crosses the state line).
- `occ_{zcta,tract,county_zcta}_{year}`: `level` (total, major, detailed), `soc`, `est`, `est_unrounded`, `flags`, `lo`, `hi`, `h`.
- `*_unknown_county_{year}`: jobs QCEW gives no county; they are in no ZCTA or tract.
- `ind_zcta_harmonized_*`, `occ_zcta_harmonized_*` and the component lists: codes merged where NAICS 2017/2022 or
  the OEWS hybrid/2018 SOC codes split or combine.
- Flags: U under 10 jobs, L under 50, S over half from suppressed cells, F over half placed by fallback, Z no ZCTA.

## Differences from the Python pilot

The R code follows the Python that produced the pilot tables. In a local test on 2019, with Python stand-ins for the
`highs`, `clarabel` and `nanoparquet` packages, the R run matched it: same seed rules and
rows in stage 1 (cells differ by at most 1.5 jobs where the LP has ties; the quadratic is identical), the same
stage 2 and stage 3 diagnostics (V5 error 0.0943 in both), the same ZCTA tables to within 1.3 jobs, and the same
V2, V3, V4 and harmonized components. On GitHub Actions with the real R packages (December 2026), all five years
2019–2023 matched the pilot's total jobs, stage 1 seed rules, stage 2 fallback counts and checks V2, V3, V5 and V6.
Known differences:

- **V1 hold-outs** are drawn with R's random numbers, so the sample of hidden cells differs from the pilot's.
- **V4 noise floor** uses R's random numbers (same seed number, different draws).
- **Solver versions**: the R `highs` and `clarabel` packages may ship other solver versions, which can pick a
  different solution among LP ties.
- **TIGER**: the pilot could not read the Cayuga County TIGER faces file and placed that county's affected ZIPs by
  the county rule; a run here may read it.
- **QWI** comes from LEHD's latest release, so a later run can see revised QWI values.
