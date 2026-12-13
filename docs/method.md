# Method

What the code does, in order, with the parameters it uses. Each step names its file.

## Data (`R/download.R`, all public)

| Source | Use |
|---|---|
| BLS QCEW annual files, NY counties, state, metros and U.S., 2019–2023 | Controls: employment, establishments and the suppression flag by area × ownership × NAICS |
| Census CBP county and U.S., ZBP detail and totals, 2019–2023 | Seeds and size-class bounds (stage 1); 6-digit industry mixes on ZIPs (stage 2) |
| LEHD QWI (latest release), NY counties × NAICS 4-digit | Seeds for suppressed private cells (stage 1) |
| LEHD LODES 8 WAC, NY blocks, 2017–2023 | Where the jobs are: block shares by sector and ownership group (stage 2) |
| Census 2020 block, tract and ZCTA relationship files; TIGER/Line 2020 address features | Block → tract/ZCTA; ZIP → ZCTA placement |
| Census NAICS 2017 → 2022 concordance | NAICS weights for 2022–2023 |
| BLS OEWS national industry, state and area files; OEWS area definitions; ACS 1-year PUMS (NY) | Occupation patterns and targets (stage 3) |
| BLS OEWS 2019 hybrid structure | Harmonizing SOC codes across years |
| CTPP 2017–2021 tract tables B202104, B202106 (account required; not downloaded) | Check V4 only |

## Inputs (`R/inputs.R`)

QCEW rows become cells `(area, own, NAICS, year)` with value `Y`, establishments `N` and `D = 1` when published.
ZIPs are placed on 2020 ZCTAs: a ZIP with a same-code ZCTA goes there; other street ZIPs go where TIGER/Line 2020
address ranges put them; PO-box and unplaced ZIPs go to the ZBP county and are spread over that county's ZCTAs by LODES jobs in the sector
(stage 2). LODES WAC jobs are summed per block by
sector (CNS01–20) and ownership group (private, federal, state and local, and all). NAICS 2017 → 2022 weights come
from the concordance, weighted by U.S. employment, then by New York employment from stage 1 run for 2022
(`run.R naics`).

## Stage 1: fill suppressed QCEW cells (`R/stage1.R`)

One program per year over the 62 counties, unknown county (36999), the state and the metros wholly in New York.

1. **Seeds σ** for each suppressed cell, first rule that applies:
   - state cells: the published state parent × the national mix, else establishments × national average size;
   - private county cells: CBP employment × the ratio of QCEW to CBP at the nearest published parent, then QWI the
     same way (QWI first in the `qwifirst` variant);
   - other county cells (government, unknown county, and private cells with no CBP or QWI seed): establishments ×
     the state's average size for that cell, else the national average size;
   - metro cells: the sum of their counties' published or seeded values.
2. **Constraints**: each industry-tree, area (counties + unknown = state, metro = its counties) and ownership sum holds
   within rounding, ±(terms + 1)/2, with slack at cost 100. Private county cells get CBP size-class bounds
   0.75 A ≤ x ≤ 1.33 B with slack at cost 10.
3. **Objective**: minimise Σ |x − σ| / max(σ, 1), solved by HiGHS. The `quad` variant minimises Σ (x − σ)² / max(σ, 1)
   with Clarabel (slack costs 1e5 and 1e4).

## Stage 2: place jobs on blocks and 6-digit industries (`R/stage2.R`)

1. County controls at 6 digits are summed to county × ownership group × sector `C` and spread over 2020 blocks in
   proportion to that year's LODES jobs. Where LODES has none, the shares fall back to LODES for all years, then all
   ownership groups, then all sectors.
2. Private jobs in each county × sector are split into 6-digit industries on each ZCTA. The seed is a blend of the
   ZCTA's ZBP mix (establishments by size class × U.S. mean size, suppressed size classes spread by the U.S. pattern)
   and the county mix, weight δ = 0.02 on the county mix (0.10 in variant `d10`). IPF then matches the block totals
   and the county 6-digit controls. Jobs outside ZBP scope use the county mix.
3. Government jobs use the county mix within each ownership group × sector.
4. Output: county × ZCTA × tract pieces by ownership and 6-digit NAICS. `avg3` uses LODES averaged over three years.

## Stage 3: occupations (`R/stage3.R`)

1. National OEWS industry patterns, with suppressed detailed occupations filled from the parent industry's pattern;
   ACS PUMS patterns for NAICS 111, 112 and 814.
2. A rake to the New York OEWS research estimates (state × industry).
3. For each OEWS area, IPF of the (ownership, industry) × occupation matrix to the area's published occupation totals
   scaled to the QCEW total (suppressed occupations pooled by major group).
4. The patterns are applied to the stage 2 pieces.

## Publish (`R/publish.R`)

Tables by ZCTA, tract and county × ZCTA at total, sector and NAICS 3–6 digit levels (occupation: total, major,
detailed). `est` is rounded and `est_unrounded` is not. `phi` is the share of jobs that came from suppressed cells
and `psi` the share placed by fallback. `lo`/`hi` are the range across the base run and the variants `qwifirst`, `d10`,
`avg3` and `quad`; `h` = (hi − lo) / (2 est). The harmonized series merges codes into components wherever NAICS
2017/2022 or the OEWS hybrid/2018 SOC codes split or join, so 2019–2023 can be compared.

## Checks (`R/validate.R`, output `output/validation`)

| Check | What it compares |
|---|---|
| V1 | Hide published QCEW county cells (50 per size bin in 10 batches, rectangles of two counties × two industries), refill them, compare to the truth |
| V2 | Private ZCTA totals against ZBP employment |
| V3 | County controls against LODES by ownership group × sector (ratio κ, flagged outside 0.67–1.5) |
| V4 | The 2019–2021 average of tract sector and occupation estimates against CTPP 2017–2021, with a noise floor from CTPP's margins of error |
| V5 | Stage 3 state occupation totals against the OEWS New York estimates |
| V6 | County × ZCTA pieces whose year-to-year change differs from their county's by more than 50 points |
