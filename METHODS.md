# CMTS (DMC-2) Chlorophyll — Methods, Data Sources and Findings

**Station:** CMTS / DMC-2, Gulf of Maine. The two labels are the same station and
are pooled throughout.

**Question:** the CTD-fluorescence record at CMTS shows a large interannual
decline in top-50 m chlorophyll. Is it a real change in chlorophyll, or an
artifact of the instrumentation and sampling changing over the record?

**Answer, in one line:** most of the apparent whole-record decline is an
**instrument artifact** (fluorescence sensitivity differs ~5-fold between the
CTDs used), **but a real decline did occur from 2009 to 2012** — it is present in
extracted bottle chlorophyll, within season, and does not involve the fluorometer.

See **[FINDINGS.md](FINDINGS.md)** for the summary; this file documents how.

---

## 1. Data sources

| Source | File | Span | Notes |
|---|---|---|---|
| CTD profiles | `CMTS CTD/CTD_DMC_2_combined.csv` | 2007–2025, 148 casts, 15,535 usable rows | **Downcast only** (depth strictly increasing). Compiled from Sea-Bird `.cnv` by `context/CMTS_ctd_cnv_compile.R`. |
| Water-bottle chl | `Water Sample Chlorophyll/Uber Chl A 2026 combined.xlsx` | 2009–2013 and 2020–2025, 307 GF/F obs, 71 casts | Extracted chl + phaeopigment + size fractions. |
| Satellite chl | `Projects/awards/2026_MBON/2024_timeseries_analysis/satellite Chlorophyll/cmts_raw_1999_2025.csv` (moved from `MBON/` 2026-12-01) | 1998–2024, 4,306 valid days | Surface chlorophyll at the station. |
| Bottle-fire records | `CMTS CTD/bottle_fires_detailed.csv` | 2018–2025 (rosettes only) | Produced by `extract_bottle_fires.R` from Sea-Bird `.bl` files. |

### Instruments

The CTD `Instrument` column was populated manually from contextual cues. Four
instruments appear; three carry fluorescence:

| Instrument | Years | Role |
|---|---|---|
| `Runge_ctd` | 2007–2012 | not a rosette; bottles collected alongside |
| `LewIncze_ctd` | 2012 (7 casts) | **no fluorescence data at all** — excluded automatically |
| `IraC_rosette` | 2013–2023, 2025 | rosette, fires bottles |
| `Bowditch_rosette` | 2024 | rosette, fires bottles |

### Bottle chlorophyll method

Both bottle datasets use the **EPA Method 445.0 / Lorenzen acidification
fluorometric method** (equivalently Standard Methods 10200 H): Niskin sample,
filtration onto GF/F (and 5 µm / 20 µm size fractions), 90% acetone extraction,
Turner fluorometer read before and after acidification.

```
Chl a  = Fs · (r/(r−1)) · (Fo − Fa)     · (extract volume / volume filtered)
Phaeo  = Fs · (r/(r−1)) · (r·Fa − Fo)   · (extract volume / volume filtered)
```

`Fo`/`Fa` = fluorescence before/after acid; `r` = Fo/Fa of a pure chl-a standard
("Fo/Fa max"); `Fs` = calibration response factor (also written `Fd`).

**Quality flags:** 1 = good, 2 = use with caution, 3 = do not use, blank = not
assessed. The pipeline keeps 1 + blank + 2 (2 marked via a `caution` column) and
**drops 3**. Blanks must be retained — the CMTS-labelled rows contain no flag-1
values at all, so excluding blanks would delete the entire recent era.

---

## 2. Methods

### 2.1 Bottle ↔ CTD matchup (module 02)

Each GF/F bottle sample is matched to the **mean CTD fluorescence within ±1 m**
of the bottle depth on the same cast (±1 day), falling back to the nearest bin
within 3 m if the window is empty. A window rather than a single bin because a
Niskin integrates ~1 m of water and the recorded depth has real uncertainty.

Only GF/F (total) bottles enter the matchup; size fractions never do.

**Sensitivity:** window vs single-nearest-bin changes the correction by ≤3.5%
(correlation of the two fluorescence estimates 0.995–0.998). Depth matching is
therefore not a meaningful error source.

### 2.2 The correction (module 09)

For each matched pair *i*:

```
ratio_i = chl_bottle_i / fluor_ctd_i
```

The correction for a group is the **geometric mean** of those ratios (geometric
because the correction is multiplicative and the ratios are ~log-normal), applied
as `fluorescence × correction`, putting fluorescence on the extracted-chl (µg/L)
scale. Grouping levels, most local first:

| Level | Definition |
|---|---|
| `corr_instrument_year` | instrument × year, **only where n ≥ 10** matchups |
| `corr_instrument` | per instrument, computed from well-sampled years only |
| `corr_trend` | `lm(log10(ratio) ~ year + instrument)`, defined for every cast |
| `corr_best` | first available of the above; `corr_source` records which |

A per-cast factor is computed but **not used by default**: within-instrument
spread is tight while per-cast factors inherit the scatter of the underlying
relationship (R² ≈ 0.31), and they produced factors ranging 0.05–4.6.

**Thin instrument-years are excluded** (n < 10): IraC 2013 (n=6 → 3.14) and
Runge 2012 (n=6 → 0.32), against 1.13–1.83 for every other IraC year. Their
unfiltered values are retained as `corr_instrument_year_raw` for inspection.

### 2.3 Validation against bottle-fire data (module 10)

The CTD file is the **downcast**; Niskins fire on the **upcast**, minutes later
(up to ~15 if there was a second cast). Sea-Bird `.bl` files record CTD data in
the seconds bracketing each firing — the water the bottle actually sampled.
Fires within 1.5 m of each other are clustered and their fluorescence averaged;
each chl sample matches the nearest fire depth within 3 m.

Fires shallower than **1 m are dropped** as air–water interface artifacts. The
evidence is internal: on 2023-07-12 bottle position 3 fired at 0.22 m reading
8.96 and at 0.78 m reading 1.00 — same Niskin, seconds apart.

### 2.4 Interannual analysis (modules 08, 11)

**Sampling day-of-year has drifted toward summer in recent years.** Raw annual
means would confound that drift with a real trend, so they are not used.

- **Seasonal GAMs (module 08)**, after `context/CMTS_chl_v3.R`: within each
  season (spring DOY 74–147, summer 148–247, else fall/winter) fit
  `value ~ s(doy) + s(year)` and evaluate at a fixed mid-season day. Fitting is
  adaptive — sparse seasons fall back to `s(year)` or a linear year term.
- **Window contrast (module 11)**: restricted to the two windows where bottle
  data exists (2009–2013, 2020–2025), with each series expressed as a log10
  anomaly from its own day-of-year climatology before contrasting.

Chlorophyll and fluorescence are modelled on log10; **phaeopigment on a linear
scale** because it can be ≤ 0.

---

## 3. Findings

### 3.1 The bias is instrument-specific, not gradual drift

| Instrument | n | correction | interpretation |
|---|---|---|---|
| `Runge_ctd` | 148 | **0.267** | over-reads fluorescence ~3.7× |
| `IraC_rosette` | 73 | **1.342** | reads slightly low |
| `Bowditch_rosette` | 15 | **1.211** | reads slightly low |

`lm(log10(ratio) ~ year + instrument)`: instrument p = **1.35e-11**, model
R² = 0.53. IraC vs Bowditch are indistinguishable (p = 0.88); Runge differs from
both by ~1.07 log10 units (p = 2.5e-08).

Decisively: **once instrument is in the model the year coefficient flips sign**
(+0.032/yr year-only → −0.030/yr adjusted). The apparent "drift over time" was
the 2012/13 Runge→IraC changeover masquerading as a trend. A year-only drift
test is therefore confounded and was removed from the pipeline.

### 3.2 The correction is validated by an independent measurement path

On the **same 46 samples**, the correction derived from upcast bottle-fire data
agrees with the downcast-derived correction to **1.3%** for IraC. Across 52
paired samples the median fire/downcast fluorescence ratio is **1.02**.

This matters because the Runge era has no bottle-fire data: the *method* is
validated where both exist, which supports the Runge factor by extension.

### 3.3 Methods disagree on the trend

Over the bottle windows, deseasonalised (module 11):

| Series | early → recent |
|---|---|
| CTD 0–50 m (**raw**) | **−67%** |
| CTD 0–50 m (**corrected**) | −14% |
| Bottle chl 0–50 m | **+10%** |
| Bottle chl surface | +0.1% |
| Bottle chl max | −10% |
| Satellite surface | **+11%** |

The only series showing a large decline *across the whole record* is raw
fluorescence.

**However, these are window MEANS and they hide structure inside the early
window.** Resolved year by year and within season, bottle chl declines sharply
2009 → 2012 (fall/winter: 3.18, 0.68, 0.53, 0.45 µg/L with n = 48, 94, 77, 12;
spring and summer both decline 2010 → 2011). That is a real change in extracted
chlorophyll, independent of the fluorometer. An earlier draft of this document
described the bottles as "flat" on the strength of the window means alone; that
was wrong, and window contrasts should not be used to characterise trajectory
within a window.

### 3.4 The residual decline is unanchored early years

The seasonal fits still show a corrected decline (−42% to −79% depending on
scheme), while the window contrast gives −14%. The difference is **2007–2008**:
seasonal fits start there, the window contrast starts in 2009 where bottles
exist. Annual geometric means of corrected 0–50 m chl:

| 2007 | 2008 | 2009 | 2010 | 2011 | 2012 |
|---|---|---|---|---|---|
| 0.64 (n=**1**) | **3.67** (n=9) | 1.18 | 1.38 | 0.70 | 0.72 |

2007 is a **single cast** and is the lowest value in the record — so "decline
from the earliest observations" is not supported. 2008 is the high point, and its
raw value (13.76) is 3–5× every adjacent Runge year *within the same instrument*,
with no bottle data to anchor it. Satellite over the same window is flat
(1.26, 1.18, 1.21, 1.37, 1.24, 1.40) and shows no 2008 spike.

**The window contrast (−14%) is the defensible number; the seasonal-fit decline
rests substantially on 2007–2008.**

### 3.5 Secondary results

- **Phaeopigment**: fraction 0.23–0.43, no clear interannual pattern. Adding
  phaeo does **not** improve prediction of CTD fluorescence (adj R² 0.33 → 0.27).
- **Size structure**: the >20 µm fraction **rises from ~day 200 to year end** —
  the community shifts toward larger cells in late season. The 5 µm filter was
  not run after 2012, so recent size structure is >20 µm only.

---

## 4. Caveats

1. **2007–2008 CTD data is unanchored and anomalous** (§3.4). Treat any trend
   starting there as unsupported until those casts are checked at source.
2. **The correction is partly circular within bottle years.** In 2009–2013 and
   2020–2025 the corrected CTD is pulled toward the bottles by construction. In
   2014–2020 (no bottles) a constant instrument factor applies, so *relative*
   shape is preserved but the level carries the instrument's own year-to-year
   uncertainty (IraC factors range 1.13–1.83).
3. **The bottle↔fluorescence relationship is noisy** (R² ≈ 0.31, log-log slope
   0.44 — not proportional). The correction fixes group *level*, not within-cast
   curvature.
4. **Sampling day-of-year drifts toward summer**; handled by the seasonal GAMs
   and the deseasonalised window contrast, but it invalidates raw annual means.
5. **Satellite product provenance is not documented** in the context scripts. The
   record is stable 1998–2021 with no obvious sensor step, but the 2022–2023 rise
   (1.74, 2.05 vs a ~1.2 baseline) has not been checked for a processing change.
6. **14 bottle casts have no same-day CTD cast** and are labelled
   `instrument = unknown`.
7. **Size fractions are thin and intermittent** — 46 samples after QC, as few as
   1–2 per year, so annual size-fraction values are indicative only.
8. `CTD_DMC_2_combined.csv` contains three trailing **unnamed columns** and a
   stray `ttth` keystroke at row 16964 (2025-11-24, 81 m). Dropped on export;
   worth cleaning at source.

---

## 5. Outputs

Figures and tables are written to `output/`. Key items:

| File | Content |
|---|---|
| `CTD_corrected_full.xlsx` | **Archival export** — every source column plus corrections, units in headers, metadata + notes sheets |
| `CTD_fluor_correction_by_cast.csv` | Per-cast correction factors (join to the CTD sheet by Date, multiply fluorescence) |
| `CTD_corrected_fluorescence.csv` | Per-observation corrected fluorescence (analysis columns only) |
| `A2_*` | Calibration by instrument, by year, depth-window sensitivity, scatter/residual figures |
| `CORR_*` | Correction ratio distributions by instrument and instrument-year; factor through time |
| `FIRE_vs_downcast_*` | Bottle-fire validation, incl. the paired-sample comparison |
| `SEASON_*` | Seasonal interannual trends per series (raw and each correction scheme) |
| `WINDOW_contrast_by_series.*` | Early vs recent bottle-window contrast |
| `C2_*` | Size fractions with nesting QC |

## 6. Running it

Open `CMTS_chl_validation.Rproj` in RStudio and `source("run_all.R")`. For a
single shareable HTML, knit `report.Rmd`. Module numbering has gaps (04 and 07
were retired in the audit); `run_all.R` lists the current set and its order.
Parameters are centralised in `R/00_config.R`.
