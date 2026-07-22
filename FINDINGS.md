# CMTS (DMC-2) Chlorophyll — Summary of Findings

Methods, data sources and full caveats: **[METHODS.md](METHODS.md)**.

## The question

The CTD-fluorescence record at CMTS shows a large interannual decline in top-50 m
chlorophyll. Is it real, or an artifact of the instrumentation changing?

## Headline

**Two separable things are true, and conflating them was the original problem.**

1. **Most of the apparent decline is an instrument artifact.** Fluorescence
   sensitivity differs ~5-fold between the CTDs used across the record. The raw
   record's −67% is dominated by the 2012/13 instrument changeover.
2. **A real decline did occur, from 2009 to 2012.** It is visible in extracted
   bottle chlorophyll — which never touches the fluorometer — and survives
   seasonal control.

The artifact inflated a genuine early-record decline into an apparent
whole-record collapse.

---

## Finding 1 — The instrument artifact

Correction factor = geometric mean of (extracted bottle chl / CTD fluorescence);
apply as `fluorescence × correction`.

| Instrument | Years | n | correction | reads |
|---|---|---|---|---|
| `Runge_ctd` | 2007–2012 | 148 | **0.267** | ~3.7× too high |
| `IraC_rosette` | 2013–2023, 2025 | 73 | **1.342** | slightly low |
| `Bowditch_rosette` | 2024 | 15 | **1.211** | slightly low |

`lm(log10(ratio) ~ year + instrument)`: instrument **p = 1.35e-11**, R² = 0.53.
IraC and Bowditch are statistically indistinguishable (p = 0.88); Runge differs
from both by ~1.07 log10 units (p = 2.5e-08).

**The decisive detail:** once instrument is in the model, the year coefficient
**flips sign** (+0.032/yr year-only → −0.030/yr adjusted). What looked like
gradual sensor drift was the Runge→IraC changeover.

### It is independently validated

Re-deriving the correction from Sea-Bird **bottle-fire records** (upcast, the
water the bottle actually sampled) rather than the downcast profile agrees to
**1.3%** for IraC on the same 46 samples. Across 52 paired samples the median
fire/downcast fluorescence ratio is **1.02**. The method is verified on the
instruments where both data types exist, which supports the Runge factor by
extension (Runge predates the bottle-fire files).

Depth-matching is not a meaningful error source either: a ±1 m window versus the
single nearest bin changes the correction by ≤3.5%.

---

## Finding 2 — A real decline, 2009 → 2012

Bottle GF/F chl (0–50 m), geometric mean **within season**, so the fall-weighted
2009 sampling cannot drive it:

| Season | 2009 | 2010 | 2011 | 2012 | 2013 |
|---|---|---|---|---|---|
| **Fall/winter** | **3.18** (n=48) | 0.68 (n=94) | 0.53 (n=77) | 0.45 (n=12) | – |
| Spring | – | 0.95 (n=36) | 0.61 (n=40) | – | – |
| Summer | – | 1.15 (n=54) | 0.74 (n=34) | – | 1.93 (n=22) |

Fall/winter falls **~7-fold from 2009 to 2012**, with large samples on both sides
of the biggest step (n=48 → n=94). Spring and summer both decline 2010→2011.

This is **extracted chlorophyll measured by EPA 445.0** — the fluorometer plays
no part. It is the strongest single piece of evidence in the analysis for a real
change in the water.

### Why the other methods under-report it

- **Satellite** sees roughly the first optical depth (surface). The bottle
  decline is in the full 0–50 m integral including the subsurface maximum, so a
  surface-weighted product would not be expected to track it.
- **The window contrast** (2009–2013 vs 2020–2025) compares *window means* and
  averages away structure inside the early window. It reports bottle chl at
  **+10%**, which is true of the means and misleading about the trajectory.
  Interannual structure within a window has to be read year by year.

---

## What is *not* supported

**A decline beginning in 2007–2008.** Annual geometric means of corrected 0–50 m
chl:

| 2007 | 2008 | 2009 | 2010 | 2011 | 2012 |
|---|---|---|---|---|---|
| 0.64 (n=**1**) | **3.67** (n=9) | 3.10 | 0.93 | 0.95 | 0.72 |

2007 is a **single cast** and is the lowest value in the whole record, so the
series does not start high. 2008 is the high point, but its raw value (13.76) is
3–5× every adjacent Runge year *within the same instrument*, and there is no
bottle data before September 2009 to anchor it. Satellite is flat across that
window (1.26, 1.18, 1.21, 1.37, 1.24, 1.40) with no 2008 feature.

**Treat 2007–2008 as unverified.** The defensible decline starts in 2009, where
the bottles begin.

---

## Regional context

The 2009–2012 decline coincides with well-documented shifts in the Gulf of Maine
over roughly the same period — changes in the balance of Labrador Slope Water
versus Warm Slope Water entering the Gulf, associated warming culminating in the
2012 Northwest Atlantic marine heatwave, and related changes in deep nutrient
supply and stratification.

A decline in chlorophyll driven by reduced nutrient supply is **consistent with**
that picture, and it is a reasonable hypothesis for why a real change would appear
in the integrated water-column signal. It is **not demonstrated here**: this
analysis establishes that the decline is real in the extracted chlorophyll, not
what caused it. Attribution would need the physical and nutrient records
alongside, and the specific regional literature attached.

---

## Caveat on the satellite methodology

The satellite comparison is **defensible but not best practice**, and should be
described as such rather than leaned on:

- Values are extracted as a **box around the CMTS coordinates and averaged**,
  rather than using a validated station-matchup protocol.
- The record has **many gaps** (cloud, sun glint, winter), and a **GAM is used to
  fill/smooth across them** — so the fitted line in gap-heavy seasons is
  interpolation, not observation.
- It is **surface-weighted** (first optical depth), so it is not measuring the
  same quantity as an integrated 0–50 m chlorophyll.
- The **product provenance is not documented** in the project scripts. The record
  is stable 1998–2021 with no obvious sensor step, but the 2022–2023 rise
  (1.74, 2.05 against a ~1.2 baseline) has not been checked for a processing or
  sensor change.

It is best used as a **coarse independent check on direction**, which is how it
functions here — it rules out a whole-record collapse, and its silence on the
2009–2012 decline is expected given it cannot see the subsurface.

---

## Recommended follow-up: data archeology

**The fluorescence has already been calibrated once**, and the parameters are
recoverable. Sea-Bird `.xmlcon` configuration files carry a
`FluoroWetlabECO_AFL_FL_Sensor` block, and processing applies
`chl = ScaleFactor × (V − Vblank)`. What the available files contain:

| Era | Serial number | ScaleFactor | Vblank |
|---|---|---|---|
| IraC, 2018–2025 | `FLNTURT-2340` | **10.000** | 0.074–0.077 |
| Bowditch, 2024 | `FLNTURT-2834` | **12.000** | 0.070 |

Two observations:

1. A ScaleFactor of exactly `1.0e+001`, unchanged for eight years, looks like a
   **default placeholder rather than a factory calibration sheet** — real WET Labs
   ECO-AFL scale factors are instrument-specific. This would explain why IraC
   needs a ~1.34 correction instead of ~1.0.
2. The IraC/Bowditch ScaleFactor ratio (12/10 = 1.2) predicts Bowditch should need
   a ~17% smaller correction than IraC. Observed: 1.342 vs 1.211, ~11%. Same
   direction and magnitude — a small independent check that the correction is
   tracking something physical.

**Priority actions:**

1. **Recover the Runge-era raw files** (`.hex` + `.xmlcon`) from the archive hard
   drives and read the fluorometer **serial number and ScaleFactor**. If Runge's
   configuration differs from IraC's by ~3.7×, the artifact is explained
   end-to-end from configuration files alone — independent of the bottles, and
   covering the years where no bottle-fire data exists.
2. **Obtain the WET Labs calibration sheets** for `FLNTURT-2340` and
   `FLNTURT-2834` and check whether 10.000 and 12.000 are the real values.
3. **Reprocess from raw** with correct coefficients, then re-run this pipeline.
   If the corrections collapse toward 1.0, the record is repaired at source and
   the empirical correction becomes a cross-check rather than a dependency.

---

## How to use the corrected data

**Do:**

- Use `output/CTD_corrected_full.xlsx` (all source columns, units in headers,
  metadata and notes sheets) or join `CTD_fluor_correction_by_cast.csv` to the
  CTD data by `Date` and multiply `Fluorescence_mg_m3` by `corr_best`.
- Use **`corr_best`** by default. It takes the instrument-year factor where that
  year has ≥10 bottle matchups, otherwise the instrument factor.
- Make interannual statements from the **seasonal analyses**, which evaluate at a
  fixed mid-season day. Sampling day-of-year has drifted toward summer, so raw
  annual means confound that drift with real change.
- Quote the corrected series in **µg/L** — the correction puts fluorescence on the
  extracted-chlorophyll scale.

**Do not:**

- **Never compare raw `Fluorescence_mg_m3` across instruments.** This is the
  single most important rule; it is what produced the spurious −67%.
- Do not use 2007–2008 for trend statements (no bottle anchor, anomalous values).
- Do not treat **2014–2020** as well-constrained. There are no bottles, so a
  constant instrument factor applies: *relative* shape within that stretch is
  preserved, but its level carries the instrument's own year-to-year uncertainty
  (IraC factors range 1.13–1.83).
- Do not read the per-cast correction (`corr_cast`) as reliable — it is computed
  and stored, but inherits the scatter of the underlying relationship
  (R² ≈ 0.31) and ranges 0.05–4.6. It is not used by default for that reason.
- Do not read percentage changes for **phaeopigment** trends; it is modelled on a
  linear scale and its fitted line can cross zero. Use the absolute change.
