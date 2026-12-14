# FREEZE.md — Pre-Registration Protocol (Committed BEFORE Unblinding Target Pixel)

**Date (UTC):** 2026-12-13
**Target Claim:** Bobby Ulich & Fredrik Bodin (Changing Times, Dec 13, 2026: `https://changingtimes.substack.com/p/mystery-point-of-light-found-in-weather`) claim a single-pixel "point of light" in NASA Suomi-NPP VIIRS DNB at **2014-03-07 18:55:37 UTC**, **`5.3686°N, 94.1292°E`**, is likely MH370 (9M-MRO, Boeing 777-200ER) in flight, constraining the 7th-Arc impact to **`~37.1°S–37.8°S`** (specifically `~37.4°S` on a `186°` constant true track).

**Blinding Rule:** At the time of this commit, ZERO pixel values, radiances, SNR values, or thermal M-band values have been read or printed from the target `2014-03-07 18:54 UTC` granule (`VNP02DNB.A2014066.1854` / `VNP02MOD.A2014066.1854`).

---

## Pre-Registered 3-Model Forensic Architecture

### Model A — VIIRS DNB Radiometry, Optical Power Physics, PSF, Parallax & Thermal Check
- **Inputs:** Raw NASA LAADS Collection 2 `VNP02DNB.A2014066.1854`, `VNP03DNB.A2014066.1854`, `VNP02MOD.A2014066.1854`, `VNP03MOD.A2014066.1854`.
- **Measurements:**
  1. Exact candidate pixel `(row, col)`, band-integrated radiance `R_peak` (`nW cm^-2 sr^-1`), annulus background `μ_bg`, robust noise `σ_bg = 1.4826 × MAD`, pixel `SNR = (R_peak - μ_bg) / σ_bg`, and `3×3` aperture excess radiance `ΣΔR`.
  2. Quality flag `QF_DNB` (bitmask check for radiation/stray light/bad detector).
  3. Optical PSF wing fraction `f_wing = (ΣΔR_3x3 - ΔR_peak) / ΣΔR_3x3` to distinguish **single-pixel cosmic ray / particle hits** (`f_wing ≈ 0`) from optical point sources convolved with the VIIRS DNB PSF.
  4. Exact `38,000 ft` (`11.58 km`) viewing-ray parallax shift `(Δlat, Δlon)` computed from `(sensor_zenith, sensor_azimuth)`.
  5. Exact physical optical radiant intensity `I_src` (`W sr^-1`) and upward-hemisphere `0.5–0.9 µm` optical power `P_opt,2π = 2π I_src` (`W`):
     $$I_{\text{src}} = \frac{\Sigma\Delta R \cdot A_{\text{ground}} \cos\theta_v}{\tau_{\text{atm}}(\theta_v)}, \quad \tau_{\text{atm}}(\theta_v) = \exp(-0.15 / \cos\theta_v)$$
     - **Physical Power Reference Regimes (`0.5–0.9 µm` upward optical power `P_opt,2π`):**
       - **Boeing 777-200ER (logo + nav + cabin lights):** `25 – 350 W` (`0.025 – 0.35 kW`).
       - **Small/Medium Fishing Vessel (`1–15 kW` deck lights):** `0.35 – 5 kW`.
       - **Squid-Jigging Fishing Vessel (`30–300 kW` halogen/metal-halide):** `10 – 100 kW`.
  6. **6 Thermal M-bands (`M11–M16`):** Check clear-sky ocean brightness temperature (`T_B(M15) > 285 K` = clear sky; `< 270 K` = cloud-obscured, which would rule out a surface fishing boat if opaque cloud is below 38,000 ft!) and SWIR/MWIR hot-source check (`M12–M15`).

### Model B — Look-Elsewhere / Comparison-Night Base-Rate Null (`17` Comparison Nights)
- **Inputs:** 17 nighttime `VNP02DNB` + `VNP03DNB` passes covering `(5.3686°N, 94.1292°E)` from `2014-02-24` through `2014-03-13` (excluding `2014-03-07`).
- **Measurements:**
  1. **Exact-spot recurrence check** at `(5.3686°N, 94.1292°E)` across all 17 comparison nights (tests fixed rig / anchored boat / bad pixel).
  2. **Corridor base-rate density `λ`** (`sources / km² / night`) of isolated open-ocean (`> 20 km` offshore) point sources with `SNR >= SNR_cand` (and in the candidate's radiance decade) inside the `18:22:12Z → 18:55:37Z` reachable ocean annulus (`180–320 NM` from `6.650°N, 96.342°E`).
  3. **Exact Look-Elsewhere False-Alarm Probability:**
     $$P_{\text{LEE}} = 1 - \exp(-\lambda \cdot A_{\text{corridor}})$$
     evaluated for BOTH (a) a narrow `±10 NM` corridor around a constant-track route (`A_narrow`) and (b) the full Arc-2-compatible reachable corridor (`A_broad`).

### Model C — Exact 7-Arc BTO+BFO + 4D NCEP R2 Wind + Boeing 777 Fuel Forward Projection
- **Inputs:** Official Inmarsat-3F1 ECEF ephemeris (ATSB Table 3), official 7-Arc BTO/BFO log (Ashton et al. 2015; Davey et al. 2016), NCEP Reanalysis-2 4D winds/temperature (`ncep_r2_20140307_08.npz`), IGRF-14 (`igrf14coeffs.txt`).
- **Tests:**
  1. Leg `18:22:12Z (6.650°N, 96.342°E) → 18:55:37Z` (tested at BOTH raw `5.3686°N, 94.1292°E` and `38,000 ft` parallax-corrected position): required ground speed, true track, and implied Mach (`0.74–0.86` feasible for B777-200ER).
  2. Forward projection from `18:55:37Z` to Arcs 2–7 under Constant True Track (`TT`), Constant Magnetic Heading (`MH`), and Constant True Heading (`TH`), fitting Arcs 2–7 BTO (`σ = 29 µs`) and Arcs 2–6 BFO (`σ = 4.3 Hz`).
  3. Compute `χ²_red`, Boeing 777-200ER fuel consumption (`≤ 41,500 kg` remaining at `18:22Z`), and exact 7th-Arc impact `(lat_7, lon_7)`, checking whether it falls inside or outside the already-searched ATSB/Ocean Infinity sonar corridor (`~25°S–39.3°S`, `±22–40 NM`).

---

## Pre-Registered Decision Matrix (Verdict Criteria)
- **PLAUSIBLE AIRCRAFT (SURVIVES AUDIT):**
  - Model A: `SNR >= 8`, `QF_DNB == 0`, `P_opt,2π ∈ [15, 500] W` (within B777 light budget), NOT a single-pixel cosmic ray (`f_wing > 0.05` or consistent with sub-pixel optical PSF), AND clear sky or above-cloud consistent.
  - Model B: Dark on `>= 16/17` comparison nights AND `P_LEE(narrow) < 0.05`.
  - Model C: `18:22 → 18:55` Mach ∈ `[0.74, 0.86]`, 7-Arc `χ²_red <= 2.5`, fuel feasible (`<= 43,000 kg`).
- **FISHING BOAT / SURFACE VESSEL:** `P_opt,2π > 1,000 W` (`> 1 kW`) OR clear-sky high corridor boat base-rate (`P_LEE >= 0.20`) with boat-like optical power.
- **COSMIC RAY / DETECTOR ARTIFACT:** `QF_DNB != 0` OR sharp single-pixel impulse (`f_wing < 0.02`, zero optical wings) with radiance inconsistent with optical sources, OR persistent hot pixel on comparison nights.
- **TRAJECTORY-INCONSISTENT / CHANCE COINCIDENCE:** Fails Model C (`χ²_red > 4.0` or impossible Mach/fuel) OR `P_LEE >= 0.10` despite aircraft-like radiance.

## Synthetic Calibration Gate (MUST PASS BEFORE UNBLINDING)
- Run `4,800` synthetic injections (`1,200` B777 airliner, `1,200` fishing boat, `1,200` cosmic ray, `1,200` noise-only) + `1,000` look-elsewhere random corridor draws.
- Gate requirement: `AUC >= 0.95` separating B777 vs Fishing Boat and B777 vs Noise, and `>= 90%` recall on injected B777 signals at `SNR >= 10`.
