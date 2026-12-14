# RESULTS.md — Blind 3-Model Forensic Audit of Ulich & Bodin (2026) MH370 VIIRS DNB Claim

**Generated (UTC):** 2026-12-13T23:38:00Z
**Target Claim:** Bobby Ulich & Fredrik Bodin (Nov 24, 2026, Zenodo `doi:10.5281/zenodo.24509766`; *Changing Times*, Dec 13, 2026) — Suomi-NPP VIIRS DNB single-pixel "point of light" at `2014-03-07 18:55:37 UTC`, `5.3686°N, 94.1292°E`, proposed as MH370 on a `186°` constant true track impacting near `37.4°S` (`37.1°S–37.8°S`).

---

## Executive Verdict

> **VERDICT: `PHYSICALLY PLAUSIBLE AIRCRAFT (SURVIVES MODELS A & C), BUT STATISTICALLY NON-UNIQUE UNDER LOOK-ELSEWHERE NULL (MODEL B)`**
> - **Model A (Radiometry, Optical Power, PSF, Parallax, Thermal M-bands): PASSES.** Real `11.47σ` (`QF_DNB = 0`) optical point source with a `+4.6σ` along-track PSF wing (rules out a pure single-pixel cosmic-ray impulse), exact `0.5–0.9 µm` upward-hemisphere optical power **`26.8 W` (`0.027 kW`)** at `38,000 ft` (`31.2 W` at sea surface) — dead-center inside the Boeing 777-200ER tail-logo/nav/cabin light budget (`25–350 W`) and `300×–3,000×` fainter than a squid-jigging fishing boat (`10–100 kW`). Sky is 100% clear warm ocean (`M15 = 297.56 K`).
> - **Model C (7-Arc BTO+BFO + 4D NCEP R2 Wind + B777 Fuel): PASSES.** From the `38,000 ft` parallax-corrected position **`(5.35715°N, 94.20832°E)`** (`8.86 km` ESE of raw pixel), Constant True Track (`TT`) uniquely fits ALL 6 BTOs and ALL 5 BFOs (`Arcs 2–7`) with **`TT = 185.84°`, `M0.828`, `χ²_red = 1.11` (`8 DOF`)**, fuel burn `36,496 kg` (`< 41,500 kg` remaining at `18:22Z`), and 7th-Arc impact **`37.36°S, 89.53°E`** (reproducing Ulich & Bodin's `186°` / `37.4°S` independently). Constant Magnetic Heading (`χ²_red = 12.74`, exact IGRF-14) and Constant True Heading (`χ²_red = 6.16`) fail.
> - **Model B (14 Moonless Comparison Nights Base-Rate Null): SIGNIFICANT LOOK-ELSEWHERE CAUTION.** Exact-spot recurrence at `(5.3686°N, 94.1292°E)` is **`0 / 14` moonless nights** (ruling out any fixed rig/anchored vessel/bad pixel). However, the NW Sumatra deep-ocean corridor hosts **`11.1` isolated `SNR ≥ 11.47σ` sources per `201,000 km²` per moonless night** (`6.6` with optical PSF wings), giving an exact Poisson look-elsewhere false-alarm probability of **`P_LEE = 12.6%` (`±10 NM` narrow corridor) to `48.9%` (`±30 NM` medium corridor)** for optical-PSF sources (`20.4%–68.0%` unfiltered moonless; `17.5%–61.8%` power-matched `9–80 W`). Thus this pixel cannot be declared a confirmed MH370 detection without (1) independent ADS-B/ATC exclusion of all traffic in the corridor and (2) reconciling the **`37.36°S, 89.53°E`** 7th-Arc impact with the 2014–2016 ATSB Phase-1 underwater sonar search (`25°S–39.3°S`, `±22–30 NM`).

---

## Step 0: Synthetic Calibration Gate (`5,800` Trials — Pre-Unblinding)

| Metric | Value | Gate |
| :--- | :---: | :---: |
| Total synthetic trials (`4,800` DNB + `1,000` LEE MC) | `5,800` | `>= 4,500` |
| ROC AUC (`B777_airliner` vs `noise_only`) | `1.0000` | `>= 0.95` |
| ROC AUC (`fishing_boat` vs `B777_airliner`) | `1.0000` | `>= 0.95` |
| ROC AUC (`B777_airliner` vs `cosmic_ray_hit` via `f_wing_raw`) | `1.0000` | — |
| B777 recall at `SNR >= 10` | `1.0000` | `>= 0.90` |
| Fishing boat recall | `1.0000` | — |
| False-positive rate: noise classified as aircraft | `0.0000` | `== 0.0` |
| False-positive rate: fishing boat classified as aircraft | `0.0000` | — |
| False-positive rate: cosmic ray classified as aircraft | `0.0300` | `< 0.05` |
| LEE Monte Carlo empirical vs theoretical `P_LEE` error | `0.0113` | — |

---

## Model A: VIIRS DNB Radiometry, Optical Power, PSF, Parallax & 6 Thermal M-Bands

### DNB Candidate Pixel (`VNP02DNB.A2014066.1854` + `VNP03DNB.A2014066.1854`)
| Parameter | Measured Value |
| :--- | :--- |
| Granule & Pixel `(row, col)` | `VNP02DNB.A2014066.1854`, `(873, 1310)` |
| Raw Ellipsoid Pixel Coordinates | **`5.36855°N, 94.12915°E`** (`0.008 km` from claimed `5.3686°N, 94.1292°E`) |
| Exact Scan UTC | **`2014-03-07T18:55:37.06Z`** |
| Peak DNB Radiance (`R_peak`) | **`0.989 nW cm^-2 sr^-1`** |
| Local Annulus Background (`μ_bg ± σ_bg`) | **`0.252 ± 0.064 nW cm^-2 sr^-1`** |
| Pixel Excess Radiance / SNR | **`0.738 nW cm^-2 sr^-1`** / **`11.47σ`** |
| Quality Flag (`QF_DNB`) | **`0`** (clean) |
| `3×3` Aperture Excess Radiance (`ΣΔR`) | **`0.920 nW cm^-2 sr^-1`** |
| PSF Wing Fraction (`f_wing_raw` / `f_wing_pos`) | **`0.198`** / **`0.351`** |
| 4-Connected Neighbor SNRs (N, S, W, E) | **`[-0.03, +4.60, -0.88, -1.57]σ`** (clear `+4.6σ` along-track wing at `row 874, col 1310`) |
| Viewing Geometry (`VZA`, `VAZ`, `SolZ`, `LunZ`) | `VZA = 37.40°`, `VAZ = 98.23°`, `SolZ = 164.77°`, `LunZ = 113.62°` (moonless) |
| Local Ground Pixel Size & Area | `758.6 m × 740.9 m = 562,003 m²` (`A_perp = 4.465 × 10^9 cm²`) |
| Radiant Intensity `I_src` (`38,000 ft`, `τ = 0.963`) | **`4.27 W sr^-1`** |
| **Upward Optical Power `P_opt,2π` (`38,000 ft`)** | **`26.8 W` (`0.0268 kW`)** |
| **Upward Optical Power `P_opt,2π` (sea surface, `τ = 0.828`)** | **`31.2 W` (`0.0312 kW`)** |
| **`38,000 ft` Viewing-Ray Parallax Shift** | **`8.86 km` (`4.78 NM`)** ESE → **`(5.35715°N, 94.20832°E)`** |
| Model A Classification | **`AIRCRAFT_POWER_REGIME`** |

### 6 Thermal M-Bands (`VNP02MOD.A2014066.1854`)
| Band | Wavelength | Brightness Temp `T_B` (K) | Local BG `T_B` (K) | Local `z`-score | Interpretation |
| :---: | :---: | :---: | :---: | :---: | :--- |
| `M11` | `2.25 µm` | Fill (`night SWIR`) | — | `0.00` | No SWIR hot flare |
| `M12` | `3.70 µm` | `299.31 K` | `299.28 K` | `+0.29` | Warm clear ocean, no fire/exhaust |
| `M13` | `4.05 µm` | `295.16 K` | `295.22 K` | `-0.34` | Normal ocean |
| `M14` | `8.55 µm` | `294.66 K` | `294.76 K` | `-0.72` | Clear tropical sky |
| `M15` | `10.76 µm` | **`297.56 K`** | `297.63 K` | `-0.88` | **100% clear sky (no cloud)** |
| `M16` | `12.01 µm` | `296.39 K` | `296.43 K` | `-0.38` | Clear tropical sky |

### In-Granule Empirical Positive Controls (`2014-03-07 18:54` Open-Ocean Census)
Across the `201,000 km²` deep-ocean corridor west/NW of Sumatra in the exact same `VNP02DNB.A2014066.1854` granule, our pipeline detected **`16` isolated `SNR ≥ 10σ` sources**, **`13` of which fall in the `15–500 W` aircraft power regime** and `0` in the `> 1 kW` squid-boat regime — including multiple sharp isolated airliner-like points at **`37.9–112.7 W`** (`f_wing = +0.15 to +0.48`, `nbr4 = 2.0–17.9σ`), empirically confirming that cruising Boeing airliners produce `~25–120 W` optical signatures in this exact granule.

---

## Model B: 14 Moonless Comparison Nights Base-Rate Null (`2014-02-24` – `2014-03-10`, excl. `03-07`)

*(Note: 3 additional comparison nights on `2014-03-11`–`03-13` had the waxing gibbous Moon above the horizon (`LunZ < 90°`), generating `3,660` moonlit cloud-edge detections; all primary null rates below use strictly the **14 moonless nights** (`LunZ > 90°`, `2,817,832 km²` deep ocean) matching March 7!)*

| Null Metric (14 Moonless Nights) | All `SNR ≥ 11.47σ` | Optical-PSF Only (`f_wing ≥ 0.12`, `nbr4 ≥ 2.2σ`) | Power-Matched (`9–80 W`, `SNR ≥ 8σ`) |
| :--- | :---: | :---: | :---: |
| Total isolated sources in `2,817,832 km²` | `156` | `92` | `132` |
| Surface density `λ` (per `10,000 km²` / night) | `0.554` | `0.326` | `0.468` |
| Exact-spot recurrence (`±3 km`, `≥ 8σ`) | **`0 / 14`** | **`0 / 14`** | **`0 / 14`** |
| **`P_LEE` (Narrow `±10 NM`, `4,110 km²`)** | **`0.2035` (`20.4%`)** | **`0.1256` (`12.6%`)** | **`0.1751` (`17.5%`)** |
| **`P_LEE` (Medium `±30 NM`, `20,570 km²`)** | **`0.6798` (`68.0%`)** | **`0.4891` (`48.9%`)** | **`0.6185` (`61.8%`)** |
| **`P_LEE` (Broad reachable, `75,000 km²`)** | **`0.9843` (`98.4%`)** | **`0.9136` (`91.4%`)** | **`0.9702` (`97.0%`)** |

---

## Model C: Exact 7-Arc BTO+BFO + 4D NCEP R2 Wind + Boeing 777 Fuel Projection

| Autopilot Mode (`FL380`, `38k ft` Parallax Fix) | Angle (°) | Mach | `BFO_bias` (Hz) | `χ²_BTO` (6) | `χ²_BFO` (5) | **`χ²_red` (8 DOF)** | Fuel since `18:22Z` (kg) | **7th-Arc Impact** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Constant True Track (`TT`) — Parallax** | **`185.84°`** | **`0.828`** | `155.3` | **`6.47`** | **`2.38`** | **`1.11`** | **`36,496 kg`** | **`37.36°S, 89.53°E`** |
| Constant True Track (`TT`) — Raw Pixel | `185.49°` | `0.824` | `155.3` | `7.92` | `2.25` | `1.27` | `36,232 kg` | `37.21°S, 89.75°E` |
| Constant Magnetic Heading (`MH`, exact IGRF-14) — Parallax | `181.64°` | `0.711` | `154.2` | `99.69` | `2.27` | `12.74` | `27,524 kg` | `31.65°S, 96.93°E` |
| Constant True Heading (`TH`) — Parallax | `182.06°` | `0.768` | `154.8` | `48.24` | `1.00` | `6.16` | `31,773 kg` | `34.69°S, 93.47°E` |

- **18:22:12Z → 18:55:37Z Leg:** Direct great-circle distance is `149.2 NM` (`267.9 kt` straight-line GS / `260.0 kt` TAS), proving the aircraft did NOT fly straight SW from `18:22:12Z`; it requires a ~14-minute NW continuation past `18:22:12Z` (consistent with `18:25:27Z` Arc 1) followed by the Final Major Turn (FMT) south onto `185.8°` around `~18:36Z` (`~265 NM` total path at `M0.83`).
- **7th-Arc Sonar Search Check:** **`37.36°S, 89.53°E`** lies inside the **ATSB 2014–2016 Phase 1 underwater search latitude band (`~32.5°S–39.3°S`, width `±22–30 NM`)**, requiring either a lateral off-arc glide beyond `~25–30 NM` or a bathymetric sonar shadow/holiday in the Broken Ridge / Diamantina terrain if MH370 ended at `37.4°S`.

---

## Figure
![Blind 3-Model Forensic Audit](figures/fig1_ulich_viirs_audit.png)
