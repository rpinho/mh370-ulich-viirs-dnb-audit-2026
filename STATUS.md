# STATUS.md — MH370 Ulich & Bodin (2026) VIIRS DNB Forensic Audit

**Last Updated (UTC):** 2026-12-14T00:04:00Z
**Status:** `COMPLETE — R2 REFEREE VERDICT: ACCEPT, FRESH-CLONE REPRODUCED (9/9 PYTESTS PASS)`
**Social Embargo:** `ACTIVE — SOCIAL EMBARGO: no X/social until Ricardo's green light`

## Exact Verified Numbers
- **Target Granule:** `VNP02DNB.A2014066.1854` + `VNP03DNB.A2014066.1854` + `VNP02MOD.A2014066.1854` (40 raw files SHA-256 logged in `data/metadata/manifest.json`)
- **Synthetic Gate (`5,800` trials):** `AUC(B777 vs noise)=1.000`, `AUC(boat vs B777)=1.000`, `recall(B777, SNR≥10)=1.000`, `FPR(noise)=0.000`, `FPR(cosmic_ray)=0.030` (`PASS`)
- **Model A (VIIRS DNB + 6 Thermal M-Bands):**
  - Peak pixel: `(5.36855°N, 94.12915°E)`, `0.008 km` from claim, UTC `2014-03-07T18:55:37.06Z`
  - `R_peak = 0.989 nW cm^-2 sr^-1`, `bg = 0.252 ± 0.064`, **`SNR = 11.47σ`**, `QF_DNB = 0`
  - `3×3` excess = `0.920 nW`, `f_wing_raw = 0.198`, south neighbor `+4.60σ` (rules out single-pixel cosmic ray)
  - **`P_opt,2π (38,000 ft) = 26.8 W`** (`31.2 W` at sea surface) — inside B777 tail-logo budget (`25–350 W`), `300×–3,000×` below squid-jigger (`10–100 kW`)
  - `38,000 ft` parallax: `8.86 km` (`4.78 NM`) ESE → **`(5.35715°N, 94.20832°E)`**
  - Thermal `M15 = 297.56 K` (100% clear sky)
- **Model B (14 Moonless Comparison Nights Null, `2,817,832 km²`):**
  - Exact-spot recurrence (`±3 km`, `≥ 8σ`): **`0 / 14`**
  - Optical-PSF `SNR ≥ 11.47σ` density: `0.326 / 10,000 km² / night` (`92` sources)
  - **`P_LEE(±10 NM) = 0.1256` (`12.6%`)** optical-PSF (`20.4%` unfiltered moonless; `17.5%` power-matched)
  - **`P_LEE(±30 NM) = 0.4891` (`48.9%`)** optical-PSF (`68.0%` unfiltered moonless; `61.8%` power-matched)
- **Model C (7-Arc BTO+BFO + 4D NCEP R2 Wind + B777 Fuel):**
  - Mode `TT` (parallax): **`185.84°`, `M0.828`, `BFO_bias = 155.3 Hz`, `χ²_BTO = 6.47`, `χ²_BFO = 2.38`, `χ²_red = 1.11` (`8 DOF`)**, fuel `36,496 kg`, **7th-Arc impact = `37.36°S, 89.53°E`** (inside ATSB 2014–2016 searched latitude band `32.5°S–39.3°S`)
  - Mode `MH` (exact IGRF-14): `χ²_red = 12.74` (`31.65°S, 96.93°E`) — FAILS
  - Mode `TH`: `χ²_red = 6.16` (`34.69°S, 93.47°E`) — FAILS
- **Pytest Suite:** `9 / 9` passing (fresh-clone verified)
- **Canonical `results/audit_results.json` SHA-256 (excl. `generated_utc`):** `b2b60c3c6e45af36b0f6f89ad4542b094eec02ef8d044d0e8671dda0c83a0314`
- **Verdict:** **Physically Plausible Aircraft (Survives Models A & C), Statistically Non-Unique (`P_LEE = 12.6%–48.9%` moonless optical-PSF) without independent ADS-B subtraction + sonar-overlap reconciliation at `37.36°S, 89.53°E`.**
