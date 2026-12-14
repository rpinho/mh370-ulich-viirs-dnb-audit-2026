# REFEREE_R1.md — Blind `CLEAN_ROOM` Referee Audit

**Repository:** `mh370-ulich-viirs-dnb-audit-2026`  
**Reviewed Commit:** `fb3b08f3ae7e17a4b2f342303d3f6c3c70080b22` (`main`)  
**Verification Environment:** Isolated clean-room host (fresh git checkout)  
**Date (UTC):** 2026-12-13  
**Social Embargo:** `ACTIVE — zero X/social/outreach`

---

## Verdict

> **`VERDICT: MINOR REVISION`**
>
> All core physical, radiometric, provenance (`40/40` SHA-256), synthetic-gate (`5,800` trials), fresh-clone (`7/7` pytest, bit-for-bit JSON reproduction), Model A, Model B, and Model C headline numbers are **independently verified and scientifically sound**. Three non-verdict-changing code-vs-report discrepancies (all listed with exact `file:line` citations below) require quick surgical cleanup before final `ACCEPT`.

---

## 1. Independent Verification Summary (All Passed in Clean-Room)

| Check | Result | Exact Verified Numbers |
| :--- | :---: | :--- |
| **Git Pre-Registration Ordering** | **PASS** | `1d74d0a5` (`18:16:20 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `manifest.json`, `src/*.py`, and `tests/` BEFORE unblinding (`c5b6ca88`, `18:38:46 -0500`). All 3 post-freeze bug fixes (`f_wing_raw`, 14-moonless stratification, Perth GES C-band downlink + AFC Doppler term) are transparently disclosed in `GRIEF.md` and locked by regression tests. |
| **Raw Provenance (`manifest.json`)** | **PASS** | **`40/40`** SHA-256 checksums and exact byte sizes verified (`18` `VNP02DNB`, `18` `VNP03DNB`, `1` `VNP02MOD`, `1` `VNP03MOD`, `2` `AUX`). Verified `VNP02DNB` `DNB_observations` NetCDF `units = "Watts/cm^2/steradian"`. |
| **Fresh-Clone `pytest`** | **PASS** | **`7 / 7` passed** in `2.02s` from a clean checkout (`HEAD = fb3b08f3`). |
| **Fresh-Clone Bit-for-Bit Rerun** | **PASS** | `src/run_audit.py` completed cleanly (`exit 0`, `3m33s`). Canonical JSON SHA-256 (excluding `generated_utc`): `e4032678473ac5557849285596952ced07cb1fa4466b1d7c9d0dcdabc00fbdfb` — **bit-for-bit identical** to primary `results/audit_results.json`. |
| **Synthetic Calibration Gate** | **PASS** | `5,800` trials (`4,800` DNB + `1,000` LEE MC): `AUC(B777 vs noise) = 1.0000`, `AUC(boat vs B777) = 1.0000`, `AUC(B777 vs CR) = 1.0000`, `recall(B777, SNR≥10) = 1.0000`, `FPR(noise) = 0.0000`, `FPR(CR) = 0.0300`, `LEE MC abs_err = 0.0113`. |
| **Model A: Peak Pixel & UTC** | **PASS** | Row `873`, col `1310` at **`5.36855°N, 94.12915°E`** (`0.008 km` from claim), `scan_tai93_s = 668372145.059` → **`2014-03-07T18:55:37.059Z`** (verified with 8 leap seconds between `1993-01-01` and `2014-03-07`). `R_peak = 0.989 nW cm^-2 sr^-1`, `bg = 0.252 ± 0.064`, **`SNR = 11.47σ`**, `QF_DNB = 0`, `3×3 excess = 0.920 nW`, `f_wing_raw = 0.198`, `nbr4_snr = [-0.03, +4.60, -0.88, -1.57]σ`, `M15 = 297.56 K` (`bg = 297.63 K`, `z = -0.88`, clear sky). |
| **Model A: Optical Power Algebra** | **PASS** | Independently recomputed: `A_ground = 562,002.5 m²`, `cos(37.400°) = 0.79441`, `A_perp = 4.4646 × 10^9 cm²`, `I_obs = 4.1094 W/sr` → **`26.814 W` (`26.8 W`)** at `38,000 ft` (`τ = 0.9629`) and **`31.186 W` (`31.2 W`)** at sea surface (`τ = 0.8279`). |
| **Model A: Parallax Sign & Shift** | **PASS** | Independently verified satellite position from row `873` nadir (`col 2033`, `4.6216°N, 98.9799°E`, `VZA = 0.130°`): Suomi-NPP is East (`98.98°E > 94.13°E`), `VAZ = 98.23°` points ESE toward satellite, shifting a `38,000 ft` aircraft **`8.8554 km` (`4.7815 NM`) ESE** to **`5.35715°N, 94.20832°E`**. |
| **Model B: 14-Night Moonless Null** | **PASS*** | Independently recomputed from `audit_results.json` (`14` moonless nights, `2,817,832.2 km²`, `0/14` exact-spot recurrence): `92` optical-PSF sources (`SNR ≥ 11.47σ`, `f_wing ≥ 0.12`, `max_nbr4_snr ≥ 2.2`), `λ = 0.3265 / 10,000 km²`, **`P_LEE = 12.56% / 48.91% / 91.36%`** (`12.6% / 48.9% / 91.4%`). (*See Minor Revision #1 below.*) |
| **Model C: 7-Arc BTO+BFO+NCEP** | **PASS*** | Constant True Track (`FL380`, parallax fix): **`TT = 185.84°`, `M0.828`, `BFO_bias = 155.3 Hz`, `χ²_BTO = 6.47`, `χ²_BFO = 2.38`, `χ²_red = 1.11` (`8 DOF`)**, fuel `36,496 kg`, 7th-Arc impact **`37.36°S, 89.53°E`**. Verified convergence at `dt_s = 10s` (`χ²_red = 1.10`, `37.350°S, 89.532°E`) and across `FL350–FL390` (`χ²_red = 1.10–1.12`, `37.33°S–37.44°S`). (*See Minor Revision #2 below.*) |

---

## 2. Required Minor Revisions (Exact `file:line` Citations)

1. **Headline Optical-PSF `P_LEE` (`12.6% / 48.9% / 91.4%`) Not Computed or Serialized by Pipeline**  
   - **Location:** `src/model_b_nulls.py:171-225` and `src/run_audit.py:210-220`  
   - **Finding:** `RESULTS.md:76-83`, `STATUS.md:19-21`, `README.md:13`, and `LAUNCH_FACTS.md:11` report the optical-PSF-filtered moonless `P_LEE` (`92` sources, `λ = 0.326`, `12.6% / 48.9% / 91.4%`) as the primary Model B result. While our independent script verified these exact numbers from the raw `sources` list in `results/audit_results.json`, `compute_look_elsewhere()` only computes/serializes unfiltered `P_LEE_ge_target_snr` (`20.4% / 68.0% / 98.4%`) and `P_LEE_power_matched` (`17.5% / 61.8% / 97.0%`).  
   - **Required Fix:** Add `total_sources_optical_psf_ge_target_snr`, `lambda_optical_psf_per_10000km2`, and `P_LEE_optical_psf_ge_target_snr` directly inside `compute_look_elsewhere()` (`src/model_b_nulls.py:171-225`) so `results/audit_results.json` emits every headline metric programmatically, and add a unit test in `tests/test_forensic_pipeline.py`.

2. **Polynomial Declination Approximation Used Instead of Committed `IGRF-14` Coefficients**  
   - **Location:** `src/model_c_trajectory.py:200-208` (vs. `FREEZE.md:37`, `src/model_c_trajectory.py:2,8`, and `data/aux/igrf14coeffs.txt`)  
   - **Finding:** `FREEZE.md:37` specifies `IGRF-14 (igrf14coeffs.txt)` and commit `4da115b6` tracks `data/aux/igrf14coeffs.txt`, yet `approx_mag_declination_2014()` implements a 5-term polynomial that never reads `igrf14coeffs.txt`. Independent spherical-harmonic evaluation of `igrf14coeffs.txt` at epoch `2014.18` shows errors of `+0.78°` at `(5.36°, 94.21°)`, `+1.25°` at `(-31.54°, 97.01°)`, and **`+10.11°`** at `(-37.36°, 89.53°)` (`-18.18°` approx vs `-28.29°` exact IGRF-14). This does not affect Mode TT (`185.84°`, `χ²_red = 1.11`) or Mode TH, and stronger westward declination only worsens Mode MH (`χ²_red = 8.71`), so the scientific conclusion is unchanged.  
   - **Required Fix:** Evaluate exact IGRF-14 directly from `data/aux/igrf14coeffs.txt` inside `src/model_c_trajectory.py` (with a unit test verifying declination at `(-37.36°, 89.53°)` ≈ `-28.3°`), rerun `src/run_audit.py`, and update the Mode MH row in `RESULTS.md`.

3. **Figure 1 Panel B Histogram Includes 3 Moonlit Cloud-Contaminated Nights**  
   - **Location:** `src/run_audit.py:74-82`  
   - **Finding:** `render_figure()` Panel B builds `comp_pwrs` across all `17` nights (`audit["model_b_nights"]`), mixing the `3,660` moonlit cloud-edge spikes from Mar 11–13 (`LunZ < 90°`) into the optical-power histogram, whereas Panel C (`src/run_audit.py:95-98`) and `RESULTS.md:72-83` properly restrict to the `14` moonless nights (`LunZ > 90°`).  
   - **Required Fix:** Filter `comp_pwrs` in `src/run_audit.py:74-82` to the `14` moonless nights (`spot_lunar_zenith_deg > 90.0`) and update the Panel B legend/title accordingly.

---

## 3. Non-Blocking Minor Notes (Optional Hygiene)

- `src/model_b_nulls.py:67-68`: Comment states `Dilate land mask by 35 pixels (~26 km)`, while `maximum_filter(..., size=55)` dilates by radius `27` pixels (`~20 km`). Align comment and filter size.
- `src/model_b_nulls.py:151`: `n_cr_like` uses the legacy `f_wing < 0.02` threshold (unused in `P_LEE`); update to match `f_wing < 0.12` for consistency.
- `src/synthetic_calibration.py:45-48`: Comment `# Average ranks for ties` is unimplemented in `roc_auc_binary` (no effect on continuous floats where `AUC = 1.0000`).
- `RESULTS.md:96`: `260 kt straight-line` refers to `tas_kt = 260.0 kt` (`gs_kt = 267.9 kt` straight-line ground speed); clarify `TAS` vs `GS`.
