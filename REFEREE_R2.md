# REFEREE_R2.md — Blind `CLEAN_ROOM` Referee Final Verification (R2)

**Repository:** `mh370-ulich-viirs-dnb-audit-2026`  
**Reviewed Commit:** `2418a22cb0e64138cf503b0d61b73a83768ba546` (`git diff fb3b08f3..2418a22c`)  
**Verification Environment:** Isolated clean-room host (fresh git checkout)  
**Date (UTC):** 2026-12-14  
**Social Embargo:** `ACTIVE — zero X/social/outreach`

---

## Final Verdict

> **`VERDICT: ACCEPT`**
>
> All three R1 required minor revisions and all four non-blocking hygiene notes are cleanly implemented, covered by permanent pytest regression guards (`9/9` passing in `1.36s` on a fresh clone), and reproduced **bit-for-bit** (`canonical JSON SHA-256 = b2b60c3c6e45af36b0f6f89ad4542b094eec02ef8d044d0e8671dda0c83a0314`) from a clean checkout.

---

## R2 Verification Checklist (`fb3b08f3..2418a22c`)

| R1 Item | Verification | Status |
| :--- | :--- | :---: |
| **1. Serialize Optical-PSF `P_LEE` (`src/model_b_nulls.py:178-236`)** | `compute_look_elsewhere()` now computes and serializes `total_sources_optical_psf_ge_target_snr = 92`, `lambda_optical_psf_per_10000km2 = 0.326492`, and `P_LEE_optical_psf_ge_target_snr = 0.125575 / 0.489107 / 0.913593` (`12.6% / 48.9% / 91.4%`) directly into `results/audit_results.json`. Locked by `tests/test_forensic_pipeline.py::test_model_b_optical_psf_p_lee_serialization`. | **PASS** |
| **2. Exact Degree `n=1..13` IGRF-14 Spherical Harmonics (`src/model_c_trajectory.py:200-300`)** | `IGRF14Model` loads `data/aux/igrf14coeffs.txt` (epoch `2014.18`), transforms WGS-84 geodetic ↔ geocentric coordinates (`psi = lat - atan2(z, rho)`), evaluates Schmidt semi-normalized `P[n, m]` / `dP/dtheta` (`n=1..13`), and passes `tests/test_forensic_pipeline.py::test_igrf14_exact_declination_indian_ocean` (`-28.29° ± 0.2°` at `-37.36°, 89.53°`). Mode MH properly updates to `181.64°, M0.711, χ²_red = 12.74 → 31.65°S, 96.93°E` in `RESULTS.md`, while Mode TT remains `185.84°, M0.828, χ²_red = 1.11 → 37.36°S, 89.53°E`. | **PASS** |
| **3. Panel B Moonless Filter (`src/run_audit.py:73-93`)** | `render_figure()` Panel B now filters `comp_pwrs` strictly to the `14` moonless nights (`spot_lunar_zenith_deg > 90.0`), matching Panel C and `RESULTS.md`. | **PASS** |
| **4. Hygiene Notes (4/4)** | `src/model_b_nulls.py:67` (`size=55` radius 27 pix / `~20 km` comment fixed), `src/model_b_nulls.py:151` (`n_cr_like` updated to `f_wing < 0.12`), `src/synthetic_calibration.py:42-48` (stale tie-averaging comment removed), `RESULTS.md:96` (`260 kt TAS` / `268 kt GS` clarified). | **PASS** |
| **5. Fresh-Clone `pytest`** | **`9 / 9` passed in `1.36s`** from a clean checkout of `2418a22cb0e64138cf503b0d61b73a83768ba546`. | **PASS** |
| **6. Fresh-Clone Bit-for-Bit Audit Rerun** | `src/run_audit.py` exited `0` (`8m06s`, full exact IGRF-14 optimization). Canonical JSON SHA-256 (excl. `generated_utc`): `b2b60c3c6e45af36b0f6f89ad4542b094eec02ef8d044d0e8671dda0c83a0314` — **bit-for-bit identical** to primary `results/audit_results.json`. | **PASS** |
