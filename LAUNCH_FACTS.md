# LAUNCH_FACTS.md — MH370 Ulich & Bodin (2026) VIIRS DNB Audit

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**

- **Claim Audited:** Bobby Ulich & Fredrik Bodin (Nov 24, 2026, Zenodo `doi:10.5281/zenodo.24509766`; *Changing Times*, Dec 13, 2026) — Suomi-NPP VIIRS DNB point of light at `2014-03-07 18:55:37 UTC`, `5.3686°N, 94.1292°E` → `186°` true track → `~37.4°S` 7th-Arc impact.
- **Physical Verdict:** **PHYSICALLY PLAUSIBLE AIRCRAFT (SURVIVES MODELS A & C), BUT STATISTICALLY NON-UNIQUE (`P_LEE = 12.6% [±10 NM] / 48.9% [±30 NM] / 91.4% [75,000 km²]` moonless optical-PSF; `20.4% / 68.0% / 98.4%` unfiltered moonless)** — strictly an independent forensic check; cannot be declared confirmed MH370 without public ADS-B/ATC exclusion of all traffic AND reconciling the `37.36°S, 89.53°E` impact with the 2014–2016 ATSB Phase-1 sonar swath.
- **Key Verified R2 Numbers (`VERDICT: ACCEPT`, commit `2418a22cb0e64138cf503b0d61b73a83768ba546`):**
  - **Exact VIIRS DNB pixel:** `(5.36855°N, 94.12915°E)`, `18:55:37.06Z`, `R_peak = 0.989 nW cm^-2 sr^-1`, **`SNR = 11.47σ`**, `QF_DNB = 0`, **`+4.60σ`** south PSF wing (`f_wing_raw = 0.198`) → rules out single-pixel cosmic ray.
  - **Optical power (`0.5–0.9 µm`, 2π upward):** **`26.8 W`** at `38,000 ft` (**`31.2 W`** at sea surface) → matches Boeing 777 tail-logo/nav/cabin light budget (`25–350 W`) and **`13`** in-granule airliner-regime sources (`37.9–112.7 W`), `300×–3,000×` fainter than a squid-jigger (`10–100 kW`), though indistinguishable from a small `~100–200 W` surface fishing boat in clear sky (`M15 = 297.56 K`).
  - **38,000 ft parallax:** **`8.86 km`** (`4.78 NM`) ESE → **`(5.35715°N, 94.20832°E)`**.
  - **14 Moonless Comparison Nights Null:** Exact-spot recurrence **`0 / 14`**, optical-PSF **`P_LEE = 12.6% [±10 NM] / 48.9% [±30 NM] / 91.4% [75,000 km²]`**.
  - **7-Arc BTO+BFO+NCEP Fit (Exact IGRF-14):** Constant True Track **`TT = 185.84°, M0.828, χ²_red = 1.11` (`8 DOF`)**, fuel `36,496 kg` → **`37.36°S, 89.53°E`** (inside ATSB 2014–2016 searched latitude band `32.5°S–39.3°S`). Mode **MH** (`χ²_red = 12.74`) and Mode **TH** (`χ²_red = 6.16`) fail.
- **Permanent Archive (Zenodo):** Version DOI [`10.5281/zenodo.25169855`](https://doi.org/10.5281/zenodo.25169855) | Concept DOI [`10.5281/zenodo.25169854`](https://doi.org/10.5281/zenodo.25169854) | GitHub: `https://github.com/rpinho/mh370-ulich-viirs-dnb-audit-2026`
- **Verification & Artifacts:** `FREEZE.md`, `ASSUMPTIONS.md`, `RESULTS.md`, `GRIEF.md`, `REFEREE_R1.md`, `REFEREE_R2.md`, `STATUS.md`, `figures/fig1_ulich_viirs_audit.png`, `results/audit_results.json` (canonical SHA-256 `b2b60c3c6e45af36b0f6f89ad4542b094eec02ef8d044d0e8671dda0c83a0314`), `tests/test_forensic_pipeline.py` (**`9/9` passing**).
