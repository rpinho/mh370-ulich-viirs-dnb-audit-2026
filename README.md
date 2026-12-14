# MH370 Independent 3-Model Forensic Audit: Ulich & Bodin (2026) VIIRS DNB "Point of Light" Claim

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25169855.svg)](https://doi.org/10.5281/zenodo.25169855)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**

An independent, pre-registered ([`FREEZE.md`](FREEZE.md)), 3-model forensic audit of Bobby Ulich & Fredrik Bodin's claim (Nov 24, 2026, Zenodo `doi:10.5281/zenodo.24509766`; *Changing Times*, Dec 13, 2026) that a `2014-03-07 18:55:37 UTC` Suomi-NPP VIIRS Day/Night Band (DNB) pixel near **`5.3686°N, 94.1292°E`** may represent Malaysia Airlines Flight MH370 in flight, constraining a 7th-Arc impact near `~37.4°S`.

> **Scope & Respect Note:** This repository is strictly an independent technical verification of a published satellite-imagery and trajectory hypothesis. It does **not** claim that MH370 has been found or solved. Out of respect for the passengers, crew, and families of MH370, all findings are reported neutrally with explicit uncertainty bounds and null-hypothesis look-elsewhere rates.

## Executive Verdict

- **Physically plausible aircraft signature (survives Models A and C), but statistically non-unique under the look-elsewhere null (Model B).**
- The pixel cannot be declared a confirmed MH370 detection without (1) independent ADS-B/ATC exclusion of all commercial and non-commercial traffic in the corridor at `18:55:37 UTC`, and (2) reconciling the implied `37.36°S, 89.53°E` 7th-Arc impact with the 2014–2016 ATSB Phase 1 underwater sonar search (`32.5°S–39.3°S`, `±22–30 NM`).

## Summary of Verified R2 Numbers

| Model | Forensic Test | Verified Result (R2 `VERDICT: ACCEPT`) | Verdict |
| :---: | :--- | :--- | :---: |
| **0** | Synthetic Calibration (`5,800` trials) | `AUC = 1.000`, `B777 recall = 1.000`, `FPR(noise) = 0.000`, `FPR(CR) = 0.030` | **PASS** |
| **A** | VIIRS DNB Radiometry, Optical Power, PSF & 6 Thermal M-Bands | Peak **`5.36855°N, 94.12915°E`** at **`18:55:37.06Z`**, **`SNR = 11.47σ`**, `QF = 0`, **`+4.60σ`** south PSF wing (`f_wing_raw = 0.198`), **`26.8 W`** optical power at `38,000 ft` (**`31.2 W`** sea surface) matching B777 light budget (`25–350 W`) and **`13`** in-granule airliner-regime sources, `M15 = 297.56 K` (clear sky), **`8.86 km`** ESE parallax → **`5.35715°N, 94.20832°E`** | **PASS (Plausible Aircraft / Small Vessel)** |
| **B** | `14` Moonless Comparison Nights Null (`2,817,832 km²`) | Exact-spot recurrence **`0 / 14`**, optical-PSF **`P_LEE = 12.6% [±10 NM] / 48.9% [±30 NM] / 91.4% [75,000 km²]`** (`20.4% / 68.0% / 98.4%` unfiltered moonless) | **CAUTION (High Look-Elsewhere Chance)** |
| **C** | 7-Arc BTO+BFO + 4D NCEP R2 Wind + B777 Fuel + Exact IGRF-14 | Constant True Track **`TT = 185.84°, M0.828, χ²_red = 1.11` (`8 DOF`)**, fuel `36,496 kg` → **`37.36°S, 89.53°E`** (inside ATSB searched lat band); Mode **`MH`** (`χ²_red = 12.74`) & Mode **`TH`** (`χ²_red = 6.16`) **fail** | **PASS (Exact 7-Arc Fit; Sonar Overlap Tension)** |

![Blind 3-Model Forensic Audit](figures/fig1_ulich_viirs_audit.png)

## Reproduction

```bash
# Run the permanent regression test suite (9/9 passing)
pytest -v tests/

# Re-run the full audit after fetching NASA LAADS Collection 2 granules
python src/fetch_laads_dnb.py
python src/run_audit.py
```

- Raw NASA LAADS Collection 2 granules (`VNP02DNB`, `VNP03DNB`, `VNP02MOD`, `VNP03MOD`, `> 5 MB` each) are excluded from this repository and SHA-256 verified in [`data/metadata/manifest.json`](data/metadata/manifest.json).
- Auxiliary inputs required for the offline test suite (`data/aux/igrf14coeffs.txt` and `data/aux/ncep_r2_20140307_08.npz`) and the canonical R2 output (`results/audit_results.json`, canonical SHA-256 excluding `generated_utc`: `b2b60c3c6e45af36b0f6f89ad4542b094eec02ef8d044d0e8671dda0c83a0314`) are included.
- Full documentation: [`FREEZE.md`](FREEZE.md), [`ASSUMPTIONS.md`](ASSUMPTIONS.md), [`RESULTS.md`](RESULTS.md), [`GRIEF.md`](GRIEF.md), [`REFEREE_R1.md`](REFEREE_R1.md), [`REFEREE_R2.md`](REFEREE_R2.md), [`STATUS.md`](STATUS.md), and [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

## Citation

If you use this forensic audit, code, or results, please cite:

> Pinho, R. (2026). *Independent Pre-Registered 3-Model Forensic Audit of the Ulich & Bodin (2026) MH370 Suomi-NPP VIIRS DNB Claim* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25169855 (Concept DOI: https://doi.org/10.5281/zenodo.25169854)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599)).
- **AI Assistance:** AI coding and analysis assistants were used under human direction to help draft pipeline code, implement unit tests, perform clean-room verification checks, and prepare documentation. All scientific framing, pre-registered acceptance criteria, physical checks, and final review decisions remain the responsibility of the human author.

## License

Licensed under [CC-BY-4.0](LICENSE).
