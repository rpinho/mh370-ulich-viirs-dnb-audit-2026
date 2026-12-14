# GRIEF.md — Harsh-Referee Self-Attack & Disclosure of Bugs Caught

Per `SWARM_IT_RULES.md` Rule 6 (*Grief your own result*): here is the harshest possible referee attack on our own forensic audit, including every bug we caught and fixed during execution and every remaining limitation.

---

## 1. Three Bugs Caught & Fixed During Execution (All Locked by Permanent Regression Tests)

1. **Cosmic-Ray Wing Fraction (`f_wing_pos`) Positive-Noise Bias (Caught in Step 0):**
   - *Bug:* Clipping the `3×3` patch to `>= 0` before computing `f_wing` caused the 4 positive-half Gaussian background noise pixels around a pure single-pixel cosmic ray to contribute `~3.2σ`, giving `93.4%` false-positive rate on synthetic cosmic rays despite `AUC = 1.000`.
   - *Fix:* Switched `classify_dnb_source` to unclipped `f_wing_raw` (`< 0.12`) plus 4-connected neighbor SNR (`max_nbr4_snr < 2.2`). Cosmic-ray FPR dropped from `93.4%` to **`3.0%`**, locked by `tests/test_forensic_pipeline.py::test_synthetic_calibration_gate`.
2. **Model B Moonlit-Night Cloud-Edge Contamination (Caught in Step 2):**
   - *Bug:* Pooling all 17 comparison nights (`2014-02-24`–`03-13`) included 3 waxing-gibbous moonlit nights (`Mar 11–13`, `LunZ < 90°`) that contributed `3,660` moonlit cloud-edge spikes (`96%` of raw detections!), artificially inflating `P_LEE(±10 NM)` to `0.989`.
   - *Fix:* Stratified Model B strictly on the **14 moonless nights (`LunZ > 90°`)** matching March 7 (`LunZ = 113.6°`), AND further isolated **optical-PSF-confirmed sources (`f_wing_raw >= 0.12`, `nbr4 >= 2.2σ`)**, yielding the honest, uncontaminated `P_LEE = 12.6%` (`±10 NM`) to `48.9%` (`±30 NM`).
3. **Model C Missing Perth GES C-Band Downlink + AFC Doppler Term (Caught in Step 3):**
   - *Bug:* Omitting `-((F_DOWN_C - F_AFC_L)/c) * (v_sat · u_ges_sat)` caused a linear `-45 Hz` BFO drift by Arc 6 (`χ²_red = 26.40`), which would have falsely rejected an exact 6-arc BTO fit!
   - *Fix:* Restored the exact Ashton et al. (2015) / Davey et al. (2016) Eq. (3.12) Perth GES downlink + AFC term (`2070.65 MHz / c`), collapsing Mode TT `χ²_BFO` from `204.6` to **`2.38`** (`χ²_red = 1.11`, `std = 3.0 Hz`), locked by `tests/test_forensic_pipeline.py::test_inmarsat_bfo_downlink_afc_arc6`.

---

## 2. Harsh Referee Attacks on Remaining Conclusions (Disclosed Openly)

1. **Could `26.8 W` (`31.2 W` at sea surface) still be a small, dimly-lit fishing boat or cargo vessel?**
   - **YES — Model A CANNOT rule out a small `~100–300 W` surface vessel!** While `31.2 W` optical power (`~100–150 W` electrical incandescent/LED deck light) is `300×–3,000×` fainter than a commercial squid-jigger (`10–100 kW` optical), a small Indonesian artisanal fishing boat off Aceh/Sumatra with a single `100–200 W` cabin/masthead lamp produces the EXACT same `~31 W` upward optical signature in clear sky (`M15 = 297.6 K`)! Because the sky is clear (`297.6 K`), thermal IR cannot separate `38,000 ft` from sea level.
2. **Why is the `+4.6σ` neighbor ONLY on the south side (`row 874, col 1310`) and NOT symmetric?**
   - **Legitimate physical explanation:** In a scanning radiometer (`16` detector rows sweeping `758 m` along-track), a sub-pixel point source located near the southern edge of row `873` (`Δy ≈ +0.35` pixel) spills strongly into row `874` (`+4.6σ`) while leaving row `872` (`-0.03σ`) and adjacent columns (`-0.88σ, -1.57σ`) at noise level. However, an energetic particle / cosmic ray hitting at grazing incidence across 2 adjacent along-track detectors can also mimic a 2-pixel along-track pair — though at a much lower rate than single-pixel hits.
3. **Why did Model B still find `P_LEE = 12.6%–48.9%`?**
   - Our `Model B` open-ocean base rate includes ALL real commercial airliners on airways L510/P628/M300 crossing the NW Sumatra corridor at `~19:00 UTC` (which Ulich & Bodin claim to have individually excluded via ADS-B/Flightradar24 logs). If `~70–80%` of our `92` moonless optical-PSF sources are known commercial airliners that can be deterministically subtracted with archived 2014-03-07 ADS-B/ATC logs, the residual *unidentified* `P_LEE` would drop by `~3–5×` (to `~2.5%–4%` in `±10 NM` or `~12%–18%` in `±30 NM`). Because we did NOT have access to paid historical 2014-03-07 ADS-B archives in this blind audit, our `12.6%–48.9%` is an **upper bound** on the post-ADS-B false-alarm rate — AND demonstrates why independent public release of the complete ADS-B/ATC traffic subtraction list is essential before any claim of uniqueness!
4. **The 7th-Arc Sonar Conflict at `37.36°S, 89.53°E`:**
   - The ATSB 2014–2016 underwater search thoroughly mapped the 7th Arc from `~32.5°S` to `~39.3°S` out to `~±22–30 NM`. An impact at `37.36°S, 89.53°E` therefore requires either (a) a piloted/unpowered glide beyond `~25–30 NM` off the 7th Arc, or (b) a localized sonar holiday in steep Broken Ridge terrain. This physical tension remains unresolved.
