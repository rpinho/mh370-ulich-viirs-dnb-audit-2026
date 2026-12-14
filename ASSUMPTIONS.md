# ASSUMPTIONS.md — Explicit Audit of Every Implicit Assumption

Per `SWARM_IT_RULES.md` Rule 3 (*Effort max*): every implicit assumption in our 3-model forensic audit is listed below with its mathematical/numerical verification plan or counterexample.

1. **VIIRS DNB Radiance Units (`VNP02DNB` Collection 2):**
   - *Assumption:* `observation_data/DNB_observations` is band-integrated radiance over `0.5–0.9 µm` in `W cm^-2 sr^-1` (not spectral radiance per µm).
   - *Check:* Directly inspect NetCDF `units` and `long_name` attributes on a comparison night granule before unblinding, and verify noise floor is `~0.05–0.2 nW cm^-2 sr^-1` (`~10^-10 W cm^-2 sr^-1`).
2. **VIIRS DNB Pixel Area Across Swath:**
   - *Assumption:* VIIRS DNB uses 32 aggregation zones to keep ground pixel size near `~742 m × 742 m` across the entire 3,000 km swath, unlike MODIS's bow-tie growth.
   - *Check:* Compute exact local pixel ground area `A_ground` directly from the `VNP03DNB` `(latitude, longitude)` grid around the target pixel (`|Δr_along| × |Δr_across|`), rather than assuming `742² m²`.
3. **Atmospheric Transmittance (`τ_atm`) & Slant-Path Geometry:**
   - *Assumption:* Clear-sky maritime optical depth in `0.5–0.9 µm` is `τ_0 ≈ 0.15 ± 0.05`, giving `τ_atm(θ_v) = exp(-τ_0 / cos θ_v)`.
   - *Check:* Propagate `τ_0 ∈ [0.10, 0.25]` as a systematic uncertainty band on `P_opt,2π`. Note that if the aircraft is at `38,000 ft` (`11.6 km`, above `~80%` of atmospheric mass and virtually all boundary-layer aerosols!), `τ_atm(aircraft) ≈ 0.95–0.98`, whereas a surface fishing boat sees the full column `τ_atm(boat) ≈ 0.80–0.86`! We explicitly report BOTH `P_opt(aircraft, τ=0.96)` and `P_opt(boat, τ=0.83)`.
4. **Viewing-Ray Parallax for a 38,000 ft Aircraft:**
   - *Assumption:* `VNP03DNB` projects every pixel onto the WGS-84 ellipsoid (`h = 0`). An aircraft at altitude `h = 11.58 km` viewed at sensor zenith angle `θ_v` and sensor azimuth `φ_v` (from ground toward satellite) is displaced horizontally along the ground away from the satellite by `d_par = h · tan(θ_v)`!
   - *Counterexample / Critical Check:* If `θ_v = 45°`, `d_par = 11.58 km = 6.25 NM` — nearly **15 VIIRS pixels**! Thus we MUST check BOTH whether `(5.3686°N, 94.1292°E)` is the raw ellipsoid pixel or already parallax-corrected, by searching a `±20 km` box around `(5.3686°N, 94.1292°E)` for the brightest DNB point source.
5. **Boeing 777-200ER Steady Optical Power Budget (`0.5–0.9 µm`):**
   - *Assumption:* A VIIRS DNB detector dwells on a single pixel for `~0.17 ms` (`< 1 ms`), so strobes (`~1 Hz`, `~1–5 ms` flash) are caught with `< 0.5%` probability. Steady lights include: 2× tail logo lights (`2 × 65–150 W` halogen, illuminating white fin `ρ ≈ 0.7`), wingtip navigation lights (`~50–100 W`), and dimly lit night-cruise cabin windows (`~20–50 W` upward). Total steady upward optical power in `0.5–0.9 µm` is `~25–350 W`.
   - *Counterexample:* If landing/taxi/runway-turnoff lights (`~2–4 kW` halogen, aimed forward/downward) were left on, upward scattered light could be higher, though still directed downward/forward rather than upward toward a high-elevation satellite.
6. **Look-Elsewhere Corridor Definition (Model B):**
   - *Assumption:* A fair look-elsewhere test must NOT cherry-pick a tiny box around the already-discovered pixel.
   - *Check:* We evaluate `P_LEE` across THREE nested corridors: (1) Narrow `±10 NM` around a single pre-specified track, (2) Medium `±30 NM` around the southward turn corridor, and (3) Full Arc-2-compatible reachable open-ocean corridor (`18:22Z → 18:55Z`).
7. **Inmarsat BTO/BFO Calibration & SDU Oscillator Bias (Model C):**
   - *Assumption:* R-channel 1200 bps fixed timing bias is `-495,679 µs`, R-channel 600 bps (Arcs 1 & 7) has an additional `+4,600 µs` offset (`-491,079 µs`), BTO noise `σ_BTO = 29 µs`, BFO noise `σ_BFO = 4.3 Hz`, and SDU oscillator bias is `~150 Hz` (fitted within `[140, 160] Hz` or fixed to `150 Hz` per Ashton et al. 2015 / Davey et al. 2016).
   - *Check:* Validate BTO/BFO forward model directly against the `18:25:27Z` 1st handshake and `18:22:12Z` radar fix as a unit test in `tests/`.
8. **4D NCEP Reanalysis-2 Winds & Fuel Burn (Model C):**
   - *Assumption:* NCEP R2 6-hourly `2.5° × 2.5°` winds at `200–250 hPa` (`FL350–FL390`) linearly interpolated in `(t, p, lat, lon)` accurately represent the synoptic jet/winds on 2014-03-07/08 within `~5 kt`.
   - *Check:* Test sensitivity across `FL350` (`238 hPa`), `FL370` (`217 hPa`), and `FL390` (`197 hPa`).
