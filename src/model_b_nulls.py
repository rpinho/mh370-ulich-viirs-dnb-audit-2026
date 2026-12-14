#!/usr/bin/env python3
"""Model B: Comparison-Night Base-Rate Null & Look-Elsewhere False-Alarm Probability.

Uses 17 comparison nights (2014-02-24 to 2014-03-13, excluding target 2014-03-07) to measure:
  1. Exact-spot recurrence at (5.3686 N, 94.1292 E) (+/- 3 km) across all 17 nights
  2. Open-ocean isolated point-source density lambda (sources / km^2 / night) in the
     reachable 18:22Z -> 18:55Z open-ocean corridor west/NW of Sumatra (ocean-masked using
     VNP03DNB land_water_mask == 7 / deep ocean and > 25 km offshore from Sumatra/Nicobar)
  3. Exact Poisson look-elsewhere false-alarm probability P_LEE = 1 - exp(-lambda * A_corridor)
     for three nested corridors (narrow +/-10 NM, medium +/-30 NM, broad reachable arc).
"""

import json
import math
import pathlib
import numpy as np
import netCDF4 as nc
from scipy.ndimage import maximum_filter, median_filter

from model_a_radiometry import haversine_km, compute_optical_power

RADAR_LAT = 6.650
RADAR_LON = 96.342


def scan_comparison_night(dnb_path, geo_path, target_lat, target_lon, snr_thresholds=(8.0, 10.0, 12.0, 15.0)):
    """Analyze a single comparison night for:
    (a) Exact-spot recurrence within 3 km of (target_lat, target_lon)
    (b) All isolated open-ocean point sources in the reachable corridor
        (dist from 18:22Z radar in [200, 560] km, lat in [2.5, 8.5], lon in [90.0, 96.0],
         deep ocean mask == 7, and > 25 km from any land pixel).
    """
    with nc.Dataset(geo_path) as gds:
        g = gds.groups["geolocation_data"]
        lat = np.array(g.variables["latitude"][:], dtype=np.float64)
        lon = np.array(g.variables["longitude"][:], dtype=np.float64)
        sza = np.array(g.variables["sensor_zenith"][:], dtype=np.float64)
        lwm = np.array(g.variables["land_water_mask"][:], dtype=np.int32) if "land_water_mask" in g.variables else None
        lun_z = np.array(g.variables["lunar_zenith"][:], dtype=np.float64)

    with nc.Dataset(dnb_path) as dds:
        o = dds.groups["observation_data"]
        rad_nw = np.array(o.variables["DNB_observations"][:], dtype=np.float64) * 1e9
        qf = np.array(o.variables["DNB_quality_flags"][:], dtype=np.int64)

    # Bounding box covering the reachable open-ocean corridor west/NW of Sumatra
    # (excludes Sumatra mainland & Nicobar islands via land_water_mask + buffer)
    in_roi = (lat >= 2.0) & (lat <= 9.0) & (lon >= 90.0) & (lon <= 96.5)
    rows = np.where(np.any(in_roi, axis=1))[0]
    cols = np.where(np.any(in_roi, axis=0))[0]
    if len(rows) == 0 or len(cols) == 0:
        return None
    r1, r2 = max(0, int(rows[0]) - 20), min(rad_nw.shape[0], int(rows[-1]) + 21)
    c1, c2 = max(0, int(cols[0]) - 20), min(rad_nw.shape[1], int(cols[-1]) + 21)

    sub_lat = lat[r1:r2, c1:c2]
    sub_lon = lon[r1:r2, c1:c2]
    sub_rad = rad_nw[r1:r2, c1:c2]
    sub_qf = qf[r1:r2, c1:c2]
    sub_sza = sza[r1:r2, c1:c2]
    sub_lun = lun_z[r1:r2, c1:c2]
    sub_lwm = lwm[r1:r2, c1:c2] if lwm is not None else np.full(sub_rad.shape, 7, dtype=np.int32)

    # Deep ocean mask: lwm == 7 (deep ocean) and erode away 35 pixels (~26 km) from any non-ocean pixel
    # In VNP03DNB land_water_mask: 0=shallow ocean, 1=land, 2=coastline, 3=shallow inland, 6=moderate ocean, 7=deep ocean
    is_land_or_coast = (sub_lwm != 7) & (sub_lwm != 6)
    # Dilate land mask by radius 27 pixels (~20 km) using maximum_filter(size=55)
    near_land = maximum_filter(is_land_or_coast.astype(np.uint8), size=55) > 0

    dist_radar = haversine_km(sub_lat, sub_lon, RADAR_LAT, RADAR_LON)
    # Reachable open-ocean corridor: 200-560 km from 18:22Z radar (108-302 NM, covers M0.70-M0.90 + turns),
    # southwest/west of Sumatra (lon <= 95.5, lat in [2.5, 8.5]), deep ocean > 20 km offshore
    corridor_mask = (
        (~near_land)
        & (dist_radar >= 200.0)
        & (dist_radar <= 560.0)
        & (sub_lat >= 2.5)
        & (sub_lat <= 8.5)
        & (sub_lon >= 90.5)
        & (sub_lon <= 95.5)
        & np.isfinite(sub_rad)
        & (sub_qf == 0)
    )

    n_corr_pix = int(np.sum(corridor_mask))
    if n_corr_pix < 500:
        return None
    # Approximate pixel area ~0.55 km^2 (742m x 742m)
    area_km2 = n_corr_pix * (0.742 * 0.742)

    # Local background subtraction via 9x9 median filter on sub_rad
    # Replace non-finite with median first
    med_global = float(np.nanmedian(sub_rad[corridor_mask]))
    clean_rad = np.where(np.isfinite(sub_rad), sub_rad, med_global)
    bg_map = median_filter(clean_rad, size=9)
    resid = clean_rad - bg_map

    # Robust noise sigma over corridor
    corr_res = resid[corridor_mask]
    sig_mad = max(1.4826 * float(np.median(np.abs(corr_res - np.median(corr_res)))), 1e-6)
    snr_map = resid / sig_mad

    # Exact-spot recurrence check within 3 km of (target_lat, target_lon)
    dist_tgt = haversine_km(sub_lat, sub_lon, target_lat, target_lon)
    near_tgt = (dist_tgt <= 3.0) & np.isfinite(sub_rad)
    if np.any(near_tgt):
        spot_max_snr = float(np.max(snr_map[near_tgt]))
        spot_max_rad = float(np.max(sub_rad[near_tgt]))
        spot_vza = float(np.median(sub_sza[near_tgt]))
        spot_lun = float(np.median(sub_lun[near_tgt]))
    else:
        spot_max_snr = float("nan")
        spot_max_rad = float("nan")
        spot_vza = float("nan")
        spot_lun = float("nan")

    # Local-maximum isolated point sources in corridor (5x5 local max to avoid double-counting)
    local_max = (snr_map == maximum_filter(snr_map, size=5)) & corridor_mask
    peak_coords = np.argwhere(local_max & (snr_map >= min(snr_thresholds)))

    sources = []
    for pr, pc in peak_coords:
        if pr < 2 or pr >= sub_rad.shape[0] - 2 or pc < 2 or pc >= sub_rad.shape[1] - 2:
            continue
        p_snr = float(snr_map[pr, pc])
        p_exc = float(resid[pr, pc])
        patch3 = resid[pr - 1 : pr + 2, pc - 1 : pc + 2]
        sum3_raw = float(np.sum(patch3))
        f_wing_raw = (sum3_raw - p_exc) / max(sum3_raw, 1e-9)
        nbr4 = [patch3[0, 1], patch3[2, 1], patch3[1, 0], patch3[1, 2]]
        max_nbr4_snr = float(max(nbr4) / sig_mad)
        pwr = compute_optical_power(sum3_raw, 742.0 * 742.0, float(sub_sza[pr, pc]))
        sources.append(
            {
                "lat": float(sub_lat[pr, pc]),
                "lon": float(sub_lon[pr, pc]),
                "snr": p_snr,
                "excess_nw": p_exc,
                "sum3_nw": sum3_raw,
                "f_wing": float(f_wing_raw),
                "max_nbr4_snr": max_nbr4_snr,
                "p_opt_ac_w": pwr["P_opt_2pi_aircraft_W"],
                "p_opt_surf_w": pwr["P_opt_2pi_surface_W"],
            }
        )

    counts_by_snr = {str(th): sum(1 for s in sources if s["snr"] >= th) for th in snr_thresholds}
    # Aircraft-power-regime sources (15-500 W) AND boat-power-regime sources (>1000 W)
    n_ac_regime = sum(1 for s in sources if s["snr"] >= 10.0 and 15.0 <= s["p_opt_ac_w"] <= 500.0)
    n_boat_regime = sum(1 for s in sources if s["snr"] >= 10.0 and s["p_opt_ac_w"] > 1000.0)
    n_cr_like = sum(1 for s in sources if s["snr"] >= 10.0 and s["f_wing"] < 0.12)

    return {
        "granule": pathlib.Path(dnb_path).name,
        "n_corridor_pixels": n_corr_pix,
        "corridor_area_km2": float(area_km2),
        "bg_median_nw": med_global,
        "noise_sig_nw": float(sig_mad),
        "spot_max_snr_3km": spot_max_snr,
        "spot_max_rad_3km": spot_max_rad,
        "spot_vza_deg": spot_vza,
        "spot_lunar_zenith_deg": spot_lun,
        "counts_by_snr": counts_by_snr,
        "n_snr10_aircraft_power_regime": n_ac_regime,
        "n_snr10_boat_power_regime": n_boat_regime,
        "n_snr10_cosmic_ray_like": n_cr_like,
        "sources": sources,
    }


def compute_look_elsewhere(night_results, target_snr, target_p_opt_ac_w):
    """Compute empirical surface density lambda and exact Poisson P_LEE across nested corridors."""
    total_area_km2 = sum(r["corridor_area_km2"] for r in night_results)
    n_nights = len(night_results)

    # 1. All sources with SNR >= target_snr
    n_ge_snr = sum(sum(1 for s in r["sources"] if s["snr"] >= target_snr) for r in night_results)
    # 1b. Optical-PSF-confirmed sources with SNR >= target_snr (f_wing >= 0.12 and max_nbr4_snr >= 2.2)
    n_opt_psf_ge_snr = sum(
        sum(
            1
            for s in r["sources"]
            if s["snr"] >= target_snr and s["f_wing"] >= 0.12 and s.get("max_nbr4_snr", 0.0) >= 2.2
        )
        for r in night_results
    )
    # 2. All sources with SNR >= 10
    n_ge_10 = sum(sum(1 for s in r["sources"] if s["snr"] >= 10.0) for r in night_results)
    # 3. Sources matching target's power decade (within factor 3x of target_p_opt_ac_w) and SNR >= 8
    lo_p, hi_p = target_p_opt_ac_w / 3.0, target_p_opt_ac_w * 3.0
    n_power_matched = sum(
        sum(1 for s in r["sources"] if s["snr"] >= 8.0 and lo_p <= s["p_opt_ac_w"] <= hi_p)
        for r in night_results
    )
    # 4. Exact-spot recurrence (>= 8 sigma within 3 km)
    n_spot_hits = sum(1 for r in night_results if np.isfinite(r["spot_max_snr_3km"]) and r["spot_max_snr_3km"] >= 8.0)

    lam_ge_snr = n_ge_snr / max(total_area_km2, 1.0)
    lam_opt_psf = n_opt_psf_ge_snr / max(total_area_km2, 1.0)
    lam_ge_10 = n_ge_10 / max(total_area_km2, 1.0)
    lam_pwr = n_power_matched / max(total_area_km2, 1.0)

    # Three pre-registered corridor areas (km^2):
    # Narrow: +/-10 NM (+/-18.5 km) around a single track segment of length 60 NM (111 km) -> ~4,110 km^2
    # Medium: +/-30 NM (+/-55.6 km) around southward turn corridor of length 100 NM (185 km) -> ~20,570 km^2
    # Broad: Full Arc-2-compatible reachable open-ocean corridor at 18:55Z (~75,000 km^2)
    corridors = {
        "narrow_pm10nm_4110km2": 4110.0,
        "medium_pm30nm_20570km2": 20570.0,
        "broad_reachable_75000km2": 75000.0,
    }

    p_lee = {}
    for cname, area in corridors.items():
        p_lee[cname] = {
            "P_LEE_ge_target_snr": float(1.0 - math.exp(-lam_ge_snr * area)),
            "P_LEE_optical_psf_ge_target_snr": float(1.0 - math.exp(-lam_opt_psf * area)),
            "P_LEE_ge_snr10": float(1.0 - math.exp(-lam_ge_10 * area)),
            "P_LEE_power_matched": float(1.0 - math.exp(-lam_pwr * area)),
            "expected_count_ge_target_snr": float(lam_ge_snr * area),
            "expected_count_optical_psf_ge_target_snr": float(lam_opt_psf * area),
            "expected_count_ge_snr10": float(lam_ge_10 * area),
        }

    return {
        "n_comparison_nights": n_nights,
        "total_searched_area_km2": float(total_area_km2),
        "mean_corridor_area_per_night_km2": float(total_area_km2 / max(n_nights, 1)),
        "exact_spot_recurrence_ge8sig": n_spot_hits,
        "total_sources_ge_target_snr": int(n_ge_snr),
        "total_sources_optical_psf_ge_target_snr": int(n_opt_psf_ge_snr),
        "total_sources_ge_snr10": int(n_ge_10),
        "total_sources_power_matched": int(n_power_matched),
        "lambda_ge_target_snr_per_10000km2": float(lam_ge_snr * 1e4),
        "lambda_optical_psf_per_10000km2": float(lam_opt_psf * 1e4),
        "lambda_ge_snr10_per_10000km2": float(lam_ge_10 * 1e4),
        "lambda_power_matched_per_10000km2": float(lam_pwr * 1e4),
        "p_lee": p_lee,
    }
