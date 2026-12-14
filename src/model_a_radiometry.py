#!/usr/bin/env python3
"""Model A: VIIRS DNB Radiometry, Optical Power Physics, PSF, Parallax & Thermal M-Bands.

Computes:
  - Exact candidate pixel (row, col), radiance (nW cm^-2 sr^-1), local annulus background & MAD noise, SNR
  - 3x3 aperture excess radiance and PSF wing fraction f_wing (cosmic-ray vs optical point source)
  - QF_DNB bitmask check
  - Exact local ground pixel area A_ground from VNP03DNB lat/lon grid
  - Exact 38,000 ft (11.58 km) viewing-ray parallax shift (dlat, dlon) from sensor_zenith & sensor_azimuth
  - Exact physical radiant intensity I_src (W/sr) and upward-hemisphere optical power P_opt_2pi (W)
    for both aircraft altitude (tau_atm ~ 0.96) and sea-surface boat (tau_atm ~ 0.83)
  - 6 Thermal M-bands (M11-M16) brightness temperatures / radiances from VNP02MOD/VNP03MOD
"""

import math
import pathlib
import numpy as np
import netCDF4 as nc

R_EARTH_KM = 6371.0088
FT_TO_KM = 0.0003048


def haversine_km(lat1, lon1, lat2, lon2):
    p1 = np.deg2rad(lat1)
    p2 = np.deg2rad(lat2)
    dp = np.deg2rad(lat2 - lat1)
    dl = np.deg2rad(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * R_EARTH_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def compute_parallax_shift(lat_ground, lon_ground, alt_ft, sensor_zenith_deg, sensor_azimuth_deg):
    """Compute true aircraft (lat, lon) from ellipsoid-projected ground pixel (lat_ground, lon_ground).

    In VIIRS VNP03DNB, sensor_azimuth is the azimuth angle from ground target TOWARD the satellite
    (degrees clockwise from North), and sensor_zenith is angle from local zenith to satellite.
    A line of sight from satellite to an aircraft at altitude h intersects the ellipsoid BEYOND the
    aircraft (away from the satellite) by d = h * tan(theta_v).
    Therefore, the true aircraft sub-point is shifted TOWARD the satellite (along sensor_azimuth)
    by distance d = h * tan(theta_v) from the ground-projected pixel!
    """
    h_km = alt_ft * FT_TO_KM
    d_km = h_km * math.tan(math.radians(sensor_zenith_deg))
    az_rad = math.radians(sensor_azimuth_deg)
    d_north_km = d_km * math.cos(az_rad)
    d_east_km = d_km * math.sin(az_rad)
    dlat = math.degrees(d_north_km / R_EARTH_KM)
    dlon = math.degrees(d_east_km / (R_EARTH_KM * math.cos(math.radians(lat_ground))))
    return {
        "alt_ft": alt_ft,
        "parallax_km": d_km,
        "parallax_nm": d_km / 1.852,
        "dlat_deg": dlat,
        "dlon_deg": dlon,
        "lat_aircraft": lat_ground + dlat,
        "lon_aircraft": lon_ground + dlon,
    }


def compute_optical_power(
    excess_rad_nw_cm2_sr,
    pixel_area_m2,
    sensor_zenith_deg,
    tau0_surface=0.15,
    tau0_aircraft=0.03,
):
    """Convert band-integrated excess DNB radiance (nW cm^-2 sr^-1) to radiant intensity (W/sr)
    and upward-hemisphere (2*pi sr) optical power (W) in 0.5-0.9 um.

    Exact derivation:
      A_perp_cm2 = A_ground_cm2 * cos(theta_v)
      I_obs (W/sr) = (excess_rad * 1e-9 W cm^-2 sr^-1) * A_perp_cm2
      I_src (W/sr) = I_obs / tau_atm(theta_v)
      P_opt_2pi (W) = 2 * pi * I_src
    """
    cos_v = math.cos(math.radians(sensor_zenith_deg))
    a_ground_cm2 = pixel_area_m2 * 1e4
    a_perp_cm2 = a_ground_cm2 * cos_v
    i_obs_w_sr = (excess_rad_nw_cm2_sr * 1e-9) * a_perp_cm2

    tau_surf = math.exp(-tau0_surface / max(cos_v, 0.1))
    tau_ac = math.exp(-tau0_aircraft / max(cos_v, 0.1))

    i_src_ac = i_obs_w_sr / tau_ac
    i_src_surf = i_obs_w_sr / tau_surf
    return {
        "pixel_area_m2": float(pixel_area_m2),
        "a_perp_cm2": float(a_perp_cm2),
        "cos_vza": float(cos_v),
        "tau_atm_aircraft": float(tau_ac),
        "tau_atm_surface": float(tau_surf),
        "I_obs_W_sr": float(i_obs_w_sr),
        "I_src_aircraft_W_sr": float(i_src_ac),
        "P_opt_2pi_aircraft_W": float(2.0 * math.pi * i_src_ac),
        "I_src_surface_W_sr": float(i_src_surf),
        "P_opt_2pi_surface_W": float(2.0 * math.pi * i_src_surf),
    }


def classify_dnb_source(snr, p_opt_ac_w, f_wing_raw, qf_dnb, max_nbr4_snr=None):
    """Pre-registered Model A physical classifier (with Rule-4 cosmic-ray wing fix).

    Uses unclipped f_wing_raw (expectation 0.0 for single-pixel cosmic ray, ~0.3-0.6 for optical PSF)
    and optional max_nbr4_snr check so positive background noise halves cannot masquerade as PSF wings.
    """
    if qf_dnb != 0:
        return "ARTIFACT_QF_FLAGGED"
    if snr < 6.0:
        return "NOISE_BELOW_THRESHOLD"
    if snr >= 8.0 and (f_wing_raw < 0.12 or (max_nbr4_snr is not None and max_nbr4_snr < 2.2 and f_wing_raw < 0.20)):
        return "COSMIC_RAY_SINGLE_PIXEL"
    if p_opt_ac_w > 1000.0:
        return "FISHING_BOAT_HIGH_POWER"
    if 15.0 <= p_opt_ac_w <= 500.0:
        return "AIRCRAFT_POWER_REGIME"
    if 500.0 < p_opt_ac_w <= 1000.0:
        return "AMBIGUOUS_SMALL_BOAT_OR_BRIGHT_AC"
    return "FAINT_SUB_AIRCRAFT"


def inspect_dnb_patch(dnb_path, geo_path, target_lat, target_lon, search_radius_km=20.0):
    """Load VIIRS VNP02DNB + VNP03DNB and analyze target pixel and ±search_radius_km box."""
    with nc.Dataset(geo_path) as gds:
        g = gds.groups["geolocation_data"]
        lat = np.array(g.variables["latitude"][:], dtype=np.float64)
        lon = np.array(g.variables["longitude"][:], dtype=np.float64)
        sza = np.array(g.variables["sensor_zenith"][:], dtype=np.float64)
        saz = np.array(g.variables["sensor_azimuth"][:], dtype=np.float64)
        sol_z = np.array(g.variables["solar_zenith"][:], dtype=np.float64)
        lun_z = np.array(g.variables["lunar_zenith"][:], dtype=np.float64)
        # Scan mid time if available
        scan_mid = None
        if "scan_line_attributes" in gds.groups:
            sla = gds.groups["scan_line_attributes"]
            if "scan_start_time" in sla.variables:
                scan_mid = np.array(sla.variables["scan_start_time"][:], dtype=np.float64)

    with nc.Dataset(dnb_path) as dds:
        o = dds.groups["observation_data"]
        dnb_var = o.variables["DNB_observations"]
        units = getattr(dnb_var, "units", "unknown")
        # Convert W cm^-2 sr^-1 -> nW cm^-2 sr^-1
        rad_nw = np.array(dnb_var[:], dtype=np.float64) * 1e9
        qf = np.array(o.variables["DNB_quality_flags"][:], dtype=np.int64)

    # Find nearest pixel to target_lat, target_lon
    dist_km = haversine_km(lat, lon, target_lat, target_lon)
    r0, c0 = np.unravel_index(np.nanargmin(dist_km), dist_km.shape)
    min_dist_km = float(dist_km[r0, c0])

    # Extract 41x41 box (~30 km x 30 km) around (r0, c0)
    H, W = rad_nw.shape
    r1, r2 = max(0, r0 - 25), min(H, r0 + 26)
    c1, c2 = max(0, c0 - 25), min(W, c0 + 26)
    sub_rad = rad_nw[r1:r2, c1:c2]
    sub_qf = qf[r1:r2, c1:c2]
    sub_dist = dist_km[r1:r2, c1:c2]
    sub_lat = lat[r1:r2, c1:c2]
    sub_lon = lon[r1:r2, c1:c2]

    # Compute local background & robust noise from valid pixels in box (excluding > 5 sigma outliers)
    valid = np.isfinite(sub_rad) & (sub_qf == 0)
    vals = sub_rad[valid]
    med0 = float(np.median(vals))
    mad0 = float(np.median(np.abs(vals - med0)))
    sig0 = max(1.4826 * mad0, 1e-6)
    clean = vals[np.abs(vals - med0) < 5.0 * sig0]
    mu_bg = float(np.median(clean))
    sig_bg = max(1.4826 * float(np.median(np.abs(clean - mu_bg))), 1e-6)

    # Search for brightest pixel within search_radius_km
    in_search = (sub_dist <= search_radius_km) & np.isfinite(sub_rad)
    masked_rad = np.where(in_search, sub_rad, -np.inf)
    pr_local, pc_local = np.unravel_index(np.argmax(masked_rad), masked_rad.shape)
    pr, pc = r1 + pr_local, c1 + pc_local

    # Also list top 5 brightest pixels in search_radius_km
    flat_idx = np.argsort(masked_rad.ravel())[::-1][:5]
    top5 = []
    for idx in flat_idx:
        lr, lc = np.unravel_index(idx, masked_rad.shape)
        if not np.isfinite(masked_rad[lr, lc]) or masked_rad[lr, lc] == -np.inf:
            continue
        top5.append(
            {
                "row": int(r1 + lr),
                "col": int(c1 + lc),
                "lat": float(sub_lat[lr, lc]),
                "lon": float(sub_lon[lr, lc]),
                "dist_to_claim_km": float(sub_dist[lr, lc]),
                "rad_nw": float(sub_rad[lr, lc]),
                "snr": float((sub_rad[lr, lc] - mu_bg) / sig_bg),
                "qf": int(sub_qf[lr, lc]),
            }
        )

    # Analyze the brightest pixel (pr, pc) in detail
    # Local annulus [3, 12] around (pr, pc)
    yy, xx = np.ogrid[r1:r2, c1:c2]
    rr_pix = np.sqrt((yy - pr) ** 2 + (xx - pc) ** 2)
    ann_mask = (rr_pix >= 3.0) & (rr_pix <= 12.0) & np.isfinite(sub_rad) & (sub_qf == 0)
    ann_vals = sub_rad[ann_mask]
    ann_med = float(np.median(ann_vals))
    ann_sig = max(1.4826 * float(np.median(np.abs(ann_vals - ann_med))), 1e-6)
    ann_clean = ann_vals[np.abs(ann_vals - ann_med) < 5.0 * ann_sig]
    bg_mu = float(np.median(ann_clean))
    bg_sig = max(1.4826 * float(np.median(np.abs(ann_clean - bg_mu))), 1e-6)

    # 3x3 patch around peak
    patch_3x3 = rad_nw[pr - 1 : pr + 2, pc - 1 : pc + 2]
    excess_3x3 = patch_3x3 - bg_mu
    peak_rad = float(rad_nw[pr, pc])
    peak_excess = peak_rad - bg_mu
    peak_snr = peak_excess / bg_sig
    # Positive excess in 3x3 (to avoid negative noise diluting wing fraction)
    pos_3x3 = np.clip(excess_3x3, 0.0, None)
    sum_excess_3x3 = float(np.sum(excess_3x3))
    sum_pos_3x3 = float(np.sum(pos_3x3))
    # Wing fraction (both raw and positive-clipped)
    f_wing_raw = (sum_excess_3x3 - peak_excess) / max(sum_excess_3x3, 1e-9)
    f_wing_pos = (sum_pos_3x3 - peak_excess) / max(sum_pos_3x3, 1e-9)
    # 4-connected neighbor max SNR
    nbr4 = np.array([excess_3x3[0, 1], excess_3x3[2, 1], excess_3x3[1, 0], excess_3x3[1, 2]])
    nbr4_snr = nbr4 / bg_sig

    # Exact local pixel area from neighboring pixel coordinates
    d_along_m = 1000.0 * 0.5 * haversine_km(lat[pr - 1, pc], lon[pr - 1, pc], lat[pr + 1, pc], lon[pr + 1, pc])
    d_across_m = 1000.0 * 0.5 * haversine_km(lat[pr, pc - 1], lon[pr, pc - 1], lat[pr, pc + 1], lon[pr, pc + 1])
    pix_area_m2 = d_along_m * d_across_m

    vza = float(sza[pr, pc])
    vaz = float(saz[pr, pc])
    power_peak = compute_optical_power(peak_excess, pix_area_m2, vza)
    power_3x3 = compute_optical_power(sum_excess_3x3, pix_area_m2, vza)
    parallax_38k = compute_parallax_shift(float(lat[pr, pc]), float(lon[pr, pc]), 38000.0, vza, vaz)
    parallax_35k = compute_parallax_shift(float(lat[pr, pc]), float(lon[pr, pc]), 35000.0, vza, vaz)
    parallax_40k = compute_parallax_shift(float(lat[pr, pc]), float(lon[pr, pc]), 40000.0, vza, vaz)

    # Scan time (TAI93 seconds since 1993-01-01 00:00:00 -> UTC)
    scan_idx = pr // 16
    tai93 = float(scan_mid[scan_idx]) if (scan_mid is not None and scan_idx < len(scan_mid)) else None

    cls = classify_dnb_source(
        peak_snr,
        power_3x3["P_opt_2pi_aircraft_W"],
        f_wing_raw,
        int(qf[pr, pc]),
        max_nbr4_snr=float(np.max(nbr4_snr)),
    )

    return {
        "units": units,
        "claim_nearest_pixel": {
            "row": int(r0),
            "col": int(c0),
            "lat": float(lat[r0, c0]),
            "lon": float(lon[r0, c0]),
            "dist_km": min_dist_km,
            "rad_nw": float(rad_nw[r0, c0]),
            "snr": float((rad_nw[r0, c0] - bg_mu) / bg_sig),
            "qf": int(qf[r0, c0]),
        },
        "peak_pixel": {
            "row": int(pr),
            "col": int(pc),
            "lat": float(lat[pr, pc]),
            "lon": float(lon[pr, pc]),
            "dist_to_claim_km": float(dist_km[pr, pc]),
            "rad_nw": peak_rad,
            "bg_mu_nw": bg_mu,
            "bg_sig_nw": bg_sig,
            "excess_peak_nw": peak_excess,
            "excess_3x3_nw": sum_excess_3x3,
            "snr": float(peak_snr),
            "qf_dnb": int(qf[pr, pc]),
            "f_wing_raw": float(f_wing_raw),
            "f_wing_pos": float(f_wing_pos),
            "nbr4_snr": [float(x) for x in nbr4_snr],
            "patch_3x3_nw": [[float(x) for x in row] for row in patch_3x3],
            "sensor_zenith_deg": vza,
            "sensor_azimuth_deg": vaz,
            "solar_zenith_deg": float(sol_z[pr, pc]),
            "lunar_zenith_deg": float(lun_z[pr, pc]),
            "d_along_m": float(d_along_m),
            "d_across_m": float(d_across_m),
            "pixel_area_m2": float(pix_area_m2),
            "scan_tai93_s": tai93,
        },
        "power_peak": power_peak,
        "power_3x3": power_3x3,
        "parallax_35k": parallax_35k,
        "parallax_38k": parallax_38k,
        "parallax_40k": parallax_40k,
        "top5_in_box": top5,
        "model_a_class": cls,
        "sub_rad_patch": rad_nw[pr - 15 : pr + 16, pc - 15 : pc + 16].tolist(),
        "sub_lat_patch": lat[pr - 15 : pr + 16, pc - 15 : pc + 16].tolist(),
        "sub_lon_patch": lon[pr - 15 : pr + 16, pc - 15 : pc + 16].tolist(),
    }


def inspect_mod_thermal(mod_path, geo_mod_path, target_lat, target_lon):
    """Extract 6 thermal/SWIR M-bands (M11-M16) at (target_lat, target_lon) from VNP02MOD + VNP03MOD."""
    with nc.Dataset(geo_mod_path) as gds:
        g = gds.groups["geolocation_data"]
        lat = np.array(g.variables["latitude"][:], dtype=np.float64)
        lon = np.array(g.variables["longitude"][:], dtype=np.float64)
    dist_km = haversine_km(lat, lon, target_lat, target_lon)
    r0, c0 = np.unravel_index(np.nanargmin(dist_km), dist_km.shape)

    out = {
        "row": int(r0),
        "col": int(c0),
        "lat": float(lat[r0, c0]),
        "lon": float(lon[r0, c0]),
        "dist_km": float(dist_km[r0, c0]),
        "bands": {},
    }
    with nc.Dataset(mod_path) as mds:
        o = mds.groups["observation_data"]
        for bname in ["M11", "M12", "M13", "M14", "M15", "M16"]:
            if bname not in o.variables:
                continue
            v = o.variables[bname]
            # Extract 11x11 local box
            patch = np.array(v[r0 - 5 : r0 + 6, c0 - 5 : c0 + 6], dtype=np.float64)
            # Check LUT for brightness temperature (M12-M16 in VNP02MOD have *_brightness_temperature_lut)
            lut_name = f"{bname}_brightness_temperature_lut"
            val_center = float(patch[5, 5])
            med_bg = float(np.nanmedian(patch))
            sig_bg = max(1.4826 * float(np.nanmedian(np.abs(patch - med_bg))), 1e-9)
            rec = {
                "center_raw": val_center,
                "bg_median": med_bg,
                "bg_mad_sig": sig_bg,
                "z_score": float((val_center - med_bg) / sig_bg),
                "units": getattr(v, "units", ""),
            }
            if lut_name in o.variables:
                lut = np.array(o.variables[lut_name][:], dtype=np.float64)
                # Raw unscaled integer index needed for LUT
                v.set_auto_maskandscale(False)
                raw_int = np.array(v[r0 - 5 : r0 + 6, c0 - 5 : c0 + 6], dtype=np.int64)
                valid_idx = (raw_int >= 0) & (raw_int < len(lut))
                tb_patch = np.where(valid_idx, lut[np.clip(raw_int, 0, len(lut) - 1)], np.nan)
                tb_c = float(tb_patch[5, 5])
                tb_bg = float(np.nanmedian(tb_patch))
                tb_sig = max(1.4826 * float(np.nanmedian(np.abs(tb_patch - tb_bg))), 1e-6)
                rec["bt_k"] = tb_c
                rec["bt_bg_k"] = tb_bg
                rec["bt_z"] = float((tb_c - tb_bg) / tb_sig)
            out["bands"][bname] = rec
    return out
