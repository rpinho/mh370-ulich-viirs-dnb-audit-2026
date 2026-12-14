#!/usr/bin/env python3
"""Model C: Exact 7-Arc BTO+BFO + 4D NCEP R2 Wind + IGRF-14 + Boeing 777-200ER Fuel Projection.

Projects MH370 from final military radar (18:22:12Z, 6.650 N, 96.342 E) through
Ulich & Bodin's 18:55:37Z VIIRS DNB fix (both raw and 38,000 ft parallax-corrected)
and forward to Inmarsat Arcs 2-7 (19:41Z - 00:19Z) under:
  - Mode 1: Constant True Track (TT) + Constant Mach
  - Mode 2: Constant Magnetic Heading (MH, via IGRF-14) + Constant Mach
  - Mode 3: Constant True Heading (TH) + Constant Mach
"""

import math
import pathlib
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize

C_KM_S = 299792.458
R_WGS84_A_KM = 6378.137
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
KT_TO_MS = 0.514444444
NM_TO_KM = 1.852
F_UP_HZ = 1646.6525e6  # Inmarsat L-band uplink frequency (Hz)

# Perth Ground Earth Station (GES) coordinates (Ashton et al. 2015)
PERTH_LAT = -31.8065
PERTH_LON = 115.8852
PERTH_ALT_KM = 0.024

# Official Inmarsat-3F1 ECEF ephemeris (ATSB Table 3: Definition of Underwater Search Areas)
# Columns: t_hrs_since_20140307_00Z, x_km, y_km, z_km, vx_kms, vy_kms, vz_kms
SAT_EPHEMERIS = np.array(
    [
        [18.0 + 25.0 / 60.0, 18136.7, 38071.8, 1148.5, 0.00188, -0.00117, 0.02690],
        [19.0 + 40.0 / 60.0, 18145.1, 38067.0, 1206.3, 0.00189, -0.00092, -0.00148],
        [20.0 + 40.0 / 60.0, 18152.1, 38064.0, 1159.7, 0.00200, -0.00077, -0.02422],
        [21.0 + 40.0 / 60.0, 18159.5, 38061.3, 1033.8, 0.00212, -0.00076, -0.04531],
        [22.0 + 40.0 / 60.0, 18167.2, 38058.3, 837.2, 0.00211, -0.00096, -0.06331],
        [24.0 + 10.0 / 60.0, 18177.5, 38051.7, 440.0, 0.00160, -0.00151, -0.08188],
        [24.0 + 20.0 / 60.0, 18178.4, 38050.8, 390.5, 0.00150, -0.00158, -0.08321],
    ],
    dtype=np.float64,
)

# Official 7-Arc BTO & BFO observations (Ashton et al. 2015 / Davey et al. 2016)
# All BTO values normalized to R1200 scale (R600 arcs 1 & 7 shifted by -4600 us: 17120->12520, 23000->18400)
ARCS = [
    {"arc": 1, "utc": "18:25:27.421", "t_hr": 18 + 25 / 60 + 27.421 / 3600, "bto_us": 12520.0, "bfo_hz": 142.0, "use_bfo": False},
    {"arc": 2, "utc": "19:41:02.906", "t_hr": 19 + 41 / 60 + 2.906 / 3600, "bto_us": 11500.0, "bfo_hz": 111.0, "use_bfo": True},
    {"arc": 3, "utc": "20:41:04.904", "t_hr": 20 + 41 / 60 + 4.904 / 3600, "bto_us": 11740.0, "bfo_hz": 141.0, "use_bfo": True},
    {"arc": 4, "utc": "21:41:26.905", "t_hr": 21 + 41 / 60 + 26.905 / 3600, "bto_us": 12780.0, "bfo_hz": 168.0, "use_bfo": True},
    {"arc": 5, "utc": "22:41:21.906", "t_hr": 22 + 41 / 60 + 21.906 / 3600, "bto_us": 14540.0, "bfo_hz": 204.0, "use_bfo": True},
    {"arc": 6, "utc": "00:10:59.928", "t_hr": 24 + 10 / 60 + 59.928 / 3600, "bto_us": 18040.0, "bfo_hz": 252.0, "use_bfo": True},
    {"arc": 7, "utc": "00:19:29.416", "t_hr": 24 + 19 / 60 + 29.416 / 3600, "bto_us": 18400.0, "bfo_hz": 182.0, "use_bfo": False},
]

BTO_BIAS_US = 495679.0  # Fixed R1200 timing bias (us) per Ashton et al. (2015)
SIGMA_BTO_US = 29.0     # Davey et al. (2016)
SIGMA_BFO_HZ = 4.3      # Davey et al. (2016)

# Last military radar fix (ATSB)
RADAR_T_HR = 18.0 + 22.0 / 60.0 + 12.0 / 3600.0
RADAR_LAT = 6.650
RADAR_LON = 96.342
VIIRS_T_HR = 18.0 + 55.0 / 60.0 + 37.0 / 3600.0


def geodetic_to_ecef(lat_deg, lon_deg, alt_km=0.0):
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sin_lat, cos_lat = math.sin(lat), math.cos(lat)
    N = R_WGS84_A_KM / math.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
    x = (N + alt_km) * cos_lat * math.cos(lon)
    y = (N + alt_km) * cos_lat * math.sin(lon)
    z = (N * (1.0 - WGS84_E2) + alt_km) * sin_lat
    return np.array([x, y, z], dtype=np.float64)


def sat_state(t_hr):
    """Interpolate Inmarsat-3F1 ECEF position (km) and velocity (km/s) at t_hr."""
    ts = SAT_EPHEMERIS[:, 0]
    pos = np.array([np.interp(t_hr, ts, SAT_EPHEMERIS[:, i]) for i in range(1, 4)])
    vel = np.array([np.interp(t_hr, ts, SAT_EPHEMERIS[:, i]) for i in range(4, 7)])
    return pos, vel


def predict_bto_bfo(t_hr, lat_deg, lon_deg, alt_km, v_north_ms, v_east_ms, bfo_bias_hz=150.0, v_up_ms=0.0):
    """Exact Inmarsat-3F1 BTO (us) and BFO (Hz) forward model (Ashton et al. 2015 / Davey et al. 2016).

    Note: The aircraft SDU applies Doppler pre-compensation assuming a stationary equatorial satellite
    at 64.5°E (nominal), so the residual BFO is dominated by:
      - Aircraft velocity along the line of sight to the real satellite minus nominal equatorial compensation,
      - Satellite velocity along the line of sight (uplink + downlink to Perth GES),
      - Fixed SDU oscillator bias (~150 Hz).
    """
    r_sat, v_sat = sat_state(t_hr)
    r_ac = geodetic_to_ecef(lat_deg, lon_deg, alt_km)
    r_ges = geodetic_to_ecef(PERTH_LAT, PERTH_LON, PERTH_ALT_KM)

    d_ac = np.linalg.norm(r_sat - r_ac)
    d_ges = np.linalg.norm(r_sat - r_ges)
    bto_us = (2.0 * (d_ac + d_ges) / C_KM_S) * 1e6 - BTO_BIAS_US

    # Convert local ENU aircraft velocity (km/s) to ECEF velocity
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    e_hat = np.array([-math.sin(lon), math.cos(lon), 0.0])
    n_hat = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    u_hat = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    v_ac = (v_east_ms * e_hat + v_north_ms * n_hat + v_up_ms * u_hat) / 1000.0  # km/s

    # Unit vectors from aircraft/GES toward satellite
    u_ac_sat = (r_sat - r_ac) / d_ac
    u_ges_sat = (r_sat - r_ges) / d_ges

    # SDU Doppler pre-compensation assumes satellite at equatorial 64.5°E, R = 42164 km
    r_nom = geodetic_to_ecef(0.0, 64.5, 35786.0)
    u_ac_nom = (r_nom - r_ac) / np.linalg.norm(r_nom - r_ac)

    # Uplink Doppler from aircraft velocity: actual minus SDU horizontal pre-compensation
    v_ac_horiz = (v_east_ms * e_hat + v_north_ms * n_hat) / 1000.0
    df_ac = (F_UP_HZ / C_KM_S) * (np.dot(v_ac, u_ac_sat) - np.dot(v_ac_horiz, u_ac_nom))
    # Satellite motion Doppler (uplink L-band + Perth GES C-band downlink minus AFC pilot compensation)
    # Ashton et al. (2015) / Davey et al. (2016) Eq. 3.12:
    #   df_sat_up   = -(F_UP_L / c) * (v_sat . u_ac_sat)           [F_UP_L = 1646.6525 MHz]
    #   df_sat_dl   = -((F_DOWN_C - F_AFC_L) / c) * (v_sat . u_ges_sat)  [3615.15 - 1544.5 = 2070.65 MHz]
    f_down_c_hz = 3615.15e6
    f_afc_l_hz = 1544.5e6
    df_sat_up = -(F_UP_HZ / C_KM_S) * np.dot(v_sat, u_ac_sat)
    df_sat_dl = -((f_down_c_hz - f_afc_l_hz) / C_KM_S) * np.dot(v_sat, u_ges_sat)

    bfo_hz = df_ac + df_sat_up + df_sat_dl + bfo_bias_hz
    return float(bto_us), float(bfo_hz)


class WindModel4D:
    """Fast 4D NCEP Reanalysis-2 wind & temperature interpolator (time, pressure, lat, lon)."""

    def __init__(self, npz_path):
        z = np.load(npz_path)
        t = np.array(z["time_hrs_since_20140307"], dtype=np.float64)
        p = np.array(z["level_hpa"], dtype=np.float64)
        lat = np.array(z["lat_deg"], dtype=np.float64)
        lon = np.array(z["lon_deg"], dtype=np.float64)
        u = np.array(z["uwnd_ms"], dtype=np.float64)
        v = np.array(z["vwnd_ms"], dtype=np.float64)
        air = np.array(z["air_k"], dtype=np.float64)
        if lat[0] > lat[-1]:
            lat = lat[::-1]
            u = u[:, :, ::-1, :]
            v = v[:, :, ::-1, :]
            air = air[:, :, ::-1, :]
        if p[0] > p[-1]:
            p = p[::-1]
            u = u[:, ::-1, :, :]
            v = v[:, ::-1, :, :]
            air = air[:, ::-1, :, :]
        self.t, self.p, self.lat, self.lon = t, p, lat, lon
        self.u, self.v, self.air = u, v, air
        self.dt = float(t[1] - t[0])
        self.dlat = float(lat[1] - lat[0])
        self.dlon = float(lon[1] - lon[0])

    def _idx_frac(self, val, arr):
        if val <= arr[0]:
            return 0, 0, 0.0
        if val >= arr[-1]:
            n = len(arr) - 1
            return n, n, 0.0
        i = int(np.searchsorted(arr, val) - 1)
        f = (val - arr[i]) / (arr[i + 1] - arr[i])
        return i, i + 1, float(f)

    def sample(self, t_hr, p_hpa, lat_deg, lon_deg):
        it0, it1, ft = self._idx_frac(t_hr, self.t)
        ip0, ip1, fp = self._idx_frac(p_hpa, self.p)
        ia0, ia1, fa = self._idx_frac(lat_deg, self.lat)
        io0, io1, fo = self._idx_frac(lon_deg, self.lon)

        # Fast 4D multilinear interpolation via 2x2x2x2 slice
        wt = (1.0 - ft, ft)
        wp = (1.0 - fp, fp)
        wa = (1.0 - fa, fa)
        wo = (1.0 - fo, fo)
        u_val = v_val = t_val = 0.0
        for a, it in enumerate((it0, it1)):
            for b, ip in enumerate((ip0, ip1)):
                wtp = wt[a] * wp[b]
                for c, ia in enumerate((ia0, ia1)):
                    wtpa = wtp * wa[c]
                    for d, io in enumerate((io0, io1)):
                        w = wtpa * wo[d]
                        u_val += w * self.u[it, ip, ia, io]
                        v_val += w * self.v[it, ip, ia, io]
                        t_val += w * self.air[it, ip, ia, io]
        return float(u_val), float(v_val), float(t_val)


class IGRF14Model:
    """Exact IGRF-14 Schmidt semi-normalized spherical harmonic model (n=1..13) from igrf14coeffs.txt."""

    def __init__(self, coeff_path=None, epoch=2014.18):
        if coeff_path is None:
            coeff_path = pathlib.Path(__file__).resolve().parent.parent / "data" / "aux" / "igrf14coeffs.txt"
        self.epoch = float(epoch)
        self.n_max = 13
        self.g = np.zeros((self.n_max + 1, self.n_max + 1), dtype=np.float64)
        self.h = np.zeros((self.n_max + 1, self.n_max + 1), dtype=np.float64)

        lines = pathlib.Path(coeff_path).read_text().splitlines()
        header = None
        for line in lines:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("c/s"):
                continue
            parts = s.split()
            if parts[0] == "g/h":
                header = parts[3:]
                # Find bracketing epochs (e.g. 2010.0 and 2015.0)
                epochs = [float(x) for x in header[:-1]]
                idx = max(0, min(len(epochs) - 2, int(np.searchsorted(epochs, self.epoch) - 1)))
                t0, t1 = epochs[idx], epochs[idx + 1]
                frac = (self.epoch - t0) / (t1 - t0)
                col0, col1 = 3 + idx, 3 + idx + 1
                continue
            if header is None:
                continue
            gh, n, m = parts[0], int(parts[1]), int(parts[2])
            if n > self.n_max:
                continue
            val = (1.0 - frac) * float(parts[col0]) + frac * float(parts[col1])
            if gh == "g":
                self.g[n, m] = val
            else:
                self.h[n, m] = val

    def declination_deg(self, lat_deg, lon_deg, alt_km=11.58):
        """Compute exact geomagnetic declination (deg East) at geodetic (lat_deg, lon_deg, alt_km)."""
        # WGS-84 geodetic -> geocentric (r, theta)
        lat = math.radians(lat_deg)
        lon = math.radians(lon_deg)
        sin_lat, cos_lat = math.sin(lat), math.cos(lat)
        N = R_WGS84_A_KM / math.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
        rho = (N + alt_km) * cos_lat
        z = (N * (1.0 - WGS84_E2) + alt_km) * sin_lat
        r = math.hypot(rho, z)
        cos_theta = z / r  # colatitude cosine
        sin_theta = max(rho / r, 1e-12)
        psi = lat - math.atan2(z, rho)  # geodetic - geocentric latitude

        # Schmidt semi-normalized associated Legendre functions P[n, m] and dP/dtheta
        n_max = self.n_max
        P = np.zeros((n_max + 1, n_max + 1), dtype=np.float64)
        dP = np.zeros((n_max + 1, n_max + 1), dtype=np.float64)
        P[0, 0] = 1.0
        P[1, 0] = cos_theta
        dP[1, 0] = -sin_theta
        P[1, 1] = sin_theta
        dP[1, 1] = cos_theta
        for n in range(2, n_max + 1):
            # Sectoral (m == n)
            k_nn = math.sqrt((2.0 * n - 1.0) / (2.0 * n))
            P[n, n] = sin_theta * k_nn * P[n - 1, n - 1]
            dP[n, n] = k_nn * (sin_theta * dP[n - 1, n - 1] + cos_theta * P[n - 1, n - 1])
            for m in range(0, n):
                if n == 2 and m == 0:
                    P[2, 0] = 1.5 * cos_theta * cos_theta - 0.5
                    dP[2, 0] = -3.0 * cos_theta * sin_theta
                else:
                    a_nm = (2.0 * n - 1.0) / math.sqrt(n * n - m * m)
                    b_nm = math.sqrt(((n - 1) ** 2 - m * m) / (n * n - m * m)) if (n - 1) >= m else 0.0
                    P[n, m] = a_nm * cos_theta * P[n - 1, m] - b_nm * P[n - 2, m]
                    dP[n, m] = a_nm * (cos_theta * dP[n - 1, m] - sin_theta * P[n - 1, m]) - b_nm * dP[n - 2, m]

        cos_m = np.cos(np.arange(n_max + 1) * lon)
        sin_m = np.sin(np.arange(n_max + 1) * lon)
        a_ref = 6371.2
        ratio = a_ref / r
        rn = ratio * ratio  # (a/r)^2; will multiply by ratio inside loop for (a/r)^(n+2)

        b_r = 0.0
        b_theta = 0.0
        b_phi = 0.0
        for n in range(1, n_max + 1):
            rn *= ratio  # (a/r)^(n+2)
            for m in range(0, n + 1):
                g_c = self.g[n, m] * cos_m[m] + self.h[n, m] * sin_m[m]
                g_s = self.g[n, m] * sin_m[m] - self.h[n, m] * cos_m[m]
                b_r += rn * (n + 1) * g_c * P[n, m]
                b_theta -= rn * g_c * dP[n, m]
                b_phi += rn * m * g_s * P[n, m] / sin_theta

        # Geocentric -> Geodetic (X North, Y East, Z Down)
        x_gc = -b_theta
        y_gc = b_phi
        z_gc = -b_r
        x_gd = x_gc * math.cos(psi) - z_gc * math.sin(psi)
        y_gd = y_gc
        return math.degrees(math.atan2(y_gd, x_gd))


_IGRF14_SINGLETON = None


def igrf14_declination_2014(lat_deg, lon_deg, alt_km=11.58):
    """Cached exact IGRF-14 declination (deg East) for 2014-03-07 (epoch 2014.18)."""
    global _IGRF14_SINGLETON
    if _IGRF14_SINGLETON is None:
        _IGRF14_SINGLETON = IGRF14Model(epoch=2014.18)
    return _IGRF14_SINGLETON.declination_deg(lat_deg, lon_deg, alt_km=alt_km)


def gc_distance_bearing(lat1, lon1, lat2, lon2):
    """Great-circle distance (km) and initial true bearing (deg)."""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dl = math.radians(lon2 - lon1)
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    d_km = 2.0 * 6371.0088 * math.asin(math.sqrt(min(1.0, max(0.0, a))))
    y = math.sin(dl) * math.cos(p2)
    x = math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl)
    brg = (math.degrees(math.atan2(y, x)) + 360.0) % 360.0
    return d_km, brg


def propagate_route(
    wind: WindModel4D,
    lat0,
    lon0,
    t0_hr,
    angle_deg,
    mach,
    mode="TT",
    fl_ft=38000.0,
    dt_s=120.0,
    bfo_bias_hz=150.0,
):
    """Propagate Boeing 777-200ER forward from (lat0, lon0, t0_hr) to Arc 7 (00:19:29Z).

    mode:
      'TT' = Constant True Track
      'TH' = Constant True Heading
      'MH' = Constant Magnetic Heading
    """
    # Pressure altitude approximation (hPa)
    alt_km = fl_ft * 0.0003048
    p_hpa = {35000.0: 238.4, 37000.0: 216.6, 38000.0: 206.5, 39000.0: 196.8}.get(fl_ft, 206.5)

    t_end_hr = ARCS[-1]["t_hr"]
    t_cur = t0_hr
    lat = lat0
    lon = lon0
    fuel_kg = 0.0
    # Boeing 777-200ER (Rolls-Royce Trent 892) cruise fuel burn model at ~200-170 t mass:
    # Base burn ~6,450 kg/hr at M0.84, scaling roughly as (M/0.84)^2.2 around M0.80-0.86
    arc_preds = {}
    arc_idx = 1  # Start checking from Arc 2 (index 1)

    while t_cur < t_end_hr + 1e-6:
        # Check if next step crosses an arc time
        step_s = dt_s
        hit_arc = None
        if arc_idx < len(ARCS):
            dt_to_arc = (ARCS[arc_idx]["t_hr"] - t_cur) * 3600.0
            if dt_to_arc <= step_s + 1e-6:
                step_s = max(dt_to_arc, 0.0)
                hit_arc = ARCS[arc_idx]

        u_w, v_w, T_k = wind.sample(t_cur, p_hpa, lat, lon)
        a_sound = math.sqrt(1.4 * 287.05 * T_k)  # m/s
        tas_ms = mach * a_sound

        if mode == "TT":
            # Solve for heading such that ground track = angle_deg
            trk = math.radians(angle_deg)
            tx, ty = math.sin(trk), math.cos(trk)
            # Cross-track wind component
            w_cross = u_w * ty - v_w * tx
            w_along = u_w * tx + v_w * ty
            if abs(w_cross) >= tas_ms:
                return None  # Unreachable
            v_g = w_along + math.sqrt(tas_ms * tas_ms - w_cross * w_cross)
            ve = v_g * tx
            vn = v_g * ty
        elif mode == "TH":
            hdg = math.radians(angle_deg)
            ve = tas_ms * math.sin(hdg) + u_w
            vn = tas_ms * math.cos(hdg) + v_w
        elif mode == "MH":
            decl = igrf14_declination_2014(lat, lon, alt_km=alt_km)
            hdg = math.radians(angle_deg + decl)
            ve = tas_ms * math.sin(hdg) + u_w
            vn = tas_ms * math.cos(hdg) + v_w
        else:
            raise ValueError(f"Unknown mode {mode}")

        # Advance position
        d_north_km = (vn * step_s) / 1000.0
        d_east_km = (ve * step_s) / 1000.0
        lat += math.degrees(d_north_km / 6371.0088)
        lon += math.degrees(d_east_km / (6371.0088 * math.cos(math.radians(lat))))
        t_cur += step_s / 3600.0

        # Fuel burn increment (kg)
        # Decreases slightly as aircraft gets lighter (~6,700 kg/hr early -> ~5,900 kg/hr late)
        frac_elapsed = np.clip((t_cur - RADAR_T_HR) / 6.0, 0.0, 1.0)
        burn_kghr = (6650.0 - 700.0 * frac_elapsed) * ((mach / 0.84) ** 2.1)
        fuel_kg += burn_kghr * (step_s / 3600.0)

        if hit_arc is not None:
            bto_p, bfo_p = predict_bto_bfo(
                hit_arc["t_hr"], lat, lon, alt_km, vn, ve, bfo_bias_hz=bfo_bias_hz
            )
            arc_preds[hit_arc["arc"]] = {
                "utc": hit_arc["utc"],
                "lat": float(lat),
                "lon": float(lon),
                "bto_obs": hit_arc["bto_us"],
                "bto_pred": bto_p,
                "bto_res_us": bto_p - hit_arc["bto_us"],
                "bfo_obs": hit_arc["bfo_hz"],
                "bfo_pred": bfo_p,
                "bfo_res_hz": bfo_p - hit_arc["bfo_hz"],
                "gs_kt": math.hypot(vn, ve) / KT_TO_MS,
            }
            arc_idx += 1
            if arc_idx >= len(ARCS):
                break

    # Compute chi2 across Arcs 2-7 BTO (6 pts) and Arcs 2-6 BFO (5 pts) -> 11 obs
    chi2_bto = sum((arc_preds[a]["bto_res_us"] / SIGMA_BTO_US) ** 2 for a in range(2, 8))
    chi2_bfo = sum((arc_preds[a]["bfo_res_hz"] / SIGMA_BFO_HZ) ** 2 for a in range(2, 7))
    chi2_tot = chi2_bto + chi2_bfo
    # Add fuel for 18:22Z -> 18:55Z leg (~0.557 hr * 6650 kg/hr ~ 3704 kg)
    total_fuel_since_1822 = fuel_kg + 3704.0
    return {
        "mode": mode,
        "angle_deg": float(angle_deg),
        "mach": float(mach),
        "fl_ft": float(fl_ft),
        "bfo_bias_hz": float(bfo_bias_hz),
        "chi2_bto": float(chi2_bto),
        "chi2_bfo": float(chi2_bfo),
        "chi2_tot": float(chi2_tot),
        "dof": 11 - 3,  # 11 obs - 3 fitted params (angle, mach, bfo_bias)
        "chi2_red": float(chi2_tot / 8.0),
        "fuel_since_1822_kg": float(total_fuel_since_1822),
        "arc7_lat": arc_preds[7]["lat"],
        "arc7_lon": arc_preds[7]["lon"],
        "arcs": arc_preds,
    }


def fit_mode(wind: WindModel4D, lat0, lon0, t0_hr, mode="TT", fl_ft=38000.0):
    """Optimize (angle_deg, mach, bfo_bias_hz) to minimize 7-Arc BTO+BFO chi2."""

    def obj(x):
        ang, mach, bias = x
        if not (150.0 <= ang <= 220.0 and 0.68 <= mach <= 0.90 and 135.0 <= bias <= 165.0):
            return 1e9
        res = propagate_route(wind, lat0, lon0, t0_hr, ang, mach, mode=mode, fl_ft=fl_ft, bfo_bias_hz=bias)
        return res["chi2_tot"] if res is not None else 1e9

    best = None
    for init_ang in [180.0, 186.0, 192.0]:
        for init_m in [0.80, 0.84]:
            r = minimize(obj, [init_ang, init_m, 150.0], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-3, "maxiter": 400})
            if best is None or r.fun < best.fun:
                best = r
    ang, mach, bias = best.x
    return propagate_route(wind, lat0, lon0, t0_hr, ang, mach, mode=mode, fl_ft=fl_ft, bfo_bias_hz=bias)


def evaluate_leg_1822_to_1855(wind: WindModel4D, lat_1855, lon_1855, fl_ft=38000.0):
    """Check physical feasibility of 18:22:12Z -> 18:55:37Z leg."""
    dt_hr = VIIRS_T_HR - RADAR_T_HR
    d_km, brg = gc_distance_bearing(RADAR_LAT, RADAR_LON, lat_1855, lon_1855)
    gs_kt = (d_km / NM_TO_KM) / dt_hr
    mid_lat = 0.5 * (RADAR_LAT + lat_1855)
    mid_lon = 0.5 * (RADAR_LON + lon_1855)
    p_hpa = {35000.0: 238.4, 37000.0: 216.6, 38000.0: 206.5, 39000.0: 196.8}.get(fl_ft, 206.5)
    u_w, v_w, T_k = wind.sample(0.5 * (RADAR_T_HR + VIIRS_T_HR), p_hpa, mid_lat, mid_lon)
    gs_ms = gs_kt * KT_TO_MS
    ve_g = gs_ms * math.sin(math.radians(brg))
    vn_g = gs_ms * math.cos(math.radians(brg))
    tas_ms = math.hypot(ve_g - u_w, vn_g - v_w)
    a_sound = math.sqrt(1.4 * 287.05 * T_k)
    mach = tas_ms / a_sound
    return {
        "dt_min": dt_hr * 60.0,
        "dist_km": d_km,
        "dist_nm": d_km / NM_TO_KM,
        "true_track_deg": brg,
        "gs_kt": gs_kt,
        "tas_kt": tas_ms / KT_TO_MS,
        "implied_mach": mach,
        "wind_u_ms": u_w,
        "wind_v_ms": v_w,
        "temp_k": T_k,
        "feasible_b777": (0.74 <= mach <= 0.87),
    }
