"""Permanent pytest regression suite for the Ulich & Bodin (2026) VIIRS DNB forensic audit."""

import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from model_a_radiometry import (
    compute_optical_power,
    compute_parallax_shift,
    classify_dnb_source,
    haversine_km,
)
from model_b_nulls import compute_look_elsewhere
from model_c_trajectory import (
    predict_bto_bfo,
    ARCS,
    RADAR_LAT,
    RADAR_LON,
    RADAR_T_HR,
    WindModel4D,
    evaluate_leg_1822_to_1855,
    igrf14_declination_2014,
)
from synthetic_calibration import run_synthetic_calibration


def test_optical_power_exact_scaling():
    """1.0 nW cm^-2 sr^-1 over 742m x 742m at nadir (vza=0) must yield ~5.51 W/sr observed."""
    p = compute_optical_power(1.0, 742.0 * 742.0, 0.0, tau0_surface=0.15, tau0_aircraft=0.03)
    assert math.isclose(p["I_obs_W_sr"], 5.50564, rel_tol=1e-4)
    assert p["P_opt_2pi_surface_W"] > p["P_opt_2pi_aircraft_W"] > 30.0
    # At 60 deg VZA, cos(60)=0.5 halves A_perp
    p60 = compute_optical_power(1.0, 742.0 * 742.0, 60.0)
    assert math.isclose(p60["I_obs_W_sr"], 0.5 * p["I_obs_W_sr"], rel_tol=1e-4)


def test_parallax_shift_geometry():
    """38,000 ft (11.5824 km) at VZA=45 deg, azimuth=90 deg (sat East) shifts true aircraft 11.58 km East."""
    par = compute_parallax_shift(5.0, 94.0, 38000.0, 45.0, 90.0)
    assert math.isclose(par["parallax_km"], 11.5824, rel_tol=1e-3)
    assert abs(par["dlat_deg"]) < 1e-6
    assert par["dlon_deg"] > 0.10


def test_classifier_regimes():
    assert classify_dnb_source(15.0, 120.0, 0.25, 0) == "AIRCRAFT_POWER_REGIME"
    assert classify_dnb_source(50.0, 15000.0, 0.30, 0) == "FISHING_BOAT_HIGH_POWER"
    assert classify_dnb_source(25.0, 200.0, 0.005, 0) == "COSMIC_RAY_SINGLE_PIXEL"
    assert classify_dnb_source(25.0, 200.0, 0.25, 4) == "ARTIFACT_QF_FLAGGED"
    assert classify_dnb_source(3.0, 50.0, 0.20, 0) == "NOISE_BELOW_THRESHOLD"


def test_inmarsat_bto_calibration_at_arc1():
    """Check Model C BTO forward model against Arc 1 (18:25:27Z, BTO=12520 us) near 18:22Z radar fix."""
    # At 18:25:27Z (~3.25 min after 18:22:12Z at 6.65N, 96.342E, heading NW ~295 deg at 480 kt)
    # Aircraft moved ~26 NM NW -> ~(6.83 N, 95.95 E)
    bto, bfo = predict_bto_bfo(ARCS[0]["t_hr"], 6.83, 95.95, 11.0, 100.0, -220.0, bfo_bias_hz=150.0)
    # Must match observed 12,520 us within ~150 us (~20 km uncertainty in turn timing)
    assert abs(bto - 12520.0) < 200.0, f"BTO mismatch at Arc 1: pred={bto:.1f} vs obs=12520"


def test_inmarsat_bfo_downlink_afc_arc6():
    """Rule-4 regression guard: Perth GES C-band downlink + AFC Doppler term must produce ~250 Hz at Arc 6."""
    # At Arc 6 (00:11Z, ~-36.35S, 89.59E, flying ~186 deg at ~480 kt -> vn=-245 m/s, ve=-26 m/s)
    bto, bfo = predict_bto_bfo(ARCS[5]["t_hr"], -36.35, 89.59, 11.58, -245.0, -26.0, bfo_bias_hz=150.0)
    assert abs(bfo - 252.0) < 10.0, f"Arc 6 BFO missing Perth GES downlink+AFC term: pred={bfo:.1f} vs obs=252.0"


def test_wind_model_loads_and_interpolates():
    npz = ROOT / "data" / "aux" / "ncep_r2_20140307_08.npz"
    wm = WindModel4D(npz)
    u, v, T = wm.sample(19.0, 206.5, 5.3686, 94.1292)
    assert -50.0 < u < 50.0
    assert -50.0 < v < 50.0
    assert 195.0 < T < 250.0
    leg = evaluate_leg_1822_to_1855(wm, 5.3686, 94.1292, fl_ft=38000.0)
    assert 100.0 < leg["dist_nm"] < 300.0


def test_synthetic_calibration_gate():
    """Fast deterministic synthetic calibration gate check + Rule-4 cosmic-ray regression guard."""
    res = run_synthetic_calibration(seed=42, n_per_class=400, n_lee_trials=500)
    assert res["gate_passed"] is True
    assert res["auc_b777_vs_noise"] >= 0.98
    assert res["auc_boat_vs_b777"] >= 0.98
    assert res["fpr_noise_as_aircraft"] == 0.0
    assert res["fpr_cosmic_ray_as_aircraft"] < 0.05, (
        f"Cosmic ray FPR regression: {res['fpr_cosmic_ray_as_aircraft']}"
    )


def test_model_b_optical_psf_p_lee_serialization():
    """R1 referee guard: compute_look_elsewhere must compute & serialize optical-PSF P_LEE."""
    mock_nights = [
        {
            "corridor_area_km2": 100000.0,
            "spot_max_snr_3km": 2.1,
            "sources": [
                {"snr": 15.0, "f_wing": 0.25, "max_nbr4_snr": 4.0, "p_opt_ac_w": 30.0},  # optical PSF
                {"snr": 14.0, "f_wing": 0.02, "max_nbr4_snr": 0.5, "p_opt_ac_w": 25.0},  # cosmic ray
                {"snr": 12.0, "f_wing": 0.18, "max_nbr4_snr": 3.0, "p_opt_ac_w": 35.0},  # optical PSF
            ],
        }
    ]
    out = compute_look_elsewhere(mock_nights, target_snr=11.47, target_p_opt_ac_w=26.8)
    assert out["total_sources_ge_target_snr"] == 3
    assert out["total_sources_optical_psf_ge_target_snr"] == 2
    assert math.isclose(out["lambda_optical_psf_per_10000km2"], 0.2, rel_tol=1e-6)
    nar = out["p_lee"]["narrow_pm10nm_4110km2"]
    expected_p = 1.0 - math.exp(-(2.0 / 100000.0) * 4110.0)
    assert math.isclose(nar["P_LEE_optical_psf_ge_target_snr"], expected_p, rel_tol=1e-6)


def test_igrf14_exact_declination_indian_ocean():
    """R1 referee guard: exact spherical-harmonic IGRF-14 declination from igrf14coeffs.txt."""
    d_arc7 = igrf14_declination_2014(-37.36, 89.53, alt_km=11.58)
    assert abs(d_arc7 - (-28.29)) < 0.2, f"IGRF-14 declination mismatch at Arc 7: {d_arc7:.3f} deg"
    d_viirs = igrf14_declination_2014(5.36, 94.21, alt_km=11.58)
    assert -2.5 < d_viirs < 0.5, f"IGRF-14 declination mismatch near Sumatra: {d_viirs:.3f} deg"
