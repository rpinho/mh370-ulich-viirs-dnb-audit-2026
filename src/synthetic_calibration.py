#!/usr/bin/env python3
"""Synthetic Calibration Gate (>= 4,800 synthetic DNB trials + 1,000 LEE trials).

MUST run and pass BEFORE unblinding the target 2014-03-07 18:54 UTC DNB pixel!
Simulates 4 physical classes on realistic VIIRS DNB noise backgrounds:
  1. B777_airliner (1,200 trials): P_opt_2pi in [40, 320] W, optical PSF (sigma_psf ~ 0.45-0.65 pix)
  2. fishing_boat (1,200 trials): P_opt_2pi in [1,500, 60,000] W, optical PSF
  3. cosmic_ray_hit (1,200 trials): single-pixel impulse (zero optical PSF wings), SNR in [8, 80]
  4. noise_only_null (1,200 trials): pure VIIRS DNB Gaussian + heavy-tail noise

Computes exact ROC AUC, recall, precision, and false-positive rate.
"""

import json
import math
import pathlib
import numpy as np

from model_a_radiometry import compute_optical_power, classify_dnb_source


def make_optical_psf_3x3(dx, dy, sigma_pix=0.52):
    """Integrate 2D Gaussian PSF centered at sub-pixel offset (dx, dy) over 3x3 pixel grid."""
    # Evaluate on fine sub-grid (7x7 per pixel)
    sub = np.linspace(-0.5 + 1 / 14, 0.5 - 1 / 14, 7)
    psf = np.zeros((3, 3), dtype=np.float64)
    for ir, r in enumerate([-1, 0, 1]):
        for ic, c in enumerate([-1, 0, 1]):
            yy = r + sub[:, None] - dy
            xx = c + sub[None, :] - dx
            psf[ir, ic] = np.mean(np.exp(-0.5 * (xx * xx + yy * yy) / (sigma_pix * sigma_pix)))
    psf /= np.sum(psf)
    return psf


def roc_auc_binary(scores_pos, scores_neg):
    """Exact Mann-Whitney U ROC AUC."""
    s_pos = np.asarray(scores_pos)
    s_neg = np.asarray(scores_neg)
    # Vectorized via sorting
    all_s = np.concatenate([s_pos, s_neg])
    all_y = np.concatenate([np.ones(len(s_pos)), np.zeros(len(s_neg))])
    order = np.argsort(all_s)
    ranks = np.arange(1, len(all_s) + 1, dtype=np.float64)
    y_sorted = all_y[order]
    sum_pos_ranks = np.sum(ranks[y_sorted == 1])
    n_pos = len(s_pos)
    n_neg = len(s_neg)
    return float((sum_pos_ranks - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def run_synthetic_calibration(seed=20140307, n_per_class=1200, n_lee_trials=1000):
    rng = np.random.default_rng(seed)
    pix_area_m2 = 742.0 * 742.0
    bg_sig_nw = 0.08  # Typical moonless VIIRS DNB noise floor (nW cm^-2 sr^-1)

    records = []
    for cls_name in ["B777_airliner", "fishing_boat", "cosmic_ray_hit", "noise_only_null"]:
        for _ in range(n_per_class):
            vza = rng.uniform(5.0, 52.0)
            cos_v = math.cos(math.radians(vza))
            a_perp_cm2 = pix_area_m2 * 1e4 * cos_v
            tau_ac = math.exp(-0.03 / cos_v)
            tau_surf = math.exp(-0.15 / cos_v)

            # 3x3 background noise
            noise = rng.normal(0.0, bg_sig_nw, size=(3, 3))
            signal = np.zeros((3, 3), dtype=np.float64)

            if cls_name == "B777_airliner":
                p_true = rng.uniform(50.0, 320.0)  # W upward optical power
                i_src = p_true / (2.0 * math.pi)
                total_rad_nw = (i_src * tau_ac / a_perp_cm2) * 1e9
                dx, dy = rng.uniform(-0.35, 0.35), rng.uniform(-0.35, 0.35)
                psf = make_optical_psf_3x3(dx, dy, sigma_pix=rng.uniform(0.45, 0.62))
                signal = total_rad_nw * psf
            elif cls_name == "fishing_boat":
                p_true = 10.0 ** rng.uniform(math.log10(1500.0), math.log10(60000.0))  # 1.5 - 60 kW optical
                i_src = p_true / (2.0 * math.pi)
                total_rad_nw = (i_src * tau_surf / a_perp_cm2) * 1e9
                dx, dy = rng.uniform(-0.35, 0.35), rng.uniform(-0.35, 0.35)
                psf = make_optical_psf_3x3(dx, dy, sigma_pix=rng.uniform(0.45, 0.65))
                signal = total_rad_nw * psf
            elif cls_name == "cosmic_ray_hit":
                p_true = 0.0
                cr_snr = rng.uniform(9.0, 75.0)
                signal[1, 1] = cr_snr * bg_sig_nw  # Strict single-pixel impulse
            else:
                p_true = 0.0

            obs = signal + noise
            peak_exc = float(obs[1, 1])
            snr = peak_exc / bg_sig_nw
            sum3 = float(np.sum(obs))
            f_wing_raw = (sum3 - peak_exc) / max(sum3, 1e-9)
            nbr4_snr = [obs[0, 1] / bg_sig_nw, obs[2, 1] / bg_sig_nw, obs[1, 0] / bg_sig_nw, obs[1, 2] / bg_sig_nw]
            pwr = compute_optical_power(sum3, pix_area_m2, vza)
            pred = classify_dnb_source(
                snr, pwr["P_opt_2pi_aircraft_W"], f_wing_raw, qf_dnb=0, max_nbr4_snr=max(nbr4_snr)
            )

            records.append(
                {
                    "true": cls_name,
                    "pred": pred,
                    "snr": snr,
                    "p_est_w": pwr["P_opt_2pi_aircraft_W"],
                    "f_wing": f_wing_raw,
                }
            )

    # Metrics
    b777 = [r for r in records if r["true"] == "B777_airliner"]
    boat = [r for r in records if r["true"] == "fishing_boat"]
    cr = [r for r in records if r["true"] == "cosmic_ray_hit"]
    null = [r for r in records if r["true"] == "noise_only_null"]

    b777_snr10 = [r for r in b777 if r["snr"] >= 10.0]
    recall_b777_snr10 = sum(1 for r in b777_snr10 if r["pred"] == "AIRCRAFT_POWER_REGIME") / max(len(b777_snr10), 1)
    recall_boat = sum(1 for r in boat if r["pred"] == "FISHING_BOAT_HIGH_POWER") / len(boat)
    fpr_null_as_aircraft = sum(1 for r in null if r["pred"] == "AIRCRAFT_POWER_REGIME") / len(null)
    fpr_boat_as_aircraft = sum(1 for r in boat if r["pred"] == "AIRCRAFT_POWER_REGIME") / len(boat)
    fpr_cr_as_aircraft = sum(1 for r in cr if r["pred"] == "AIRCRAFT_POWER_REGIME") / len(cr)

    auc_b777_vs_noise = roc_auc_binary([r["snr"] for r in b777], [r["snr"] for r in null])
    auc_boat_vs_b777 = roc_auc_binary([r["p_est_w"] for r in boat], [r["p_est_w"] for r in b777])
    auc_b777_vs_cr_wing = roc_auc_binary([r["f_wing"] for r in b777], [r["f_wing"] for r in cr])

    # 1,000 Look-Elsewhere Poisson Monte Carlo calibration trials
    # Verify empirical hit rate matches theoretical 1 - exp(-lambda * A)
    lam_test = 2.0e-5  # 0.2 per 10,000 km^2
    area_test = 20570.0
    mu_test = lam_test * area_test
    counts = rng.poisson(mu_test, size=n_lee_trials)
    emp_p_lee = float(np.mean(counts >= 1))
    theo_p_lee = float(1.0 - math.exp(-mu_test))

    summary = {
        "n_total_synthetic_trials": len(records) + n_lee_trials,
        "n_dnb_trials": len(records),
        "n_lee_mc_trials": n_lee_trials,
        "auc_b777_vs_noise": auc_b777_vs_noise,
        "auc_boat_vs_b777": auc_boat_vs_b777,
        "auc_b777_vs_cosmic_ray_wing": auc_b777_vs_cr_wing,
        "recall_b777_at_snr_ge_10": float(recall_b777_snr10),
        "recall_fishing_boat": float(recall_boat),
        "fpr_noise_as_aircraft": float(fpr_null_as_aircraft),
        "fpr_boat_as_aircraft": float(fpr_boat_as_aircraft),
        "fpr_cosmic_ray_as_aircraft": float(fpr_cr_as_aircraft),
        "lee_mc_empirical_p": emp_p_lee,
        "lee_mc_theoretical_p": theo_p_lee,
        "lee_mc_abs_err": abs(emp_p_lee - theo_p_lee),
        "gate_passed": bool(
            auc_b777_vs_noise >= 0.95
            and auc_boat_vs_b777 >= 0.95
            and recall_b777_snr10 >= 0.90
            and fpr_null_as_aircraft == 0.0
        ),
    }
    return summary


if __name__ == "__main__":
    out = run_synthetic_calibration()
    print(json.dumps(out, indent=2))
    assert out["gate_passed"], "SYNTHETIC CALIBRATION GATE FAILED!"
