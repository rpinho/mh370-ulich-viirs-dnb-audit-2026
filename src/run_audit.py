#!/usr/bin/env python3
"""Master Forensic Audit Runner for Ulich & Bodin (2026) MH370 VIIRS DNB Point-of-Light Claim.

Runs:
  0. Synthetic Calibration Gate (5,800 synthetic trials) — aborts if gate fails
  1. Model A: VIIRS DNB Radiometry, Optical Power Physics, PSF, Parallax & 6 Thermal M-Bands
  2. Model B: 17 Comparison Nights Base-Rate Null & Exact Poisson Look-Elsewhere Probability
  3. Model C: 7-Arc BTO+BFO + 4D NCEP R2 Wind + IGRF-14 + B777 Fuel Forward Projection
  4. Saves results/audit_results.json and renders figures/fig1_ulich_viirs_audit.png
"""

import json
import math
import pathlib
import sys
from datetime import datetime, timezone

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from synthetic_calibration import run_synthetic_calibration
from model_a_radiometry import inspect_dnb_patch, inspect_mod_thermal
from model_b_nulls import scan_comparison_night, compute_look_elsewhere
from model_c_trajectory import WindModel4D, evaluate_leg_1822_to_1855, fit_mode, VIIRS_T_HR

ROOT = pathlib.Path(__file__).resolve().parent.parent
LAADS_DIR = ROOT / "data" / "laads"
AUX_DIR = ROOT / "data" / "aux"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"

TARGET_LAT = 5.3686
TARGET_LON = 94.1292
TARGET_KEY = "A2014066.1854"


def render_figure(audit, out_path):
    """Render 4-panel publication-grade forensic audit figure."""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5), dpi=160)
    fig.patch.set_facecolor("white")

    # Panel A: VIIRS DNB 31x31 patch around peak pixel
    ax = axes[0, 0]
    patch = np.array(audit["model_a_dnb"]["sub_rad_patch"], dtype=np.float64)
    pk = audit["model_a_dnb"]["peak_pixel"]
    vmax = max(float(np.percentile(patch, 99.5)), pk["rad_nw"])
    vmin = float(np.percentile(patch, 5))
    im = ax.imshow(patch, cmap="inferno", origin="upper", vmin=vmin, vmax=vmax)
    ax.plot(15, 15, marker="o", ms=12, mfc="none", mec="cyan", mew=1.8, label="Peak pixel")
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("DNB Radiance (nW cm$^{-2}$ sr$^{-1}$)", fontsize=9)
    ax.set_title(
        f"A. Suomi-NPP VIIRS DNB (2014-03-07 18:55Z)\n"
        f"Peak ({pk['lat']:.4f}°N, {pk['lon']:.4f}°E) | SNR={pk['snr']:.1f}σ | "
        f"ΔR={pk['excess_peak_nw']:.2f} nW",
        fontsize=10,
        fontweight="bold",
    )
    ax.set_xlabel("Cross-track pixel offset (~742 m/pix)")
    ax.set_ylabel("Along-track pixel offset (~742 m/pix)")
    ax.legend(loc="upper right", fontsize=8)

    # Panel B: Physical Optical Power Comparison (log scale)
    ax = axes[0, 1]
    p_ac = audit["model_a_dnb"]["power_3x3"]["P_opt_2pi_aircraft_W"]
    p_surf = audit["model_a_dnb"]["power_3x3"]["P_opt_2pi_surface_W"]
    # Reference bands
    ax.axvspan(25, 350, color="#2ca02c", alpha=0.22, label="B777 logo+nav+cabin (25–350 W)")
    ax.axvspan(350, 5000, color="#ff7f0e", alpha=0.18, label="Small fishing boat (0.35–5 kW)")
    ax.axvspan(10000, 100000, color="#d62728", alpha=0.18, label="Squid-jigger boat (10–100 kW)")
    # Histogram of 14-moonless-night open-ocean SNR>=10 sources (consistent with Panel C & RESULTS.md)
    moonless_b = [
        n for n in audit["model_b_nights"]
        if np.isfinite(n["spot_lunar_zenith_deg"]) and n["spot_lunar_zenith_deg"] > 90.0
    ]
    comp_pwrs = [
        s["p_opt_ac_w"]
        for n in moonless_b
        for s in n["sources"]
        if s["snr"] >= 10.0 and s["p_opt_ac_w"] > 1.0
    ]
    if comp_pwrs:
        bins = np.logspace(0.5, 5.5, 32)
        ax.hist(comp_pwrs, bins=bins, color="#4c72b0", alpha=0.75, edgecolor="white", label=f"14-moonless-night ocean SNR≥10 (n={len(comp_pwrs)})")
    ax.axvline(p_ac, color="black", lw=2.5, ls="-", label=f"Candidate (38k ft): {p_ac:.0f} W")
    ax.axvline(p_surf, color="purple", lw=2.0, ls="--", label=f"Candidate (sea sfc): {p_surf:.0f} W")
    ax.set_xscale("log")
    ax.set_xlim(5, 2e5)
    ax.set_xlabel("Upward-Hemisphere 0.5–0.9 µm Optical Power $P_{\\mathrm{opt},2\\pi}$ (W)")
    ax.set_ylabel("Count across 14 moonless nights")
    ax.set_title("B. Optical Power Physics vs. 14-Moonless-Night Ocean Sources", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel C: Model B — Comparison-Night Base Rate & Exact-Spot Recurrence (14 moonless nights)
    ax = axes[1, 0]
    nights = [
        n for n in audit["model_b_nights"]
        if np.isfinite(n["spot_lunar_zenith_deg"]) and n["spot_lunar_zenith_deg"] > 90.0
    ]
    labels = [n["granule"].split(".")[1][5:] for n in nights]  # DOY
    snrs_spot = [n["spot_max_snr_3km"] for n in nights]
    counts10 = [n["counts_by_snr"].get("10.0", 0) for n in nights]
    x = np.arange(len(nights))
    ax.bar(x, counts10, color="#4c72b0", alpha=0.8, label="Corridor open-ocean SNR≥10 sources")
    ax2 = ax.twinx()
    ax2.plot(x, snrs_spot, "o-", color="#d62728", lw=1.6, ms=4, label="Max SNR within 3 km of claim")
    ax2.axhline(8.0, color="#d62728", ls=":", lw=1.0, alpha=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, fontsize=8)
    ax.set_xlabel("2014 Day of Year (14 moonless nights, excl. target DOY 066)")
    ax.set_ylabel("Isolated SNR≥10 sources / night", color="#4c72b0")
    ax2.set_ylabel("Exact-spot max SNR (σ)", color="#d62728")
    mb = audit["model_b_moonless_summary"] or audit["model_b_summary"]
    lee_med = mb["p_lee"]["medium_pm30nm_20570km2"]["P_LEE_ge_target_snr"]
    lee_nar = mb["p_lee"]["narrow_pm10nm_4110km2"]["P_LEE_ge_target_snr"]
    ax.set_title(
        f"C. 14-Moonless-Night Base-Rate Null & Spot Recurrence (0/14 hits)\n"
        f"P_LEE(±10 NM)={lee_nar:.3f} | P_LEE(±30 NM)={lee_med:.3f}",
        fontsize=10,
        fontweight="bold",
    )
    ax.grid(True, axis="y", alpha=0.25)

    # Panel D: Model C — 7-Arc Forward Trajectory & 7th-Arc Impact
    ax = axes[1, 1]
    colors = {"TT": "#1f77b4", "MH": "#d62728", "TH": "#2ca02c"}
    for mode_key, fit in audit["model_c"]["fits_parallax_38k"].items():
        lats = [audit["model_a_dnb"]["parallax_38k"]["lat_aircraft"]] + [fit["arcs"][str(a)]["lat"] for a in range(2, 8)]
        lons = [audit["model_a_dnb"]["parallax_38k"]["lon_aircraft"]] + [fit["arcs"][str(a)]["lon"] for a in range(2, 8)]
        ax.plot(
            lons,
            lats,
            "o-",
            color=colors[mode_key],
            lw=2.0,
            ms=4,
            label=f"{mode_key}: {fit['angle_deg']:.1f}°, M{fit['mach']:.3f}, χ²_r={fit['chi2_red']:.2f}, Arc7={fit['arc7_lat']:.2f}°S",
        )
    # Mark Ulich/Bodin claimed 37.4S band and ATSB 2014-2018 searched band (25S-39.3S)
    ax.axhspan(-37.8, -37.1, color="gold", alpha=0.35, label="Ulich/Bodin claim (37.1–37.8°S)")
    ax.axhspan(-39.3, -25.0, color="gray", alpha=0.12, label="ATSB/OI 2014–2018 searched lat band")
    ax.plot(96.342, 6.650, "k^", ms=8, label="18:22Z Military Radar")
    ax.set_xlim(82, 102)
    ax.set_ylim(-42, 10)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N / °S)")
    ax.set_title("D. Model C: 18:55Z → 7th-Arc BTO+BFO+NCEP Projection", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.2, loc="lower left")
    ax.grid(True, alpha=0.25)

    plt.suptitle(
        "Blind 3-Model Forensic Audit: Ulich & Bodin (2026) MH370 VIIRS DNB 'Point of Light' Claim",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=160)
    plt.close(fig)


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("=== STEP 0: SYNTHETIC CALIBRATION GATE (5,800 TRIALS) ===", flush=True)
    synth = run_synthetic_calibration()
    print(json.dumps(synth, indent=2), flush=True)
    if not synth["gate_passed"]:
        sys.exit("ABORT: Synthetic calibration gate FAILED before unblinding!")

    # Locate target and comparison granules
    dnb_files = sorted(LAADS_DIR.glob("VNP02DNB.*.nc"))
    geo_files = {p.name.split(".")[1] + "." + p.name.split(".")[2]: p for p in LAADS_DIR.glob("VNP03DNB.*.nc")}
    target_dnb = [p for p in dnb_files if TARGET_KEY in p.name][0]
    target_geo = geo_files[TARGET_KEY]
    target_mod = sorted(LAADS_DIR.glob("VNP02MOD.*.nc"))[0]
    target_mod_geo = sorted(LAADS_DIR.glob("VNP03MOD.*.nc"))[0]

    print("\n=== STEP 1: MODEL A — TARGET VIIRS DNB RADIOMETRY + THERMAL M-BANDS ===", flush=True)
    res_a_dnb = inspect_dnb_patch(target_dnb, target_geo, TARGET_LAT, TARGET_LON, search_radius_km=20.0)
    pk = res_a_dnb["peak_pixel"]
    res_a_mod = inspect_mod_thermal(target_mod, target_mod_geo, pk["lat"], pk["lon"])
    print(f"Target peak pixel: ({pk['lat']:.5f} N, {pk['lon']:.5f} E), dist to claim={pk['dist_to_claim_km']:.3f} km", flush=True)
    print(f"Peak rad={pk['rad_nw']:.3f} nW, bg={pk['bg_mu_nw']:.3f} +/- {pk['bg_sig_nw']:.3f}, SNR={pk['snr']:.2f} sigma, QF={pk['qf_dnb']}", flush=True)
    print(f"3x3 excess={pk['excess_3x3_nw']:.3f} nW, f_wing_pos={pk['f_wing_pos']:.3f}, f_wing_raw={pk['f_wing_raw']:.3f}", flush=True)
    print(f"Optical power (3x3, aircraft tau): {res_a_dnb['power_3x3']['P_opt_2pi_aircraft_W']:.1f} W", flush=True)
    print(f"Optical power (3x3, surface tau):  {res_a_dnb['power_3x3']['P_opt_2pi_surface_W']:.1f} W", flush=True)
    print(f"38,000 ft parallax: {res_a_dnb['parallax_38k']['parallax_km']:.2f} km -> ({res_a_dnb['parallax_38k']['lat_aircraft']:.5f} N, {res_a_dnb['parallax_38k']['lon_aircraft']:.5f} E)", flush=True)
    print(f"Model A class: {res_a_dnb['model_a_class']}", flush=True)

    print("\n=== STEP 2: MODEL B — 17 COMPARISON NIGHTS BASE-RATE NULL ===", flush=True)
    comp_results = []
    for dp in dnb_files:
        key = dp.name.split(".")[1] + "." + dp.name.split(".")[2]
        if key == TARGET_KEY:
            continue
        gp = geo_files.get(key)
        if gp is None:
            continue
        print(f"  Scanning {key}...", flush=True)
        nr = scan_comparison_night(dp, gp, pk["lat"], pk["lon"])
        if nr is not None:
            comp_results.append(nr)
    res_b_summary = compute_look_elsewhere(
        comp_results,
        target_snr=pk["snr"],
        target_p_opt_ac_w=res_a_dnb["power_3x3"]["P_opt_2pi_aircraft_W"],
    )
    moonless_nights = [r for r in comp_results if np.isfinite(r["spot_lunar_zenith_deg"]) and r["spot_lunar_zenith_deg"] > 90.0]
    res_b_moonless = compute_look_elsewhere(
        moonless_nights,
        target_snr=pk["snr"],
        target_p_opt_ac_w=res_a_dnb["power_3x3"]["P_opt_2pi_aircraft_W"],
    ) if moonless_nights else None
    # Also scan target night itself for in-granule empirical positive controls (other aircraft / boats in same granule)
    target_granule_census = scan_comparison_night(target_dnb, target_geo, pk["lat"], pk["lon"])
    print("ALL 17 NIGHTS:", json.dumps(res_b_summary, indent=2), flush=True)
    if res_b_moonless:
        print(f"MOONLESS ONLY ({len(moonless_nights)} NIGHTS):", json.dumps(res_b_moonless, indent=2), flush=True)
    if target_granule_census:
        print(
            f"TARGET NIGHT IN-GRANULE CENSUS: {len(target_granule_census['sources'])} sources >=8sig, "
            f"counts={target_granule_census['counts_by_snr']}, "
            f"ac_regime={target_granule_census['n_snr10_aircraft_power_regime']}, "
            f"boat_regime={target_granule_census['n_snr10_boat_power_regime']}",
            flush=True,
        )

    print("\n=== STEP 3: MODEL C — 7-ARC BTO+BFO + 4D NCEP WIND + FUEL PROJECTION ===", flush=True)
    wind = WindModel4D(AUX_DIR / "ncep_r2_20140307_08.npz")
    leg_raw = evaluate_leg_1822_to_1855(wind, TARGET_LAT, TARGET_LON, fl_ft=38000.0)
    par38 = res_a_dnb["parallax_38k"]
    leg_par = evaluate_leg_1822_to_1855(wind, par38["lat_aircraft"], par38["lon_aircraft"], fl_ft=38000.0)

    fits_raw = {}
    fits_par = {}
    for mode in ["TT", "MH", "TH"]:
        fr = fit_mode(wind, TARGET_LAT, TARGET_LON, VIIRS_T_HR, mode=mode, fl_ft=38000.0)
        fp = fit_mode(wind, par38["lat_aircraft"], par38["lon_aircraft"], VIIRS_T_HR, mode=mode, fl_ft=38000.0)
        # Convert int keys to str for JSON
        fr["arcs"] = {str(k): v for k, v in fr["arcs"].items()}
        fp["arcs"] = {str(k): v for k, v in fp["arcs"].items()}
        fits_raw[mode] = fr
        fits_par[mode] = fp
        print(
            f"  Mode {mode} (raw): ang={fr['angle_deg']:.2f}°, M={fr['mach']:.3f}, chi2_r={fr['chi2_red']:.2f}, "
            f"fuel={fr['fuel_since_1822_kg']:.0f} kg, Arc7=({fr['arc7_lat']:.2f}°, {fr['arc7_lon']:.2f}°)",
            flush=True,
        )
        print(
            f"  Mode {mode} (par): ang={fp['angle_deg']:.2f}°, M={fp['mach']:.3f}, chi2_r={fp['chi2_red']:.2f}, "
            f"fuel={fp['fuel_since_1822_kg']:.0f} kg, Arc7=({fp['arc7_lat']:.2f}°, {fp['arc7_lon']:.2f}°)",
            flush=True,
        )

    audit = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "synthetic_calibration": synth,
        "model_a_dnb": res_a_dnb,
        "model_a_mod_thermal": res_a_mod,
        "model_b_summary": res_b_summary,
        "model_b_moonless_summary": res_b_moonless,
        "target_granule_census": target_granule_census,
        "model_b_nights": [
            {k: v for k, v in nr.items() if k != "sources"} | {"n_sources_total": len(nr["sources"]), "sources": nr["sources"]}
            for nr in comp_results
        ],
        "model_c": {
            "leg_1822_to_1855_raw": leg_raw,
            "leg_1822_to_1855_parallax_38k": leg_par,
            "fits_raw": fits_raw,
            "fits_parallax_38k": fits_par,
        },
    }

    out_json = RESULTS_DIR / "audit_results.json"
    out_json.write_text(json.dumps(audit, indent=2) + "\n")
    print(f"\nSaved {out_json}", flush=True)

    render_figure(audit, FIG_DIR / "fig1_ulich_viirs_audit.png")
    print(f"Saved {FIG_DIR / 'fig1_ulich_viirs_audit.png'}", flush=True)


if __name__ == "__main__":
    main()
