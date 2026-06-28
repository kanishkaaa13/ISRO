"""
TESS Exoplanet Exploratory Data Analysis (EDA) Pipeline
Author: Antigravity AI
Date: June 2026

This script provides functions to fetch, clean, detrend, search for transits, 
phase-fold, and analyze habitability parameters for TESS light curves.
"""

import os
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import lightkurve as lk
from astropy.timeseries import BoxLeastSquares
from astropy import units as u
from scipy.signal import savgol_filter

# Define styling for clean, professional scientific plots
plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 10,
    'axes.labelsize': 11,
    'axes.titlesize': 12,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'figure.titlesize': 14,
    'figure.dpi': 150
})

def fetch_lightcurve(tic_id, sector=None, out_dir="data"):
    """
    Search and download TESS SPOC light curves for a given TIC ID.
    Caches the downloaded data locally.
    """
    os.makedirs(out_dir, exist_ok=True)
    print(f"\n[1/7] Searching for TESS light curves for TIC {tic_id}...")
    
    # Search for SPOC 2-minute cadence light curves
    search_result = lk.search_lightcurve(f"TIC {tic_id}", author="SPOC")
    
    if len(search_result) == 0:
        # Fallback to any SPOC
        search_result = lk.search_lightcurve(f"TIC {tic_id}")
        if len(search_result) == 0:
            raise ValueError(f"No light curves found for TIC {tic_id}")
            
    print(f"Found {len(search_result)} data products:")
    print(search_result)
    
    # Filter by sector if specified
    if sector is not None:
        search_result = search_result[search_result.table['sequence_number'] == int(sector)]
        if len(search_result) == 0:
            raise ValueError(f"Sector {sector} not found for TIC {tic_id}")
    
    # Download the first available light curve product
    print(f"Downloading Sector {search_result.table['sequence_number'][0]} light curve...")
    lc = search_result[0].download(download_dir=out_dir)
    return lc

def extract_metadata(lc):
    """
    Extract stellar and observation metadata from the TessLightCurve object.
    Falls back to standard Solar parameters if values are missing.
    """
    print("[2/7] Extracting metadata from FITS headers...")
    meta = {}
    
    # Extract TIC ID and Sector
    meta['tic_id'] = lc.meta.get('TICID', 'Unknown')
    meta['sector'] = lc.meta.get('SECTOR', 'Unknown')
    meta['camera'] = lc.meta.get('CAMERA', 'Unknown')
    meta['ccd'] = lc.meta.get('CCD', 'Unknown')
    
    # Extract stellar physical parameters
    # SPOC headers: TEFF, RADIUS, MASS, LOGG
    meta['teff'] = lc.meta.get('TEFF')
    meta['r_star'] = lc.meta.get('RADIUS') # in solar radii
    meta['m_star'] = lc.meta.get('MASS')   # in solar masses
    meta['logg'] = lc.meta.get('LOGG')
    
    # Set default values if parameters are missing
    if meta['teff'] is None or np.isnan(meta['teff']):
        print("  WARNING: Stellar effective temperature (TEFF) missing. Using Solar value (5778 K).")
        meta['teff'] = 5778.0
    if meta['r_star'] is None or np.isnan(meta['r_star']):
        print("  WARNING: Stellar radius (RADIUS) missing. Using Solar value (1.0 R_sun).")
        meta['r_star'] = 1.0
    if meta['m_star'] is None or np.isnan(meta['m_star']):
        print("  WARNING: Stellar mass (MASS) missing. Using Solar value (1.0 M_sun).")
        meta['m_star'] = 1.0
        
    print(f"  Target: TIC {meta['tic_id']} (Sector {meta['sector']})")
    print(f"  Stellar Parameters: Teff = {meta['teff']:.1f} K | R_* = {meta['r_star']:.2f} R_sun | M_* = {meta['m_star']:.2f} M_sun")
    return meta

def clean_lightcurve(lc):
    """
    Perform initial data cleaning:
    - Remove NaN flux values
    - Remove points with bad quality flags (quality == 0 is good)
    - Apply sigma clipping to remove positive outliers (flares/RFI) while protecting negative transit dips
    """
    print("[3/7] Cleaning light curve data...")
    
    # 1. Quality flag filtering
    clean_lc = lc[lc.quality == 0]
    initial_len = len(lc)
    quality_len = len(clean_lc)
    print(f"  Removed {initial_len - quality_len} bad-quality data points (quality > 0).")
    
    # 2. NaN removal
    clean_lc = clean_lc.remove_nans()
    nan_len = len(clean_lc)
    print(f"  Removed {quality_len - nan_len} NaN flux points.")
    
    # 3. Sigma clipping (remove positive outliers e.g. stellar flares)
    # We clip outliers that are 5 sigma above median, but allow larger negative deviations (dips)
    flux = clean_lc.flux.value
    median_flux = np.nanmedian(flux)
    std_flux = np.nanstd(flux)
    
    # Clean positive outliers (spikes) above 5-sigma
    upper_threshold = median_flux + 5.0 * std_flux
    # Clean negative outliers below 10-sigma (extreme noise/instrumental jumps, protecting transits)
    lower_threshold = median_flux - 10.0 * std_flux
    
    mask = (flux < upper_threshold) & (flux > lower_threshold)
    cleaned_lc = clean_lc[mask]
    
    print(f"  Outlier removal: Clipped {nan_len - len(cleaned_lc)} data points.")
    print(f"  Final clean dataset size: {len(cleaned_lc)} points.")
    
    return cleaned_lc

def detrend_lightcurve(lc, window_length_days=0.5):
    """
    Flattens the light curve to remove stellar rotation trends (starspots) and 
    instrumental drift using Lightkurve's built-in Savitzky-Golay flattening.
    Returns: (trend_lc, flat_lc)
    """
    print(f"[4/7] Detrending and flattening light curve (window = {window_length_days} days)...")
    
    # In TESS 2-min cadence, 1 day contains 720 cadences.
    # Convert window length in days to number of cadences (must be an odd integer)
    cadence_interval = np.nanmedian(np.diff(lc.time.value))
    window_length = int(window_length_days / cadence_interval)
    if window_length % 2 == 0:
        window_length += 1
        
    print(f"  Selected SG window length: {window_length} cadences (~{window_length * cadence_interval:.2f} days)")
    
    # Flatten using Savitzky-Golay filter
    flat_lc, trend_lc = lc.flatten(window_length=window_length, return_trend=True)
    
    return trend_lc, flat_lc

def find_transits(flat_lc, period_min=0.5, period_max=15.0):
    """
    Searches for periodic transit signals using the Box Least Squares (BLS) periodogram.
    Returns the BLS results and best fit parameters.
    """
    print(f"[5/7] Running Box Least Squares (BLS) transit search (Period: {period_min}-{period_max} days)...")
    
    # Define a grid of periods to scan
    periods = np.linspace(period_min, period_max, 10000)
    
    # Set up transit duration grid (usually 0.01 to 0.1 of orbital period, here we use days)
    # TESS transit durations are typically between 0.05 and 0.4 days (1.2 to 9.6 hours)
    durations = np.linspace(0.02, 0.4, 30)
    
    bls = BoxLeastSquares(flat_lc.time, flat_lc.flux, flat_lc.flux_err)
    bls_results = bls.power(periods, durations)
    
    # Extract best fit parameters
    index = np.argmax(bls_results.power)
    best_period = bls_results.period[index].value
    best_t0 = bls_results.transit_time[index].value
    best_duration = bls_results.duration[index].value
    best_depth = bls_results.depth[index].value
    
    # Calculate Signal Detection Efficiency (SDE) as the peak power divided by standard deviation of power
    mean_power = np.nanmean(bls_results.power)
    std_power = np.nanstd(bls_results.power)
    sde = (bls_results.power[index] - mean_power) / std_power
    
    params = {
        'period': best_period,
        't0': best_t0,
        'duration': best_duration,
        'depth': best_depth,
        'sde': sde
    }
    
    print(f"  Transit Candidate Detected:")
    print(f"    Period: {best_period:.5f} days")
    print(f"    Epoch (T0): {best_t0:.5f} BTJD")
    print(f"    Duration: {best_duration * 24:.2f} hours ({best_duration:.4f} days)")
    print(f"    Transit Depth: {best_depth * 100:.3f}% ({best_depth:.5f} relative flux)")
    print(f"    SDE (Signal Detection Efficiency): {sde:.2f}")
    
    return bls_results, params

def phase_fold(flat_lc, period, t0):
    """
    Folds the light curve at the best-fit period and bins the folded curve.
    """
    print("[6/7] Phase-folding and binning the light curve...")
    folded = flat_lc.fold(period=period, epoch_time=t0)
    
    # Bin the folded light curve to reduce noise and reveal the transit shape
    # We bin with a time bin size equal to 1/10th of the transit duration, or 10 minutes, whichever is larger
    # In lightkurve, folded time is in days (around 0 phase)
    bin_size_days = 10.0 / 1440.0 # 10 minutes in days
    
    binned = folded.bin(time_bin_size=bin_size_days)
    return folded, binned

def calculate_habitability(metadata, params):
    """
    Calculate physical planet parameters and Habitable Zone limits.
    Uses Kopparapu et al. (2013) Habitable Zone calculations.
    """
    print("[7/7] Calculating physical exoplanet parameters and stellar habitability...")
    
    r_star = metadata['r_star']
    m_star = metadata['m_star']
    teff = metadata['teff']
    period = params['period']
    depth = params['depth']
    
    # 1. Planet Radius (in Solar radii and Earth radii)
    # Rp = R_* * sqrt(depth)
    r_planet_solar = r_star * np.sqrt(depth)
    r_planet_earth = r_planet_solar * 109.2 # 1 R_sun = 109.2 R_earth
    r_planet_jupiter = r_planet_solar * 9.73 # 1 R_sun = 9.73 R_jupiter
    
    # 2. Semi-major axis in AU (Kepler's 3rd Law)
    # a^3 = M_* * P^2 (in solar units and days, normalized by Earth/Sun relationship)
    # P in years = P / 365.25. M_* in M_sun.
    a_au = (m_star * (period / 365.25)**2)**(1/3)
    
    # 3. Stellar Luminosity (L/L_sun = (R/R_sun)^2 * (T/5778)^4)
    l_star = (r_star**2) * ((teff / 5778.0)**4)
    
    # 4. Planet Equilibrium Temperature (assuming Bond Albedo A = 0.3)
    # T_eq = T_eff * sqrt(R_* / (2 * a)) * (1 - A)^0.25
    # a in solar radii: 1 AU = 215.03 R_sun
    a_solar_radii = a_au * 215.03
    t_eq = teff * np.sqrt(r_star / (2.0 * a_solar_radii)) * (0.7**0.25)
    
    # 5. Habitable Zone Boundaries (Kopparapu et al. 2013)
    # S_eff = S_eff_sun + a*T_* + b*T_*^2 + c*T_*^3 + d*T_*^4
    # where T_* = T_eff - 5780
    t_star = teff - 5780.0
    
    # Runaway Greenhouse (inner edge of HZ)
    s_eff_inner = 1.107 + 1.332e-4 * t_star + 1.580e-8 * t_star**2 - 8.308e-12 * t_star**3 - 1.931e-15 * t_star**4
    d_inner = np.sqrt(l_star / s_eff_inner)
    
    # Maximum Greenhouse (outer edge of HZ)
    s_eff_outer = 0.356 + 5.380e-5 * t_star + 5.489e-9 * t_star**2 - 2.860e-12 * t_star**3 - 5.728e-16 * t_star**4
    d_outer = np.sqrt(l_star / s_eff_outer)
    
    # Insolation of the planet relative to Earth
    insolation = l_star / (a_au**2)
    
    # 6. Classification
    hz_status = "Outside HZ"
    if d_inner <= a_au <= d_outer:
        hz_status = "Inside Conservative HZ"
    elif (d_inner * 0.9) <= a_au <= (d_outer * 1.05):
        hz_status = "Inside Optimistic HZ"
        
    planet_type = "Unknown"
    if r_planet_earth > 8.0:
        if t_eq > 500:
            planet_type = "Hot Jupiter"
        else:
            planet_type = "Gas Giant"
    elif 3.0 <= r_planet_earth <= 8.0:
        planet_type = "Neptune-like"
    elif 1.25 <= r_planet_earth < 3.0:
        if hz_status != "Outside HZ":
            planet_type = "Habitable Super-Earth"
        else:
            planet_type = "Super-Earth"
    else:
        if hz_status != "Outside HZ":
            planet_type = "Habitable Rocky Planet"
        else:
            planet_type = "Rocky Planet"
            
    # For binary stars, depth is very large (e.g. > 10%)
    if depth > 0.05:
        planet_type = "Eclipsing Binary Candidate"
    
    results = {
        'r_planet_earth': r_planet_earth,
        'r_planet_jupiter': r_planet_jupiter,
        'a_au': a_au,
        'l_star': l_star,
        't_eq_k': t_eq,
        'hz_inner_au': d_inner,
        'hz_outer_au': d_outer,
        'insolation_earth': insolation,
        'hz_status': hz_status,
        'planet_type': planet_type
    }
    
    print(f"  Calculated Physical Parameters:")
    print(f"    Planet Radius: {r_planet_earth:.2f} R_earth ({r_planet_jupiter:.3f} R_jupiter)")
    print(f"    Semi-major Axis: {a_au:.4f} AU")
    print(f"    Stellar Luminosity: {l_star:.3f} L_sun")
    print(f"    Equilibrium Temperature: {t_eq:.1f} K ({t_eq - 273.15:.1f} C)")
    print(f"    Habitable Zone Range: {d_inner:.3f} to {d_outer:.3f} AU")
    print(f"    Planet Location: {hz_status} (a = {a_au:.4f} AU)")
    print(f"    Classification: {planet_type}")
    
    return results

def plot_diagnostics(raw_lc, clean_lc, trend_lc, flat_lc, bls_results, folded_lc, binned_lc, params, planet_info, title, save_path):
    """
    Creates a professional 4-panel diagnostic plot for the target analysis.
    """
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(title, fontsize=16, fontweight='bold', y=0.98)
    
    # 1. Panel: Raw Light Curve + Trend
    axs[0, 0].scatter(raw_lc.time.value, raw_lc.flux.value, s=1, color='gray', alpha=0.4, label='Raw Flux')
    axs[0, 0].scatter(clean_lc.time.value, clean_lc.flux.value, s=1.5, color='black', alpha=0.7, label='Cleaned Flux')
    axs[0, 0].plot(trend_lc.time.value, trend_lc.flux.value, color='red', lw=1.5, label='Stellar Trend')
    axs[0, 0].set_title("Light Curve Data & Detrending", fontweight='bold')
    axs[0, 0].set_xlabel("Time (BTJD)")
    axs[0, 0].set_ylabel("Flux (e-/s)")
    axs[0, 0].legend(loc='best', markerscale=5)
    
    # 2. Panel: BLS Periodogram
    axs[0, 1].plot(bls_results.period.value, bls_results.power.value, color='darkblue', lw=1)
    axs[0, 1].axvline(params['period'], color='red', linestyle='--', alpha=0.7, label=f"Peak: {params['period']:.5f} d")
    axs[0, 1].set_title("Box Least Squares (BLS) Periodogram", fontweight='bold')
    axs[0, 1].set_xlabel("Period (days)")
    axs[0, 1].set_ylabel("BLS Power")
    axs[0, 1].legend(loc='best')
    
    # 3. Panel: Phase Folded Light Curve
    axs[1, 0].scatter(folded_lc.time.value, folded_lc.flux.value, s=1.5, color='gray', alpha=0.3, label='Folded Data')
    axs[1, 0].scatter(binned_lc.time.value, binned_lc.flux.value, s=12, color='darkcyan', edgecolor='black', alpha=0.9, label='Binned (10m)')
    
    # Plot a simple box transit model overlay
    folded_time = folded_lc.time.value
    transit_mask = np.abs(folded_time) < (params['duration'] / 2)
    # Simple model curve
    model_time = np.linspace(-params['period']/2, params['period']/2, 1000)
    model_flux = np.ones_like(model_time)
    model_flux[np.abs(model_time) < (params['duration'] / 2)] = 1.0 - params['depth']
    axs[1, 0].plot(model_time, model_flux, color='red', lw=2, label='BLS Model')
    
    axs[1, 0].set_xlim(-params['duration']*2.5, params['duration']*2.5) # Zoom in on the transit
    axs[1, 0].set_title("Phase-Folded Transit Profile (Zoomed)", fontweight='bold')
    axs[1, 0].set_xlabel("Phase (Days from T0)")
    axs[1, 0].set_ylabel("Normalized Flux")
    axs[1, 0].legend(loc='best', markerscale=3)
    
    # 4. Panel: Results Summary Card
    axs[1, 1].axis('off')
    # Safely extract from raw_lc.meta, handling None and NaN values
    teff_val = raw_lc.meta.get('TEFF')
    teff_val = teff_val if teff_val is not None and not np.isnan(teff_val) else 5778.0
    
    radius_val = raw_lc.meta.get('RADIUS')
    radius_val = radius_val if radius_val is not None and not np.isnan(radius_val) else 1.0
    
    mass_val = raw_lc.meta.get('MASS')
    mass_val = mass_val if mass_val is not None and not np.isnan(mass_val) else 1.0

    summary_text = (
        f"Target Summary:\n"
        f"--------------------------------------------------\n"
        f"TIC ID: {raw_lc.meta.get('TICID', 'N/A')}  | Sector: {raw_lc.meta.get('SECTOR', 'N/A')}\n"
        f"Stellar Teff: {teff_val:.0f} K\n"
        f"Stellar Radius: {radius_val:.2f} R_sun\n"
        f"Stellar Mass: {mass_val:.2f} M_sun\n"
        f"Stellar Luminosity: {planet_info['l_star']:.3f} L_sun\n\n"
        f"Transit Parameters:\n"
        f"--------------------------------------------------\n"
        f"Best Period: {params['period']:.5f} days\n"
        f"Epoch (T0): {params['t0']:.4f} BTJD\n"
        f"Duration: {params['duration']*24:.2f} hours\n"
        f"Transit Depth: {params['depth']*100:.3f}%\n"
        f"BLS Detection SDE: {params['sde']:.2f}\n\n"
        f"Exoplanet Candidate Params:\n"
        f"--------------------------------------------------\n"
        f"Planet Radius: {planet_info['r_planet_earth']:.2f} R_earth\n"
        f"               ({planet_info['r_planet_jupiter']:.3f} R_jupiter)\n"
        f"Semi-major Axis: {planet_info['a_au']:.4f} AU\n"
        f"Equilibrium Temp: {planet_info['t_eq_k']:.1f} K ({planet_info['t_eq_k']-273.15:.1f} C)\n"
        f"Habitable Zone: {planet_info['hz_inner_au']:.3f} to {planet_info['hz_outer_au']:.3f} AU\n"
        f"HZ Status: {planet_info['hz_status']}\n"
        f"Classification: {planet_info['planet_type']}"
    )
    axs[1, 1].text(0.05, 0.95, summary_text, family='monospace', fontsize=10, 
                  verticalalignment='top', bbox=dict(boxstyle='round,pad=0.8', facecolor='whitesmoke', edgecolor='lightgray'))
    
    plt.tight_layout()
    plt.savefig(save_path, dpi=200)
    plt.close()
    print(f"Saved diagnostic plots to: {save_path}")

def run_pipeline(tic_id, sector=None, out_dir="data", plots_dir="plots", period_min=0.5, period_max=15.0, detrend_window=0.5):
    """
    Runs the entire pipeline for a given TIC ID and saves plots and tables.
    """
    raw_lc = fetch_lightcurve(tic_id, sector=sector, out_dir=out_dir)
    metadata = extract_metadata(raw_lc)
    clean_lc = clean_lightcurve(raw_lc)
    trend_lc, flat_lc = detrend_lightcurve(clean_lc, window_length_days=detrend_window)
    bls_results, params = find_transits(flat_lc, period_min=period_min, period_max=period_max)
    folded_lc, binned_lc = phase_fold(flat_lc, params['period'], params['t0'])
    planet_info = calculate_habitability(metadata, params)
    
    os.makedirs(plots_dir, exist_ok=True)
    title = f"TESS Exoplanet Diagnostics - TIC {tic_id} (Sector {metadata['sector']})"
    save_path = os.path.join(plots_dir, f"tic_{tic_id}_diagnostics.png")
    
    plot_diagnostics(raw_lc, clean_lc, trend_lc, flat_lc, bls_results, folded_lc, binned_lc, params, planet_info, title, save_path)
    
    # Save a small CSV with results
    results_df = pd.DataFrame([{**metadata, **params, **planet_info}])
    results_path = os.path.join(out_dir, f"tic_{tic_id}_results.csv")
    results_df.to_csv(results_path, index=False)
    print(f"Saved results table to: {results_path}")
    
    return results_df

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run TESS Exoplanet EDA Pipeline")
    parser.add_argument("--tic", type=int, default=100100827, help="TESS Input Catalog ID (default WASP-18b: 100100827)")
    parser.add_argument("--sector", type=int, default=None, help="TESS sector (default: download first available)")
    parser.add_argument("--out-dir", type=str, default="data", help="Output data directory")
    parser.add_argument("--plots-dir", type=str, default="plots", help="Output plots directory")
    parser.add_argument("--period-min", type=float, default=0.5, help="BLS minimum period search (days)")
    parser.add_argument("--period-max", type=float, default=15.0, help="BLS maximum period search (days)")
    parser.add_argument("--detrend-window", type=float, default=0.5, help="Detrending Savitzky-Golay window in days (default 0.5)")
    args = parser.parse_args()
    
    try:
        run_pipeline(
            tic_id=args.tic,
            sector=args.sector,
            out_dir=args.out_dir,
            plots_dir=args.plots_dir,
            period_min=args.period_min,
            period_max=args.period_max,
            detrend_window=args.detrend_window
        )
    except Exception as e:
        print(f"\nERROR running pipeline: {str(e)}")
        import traceback
        traceback.print_exc()
