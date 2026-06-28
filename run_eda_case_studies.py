"""
TESS EDA Case Studies Runner
Author: Antigravity AI
Date: June 2026

Runs the TESS EDA pipeline for three representative targets:
1. Confirmed Exoplanet: WASP-18b (TIC 100100827)
2. Eclipsing Binary: TIC 272270551
3. Active Star (Flares & Spots): AU Mic (TIC 441462507)
"""

import os
import sys
import pandas as pd
from tess_eda import run_pipeline

def main():
    # Define our three case studies from the notebook requirements
    case_studies = [
        {
            "tic": 100100827,
            "name": "WASP-18b",
            "type_desc": "Confirmed Exoplanet (Hot Jupiter)",
            "detrend_window": 0.5
        },
        {
            "tic": 239187696,
            "name": "YY Gem",
            "type_desc": "Eclipsing Binary Star",
            "detrend_window": 0.5
        },
        {
            "tic": 441420236,
            "name": "AU Mic",
            "type_desc": "Active Star (Spots and Flares)",
            "detrend_window": 0.5
        }
    ]
    
    print("======================================================================")
    print("                    TESS EDA Case Studies Runner                      ")
    print("======================================================================")
    
    summary_data = []
    
    for target in case_studies:
        tic = target["tic"]
        name = target["name"]
        desc = target["type_desc"]
        window = target["detrend_window"]
        
        print(f"\n======================================================================")
        print(f"PROCESSING: {name} ({desc}) | TIC ID: {tic}")
        print(f"======================================================================")
        
        try:
            results_df = run_pipeline(
                tic_id=tic,
                sector=None, # Downloads the first available SPOC sector
                out_dir="data",
                plots_dir="plots",
                period_min=0.5,
                period_max=15.0,
                detrend_window=window
            )
            
            # Record for final summary
            row = results_df.iloc[0].to_dict()
            row['case_study_name'] = name
            row['case_study_desc'] = desc
            summary_data.append(row)
            
            print(f"SUCCESS: Completed processing for {name}")
            
        except Exception as e:
            print(f"ERROR: Failed processing for {name} (TIC {tic})")
            print(f"Details: {str(e)}")
            
    # Save a master summary of all run cases
    if summary_data:
        summary_df = pd.DataFrame(summary_data)
        summary_path = os.path.join("data", "case_studies_summary.csv")
        summary_df.to_csv(summary_path, index=False)
        print("\n======================================================================")
        print("CASE STUDIES SUMMARY:")
        print("======================================================================")
        for _, r in summary_df.iterrows():
            print(f"{r['case_study_name']} ({r['case_study_desc']}):")
            print(f"  Detected Period: {r['period']:.4f} days")
            print(f"  Transit Depth  : {r['depth']*100:.3f}%")
            print(f"  Planet Radius  : {r['r_planet_earth']:.2f} R_earth")
            print(f"  HZ Status      : {r['hz_status']}")
            print(f"  Classification : {r['planet_type']}")
            print(f"  BLS SDE Score  : {r['sde']:.2f}")
            print(f"  Stellar Temp   : {r['teff']:.0f} K")
            print(f"----------------------------------------------------------------------")
        print(f"Saved master summary to {summary_path}")

if __name__ == "__main__":
    main()
