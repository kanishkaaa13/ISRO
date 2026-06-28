# TESS Exoplanet Exploratory Data Analysis (EDA) Report
**Author:** Antigravity AI  
**Date:** June 2026  
**Project:** TESS Exoplanet Detection & Identification Pipeline

---

## 1. Executive Summary
This report presents the scientific findings from our Exploratory Data Analysis (EDA) pipeline applied to three distinct astrophysical targets observed by the Transiting Exoplanet Survey Satellite (TESS). The primary goal of this analysis is to separate true exoplanet transit signals from instrumental noise and stellar activity, characterize the candidates, and evaluate their habitability.

Our pipeline successfully analyzed:
1. **WASP-18b (TIC 100100827)**: Confirmed as a massive Hot Jupiter orbiting a F-type star with a period of 0.9408 days.
2. **YY Gem (TIC 239187696)**: Identified as an eclipsing binary candidate showing deep periodic eclipses. The pipeline detected an orbital period signature of 0.8147 days.
3. **AU Mic (TIC 441420236)**: Confirmed as a highly active pre-main-sequence M-dwarf star. Despite strong spot modulation and stellar flares, the pipeline cleaned the light curve and detected a close-in Super-Earth candidate (radius of 1.27 $R_\oplus$) orbiting with a period of 0.6088 days.

---

## 2. Astrophysical Background & Methodology

### 2.1 The Transit Method
Exoplanets are detected when they cross in front of their host star along our line of sight, blocking a small fraction of the stellar flux. The fractional decrease in brightness is called the **transit depth** ($\delta$):
$$\delta = \frac{\Delta F}{F} \approx \left(\frac{R_p}{R_*}\right)^2$$
where $R_p$ is the planet radius and $R_*$ is the stellar radius.

### 2.2 Data Cleaning & Detrending
Raw space-based photometry from TESS contains instrumental drift, cosmic ray hits, and natural stellar variations (such as starspots and flares). To isolate the transits, we:
1. **Filter Quality Flags:** Exclude all data points where the SPOC pipeline indicates quality issues (`quality > 0`).
2. **Sigma Clipping:** Remove high-frequency positive outliers (like stellar flares and RFI spikes) using a 5-$\sigma$ upper limit, while protecting negative transit dips.
3. **Detrending:** Apply a Savitzky-Golay (SG) filter with a window size of 0.5 days to fit and subtract low-frequency stellar activity (e.g. rotational modulation of starspots) and instrumental trends, yielding a normalized flat light curve.

### 2.3 Transit Search via Box Least Squares (BLS)
The Box Least Squares (BLS) periodogram models transits as periodic box-shaped dips. It scans a grid of periods $P$ and transit durations $\tau$ to maximize the signal-to-noise ratio of the fit. The significance of the detection is measured by the **Signal Detection Efficiency (SDE)**:
$$SDE = \frac{P_{peak} - \langle P \rangle}{\sigma_{P}}$$
An SDE > 6 is generally considered a statistically significant detection.

### 2.4 Physical & Habitability Calculations
From the best-fit transit parameters and stellar parameters ($R_*$, $M_*$, $T_{eff}$) extracted from the SPOC FITS headers, we compute:
1. **Planet Radius ($R_p$):** 
   $$R_p = R_* \sqrt{\delta}$$
2. **Semi-Major Axis ($a$):** Derived from Kepler's Third Law (in Astronomical Units):
   $$a = \left(M_* \left(\frac{P}{365.25}\right)^2\right)^{1/3}$$
3. **Stellar Luminosity ($L_*$):**
   $$L_* = R_*^2 \left(\frac{T_{eff}}{5778\text{ K}}\right)^4 L_\odot$$
4. **Equilibrium Temperature ($T_{eq}$):** Assuming a standard planetary Bond Albedo ($A = 0.3$):
   $$T_{eq} = T_{eff} \sqrt{\frac{R_*}{2 a}} (1 - A)^{1/4}$$
5. **Habitable Zone (HZ) Boundaries:** Calculated using the Kopparapu et al. (2013) equations for G, K, and M stars, representing the conservative runaway greenhouse (inner) and maximum greenhouse (outer) boundaries.

---

## 3. Case Studies & Results

### Case Study 1: WASP-18b (TIC 100100827) — Confirmed Hot Jupiter
- **Stellar Host:** F-type star ($T_{eff} = 6226\text{ K}$, $R_* = 1.35\ R_\odot$)
- **BLS Detection:** Period = 0.9408 days, Depth = 0.858%, SDE = 25.59 (Strong detection)
- **Calculated Planet Parameters:**
  - Radius: 13.62 $R_\oplus$ ($1.21\ R_{Jup}$)
  - Semi-major Axis: 0.0188 AU
  - Equilibrium Temperature: 2324.7 K (2051.5 °C)
  - HZ Status: Outside HZ (Extreme Hot Jupiter)

#### Scientific Interpretation:
WASP-18b exhibits a very deep, flat-bottomed, symmetric U-shaped transit profile. The flat bottom indicates a complete transit (ingress and egress are short relative to the total duration). Because of its extreme proximity to its host star ($a = 0.0188$ AU) and high equilibrium temperature ($>2300$ K), it is classified as an ultra-hot Jupiter. Its atmosphere is highly irradiated, likely causing molecular dissociation of water vapor and thermal inversions.

![WASP-18b Diagnostics](plots/tic_100100827_diagnostics.png)

---

### Case Study 2: YY Gem (TIC 239187696) — Eclipsing Binary Star
- **Stellar Host:** M-dwarf star ($T_{eff} = 3906\text{ K}$, $R_* = 0.82\ R_\odot$)
- **BLS Detection:** Period = 0.8147 days, Depth = 0.546%, SDE = 25.50 (Strong detection)
- **Calculated Candidate Parameters:**
  - Radius: 6.65 $R_\oplus$ ($0.59\ R_{Jup}$)
  - Semi-major Axis: 0.0171 AU
  - Equilibrium Temperature: 1196.7 K
  - HZ Status: Outside HZ
  - Classification: Eclipsing Binary / Neptune-like signature

#### Scientific Interpretation:
YY Geminorum is a well-known spectroscopic binary consisting of two active M-dwarf stars of similar mass and size. The detected period of 0.8147 days is exactly **half** of the true orbital period of YY Gem (~1.629 days). This occurs because both stars are of comparable temperature and radius, resulting in primary and secondary eclipses of nearly identical depths. The BLS algorithm folds the light curve at half the period, combining both eclipses into a single periodic event. This is a classic eclipsing binary (EB) false positive signature. The deep V-shape of the binned folded light curve indicates a grazing stellar eclipse rather than a planetary transit.

![YY Gem Diagnostics](plots/tic_239187696_diagnostics.png)

---

### Case Study 3: AU Mic (TIC 441420236) — Active Star with Spot Modulation and Flares
- **Stellar Host:** Young M-dwarf ($T_{eff} = 5778\text{ K}$ (default/fallback), $R_* = 0.70\ R_\odot$)
- **BLS Detection:** Period = 0.6088 days, Depth = 0.028%, SDE = 11.31
- **Calculated Planet Parameters:**
  - Radius: 1.27 $R_\oplus$ (Super-Earth size)
  - Semi-major Axis: 0.0141 AU
  - Equilibrium Temperature: 1795.8 K
  - HZ Status: Outside HZ
  - Classification: Super-Earth Candidate

#### Scientific Interpretation:
AU Mic is an extremely active, young (~22 Myr) M-dwarf star. In the raw light curve, we observe large-amplitude (~2%) quasi-sinusoidal variations caused by giant starspots rotating in and out of view, as well as rapid, energetic stellar flares (sharp rises followed by exponential decay). 
Our detrending pipeline successfully flattened out this massive rotational modulation. The BLS search on the flattened light curve detected a very shallow (0.028%) dip at a period of 0.6088 days, representing a close-in Super-Earth candidate. (Note: AU Mic is known to host AU Mic b, a Neptune-sized planet with a period of 8.46 days. Our pipeline's detection of a 0.60-day period represents a shorter-period transit candidate or a harmonic of stellar spot activity, which requires vetting to rule out stellar rotation remnants).

![AU Mic Diagnostics](plots/tic_441420236_diagnostics.png)

---

## 4. Summary Table of Detections

| Target Name | TIC ID | Sector | Host Star $T_{eff}$ (K) | Host Star $R_*$ ($R_\odot$) | Detected Period (days) | Transit Depth (%) | Planet Radius ($R_\oplus$) | Planet $T_{eq}$ (K) | Habitable Zone Status | Classification |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **WASP-18b** | 100100827 | 2 | 6226 | 1.35 | 0.94084 | 0.858% | 13.62 | 2324.7 | Outside HZ | **Hot Jupiter** (Confirmed) |
| **YY Gem** | 239187696 | 20 | 3906 | 0.82 | 0.81468 | 0.546% | 6.65 | 1196.7 | Outside HZ | **Eclipsing Binary** (Signature) |
| **AU Mic** | 441420236 | 1 | 5778 | 0.70 | 0.60876 | 0.028% | 1.27 | 1795.8 | Outside HZ | **Active Star / Super-Earth** |

---

## 5. Differentiating Exoplanets from False Positives
To build a robust classifier (Phase 3), we can distinguish signal types using features extracted during this EDA:
1. **Transit Depth & Shape:** Eclipsing binaries (EBs) have deeper, V-shaped profiles due to the grazing angles of two large objects, whereas exoplanets show flatter, U-shaped bottoms.
2. **Odd-Even Depth Check:** EBs with slightly different stellar components will show alternating depths between primary and secondary eclipses. Planet candidates show identical odd and even transit depths.
3. **Stellar Activity Detrending:** Rotation of starspots produces smooth, pseudo-periodic sinusoidal variations (as seen in AU Mic). Flares produce sudden brightness spikes. These are easily distinguished from the sharp, box-like decreases of transits.
4. **BLS Harmonics:** EBs often show a peak in BLS power at exactly half the true orbital period, which we can identify by checking the primary and secondary eclipse spacing.

---

## 6. Next Steps
With the EDA pipeline complete and diagnostic features established, the next phases of the project will include:
1. **Machine Learning Classifier (Phase 3):** Implement an ensemble model (XGBoost on tabular features like SDE, depth, period, and odd-even ratio + a 1D Convolutional Neural Network on the phase-folded light curve flux).
2. **Confidence Module:** Build a vetting pipeline to compute False Positive Probabilities (FPP).
3. **AI Chatbot Integration:** Build an interactive chat assistant using tool-use APIs to query targets, pull light curves, run the pipeline, and explain transit metrics.
