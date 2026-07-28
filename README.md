# Delay-Aware Predictive Vertical Handover for O-RAN Integrated TN-NTN Networks

This repository contains the complete, parameterized MATLAB simulation framework for evaluating Terrestrial to Non-Terrestrial Network (TN-NTN) Vertical Handovers (VHO). The codebase is specifically designed to model uncoordinated macro-cell interference under 3GPP Rural Macro (RMa) topologies and evaluate the proposed Delay-Aware Predictive Mobility framework executing as an O-RAN Near-RT RIC xApp.

---

## Overview

Routing traffic from a fading terrestrial cell edge to a Geostationary (GEO) satellite introduces severe asymmetric propagation delays. Under realistic dense interference, traditional reactive handover triggers (3GPP A3 events) inherently fail due to massive execution margin compression. 

This simulator provides the environment to reproduce the findings of our manuscript, offering:
* **3GPP-Calibrated RMa Interference Modeling:** Accurately simulates the dynamic spatial bottlenecks introduced by adjacent macro-cells.
* **Filter-Based and AR(1) Channel Tracking:** Implements L3 filtering alongside a computationally efficient Minimum Mean Square Error (MMSE) AR(1) forecaster.
* **Degradation-Aware Adaptive TTT Logic:** Dynamically scales the Time-to-Trigger (TTT) hysteresis based on the projected degradation slope to secure multi-second execution windows without inflating Ping-Pong Rates (PPR).
* **Supplementary MIMO Formulations:** Exploratory scripts incorporating 8x8 Uniform Planar Array (UPA) beamforming, provided for extended baseline testing beyond the abstracted 3GPP sector models utilized in the core manuscript.

---

## Repository Architecture

**Note on Reproducibility:** The `_14_5km` and `_NoiseOnly` script variants were exclusively utilized to generate the core figures, tables, and performance evaluations reported in the manuscript. All other topologies (3km, 4.5km, and MIMO variants) are included purely as supplementary configurations for extended community testing.

The simulation scripts are categorized into four primary evaluation branches to facilitate peer review and community benchmarking.

### 1. Proposed AR(1) Predictive Frameworks
These scripts execute the core predictive xApp logic, featuring deterministic geometry precomputation, spatial gradient tracking, and adaptive TTT scaling.
* `Predictive_AR1_RMa_14_5km.m`: Evaluates the AR(1) predictor over the expanded 14.5 km RMa deployment with 4 uncoordinated interferers.
* `Predictive_AR1_RMa_3km.m`: Adapts the predictive framework for a denser 3 km Inter-Site Distance (ISD) featuring 6 interferers and a horizon-aware forecast clamp.

### 2. Legacy 3GPP Baselines (Reactive Mobility)
Standard reactive mobility implementations utilized to benchmark execution margin failures.
* `Legacy_3GPP_RMa_14_5km.m`: The primary reactive baseline evaluated at the 14.5 km ISD without predictive logic.
* `Legacy_3GPP_RMa_4_5km.m`: A reactive baseline variant evaluating intermediate spatial decorrelation at a 4.5 km ISD.
* `Legacy_3GPP_RMa_3km_Extract.m`: Evaluates the 3 km dense deployment while extracting exact SINR state vectors at the precise execution point.

### 3. Advanced MIMO Formulations
Extensions of the legacy baseline that replace generic sector abstraction with explicit multi-antenna array factor calculations.
* `Legacy_3GPP_MIMO_DynamicSweep.m`: Implements an 8x8 UPA where interfering gNBs dynamically sweep beams toward randomized user coordinates within their sectors.
* `Legacy_3GPP_MIMO_FixedWeights.m`: Implements the 8x8 UPA utilizing static interference weights pointing at specific boresight azimuths.

### 4. Idealized Benchmarks (Ablation Studies)
Simulations stripping away macroscopic interference to evaluate pure thermal-noise-limited channel bounds (utilized for Figure 1 ablation analysis).
* `Predictive_AR1_NoiseOnly.m`: The proposed predictive framework evaluated without macro-cell interference.
* `Legacy_3GPP_NoiseOnly.m`: The standard reactive protocol evaluated under idealized noise-limited conditions.

---

## Prerequisites and Usage

### Requirements
* **MATLAB** (R2021a or newer recommended).
* No additional specialized toolboxes are required; all spatial fading, filtering, and statistical fitting functions are built utilizing core MATLAB mathematical libraries.

### Execution
Each file is architected as a standalone, parameterized function. To execute a simulation, call the specific function passing the required hysteresis boundaries and vehicular kinematics. 

**Example Call:**
```matlab
% Evaluate the 14.5 km AR(1) Predictor at 60 km/h with a 4.0s execution delay target
HOM = 9.3;      % Forward Handover Margin (dB)
HOM2 = 5.8;     % Backward Handover Margin (dB)
TTT = 2500;     % Forward Time-to-Trigger (ms)
TTT2 = 5000;    % Backward Time-to-Trigger (ms)
v = 60;         % UE Velocity (km/h)
tau_exec = 4.0; % Structural execution delay (s)

[TT_mu_value, TT_sigma_value, PPR, transition_time_seconds] = Predictive_AR1_RMa_14_5km(HOM, HOM2, TTT, TTT2, v, tau_exec);
```

### Key Outputs
* `TT_mu_value` / `TT_sigma_value`: The Gaussian fitted mean and standard deviation of the transition time margin.
* `PPR`: The aggregate signaling Ping-Pong Rate.
* `transition_time_seconds`: The raw execution margin arrays utilized for Cumulative Distribution Function (CDF) generation.
---

## Acknowledgments & Usage

This codebase is provided for academic review, reproducibility, and community benchmarking purposes. 

The strict QoS reliability constraints and signaling benchmarks utilized for system evaluation in this repository are drawn directly from the **EU GOVSATCOM** mission-critical architecture requirements. 

If you utilize this simulation framework or find our evaluations helpful in your own research, please consider citing our manuscript:

```bibtex
@article{modi2026delayaware,
  title={Delay-Aware Predictive Vertical Handover for O-RAN Integrated TN-NTN Networks under 3GPP Inter-Cell Interference},
  author={Modi, Tanmay and Giambene, Giovanni},
  journal={IEEE Access},
  year={2026}
}
```
