# Delay-Aware Predictive Vertical Handover for O-RAN Integrated TN-NTN Networks

> **Status (December 2026): early prototype code.** The scripts in this repository predate the current version of the manuscript, which is in preparation with Prof. Giovanni Giambene (University of Siena) and has not been submitted or published. They do not reproduce the results of the current manuscript. The consolidated simulator used for the manuscript will be released here when the paper is submitted.

This repository holds the first MATLAB prototypes of a simulator for vertical handover (VHO) from a terrestrial 5G cell (TN) to a GEO satellite link (NTN). The UE leaves the coverage of its serving cell in a 3GPP Rural Macro (RMa) deployment with co-channel interference from neighbouring cells, and a reactive handover rule is compared with a predictive one that adapts the time-to-trigger (TTT) to the expected degradation of the terrestrial SINR.

## Known limitations of these scripts

- The `Predictive_AR1_*` scripts do **not** implement the AR(1) shadowing forecast described in the manuscript. They extrapolate the slope of the L3-filtered SINR over a 1.5 s window and use the projected degradation to scale the TTT. The manuscript's predictor forecasts the shadow fading of each link with an AR(1) model and was written after these scripts.
- The interferer geometry, transmit-power calibration, handover execution-time model, outage definition and ping-pong metric used here have all been revised since, so the numbers these scripts produce differ from those in the manuscript.
- The prototypes describe the predictor as an O-RAN Near-RT RIC xApp. In the current manuscript the prediction and the VHO decision run at the UE-side SGW-C, and O-RAN only provides supporting network information.

## Files

| File | Content |
|---|---|
| `Predictive_AR1_RMa_14_5km.m` | Predictive prototype (slope-based TTT adaptation), 14.5 km ISD, 4 interferers |
| `Predictive_AR1_RMa_3km.m` | Same, 3 km ISD, 6 interferers |
| `Predictive_AR1_NoiseOnly.m` | Same, without interference |
| `Legacy_3GPP_RMa_14_5km.m` | Reactive baseline, 14.5 km ISD |
| `Legacy_3GPP_RMa_4_5km.m` | Reactive baseline, 4.5 km ISD |
| `Legacy_3GPP_RMa_3km_Extract.m` | Reactive baseline, 3 km ISD, with SINR extraction at the decision instant |
| `Legacy_3GPP_NoiseOnly.m` | Reactive baseline without interference |
| `Legacy_3GPP_MIMO_DynamicSweep.m` | Exploratory: 8x8 UPA interferers with beams sweeping across their sectors |
| `Legacy_3GPP_MIMO_FixedWeights.m` | Exploratory: 8x8 UPA interferers with fixed beams |
| `CorrelatedShodowing4FUNn_baseline.m` | Reference code of the earlier EuCNC'25 study (correlated shadowing traces after Kim and Han, 2002), shared by its authors and used here only for cross-checks; see the credit note below |

## Credit

`CorrelatedShodowing4FUNn_baseline.m` comes from the work behind G. Giambene, S. Nasirian, M. H. Nguyen, S. Barrachina-Muñoz and J. Mangues-Bafalluy, "Vertical Handover Scheme Evaluation for GOVSATCOM Systems," EuCNC/6G Summit 2025, pp. 482-487, doi:10.1109/EuCNC/6GSummit63408.2025.11037172. It is not part of this project's own code; please cite that paper if you use it.

## Usage

Each script is a MATLAB function (R2021a or newer, no toolboxes needed). Example:

```matlab
HOM = 9.3;  HOM2 = 5.8;     % forward / backward handover margins (dB)
TTT = 2500; TTT2 = 5000;    % forward / backward time-to-trigger (ms)
v = 60;                     % UE speed (km/h)
tau_exec = 4.0;             % prediction horizon (s)
[TT_mu, TT_sigma, PPR, TT] = Predictive_AR1_RMa_14_5km(HOM, HOM2, TTT, TTT2, v, tau_exec);
```

## Citation

Citation details will be added here once the paper is published. Until then, please contact the authors before using or citing results obtained with this code.
