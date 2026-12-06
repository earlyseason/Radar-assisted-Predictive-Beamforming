# Radar-assisted predictive beamforming: MATLAB reproduction

## Figures 5-11 extension

Run `run_figures5_11('quick')` to check the new experiments, or
`run_figures5_11` for the default Monte Carlo counts. Independent entries are
`run_figures5_6`, `run_figures7_8`, and `run_figures9_11`.
See `FIGURES5_11_README.md` for equations, assumptions, output paths and limitations.
Figures 9-11 require Optimization Toolbox. Figure 4's entry and model are unchanged.

This folder implements the single-vehicle state evolution, processed radar
measurements, and an EKF/communication-rate simulation for Figure 4 of Liu et
al., 2020. Multi-vehicle power allocation is not included.

For the Figure 4 closed-loop simulation, run `run_figure4.m`. See
`FIGURE4_README.md` for the model, assumptions, time indices, and outputs.
The original `run_stage12.m` remains a state/measurement demonstration.

Run `run_stage12.m` in MATLAB. The script adds its own folder to the MATLAB
path, so it also works when launched by full path from another folder. For
example:

```matlab
run('C:/Users/haoning/Desktop/日常事务/radar_predictive_beamforming_matlab/run_stage12.m')
```

Do not run `radar_measurement.m` directly: it is a function that requires a
true state, transmit angle, power, and configuration as inputs. The script
plots the simulated true state and measurement errors and prints a comparison between an aligned beam
and a beam with a 5 degree error. The script leaves `cfg`, `truth`, `nominal`,
and `meas` in the MATLAB base workspace.

Functions:

- `paper_config`: values stated in Section V and Fig. 4-6.
- `state_step` / `generate_truth`: equation (30), with optional process noise.
- `steering_vector`: equations (4)-(5), unit-norm half-wavelength ULA.
- `radar_measurement`: equations (8)-(12), after matched filtering. Returns
  complex array data, delay, Doppler, conditional noise variances, and beam
  gain for an externally supplied transmit pointing angle.

All angles within functions are in **radians**. Power and noise are normalized:
`radarNoisePower = 1`, so 10 dB transmit SNR means `txPower = 10` in these
units. The process-noise values in the configuration are standard deviations;
`sigmaBeta` is interpreted as the root mean square magnitude of a circular
complex process perturbation. We use equation (30) for the simulator truth,
including process noise; the constant-RCS relation in equation (3) motivates
its beta evolution but is not separately imposed on a noisy trajectory.

The demo's transmit pointing angle comes from a noise-free open-loop
trajectory generated from the initial state. It is **not** taken from the
simulated true state. In the next stage it will come from the EKF prediction.
The array observation corresponds to equation (8), not a raw waveform. When
the beam response is effectively zero, delay/Doppler measurements are marked
invalid (`NaN`), because equations (11)-(12) imply unbounded uncertainty.
