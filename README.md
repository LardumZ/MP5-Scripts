# MP5-Scripts

MATLAB system-identification scripts and experimental datasets for the **MP5** pendulum pitch-control project.

## Directory Layout

```text
Arduino/
├── design_pid.py                          (Python 2-DOF PI-D design, Ch. 5 tables & plot generator)
├── figures/                               (9 generated 300-DPI Chapter 5 PNG figures)
├── limit_switch_breadboard.html           (Interactive breadboard diagram for future D2/D3 split)
├── log_serial.ps1                         (Windows PowerShell 115200-baud serial terminal & CSV logger)
├── log_serial.py                          (Cross-platform Python/pyserial serial terminal & CSV logger)
└── mp5_pid_controller/
    └── mp5_pid_controller.ino             (Arduino Mega 2560 100 Hz Ch. 5.1 PID + SSI encoder firmware)
Pendulum experiments/
├── fit_Bx_horizontal_test.m
├── pid_*.csv                         (10 closed-loop PID step-response runs: 8 deg & 16 deg)
├── Free Oscilations/
│   ├── fitFixedBlockRingdown.m
│   ├── fitFixedBlockRingdown_old.m
│   └── Forsøg_*.csv                  (45 wet pendulum ringdown runs)
├── Free Osc no Water/
│   ├── fitFixedBlockRingdown.m       (identical copy for folder auto-detection)
│   └── Forsøg_*.csv                  (12 dry pendulum ringdown runs)
└── Voltage experiment/
    ├── fitMotorKb.m                  (Main script, USE THIS)
    ├── fitMotorInputGain_steadySpeed.m (Old incorrect version)
    ├── fitMotorInputGain.m           (Old incorrect version)
    ├── fitMotorInputGain_emil.m      (Old incorrect version)
    ├── Forsog_*.csv                  (5 motor step-voltage logs: 8–24 V)
    └── Forsøg 24v.txt                (raw 24 V serial log)
```

---

## Scripts and Functions

### 1. Horizontal Rail Damping (`Pendulum experiments/fit_Bx_horizontal_test.m`)
Estimates horizontal rail translational viscous damping (`Bx`) and constant sliding resistance (`Fc`) from hanging-mass travel-time trials (`1456.6 g` to `2765.5 g` over `0.3855 m`). Computes the preliminary linear steady-speed fit, the full nonlinear startup-transient fit (`Bx + Fc`), and a pure-viscous (`Fc = 0`) baseline comparison; prints a viscous-vs-constant resistance breakdown; plots a two-panel travel-time fit and residuals figure; and exports `Pendulum experiments/translational_damping_fit.pdf`.
- `predictTravelTimes`: Computes closed-form startup travel times for given `(Bx, Fc)` via `fzero`.
- `travelTimeLoss`: Evaluates the sum-of-squared travel-time residuals across all 15 runs (supports both 2-parameter `Bx + Fc` and 1-parameter `Fc = 0` fits).

---

### 2. Fixed-Block Pendulum Ringdown (`Pendulum experiments/Free Oscilations/fitFixedBlockRingdown.m`)
*(An identical copy is kept in `Pendulum experiments/Free Osc no Water/fitFixedBlockRingdown.m` so each dataset folder auto-detects when run directly.)*

Base-MATLAB pipeline (no toolboxes required) that fits the continuous-time state-space matrix `A` (state `[x; x_dot; theta; theta_dot]`) and physical pendulum parameters (`I_min`, `I_0`, `B_theta`, `Y`, `x0`, `x_pivot`, and per-session angle offsets) across fixed-position ringdown tests, accounting for position-dependent inertia `I(x) = I_min + m_b*(x - x_pivot)^2`, with leave-group-out cross-validation, 95% confidence intervals, and diagnostic plots.

- **Data loading & windowing:**
  - `parseReleaseFilename`: Parses both wet (`Forsøg_<trial>.<pos>mm.csv`) and dry (`Forsøg_<pos>[mm]_<trial>.csv`) filename conventions.
  - `hasValidRingdownPositions`: Checks whether a folder contains at least two distinct ringdown block positions.
  - `loadReleaseFolder`: Loads CSV traces, handles concatenated runs, prefers measured encoder `x` when valid, and groups runs into sessions.
  - `detectReleaseAndWindows`: Detects release/first-peak start times and extracts fitting windows.
  - `findLocalExtremaAfter`: Finds local turnaround peaks after a specified start time.
- **Pipeline & diagnostics:**
  - `fitReleaseFolder`: Orchestrates loading, per-position diagnostics, joint physical fitting, uncertainty propagation, cross-validation, reporting, and plotting.
  - `fitPerPositionDiagnostics`: Independently estimates `(d, w, theta_eq)` per block position for comparison against the joint model.
  - `perPosLoss`: QR-projected per-position damped-sinusoid least-squares loss.
  - `printSummary`: Prints estimated `A`, physical parameters with 95% confidence intervals, and cross-validation metrics.
  - `plotDiagnostics`: Generates per-position fits, residuals, equilibrium curvature, and inertia/frequency trend figures.
- **Joint physical model & optimization:**
  - `fitJointPhysicalModel`: Runs multi-start Levenberg–Marquardt optimization (with optional Huber IRLS weighting) to fit the joint physical model.
  - `estimateInitialEquilibrium`: Estimates initial `(Y, x0, session offsets)` from per-position equilibrium angles via `atan2` geometry.
  - `packParameters` / `unpackParameters`: Maps constrained physical parameters (`I_min`, `B_theta`, `Y`, `x0`, `x_pivot`, `offs`) to and from an unconstrained optimization vector.
  - `solveJointLM`: Executes optimization, optionally computes parameter covariance/CIs, and propagates uncertainties.
  - `runLevenbergMarquardt`: Custom damped Gauss-Newton / Levenberg–Marquardt solver with finite-difference Jacobians.
  - `evalModelResiduals`: Evaluates joint-model predicted angles and weighted residuals across all runs.
  - `computeRunWeights` / `applyPerSampleWeights`: Computes uniform or per-position balanced run weights and applies IRLS sample weights.
- **Uncertainty & cross-validation:**
  - `computePhysicalCI`: Estimates parameter covariance and 95% confidence intervals via numerical Jacobian QR decomposition.
  - `evalPhysicalResiduals`: Wrapper returning unweighted physical residuals for Jacobian estimation.
  - `propagateLinearizedCI`: Propagates physical parameter covariance to `I_0`, `A(4,1)`, `A(4,3)`, and `A(4,4)`.
  - `runCrossValidationSuite`: Runs leave-one-position-out and/or leave-one-trial-out cross-validation.
  - `runLeaveGroupOutCV`: Performs group-holdout refits and computes out-of-sample RMSE metrics.

---

### 3. Legacy Fixed-Block Ringdown (`Pendulum experiments/Free Oscilations/fitFixedBlockRingdown_old.m`)
Earlier ringdown script that fits a single shared decay rate `d` and natural frequency `w` across all block positions (assuming constant `I_0`) to estimate `A`, `I_0`, and `B_theta`.
- `fitReleaseFolder`: Loads CSV files, runs a grid search followed by `fminsearch`, and prints `A` and physical estimates.
- `releaseLoss`: QR-projected least-squares loss eliminating per-run transient coefficients.
- `plotReleaseFits`: Plots measured vs. fitted sensor angles and residuals for each position.

---

### 4. Motor Back-EMF, Torque Constant & Startup Inertia (`Pendulum experiments/Voltage experiment/fitMotorKb.m`)
Primary base-MATLAB motor identification script. Extracts steady-state velocity plateaus (`>= 90%` of peak speed) across `8 V`–`24 V` stroke logs to identify back-EMF/torque constant `K_b`, total damping `B_tot`, startup time constant `tau`, effective translational mass `m_eff` (and reflected rotor/screw inertia `J_m`), and state-space entries `A(2,2)` and `B`.
- `longestTrueRun`: Finds the longest contiguous plateau interval exceeding the peak-speed fraction threshold.
- `startupLoss`: Computes sum-of-squared startup/plateau position residuals to fit the shared time constant `tau`.

---

### 5. Motor Force Gain — Steady-Speed Window (`Pendulum experiments/Voltage experiment/fitMotorInputGain_steadySpeed.m`)
Estimates motor force gain `k_F`, equivalent `k_b`, electrical/total damping, and `A(2,2)`/`B` over a fixed steady-speed window (`steadyWindowSec`), evaluating both roots of the steady-speed quadratic equation and plotting fits and residuals.
- `gainFromSpeed`: Solves for the lower and upper steady-speed force-gain roots of `R*c*k_F^2 - k_F + B_x*c = 0`.
- `readMotorLog`: Fallback parser for raw `.txt` serial logs when CSV files are absent.

---

### 6. Motor Startup Gain — Early Variants (`fitMotorInputGain.m` & `fitMotorInputGain_emil.m`)
- **`fitMotorInputGain.m`**: Earlier startup-window (`0–100 ms`) linear estimator for `k_b` and `B` that projects out per-stroke initial velocity `v0*t` (neglecting damping and reflected rotor inertia).
  - `readMotorLog`: Fallback parser for raw `.txt` serial logs.
- **`fitMotorInputGain_emil.m`**: Variant of `fitMotorInputGain.m` adding per-run measured-vs-fitted displacement plots and RMSE diagnostics over the `0–100 ms` startup window.
  - `readMotorLog`: Fallback parser for raw `.txt` serial logs.

---

### 7. Arduino Mega 2560 PID Controller & Python Design (`Arduino/`)
- **`Arduino/design_pid.py`**: Pure-Python (stdlib-only) discrete 2-DOF PI-D controller design (`Ts = 10 ms`, `100 Hz`), nonlinear verification (saturation, 10-bit ADC quantization + noise, `±0.83 V` Coulomb friction, torque disturbance, and unmodeled inertial-coupling zeros), full Chapter 5.1/5.3 numerical tables (`--no-plots` supported), and optional 300-DPI `matplotlib` figure export into `Arduino/figures/` (9 PNGs matching Overleaf's Chapter 5 filenames).
- **`Arduino/mp5_pid_controller/mp5_pid_controller.ino`**: Complete Arduino Mega 2560 firmware implementing the standard Chapter 5.1 / 5.3.2 / `pendulumPID.m` 100 Hz discrete 1-DOF PID control law (`Kp=32.0`, `Ki=1.0`, `Kd=0.0`, `Tf=0.10 s`, conditional integration anti-windup, live `p <kp> <ki> <kd> [tf]` tuning), 16 kHz Timer1 Fast PWM (`Pin 11`), `DIR` (`Pin 8`), bit-banged 3-wire SSI for the 12-bit Broadcom AEAT-9012-S06 magnetic encoder (`CS=53, DO=50, CLK=52`) with multi-turn unwrapping, averaged `A1` potentiometer readout with interactive calibration & CRC-protected EEPROM persistence, hardware limit-switch ISR safety (`Pin 2` shared now, 1-line `#define` upgrade to dual `Pin 2`/`Pin 3`), and a 115200-baud UI-ready Serial command/CSV telemetry protocol.
- **`Arduino/log_serial.ps1`**: Zero-dependency PowerShell 5.1 interactive serial terminal and CSV telemetry logger (`COM4 @ 115200` default, optional `-FF <V>`) with logging OFF by default (`t 0` on boot), an automated `test <angle_deg> [sec] [label] [ff=<V>]` step-response command (0.5 s baseline + step + auto-stop + peak/final summary), and manual `log on [label]` / `log off` / `count` / `quit` local commands.
- **`Arduino/log_serial.py`**: Cross-platform Python (`pyserial`) replacement for `log_serial.ps1` supporting Linux/Ubuntu (`/dev/ttyACM*`, `/dev/ttyUSB*`), macOS, and Windows with automatic Arduino port detection (`--list-ports`, `--port`, `--ff`, `--echo-data`) and the same interactive commands (`test`, `log on/off`, `count`, `quit`).
- **`Arduino/limit_switch_breadboard.html`**: Interactive breadboard wiring diagram for the planned future upgrade to split the two limit switches onto independent `Pin 2` (`+x`) and `Pin 3` (`-x`) `10 kΩ` pull-down channels.

---

## Experimental Datasets

- **`Pendulum experiments/Free Oscilations/*.csv`** (45 files): In-water fixed-block pendulum ringdown runs at positions `-78 mm`, `-42 mm`, `0 mm`, `+32 mm`, `+64 mm`, `+65 mm`, `+112 mm`, `+115 mm`, and `+198 mm` (5 trials each).
- **`Pendulum experiments/Free Osc no Water/*.csv`** (12 files): Dry (no-water) pendulum ringdown runs at `0 mm` (5 trials) and `+198 mm` (5 trials), plus `Forsøg_001.csv` and `Forsøg_002.csv`.
- **`Pendulum experiments/Voltage experiment/`** (5 CSV files + `Forsøg 24v.txt`): Motor step-voltage stroke tests at `8 V`, `12 V`, `16 V`, `20 V`, and `24 V`.
- **`Pendulum experiments/pid_*.csv`** (10 files): Closed-loop Arduino PID step-response logs (`pid_8deg_1..5` and `pid_16deg_1..5`).
