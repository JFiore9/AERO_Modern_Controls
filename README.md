# AERO 625 — LQ Control of a 3-DOF Articulated Arm

Semester project for AERO 625 (Modern Control of Aerospace Systems), Texas A&M University, Fall 2026.

The project designs and compares discrete-time linear-quadratic (LQ) controllers for a 3-DOF articulated arm during a pick-and-place task. The arm is linearized about a single pick pose, actuated through first-order torque actuators, and sampled at 500 Hz. Each controller is designed in two forms. The joint-space form commands joint angles; the task-space form commands the end-effector position. Both forms are then tested against a payload whose mass was not included in the model.

## The plant

The arm is a made-up three-link manipulator sized to resemble the Franka Research 3 (FR3):

| Joint | Motion | Link length | Link radius | Link mass |
|---|---|---|---|---|
| θ₁ | base yaw (vertical axis) | 0.33 m | 0.06 m | 4.0 kg |
| θ₂ | shoulder pitch (+ raises) | 0.32 m | 0.05 m | 3.0 kg |
| θ₃ | elbow pitch | 0.30 m | 0.04 m | 2.0 kg |

Each link is a uniform cylinder. With three joints, the 3×3 Jacobian from joint rates to hand velocity is square, and the dynamics can be derived by hand. Every physical parameter is defined in a single place, `functions/robotModel/arm3Params.m`.

**Linearization (pick pose).** q₀ = [0, 0.1228, −1.2365] rad puts the hand 0.45 m out and 0.10 m up. The state is

$$x = [\theta_1,\ \theta_2,\ \theta_3,\ \dot\theta_1,\ \dot\theta_2,\ \dot\theta_3,\ \tau_1,\ \tau_2,\ \tau_3]^T$$

where the three torque states come from first-order actuators augmented onto the rigid-body model.

**Actuator and sampling assumptions.** These are conservative and taken from the FR3:

- Actuator time constant: 5 ms
- Sample period: T = 2 ms (500 Hz), discretized with a zero-order hold
- Torque-rate limit: 1000 N·m/s per joint (FR3)
- Torque limits: [10, 30, 15] N·m

The simulations use the ideal, unconstrained controller. Actuator torque and torque-rate limits are only checked and flagged to confirm the response is physically consistent; they are not enforced.

## Controllers

Every controller has a joint-space version (`joint_*.m`) and a task-space version (`task_*.m`):

| Controller | Description |
|---|---|
| `SDR` | Steady-state disturbance rejection (regulator about the pick pose) |
| `PI_SDR` | SDR with integral action |
| `NZSP` | Nonzero set point (command following) |
| `PI_NZSP` | NZSP with integral action |
| `PI_CRW_NZSP` | PI NZSP with control-rate weighting (the LQ input is torque rate) |

Most controllers also come in these variants:

- `*_misModeledMass.m` runs the same gains on a plant that carries a payload missing from the design model (2 kg in the robustness analysis).
- `*_sinusoid_*.m` tracks a sinusoidal command instead of a step.

**Command.** The joint-space and task-space NZSP designs command the same move. The box rotates 90° in yaw, from x = +0.45 m to y = +0.45 m, and is then lifted straight up within the linearization bound. The task-space controllers command the end effector in cylindrical coordinates (ρ, θ₁, z) through the linear Jacobian at the pick pose, with output matrix H = [J 0 0].

**Requirements on the correctly modeled plant:**

- 4 s settling time.
- 0% overshoot for controllers without integral action. PI controllers may overshoot up to 10% so they can remove payload steady-state error.
- Task-space controllers must reach the command within the settling time while staying within the actuator limits. They use a 2 mm settling band on ρ.
- Mismodeled-mass cases run with the nominal gains, without retuning.

## Repository layout

```
AERO_Modern_Controls/
├── startup_class.m              Adds functions to the MATLAB path (see Setup)
├── Joint Space Controllers/     joint_*.m: one standalone script per controller
├── Task Space Controllers/      task_*.m: task-space counterparts
├── functions/
│   ├── robotModel/              arm3Params, mass matrix, gravity, Coriolis,
│   │                            Jacobian, rigidBodyTree model for cross-checks
│   ├── stateSpace/              linearization, pose selection, open-loop and
│   │                            modal analysis, discretization, closed-loop
│   │                            analysis, LaTeX table writers
│   ├── control/                 lqrdjv (discrete LQ with cross-weighting),
│   │                            qpmcalc (NZSP quad-partition matrix)
│   └── plotting/                response plots, comparisons, limit checks,
│                                singular-value plots, SVG/PDF export
├── scripts/                     Analysis pipeline (run_01 … run_07) and utilities
├── report/                      Project definition, checkpoints, final slides
└── results/                     Generated output (git-ignored)
```

## Setup

**MATLAB requirements:** MATLAB with the Control System Toolbox. `buildArm3Tree` uses `rigidBodyTree`, so `run_01_validateDynamics` also needs the Robotics System Toolbox.

**Path setup.** The pipeline scripts call `startup_class`. It adds this repo's `functions/` folder and the sibling repo `Robot_ElectroTherm` to the MATLAB path, and warns if a function name exists in both repos. Clone the two repos side by side:

```
GitHub/
├── AERO_Modern_Controls/
└── Robot_ElectroTherm/
```

The controller scripts in `Joint Space Controllers/` and `Task Space Controllers/` add only this repo's `functions/` folder, so they run on their own.

**Python requirements (optional):** `numpy`, `scipy`, `matplotlib`.

## Running

### Analysis pipeline

Run the scripts in order. Each one checks for the outputs of the one before it.

| Script | Purpose |
|---|---|
| `run_01_validateDynamics` | Cross-validates the hand-derived M(q), G(q), C(q, q̇) against an independent `rigidBodyTree` model. **Run this first.** A sign error here silently corrupts every result after it. |
| `run_02_poseSweep` | Sweeps (θ₂, θ₃) over the joint limits, computing gravity stiffness and Jacobian conditioning, to choose linearization poses |
| `run_03_stateSpace` | Linear model at the pick pose: A, B, C, D; eigenvalues and modes; controllability and observability; modal decomposition (Checkpoint 1) |
| `run_04_discretize` | Selects the sample period, discretizes, and checks discrete controllability and observability (Checkpoint 2) |
| `run_05_closedLoop` | Runs all five joint-space and five task-space controllers and writes the closed-loop LaTeX tables, response PDFs, and comparison figures used in the report |
| `run_06_robustness` | Frequency-domain robustness: singular values of the loop broken at the plant input, checked against arm-specific specs (below) |
| `run_07_mismodeledRobustness` | Computes the actual multiplicative input error caused by the 2 kg payload and compares it with the run_06 bound and with what the loop can tolerate |

**Robustness specs used in `run_06`:**

- σ_min(L) ≥ 20 dB below 0.5 rad/s
- σ_min(L) crossover ≥ 1.5 rad/s
- σ_max(L) crossover ≤ 50 rad/s
- High-frequency bound m(ω) = |(jω + 15)/150|, saturating at 3.5
- min σ(I + L) ≥ 0.5

The robustness analysis covers the joint-space designs only.

### Running individual controllers

Every file in `Joint Space Controllers/` and `Task Space Controllers/` is a standalone script. Running one simulates the controller and saves its figure to `results/joint_space/` or `results/task_space/`.

To run the whole set:

```matlab
runAllControllers              % every joint_*.m and task_*.m
runAllControllers('sinusoid_') % only the sinusoid-tracking variants
```

A pass/fail log goes to `results/runAllControllers_log.txt`. Controllers whose closed loop is unstable are marked `UNSTABLE`.

### Utilities

- `scripts/makeSinusoidVideo.m` renders an MP4 animation of a joint-space controller tracking its command and writes it to `results/animations/`.
- `scripts/arm_sim.py` is a Python port of the joint-space controllers (ZOH discretization, `lqrdjv`, `qpmcalc`). It reads weights and models directly from the `.m` files.
- `scripts/make_plots.py` uses `arm_sim.py` to make joint-space comparison plots.
- `scripts/discrete_characteristics.py` is the Python version of `discreteCharacteristics.m`: discrete modal characteristics and a unit-circle plot.

## Report workflow

The report is written in LaTeX on Overleaf. After changing any controller, run `run_05_closedLoop` (and `run_06_robustness` if the change affects the SDR designs). Then upload the regenerated `results/` subfolders to Overleaf. The report's figures and tables come directly from these MATLAB outputs.

`results/` and `*.mat` files are git-ignored, so a fresh clone has no results until the scripts are run.

## Author

Justin Fiore, Department of Aerospace Engineering, Texas A&M University
