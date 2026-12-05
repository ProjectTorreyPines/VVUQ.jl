# Whole-shot validation

Validation of FUSE simulations of a whole discharge against experiment, with uncertainty bands from the input
uncertainties. A digital twin follows a discharge in time, so its accuracy has to be known through current ramp,
L-H transition and flat-top, not only on selected time slices. The discharge is simulated in two ways:

- **Series of stationary slices.** A stationary solve (`ActorStationaryPlasma`: core transport, free-boundary
  equilibrium, sawtooth flattening) on single time slices through the discharge, with the sources of each slice. The
  pedestal is the measured one (profiles kept outside rho = 0.8) or, as an option, predicted.
- **Time-dependent simulation.** One simulation of the discharge in time (`ActorDynamicPlasma`: current diffusion,
  equilibrium, transport, sources and sawteeth evolved in steps of 25 ms) with a predicted pedestal.

Both take the same choice of models. Core transport is a flux match of temperatures, density and rotation with the
TGLF-NN or the GKNN surrogate, or FINN, a network that gives the flux-matched gradients directly. The pedestal is
predicted either by EPED-NN, with the times of the confinement transitions taken from the measurement, or by the
pedestal predictor of the digital twin (fuse29), which takes the actuators only and decides the confinement mode
itself.

The 1 sigma band of a result comes from the input uncertainties in one of two ways. Where the models run on a FUSE
data structure of dual numbers, every result comes with its derivative with respect to each uncertain input and the
band is linear: `sqrt(sum_k (dy/dln(theta_k) * sigma_k)^2)`. Otherwise it is the spread of an ensemble of runs with
sampled inputs, which also checks the linear band where the response is not linear.

The band covers the uncertainty of the inputs only, not that of the models. With the fuse29 pedestal the measured
profiles do not enter the pedestal, so the band is narrow (a few percent of the stored energy, against 13 to 17 %
with the measured pedestal); the uncertainty of the predictor itself is not in it.

## Models

Core transport (`--fidelity`):

| Value | Model | Band |
|---|---|---|
| `TGLFNN`, `GKNN` | flux match with the TGLF-NN or the GKNN surrogate | linear (dual numbers) |
| `FINN` | network that predicts the flux-matched gradients of Te, Ti and the electron density in one pass, without a flux-match iteration; rotation is the measured one. In the time-dependent simulation its gradients are relaxed (`--finn_relax`) | ensemble |

Pedestal (`--pedestal`):

| Value | Model | Band |
|---|---|---|
| `none` | measured profiles kept outside rho = 0.8 (stationary slices only) | linear |
| `dynamic` | EPED-NN in H-mode, fixed pedestal-to-core energy fraction in L-mode, switched at the **measured** times of the L-H and H-L transitions | linear |
| `fuse29` | the pedestal predictor of the digital twin: a recurrent network that gives the electron density, Te and Ti at rho = 0.85 and the confinement mode from the actuators (beam power and torque, EC power, coil currents, gas valve flows, field). No measured transition times: the predictor decides when the plasma is in H-mode | ensemble |

The workflow runs FINN and the fuse29 predictor on floating-point numbers. For them the band is the spread of an
ensemble of runs with sampled inputs (`--ensemble N`, at least three members), which also covers what a derivative
cannot: a predicted L-H transition that moves in time with the inputs. `FINN` with `fuse29` is the fully predictive
and fastest combination. (FUSE later than 1.2.2 can carry dual numbers through both networks; the workflow does not
use that yet.)

**The fuse29 predictor and its inputs.** Its state depends on the history, so for a stationary slice it is run from
the start of the discharge to the time of the slice on the actuator histories (`db/<shot>/actuators.json`, written by
`prepare`). The prediction depends on the actuators only, so it is applied once per slice and the core is solved
inside it. The flows of the five gas valves are not in the export; the fetch stage reads them separately, and
`prepare` puts them in the pulse schedule (`pulse_schedule.density_control`) next to the beam and EC power. In the
time-dependent simulation the predictor reads the gas flows and the EC power from there. This needs a FUSE later than
1.2.2: FUSE 1.2.2 reads the gas flows from `gas_injection`, which a time-dependent simulation holds at their values
at its start, and the predicted pedestal is then wrong. Do not use time-dependent `fuse29` results from FUSE 1.2.2.

**FINN in the time-dependent simulation.** FINN replaces the core profiles at every step, and its inputs depend on
those profiles, so without damping the profiles can alternate between hot and cold from step to step until the run
fails. `--finn_relax` (default 0.7) mixes the predicted gradients with the present ones. It needs the `relax` option
of `ActorFINN` (FUSE later than 1.2.2); with an older FUSE the run is not relaxed and a warning says so. The
stationary solves are not relaxed. A smaller value damps more but makes the core lag a fast change of the pedestal.
FINN has no time lag of its own: it follows every 50 ms change of the predicted pedestal at once, so its traces are
less smooth than those of the flux-matched models.

| File | Content |
|---|---|
| `lists/d3d_200000.txt` | the listed discharge: DIII-D 200000, stationary slices between 0.6 and 6.6 s. Not in the repository: see "Data" |
| `workflow.toml` | list with checksum, phases of the discharge, table of input uncertainties |
| `run.jl` | command line |
| `src/` | the stages |

## Run it

```bash
julia --project=. -e 'using Pkg; Pkg.develop(path="../.."); Pkg.instantiate()'
julia --project=. run.jl d3d_200000 --workdir WORK
```

From Julia: `include("src/WholeShot.jl"); WholeShot.validate("d3d_200000"; workdir="WORK")`.

Stages (`--stage fetch,prepare,run,analyze`; each one keeps what is already there):

| Stage | What it does | Output in the work folder |
|---|---|---|
| `fetch` | one export of the discharge through the Fusion Data Platform (needs `fdp login`) | `h5/` |
| `prepare` | inputs of the stationary solves: every fourth equilibrium time of the listed range with at least 0.5 MW of deposited beam and EC power and 0.3 MA of current; history of the confinement modes; actuators over the whole discharge | `db/<shot>/` |
| `run` | the simulations, on Float64 and on dual numbers | `results/<shot>/stationary_<pedestal>_<model>/slice_<ms>.json`, `results/<shot>/time_dependent_<pedestal>_<model>/traces.json` |
| `analyze` | phase table, figures, movies | `analysis/<shot>/` |

Options (`--help` lists all):

| Option | Meaning | Default |
|---|---|---|
| `--mode` | `stationary`, `time_dependent` or both | both |
| `--fidelity` | `TGLFNN`, `GKNN`, `FINN`, comma-separated | `TGLFNN,GKNN` |
| `--pedestal` | `none`, `dynamic`, `fuse29`, comma-separated. The time-dependent simulation runs those other than `none` (`dynamic` when there is none) | `none` |
| `--slices` | subset of the stationary slice times in ms | all |
| `--t_start`, `--t_end` | window of the time-dependent simulation in s | the whole shot |
| `--ensemble` | runs with sampled inputs: per time-dependent simulation, and per stationary slice for FINN and fuse29 | 0 |
| `--algorithm`, `--step_limit` | solver of the flux matcher, in the stationary solves and at every step of the time-dependent simulation, and the largest relative change of a normalized gradient per iteration of the `simple` solver | `simple`, 0.25 |
| `--finn_relax` | time-dependent simulation with FINN: relaxation of the predicted gradients towards the present ones, in (0, 1]; 1.0 = none (see "Models") | 0.7 |
| `--max_iterations` | iteration limit of the flux matcher in the stationary solves | 500 |
| `--n_workers` | worker processes of the run stage | 16 |

The stationary solves are many short tasks (a minute to a few minutes each on Float64, more on dual numbers); a
time-dependent simulation is one long task per model, and each ensemble member is one more. Run the stages on a compute
node. A time-dependent run takes several GB of memory per worker: an ensemble of 30 with 31 workers used about 330 GB,
so run one ensemble per node.

## Phases and metrics

The errors are averaged over phases of the discharge. Their boundaries are not stored: the prepare stage takes them
from the data of the discharge (the plasma current, and the measured L-H and H-L transitions), with two rules from
`workflow.toml`:

| Phase | Time |
|---|---|
| `current_ramp` | before the current flat-top, which starts where the current first reaches 98 % of its flat-top value |
| `L_mode` | from the start of the current flat-top to the first L-H transition |
| `early_H_mode` | the first 0.85 s of the H-mode |
| `flat_top` | from then to the first back-transition or the end of the current flat-top, whichever is first |

FINN is not trained on current-ramp conditions. Its time-dependent simulation starts at the start of the current
flat-top, and its stationary solves count from there, so FINN has no `current_ramp` entry.

For every simulation and phase, `analysis/<shot>/phase_metrics.csv` gives the mean relative error of the thermal stored
energy, the mean 1 sigma from the inputs in percent of the prediction, the mean deviation from the measurement in
sigma, and a verdict: `inside` the band (deviation up to 1 sigma), `marginal` (up to 2 sigma) or `outside`. A deviation
outside the band is model error; inside it, the inputs cannot tell prediction and measurement apart.

- **Stationary slices** count when the flux match passes the convergence gate of the core transport workflow on
  Float64 and on dual numbers, the Jacobian of the flux match is well conditioned and the derivative iteration of the
  stationary solve converged. FINN has no iteration and every slice counts. Without dual numbers (FINN, fuse29) the
  band of a slice is the spread of its ensemble.
- **Time-dependent simulation.** The linear band is used where it is usable over nearly the whole simulation (sigma
  below half of the stored energy at more than 95 % of the times). Otherwise the spread of the ensemble is used, when
  one was run with at least three members; otherwise the row has no band.

With `--reference`, the values of a reference run are printed under each row: `--reference d3d_200000_phase_metrics`
for the reference run of the listed discharge (see "Data"), or the `phase_metrics.csv` of a run of your own.

## Input uncertainties

`[uncertainties]` in `workflow.toml`, 1 sigma as a fraction of the nominal value:

| Input | 1 sigma | What is scaled |
|---|---|---|
| Te | 12.5 % | electron temperature: profile, pedestal targets, replayed values |
| Ti | 20 % | ion temperature, likewise |
| ne | 12.5 % | electron and thermal ion densities, line-average and pedestal density targets |
| rot | 10 % (placeholder) | toroidal rotation |
| Zeff | 10 % (placeholder) | impurity content at fixed electron density |
| Pnb | 10 % | beam sources and beam power |
| Pec | 5 % | EC sources and EC power |
| B0 | 2 % (placeholder) | vacuum field, with it the toroidal flux and q |
| Ip | 2 % (placeholder) | plasma current at fixed shape |

The measured stored energy carries the same uncertainties: electron and ion parts combined in quadrature with the
density.

## What is not differentiated

With `--pedestal dynamic` the times of the L-H transitions are prescribed from the measurement and stay plain numbers.
With `--pedestal fuse29` the predictor decides the confinement mode from the value of its H-mode probability, a
discrete decision that no derivative describes; the ensemble covers it. Sawtooth timing and inversion radius follow
the values, not the derivatives. Where the response to an input is not linear over its 1 sigma
(an irregular L-mode phase, for example), the linear band is not valid and the ensemble is the measure.

## Data

DIII-D lists and reference results are kept in the origin of the Fusion Data Platform and not in this repository.
`workflow.toml` declares the list with its checksum and, once it is published, its `origin` address. Give it to
`run.jl` by name, as above: with `VVUQ_LIST_SOURCE=origin` it is downloaded from the origin, otherwise a copy is
expected at `lists/d3d_200000.txt` (ask the maintainers for one until the origin is filled). A list file of your own
works as well: one line `D3D <shot> <t_start_ms> all t_start_ms=<ms> t_end_ms=<ms>` per discharge.

The figures and movies in `analysis/` show measured profiles. They belong to the work folder and are not part of this
repository. The phase metrics of the reference run (`reference/d3d_200000_phase_metrics.csv`) are declared in
`workflow.toml` and resolved like the list: from the origin, or from a copy placed at that path.
