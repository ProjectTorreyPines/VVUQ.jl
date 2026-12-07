# Neoclassical model validation

Does the neoclassical transport model change the predicted ion temperature, and which model agrees better with the
measurement? The same flux match of the temperatures is run twice on a frozen list of time slices, once with the
candidate neoclassical model (Yancc-NN, a neural-network surrogate of drift-kinetic solutions) and once with the
baseline (the Hirshman-Sigmar formula), with everything else the same. The predicted ion temperature of the two is
compared with the fitted one on the slices that are flux-matched with both.

The question matters at low aspect ratio: in MAST the ion heat flux in the core is to a large part neoclassical, so
the predicted core ion temperature follows the neoclassical model.

The flux matches are those of the [core transport workflow](../core_transport), whose `fetch`, `prepare` and `run`
stages are reused: same inputs, same convergence gate, same settings of the device. Read its README for these.

## Files

| Path | Content |
|------|---------|
| `lists/mast_100.txt` | 100 MAST time slices, one per shot (public FAIR MAST archive); the list of the core transport workflow |
| `reference/mast_neoclassical_metrics.csv` | per-slice metrics of the reference run, both models |
| `workflow.toml` | list and reference file with checksums, the two models |
| `run.jl`, `src/` | command line and stages |
| `test/` | tests that run without data access |

## Run

```bash
cd workflows/neoclassical
julia --project=. -e 'using Pkg; Pkg.develop(path="../.."); Pkg.instantiate()'    # once
julia --project=. run.jl mast_100 --workdir WORK_NEO --reference mast_neoclassical_metrics
```

| Stage | What it does | Output in the work folder |
|-------|--------------|---------------------------|
| `fetch`, `prepare` | as in the core transport workflow | `raw/`, `db/fuse_prepared_inputs/` |
| `run` | flux match of every input, once per neoclassical model | `results/<fidelity>_<neoclassical>_rho0p75/` |
| `analyze` | the core transport analysis of each model, then the comparison | `analysis/<neoclassical>_rho0p75/`, `analysis/neoclassical_<candidate>_vs_<baseline>/` |

| Option | Meaning | Default |
|---|---|---|
| `--candidate`, `--baseline` | the two `ActorNeoclassical` models of FUSE | `yanccnn`, `hirshmansigmar` |
| `--yanccnn_model` | Yancc-NN surrogate, a name or the path of a model | that of the device |
| `--fidelity`, `--model` | turbulent transport model of the flux match and its TGLF-NN | `GKNN`, the joint SAT3 model of the device |
| `--database DIR` | existing folder of prepared inputs; skips fetch and prepare | none |
| `--algorithm`, `--step_limit`, `--max_iterations` | solver of the flux matcher | `simple`, 0.25, 500 |
| `--n_workers` | worker processes of the run stage | 8 |
| `--resume` | keep existing results, run only missing cases | off |
| `--reference` | per-slice metrics of a reference run, a name or a file | none |

A work folder of the core transport workflow can be used as it is (`--workdir` of that run, `--stage run,analyze
--resume`): the results with the neoclassical model it was run with are kept and only the other model is run.

On one CPU node (128 cores, 48 worker processes) the two runs of the 100 MAST slices take about 10 minutes together,
after the 2 to 3 minutes of `prepare`.

## Output

`analysis/neoclassical_<candidate>_vs_<baseline>/` holds

| File | Content |
|------|---------|
| `slice_metrics.csv` | one line per slice and neoclassical model (columns below) |
| `metrics.json` | the comparison, and that of the reference when one is given |
| `ti_comparison.png`, `.pdf` | ion temperature profiles of the fit and the two predictions (mean and standard deviation over the slices); predicted over fitted ion temperature against radius, and the neoclassical share of the ion heat flux (median and 16-84 % range); dotted lines mark the flux-matching range |

Columns of `slice_metrics.csv`:

| Column | Meaning |
|--------|---------|
| `converged` | the flux match passed the convergence gate of the core transport workflow |
| `mre_Te`, `mre_Ti` | mean relative error [%] of the predicted temperatures over rho <= 0.75 |
| `Ti_ratio_0p20` ... `Ti_ratio_0p70` | predicted over fitted ion temperature at rho = 0.2, 0.3, 0.5, 0.7 |
| `Wth_ratio` | predicted over fitted thermal stored energy |
| `Qi_neo` | neoclassical ion heat flux of the flux-matched state [W/m^2], mean over the flux-matching radii |
| `Qi_neo_share` | its share of the ion heat flux that the sources ask for, mean over those radii |

The comparison printed at the end, and stored in `metrics.json`, scores both models on the slices that are
flux-matched with both, so that the two see the same plasmas: the median of the temperature ratios, the mean of the
relative errors, the median stored-energy ratio and the median neoclassical share. The last line gives the median
ratio of the neoclassical ion heat fluxes of the two models. With `--reference` the same table of the reference run
follows; a run with the released models should reproduce it.

## Reference result

GKNN on the joint SAT3 model, 100 MAST slices, FUSE master of 5 December 2026 (after release 1.2.2), `simple` solver.
Both models are scored on the 99 slices that are flux-matched with both.

| Neoclassical model | Flux-matched | Ti/fit at rho 0.2 | 0.3 | 0.5 | 0.7 | Ti error | Te error | W_th/fit | Neoclassical share of Qi |
|---|---|---|---|---|---|---|---|---|---|
| Yancc-NN | 100 of 100 | 0.91 | 0.85 | 0.82 | 1.03 | 21.3 % | 13.9 % | 0.92 | 55 % |
| Hirshman-Sigmar | 99 of 100 | 1.15 | 1.00 | 0.86 | 1.02 | 31.9 % | 16.0 % | 1.01 | 33 % |

- Hirshman-Sigmar gives about half the neoclassical ion heat flux of Yancc-NN (median ratio 0.46). With less
  neoclassical flux the flux match steepens the core ion temperature: it is 15 % above the fit at rho = 0.2 in the
  median, and the spread between slices is much larger than with Yancc-NN.
- With Yancc-NN the core ion temperature is within 10 % of the fit at rho = 0.2, and the mean ion temperature error
  falls from 32 to 21 %. Outside rho = 0.5 the two models agree.
- The stored energy does not show this: its ratio is nearer to one with Hirshman-Sigmar (1.01 against 0.92), because
  the too high core ion temperature makes up for temperatures that are too low at mid-radius. The profiles, not the
  stored energy, are the measure for a neoclassical model.
- With Yancc-NN the ion temperature is still 15 to 18 % below the fit at rho = 0.3 to 0.5: this is common to both
  models and points to the turbulent transport model there.

## Validating another model

`--candidate` and `--baseline` take any `ActorNeoclassical` model of the installed FUSE, and `--yanccnn_model` a
surrogate under development (the path of its files). The list, the inputs and the transport model stay the same, so a
difference in the table is a difference of the neoclassical model.
