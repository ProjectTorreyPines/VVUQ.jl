# Pedestal validation (skeleton)

Predicted pedestal height and width against the measured pedestal, starting with EPED-NN and to be extended to
EPED1 / ELITE.

**Status: skeleton.** The folder defines the list format, the stages and the metrics, and wires the pieces that exist
in FUSE. The `prepare`, `run` and `analyze` stages are outlined but not implemented, and no list is shipped.
Owner: A. O. Nelson.

The method to reproduce is that of A. O. Nelson et al., "Pedestal penalty factors for ELM-free regimes in DIII-D and
extension to fusion pilot plant design", Plasma Phys. Control. Fusion 68 (2026) 105048,
[doi:10.1088/1361-6587/aeb570](https://doi.org/10.1088/1361-6587/aeb570): EPED-NN predictions compared with measured
pedestal pressures over steady phases of many DIII-D discharges, grouped by confinement regime.

## Files

| Path | Content |
|------|---------|
| `lists/README.md` | list format (no list yet) |
| `run.jl` | command line |
| `src/` | stage outlines |
| `workflow.toml` | stages, lists (none yet), table of input uncertainties |

## Planned stages

| Stage | What it will do | Pieces that exist |
|-------|-----------------|-------------------|
| `fetch` | DIII-D shot data through FDP | `devices/d3d/fdp_fuse_export.py`, as in `core_transport` |
| `prepare` | FUSE `dd` at each listed phase; measured pedestal height and width from the pressure profile | `VVUQ.prepare_d3d_shot`; `IMAS.pedestal_finder(pressure, psi_norm)` |
| `run` | EPED-NN prediction from the equilibrium and pedestal-density inputs, for each model | `FUSE.run_EPED(dd; ...)` with `ActorEPED.nn_model = :fixed_nesep_ratio` or `:variable_nesep_ratio` |
| `uq` | input-uncertainty band of the prediction | EPED-NN accepts dual numbers; `VVUQ.seeded_dd` |
| `analyze` | per regime: median of measured over predicted height, median absolute relative error, fraction within 20 % | `VVUQ.ratio_statistics`, `VVUQ.median_absolute_relative_error`, `VVUQ.fraction_within` |

## Open points for the owner

- The list of discharges and steady phases, with the regime labels. The data set of the paper is available on request
  and is not public; a list needs the agreement of its authors.
- The definition of the measured pedestal. `IMAS.pedestal_finder` is a single fit; the paper should be followed for
  the fit method and for the averaging over the ELM cycle.
- Which profiles to use (the FDP export carries no integrated-data-analysis profiles yet).
- Which EPED-NN models to compare, and whether EPED1 / ELITE runs are part of this workflow.
- Which regimes are scored and which are left out.
