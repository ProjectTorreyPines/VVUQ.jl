# Functions implemented by the FUSE extension (ext/VVUQFUSEExt). They are declared here so that workflows call them as
# `VVUQ.<name>` whether or not the extension has loaded yet; calling one without FUSE gives a MethodError.

"""
    prepare_d3d_shot(shot, slices; h5dir, h5name, outdir, EFIT_tree, PROFILES_tree, CER_analysis_types, max_dt)

Load one exported DIII-D shot in FUSE, fit the profiles, compute the sources and write one single-time input per
listed slice to `outdir/ods_<shot>_<time_ms>.json`. Returns `(ok, text)`. Needs FUSE.
"""
function prepare_d3d_shot end

"""
    prepare_mast_slice(rawfile, outfile; zeff=1.5, beam_energy=65e3, rho_averaging=0.25, time_averaging=0.02)

Build a FUSE `dd` from the raw FAIR MAST data of one slice (equilibrium, Thomson and CXRS fits, beam sources) and
write it as a single-time input. Returns a dictionary with the fitted and the EFIT stored energy. Needs FUSE.
"""
function prepare_mast_slice end

"""
    fluxmatch_act(; fidelity, model, neoclassical, yanccnn_model, rho_transport, evolve_rotation, lump_ions, max_iterations)

Actor parameters of a flux-matching run. Needs FUSE.
"""
function fluxmatch_act end

"""
    FluxMatchJob(mode, outdir, model, act, evolve_densities, inputs, n_ensemble, seed)

A flux-matching task that can be sent to worker processes: `job(file)` runs the prepared input `file`.
`mode` is `:run` (one Float64 run, returns the result row), `:uq` (one run on a dual-number `dd` seeded with the
uncertain `inputs`, returns outputs and their derivatives) or `:ensemble` (`n_ensemble` Float64 runs with sampled
inputs). Needs FUSE on every process.
"""
struct FluxMatchJob <: Function
    mode::Symbol
    outdir::String
    model::String
    act::Any
    evolve_densities::Symbol
    inputs::Vector{UncertainInput}
    n_ensemble::Int
    seed::Int
end

"""
    apply_theta!(dd, factors)

Multiply the inputs selected by each key of `factors` (`name => factor`) by its value. Needs FUSE.
"""
function apply_theta! end

"""
    seeded_dd(dd0, names)

Dual-number copy of `dd0` in which the k-th partial of every quantity is its derivative with respect to the logarithm
of the k-th input. Needs FUSE.
"""
function seeded_dd end
