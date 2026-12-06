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
    fluxmatch_act(; fidelity, model, neoclassical, yanccnn_model, rho_transport, evolve_rotation, lump_ions, algorithm, step_limit, max_iterations)

Actor parameters of a flux-matching run. `algorithm` is the solver of the flux matcher (default `:simple`), `step_limit`
the largest relative change of a normalized gradient per iteration of that solver (0.25) and `max_iterations` the
iteration limit (500). Needs FUSE.
"""
function fluxmatch_act end

"""
    prefetch_models(act)

Load, in the calling process, the model files that the runs with `act` need and that a registry installation fetches
on first use (the Yancc-NN weights, the TGLF-NN and GKNN models). Called before the tasks go to the worker processes, so that the workers find the
files in place instead of all downloading the same file at once. Needs FUSE.
"""
function prefetch_models end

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
    PrepareJob(device, slices, settings)

A preparation task that can be sent to worker processes. For `device == "D3D"`, `job(shot)` prepares every listed
slice of the shot and returns `(text, seconds)`. For `"MAST"`, `job((raw, out))` prepares one slice and returns `(info, error_text, attempts, seconds)` with
`info === nothing` on failure. A failed item is tried a second time, since the profile fitter has an intermittent error. `settings` holds the keywords of the device function. Needs FUSE on every process.
"""
struct PrepareJob <: Function
    device::String
    slices::Vector{Slice}
    settings::NamedTuple
end

function (job::PrepareJob)(item)
    t0 = time()
    s = job.settings
    if job.device == "D3D"
        name = (shot, cer) -> "D3D_$(shot)_$(s.EFIT_tree)_$(s.PROFILES_tree)_$(cer).h5"
        text = ""
        for attempt in 1:2     # the profile fitter has an intermittent error that passes on a second attempt
            text = try
                prepare_d3d_shot(item, job.slices; h5dir=s.h5dir, h5name=name, outdir=s.outdir, EFIT_tree=s.EFIT_tree, PROFILES_tree=s.PROFILES_tree,
                    CER_analysis_types=s.CER_analysis_types, max_dt=s.max_dt)[2]
            catch e
                isa(e, InterruptException) && rethrow(e)
                "FAILED " * oneline(e)
            end
            startswith(text, "FAILED") || break
        end
        return (text, time() - t0)
    end
    raw, out = item
    err = ""
    for attempt in 1:2
        try
            return (prepare_mast_slice(raw, out; zeff=s.zeff), "", attempt, time() - t0)
        catch e
            isa(e, InterruptException) && rethrow(e)
            rm(out; force=true)
            err = oneline(e)
        end
    end
    return (nothing, err, 2, time() - t0)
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
