function start_workers(n)
    n <= 0 && return Int[]
    pids = addprocs(n; exeflags=["--project=$(Base.active_project())", "--threads=1"])
    Distributed.remotecall_eval(Main, pids, :(import VVUQ, FUSE))
    return pids
end

act_of(cfg::Settings, fidelity, model) = VVUQ.fluxmatch_act(; fidelity, model, neoclassical=cfg.neoclassical, yanccnn_model=cfg.yanccnn_model,
    rho_transport=rho_transport(cfg), evolve_rotation=cfg.evolve_rotation, lump_ions=cfg.lump_ions, algorithm=cfg.algorithm, step_limit=cfg.step_limit, max_iterations=cfg.max_iterations)

function prepared_files(cfg::Settings, slices)
    isdir(prepared_dir(cfg)) || error("$(prepared_dir(cfg)) not found: run the prepare stage or pass `database`")
    return [f for f in (joinpath(prepared_dir(cfg), "ods_$(key(s)).json") for s in slices) if isfile(f)]
end

inputs_of(cfg::Settings) = VVUQ.uncertain_inputs(cfg.uncertainties)

"""
    run_stage(slices, cfg)

Flux-match every prepared input of the lists with every `(fidelity, model)` of `cfg.runs`. Per fidelity the results go
to `workdir/results/<fidelity>_<neoclassical>_rho<rho_end>/`: `data_frame_<model>.json` (one row per slice) and
`ods_<shot>_<time_ms>/result_dd_<model>.json`.
"""
function run_stage(slices, cfg::Settings)
    files = prepared_files(cfg, slices)
    pids = start_workers(cfg.n_workers)
    try
        for (fidelity, model) in cfg.runs
            out = results_dir(cfg, fidelity)
            mkpath(out)
            table = joinpath(out, "data_frame_$(model).json")
            rows = cfg.resume && isfile(table) ? VVUQ.load_rows(table) : Any[]
            done = Set("$(round(Int, r["shot"]))_$(round(Int, r["timef"]))" for r in rows)
            todo = [f for f in files if !(replace(first(split(basename(f), ".")), "ods_" => "") in done)]
            println("run: $fidelity $model neoclassical=$(cfg.neoclassical): $(length(todo)) case(s), $(length(rows)) kept -> $out")
            act = act_of(cfg, fidelity, model)
            VVUQ.prefetch_models(act)
            job = VVUQ.FluxMatchJob(:run, out, model, act, cfg.evolve_densities, VVUQ.UncertainInput[], 0, 0)
            new = pmap(job, todo)
            append!(rows, [r for r in new if r !== nothing])
            println("run: $fidelity $model: $(count(!isnothing, new)) of $(length(todo)) finished")
            open(io -> JSON.print(io, rows), table, "w")
        end
    finally
        isempty(pids) || rmprocs(pids)
    end
    return nothing
end

"""
    uq_stage(slices, cfg)

Propagate the input uncertainties of `cfg.uncertainties` through the flux match of every prepared input: one run on a
dual-number `dd` gives the thermal stored energy and the profiles together with their derivatives with respect to each
input. One file per slice and model in `workdir/uq/<fidelity>_.../`. With `cfg.ensemble > 0`, that many sampled
Float64 runs per slice are added (`ensemble_<model>/`) as a check of the linear band.
"""
function uq_stage(slices, cfg::Settings)
    files = prepared_files(cfg, slices)
    inputs = inputs_of(cfg)
    isempty(inputs) && error("the uq stage needs an uncertainty table")
    pids = start_workers(cfg.n_workers)
    try
        for (fidelity, model) in cfg.runs, (mode, sub) in ((:uq, "linear_$(model)"), (:ensemble, "ensemble_$(model)"))
            mode == :ensemble && cfg.ensemble == 0 && continue
            out = joinpath(uq_dir(cfg, fidelity), sub)
            mkpath(out)
            target(f) = joinpath(out, replace(basename(f), "ods_" => ""))
            todo = [f for f in files if !(cfg.resume && isfile(target(f)))]
            println("uq ($mode): $fidelity $model, inputs $(join((i.name for i in inputs), ", ")): $(length(todo)) case(s) -> $out")
            act = act_of(cfg, fidelity, model)
            VVUQ.prefetch_models(act)
            job = VVUQ.FluxMatchJob(mode, out, model, act, cfg.evolve_densities, inputs, cfg.ensemble, 1)
            results = pmap(job, todo)
            for (f, r) in zip(todo, results)
                open(io -> JSON.print(io, r), target(f), "w")
            end
            println("uq ($mode): $fidelity $model: $(count(r -> !haskey(r, "error"), results)) of $(length(todo)) finished")
        end
    finally
        isempty(pids) || rmprocs(pids)
    end
    return nothing
end
