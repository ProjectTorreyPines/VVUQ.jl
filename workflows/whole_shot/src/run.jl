# worker processes that have this module loaded
function start_workers(n, threads)
    n <= 0 && return Int[]
    # Without a limit every worker sizes its heap for the whole node and the node runs out of memory: give each one
    # its share of 70 % of the memory, so that the garbage collector works before that
    heap = max(2, floor(Int, 0.7 * Sys.total_memory() / 2^30 / n))
    pids = addprocs(n; exeflags=["--project=$(Base.active_project())", "--threads=$threads", "--heap-size-hint=$(heap)G"])
    Distributed.remotecall_eval(Main, pids, :(include($(joinpath(@__DIR__, "WholeShot.jl")))))
    return pids
end

# a task that can be sent to a worker process
struct RunJob <: Function
    cfg::Settings
end
(job::RunJob)(task) = task.kind == :stationary ? stationary_slice(job.cfg, task.shot, task.tms, task.fidelity, task.pedestal; member=task.member) :
                      task.kind == :replay ? replay(job.cfg, task.shot) :
                      time_dependent(job.cfg, task.shot, task.fidelity, task.pedestal; member=task.member)

"""
    run_stage(slices, cfg)

Run the simulations of `cfg.modes` for every listed discharge, every model of `cfg.fidelities` and every pedestal
option: the stationary solves of the prepared slices (`results/<shot>/stationary_<pedestal>_<model>/slice_<ms>.json`)
and the time-dependent simulation (`results/<shot>/time_dependent_<pedestal>_<model>/traces*.json`). With
`cfg.ensemble` members, every time-dependent simulation gets an ensemble, and so do the stationary solves of the
combinations that have no linear band (FINN, fuse29). The mode `"replay"` adds one run per discharge with the fitted
profiles replayed (`results/<shot>/replay/`, see `replay`), whatever the models listed. Results that are already
there are kept.
"""
function run_stage(slices, cfg::Settings)
    stationary, dynamic = NamedTuple[], NamedTuple[]
    for s in slices, fidelity in cfg.fidelities
        if "stationary" in cfg.modes
            for pedestal in cfg.pedestals, tms in prepared_slices(cfg, s.shot), member in 0:(linear_band(fidelity, pedestal) ? 0 : cfg.ensemble)
                push!(stationary, (kind=:stationary, shot=s.shot, tms=tms, fidelity=fidelity, pedestal=pedestal, member=member))
            end
        end
        if "time_dependent" in cfg.modes
            for pedestal in time_dependent_pedestals(cfg), member in 0:cfg.ensemble
                push!(dynamic, (kind=:time_dependent, shot=s.shot, tms=0, fidelity=fidelity, pedestal=pedestal, member=member))
            end
        end
    end
    if "replay" in cfg.modes
        for shot in unique(s.shot for s in slices)
            push!(dynamic, (kind=:replay, shot=shot, tms=0, fidelity="", pedestal="", member=0))
        end
    end
    # model files that are downloaded on first use: once here, not by every worker at the same time
    if !isempty(stationary) || any(t -> t.kind == :time_dependent, dynamic)
        for fidelity in cfg.fidelities
            VVUQ.prefetch_models(stationary_act(cfg, fidelity, "none", Dict()))
        end
    end
    any(p -> p == "fuse29", cfg.pedestals) && FUSE.load_pedestal_nn()
    # many short stationary solves on many processes; few long time-dependent runs on few processes with more threads each
    for (name, tasks, threads) in (("stationary", stationary, 2), ("time-dependent", dynamic, clamp(Sys.CPU_THREADS ÷ (2 * max(1, min(cfg.n_workers, length(dynamic)))), 2, 16)))
        isempty(tasks) && continue
        n = min(cfg.n_workers, length(tasks))
        println("run: $(length(tasks)) $name task(s) on $n process(es) with $threads thread(s) each"); flush(stdout)
        pids = start_workers(n, threads)
        try
            reports = pmap(RunJob(cfg), tasks; on_error=e -> "FAILED worker: $(VVUQ.oneline(e))")
            for (t, r) in zip(tasks, reports)
                id = t.kind == :stationary ? "stationary_$(t.pedestal)_$(lowercase(t.fidelity))_$(t.tms)_$(t.member)" :
                     t.kind == :replay ? "replay" : "time_dependent_$(t.pedestal)_$(lowercase(t.fidelity))_$(t.member)"
                set_status(cfg, "run", "$(t.shot)_$id", r)
            end
            println("run: $(count(r -> !occursin("FAILED", r), reports)) of $(length(tasks)) $name task(s) finished"); flush(stdout)
        finally
            isempty(pids) || rmprocs(pids)
        end
    end
    return nothing
end
