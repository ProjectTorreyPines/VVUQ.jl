"""
    prepare_stage(slices, cfg)

Turn the fetched data into one FUSE input per listed slice, `database/fuse_prepared_inputs/ods_<shot>_<time_ms>.json`:
profile fits, heating and current-drive sources. For MAST the fitted and the EFIT stored energy are kept in
`database/prepared_meta/` for the acceptance check of the analysis.
DIII-D shots are prepared in parallel on up to `min(cfg.n_workers, cfg.n_prepare)` processes.
"""
function prepare_stage(slices, cfg::Settings)
    mkpath(prepared_dir(cfg))
    shots = selected_shots(slices, cfg)
    if cfg.device == "D3D"
        todo = [sh for sh in shots if !all(isfile(joinpath(prepared_dir(cfg), "ods_$(key(s)).json")) for s in slices if s.shot == sh)]
        foreach(sh -> set_status(cfg, "prepare", sh, "ok (already there)"), setdiff(shots, todo))
        job = VVUQ.PrepareJob("D3D", collect(slices), (; h5dir=rawdir(cfg), outdir=prepared_dir(cfg), EFIT_tree=cfg.EFIT_tree, PROFILES_tree=cfg.PROFILES_tree,
            CER_analysis_types=cfg.CER_analysis_types, max_dt=cfg.max_dt))
        return prepare_map(job, todo, min(cfg.n_workers, cfg.n_prepare)) do shot, (text, seconds)
            set_status(cfg, "prepare", shot, text * @sprintf(" [%.0f s]", seconds))
        end
    elseif cfg.device == "MAST"
        mine = [s for s in slices if s.shot in shots]
        out(s) = joinpath(prepared_dir(cfg), "ods_$(key(s)).json")
        meta(s) = joinpath(prepared_meta_dir(cfg), "$(key(s)).json")
        raw(s) = joinpath(rawdir(cfg), mast_rawname(s))
        todo = Slice[]
        for s in mine
            if isfile(out(s)) && isfile(meta(s))
                set_status(cfg, "prepare", key(s), "ok (already there)")
            elseif !isfile(raw(s))
                set_status(cfg, "prepare", key(s), "FAILED no raw file $(raw(s))")
            else
                push!(todo, s)
            end
        end
        job = VVUQ.PrepareJob("MAST", Slice[], (; zeff=cfg.zeff))
        items = [(raw(s), out(s)) for s in todo]
        by_item = Dict(zip(items, todo))
        # a MAST slice takes a second or two, less than starting a worker: no worker processes
        return prepare_map(job, items, 0) do item, (info, err, attempts, seconds)
            s = by_item[item]
            info === nothing && return set_status(cfg, "prepare", key(s), "FAILED " * err)
            mkpath(dirname(meta(s)))
            open(io -> JSON.print(io, info), meta(s), "w")
            set_status(cfg, "prepare", key(s), @sprintf("ok %.0f s (t=%.3f s, Wth=%.0f kJ, fit/EFIT %.2f%s)", seconds, info["time"], info["wth_fit"] / 1e3,
                info["wth_fit_over_efit"], attempts == 1 ? "" : ", second attempt"))
        end
    end
    error("the prepare stage supports D3D and MAST; for $(cfg.device) pass prepared inputs with `database`")
end

# run `job` over `items` on up to `n` worker processes (in this process for `n <= 1` or one item) and hand each result
# to `record(item, result)` as soon as it is there
function prepare_map(record, job, items, n)
    isempty(items) && return nothing
    pids = n > 1 && length(items) > 1 ? start_workers(min(n, length(items))) : Int[]
    try
        if isempty(pids)
            foreach(item -> record(item, job(item)), items)
        else
            pool = WorkerPool(pids)
            asyncmap(item -> record(item, remotecall_fetch(job, pool, item)), items; ntasks=length(pids))
        end
    finally
        isempty(pids) || rmprocs(pids)
    end
    return nothing
end
