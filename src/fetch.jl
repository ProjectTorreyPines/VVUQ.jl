# The exporter runs inside the FDP environment (needs a valid `fdp login`). VVUQ_FDP_PYTHON is the command that starts its
# python, for example "pixi run --manifest-path /path/to/fdp/pixi.toml -e omas fdp run python -I".
exporter() = joinpath(pkgdir(@__MODULE__), "python", "fdp_fuse_export.py")

function fetch_shot(shot, cfg::Settings)
    cer = cfg.CER_analysis_types[1]
    out = joinpath(h5dir(cfg), h5name(cfg, shot, cer))
    isfile(out) && return set_status(cfg, "fetch", shot, "ok (already there)")
    python = split(get(ENV, "VVUQ_FDP_PYTHON", get(ENV, "FUSE_VVUQ_FDP_PYTHON", "fdp run python -I")))
    partial = replace(out, r"\.h5$" => ".partial.h5")   # OMAS picks the format from the extension
    log = joinpath(workdir(cfg), "logs", "fetch_$(shot).log")
    cmd = `timeout $(cfg.fetch_timeout) $python $(exporter()) $partial $shot
           --EFIT_TREE $(cfg.EFIT_tree) --PROFILES_TREE $(cfg.PROFILES_tree) --CER_ANALYSIS_TYPE $cer`
    t0 = time()
    ok = success(pipeline(ignorestatus(cmd); stdout=log, stderr=log))
    if ok && isfile(partial)
        mv(partial, out; force=true)
        return set_status(cfg, "fetch", shot, @sprintf("ok %.0f s %.0f MB", time() - t0, filesize(out) / 1e6))
    else
        rm(partial; force=true)
        lines = filter(l -> occursin(r"Error|Exception|denied|Unauthorized|PTSERVER"i, l), readlines(log))
        return set_status(cfg, "fetch", shot, "FAILED " * (isempty(lines) ? "see $log" : first(last(lines), 300)))
    end
end

"""
    fetch_stage(slices, cfg)

FDP export of every listed shot into `workdir/h5/`.
"""
function fetch_stage(slices, cfg::Settings)
    d3d_only(slices, cfg, "fetch")
    foreach(mkpath, (h5dir(cfg), joinpath(workdir(cfg), "logs")))
    shots = selected_shots(slices, cfg)
    println("fetch: $(length(shots)) shot(s), $(cfg.n_fetch) at a time")
    return asyncmap(shot -> fetch_shot(shot, cfg), shots; ntasks=cfg.n_fetch)
end
