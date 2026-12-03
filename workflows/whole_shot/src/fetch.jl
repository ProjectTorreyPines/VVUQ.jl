# DIII-D: the exporter runs inside the FDP environment (needs a valid `fdp login`). VVUQ_FDP_PYTHON is the command that
# starts its python, for example "pixi run --manifest-path /path/to/fdp/pixi.toml -e omas fdp run python -I".
d3d_exporter() = joinpath(DEVICES_DIR, "d3d", "fdp_fuse_export.py")
d3d_gas_exporter() = joinpath(DEVICES_DIR, "d3d", "fdp_gas_valves.py")

# Flows of the gas valves, which the export does not carry: inputs of the fuse29 pedestal predictor. Without the file
# the predictor falls back on the median flows of its training set, so a failure here does not stop the stage.
function fetch_gas_valves(cfg::Settings, shot, python)
    out = gas_file(cfg, shot)
    isfile(out) && return "gas valves already there"
    partial = out * ".partial"
    log = joinpath(workdir(cfg), "logs", "fetch_gas_$(shot).log")
    ok = success(pipeline(ignorestatus(`timeout $(cfg.fetch_timeout) $python $(d3d_gas_exporter()) $shot $partial`); stdout=log, stderr=log))
    if ok && isfile(partial)
        mv(partial, out; force=true)
        return "gas valves ok"
    end
    rm(partial; force=true)
    return "gas valves FAILED see $log"
end

"""
    fetch_stage(slices, cfg)

One FDP export per listed discharge into `workdir/h5/`, and the flows of its gas valves next to it. What is already
there is kept.
"""
function fetch_stage(slices, cfg::Settings)
    foreach(mkpath, (rawdir(cfg), joinpath(workdir(cfg), "logs")))
    for s in slices
        s.device == "D3D" || error("the fetch stage supports D3D; got $(s.device)")
        out = joinpath(rawdir(cfg), h5name(cfg, s.shot))
        python = split(get(ENV, "VVUQ_FDP_PYTHON", "fdp run python -I"))
        if isfile(out)
            set_status(cfg, "fetch", s.shot, "ok (already there); " * fetch_gas_valves(cfg, s.shot, python))
            continue
        end
        partial = replace(out, r"\.h5$" => ".partial.h5")   # OMAS picks the format from the extension
        cmd = `timeout $(cfg.fetch_timeout) $python $(d3d_exporter()) $partial $(s.shot)
               --EFIT_TREE $(cfg.EFIT_tree) --PROFILES_TREE $(cfg.PROFILES_tree) --CER_ANALYSIS_TYPE $(cfg.CER_analysis_type)`
        log = joinpath(workdir(cfg), "logs", "fetch_$(s.shot).log")
        t0 = time()
        ok = success(pipeline(ignorestatus(cmd); stdout=log, stderr=log))
        if ok && isfile(partial)
            mv(partial, out; force=true)
            set_status(cfg, "fetch", s.shot, @sprintf("ok %.0f s %.0f MB; ", time() - t0, filesize(out) / 1e6) * fetch_gas_valves(cfg, s.shot, python))
        else
            rm(partial; force=true)
            set_status(cfg, "fetch", s.shot, "FAILED see $log")
        end
    end
    return nothing
end
