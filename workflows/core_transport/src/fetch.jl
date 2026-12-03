# DIII-D: the exporter runs inside the FDP environment (needs a valid `fdp login`). VVUQ_FDP_PYTHON is the command that
# starts its python, for example "pixi run --manifest-path /path/to/fdp/pixi.toml -e omas fdp run python -I".
d3d_exporter() = joinpath(DEVICES_DIR, "d3d", "fdp_fuse_export.py")
# MAST: public archive, any python with numpy, xarray, zarr and s3fs (VVUQ_MAST_PYTHON, default "python")
mast_exporter() = joinpath(DEVICES_DIR, "mast", "build_mast_raw.py")

function run_logged(cfg::Settings, cmd, id)
    log = joinpath(workdir(cfg), "logs", "fetch_$(id).log")
    ok = success(pipeline(ignorestatus(cmd); stdout=log, stderr=log))
    return ok, log
end

function failure_text(log)
    lines = filter(l -> occursin(r"Error|Exception|denied|Unauthorized|PTSERVER"i, l), readlines(log))
    return "FAILED " * (isempty(lines) ? "see $log" : first(last(lines), 300))
end

# number of charge-exchange channels the exporter reported in its log (`nothing`: not reported)
function cer_channels(log)
    isfile(log) || return nothing
    m = nothing
    for l in eachline(log)
        r = match(r"^CER channels: (\d+)", l)
        r === nothing || (m = parse(Int, r[1]))
    end
    return m
end

# One export per discharge with the first charge-exchange analysis of `CER_analysis_types`; when that one has no
# channels, the next analysis is exported as well, since `prepare` falls back on it.
function fetch_d3d_shot(shot, cfg::Settings)
    python = split(get(ENV, "VVUQ_FDP_PYTHON", get(ENV, "FUSE_VVUQ_FDP_PYTHON", "fdp run python -I")))
    notes = String[]
    for (k, cer) in enumerate(cfg.CER_analysis_types)
        out = joinpath(rawdir(cfg), h5name(cfg, shot, cer))
        id = k == 1 ? "$shot" : "$(shot)_$cer"
        log = joinpath(workdir(cfg), "logs", "fetch_$(id).log")
        if isfile(out)
            push!(notes, "ok (already there)")
        else
            partial = replace(out, r"\.h5$" => ".partial.h5")   # OMAS picks the format from the extension
            cmd = `timeout $(cfg.fetch_timeout) $python $(d3d_exporter()) $partial $shot
                   --EFIT_TREE $(cfg.EFIT_tree) --PROFILES_TREE $(cfg.PROFILES_tree) --CER_ANALYSIS_TYPE $cer`
            t0 = time()
            ok, _ = run_logged(cfg, cmd, id)
            if !(ok && isfile(partial))
                rm(partial; force=true)
                return set_status(cfg, "fetch", shot, join([notes; failure_text(log)], "; "))
            end
            mv(partial, out; force=true)
            push!(notes, @sprintf("ok %.0f s %.0f MB", time() - t0, filesize(out) / 1e6))
        end
        cer_channels(log) == 0 || break
        notes[end] *= " [$cer: no charge-exchange channels]"
    end
    return set_status(cfg, "fetch", shot, join(notes, "; "))
end

function fetch_mast_slice(s::Slice, cfg::Settings)
    out = joinpath(rawdir(cfg), mast_rawname(s))
    isfile(out) && return set_status(cfg, "fetch", key(s), "ok (already there)")
    python = split(get(ENV, "VVUQ_MAST_PYTHON", "python"))
    energies = String[]
    for (name, flag) in (("e_ss", "--e-ss"), ("e_sw", "--e-sw"))     # beam energies [keV] from the list, when given
        v = VVUQ.extra_value(s, name, nothing)
        v === nothing || append!(energies, [flag, v])
    end
    tmp = mktempdir(rawdir(cfg))
    cmd = `timeout $(cfg.fetch_timeout) $python $(mast_exporter()) --shot $(s.shot) --time $(s.time_ms / 1e3) --out $tmp $energies`
    t0 = time()
    ok, log = run_logged(cfg, cmd, key(s))
    if ok && isfile(joinpath(tmp, mast_rawname(s)))
        mv(joinpath(tmp, mast_rawname(s)), out; force=true)
        rm(tmp; recursive=true, force=true)
        return set_status(cfg, "fetch", key(s), @sprintf("ok %.0f s %.1f MB", time() - t0, filesize(out) / 1e6))
    end
    rm(tmp; recursive=true, force=true)
    return set_status(cfg, "fetch", key(s), failure_text(log))
end

"""
    fetch_stage(slices, cfg)

Fetch the raw data of every listed slice into the work folder: for DIII-D one FDP export per shot (`h5/`), for MAST
one file per slice from the public FAIR MAST archive (`raw/`).
"""
function fetch_stage(slices, cfg::Settings)
    foreach(mkpath, (rawdir(cfg), joinpath(workdir(cfg), "logs")))
    if cfg.device == "D3D"
        shots = selected_shots(slices, cfg)
        println("fetch: $(length(shots)) shot(s), $(cfg.n_fetch) at a time")
        return asyncmap(shot -> fetch_d3d_shot(shot, cfg), shots; ntasks=cfg.n_fetch)
    elseif cfg.device == "MAST"
        todo = [s for s in slices if s.shot in selected_shots(slices, cfg)]
        println("fetch: $(length(todo)) slice(s), $(cfg.n_fetch) at a time")
        return asyncmap(s -> fetch_mast_slice(s, cfg), todo; ntasks=cfg.n_fetch)
    end
    error("the fetch stage supports D3D and MAST; for $(cfg.device) pass prepared inputs with `database`")
end
