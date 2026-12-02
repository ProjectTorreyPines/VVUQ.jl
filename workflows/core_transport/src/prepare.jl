function prepare_mast(s::Slice, cfg::Settings)
    out = joinpath(prepared_dir(cfg), "ods_$(key(s)).json")
    meta = joinpath(prepared_meta_dir(cfg), "$(key(s)).json")
    isfile(out) && isfile(meta) && return set_status(cfg, "prepare", key(s), "ok (already there)")
    raw = joinpath(rawdir(cfg), mast_rawname(s))
    isfile(raw) || return set_status(cfg, "prepare", key(s), "FAILED no raw file $raw")
    try
        info = VVUQ.prepare_mast_slice(raw, out; zeff=cfg.zeff)
        mkpath(dirname(meta))
        open(io -> JSON.print(io, info), meta, "w")
        return set_status(cfg, "prepare", key(s), @sprintf("ok (t=%.3f s, Wth=%.0f kJ, fit/EFIT %.2f)", info["time"], info["wth_fit"] / 1e3, info["wth_fit_over_efit"]))
    catch e
        rm(out; force=true)
        return set_status(cfg, "prepare", key(s), "FAILED " * VVUQ.oneline(e))
    end
end

"""
    prepare_stage(slices, cfg)

Turn the fetched data into one FUSE input per listed slice, `database/fuse_prepared_inputs/ods_<shot>_<time_ms>.json`:
profile fits, heating and current-drive sources. For MAST the fitted and the EFIT stored energy are kept in
`database/prepared_meta/` for the acceptance check of the analysis.
"""
function prepare_stage(slices, cfg::Settings)
    mkpath(prepared_dir(cfg))
    if cfg.device == "D3D"
        return map(selected_shots(slices, cfg)) do shot
            _, text = VVUQ.prepare_d3d_shot(shot, slices; h5dir=rawdir(cfg), h5name=(sh, cer) -> h5name(cfg, sh, cer), outdir=prepared_dir(cfg),
                EFIT_tree=cfg.EFIT_tree, PROFILES_tree=cfg.PROFILES_tree, CER_analysis_types=cfg.CER_analysis_types, max_dt=cfg.max_dt)
            set_status(cfg, "prepare", shot, text)
        end
    elseif cfg.device == "MAST"
        return [prepare_mast(s, cfg) for s in slices if s.shot in selected_shots(slices, cfg)]
    end
    error("the prepare stage supports D3D and MAST; for $(cfg.device) pass prepared inputs with `database`")
end
