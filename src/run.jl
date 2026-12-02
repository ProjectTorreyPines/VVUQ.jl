"""
    run_stage(cfg)

`FUSE.StudyTGLFdb` flux-matches every prepared input with every model and fidelity; results go to
`workdir/results/<fidelity>_<neoclassical>_rho<rho_end>/`.
"""
function run_stage(cfg::Settings)
    isdir(prepared_dir(cfg)) || error("$(prepared_dir(cfg)) not found: run the prepare stage or pass `database`")
    for fidelity in cfg.fidelity
        sty, act = FUSE.study_parameters(:TGLFdb)
        sty.server = "localhost"
        sty.n_workers = cfg.n_workers
        sty.database_folder = database(cfg)
        sty.save_folder = results_dir(cfg, fidelity)
        mkpath(dirname(sty.save_folder))
        sty.sat_rules = missing
        sty.custom_tglf_models = cfg.models
        sty.release_workers_after_run = true
        sty.save_input_tglf = false
        sty.checkpoint_cases = true
        sty.file_save_mode = cfg.resume ? :append : :overwrite
        sty.resume_from_checkpoints = cfg.resume

        study = FUSE.StudyTGLFdb(sty, act)
        Distributed.remotecall_eval(Main, procs(), :(import FUSE))

        study.act.ActorFluxMatcher.evolve_rotation = :flux_match
        study.act.ActorFluxMatcher.rho_transport = 0.1:0.05:cfg.rho_end
        study.act.ActorFluxMatcher.max_iterations = 300
        study.act.ActorFluxMatcher.algorithm = :simple_dfsane
        study.act.ActorFluxMatcher.step_size = 1.0
        study.act.ActorFluxMatcher.z_max = (core=20.0, edge=100.0, rho_transition=0.80)
        study.act.ActorTGLF.model = Symbol(fidelity)
        study.act.ActorNeoclassical.model = Symbol(cfg.neoclassical)
        if cfg.neoclassical == "yanccnn"
            study.act.ActorNeoclassical.yanccnn_model = cfg.yanccnn_model
        end

        println("run: $(fidelity) models=$(cfg.models) neoclassical=$(cfg.neoclassical) -> $(sty.save_folder)")
        FUSE.run(study)
    end
    return nothing
end
