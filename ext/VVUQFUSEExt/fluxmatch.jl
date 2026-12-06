function VVUQ.fluxmatch_act(; fidelity::AbstractString, model::AbstractString, neoclassical::AbstractString, yanccnn_model::AbstractString="",
    rho_transport, evolve_rotation::Symbol=:flux_match, lump_ions::Union{Nothing,Bool}=true, algorithm::Symbol=:simple, step_limit::Real=0.25, max_iterations::Int=500)
    _, act = FUSE.study_parameters(:TGLFdb)
    act.ActorFluxMatcher.evolve_rotation = evolve_rotation
    act.ActorFluxMatcher.rho_transport = rho_transport
    act.ActorFluxMatcher.max_iterations = max_iterations
    act.ActorFluxMatcher.algorithm = algorithm
    algorithm == :simple && (act.ActorFluxMatcher.step_limit = step_limit)
    act.ActorFluxMatcher.step_size = 1.0
    act.ActorFluxMatcher.z_max = (core=20.0, edge=100.0, rho_transition=0.80)
    act.ActorTGLF.model = Symbol(fidelity)
    act.ActorTGLF.tglfnn_model = String(model)
    lump_ions === nothing || (act.ActorTGLF.lump_ions = lump_ions)
    act.ActorNeoclassical.model = Symbol(neoclassical)
    if neoclassical == "yanccnn" && !isempty(yanccnn_model)
        act.ActorNeoclassical.yanccnn_model = String(yanccnn_model)
    end
    return act
end

function VVUQ.prefetch_models(act)
    NT = FUSE.NeoclassicalTransport
    if act.ActorNeoclassical.model == :yanccnn && isdefined(NT, :load_yanccnn_once)
        NT.load_yanccnn_once(String(act.ActorNeoclassical.yanccnn_model))
    end
    TT = FUSE.TurbulentTransport
    if act.ActorCoreTransport.model == :FINN && isdefined(TT, :load_finn_model_once)
        name = String(act.ActorFINN.finn_model)
        TT.load_finn_model_once(endswith(name, ".bson") ? name[begin:end-5] : name)
    end
    # TGLF-NN and GKNN model files that the package fetches on first use: once here, not by every worker at the same time
    if act.ActorCoreTransport.model != :FINN && isdefined(TT, :resolve_model_path)
        name = String(act.ActorTGLF.tglfnn_model)
        for file in (act.ActorTGLF.model == :GKNN ? (name, name * "_gknn31") : (name,))
            try
                TT.resolve_model_path(file)
            catch e
                @warn "could not fetch the model file of $file before the run: $(first(split(sprint(showerror, e), '\n')))"
            end
        end
    end
    return nothing
end

case_name(file) = first(split(basename(file), "."))

# A prepared input with one time slice gets FUSE's study preprocessing. One with several slices (MAST: the slice and
# its neighbours, needed by the profile fit) is complete as written and only has to be put back at the time it was
# saved at, because reading a file sets the last time.
function load_case(file::AbstractString)
    dd = IMAS.json2imas(file; show_warnings=false)
    length(dd.core_profiles.profiles_1d) == 1 && return FUSE.preprocess_dd(file)
    t = VVUQ.stored_global_time(file)
    t === nothing && error("$file has several time slices and no stored global_time")
    dd.global_time = t
    return dd
end

# actor parameters of one case: the density channel depends on the species of the slice
function case_act(job::VVUQ.FluxMatchJob, dd)
    act = deepcopy(job.act)
    if job.evolve_densities == :fixed
        act.ActorFluxMatcher.evolve_densities = :fixed
    else
        act.ActorFluxMatcher.evolve_densities = FUSE.setup_density_evolution_electron_flux_match_impurities_fixed(dd.core_profiles.profiles_1d[])
    end
    return act
end

(job::VVUQ.FluxMatchJob)(file::AbstractString) = job.mode == :run ? run_case(job, file) : job.mode == :uq ? uq_case(job, file) : ensemble_case(job, file)

# One Float64 flux match of a prepared input. Same calls, in the same order, as FUSE's database study makes per case.
function run_case(job::VVUQ.FluxMatchJob, file::AbstractString)
    outdir = joinpath(job.outdir, case_name(file))
    mkpath(outdir)
    try
        dd = load_case(file)
        act = case_act(job, dd)
        timefn = match(r"(\d+)\.\w+$", file)
        timef = timefn !== nothing ? parse(Int, timefn.captures[1]) : 0
        cp1d = dd.core_profiles.profiles_1d[]
        exp_values = [cp1d.electrons.density_thermal[1], cp1d.electrons.temperature[1], cp1d.ion[1].temperature[1],
            IMAS.@ddtime(dd.summary.global_quantities.energy_thermal.value), cp1d.rotation_frequency_tor_sonic[1], timef]
        FUSE.ActorCoreTransport(dd, act)
        empty!(dd.summary.global_quantities)
        IMAS.imas2json(dd, joinpath(outdir, "result_dd_$(job.model).json"))
        rm(joinpath(outdir, "error_$(job.model).txt"); force=true)   # of an earlier attempt
        row = FUSE.create_data_frame_row(dd, exp_values)
        return Dict{String,Any}(string(k) => v for (k, v) in pairs(row))
    catch e
        isa(e, InterruptException) && rethrow(e)
        open(io -> showerror(io, e, catch_backtrace()), joinpath(outdir, "error_$(job.model).txt"), "w")
        return nothing
    end
end

const UQ_RHO = collect(0.0:0.025:1.0)

# W_th [J] and the profiles on UQ_RHO; element type follows the dd (Float64 or dual)
function uq_outputs(dd)
    cp1d = dd.core_profiles.profiles_1d[]
    rho = ForwardDiff.value.(cp1d.grid.rho_tor_norm)
    idx = [argmin(abs.(rho .- r)) for r in UQ_RHO]
    wth = 1.5 * IMAS.trapz(cp1d.grid.volume, cp1d.pressure_thermal)
    return wth, (Te=cp1d.electrons.temperature[idx], Ti=cp1d.ion[1].temperature[idx], ne=cp1d.electrons.density_thermal[idx],
        rot=cp1d.rotation_frequency_tor_sonic[idx])
end

# One flux match on a dual-number dd seeded with the uncertain inputs: outputs and d(output)/d ln(input)
function uq_case(job::VVUQ.FluxMatchJob, file::AbstractString)
    names = Symbol[i.name for i in job.inputs]
    out = Dict{String,Any}("case" => case_name(file), "model" => job.model, "inputs" => String.(names), "sigma" => [i.sigma for i in job.inputs], "rho" => UQ_RHO)
    try
        dd0 = load_case(file)
        act = case_act(job, dd0)
        dd = VVUQ.seeded_dd(dd0, names)
        part(x) = Float64[ForwardDiff.partials(x, k) for k in eachindex(names)]
        # values and derivatives are stored twice: of the measured state (suffix `_input`) and of the flux-matched one
        function store!(suffix)
            wth, prof = uq_outputs(dd)
            out["wth" * suffix] = ForwardDiff.value(wth)
            out["dwth" * suffix] = part(wth)
            for q in keys(prof)
                v = getfield(prof, q)
                out[string(q) * suffix] = ForwardDiff.value.(v)
                out["d" * string(q) * suffix] = [Float64[ForwardDiff.partials(x, k) for x in v] for k in eachindex(names)]
            end
        end
        store!("_input")
        t0 = time()
        actor = FUSE.ActorCoreTransport(dd, act)
        out["seconds"] = time() - t0
        store!("")
        fm = actor.tr_actor
        out["fm_error"] = Float64(ForwardDiff.value(fm.error))
        out["ad_info"] = Dict(string(k) => v for (k, v) in fm.ad_info)
    catch e
        isa(e, InterruptException) && rethrow(e)
        out["error"] = VVUQ.oneline(e)
    end
    return out
end

# n Float64 flux matches with every input drawn from its distribution: the spread to compare the linear band with
function ensemble_case(job::VVUQ.FluxMatchJob, file::AbstractString)
    names = Symbol[i.name for i in job.inputs]
    out = Dict{String,Any}("case" => case_name(file), "model" => job.model, "inputs" => String.(names), "sigma" => [i.sigma for i in job.inputs])
    rng = Random.MersenneTwister(hash((job.seed, case_name(file))))
    wth, factors = Float64[], Vector{Float64}[]
    for _ in 1:job.n_ensemble
        f = VVUQ.sample_factors(job.inputs, rng)
        try
            dd = load_case(file)
            VVUQ.apply_theta!(dd, f)
            FUSE.ActorCoreTransport(dd, case_act(job, dd))
            push!(wth, uq_outputs(dd)[1])
            push!(factors, [f[n] for n in names])
        catch e
            isa(e, InterruptException) && rethrow(e)
        end
    end
    out["wth_members"] = wth
    out["factors"] = factors
    out["n_requested"] = job.n_ensemble
    return out
end
