# The FUSE extension on one MAST slice: prepare the input from the raw file of the public FAIR MAST archive kept in
# data/, flux-match it once, and propagate two input uncertainties through one flux match.
@testset "extension on one MAST slice" begin
    raw = joinpath(@__DIR__, "data", "mast_raw_23394_0270.json")
    mktempdir() do dir
        file = joinpath(dir, "ods_23394_270.json")
        act = VVUQ.fluxmatch_act(; fidelity="TGLFNN", model="sat3_em_d3d+mastu+nstx_azf-1", neoclassical="hirshmansigmar", rho_transport=0.2:0.05:0.75,
            evolve_rotation=:fixed, lump_ions=nothing, max_iterations=50)
        inputs = VVUQ.uncertain_inputs(Dict("Te" => 0.1, "Pnb" => 0.2))

        @testset "prepare" begin
            info = VVUQ.prepare_mast_slice(raw, file; zeff=1.5)
            @test isfile(file) && VVUQ.stored_global_time(file) ≈ info["time"] ≈ 0.27
            @test 30e3 < info["wth_fit"] < 60e3 && 0.5 < info["wth_fit_over_efit"] < 0.7
            job = VVUQ.PrepareJob("MAST", VVUQ.Slice[], (; zeff=1.5))
            again, err, attempts, seconds = job((raw, joinpath(dir, "again.json")))
            @test err == "" && attempts == 1 && again["wth_fit"] ≈ info["wth_fit"]
            @test job((joinpath(dir, "missing.json"), joinpath(dir, "none.json")))[1] === nothing
        end

        @testset "scaled and seeded inputs" begin
            dd = CoreTransport.IMAS.json2imas(file; show_warnings=false)
            dd.global_time = VVUQ.stored_global_time(file)
            te = copy(dd.core_profiles.profiles_1d[].electrons.temperature)
            VVUQ.apply_theta!(dd, Dict(:Te => 1.1))
            @test dd.core_profiles.profiles_1d[].electrons.temperature ≈ 1.1 .* te
            # EC power: the pulse schedule and the launched power are scaled together (synthetic launcher)
            beam = resize!(dd.ec_launchers.beam, 1)[1]
            beam.power_launched.time = [0.0, 1.0]
            beam.power_launched.data = [1e6, 2e6]
            VVUQ.apply_theta!(dd, Dict(:Pec => 1.2))
            @test beam.power_launched.data ≈ [1.2e6, 2.4e6]
            # beam power, likewise
            unit = resize!(dd.nbi.unit, 1)[1]
            unit.power_launched.time = [0.0, 1.0]
            unit.power_launched.data = [1e6, 2e6]
            VVUQ.apply_theta!(dd, Dict(:Pnb => 1.1))
            @test unit.power_launched.data ≈ [1.1e6, 2.2e6]
            dual = VVUQ.seeded_dd(dd, [i.name for i in inputs])
            @test !(eltype(dual.core_profiles.profiles_1d[].electrons.temperature) <: Float64)
        end

        @testset "flux match" begin
            row = VVUQ.FluxMatchJob(:run, joinpath(dir, "run"), "m", act, :fixed, inputs, 0, 0)(file)
            err = joinpath(dir, "run", "ods_23394_270", "error_m.txt")
            isfile(err) && println(read(err, String)[1:min(end, 2000)])
            @test row !== nothing
            @test isfile(joinpath(dir, "run", "ods_23394_270", "result_dd_m.json"))
        end

        @testset "uncertainty of one flux match" begin
            out = VVUQ.FluxMatchJob(:uq, joinpath(dir, "uq"), "m", act, :fixed, inputs, 0, 0)(file)
            haskey(out, "error") && println(out["error"])
            @test !haskey(out, "error")
            @test out["inputs"] == [string(i.name) for i in inputs] && length(out["dwth"]) == 2
            @test out["wth_input"] > 0 && out["wth"] > 0 && all(isfinite, out["dwth"])
            @test out["dTe_input"][1] ≈ out["Te_input"]     # d Te / d ln Te of the seeded input is Te itself
        end
    end
end
