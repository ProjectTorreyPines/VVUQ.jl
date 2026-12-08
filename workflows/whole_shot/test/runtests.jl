# Tests of the whole-shot workflow without data access:
#   julia --project=workflows/whole_shot workflows/whole_shot/test/runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "WholeShot.jl"))
import VVUQ
import JSON

@testset "whole_shot" begin
    wf = VVUQ.load_workflow(WholeShot.WORKFLOW_DIR)
    @test wf["name"] == "whole_shot" && wf["stages"] == collect(WholeShot.STAGES)
    @testset "list" begin
        entry = wf["lists"]["d3d_200000"]
        file = joinpath(WholeShot.WORKFLOW_DIR, entry["file"])
        @test length(entry["sha256"]) == 64
        # the DIII-D list is not in the repository: checked where a copy is in place
        if isfile(file)
            @test VVUQ.sha256_file(file) == entry["sha256"]
            slices = VVUQ.read_lists(file)
            @test length(slices) == 1 && slices[1].device == "D3D" && slices[1].shot == 200000
            @test WholeShot.slice_range(slices[1]) == (0.6, 6.6)
        end
        mktempdir() do dir
            write(joinpath(dir, "list.txt"), "D3D 1 600 all t_start_ms=600 t_end_ms=6600\n")
            @test WholeShot.slice_range(VVUQ.read_lists(joinpath(dir, "list.txt"))[1]) == (0.6, 6.6)
        end
    end
    @testset "settings" begin
        cfg = WholeShot.Settings(; workdir="w", t_start=3.0, t_end=3.2)
        @test [i.name for i in WholeShot.inputs_of(cfg)] == [:Te, :Ti, :ne, :rot, :Zeff, :Pnb, :Pec, :B0, :Ip]
        @test endswith(WholeShot.time_dependent_dir(cfg, 1, "fuse29", "TGLFNN"), joinpath("results", "1", "time_dependent_fuse29_tglfnn_3000_3200"))
        @test WholeShot.linear_band("GKNN", "dynamic") && !WholeShot.linear_band("FINN", "none") && !WholeShot.linear_band("GKNN", "fuse29")
        @test WholeShot.time_dependent_pedestals(cfg) == ["dynamic"]
        @test WholeShot.time_dependent_pedestals(WholeShot.Settings(; pedestals=["none", "fuse29"])) == ["fuse29"]
        @test endswith(WholeShot.stationary_dir(cfg, 1, "none", "GKNN"), joinpath("results", "1", "stationary_none_gknn"))
        @test_throws ErrorException WholeShot.check(WholeShot.Settings(; modes=["steady"]))
        @test_throws ErrorException WholeShot.check(WholeShot.Settings(; finn_relax=0.0))
        @test WholeShot.check(WholeShot.Settings(; finn_relax=0.5)).finn_relax == 0.5
        @test WholeShot.Settings().finn_relax == 0.7
        @test WholeShot.Settings().fresco_grid == 65 && WholeShot.check(WholeShot.Settings(; fresco_grid=129)).fresco_grid == 129
        @test_throws ErrorException WholeShot.check(WholeShot.Settings(; fresco_grid=8))
        @test WholeShot.after_ramp_only("FINN") && !WholeShot.after_ramp_only("TGLFNN")
    end
    @testset "phases" begin
        # synthetic discharge: current ramp to 1 s, flat-top to 5 s, ramp-down
        t = collect(0.0:0.1:6.0)
        ip = -1e6 .* [x < 1 ? x : x <= 5 ? 1.0 : 6 - x for x in t]
        f = WholeShot.ip_flat_top(t, ip; fraction=0.98)
        @test f[1] ≈ 1.0 && f[2] ≈ 5.0
        @test WholeShot.ip_flat_top(t, ip; fraction=0.5)[1] ≈ 0.5
        p = Dict(WholeShot.phases([(0.0, "L_mode"), (2.0, "H_mode"), (4.5, "L_mode"), (4.6, "H_mode")], f; early_H_mode_duration=0.8))
        @test p["current_ramp"] == (-Inf, 1.0) && p["L_mode"] == (1.0, 2.0) && p["early_H_mode"] == (2.0, 2.8) && p["flat_top"] == (2.8, 4.5)
        p = Dict(WholeShot.phases([(0.0, "L_mode"), (2.0, "H_mode")], f; early_H_mode_duration=0.8))
        @test p["flat_top"] == (2.8, 5.0)
        p = WholeShot.phases([(0.0, "L_mode")], f; early_H_mode_duration=0.8)
        @test first.(p) == ["current_ramp", "L_mode"] && p[2][2] == (1.0, 5.0)
        @test first.(WholeShot.phases([(0.0, "L_mode"), (2.0, "H_mode")], f)) == ["current_ramp", "L_mode", "early_H_mode", "flat_top"]
    end
    @testset "phase metrics" begin
        t = collect(0.0:0.5:5.0)
        wexp = fill(1.0, length(t))
        w = fill(0.9, length(t))
        s = fill(0.09, length(t))
        m = WholeShot.phase_metrics(t, w, wexp, s, 3.0, 5.0)
        @test m.n == 4 && m.error ≈ -10 && m.sigma ≈ 10 && m.deviation ≈ -0.1 / 0.09
        @test WholeShot.phase_metrics(t, w, wexp, s, 3.0, 5.0; valid=t .< 4).n == 2
        @test WholeShot.phase_metrics(t, w, wexp, s, 9.0, 10.0).n == 0
        nob = WholeShot.phase_metrics(t, w, wexp, fill(NaN, length(t)), 3.0, 5.0)
        @test nob.error ≈ -10 && isnan(nob.deviation)
        @test WholeShot.verdict.([0.5, -1.5, 3.0, NaN]) == ["inside", "marginal", "outside", "no band"]
        @test WholeShot.measured_sigma(Dict("Te" => 0.1, "Ti" => 0.2, "ne" => 0.1), 0.5) ≈ sqrt(0.05^2 + 0.1^2 + 0.1^2)
    end
    @testset "gate and output" begin
        cfg = WholeShot.Settings()
        @test WholeShot.heat_flux_gate([1.0, 2.0], [1.1, 2.1], cfg)
        @test !WholeShot.heat_flux_gate([1.0, 5.0], [1.1, 2.1], cfg)
        @test !WholeShot.heat_flux_gate([1.0, NaN], [1.1, 2.1], cfg)
        @test WholeShot.jsonable(Dict(:a => [1.0, NaN], :b => :x)) == Dict("a" => [1.0, nothing], "b" => "x")
    end
    @testset "time-dependent series" begin
        mktempdir() do dir
            cfg = WholeShot.Settings(; workdir=dir, uncertainties=Dict("Te" => 0.1, "ne" => 0.2))
            t = collect(0.1:0.1:1.0)
            w = fill(2.0e6, length(t))
            traces = Dict("time" => t, "time_dual" => t, "theta" => ["Te", "ne"], "sigma" => [0.1, 0.2], "mode_transitions" => Dict("0.0" => "L_mode", "0.5" => "H_mode"),
                "float64" => Dict("Wth" => w), "experiment" => Dict("Wth" => 1.25 .* w), "experiment_electron_fraction" => fill(0.5, length(t)),
                "dlntheta" => Dict("Wth" => [fill(3.0e6, length(t)), fill(2.0e6, length(t))]))
            open(io -> JSON.print(io, traces), joinpath(dir, "traces.json"), "w")
            d = WholeShot.load_time_dependent(dir, cfg)
            @test d.band == "linear" && d.n_members == 0
            @test all(d.s .≈ sqrt(0.3^2 + 0.4^2))
            @test d.modes == [(0.0, "L_mode"), (0.5, "H_mode")]
            m = WholeShot.phase_metrics(d.t, d.w, d.wexp, d.s, 0.0, 2.0)
            @test m.n == 10 && m.error ≈ -20 && m.sigma ≈ 25 && m.deviation ≈ -1.0
        end
    end
    @testset "actuator histories" begin
        t = collect(0.0:0.001:0.999)
        tt, yy = WholeShot.thinned(t, 2.0 .* t; dt=0.01)
        @test length(tt) == 100 && yy ≈ 2.0 .* tt
        @test WholeShot.thinned([0.0, 1.0, 2.0], [1.0, 2.0, 3.0]; dt=0.01) == ([0.0, 1.0, 2.0], [1.0, 2.0, 3.0])
        dd = WholeShot.IMAS.dd()
        resize!(dd.pf_active.coil, 1)
        c = dd.pf_active.coil[1].current
        c.time, c.data, c.data_σ = t, 2.0 .* t, fill(0.1, length(t))
        WholeShot.thin!(c)
        @test length(c.time) == length(c.data) == 100 && ismissing(c, :data_σ)
        WholeShot.gas_valves!(dd, Dict("time" => [0.0, 1.0], "GASA" => [0.0, 10.0], "GASB" => [1.0, 1.0], "note" => "x"))
        @test [v.name for v in dd.gas_injection.valve] == ["GASA", "GASB"]
        @test dd.gas_injection.valve[1].flow_rate.data ≈ [0.0, 10.0 * WholeShot.TORR_L_PER_S]
        WholeShot.gas_valves!(dd, Dict("time" => [0.0, 1.0], "GASA" => [2.0, 2.0]))
        @test length(dd.gas_injection.valve) == 2
        dc = dd.pulse_schedule.density_control
        @test dc.time == [0.0, 1.0] && [v.name for v in dc.valve] == ["GASA", "GASB"]
        @test dc.valve[1].flow_rate.reference ≈ fill(2.0 * WholeShot.TORR_L_PER_S, 2)
        # a section with its own times keeps them
        dd = WholeShot.IMAS.dd()
        dd.pulse_schedule.density_control.time = [0.0, 0.5, 1.0]
        WholeShot.gas_valves!(dd, Dict("time" => [0.0, 1.0], "GASA" => [0.0, 10.0]))
        @test dd.pulse_schedule.density_control.valve[1].flow_rate.reference ≈ [0.0, 5.0, 10.0] .* WholeShot.TORR_L_PER_S
    end
    @testset "stationary series without dual numbers" begin
        mktempdir() do dir
            cfg = WholeShot.Settings(; workdir=dir)
            prof = Dict(k => Dict("exp" => [1.0, 1.0], "float64" => [1.0, 1.0]) for k in ("Te", "Ti", "ne", "rot", "pressure_thermal"))
            row(w) = Dict("slice_ms" => 3000, "time" => 3.0, "theta" => ["Te"], "sigma" => [0.1], "y_exp" => [1.0], "y_float64" => [w], "rho" => [0.0, 1.0],
                "profiles" => prof, "info_float64" => Dict("gate_converged" => true))
            open(io -> JSON.print(io, row(0.9)), joinpath(dir, "slice_3000.json"), "w")
            d = WholeShot.load_stationary(dir, cfg)
            @test d.band == "none" && d.w == [0.9] && isnan(d.s[1]) && d.ok == [true]
            for (k, w) in enumerate((0.8, 0.9, 1.0))
                open(io -> JSON.print(io, row(w)), joinpath(dir, "slice_3000_ens_0$k.json"), "w")
            end
            d = WholeShot.load_stationary(dir, cfg)
            @test d.band == "ensemble" && d.s[1] ≈ 0.1 && length(d.rows) == 1
        end
    end
    @testset "replay" begin
        IMAS = WholeShot.IMAS
        @test WholeShot.check(WholeShot.Settings(; modes=["replay"])).modes == ["replay"]
        @test endswith(WholeShot.replay_dir(WholeShot.Settings(; workdir="w"), 1), joinpath("results", "1", "replay"))
        @test endswith(WholeShot.replay_dir(WholeShot.Settings(; workdir="w", t_start=3.0), 1), joinpath("results", "1", "replay_3000_end"))
        dd = IMAS.dd()
        dd.core_profiles.time = [0.0, 1.0]
        dd.core_profiles.global_quantities.ip = [1e6, 1.1e6]
        dd.core_profiles.global_quantities.ejima = [0.4]                 # not on the time base
        dd.core_sources.time = [0.0, 1.0]
        resize!(dd.core_sources.source, 1)
        dd.core_sources.source[1].identifier.name = "ohmic"
        resize!(dd.pf_active.coil, 1)
        dd.pf_active.coil[1].name = "F1A"
        @test WholeShot.imas_ready!(dd; comment="test") == ["core_profiles.global_quantities.ejima"]
        @test dd.core_profiles.ids_properties.homogeneous_time == 1      # a time base of its own
        @test dd.core_sources.ids_properties.homogeneous_time == 0       # each source slice carries its time
        @test dd.pf_active.ids_properties.homogeneous_time == 0          # no time base
        @test dd.pf_active.ids_properties.version_put.data_dictionary == WholeShot.DATA_DICTIONARY
        @test dd.core_profiles.ids_properties.comment == "test"
        @test ismissing(dd.core_profiles.global_quantities, :ejima) && dd.core_profiles.global_quantities.ip == [1e6, 1.1e6]
        @test isempty(dd.equilibrium)                                    # an empty IDS is left empty
        mktempdir() do dir
            WholeShot.write_imas(dd, joinpath(dir, "imas"); shot=1)
            @test isfile(joinpath(dir, "imas", "fuse.h5"))
            back = IMAS.IMASdd.h5i2imas(joinpath(dir, "imas", "master.h5"))
            @test back.core_profiles.global_quantities.ip == [1e6, 1.1e6] && back.pf_active.coil[1].name == "F1A"
            # the summary of the analysis reads the traces of a replay run
            cfg = WholeShot.Settings(; workdir=dir)
            @test !WholeShot.replay_summary(cfg, 1)
            mkpath(WholeShot.replay_dir(cfg, 1))
            tr(x) = Dict("ip" => [x, x], "li_3" => [1.0, nothing], "q_95" => [nothing, nothing], "q0" => [1.0, 1.0], "Wth" => [1.0, 1.0])
            open(io -> JSON.print(io, Dict("t_start" => 0.5, "time" => [1.0, 2.0], "run" => tr(1.1e6), "experiment" => tr(1.0e6))), joinpath(WholeShot.replay_dir(cfg, 1), "traces.json"), "w")
            @test WholeShot.replay_summary(cfg, 1)
        end
    end
end
