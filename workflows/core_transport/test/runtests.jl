# Tests of the core transport workflow. Run in the project of this workflow:
#   julia --project=workflows/core_transport workflows/core_transport/test/runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "CoreTransport.jl"))
import VVUQ

@testset "core_transport" begin
    @testset "settings" begin
        d3d = CoreTransport.Settings("d3d"; workdir="w", neoclassical="changhinton", rho_end=0.8, shots=[2], runs=nothing)
        @test d3d.device == "D3D" && d3d.rho_start == 0.1 && d3d.evolve_densities == :flux_match && d3d.gate_rho_min == 0.0
        @test CoreTransport.run_tag(d3d) == "changhinton_rho0p80"
        @test CoreTransport.database(d3d) == joinpath(abspath("w"), "db")
        @test endswith(CoreTransport.results_dir(d3d, "GKNN"), joinpath("results", "GKNN_changhinton_rho0p80"))
        @test CoreTransport.h5name(d3d, 1, "CERAUTO") == "D3D_1_EFIT02_ZIPFIT01_CERAUTO.h5"
        @test CoreTransport.selected_shots([VVUQ.Slice("D3D", 1, 1, "L"), VVUQ.Slice("D3D", 2, 1, "L")], d3d) == [2]
        mast = CoreTransport.Settings("MAST")
        @test mast.evolve_densities == :fixed && mast.evolve_rotation == :fixed && mast.gate_rho_min == 0.3
        @test mast.neoclassical == "hirshmansigmar" && mast.wth_fit_over_efit == (0.45, 1.1)
        @test collect(CoreTransport.rho_transport(mast)) ≈ collect(0.2:0.05:0.75)
        @test CoreTransport.fidelities(mast) == ["GKNN", "TGLFNN"]
        @test length(CoreTransport.models_of(mast, "TGLFNN")) == 2
        @test CoreTransport.mast_rawname(VVUQ.Slice("MAST", 23394, 270, "all")) == "mast_raw_23394_0270.json"
        @test CoreTransport.rawdir(mast) == joinpath(abspath("vvuq_work"), "raw")
        @test_throws ErrorException CoreTransport.Settings("JET")
        @test [i.name for i in CoreTransport.inputs_of(mast)] == [:Te, :Ti, :ne, :rot, :Pnb, :Pec, :B0, :Ip]
        @test isfile(CoreTransport.d3d_exporter()) && isfile(CoreTransport.mast_exporter())
        mktempdir() do dir
            log = joinpath(dir, "fetch.log")
            @test CoreTransport.cer_channels(log) === nothing
            write(log, "Saving ODS\n")
            @test CoreTransport.cer_channels(log) === nothing
            write(log, "Saving ODS\nCER channels: 0\n")
            @test CoreTransport.cer_channels(log) == 0
            write(log, "CER channels: 43\n")
            @test CoreTransport.cer_channels(log) == 43
        end
    end

    @testset "command line" begin
        a = CoreTransport.parse_commandline(["list.txt", "--runs", "TGLFNN:a,GKNN:a", "--uncertainties", "Te=0.1"])
        @test a["runs"] == "TGLFNN:a,GKNN:a" && a["neoclassical"] === nothing && a["stage"] == "fetch,prepare,run,analyze"
        @test_throws ErrorException CoreTransport.validate(joinpath(CoreTransport.WORKFLOW_DIR, "lists", "mast_100.txt"); stages=["nope"])
    end

    @testset "extension" begin
        act = VVUQ.fluxmatch_act(; fidelity="GKNN", model="sat3_em_d3d_azf-1_withnegD", neoclassical="hirshmansigmar", rho_transport=0.2:0.05:0.75, evolve_rotation=:fixed, lump_ions=nothing)
        @test act.ActorTGLF.model == :GKNN && act.ActorTGLF.tglfnn_model == "sat3_em_d3d_azf-1_withnegD" && act.ActorFluxMatcher.evolve_rotation == :fixed
        @test act.ActorFluxMatcher.algorithm == :simple && act.ActorFluxMatcher.step_limit == 0.25 && act.ActorFluxMatcher.max_iterations == 500
        @test hasmethod(VVUQ.prepare_mast_slice, Tuple{String,String}) && hasmethod(VVUQ.seeded_dd, Tuple{CoreTransport.IMAS.DD{Float64},Vector{Symbol}})
    end
end

include("extension.jl")
