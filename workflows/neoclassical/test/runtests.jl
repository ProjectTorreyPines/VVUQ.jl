# Tests of the neoclassical workflow. Run in the project of this workflow:
#   julia --project=workflows/neoclassical workflows/neoclassical/test/runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "Neoclassical.jl"))
import VVUQ

# a record as `CoreTransport.load_records` returns it, with the predicted ion temperature `ti` times the measured one
function record(shot, converged, ti; qi_neo=1.0)
    rho = Neoclassical.CoreTransport.RHO_ERR
    fit = (Te=fill(1000.0, length(rho)), Ti=collect(2000.0 .* (1 .- 0.5 .* rho)), ne=fill(1.0, length(rho)), w0=fill(1.0, length(rho)))
    pred = (Te=fit.Te .* 1.1, Ti=fit.Ti .* ti, ne=fit.ne, w0=fit.w0)
    pe = (Te=fill(10.0, length(rho)), Ti=fill(100 * abs(ti - 1), length(rho)), ne=zeros(length(rho)), exp=fit, pred=pred)
    row = Dict{String,Any}("rho" => [0.2, 0.5], "Qi_neoc" => [qi_neo, qi_neo], "Qi_target" => [4.0, 4.0])
    return (; fidelity="GKNN", model="m", key="$(shot)_100", shot, time_ms=100, mode="all", converged, wth_exp=1.0, wth=0.5 + 0.5 * ti, row, pe)
end

@testset "neoclassical" begin
    @testset "workflow" begin
        wf = VVUQ.load_workflow(Neoclassical.WORKFLOW_DIR)
        @test wf["name"] == "neoclassical" && Tuple(wf["stages"]) == Neoclassical.STAGES
        @test wf["models"]["candidate"] == "yanccnn" && wf["models"]["baseline"] == "hirshmansigmar"
        list = VVUQ.resolve_declared(wf, "lists", "mast_100")
        @test length(VVUQ.read_lists([list])) == 100
        # the same frozen list as in the core transport workflow
        @test VVUQ.sha256_file(list) == VVUQ.sha256_file(joinpath(Neoclassical.CoreTransport.WORKFLOW_DIR, "lists", "mast_100.txt"))
        @test Neoclassical.default_model("MAST", "GKNN") == "sat3_em_d3d+mastu+nstx_azf-1"
        @test_throws ErrorException Neoclassical.default_model("MAST", "FINN")
        @test Neoclassical.rho_name(0.2) == "Ti_ratio_0p20" && Neoclassical.label_of("yanccnn") == "Yancc-NN" && Neoclassical.label_of("x") == "x"
        @test endswith(Neoclassical.comparison_dir("w", "a", "b"), joinpath("w", "analysis", "neoclassical_a_vs_b"))
    end

    @testset "metrics" begin
        # three slices; the second is not flux-matched with the baseline, so two are scored
        a = [record(1, true, 1.0), record(2, true, 0.9), record(3, true, 1.1; qi_neo=2.0)]
        b = [record(1, true, 1.2; qi_neo=0.5), record(2, false, 1.5), record(3, true, 1.4; qi_neo=1.0)]
        rows = vcat(Neoclassical.slice_metrics(a, "yanccnn", 0.75), Neoclassical.slice_metrics(b, "hirshmansigmar", 0.75))
        @test length(rows) == 6 && all(haskey(r, c) for r in rows for c in Neoclassical.COLUMNS)
        @test rows[1]["Ti_ratio_0p20"] ≈ 1.0 && rows[4]["Ti_ratio_0p50"] ≈ 1.2 && rows[4]["mre_Ti"] ≈ 20 && rows[1]["Qi_neo_share"] ≈ 0.25
        s = Neoclassical.summarize(rows, "yanccnn", "hirshmansigmar")
        @test s["n_common"] == 2 && s["common"] == ["1_100", "3_100"]
        y, h = s["models"]["yanccnn"], s["models"]["hirshmansigmar"]
        @test y["n_run"] == 3 && y["n_converged"] == 3 && h["n_converged"] == 2
        @test y["Ti_ratio_0p30"] ≈ 1.05 && h["Ti_ratio_0p30"] ≈ 1.3 && y["mre_Ti"] ≈ 5 && h["mre_Ti"] ≈ 30
        @test y["Wth_ratio"] ≈ 1.025 && s["Qi_neo_baseline_over_candidate"] ≈ 0.5
        text = sprint(io -> Neoclassical.print_summary(io, s; title="t"))
        @test occursin("Yancc-NN", text) && occursin("Hirshman-Sigmar", text) && occursin("2 slices flux-matched with both", text)
        mktempdir() do dir
            file = Neoclassical.write_slice_metrics(joinpath(dir, "slice_metrics.csv"), rows)
            back = Neoclassical.read_slice_metrics(file)
            @test length(back) == 6 && back[2]["converged"] && !back[5]["converged"] && back[4]["Ti_ratio_0p50"] ≈ 1.2
            @test Neoclassical.summarize(back, "yanccnn", "hirshmansigmar")["models"]["hirshmansigmar"]["mre_Ti"] ≈ 30
            write(joinpath(dir, "bad.csv"), "shot,time_ms\n1,2\n")
            @test_throws ErrorException Neoclassical.read_slice_metrics(joinpath(dir, "bad.csv"))
            # figure of the two slices scored
            png = Neoclassical.comparison_figure(a[[1, 3]], b[[1, 3]], ("Yancc-NN", "Hirshman-Sigmar"), (0.2, 0.75), joinpath(dir, "ti_comparison"))
            @test isfile(png) && filesize(png) > 10_000 && isfile(joinpath(dir, "ti_comparison.pdf"))
        end
    end

    @testset "command line" begin
        a = Neoclassical.parse_commandline(["mast_100", "--workdir", "w", "--stage", "analyze"])
        @test a["lists"] == ["mast_100"] && a["candidate"] == "yanccnn" && a["baseline"] == "hirshmansigmar" && a["fidelity"] == "GKNN"
        @test a["algorithm"] == "simple" && a["step_limit"] == 0.25 && a["max_iterations"] == 500 && a["yanccnn_model"] === nothing
        @test_throws ErrorException Neoclassical.validate("mast_100"; candidate="yanccnn", baseline="yanccnn")
        @test_throws ErrorException Neoclassical.validate("mast_100"; stages=["nope"])
    end
end
