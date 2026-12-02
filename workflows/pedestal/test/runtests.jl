# Tests of the pedestal skeleton:  julia --project=workflows/pedestal workflows/pedestal/test/runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "Pedestal.jl"))
import VVUQ

@testset "pedestal skeleton" begin
    wf = VVUQ.load_workflow(Pedestal.WORKFLOW_DIR)
    @test wf["name"] == "pedestal" && wf["status"] == "skeleton"
    @test [i.name for i in VVUQ.uncertain_inputs(wf["uncertainties"])] == [:Te, :Ti, :ne, :B0, :Ip]
    m = Pedestal.regime_metrics([8.0, 10.0, 12.0], [10.0, 10.0, 10.0])
    @test m.n == 3 && m.median_ratio == 1.0 && m.mare ≈ 100 / 6 && m.f20 ≈ 2 / 3
    mktemp() do path, io
        println(io, "# device shot time_ms regime\nD3D 1 3000 ELMy t_start_ms=2800\nD3D 2 2500 QH")
        close(io)
        slices = VVUQ.read_lists(path)
        @test [s.mode for s in slices] == ["ELMy", "QH"]
        @test VVUQ.extra_value(slices[1], "t_start_ms", nothing) == "2800"
        @test_throws ErrorException Pedestal.main([path, "--stage", "prepare"])
        @test_throws ErrorException Pedestal.main([path, "--stage", "analyze"])
    end
end
