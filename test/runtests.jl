using VVUQ
using Test
import JSON

@testset "VVUQ" begin
    @testset "lists" begin
        for (file, mode) in (("d3d_Lmode_100.txt", "L"), ("d3d_Hmode_100.txt", "H"))
            slices = read_lists(joinpath(lists_dir(), file))
            @test length(slices) == 100
            @test length(unique(s.shot for s in slices)) == 100
            @test all(s.device == "D3D" && s.mode == mode for s in slices)
        end
        mktemp() do path, io
            println(io, "# device shot time_ms mode\nD3D 1 2000 L extra\n\nD3D 1 2000 L   # twice\nNSTX 2 300")
            close(io)
            slices = read_lists(path)
            @test length(slices) == 2
            @test slices[1] == Slice("D3D", 1, 2000, "L")
            @test slices[2].mode == "all"
            @test VVUQ.key(slices[2]) == "2_300"
            @test_throws ErrorException VVUQ.d3d_only(slices, Settings(), "fetch")
            @test VVUQ.d3d_only(slices[1:1], Settings(), "fetch") === nothing
        end
        mktemp() do path, io
            println(io, "D3D 1")
            close(io)
            @test_throws ErrorException read_lists(path)
        end
    end

    @testset "convergence gate" begin
        row(qe, qi; target=[1.0, 2.0, 10.0]) = Dict("Qe_TGLF" => qe, "Qe_neoc" => zeros(3), "Qe_target" => target, "Qi_TGLF" => qi, "Qi_neoc" => zeros(3), "Qi_target" => target)
        exact = [1.0, 2.0, 10.0]
        @test converged(row(exact, exact))
        @test converged(row([1.29, 2.0, 10.0], exact))                 # within 30 % of the local target
        @test converged(row([2.4, 2.0, 10.0], exact))                  # off locally, within 15 % of the peak target
        @test !converged(row([2.6, 2.0, 10.0], exact))                 # beyond both
        @test !converged(row(exact, [1.0, 2.0, 14.0]))                 # one channel failing is enough
        @test converged(row([2.6, 2.0, 10.0], exact; target=[-1.0, 2.0, 10.0]))   # radii without a positive target are not scored
        @test !converged(row([NaN, 2.0, 10.0], exact))
        @test !converged(row(exact, exact; target=[-1.0, -2.0, -10.0]))
        @test !converged(row([2.4, 2.0, 10.0], exact); floor=0.1)
        r = row(zeros(3), exact)
        r["Qe_neoc"] = exact                                             # neoclassical flux counts towards the prediction
        @test converged(r)
    end

    @testset "result tables" begin
        rows = [Dict("shot" => 1, "WTH" => 2.0), Dict("shot" => 2, "WTH" => 3.0)]
        columnwise = Dict("shot" => [1, 2], "WTH" => [2.0, 3.0])
        indexed = Dict("columns" => [[1, 2], [2.0, 3.0]], "colindex" => Dict("lookup" => Dict("shot" => 1, "WTH" => 2)))
        for data in (rows, columnwise, indexed)
            mktemp() do path, io
                JSON.print(io, data)
                close(io)
                got = VVUQ.load_rows(path)
                @test length(got) == 2
                @test got[2]["shot"] == 2 && got[2]["WTH"] == 3.0
            end
        end
    end

    @testset "settings" begin
        cfg = Settings(; workdir="w", neoclassical="yanccnn", rho_end=0.8, shots=[2])
        @test VVUQ.run_tag(cfg) == "yanccnn_rho0p80"
        @test VVUQ.database(cfg) == joinpath(abspath("w"), "db")
        @test VVUQ.database(Settings(; database="/x/y")) == "/x/y"
        @test endswith(VVUQ.results_dir(cfg, "GKNN"), joinpath("results", "GKNN_yanccnn_rho0p80"))
        @test VVUQ.h5name(cfg, 1, "CERAUTO") == "D3D_1_EFIT02_ZIPFIT01_CERAUTO.h5"
        @test VVUQ.selected_shots([Slice("D3D", 1, 1, "L"), Slice("D3D", 2, 1, "L")], cfg) == [2]
        @test isfile(VVUQ.exporter())
        @test_throws ErrorException validate(joinpath(lists_dir(), "d3d_Lmode_100.txt"); stages=["nope"])
    end
end
