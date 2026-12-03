using VVUQ
using Test
import JSON
using Random

const CORE_TRANSPORT = joinpath(pkgdir(VVUQ), "workflows", "core_transport")

@testset "VVUQ" begin
    @testset "lists" begin
        mktemp() do path, io
            println(io, "# device shot time_ms mode\nD3D 1 2000 L extra e_ss=63.1\n\nD3D 1 2000 L   # twice\nNSTX 2 300")
            close(io)
            slices = read_lists(path)
            @test length(slices) == 2
            @test slices[1] == Slice("D3D", 1, 2000, "L", ("extra", "e_ss=63.1"))
            @test VVUQ.extra_value(slices[1], "e_ss", nothing) == "63.1"
            @test VVUQ.extra_value(slices[1], "e_sw", nothing) === nothing
            @test slices[2].mode == "all" && slices[2].extra == ()
            @test VVUQ.key(slices[2]) == "2_300"
            @test_throws ErrorException VVUQ.single_device(slices)
            @test VVUQ.single_device(slices[1:1]) == "D3D"
        end
        mktemp() do path, io
            println(io, "D3D 1")
            close(io)
            @test_throws ErrorException read_lists(path)
        end
    end

    @testset "workflow lists" begin
        wf = load_workflow(CORE_TRANSPORT)
        @test wf["name"] == "core_transport"
        # the DIII-D lists are not in the repository (restricted data): checked where a copy is present
        for (name, device, mode) in (("d3d_Lmode_100", "D3D", "L"), ("d3d_Hmode_100", "D3D", "H"), ("mast_100", "MAST", "all"))
            if !isfile(joinpath(wf["dir"], wf["lists"][name]["file"]))
                @test device == "D3D"
                @test occursin("not part of the repository", try resolve_list(wf, name) catch e; sprint(showerror, e) end)
                continue
            end
            slices = read_lists(resolve_list(wf, name))      # also verifies the checksum
            @test length(slices) == 100
            @test length(unique(s.shot for s in slices)) == 100
            @test all(s.device == device && s.mode == mode for s in slices)
        end
        @test isfile(resolve_reference(wf, "mast_reference_metrics"))
        # command-line arguments: a declared name, a declared file name, or any existing file
        mast = resolve_list(wf, "mast_100")
        @test VVUQ.resolve_declared(wf, "lists", "mast_100") == mast
        @test VVUQ.resolve_declared(wf, "lists", "lists/mast_100.txt") == mast
        @test VVUQ.resolve_declared(wf, "reference", "mast_reference_metrics.csv") == resolve_reference(wf, "mast_reference_metrics")
        mktempdir() do dir
            other = joinpath(dir, "my_list.txt")
            write(other, "D3D 1 2 all\n")
            @test VVUQ.resolve_declared(wf, "lists", other) == other
            changed = joinpath(dir, "mast_100.txt")                      # a declared name with other content
            write(changed, "MAST 1 2 all\n")
            @test_throws ErrorException VVUQ.resolve_declared(wf, "lists", changed)
            @test_throws ErrorException VVUQ.resolve_declared(wf, "lists", joinpath(dir, "nope.txt"))
        end
        @test_throws ErrorException resolve_reference(wf, "nope")
        @test_throws ErrorException resolve_list(wf, "nope")
        bad = deepcopy(wf)
        bad["lists"]["mast_100"]["sha256"] = "0"^64
        @test_throws ErrorException resolve_list(bad, "mast_100")
    end

    @testset "convergence gate" begin
        row(qe, qi; target=[1.0, 2.0, 10.0]) = Dict("rho" => [0.2, 0.3, 0.4], "Qe_TGLF" => qe, "Qe_neoc" => zeros(3), "Qe_target" => target,
            "Qi_TGLF" => qi, "Qi_neoc" => zeros(3), "Qi_target" => target)
        exact = [1.0, 2.0, 10.0]
        @test converged(row(exact, exact))
        @test converged(row([1.29, 2.0, 10.0], exact))                 # within 30 % of the local target
        @test converged(row([2.4, 2.0, 10.0], exact))                  # off locally, within 15 % of the peak target
        @test !converged(row([2.6, 2.0, 10.0], exact))                 # beyond both
        @test converged(row([2.6, 2.0, 10.0], exact); rho_min=0.3)     # the failing radius is inside rho_min
        @test !converged(row([1.0, 4.0, 10.0], exact); rho_min=0.3)
        @test !converged(row(exact, [1.0, 2.0, 14.0]))                 # one channel failing is enough
        @test converged(row([2.6, 2.0, 10.0], exact; target=[-1.0, 2.0, 10.0]))   # radii without a positive target are not scored
        @test !converged(row([1.0, NaN, 10.0], exact))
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

    @testset "metrics" begin
        @test mean_relative_error([1.1, 1.8], [1.0, 2.0]) ≈ 10.0
        @test median_absolute_relative_error([1.1, 1.8, 4.0], [1.0, 2.0, 2.0]) ≈ 10.0
        st = ratio_statistics([0.9, 1.0, 1.1, 1.5, NaN])
        @test st.n == 4 && st.median ≈ 1.05 && st.within_20 == 0.75
        @test st.rms_deviation ≈ 100 * sqrt((0.01 + 0.0 + 0.01 + 0.25) / 4)
        @test ratio_statistics(Float64[]).n == 0
        @test fraction_within([0.8, 1.21], 0.2) == 0.5
    end

    @testset "uncertainty propagation" begin
        inputs = uncertain_inputs(Dict("Ti" => 0.2, "Te" => 0.125, "Ip" => 0.02))
        @test [i.name for i in inputs] == [:Te, :Ti, :Ip]            # fixed order
        @test_throws ErrorException uncertain_inputs(Dict("nope" => 0.1))
        sigma = [i.sigma for i in inputs]
        d = [3.0, 4.0, 0.0]
        @test linear_sigma(d, sigma) ≈ sqrt((3 * 0.125)^2 + (4 * 0.2)^2)
        @test linear_sigma([3.0 4.0 0.0; 0.0 0.0 1.0], sigma) ≈ [linear_sigma(d, sigma), 0.02]
        sh = variance_shares(d, sigma)
        @test sum(sh) ≈ 1 && sh[3] == 0 && sh[2] > sh[1]
        @test deviation_in_sigma(1.2, 1.0, 0.1) ≈ 2.0
        f = VVUQ.sample_factors(inputs, MersenneTwister(1))
        @test Set(keys(f)) == Set([:Te, :Ti, :Ip])
        table = load_workflow(CORE_TRANSPORT)["uncertainties"]
        @test table["Ti"] == 0.2 && table["rot"] == 0.2 && table["Te"] == 0.125 && table["ne"] == 0.125
        @test table["Pnb"] == 0.1 && table["Pec"] == 0.05 && table["B0"] == 0.02 && table["Ip"] == 0.02
    end

    @testset "stages and manifest" begin
        @test VVUQ.select_stages(["analyze", "fetch"], ("fetch", "prepare", "run", "analyze")) == ["fetch", "analyze"]
        @test_throws ErrorException VVUQ.select_stages(["nope"], ("fetch",))
        mktempdir() do dir
            VVUQ.set_status(dir, "fetch", 7, "ok")
            @test read(VVUQ.status_file(dir, "fetch", 7), String) == "ok\n"
            wf = load_workflow(CORE_TRANSPORT)
            list = resolve_list(wf, "mast_100")
            file = write_manifest(joinpath(dir, "m", "run_manifest.json"); workflow=wf, lists=[list], stages=["run"], settings=Dict("rho_end" => 0.75),
                outputs=[list, joinpath(dir, "missing.json")], packages=VVUQ.package_versions(["VVUQ", "JSON"]))
            m = JSON.parsefile(file)
            @test m["workflow"]["name"] == "core_transport"
            @test m["lists"][1]["sha256"] == wf["lists"]["mast_100"]["sha256"]
            @test length(m["outputs"]) == 1
            @test haskey(m["packages"], "JSON")
        end
    end
end

@testset "stored global time" begin
    mktempdir() do dir
        f = joinpath(dir, "dd.json")
        write(f, "{\"core_profiles\":{\"time\":[0.26,0.27,0.28]},\"global_time\":0.27,\"summary\":{}}")
        @test VVUQ.stored_global_time(f) == 0.27
        write(f, "{\"summary\":{}}")
        @test VVUQ.stored_global_time(f) === nothing
        @test VVUQ.stored_global_time(joinpath(dir, "dd.h5")) === nothing
    end
end
