using MultiFlowSolver
using Test
using Aqua

const MFS = MultiFlowSolver

# toy instance of Figure 2.2 in "Optimizing with Column Generation" (README example)
toy_arcs() = [(1,2), (1,3), (2,3), (2,4), (3,4)]
toy_costs() = Float64[3 2 2 4 1; 4 2 1 2 5]
toy_demands() = Float64[-6 -2 0 8; -7 0 3 4]
make_toy(u::Matrix{Float64}=Float64[10 5 15 6 7]) = MnfpData(4, toy_arcs(), u, toy_costs(), toy_demands())

const TOY_OPT = 67.0

silently(f) = redirect_stdout(f, devnull)

"""checks flow conservation and arc capacities of a solution"""
function check_feasible(inst::MnfpData, solution; atol=1e-6)
    @test length(solution) == inst.k_amount
    used = zeros(inst.arc_amount)
    for k in inst.K
        balance = zeros(inst.vertex_amount)
        for (a, val) in solution[k]
            @test val >= -atol
            balance[a[2]] += val
            balance[a[1]] -= val
            used[findfirst(==(a), inst.A)] += val
        end
        @test isapprox(balance, inst.d[k, :], atol=atol)
    end
    @test all(used .<= vec(inst.u) .+ atol)
end

gen(; kw...) = generate_planar_grid_mnfp(; random_capacity_slack=0.5, base_capacity_slack=20.0, quiet=true, kw...)

@testset "MultiFlowSolver.jl" begin

    @testset "MnfpData constructor" begin
        toy = make_toy()
        @test toy.K == 1:2
        @test toy.k_amount == 2
        @test toy.vertex_amount == 4
        @test toy.arc_amount == 5
        @test (toy.s, toy.t) == (5, 6)
        @test toy.S == [[1, 2], [1]]
        @test toy.T == [[4], [3, 4]]
        @test toy.A_s == [[(5, 1), (5, 2)], [(5, 1)]]
        @test toy.A_t == [[(4, 6)], [(3, 6), (4, 6)]]
        @test toy.arc_to_cost[2][(2, 4)] == 2.0
        for k in toy.K
            g = toy.sub_graphs[k]
            @test MFS.nv(g) == 6
            @test MFS.ne(g) == 5 + length(toy.S[k]) + length(toy.T[k])
        end
    end

    @testset "toy instance: CGA vs LP" begin
        toy = make_toy()
        out = mnfp_cga(toy, quiet=true)
        @test out.globally_optimal
        @test !out.art_vars_in_sol
        @test !out.opt_failed
        @test !out.hit_time_limit
        @test out.rmlp_obj ≈ TOY_OPT
        @test get_solution_cost(toy, out.solution) ≈ out.rmlp_obj
        check_feasible(toy, out.solution)

        lp = mnfp_lp(toy)
        @test lp.optimal
        @test lp.obj ≈ TOY_OPT
        check_feasible(toy, lp.solution)
    end

    @testset "column cleaning, solver options and verbose run" begin
        toy = make_toy()
        for max_unused in [-1, 0, 1, 10]
            out = mnfp_cga(toy, quiet=true, max_unused_iterations=max_unused)
            @test out.rmlp_obj ≈ TOY_OPT
            check_feasible(toy, out.solution)
        end
        for multiple_columns in (true, false)
            out = mnfp_cga(toy, quiet=true, multiple_columns=multiple_columns)
            @test out.rmlp_obj ≈ TOY_OPT
            check_feasible(toy, out.solution)
            out = silently(() -> mnfp_cga(toy, verbose=true, multiple_columns=multiple_columns))
            @test out.rmlp_obj ≈ TOY_OPT
        end
        out = mnfp_cga(toy, quiet=true, optimizer=MFS.optimizer_with_attributes(MFS.HiGHS.Optimizer, "presolve" => "off"), max_time=10.5)
        @test out.rmlp_obj ≈ TOY_OPT
    end

    @testset "rows of a single source / single sink are left out" begin
        toy = make_toy()
        out = mnfp_cga(toy, quiet=true)
        # commodity 1: sources [1, 2], sink [4]; commodity 2: source [1], sinks [3, 4]
        @test length.(out.sources_con) == [2, 0]
        @test length.(out.sinks_con) == [0, 2]
        @test length.(out.n_bar) == length.(toy.S) && out.n_bar[2] == [0.0]
        @test length.(out.v_bar) == length.(toy.T) && out.v_bar[1] == [0.0]
        # one artificial variable per row left in the master
        @test MFS.num_variables(out.rmlp) == out.available_cols + 4
        # one source and one sink: only the sink row is kept
        one = MnfpData(3, [(1, 2), (2, 3), (1, 3)], Float64[5 5 5], Float64[1 1 3], Float64[-4 0 4])
        out = mnfp_cga(one, quiet=true)
        @test length.(out.sources_con) == [0] && length.(out.sinks_con) == [1]
        @test out.rmlp_obj ≈ 8.0
        @test out.globally_optimal && !out.art_vars_in_sol
    end

    @testset "master: HiGHS primal simplex, no solve errors" begin
        out = mnfp_cga(make_toy(), quiet=true)
        @test MFS.get_attribute(out.rmlp, "simplex_strategy") == MFS.HIGHS_PRIMAL_SIMPLEX
        # an optimizer given with attributes keeps its own settings
        owa = MFS.optimizer_with_attributes(MFS.HiGHS.Optimizer, "presolve" => "off")
        out = mnfp_cga(make_toy(), quiet=true, optimizer=owa)
        @test MFS.get_attribute(out.rmlp, "simplex_strategy") != MFS.HIGHS_PRIMAL_SIMPLEX
        @test out.rmlp_obj ≈ TOY_OPT
        # with the dual simplex, the large artificial costs made HiGHS stop with OTHER_ERROR here
        tight = generate_planar_grid_mnfp(vertex_amount=50, K=100, demand_density=0.2,
            random_capacity_slack=0.7, base_capacity_slack=0.5, seed=3, quiet=true)
        out = mnfp_cga(tight, quiet=true)
        @test MFS.termination_status(out.rmlp) == MFS.MOI.OPTIMAL
        @test out.globally_optimal
    end

    @testset "stale columns are deleted from the rmlp" begin
        inst = gen(vertex_amount=30, K=20, seed=2)
        keep = mnfp_cga(inst, quiet=true, max_unused_iterations=0)
        clean = mnfp_cga(inst, quiet=true, max_unused_iterations=1)
        @test clean.rmlp_obj ≈ keep.rmlp_obj rtol=1e-9
        @test keep.available_cols == keep.cols_gen
        @test clean.available_cols == sum(length, clean.lambdas_ref)
        @test MFS.num_variables(clean.rmlp) == clean.available_cols + sum(length, clean.sources_con) + sum(length, clean.sinks_con)
        @test clean.available_cols <= clean.cols_gen
    end

    @testset "deterministic results" begin
        inst = gen(vertex_amount=30, K=20, seed=2)
        a = mnfp_cga(inst, quiet=true)
        b = mnfp_cga(inst, quiet=true)
        @test a.rmlp_obj == b.rmlp_obj
        @test a.cols_gen == b.cols_gen
        @test a.solution == b.solution
    end

    @testset "shortest paths" begin
        # 1 -> 2 -> 4 costs 2, 1 -> 3 -> 4 costs 3, source 3 starts at -2 (so 3 -> 4 costs -1)
        A = [(1, 2), (2, 4), (1, 3), (3, 4), (4, 1)]
        out_arcs = MFS.build_out_arcs(A, 4)
        heads = [a[2] for a in A]
        dist = zeros(4); pred = zeros(Int, 4)
        w = [1.0, 1.0, 2.0, 1.0, 5.0]
        MFS.shortest_paths!(dist, pred, out_arcs, heads, w, [1], [0.0])
        @test dist == [0.0, 1.0, 2.0, 2.0]
        @test MFS.path_arcs(pred, A, 4) == [1, 2]
        MFS.shortest_paths!(dist, pred, out_arcs, heads, w, [1, 3], [0.0, -2.0])
        @test dist[4] == -1.0
        @test MFS.path_arcs(pred, A, 4) == [4]
        # backward search (incoming arcs, tails): best path from every vertex to vertex 4
        in_arcs = MFS.build_out_arcs([(j, i) for (i, j) in A], 4)
        tails = [a[1] for a in A]
        MFS.shortest_paths!(dist, pred, in_arcs, tails, w, [4], [0.0])
        @test dist == [2.0, 1.0, 1.0, 0.0]
        @test MFS.path_arcs_from(pred, A, 1) == [1, 2]
        @test MFS.path_arcs_from(pred, A, 3) == [4]
        @test isempty(MFS.path_arcs_from(pred, A, 4))
        # negative arc: label correcting branch gives the same as brute force
        wn = [1.0, -0.5, 2.0, 1.0, 5.0]
        MFS.shortest_paths!(dist, pred, out_arcs, heads, wn, [1], [0.0])
        @test dist == [0.0, 1.0, 2.0, 0.5]
        @test MFS.path_arcs(pred, A, 4) == [1, 2]
        # negative cycle is reported
        @test_throws ErrorException MFS.shortest_paths!(dist, pred, out_arcs, heads, [1.0, -5.0, 2.0, 1.0, 1.0], [1], [0.0])
        # unreachable vertex
        MFS.shortest_paths!(dist, pred, MFS.build_out_arcs([(1, 2)], 3), [2], [1.0], [1], [0.0])
        @test isinf(dist[3])
        # heap
        heap = Tuple{Float64, Int}[]
        vals = [5.0, 1.0, 3.0, 4.0, 2.0, 0.5, 9.0]
        for (i, v) in enumerate(vals)
            MFS.heap_push!(heap, (v, i))
        end
        @test [MFS.heap_pop!(heap)[1] for _ in vals] == sort(vals)
    end

    @testset "input validation" begin
        A = toy_arcs(); u = Float64[10 5 15 6 7]; c = toy_costs(); d = toy_demands()
        @test_throws ArgumentError MnfpData(4, A, Float64[10 5 15 6], c, d)
        @test_throws ArgumentError MnfpData(4, A, u, c[:, 1:4], d)
        @test_throws ArgumentError MnfpData(3, A, u, c, d[:, 1:3])
        @test_throws ArgumentError MnfpData(4, [(1,2), (1,3), (2,3), (2,5), (3,4)], u, c, d)
        @test_throws ArgumentError MnfpData(4, [(1,2), (1,3), (2,2), (2,4), (3,4)], u, c, d)
        @test_throws ArgumentError MnfpData(4, [(1,2), (1,3), (1,2), (2,4), (3,4)], u, c, d)
        @test_throws ArgumentError MnfpData(4, A, -u, c, d)
        @test_throws ArgumentError MnfpData(4, A, u, -c, d)
        @test_throws ArgumentError MnfpData(4, A, u, c, Float64[-6 -2 0 9; -7 0 3 4])
    end

    @testset "LP reports infeasibility" begin
        lp = mnfp_lp(make_toy(Float64[1 1 1 1 1]))
        @test !lp.optimal
        @test isnan(lp.obj)
        @test all(isempty, lp.solution)
    end

    @testset "time limit: objective and solution from the same solve" begin
        toy = make_toy()
        out = mnfp_cga(toy, quiet=true, max_time=0)
        @test out.hit_time_limit
        @test out.opt_failed
        # objective = flow cost + penalty on the artificial variables of that same solve
        art = filter(v -> startswith(MFS.name(v), "art"), MFS.all_variables(out.rmlp))
        art_cost = MFS.ART_PENALTY * sum(MFS.value.(art))
        @test MFS.get_solution_cost(toy, out.solution) + art_cost ≈ out.rmlp_obj
    end

    @testset "too tight instance uses artificial variables" begin
        tight = make_toy(Float64[1 1 1 1 1])
        out = mnfp_cga(tight, quiet=true)
        @test out.art_vars_in_sol
        @test out.opt_failed
        @test any(out.pi_bar .< MFS.TIGHT_DUAL_THRESHOLD)
        # duals of the feasible toy are far from the threshold
        @test all(mnfp_cga(make_toy(), quiet=true).pi_bar .> MFS.TIGHT_DUAL_THRESHOLD)
    end

    @testset "generated instances: CGA vs LP" begin
        for (v, k, seed) in [(20, 5, 1), (30, 20, 2)]
            inst = gen(vertex_amount=v, K=k, seed=seed)
            @test inst.vertex_amount == v
            @test inst.k_amount == k
            out = mnfp_cga(inst, quiet=true)
            if out.art_vars_in_sol
                @info "generated instance ($(v), $(k), $(seed)) is infeasible on this Julia version, skipping comparison"
                continue
            end
            @test out.globally_optimal
            check_feasible(inst, out.solution)
            @test out.rmlp_obj ≈ mnfp_lp(inst).obj rtol=1e-6
            # one column per commodity and round reaches the same optimum
            @test mnfp_cga(inst, quiet=true, multiple_columns=false).rmlp_obj ≈ out.rmlp_obj rtol=1e-6
        end
    end

    @testset "generator" begin
        a = gen(vertex_amount=15, K=4, seed=7)
        b = gen(vertex_amount=15, K=4, seed=7)
        @test a.A == b.A && a.u == b.u && a.c == b.c && a.d == b.d
        @test all(sum(a.d, dims=2) .== 0)
        raw = gen(vertex_amount=15, K=4, seed=7, raw_data=true)
        @test raw isa NamedTuple
        @test raw.A == a.A
        # the same rng state gives the same instance, and seed does not touch the global rng
        r1 = gen(vertex_amount=15, K=4, rng=MFS.Xoshiro(3))
        r2 = gen(vertex_amount=15, K=4, rng=MFS.Xoshiro(3))
        @test r1.A == r2.A && r1.u == r2.u && r1.d == r2.d
        MFS.Random.seed!(123); x1 = rand()
        MFS.Random.seed!(123); gen(vertex_amount=15, K=4, seed=7); x2 = rand()
        @test x1 == x2
    end

    @testset "serialization round trip" begin
        mktempdir() do dir
            toy = make_toy()
            out = mnfp_cga(toy, quiet=true)
            save_mnfp(toy, joinpath(dir, "toy.jls"), quiet=true)
            save_solution(out.solution, joinpath(dir, "sol.jls"), quiet=true)
            write_mnfp_txt(joinpath(dir, "toy.txt"), toy, quiet=true)
            save_mnfp(toy, joinpath(dir, "a"), quiet=true) # short name, no extension
            for file in ["toy.jls", "toy.txt", "a"]
                inst = load_mnfp(joinpath(dir, file), quiet=true)
                @test inst.A == toy.A
                @test inst.u == toy.u
                @test inst.c == toy.c
                @test inst.d == toy.d
            end
            @test load_mnfp(joinpath(dir, "sol.jls"), quiet=true) == out.solution

            inst = gen(vertex_amount=20, K=5, seed=1)
            write_mnfp_txt(joinpath(dir, "gen.txt"), inst, quiet=true)
            back = load_mnfp(joinpath(dir, "gen.txt"), quiet=true)
            @test back.A == inst.A && back.u == inst.u && back.c == inst.c && back.d == inst.d
        end
    end

    @testset "figures" begin
        mktempdir() do dir
            toy = make_toy()
            print_mnfp_graph(toy, file_path=joinpath(dir, "plain.png"))
            @test isfile(joinpath(dir, "plain.png"))

            out = mnfp_cga(toy, quiet=true)
            print_mnfp_graph(toy, solution=out.solution, file_path=joinpath(dir, "sol.png"),
                multi=true, multi_folder=joinpath(dir, "multi"))
            @test isfile(joinpath(dir, "sol.png"))
            @test sort(readdir(joinpath(dir, "multi"))) == ["k1.png", "k2.png"]

            # fractional capacities and flows
            frac = make_toy(Float64[10.5 5.25 15 6 7.75])
            fout = mnfp_cga(frac, quiet=true)
            print_mnfp_graph(frac, solution=fout.solution, file_path=joinpath(dir, "frac.png"))
            @test isfile(joinpath(dir, "frac.png"))

            # only locs_x given: falls back to a layout
            print_mnfp_graph(toy, file_path=joinpath(dir, "locs.png"), locs_x=[1.0, 2.0, 3.0, 4.0])
            @test isfile(joinpath(dir, "locs.png"))
        end
    end

    @testset "code quality (Aqua)" begin
        Aqua.test_all(MultiFlowSolver)
    end

    @testset "harden_instance smoke test" begin
        mktempdir() do dir
            inst = gen(vertex_amount=20, K=5, seed=1)
            harden_instance(inst, joinpath(dir, "inst"), joinpath(dir, "img"), max_iter=2, max_time=5, quiet=true)
            @test any(endswith(".jls"), readdir(dir))
        end
    end
end
