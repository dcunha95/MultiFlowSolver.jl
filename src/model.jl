using LinearAlgebra
using Graphs
using JuMP
using HiGHS

# default penalty of the artificial variables in the rmlp
const ART_PENALTY = 1e9

# HiGHS `simplex_strategy` value of the primal simplex method, used for the restricted master
const HIGHS_PRIMAL_SIMPLEX = 4

# capacity duals below this are caused by the artificial variables (instance too tight)
const TIGHT_DUAL_THRESHOLD = -1e-3 * ART_PENALTY

# custom types
const CapacityConstraintRef = JuMP.Containers.DenseAxisArray

############################################################################ shortest paths

"""outgoing arc indices of each vertex (arcs indexed as in `A`)"""
function build_out_arcs(A::Vector{Tuple{Int, Int}}, vertex_amount::Int)::Vector{Vector{Int}}
    out_arcs = Vector{Int}[Int[] for _ in 1:vertex_amount]
    for (n, (i, _)) in enumerate(A)
        push!(out_arcs[i], n)
    end
    return out_arcs
end

function heap_push!(heap::Vector{Tuple{Float64, Int}}, x::Tuple{Float64, Int})
    push!(heap, x)
    i = length(heap)
    while i > 1
        p = i >> 1
        heap[p] <= heap[i] && break
        heap[p], heap[i] = heap[i], heap[p]
        i = p
    end
    return heap
end

function heap_pop!(heap::Vector{Tuple{Float64, Int}})::Tuple{Float64, Int}
    top = heap[1]
    last = pop!(heap)
    n = length(heap)
    if n > 0
        heap[1] = last
        i = 1
        while true
            l = 2i
            l > n && break
            m = (l < n && heap[l+1] < heap[l]) ? l + 1 : l
            heap[i] <= heap[m] && break
            heap[i], heap[m] = heap[m], heap[i]
            i = m
        end
    end
    return top
end

"""
    shortest_paths!(dist, pred, out_arcs, heads, w, init_vertices, init_labels)

Multi-source shortest paths: vertex `init_vertices[i]` starts with label `init_labels[i]`
(any sign), arc `n` costs `w[n]`. Fills `dist` and `pred` (`pred[v]` is the arc entering `v`,
0 for a starting vertex or an unreachable one). Uses Dijkstra when every `w[n] >= 0`, otherwise
a label-correcting method (errors on negative cycles).
"""
function shortest_paths!(
    dist::Vector{Float64}, pred::Vector{Int},
    out_arcs::Vector{Vector{Int}}, heads::Vector{Int}, w::Vector{Float64},
    init_vertices::Vector{Int}, init_labels::Vector{Float64},
)
    fill!(dist, Inf)
    fill!(pred, 0)
    for (v, l) in zip(init_vertices, init_labels)
        dist[v] = min(dist[v], l)
    end

    if all(>=(0.0), w)
        # Dijkstra: the initial labels act as arcs from a super source, so they may be negative
        heap = Tuple{Float64, Int}[]
        for v in init_vertices
            heap_push!(heap, (dist[v], v))
        end
        while !isempty(heap)
            (dv, v) = heap_pop!(heap)
            dv > dist[v] && continue
            for n in out_arcs[v]
                j = heads[n]
                nd = dv + w[n]
                if nd < dist[j]
                    dist[j] = nd
                    pred[j] = n
                    heap_push!(heap, (nd, j))
                end
            end
        end
    else
        # label correcting (queue based Bellman-Ford)
        vertex_amount = length(dist)
        in_queue = falses(vertex_amount)
        relaxed = zeros(Int, vertex_amount)
        queue = unique(init_vertices)
        in_queue[queue] .= true
        head = 1
        while head <= length(queue)
            v = queue[head]
            head += 1
            in_queue[v] = false
            for n in out_arcs[v]
                j = heads[n]
                nd = dist[v] + w[n]
                if nd < dist[j] - 1e-12
                    dist[j] = nd
                    pred[j] = n
                    relaxed[j] += 1
                    relaxed[j] > vertex_amount && error("negative cycle in pricing graph")
                    if !in_queue[j]
                        in_queue[j] = true
                        push!(queue, j)
                    end
                end
            end
        end
    end
    return dist, pred
end

"""arc indices (in order) of the path ending at `v`, following `pred`"""
function path_arcs(pred::Vector{Int}, A::Vector{Tuple{Int, Int}}, v::Int)::Vector{Int}
    arcs = Int[]
    while pred[v] != 0
        n = pred[v]
        push!(arcs, n)
        v = A[n][1]
        length(arcs) > length(pred) && error("cycle while rebuilding path")
    end
    return reverse!(arcs)
end

"""
arc indices (in order) of the path starting at `v`, following `succ` (`succ[v]` is the arc
leaving `v`, as `pred` of a backward search: [`shortest_paths!`](@ref) on incoming arcs)
"""
function path_arcs_from(succ::Vector{Int}, A::Vector{Tuple{Int, Int}}, v::Int)::Vector{Int}
    arcs = Int[]
    while succ[v] != 0
        n = succ[v]
        push!(arcs, n)
        v = A[n][2]
        length(arcs) > length(succ) && error("cycle while rebuilding path")
    end
    return arcs
end

"""a column of commodity k: visited vertices, used arcs and cost"""
struct PathColumn
    vertices::Vector{Int}
    used_arcs::Vector{Tuple{Int, Int}}
    cost::Float64
end

function PathColumn(arcs::Vector{Int}, A::Vector{Tuple{Int, Int}}, c::Matrix{Float64}, k::Int, first_vertex::Int)::PathColumn
    used_arcs = Tuple{Int, Int}[A[n] for n in arcs]
    vertices = Int[first_vertex; Int[a[2] for a in used_arcs]]
    cost = isempty(arcs) ? 0.0 : sum(c[k, n] for n in arcs)
    return PathColumn(vertices, used_arcs, cost)
end

"""
the column of commodity `k` given by a pricing search tree `pred`: the path ending at `v` for a
forward search from the sources, or starting at `v` for a `backward` search from the sinks
"""
function priced_column(pred::Vector{Int}, A::Vector{Tuple{Int, Int}}, c::Matrix{Float64}, k::Int, v::Int, backward::Bool)::PathColumn
    if backward
        return PathColumn(path_arcs_from(pred, A, v), A, c, k, v)
    end
    arcs = path_arcs(pred, A, v)
    return PathColumn(arcs, A, c, k, isempty(arcs) ? v : A[arcs[1]][1])
end

############################################################################ rmlp helpers

"""
adds the lambda to the rmlp and ref array.

`source_pos[k]` / `sink_pos[k]` map a vertex to its position in `sources[k]` / `sinks[k]`.
The variable gets a name (`λk_i`) only if `named`, since naming every column costs time.
"""
function add_lambda_to_rmlp(
    rmlp::GenericModel{Float64}, k::Int, col::PathColumn,
    sources::Vector{Vector{ConstraintRef}}, sinks::Vector{Vector{ConstraintRef}},
    source_pos::Vector{Dict{Int, Int}}, sink_pos::Vector{Dict{Int, Int}},
    lambdas_ref::Vector{Vector{VariableRef}}, capacity_con, name_counter::Vector{Int};
    named::Bool=false,
)::VariableRef

    name_counter[k] += 1
    base_name::String = named ? "λ$(k)_$(name_counter[k])" : ""
    new_lambda_ref::VariableRef = @variable(rmlp, base_name=base_name, lower_bound=0.0)

    # set coefficient in capacity constraints
    for a in col.used_arcs
        set_normalized_coefficient(capacity_con[a], new_lambda_ref, 1.0)
    end

    # set coefficient in demand constraints
    pos = get(source_pos[k], col.vertices[1], 0)
    if pos > 0
        set_normalized_coefficient(sources[k][pos], new_lambda_ref, 1.0)
    end
    pos = get(sink_pos[k], col.vertices[end], 0)
    if pos > 0
        set_normalized_coefficient(sinks[k][pos], new_lambda_ref, 1.0)
    end

    set_objective_coefficient(rmlp, new_lambda_ref, col.cost)

    push!(lambdas_ref[k], new_lambda_ref)
    return new_lambda_ref
end

"""
updates how many iterations each lambda has been unused (value < 1e-4) and deletes from the
rmlp the ones unused for more than `max_counter` iterations. Returns how many were deleted.
"""
function clean_unused_lambdas!(
    rmlp::GenericModel{Float64}, last_used_col::Vector{Vector{Int}}, l_val::Vector{Vector{Float64}},
    lambdas_ref::Vector{Vector{VariableRef}}, lambdas_cols::Vector{Vector{PathColumn}}, max_counter::Int,
)::Int
    deleted::Int = 0
    for k in eachindex(lambdas_ref)
        unused = l_val[k] .< 1e-4
        last_used_col[k] .= ifelse.(unused, last_used_col[k] .+ 1, 0)

        max_counter <= 0 && continue

        stale = findall(>(max_counter), last_used_col[k])
        isempty(stale) && continue

        delete(rmlp, lambdas_ref[k][stale])
        deleteat!(lambdas_ref[k], stale)
        deleteat!(lambdas_cols[k], stale)
        deleteat!(last_used_col[k], stale)
        deleted += length(stale)
    end
    return deleted
end

############################################################################ compact formulation

"""
    mnfp_lp(instance::MnfpData; optimizer=HiGHS.Optimizer, verbose=false)

Solve the MNFP with the arc-flow (compact) formulation.

Returns a named tuple `(model, solution, obj, status, optimal)`: `solution[k]` maps each arc
to the flow of commodity `k` on it (same format as [`mnfp_cga`](@ref)); `obj` is `NaN` when
the model was not solved to optimality (see `status`).
"""
function mnfp_lp(instance::MnfpData; optimizer=nothing, verbose::Bool=false)

    if isnothing(optimizer)
        optimizer = HiGHS.Optimizer
    end

    lp::Model = Model(optimizer)
    set_silent(lp)

    K = instance.K
    A = instance.A
    u = instance.u
    d = instance.d
    c = instance.c

    in_arcs = Vector{Int}[Int[] for _ in 1:instance.vertex_amount]
    out_arcs = build_out_arcs(A, instance.vertex_amount)
    for (n, (_, j)) in enumerate(A)
        push!(in_arcs[j], n)
    end

    @variable(lp, x[k in K, n in eachindex(A)] >= 0.0)

    @constraint(lp, flow_con[k in K, v in 1:instance.vertex_amount],
        sum(x[k, n] for n in in_arcs[v]; init=AffExpr(0.0)) -
        sum(x[k, n] for n in out_arcs[v]; init=AffExpr(0.0)) == d[k, v]
    )

    @constraint(lp, capacity_con[n in eachindex(A)], sum(x[k, n] for k in K) <= u[n])

    @objective(lp, Min, sum(c[k, n] * x[k, n] for k in K, n in eachindex(A)))

    optimize!(lp)

    status = termination_status(lp)
    optimal = status in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL)

    solution = Dict{Tuple{Int, Int}, Float64}[Dict{Tuple{Int, Int}, Float64}() for _ in K]
    obj = NaN
    if optimal
        obj = objective_value(lp)
        x_val = value.(x)
        for k in K, (n, a) in enumerate(A)
            if x_val[k, n] > 1e-6
                solution[k][a] = x_val[k, n]
            end
        end
    end

    if verbose
        println("status: $(status), objective: $(obj)")
        for k in K
            println("commodity $(k): ", solution[k])
        end
    end

    return (model=lp, solution=solution, obj=obj, status=status, optimal=optimal)
end

############################################################################ column generation

"""
    mnfp_cga(instance::MnfpData; quiet=false, verbose=false, max_time=1200, it_print_interval=1,
             max_unused_iterations=10, multiple_columns=true, M=$(ART_PENALTY),
             optimizer=HiGHS.Optimizer)

Solve the linear relaxation of the MNFP with a column generation algorithm: path variables in
the restricted master, shortest path pricing per commodity (in parallel over threads).

# Keyword arguments
- `quiet`: print nothing; `verbose`: print the rmlp and every column (debugging).
- `max_time`: time limit in seconds; `it_print_interval`: print progress every so many iterations.
- `max_unused_iterations`: delete columns unused for more than this many consecutive iterations
  (`<= 0` keeps every column).
- `multiple_columns`: each pricing round adds, per commodity, the best path to every sink (or
  from every source, when there are more sources than sinks) with negative reduced cost, which
  takes fewer iterations; `false` adds only the best path of each commodity. Use `false` with
  optimizers that re-solve with the dual simplex, which handles many new columns poorly.
- `M`: cost of the artificial variables that make the restricted master always feasible.
- `optimizer`: an optimizer constructor, e.g. `HiGHS.Optimizer` or
  `optimizer_with_attributes(HiGHS.Optimizer, "presolve" => "off")`. With the default
  (`HiGHS.Optimizer`) the restricted master is solved with HiGHS's primal simplex
  (`"simplex_strategy" => 4`), which re-solves fastest after columns are added; other
  optimizers keep their own settings, so add that attribute when passing HiGHS with attributes.

# Returns
A named tuple with, among others:
- `solution`: `solution[k]` maps each arc to the flow of commodity `k`; `rmlp_obj`: its cost
  (plus `M` times the artificial variables, if any).
- `globally_optimal`: no column with negative reduced cost is left; `art_vars_in_sol`: artificial
  variables are used (the instance is infeasible, if `globally_optimal`); `hit_time_limit`;
  `opt_failed = art_vars_in_sol || !globally_optimal`.
- `pi_bar`, `v_bar`, `n_bar`: duals of the capacity, sink and source constraints (`v_bar[k]` and
  `n_bar[k]` follow `T[k]` and `S[k]`).
- `elapsed_time`, `heur_time`, `rmlp_time`, `subp_time`: timings in seconds.
- `rmlp`, `lambdas_ref`, `capacity_con`, `sources_con`, `sinks_con`: the JuMP model and references.
  A commodity with a single source has no source rows (its `sources_con[k]` is empty and its
  `n_bar[k]` is zero), since they are implied by its sink rows; likewise, a commodity with a single
  sink and several sources has no sink rows.
- `cols_gen`: columns generated; `available_cols`: columns still in the rmlp.
"""
function mnfp_cga(
    instance::MnfpData;
    quiet::Bool=false,
    verbose::Bool=false,
    max_time::Real=1200,
    it_print_interval::Int=1,
    max_unused_iterations::Int=10,
    multiple_columns::Bool=true,
    M::Float64=ART_PENALTY,
    optimizer=nothing)::@NamedTuple{
        rmlp::Model,
        solution::Vector{Dict{Tuple{Int,Int}, Float64}},
        rmlp_obj::Float64,

        opt_failed::Bool,
        art_vars_in_sol::Bool,
        globally_optimal::Bool,
        hit_time_limit::Bool,

        pi_bar::Vector{Float64},
        v_bar::Vector{Vector{Float64}},
        n_bar::Vector{Vector{Float64}},

        elapsed_time::Float64,
        heur_time::Float64,
        rmlp_time::Float64,
        subp_time::Float64,

        lambdas_ref::Vector{Vector{VariableRef}},
        capacity_con::CapacityConstraintRef,
        sources_con::Vector{Vector{ConstraintRef}},
        sinks_con::Vector{Vector{ConstraintRef}},

        cols_gen::Int,
        available_cols::Int
    }

    max_iter::Int = 1e9

    ################################################ read instance

    K::UnitRange{Int} = instance.K
    vertex_amount::Int = instance.vertex_amount
    A::Vector{Tuple{Int, Int}} = instance.A
    u::Matrix{Float64} = instance.u
    c::Matrix{Float64} = instance.c
    d::Matrix{Float64} = instance.d
    S::Vector{Array{Int}} = instance.S
    T::Vector{Array{Int}} = instance.T

    # adjacency of the base graph, and of the reversed graph (for backward searches from sinks)
    out_arcs::Vector{Vector{Int}} = build_out_arcs(A, vertex_amount)
    heads::Vector{Int} = Int[a[2] for a in A]
    in_arcs::Vector{Vector{Int}} = build_out_arcs(Tuple{Int, Int}[(j, i) for (i, j) in A], vertex_amount)
    tails::Vector{Int} = Int[a[1] for a in A]

    # columns of each commodity (same order as lambdas_ref)
    lambdas_cols::Vector{Vector{PathColumn}} = Vector{PathColumn}[PathColumn[] for k in K]

    heur_time::Float64 = time()

    ################################################### initial columns: shortest paths from every source to every sink

    # Float64 key: the Int product overflows on 32-bit Julia for commodities with many sources
    biased_K::Vector{Int} = sort(K, by = x -> float(length(S[x]))^4 * length(T[x]))

    # at most max_initial-1 initial columns, taken in biased_K order
    max_initial::Int = sum([length(S[k])+length(T[k]) for k in K])

    # paths are computed in parallel, then selected sequentially (deterministic for any thread amount)
    candidate_cols::Vector{Vector{PathColumn}} = Vector{PathColumn}[PathColumn[] for k in K]
    Threads.@threads for k in K
        dist = Vector{Float64}(undef, vertex_amount)
        pred = Vector{Int}(undef, vertex_amount)
        w = c[k, :]
        for x in S[k]
            length(candidate_cols[k]) >= max_initial && break
            shortest_paths!(dist, pred, out_arcs, heads, w, Int[x], Float64[0.0])
            for v in T[k]
                if isinf(dist[v])
                    !quiet && println("warning: no path between $(x) and $(v) for commodity $(k)")
                    continue
                end
                col = PathColumn(path_arcs(pred, A, v), A, c, k, x)
                !quiet && verbose && println("path between $(x) and $(v) for commodity $(k): ", col.vertices)
                push!(candidate_cols[k], col)
            end
        end
    end

    current_initial::Int = 1
    for k in biased_K
        for col in candidate_cols[k]
            current_initial >= max_initial && break
            push!(lambdas_cols[k], col)
            current_initial += 1
        end
    end

    heur_time = time() - heur_time

    ################################################### master

    default_highs::Bool = isnothing(optimizer) || optimizer === HiGHS.Optimizer
    if isnothing(optimizer)
        optimizer = HiGHS.Optimizer
    end
    # direct mode: no cached copy of the master in JuMP, so adding and deleting columns goes
    # straight to the solver (a cache is only added for solvers that cannot be modified in place)
    rmlp::Model = direct_model(MOI.instantiate(optimizer; with_bridge_type=Float64))
    set_silent(rmlp)
    if default_highs
        # new columns keep the last basis primal feasible, so the primal simplex continues from
        # it; HiGHS's default dual simplex needs many more iterations and can stop with a solve
        # error on the large artificial costs (M)
        set_attribute(rmlp, "simplex_strategy", HIGHS_PRIMAL_SIMPLEX)
    end

    capacity_con::CapacityConstraintRef = @constraint(rmlp, capacity[a in A], 0.0 <= 0.0)
    for (n,a) in enumerate(A)
        set_normalized_rhs(capacity_con[a], u[n])
    end

    artificial_vars::Vector{Vector{VariableRef}} = Vector{VariableRef}[VariableRef[] for k in K]
    sources::Vector{Vector{ConstraintRef}} = Vector{ConstraintRef}[ConstraintRef[] for k in K]
    sinks::Vector{Vector{ConstraintRef}} = Vector{ConstraintRef}[ConstraintRef[] for k in K]

    # With a single source, every path of the commodity starts there, so its source row is the
    # sum of the sink rows: leave it out (likewise the sink row of a single sink). With one source
    # and one sink, the sink row is kept. Fewer rows make each master solve cheaper.
    keep_sources::Vector{Bool} = Bool[length(S[k]) != 1 for k in K]
    keep_sinks::Vector{Bool} = Bool[length(T[k]) != 1 || !keep_sources[k] for k in K]

    # vertex -> position in sources[k] / sinks[k] (empty when those rows are left out)
    source_pos::Vector{Dict{Int, Int}} = [keep_sources[k] ? Dict(v => n for (n, v) in enumerate(S[k])) : Dict{Int, Int}() for k in K]
    sink_pos::Vector{Dict{Int, Int}} = [keep_sinks[k] ? Dict(v => n for (n, v) in enumerate(T[k])) : Dict{Int, Int}() for k in K]

    for k in K

        # source constraints and artificial vars
        if keep_sources[k]
            for v in S[k]
                new_cons::ConstraintRef = @constraint(rmlp, 0 == 0, base_name="source_k$(k)_v$(v)")
                new_var::VariableRef = @variable(rmlp, base_name="art_k$(k)_v$(v)", lower_bound=0.0)

                set_normalized_coefficient(new_cons, new_var, 1)
                set_normalized_rhs(new_cons, abs(d[k, v]))

                push!(sources[k], new_cons)
                push!(artificial_vars[k], new_var)
            end
        end

        # sink constraints and artificial vars
        if keep_sinks[k]
            for v in T[k]
                new_cons::ConstraintRef = @constraint(rmlp, 0 == 0, base_name="sink_k$(k)_v$(v)")
                new_var::VariableRef = @variable(rmlp, base_name="art_k$(k)_v$(v)", lower_bound=0.0)

                set_normalized_coefficient(new_cons, new_var, 1)
                set_normalized_rhs(new_cons, d[k, v])

                push!(sinks[k], new_cons)
                push!(artificial_vars[k], new_var)
            end
        end
    end

    @objective(rmlp, Min, sum([sum(M*artificial_vars[k]) for k in K]))

    lambdas_ref::Vector{Vector{VariableRef}} = Vector{VariableRef}[VariableRef[] for k in K]
    name_counter::Vector{Int} = zeros(Int, length(K))

    # tracker of how many iterations since a lambda was used
    last_used_col::Vector{Vector{Int}} = Vector{Int}[Int[] for k in K]

    # add initial paths
    cols_gen::Int = 0
    for k in K
        for col in lambdas_cols[k]
            !quiet && verbose && println("adding initial lambda to rmlp for commodity $(k) with cost $(col.cost) and vertices $(col.vertices)")
            add_lambda_to_rmlp(rmlp, k, col, sources, sinks, source_pos, sink_pos, lambdas_ref, capacity_con, name_counter, named=verbose)
            push!(last_used_col[k], 0)
            cols_gen += 1
        end
    end
    !quiet && println("initial paths amount: $(cols_gen)")

    !quiet && verbose && println("rmlp:\n", rmlp)

    !quiet && println("starting CGA")

    rmlp_obj::Float64 = Inf
    solution::Vector{Dict{Tuple{Int,Int}, Float64}} = Vector{Dict{Tuple{Int,Int}, Float64}}[]

    mod_const::Int = verbose ? 1 : it_print_interval

    globally_optimal::Bool = false
    hit_time_limit::Bool = false

    elapsed_time::Float64 = 0.0
    rmlp_time::Float64 = 0.0
    subp_time::Float64 = 0.0

    # columns and values of the last rmlp solve, used to build the solution
    sol_cols::Vector{Vector{PathColumn}} = Vector{PathColumn}[PathColumn[] for k in K]
    l_val::Vector{Vector{Float64}} = Vector{Float64}[Float64[] for k in K]

    pi_bar::Vector{Float64} = Float64[0.0 for _ in A]
    # duals by position in T[k] / S[k]; 0 for rows left out
    v_bar::Vector{Vector{Float64}} = Vector{Float64}[zeros(length(T[k])) for k in K]
    n_bar::Vector{Vector{Float64}} = Vector{Float64}[zeros(length(S[k])) for k in K]
    art_vals::Vector{Vector{Float64}} = Vector{Float64}[Float64[0.0 for _ in k] for k in artificial_vars]

    # columns of each commodity found by the last pricing round
    new_cols::Vector{Vector{PathColumn}} = Vector{PathColumn}[PathColumn[] for k in K]

    elapsed_time_start::Float64 = time()

    for it_num in 1:max_iter

        !quiet && verbose && println("######################################## ITERATION $(it_num)")

        # optimize master
        optimize!(rmlp)
        optimal = termination_status(rmlp) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL)
        rmlp_time += solve_time(rmlp)

        # check if it is feasible (objective and duals are only valid if optimal)
        if !(optimal)
            !quiet && println("rmlp not solved to optimality: $(termination_status(rmlp))")
            elapsed_time = time() - elapsed_time_start
            break
        end

        rmlp_obj = objective_value(rmlp)

        ############################################# extract model data
        aux::Float64 = time()

        l_val = Vector{Float64}[value.(lambdas_ref[k]) for k in K]
        sol_cols = Vector{PathColumn}[copy(lambdas_cols[k]) for k in K]
        art_vals = Vector{Float64}[value.(k) for k in artificial_vars]

        pi_bar = dual.(capacity_con).data
        v_bar = Vector{Float64}[keep_sinks[k] ? dual.(sinks[k]) : zeros(length(T[k])) for k in K]
        n_bar = Vector{Float64}[keep_sources[k] ? dual.(sources[k]) : zeros(length(S[k])) for k in K]

        # time limit is checked after extracting the data, so solution and rmlp_obj come from the same rmlp solve
        elapsed_time = time() - elapsed_time_start
        if elapsed_time > max_time
            !quiet && println("reached time limit")
            hit_time_limit = true
            break
        end

        if !quiet && verbose
            println("\n\n")
            println(rmlp)
            println(artificial_vars)
            println(art_vals)
            for k in K
                println("lambdas $(k): ", l_val[k])
                println("lvertices $(k): ", [col.vertices for col in lambdas_cols[k]])
            end
            println("pi_bar: $(pi_bar)")
            println("v_bar: $(v_bar)")
            println("n_bar: $(n_bar)")
        end

        if !quiet && mod(it_num, mod_const) == 0
            println("aux time: ", time()-aux)
            println(
                "it_num: ", it_num,
                " | elapsed_time: ", elapsed_time,
                " | rmlp_time: ", rmlp_time,
                " | subp_time: ", subp_time,
                " | rmlp_obj: ", rmlp_obj,
                " | cols_gen: ", cols_gen,
                " | available_cols: ", sum(length, lambdas_ref),
            )
        end

        ############################################# pricing (parallel, read only)
        subp_time_aux::Float64 = time()

        Threads.@threads for k in K
            # reduced arc costs; c >= 0 and pi_bar <= 0, tiny negatives are numerical noise
            w = Float64[max(c[k, n] - pi_bar[n], 0.0) for n in eachindex(A)]
            if any(n -> c[k, n] - pi_bar[n] < -1e-9, eachindex(A))
                w = Float64[c[k, n] - pi_bar[n] for n in eachindex(A)]
            end

            dist = Vector{Float64}(undef, vertex_amount)
            pred = Vector{Int}(undef, vertex_amount)
            cols = PathColumn[]

            # leaving a source costs -n_bar, reaching a sink costs -v_bar. The forward search gives
            # the best path to every sink; with more sources than sinks (and multiple columns), the
            # backward search from the sinks gives the best path from every source instead
            backward::Bool = multiple_columns && length(S[k]) > length(T[k])
            if backward
                shortest_paths!(dist, pred, in_arcs, tails, w, Vector{Int}(T[k]), -v_bar[k])
                ends, end_labels = S[k], n_bar[k]
            else
                shortest_paths!(dist, pred, out_arcs, heads, w, Vector{Int}(S[k]), -n_bar[k])
                ends, end_labels = T[k], v_bar[k]
            end

            best_red_cost::Float64 = Inf
            best_end::Int = 0
            for (pos, v) in enumerate(ends)
                red_cost = dist[v] - end_labels[pos]
                if multiple_columns && red_cost < -1e-4
                    push!(cols, priced_column(pred, A, c, k, v, backward))
                    !quiet && verbose && println("new lambda$(k): ", cols[end].vertices, " reduced cost: $(red_cost)")
                end
                if red_cost < best_red_cost
                    best_red_cost = red_cost
                    best_end = v
                end
            end
            if !multiple_columns && best_red_cost < -1e-4
                push!(cols, priced_column(pred, A, c, k, best_end, backward))
                !quiet && verbose && println("new lambda$(k): ", cols[end].vertices, " reduced cost: $(best_red_cost)")
            end
            isempty(cols) && !quiet && verbose && println("g $(k) did not generate a new column")
            new_cols[k] = cols
        end

        subp_time += time() - subp_time_aux

        # if no subproblem found a negative reduced cost column, the rmlp is optimal for the master problem
        if all(isempty, new_cols)
            !quiet && println("done")
            elapsed_time = time() - elapsed_time_start
            globally_optimal = true
            break
        end

        ############################################# update the rmlp (sequential, deterministic order)
        clean_unused_lambdas!(rmlp, last_used_col, l_val, lambdas_ref, lambdas_cols, max_unused_iterations)

        for k in K
            for col in new_cols[k]
                add_lambda_to_rmlp(rmlp, k, col, sources, sinks, source_pos, sink_pos, lambdas_ref, capacity_con, name_counter, named=verbose)
                push!(lambdas_cols[k], col)
                push!(last_used_col[k], 0)
                cols_gen += 1
            end
        end
    end

    art_sum::Float64 = sum([sum(vals) for vals in art_vals])

    # get solution in x variables
    for k in K
        x_sol::Dict{Tuple{Int,Int}, Float64} = Dict{Tuple{Int,Int}, Float64}()

        for (val, col) in zip(l_val[k], sol_cols[k])
            if val > .00001
                for a in col.used_arcs
                    x_sol[a] = get(x_sol, a, 0.0) + val
                end
            end
        end

        !quiet && verbose && println("\ncommodity $(k):")
        !quiet && verbose && println("lambda_sol:", l_val[k])
        !quiet && verbose && println("x_sol: ", x_sol, "\n")
        push!(solution, x_sol)
    end

    !quiet && println("artificial vars sum: ", art_sum)

    art_vars_in_sol = art_sum > 1e-12
    opt_failed = art_vars_in_sol || !(globally_optimal)

    return (
        rmlp=rmlp,
        solution=solution,
        rmlp_obj=rmlp_obj,

        opt_failed=opt_failed,
        art_vars_in_sol=art_vars_in_sol,
        globally_optimal=globally_optimal,
        hit_time_limit=hit_time_limit,

        pi_bar=pi_bar,
        v_bar=v_bar,
        n_bar=n_bar,

        elapsed_time=elapsed_time,
        heur_time=heur_time,
        rmlp_time=rmlp_time,
        subp_time=subp_time,

        lambdas_ref=lambdas_ref,
        capacity_con=capacity_con,
        sources_con=sources,
        sinks_con=sinks,

        cols_gen=cols_gen,
        available_cols=sum(length, lambdas_ref)
    )
end

"""
    get_solution_cost(instance::MnfpData, solution) -> Float64

Total cost of a flow `solution` (one `Dict(arc => flow)` per commodity).
"""
function get_solution_cost(instance::MnfpData, solution::Vector{Dict{Tuple{Int,Int}, Float64}})::Float64
    total_cost::Float64 = 0.0
    for k in instance.K
        for (a, val) in solution[k]
            total_cost += instance.arc_to_cost[k][a] * val
        end
    end
    return total_cost
end
