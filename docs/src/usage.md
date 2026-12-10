# Usage

## Solving an instance

```julia
using MultiFlowSolver

vertex_amount = 4
A = [(1,2), (1,3), (2,3), (2,4), (3,4)]
u = Float64[10 5 15 6 7]                 # 1 x |A| capacities
c = Float64[3 2 2 4 1; 4 2 1 2 5]        # K x |A| costs
d = Float64[-6 -2 0 8; -7 0 3 4]         # K x V demands (negative: supply)

instance = MnfpData(vertex_amount, A, u, c, d)

out = mnfp_cga(instance, quiet=true)
out.rmlp_obj          # 67.0
out.solution[1]       # Dict(arc => flow) of commodity 1

lp = mnfp_lp(instance) # arc-flow formulation, for comparison
lp.obj                 # 67.0
```

Any JuMP optimizer can be used through the `optimizer` keyword, e.g.
`optimizer=optimizer_with_attributes(HiGHS.Optimizer, "simplex_strategy" => 4, "presolve" => "off")`.
The default HiGHS optimizer solves the master problem with the primal simplex method
(`"simplex_strategy" => 4`), which re-solves fastest after columns are added; optimizers passed
with attributes keep their own settings. `multiple_columns=false` adds only the best path of each
commodity per pricing round, instead of one path per sink (or source) with negative reduced cost.

## Random instances

```julia
instance = generate_planar_grid_mnfp(vertex_amount=30, K=20, seed=1, quiet=true)
harden_instance(instance, "inst", "img", max_iter=50, max_time=5, quiet=true)
```

## Input and output

```julia
save_mnfp(instance, "instance.jls")
write_mnfp_txt("instance.txt", instance)
load_mnfp("instance.txt")
print_mnfp_graph(instance, solution=out.solution, file_path="all_sum.png")
```
