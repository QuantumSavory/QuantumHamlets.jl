using QuantumHamlets
using Graphs
using CairoMakie

# From the parent JuliaProjects environment (which currently has Metis 1.7):
#     include("QuantumHamlets.jl/resources/grid_sa_plots.jl")
# Including this file runs the comparison and displays f_grid_sa. All runs are
# retained in grid_sa_data. The default can take several minutes: SA is much
# slower than the graph partitioning initializers.
#
# Configure an include before running it, for example:
#     GRID_SA_OPTIONS = (sides=4:2:12, sa_restarts=10)
#     include("QuantumHamlets.jl/resources/grid_sa_plots.jl")
# To load only the functions, set GRID_SA_AUTORUN = false before include.

_grid_sa_methods() = ("METIS", "BURY", "BURY-SEEDED", "BURY-SA", "METIS-SA", "SA")

"""Build the square grid with `num_vertices` vertices."""
function grid_sa_graph(num_vertices::Integer)
    num_vertices >= 4 || throw(ArgumentError("a grid needs at least four vertices"))
    side = isqrt(num_vertices)
    side * side == num_vertices || throw(ArgumentError("vertex count must be a square"))
    return Graphs.grid([side, side])
end

function _grid_sa_solve(g, method, seed, temperatures)
    method == "METIS" && return metis_partition(g, 2; seed, balance=true)
    method == "BURY" && return bipartition_graph(g; objective=pairwise_cut_rank)
    # ONE sqrt-sampled batch, without annealing. This is not bury_k_seeded:
    # the existing sampled initializer chooses its inner seed by matching cost.
    method == "BURY-SEEDED" && return bury_seeded_sa(g; seed, temperatures=Float64[])
    method == "BURY-SA" && return bury_sa(g; seed, temperatures, keep_best=true)
    method == "METIS-SA" && return metis_sa(g; seed, temperatures, balance=true, keep_best=true)
    method == "SA" && return min_cutrank(g; seed, temperatures, keep_best=true)
    throw(ArgumentError("unknown method: $method"))
end

function _grid_sa_timed(g, method, seed, temperatures)
    measured = @timed _grid_sa_solve(g, method, seed, temperatures)
    return measured.value, measured.time
end

"""
    plot_grid_sa_results(data; name="Grid Graphs", output=nothing)

Plot saved `grid_sa_comparison` rows without running a solver. The upper panel
shows the lowest observed GF(2) cut rank for each graph and method; the lower
panel shows the SUM of all measured solver calls used for that point. Thus a
best-of-ten SA result includes the time of all ten restarts. Coincident quality
curves indicate equal best ranks; neither coordinates nor scores are offset.
"""
function plot_grid_sa_results(data; name="Grid Graphs", output=nothing)
    isempty(data) && throw(ArgumentError("cannot plot an empty comparison"))
    methods = _grid_sa_methods()
    counts = sort(unique(row.n for row in data))
    colors = Makie.wong_colors()
    markers = (:xcross, :circle, :diamond, :utriangle, :rect, :star5)
    styles = (:solid, :dash, :dot, :dashdot, :dashdotdot, :solid)
    pt = 4 / 3
    f = Figure(size=(1100, 850), fontsize=15pt)
    ax = Axis(f[1, 1], ylabel="Cut-rank") #title would go here
    tx = Axis(f[2, 1], xlabel="Vertices in Graph", ylabel="Total solver time (seconds)",
              yscale=log10)
    plots = Any[]
    for (i, method) in enumerate(methods)
        samples = [[row for row in data if row.n == n && row.method == method] for n in counts]
        all(!isempty, samples) || throw(ArgumentError("missing $method results for a graph size"))
        ranks = [minimum(row.rank for row in rows) for rows in samples]
        seconds = [sum(row.seconds for row in rows) for rows in samples]
        all(t -> isfinite(t) && t > 0, seconds) ||
            throw(ArgumentError("runtime plot requires positive finite measured times"))
        curve = scatterlines!(ax, counts, ranks; color=colors[i], marker=markers[i],
                              linestyle=styles[i], markersize=15, linewidth=2)
        push!(plots, curve)
        scatterlines!(tx, counts, seconds; color=colors[i], marker=markers[i],
                      linestyle=styles[i], markersize=12, linewidth=2)
    end
    linkxaxes!(ax, tx)
    hidexdecorations!(ax; grid=false)
    ylims!(ax, 0, nothing)
    f[1:2, 2] = Legend(f, plots, collect(methods), "Method"; framevisible=false)
    sa_counts = unique(count(row -> row.n == n && row.method == "SA", data) for n in counts)
    repeat_text = length(sa_counts) == 1 ? "$(only(sa_counts)) trials for METIS and each SA method" : "trial counts retained in the returned data"
    # Label(f[3, 1:2],
    #     "Best rank across $repeat_text; one ordinary BURY call.\n" *
    #     "BURY-SEEDED: one batch of ceil(√n) sampled seeds per target. Coincident curves have equal best rank.\n" *
    #     "Exact half sizes for even grids; floor/ceiling sizes for odd grids. METIS is explicitly balanced.";
    #     fontsize=13, tellwidth=false)
    rowsize!(f.layout, 1, Relative(0.53))
    output === nothing || save(output, f; px_per_unit=2)
    return f
end

"""
    grid_sa_comparison(graph_generator=grid_sa_graph;
        name="Grid Graphs", sides=4:2:24, k=2, sa_restarts=10,
        temperatures=range(1.0, 0.1; length=10), seed=0,
        output=nothing, verbose=true, on_result=identity)

Compare METIS, BURY, BURY-SEEDED, BURY-SA, METIS-SA, and random-start SA on
increasing grids. Return `(figure, data)` and optionally save the figure.
`graph_generator(side^2)` supplies each graph, as in `grid_plots.jl`.

All three SA variants use the same restart count, temperature schedule, and
best-observed-state policy. METIS uses the same seeds as METIS-SA and is repaired
to exact half sizes (floor/ceiling when odd). BURY runs once. BURY-SEEDED runs
ONE batch of `ceil(sqrt(n))` sampled seeds, with replacement, for each target;
its inner selection uses matching cost. With odd `n` the existing initializer
tries both floor/ceiling targets, so there are two such seed batches.

The defaults use ten restarts after a runtime pilot: one 24×24 random-start SA
run took about 6.3 s versus 0.0043 s for a complete sqrt-seeded BURY batch.
Ten starts give SA repeated opportunities while keeping a REPL sweep practical;
set `sa_restarts=100` for a stronger, roughly ten-times-longer restart experiment.
This compares declared algorithms and their total costs, not equal time budgets.
Each call completes its schedule; there is no timeout or automatic early stop.

The data contain one named tuple per solver call, with `side`, `n`, `method`,
`trial`, `seed`, `rank`, `seconds`, `size1`, `size2`, `sizes`, and `labels`.
The binary `labels` string is '1' exactly for Julia membership label 1; character
`v` corresponds to vertex `v`. `seed=-1` identifies deterministic BURY.
`seconds` includes construction of the initializer and the solver, but excludes
imports, warmup, graph creation, independent scoring, callbacks, and plotting.
`on_result(row)` runs after each validated result, allowing incremental export.

The current SA implementation only supports TWO nonempty parts: its moves swap
one vertex between two sides. These SA wrappers do not work with `k>2` as is;
a multipartition objective and move implementation would be needed. Hence this
comparison rejects `k != 2`, even though METIS and BURY separately support it.
Run from Julia's main task, as required by PythonCall's annealing bridge.
"""
function grid_sa_comparison(graph_generator=grid_sa_graph;
        name="Grid Graphs", sides=4:2:24, k=2, sa_restarts=10,
        temperatures=range(1.0, 0.1; length=10), seed=0,
        output=nothing, verbose=true, on_result=identity)
    k isa Integer && !(k isa Bool) && k == 2 ||
        throw(ArgumentError("this comparison requires k=2; current SA does not support k>2"))
    side_values = collect(sides)
    !isempty(side_values) && all(s -> s isa Integer && !(s isa Bool) && s >= 2, side_values) ||
        throw(ArgumentError("sides must contain integers at least 2"))
    issorted(side_values) && allunique(side_values) ||
        throw(ArgumentError("sides must be unique and increasing"))
    sa_restarts isa Integer && !(sa_restarts isa Bool) && sa_restarts > 0 ||
        throw(ArgumentError("sa_restarts must be a positive integer"))
    seed isa Integer && !(seed isa Bool) && 0 <= seed <= typemax(Int32) - (sa_restarts - 1) ||
        throw(ArgumentError("all seeds must be nonnegative and fit in Int32"))
    temps = collect(temperatures)
    !isempty(temps) && all(t -> t isa Real && isfinite(t) && t > 0, temps) ||
        throw(ArgumentError("temperatures must contain positive finite temperatures"))
    temps = Float64.(temps)
    all(t -> isfinite(t) && t > 0, temps) ||
        throw(ArgumentError("temperatures must be representable as positive finite Float64 values"))
    isdefined(QuantumHamlets.Metis, :Options) || throw(ArgumentError(
        "The current METIS wrapper needs Metis 1.7 or later. Use the parent research " *
        "environment (julia --project=.. from the package directory), or resolve " *
        "the package environment against its declared Metis compatibility."))

    # Warm the same dispatch paths before measuring. Warmup is excluded from data.
    warm = grid_sa_graph(16)
    for method in _grid_sa_methods()
        _grid_sa_timed(warm, method, Int(seed), temps)
    end
    data = NamedTuple[]
    for (grid_index, side) in enumerate(side_values)
        g = graph_generator(side * side)
        g isa Graphs.Graph && nv(g) == side * side ||
            throw(ArgumentError("graph_generator must return an undirected Graph with side² vertices"))
        original = copy(g)
        n = nv(g)
        function run_one(method, trial, run_seed)
            p, seconds = _grid_sa_timed(g, method, run_seed, temps)
            sizes = partition_sizes(p)
            sort(sizes) == [fld(n, 2), cld(n, 2)] || error("$method returned unequal target capacities")
            rank = pairwise_cut_rank(g, p)
            0 <= rank <= fld(n, 2) || error("$method returned an invalid cut rank")
            row = (side=Int(side), n=n, method=method, trial=trial,
                   seed=method == "BURY" ? -1 : run_seed, rank=rank, seconds=seconds,
                   size1=sizes[1], size2=sizes[2], sizes=(sizes[1], sizes[2]),
                   labels=join(label == 1 ? '1' : '0' for label in membership(p)))
            push!(data, row)
            on_result(row)
            return row
        end
        bury = run_one("BURY", 1, Int(seed))
        run_one("BURY-SEEDED", 1, Int(seed))
        for trial in 1:sa_restarts
            run_seed = Int(seed + trial - 1)
            metis = run_one("METIS", trial, run_seed)
            # Rotate the three SA methods to reduce systematic ordering effects.
            sa_methods = ("BURY-SA", "METIS-SA", "SA")
            offset = mod(grid_index + trial - 2, 3)
            for j in 1:3
                method = sa_methods[mod1(j + offset, 3)]
                result = run_one(method, trial, run_seed)
                if method == "BURY-SA"
                    result.rank <= bury.rank || error("BURY-SA regressed from its initializer")
                elseif method == "METIS-SA"
                    result.rank <= metis.rank || error("METIS-SA regressed from its paired initializer")
                end
            end
        end
        g == original || error("a partitioner modified the input graph")
        if verbose
            println("Completed $(side)×$(side) grid ($n vertices), $sa_restarts starts per SA method")
            flush(stdout)
        end
    end
    f = plot_grid_sa_results(data; name, output)
    return f, data
end

if !isdefined(@__MODULE__, :GRID_SA_AUTORUN) || GRID_SA_AUTORUN
    grid_sa_options = isdefined(@__MODULE__, :GRID_SA_OPTIONS) ? GRID_SA_OPTIONS : (;)
    grid_sa_options isa NamedTuple || throw(ArgumentError("GRID_SA_OPTIONS must be a NamedTuple"))
    f_grid_sa, grid_sa_data = grid_sa_comparison(; grid_sa_options...)
    display(f_grid_sa)
end
