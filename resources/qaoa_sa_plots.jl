using QuantumHamlets
using Graphs
using CairoMakie
using GraphIO.GraphML
using EzXML

# From the parent JuliaProjects environment:
#     include("QuantumHamlets.jl/resources/qaoa_sa_plots.jl")
# Including this file runs the comparison and displays f_qaoa_sa. Individual
# solver calls and explicit SA exclusions are retained in qaoa_sa_data. All
# graphs receive the three baselines; SA is restricted by max_sa_vertices.
# When only a subset receives SA, f_qaoa_sa_zoom displays that subset as well.
#
# Configure an include before running it, for example:
#     QAOA_SA_OPTIONS = (files=["qaoa_30.graphml"], sa_restarts=10)
#     include("QuantumHamlets.jl/resources/qaoa_sa_plots.jl")
# To load only the functions, set QAOA_SA_AUTORUN = false before include.

_qaoa_sa_methods() = ("METIS", "BURY", "BURY-SEEDED", "BURY-SA", "METIS-SA", "SA")

"""
    qaoa_sa_inputs(directory=joinpath(@__DIR__, "QAOAgraphs"); files=nothing)

Load GraphML files and sort them by actual vertex count, then filename. The
optional `files` list contains basenames within `directory`. Each result stores
`graph` (the filename), `circuit_size` (from qaoa_N.graphml), `path`, `n`, `m`,
and `g`. GraphIO assigns Julia vertex
indices in GraphML node-document order; original node IDs are not numeric indices.
"""
function qaoa_sa_inputs(directory=joinpath(@__DIR__, "QAOAgraphs"); files=nothing)
    isdir(directory) || throw(ArgumentError("graph directory does not exist: $directory"))
    names = files === nothing ? filter(f -> endswith(lowercase(f), ".graphml"), readdir(directory)) : collect(files)
    !isempty(names) && all(f -> f isa AbstractString && basename(f) == f && endswith(lowercase(f), ".graphml"), names) ||
        throw(ArgumentError("files must contain GraphML basenames from the chosen directory"))
    allunique(names) || throw(ArgumentError("files must not contain duplicate graph names"))
    inputs = NamedTuple[]
    for filename in names
        path = abspath(joinpath(directory, filename))
        isfile(path) || throw(ArgumentError("graph file does not exist: $path"))
        g = loadgraph(path, GraphMLFormat())
        g isa Graphs.Graph && nv(g) >= 2 ||
            throw(ArgumentError("$filename must contain an undirected Graph with at least two vertices"))
        any(v -> has_edge(g, v, v), vertices(g)) &&
            throw(ArgumentError("$filename contains a self loop, which the annealer does not support"))
        circuit_match = match(r"^qaoa_(\d+)\.graphml$", filename)
        circuit_size = circuit_match === nothing ? missing : parse(Int, only(circuit_match.captures))
        push!(inputs, (graph=String(filename), circuit_size=circuit_size, path=path, n=nv(g), m=ne(g), g=g))
    end
    sort!(inputs; by=input -> (input.n, input.graph))
    return inputs
end

function _qaoa_sa_solve(g, method, seed, temperatures)
    method == "METIS" && return metis_partition(g, 2; seed, balance=true)
    method == "BURY" && return bipartition_graph(g; objective=pairwise_cut_rank)
    # One sqrt-sampled BURY batch, without annealing. Inner selection retains
    # the existing matching-cost rule; final evaluation uses GF(2) cut rank.
    method == "BURY-SEEDED" && return bury_seeded_sa(g; seed, temperatures=Float64[])
    method == "BURY-SA" && return bury_sa(g; seed, temperatures, keep_best=true)
    method == "METIS-SA" && return metis_sa(g; seed, temperatures, balance=true, keep_best=true)
    method == "SA" && return min_cutrank(g; seed, temperatures, keep_best=true)
    throw(ArgumentError("unknown method: $method"))
end

function _qaoa_sa_timed(g, method, seed, temperatures)
    measured = @timed _qaoa_sa_solve(g, method, seed, temperatures)
    return measured.value, measured.time
end

"""
    plot_qaoa_sa_results(data; name="QAOA Graphs", x_axis=:vertices, output=nothing)

Plot comparison rows without running solvers. The upper panel shows each
method's best observed GF(2) cut rank; the lower panel sums all solver times
used for that point. Each filename remains a distinct input, even when several
graphs have the same vertex count. Equal coordinates are not offset. Excluded
SA runs are plotted as gaps, not zero scores or interpolated results. Set
`x_axis=:circuit_size` to use the filename's pre-compilation circuit size.
"""
function plot_qaoa_sa_results(data; name="QAOA Graphs", x_axis=:vertices, output=nothing)
    isempty(data) && throw(ArgumentError("cannot plot an empty comparison"))
    x_axis in (:vertices, :circuit_size) || throw(ArgumentError("x_axis must be :vertices or :circuit_size"))
    methods = _qaoa_sa_methods()
    graph_names = unique(row.graph for row in data)
    coordinate(graph) = first(x_axis == :vertices ? row.n : row.circuit_size for row in data if row.graph == graph)
    all(graph -> !ismissing(coordinate(graph)), graph_names) ||
        throw(ArgumentError("circuit_size axis requires qaoa_N.graphml filenames"))
    sort!(graph_names; by=graph -> (coordinate(graph), graph))
    counts = [first(row.n for row in data if row.graph == graph) for graph in graph_names]
    coordinates = [coordinate(graph) for graph in graph_names]
    for (graph, n) in zip(graph_names, counts)
        all(row -> row.graph != graph || row.n == n, data) ||
            throw(ArgumentError("inconsistent vertex counts for $graph"))
    end
    colors = Makie.wong_colors()
    markers = (:xcross, :circle, :diamond, :utriangle, :rect, :star5)
    styles = (:solid, :dash, :dot, :dashdot, :dashdotdot, :solid)
    pt = 4 / 3
    f = Figure(size=(1100, 850), fontsize=15pt)
    ax = Axis(f[1, 1], ylabel="Cut-rank") #title="METIS, BURY and simulated annealing on $name — k = 2" 
    xlabel = x_axis == :vertices ? "Vertices in Graph" : "Pre-compilation QAOA Circuit Size"
    tx = Axis(f[2, 1], xlabel=xlabel, ylabel="Total solver time (seconds)",
              yscale=log10)
    plots = Any[]
    for (i, method) in enumerate(methods)
        samples = [[row for row in data if row.graph == graph && row.method == method && row.status == "completed"] for graph in graph_names]
        method in ("METIS", "BURY", "BURY-SEEDED") && !all(!isempty, samples) &&
            throw(ArgumentError("missing $method results for a graph"))
        ranks = [isempty(rows) ? NaN : minimum(row.rank for row in rows) for rows in samples]
        seconds = [isempty(rows) ? NaN : sum(row.seconds for row in rows) for rows in samples]
        all(t -> isnan(t) || (isfinite(t) && t > 0), seconds) ||
            throw(ArgumentError("runtime plot requires positive finite measured times"))
        curve = scatterlines!(ax, coordinates, ranks; color=colors[i], marker=markers[i],
                              linestyle=styles[i], markersize=12, linewidth=2)
        push!(plots, curve)
        scatterlines!(tx, coordinates, seconds; color=colors[i], marker=markers[i],
                      linestyle=styles[i], markersize=10, linewidth=2)
    end
    linkxaxes!(ax, tx)
    hidexdecorations!(ax; grid=false)
    ylims!(ax, 0, nothing)
    f[1:2, 2] = Legend(f, plots, collect(methods), "Method"; framevisible=false)
    sa_counts = [count(row -> row.graph == graph && row.method == "SA" && row.status == "completed", data) for graph in graph_names]
    completed_sa_counts = unique(filter(>(0), sa_counts))
    repeat_text = isempty(completed_sa_counts) ? "no SA calls completed" :
        length(completed_sa_counts) == 1 ? "$(only(completed_sa_counts)) starts per SA method" : "SA trial counts retained in the data"
    metis_counts = unique(count(row -> row.graph == graph && row.method == "METIS" && row.status == "completed", data) for graph in graph_names)
    metis_text = length(metis_counts) == 1 ? "METIS: $(only(metis_counts)) trials per graph" : "METIS counts retained in the data"
    coverage_text = "SA on $(count(>(0), sa_counts))/$(length(graph_names)) graphs; $repeat_text. $metis_text."
    # Label(f[3, 1:2],
    #     "$coverage_text\n" *
    #     "BURY-SEEDED: one batch of ceil(√n) sampled seeds per target; one ordinary BURY call.\n" *
    #     "Best rank and summed solver time; gaps mean SA was not run. Floor/ceiling sizes; METIS is balanced.";
    #     fontsize=13, tellwidth=false)
    rowsize!(f.layout, 1, Relative(0.53))
    output === nothing || save(output, f; px_per_unit=2)
    return f
end

"""
    qaoa_sa_comparison(directory=joinpath(@__DIR__, "QAOAgraphs");
        name="QAOA Graphs", files=nothing, k=2, sa_restarts=10,
        max_sa_vertices=1000, sa_files=nothing, x_axis=:vertices,
        temperatures=range(1.0, 0.1; length=10), seed=0,
        output=nothing, verbose=true, on_result=identity)

Compare METIS, BURY, BURY-SEEDED, BURY-SA, METIS-SA, and random-start SA on
GraphML inputs, sorted by actual vertex count then filename. Return `(figure,
data)` and optionally save the figure. Use `files=["qaoa_30.graphml", ...]` for
a subset; the default loads every GraphML file from the full QAOA directory.
All inputs receive METIS, BURY, and BURY-SEEDED. SA is run only when
`n <= max_sa_vertices` and, if provided, the graph occurs in `sa_files`.
The default 1,000-vertex limit selects qaoa_30, qaoa_35, and qaoa_40 from the
current collection. This cutoff does not depend on observed cut ranks.

All SA variants use the same restart count and complete temperature schedule,
with `keep_best=true`, so their returned score cannot exceed their initializer.
METIS uses the same seeds as METIS-SA, with exact floor/ceiling capacity repair.
BURY runs once. BURY-SEEDED runs one batch of `ceil(sqrt(n))` sampled seeds, with
replacement, for each target; its inner selection uses matching cost. For odd
`n`, the existing BURY wrappers test both floor/ceiling targets. The returned
partition is scored by GF(2) cut rank in every case.

The restart count is explicit and configurable; equal restarts do not mean
equal compute budgets. The plot reports the best rank and total measured cost
of all calls. There is no timeout or early stopping. The largest QAOA inputs
are much larger than the grid comparison; complete schedules can take a long
time and require dense annealing workspaces. Set `max_sa_vertices=nothing` to
explicitly opt into unrestricted SA. The largest current graph has 35,510
vertices, so this requires substantially more memory and time than the default.

Rows contain `graph` (filename), `circuit_size`, `n`, `m`, `method`, `trial`,
`seed`, `status`, `rank`,
`seconds`, `size1`, `size2`, `sizes`, and `labels`. The binary membership string
is '1' exactly for Julia label 1; character `v` corresponds to Julia vertex `v`
in GraphML node-document order. `seed=-1` identifies deterministic BURY.
Timing includes the initializer and solver, but excludes loading, warmup,
independent rank scoring, callbacks, and plotting. `on_result(row)` permits
incremental export after each validated solver result or explicit exclusion.
Completed calls have status `"completed"`. Each excluded SA method receives
one status row (`"not_run_size"` or `"not_run_selection"`), with trial 0,
seed -1, missing rank/time/size fields, and empty labels. Exclusions are never
represented as zero ranks or timed-out completed calls.

The current SA methods only support two nonempty parts and preserve both
capacities by swapping vertices across the cut. They do not work with `k>2`
as is; hence this comparison rejects `k != 2`. Run from Julia's main task,
as required by the PythonCall annealing bridge.
"""
function qaoa_sa_comparison(directory=joinpath(@__DIR__, "QAOAgraphs");
        name="QAOA Graphs", files=nothing, k=2, sa_restarts=10,
        max_sa_vertices=1000, sa_files=nothing, x_axis=:vertices,
        temperatures=range(1.0, 0.1; length=10), seed=0,
        output=nothing, verbose=true, on_result=identity)
    k isa Integer && !(k isa Bool) && k == 2 ||
        throw(ArgumentError("this comparison requires k=2; current SA does not support k>2"))
    sa_restarts isa Integer && !(sa_restarts isa Bool) && sa_restarts > 0 ||
        throw(ArgumentError("sa_restarts must be a positive integer"))
    seed isa Integer && !(seed isa Bool) && 0 <= seed <= typemax(Int32) - (sa_restarts - 1) ||
        throw(ArgumentError("all seeds must be nonnegative and fit in Int32"))
    max_sa_vertices === nothing || (max_sa_vertices isa Integer && !(max_sa_vertices isa Bool) && max_sa_vertices >= 2) ||
        throw(ArgumentError("max_sa_vertices must be an integer at least 2, or nothing"))
    x_axis in (:vertices, :circuit_size) || throw(ArgumentError("x_axis must be :vertices or :circuit_size"))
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
    inputs = qaoa_sa_inputs(directory; files)
    x_axis == :circuit_size && any(input -> ismissing(input.circuit_size), inputs) &&
        throw(ArgumentError("circuit_size axis requires qaoa_N.graphml filenames"))
    if sa_files !== nothing
        sa_files = collect(sa_files)
        all(f -> f isa AbstractString, sa_files) && allunique(sa_files) ||
            throw(ArgumentError("sa_files must be unique graph filenames"))
        all(f -> any(input -> input.graph == f, inputs), sa_files) ||
            throw(ArgumentError("sa_files contains a graph outside the selected inputs"))
    end
    # Warm the same dispatch paths on a small graph, outside measured calls.
    warm = Graphs.grid([4, 4])
    for method in _qaoa_sa_methods()
        _qaoa_sa_timed(warm, method, Int(seed), temps)
    end
    data = NamedTuple[]
    for (graph_index, input) in enumerate(inputs)
        g, n, m = input.g, input.n, input.m
        size_eligible = max_sa_vertices === nothing || n <= max_sa_vertices
        selection_eligible = sa_files === nothing || input.graph in sa_files
        sa_eligible = size_eligible && selection_eligible
        original = copy(g)
        function run_one(method, trial, run_seed)
            p, seconds = _qaoa_sa_timed(g, method, run_seed, temps)
            sizes = partition_sizes(p)
            sort(sizes) == [fld(n, 2), cld(n, 2)] || error("$method returned unequal target capacities")
            rank = pairwise_cut_rank(g, p)
            0 <= rank <= fld(n, 2) || error("$method returned an invalid cut rank")
            row = (graph=input.graph, circuit_size=input.circuit_size, n=n, m=m, method=method, trial=trial,
                   seed=method == "BURY" ? -1 : run_seed, status="completed", rank=rank, seconds=seconds,
                   size1=sizes[1], size2=sizes[2], sizes=(sizes[1], sizes[2]),
                   labels=join(label == 1 ? '1' : '0' for label in membership(p)))
            push!(data, row)
            on_result(row)
            return row
        end
        bury = run_one("BURY", 1, Int(seed))
        run_one("BURY-SEEDED", 1, Int(seed))
        if !sa_eligible
            status = size_eligible ? "not_run_selection" : "not_run_size"
            for method in ("BURY-SA", "METIS-SA", "SA")
                row = (graph=input.graph, circuit_size=input.circuit_size, n=n, m=m,
                       method=method, trial=0, seed=-1, status=status,
                       rank=missing, seconds=missing, size1=missing, size2=missing,
                       sizes=missing, labels="")
                push!(data, row)
                on_result(row)
            end
        end
        for trial in 1:sa_restarts
            run_seed = Int(seed + trial - 1)
            metis = run_one("METIS", trial, run_seed)
            sa_methods = ("BURY-SA", "METIS-SA", "SA")
            offset = mod(graph_index + trial - 2, 3)
            for j in 1:(sa_eligible ? 3 : 0)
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
            sa_text = sa_eligible ? "$sa_restarts starts per SA method" : "SA excluded by configured eligibility"
            println("Completed $(input.graph) ($n vertices, $m edges), $sa_text")
            flush(stdout)
        end
    end
    f = plot_qaoa_sa_results(data; name, x_axis, output)
    return f, data
end

if !isdefined(@__MODULE__, :QAOA_SA_AUTORUN) || QAOA_SA_AUTORUN
    qaoa_sa_options = isdefined(@__MODULE__, :QAOA_SA_OPTIONS) ? QAOA_SA_OPTIONS : (;)
    qaoa_sa_options isa NamedTuple || throw(ArgumentError("QAOA_SA_OPTIONS must be a NamedTuple"))
    f_qaoa_sa, qaoa_sa_data = qaoa_sa_comparison(; qaoa_sa_options...)
    display(f_qaoa_sa)
    f_qaoa_sa_zoom = nothing
    qaoa_sa_completed_graphs = Set(row.graph for row in qaoa_sa_data if row.method == "SA" && row.status == "completed")
    if 0 < length(qaoa_sa_completed_graphs) < length(unique(row.graph for row in qaoa_sa_data))
        qaoa_sa_zoom_data = filter(row -> row.graph in qaoa_sa_completed_graphs, qaoa_sa_data)
        f_qaoa_sa_zoom = plot_qaoa_sa_results(qaoa_sa_zoom_data;
            name="QAOA (SA subset)", x_axis=get(qaoa_sa_options, :x_axis, :vertices))
        display(f_qaoa_sa_zoom)
    end
end
