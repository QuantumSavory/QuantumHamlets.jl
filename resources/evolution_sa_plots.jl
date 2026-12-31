using QuantumHamlets
using Graphs
using CairoMakie
using GraphIO.GraphML
using EzXML

# From the parent JuliaProjects environment:
#     include("QuantumHamlets.jl/resources/evolution_sa_plots.jl")
# Including this file runs all five evolution graphs and displays
# f_evolution_sa. Individual solver calls are retained in evolution_sa_data.
# Each SA method uses ten complete schedules on k1–k3 and one on k4–k5.
# METIS uses ten trials on every graph. No started schedule is truncated.
#
# Configure an include before running it, for example:
#     EVOLUTION_SA_OPTIONS = (files=["k1.graphml", "k2.graphml"], sa_restarts=10)
#     include("QuantumHamlets.jl/resources/evolution_sa_plots.jl")
# To load only functions, set EVOLUTION_SA_AUTORUN = false before include.
# This file has distinct names and can share a REPL with the other comparisons.
# Filenames k1 through k5 identify evolution stages, not partition counts.
# The comparison always uses two parts (k=2).

_evolution_sa_methods() = ("METIS", "BURY", "BURY-SEEDED", "BURY-SA", "METIS-SA", "SA", "BURY-SEEDED-SA")

function _evolution_sa_family(filename)
    stem = splitext(basename(filename))[1]
    return replace(stem, r"_?\d+" => "")
end

function _evolution_sa_order(filename)
    stem = splitext(basename(filename))[1]
    tokens = Tuple(occursin(r"^\d+$", token.match) ?
                   (1, "", parse(BigInt, token.match)) :
                   (0, lowercase(token.match), big(0))
                   for token in eachmatch(r"\d+|\D+", stem))
    return (lowercase(_evolution_sa_family(filename)), tokens, stem)
end

"""
    evolution_sa_inputs(directory=joinpath(@__DIR__, "graphml_evolution"); files=nothing)

Load GraphML inputs and sort every numeric component numerically, keeping
`k1`, `k2`, `k3`, `k4`, `k5` in stage order. These filenames do not specify
the number of partition parts. `files` optionally selects
GraphML basenames within `directory`. Each result contains `graph` (filename),
`family`, `path`, `n`, `m`, and `g`. GraphIO assigns Julia vertex indices in
GraphML node-document order, not numerical node-ID order.
"""
function evolution_sa_inputs(directory=joinpath(@__DIR__, "graphml_evolution"); files=nothing)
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
        push!(inputs, (graph=String(filename), family=_evolution_sa_family(filename), path=path, n=nv(g), m=ne(g), g=g))
    end
    sort!(inputs; by=input -> _evolution_sa_order(input.graph))
    return inputs
end

function _evolution_sa_solve(g, method, seed, temperatures)
    method == "METIS" && return metis_partition(g, 2; seed, balance=true)
    method == "BURY" && return bipartition_graph(g; objective=pairwise_cut_rank)
    # One sqrt-sampled BURY batch, without annealing. Inner selection retains
    # the existing matching-cost rule; final evaluation uses GF(2) cut rank.
    method == "BURY-SEEDED" && return bury_seeded_sa(g; seed, temperatures=Float64[])
    method == "BURY-SA" && return bury_sa(g; seed, temperatures, keep_best=true)
    method == "METIS-SA" && return metis_sa(g; seed, temperatures, balance=true, keep_best=true)
    method == "SA" && return min_cutrank(g; seed, temperatures, keep_best=true)
    method == "BURY-SEEDED-SA" && return bury_seeded_sa(g; seed, temperatures, keep_best=true)
    throw(ArgumentError("unknown method: $method"))
end

function _evolution_sa_timed(g, method, seed, temperatures)
    measured = @timed _evolution_sa_solve(g, method, seed, temperatures)
    return measured.value, measured.time
end

"""
    plot_evolution_sa_results(data; name="Evolution Graphs", output=nothing)

Draw grouped categorical bars without running solvers. The upper panel shows
each method's best observed GF(2) cut rank; the lower panel sums the measured
time of every call used for that result. Graph names omit the .graphml suffix
and use the same family/numeric order as `evolution_sa_inputs`.

Runtime is logarithmic with a common positive bar baseline below all measured
times. Zero cut rank is marked with a small colored horizontal line. Missing
SA results are marked NA in their reserved bar positions, never as zero scores
or fabricated times. Thin vertical separators indicate family boundaries.
"""
function plot_evolution_sa_results(data; name="Evolution Graphs", output=nothing)
    isempty(data) && throw(ArgumentError("cannot plot an empty comparison"))
    methods = _evolution_sa_methods()
    graph_names = sort(unique(row.graph for row in data); by=_evolution_sa_order)
    for graph in graph_names
        rows = filter(row -> row.graph == graph, data)
        all(row -> row.n == first(rows).n && row.family == first(rows).family, rows) ||
            throw(ArgumentError("inconsistent graph metadata for $graph"))
    end
    samples = [[filter(row -> row.graph == graph && row.method == method && row.status == "completed", data)
                for graph in graph_names] for method in methods]
    for (method, method_samples) in zip(methods, samples)
        method in ("METIS", "BURY", "BURY-SEEDED") && !all(!isempty, method_samples) &&
            throw(ArgumentError("missing $method results for a graph"))
    end
    ranks = [[isempty(rows) ? NaN : Float64(minimum(row.rank for row in rows)) for rows in method_samples] for method_samples in samples]
    seconds = [[isempty(rows) ? NaN : sum(row.seconds for row in rows) for rows in method_samples] for method_samples in samples]
    measured_times = filter(!isnan, vcat(seconds...))
    !isempty(measured_times) && all(t -> isfinite(t) && t > 0, measured_times) ||
        throw(ArgumentError("runtime plot requires positive finite measured times"))
    completed_ranks = filter(!isnan, vcat(ranks...))
    all(r -> isfinite(r) && r >= 0, completed_ranks) ||
        throw(ArgumentError("rank plot requires finite nonnegative scores"))
    time_floor = 10.0 ^ (floor(log10(minimum(measured_times))) - 1)
    rank_top = max(1.0, maximum(completed_ranks)) * 1.10
    # Keep the six existing colors; distinguish the added hybrid in black.
    colors = vcat(Makie.wong_colors()[1:6], [RGBf(0, 0, 0)])
    coordinates = collect(1:length(graph_names))
    labels = [splitext(graph)[1] for graph in graph_names]
    f = Figure(size=(1100, 850), fontsize=18)
    ax = Axis(f[1, 1], ylabel="Best cut rank (GF(2))", xticks=(coordinates, labels),
              title="METIS, BURY and SA on $name — partition k = 2", xgridvisible=false)
    tx = Axis(f[2, 1], xlabel="Evolution stage (graph filename; partition k = 2)",
              ylabel="Total solver time (seconds, log scale)", yscale=log10,
              xticks=(coordinates, labels), xticklabelrotation=0,
              xticklabelalign=(:center, :top), xticklabelsize=16, xgridvisible=false)
    bar_width = 0.82 / length(methods)
    for (i, method) in enumerate(methods)
        positions = coordinates .+ (i - (length(methods) + 1) / 2) * bar_width
        completed = findall(!isnan, ranks[i])
        if !isempty(completed)
            barplot!(ax, positions[completed], ranks[i][completed];
                     width=bar_width, gap=0.06, color=colors[i])
            barplot!(tx, positions[completed], seconds[i][completed];
                     width=bar_width, gap=0.06, fillto=time_floor, color=colors[i])
            zeroes = filter(j -> ranks[i][j] == 0, completed)
            isempty(zeroes) || scatter!(ax, positions[zeroes], zeros(length(zeroes));
                                       marker=:hline, markersize=8, color=colors[i],
                                       strokecolor=colors[i], strokewidth=2)
        end
        for j in findall(isnan, ranks[i])
            text!(ax, positions[j], 0.015rank_top; text="NA", rotation=pi / 2,
                  align=(:left, :center), fontsize=10, color=colors[i])
            text!(tx, positions[j], 1.15time_floor; text="NA", rotation=pi / 2,
                  align=(:left, :center), fontsize=10, color=colors[i])
        end
    end
    boundaries = [i + 0.5 for i in 1:(length(graph_names) - 1)
                  if _evolution_sa_family(graph_names[i]) != _evolution_sa_family(graph_names[i + 1])]
    if !isempty(boundaries)
        vlines!(ax, boundaries; color=(:gray, 0.25), linewidth=1)
        vlines!(tx, boundaries; color=(:gray, 0.25), linewidth=1)
    end
    linkxaxes!(ax, tx)
    hidexdecorations!(ax; grid=false)
    xlims!(ax, 0.4, length(graph_names) + 0.6)
    ylims!(ax, 0, rank_top)
    ylims!(tx, time_floor, maximum(measured_times) * 1.5)
    f[1:2, 2] = Legend(f, [PolyElement(color=colors[i]) for i in eachindex(methods)],
                      collect(methods), "Method"; framevisible=false)
    sa_counts = [count(row -> row.graph == graph && row.method == "SA" && row.status == "completed", data) for graph in graph_names]
    repeat_text = "starts per SA method: " * join(
        ["$(splitext(graph)[1])=$(sa_counts[i])" for (i, graph) in enumerate(graph_names)], ", ")
    metis_counts = unique(count(row -> row.graph == graph && row.method == "METIS" && row.status == "completed", data) for graph in graph_names)
    metis_text = length(metis_counts) == 1 ? "METIS: $(only(metis_counts)) trials per graph" : "METIS counts retained in the data"
    Label(f[3, 1:2],
        "SA on $(count(>(0), sa_counts))/$(length(graph_names)) graphs; $repeat_text.\n" *
        "$metis_text. One ordinary BURY call per graph.\n" *
        "BURY-SEEDED: one batch of ceil(√n) sampled seeds per target. Best rank and summed solver time; floor/ceiling capacities.\n" *
        "BURY-SEEDED-SA anneals a sqrt-seeded initializer on each restart.\n" *
        "Runtime bars share a positive log-scale baseline. NA means not run; a colored baseline mark means zero rank.\n" *
        "Graph labels k1–k5 are evolution stages, independent of the fixed partition count k = 2.";
        fontsize=13, tellwidth=false)
    rowsize!(f.layout, 1, Relative(0.46))
    output === nothing || save(output, f; px_per_unit=2)
    return f
end

"""
    evolution_sa_comparison(directory=joinpath(@__DIR__, "graphml_evolution");
        name="Evolution Graphs", files=nothing, k=2, sa_restarts=10,
        sa_restarts_by_graph=Dict("k4.graphml" => 1, "k5.graphml" => 1),
        max_sa_vertices=nothing, sa_files=nothing,
        temperatures=range(1.0, 0.1; length=10), seed=0,
        output=nothing, verbose=true, on_result=identity)

Compare METIS, BURY, BURY-SEEDED, BURY-SA, METIS-SA, random-start SA,
and BURY-SEEDED-SA on
evolution GraphML inputs. Return `(figure, data)` and optionally save the figure.
The default includes every graph and every method. `files` selects graph
basenames; optional `max_sa_vertices` and `sa_files` restrict SA only. Inputs
use natural filename order. The stage names `k1` through `k5` are independent
of the fixed partition count `k=2`.

METIS uses ten calls by default with seeds 0:9. Each SA method uses ten starts
on k1–k3 and one on k4–k5, where the complete schedules take much longer.
`sa_restarts_by_graph` overrides all four SA methods' restart counts on its
graph basenames. Keys must name GraphML files in `directory`; overrides for
files outside the selected `files` subset are ignored. Passing `nothing`
disables overrides and uses `sa_restarts` for all four SA methods on every
selected graph.
METIS always uses `sa_restarts` calls on every graph. Every plot explicitly
lists each graph's SA count. BURY runs once. BURY-SEEDED runs one batch of
`ceil(sqrt(n))` sampled seeds, with replacement, for each target. Its inner
seed selection uses matching cost;
the floor/ceiling target is selected by cut rank. Odd graphs use two batches.
BURY-SEEDED-SA applies a complete SA schedule to a fresh sqrt-seeded
initializer for each restart, using the same seed for initialization and SA.
Its score is checked against that same-seed initializer outside solver timing.
Every returned partition is scored by GF(2) cut rank and has exact floor/ceiling
capacities. METIS's capacities are explicitly repaired by `balance=true`.

All four SA variants use the same per-graph restart count and complete
temperature schedule with `keep_best=true`. The smaller graphs retain the
earlier studies' ten-start budget; the larger graphs have explicitly fewer
search opportunities. Equal restart counts are not equal compute budgets,
so the plot shows the measured cost of every call as well as best rank.
For a uniform larger study, set `sa_restarts=100, sa_restarts_by_graph=nothing`.
There is no timeout or automatic early stopping.

Rows contain `graph` (filename), `family`, `n`, `m`, `method`, `trial`, `seed`,
`status`, `rank`, `seconds`, `size1`, `size2`, `sizes`, and `labels`. The binary
membership string is '1' exactly for Julia label 1; character `v` corresponds
to Julia vertex `v` in GraphML node-document order. Deterministic BURY has
`seed=-1`. Timing includes initializer and solver, but excludes loading,
warmup, independent rank scoring, same-seed initializer verification, callbacks,
and plotting. `on_result(row)`
permits incremental export after each validated result or explicit exclusion.
Excluded SA methods get one row with `status="not_run_size"` or
`"not_run_selection"`, trial 0, seed -1, missing numeric fields, and empty
labels. They are plotted as NA, not zero scores.

The current SA methods support exactly TWO nonempty parts and preserve both
capacities by swapping vertices. They do not work with `k>2` as is; this
comparison rejects `k != 2`. Run from Julia's main task as required by the
PythonCall annealing bridge.
"""
function evolution_sa_comparison(directory=joinpath(@__DIR__, "graphml_evolution");
        name="Evolution Graphs", files=nothing, k=2, sa_restarts=10,
        sa_restarts_by_graph=Dict("k4.graphml" => 1, "k5.graphml" => 1),
        max_sa_vertices=nothing, sa_files=nothing,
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
    inputs = evolution_sa_inputs(directory; files)
    graph_restarts = Dict(input.graph => Int(sa_restarts) for input in inputs)
    if sa_restarts_by_graph !== nothing
        sa_restarts_by_graph isa AbstractDict ||
            throw(ArgumentError("sa_restarts_by_graph must be a dictionary or nothing"))
        for (graph, count) in sa_restarts_by_graph
            graph isa AbstractString && basename(graph) == graph &&
                endswith(lowercase(graph), ".graphml") && isfile(joinpath(directory, graph)) ||
                throw(ArgumentError("sa_restarts_by_graph keys must name GraphML files in directory"))
            count isa Integer && !(count isa Bool) && count > 0 &&
                count - 1 <= typemax(Int32) - seed ||
                throw(ArgumentError("SA restart overrides must be positive integers with seeds fitting Int32"))
            haskey(graph_restarts, graph) && (graph_restarts[graph] = Int(count))
        end
    end
    if sa_files !== nothing
        sa_files = collect(sa_files)
        all(f -> f isa AbstractString, sa_files) && allunique(sa_files) ||
            throw(ArgumentError("sa_files must be unique graph filenames"))
        all(f -> any(input -> input.graph == f, inputs), sa_files) ||
            throw(ArgumentError("sa_files contains a graph outside the selected inputs"))
    end
    # Warm the same dispatch paths on a small graph, outside measured calls.
    warm = Graphs.grid([4, 4])
    for method in _evolution_sa_methods()
        _evolution_sa_timed(warm, method, Int(seed), temps)
    end
    data = NamedTuple[]
    for (graph_index, input) in enumerate(inputs)
        g, n, m = input.g, input.n, input.m
        size_eligible = max_sa_vertices === nothing || n <= max_sa_vertices
        selection_eligible = sa_files === nothing || input.graph in sa_files
        sa_eligible = size_eligible && selection_eligible
        sa_runs = sa_eligible ? graph_restarts[input.graph] : 0
        original = copy(g)
        function run_one(method, trial, run_seed)
            p, seconds = _evolution_sa_timed(g, method, run_seed, temps)
            sizes = partition_sizes(p)
            sort(sizes) == [fld(n, 2), cld(n, 2)] || error("$method returned unequal target capacities")
            rank = pairwise_cut_rank(g, p)
            0 <= rank <= fld(n, 2) || error("$method returned an invalid cut rank")
            row = (graph=input.graph, family=input.family, n=n, m=m, method=method, trial=trial,
                   seed=method == "BURY" ? -1 : run_seed, status="completed", rank=rank, seconds=seconds,
                   size1=sizes[1], size2=sizes[2], sizes=(sizes[1], sizes[2]),
                   labels=join(label == 1 ? '1' : '0' for label in membership(p)))
            push!(data, row)
            on_result(row)
            return row
        end
        bury = run_one("BURY", 1, Int(seed))
        seeded = run_one("BURY-SEEDED", 1, Int(seed))
        if !sa_eligible
            status = size_eligible ? "not_run_selection" : "not_run_size"
            for method in ("BURY-SA", "METIS-SA", "SA", "BURY-SEEDED-SA")
                row = (graph=input.graph, family=input.family, n=n, m=m,
                       method=method, trial=0, seed=-1, status=status,
                       rank=missing, seconds=missing, size1=missing, size2=missing,
                       sizes=missing, labels="")
                push!(data, row)
                on_result(row)
            end
        end
        for trial in 1:max(sa_restarts, sa_runs)
            run_seed = Int(seed + trial - 1)
            metis = trial <= sa_restarts ? run_one("METIS", trial, run_seed) : nothing
            sa_methods = ("BURY-SA", "METIS-SA", "SA", "BURY-SEEDED-SA")
            offset = mod(graph_index + trial - 2, length(sa_methods))
            for j in 1:(trial <= sa_runs ? length(sa_methods) : 0)
                method = sa_methods[mod1(j + offset, length(sa_methods))]
                result = run_one(method, trial, run_seed)
                if method == "BURY-SA"
                    result.rank <= bury.rank || error("BURY-SA regressed from its initializer")
                elseif method == "METIS-SA" && metis !== nothing
                    result.rank <= metis.rank || error("METIS-SA regressed from its paired initializer")
                elseif method == "BURY-SEEDED-SA"
                    # Verification is outside the timed full hybrid call.
                    initializer_rank = trial == 1 ? seeded.rank : pairwise_cut_rank(g,
                        bury_seeded_sa(g; seed=run_seed, temperatures=Float64[]))
                    result.rank <= initializer_rank || error("BURY-SEEDED-SA regressed from its same-seed initializer")
                end
            end
        end
        g == original || error("a partitioner modified the input graph")
        if verbose
            sa_text = sa_eligible ? "$sa_runs starts per SA method" : "SA excluded by configured eligibility"
            println("Completed $(input.graph) ($n vertices, $m edges), $sa_text")
            flush(stdout)
        end
    end
    f = plot_evolution_sa_results(data; name, output)
    return f, data
end

if !isdefined(@__MODULE__, :EVOLUTION_SA_AUTORUN) || EVOLUTION_SA_AUTORUN
    evolution_sa_options = isdefined(@__MODULE__, :EVOLUTION_SA_OPTIONS) ? EVOLUTION_SA_OPTIONS : (;)
    evolution_sa_options isa NamedTuple || throw(ArgumentError("EVOLUTION_SA_OPTIONS must be a NamedTuple"))
    f_evolution_sa, evolution_sa_data = evolution_sa_comparison(; evolution_sa_options...)
    display(f_evolution_sa)
end
