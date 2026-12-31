using QuantumHamlets
using QuantumHamlets: quantumLand
using Graphs
using GraphMakie
using CairoMakie
using Colors
using Statistics
using IGraphs
using Metis
using PythonCall
using Random

# The optional GraphML demo needs the parent research environment. Regular-graph
# comparisons can run independently with `julia --project=. resources/sandbox.jl`.
# Set SANDBOX_AUTORUN = false before include to load only the functions.
# SANDBOX_OPTIONS = (numSamples=50, sizes=20:4:100) configures the two saved plots.

include("comparison_scores.jl")
#### Init
# numHamlets = 2
# hamletSize = 98

# n = hamletSize * numHamlets
#g = random_regular_graph_deg3(n)
#g = graphstate(ghz(9))[1]
#g = grid([2, 2])
# g = grid_graph(n)
#g = graphstate(random_stabilizer(9))[1]

if isdefined(@__MODULE__, :SANDBOX_GRAPH_DEMO) && SANDBOX_GRAPH_DEMO
using GraphIO
using GraphIO.GraphML
using EzXML
g = loadgraph(joinpath(@__DIR__, "graphml_evolution", "k1.graphml"), GraphIO.GraphML.GraphMLFormat())
n = nv(g)

bury_reg, _  = QuantumHamlets.bury_not_balanced_bipartition(g, ceil(Int, n/3), floor(Int,n/2))
buryLand = QuantumHamlets.quantumLand(bury_reg, 2, n)
f_bury, bury_cost = QuantumHamlets.visualize_graph_on_land(buryLand, g, method=QuantumHamlets.matching_cost_of_partition)
bury_cost_cr, _ = QuantumHamlets.cut_rank_cost(buryLand, g)

bury_reg_seeded, _  = QuantumHamlets.bury_not_balanced_bipartition(g, ceil(Int, n/3), floor(Int,n/2), bury_v=QuantumHamlets.bury_seeded)
buryLand_seeded = QuantumHamlets.quantumLand(bury_reg_seeded, 2, n)
f_bury_seeded, bury_cost_seeded = QuantumHamlets.visualize_graph_on_land(buryLand_seeded, g, method=QuantumHamlets.matching_cost_of_partition)
bury_cost_cr_seeded, _ = QuantumHamlets.cut_rank_cost(buryLand_seeded, g)
end

#### Random balanced partitionings 
function random_sample(g::Graphs.Graph, numHamlets, numVillagers; method=QuantumHamlets.matching_cost_of_partition, samples=50, vis=true)
    best_cost =  [10000000]
    f_random_best = [Figure()]
    random_costs = []
    best_land = Union{Nothing,quantumLand}[nothing]

    for _ in 1:samples
        random_reg = QuantumHamlets.k_partition_random(g, numHamlets)
        random_land = quantumLand(random_reg, numHamlets, numHamlets*numVillagers)

        if vis
            f_random, random_cost = QuantumHamlets.visualize_graph_on_land(random_land, g, method=method)
        else
            random_cost, _ = method(random_land, g)
        end

        if random_cost < best_cost[1]
            best_cost[1] = random_cost
            best_land[1] = random_land
            if vis
                println("FOUND BETTER")
                f_random_best[1] = f_random
            end
        end

        push!(random_costs, random_cost)
    end

    return best_land[1], f_random_best[1], random_costs
end

#best_randomLand_naive, f_random_best_naive, random_costs_naive = random_sample(g, numHamlets, hamletSize, method=QuantumHamlets.naive_cost_of_partition)

# this one is the random one to use?
#best_randomLand_matching, f_random_best_matching, random_costs_matching = random_sample(g, numHamlets, hamletSize, method=QuantumHamlets.matching_cost_of_partition)

# bury_reg = QuantumHamlets.bury_k(g, numHamlets)
# buryLand = quantumLand(bury_reg, numHamlets, numHamlets*hamletSize)
# f_bury, bury_cost = QuantumHamlets.visualize_graph_on_land(buryLand, g, method=QuantumHamlets.matching_cost_of_partition)

# bury_seeded_reg = QuantumHamlets.bury_k_seeded(g, numHamlets)
# burySeededlLand = quantumLand(bury_seeded_reg, numHamlets, numHamlets*hamletSize)
# f_bury_seeded, bury_cost_seeded = QuantumHamlets.visualize_graph_on_land(burySeededlLand, g, method=QuantumHamlets.matching_cost_of_partition)

# metis_reg = Dict()
# metis_part = Metis.partition(g,numHamlets)
# for a in eachindex(metis_part)
#     metis_reg[a] = metis_part[a]
# end

# metisLand = quantumLand(metis_reg, numHamlets, numHamlets*hamletSize)
# f_metis, metis_cost = QuantumHamlets.visualize_graph_on_land(metisLand, g, method=QuantumHamlets.matching_cost_of_partition)

function random_regular_graph_deg3(numVertices)
    random_regular_graph(numVertices, 3)
end

function random_regular_graph_deg4(numVertices)
    random_regular_graph(numVertices, 4)
end

function random_regular_graph_deg5(numVertices)
    random_regular_graph(numVertices, 5)
end

function random_regular_graph_deg6(numVertices)
    random_regular_graph(numVertices, 6)
end

function my_erdos(n, p=4/n)
    erdos_renyi(n, p)
end
function grid_graph(numVertices)
    a = sqrt(numVertices)
    b = floor(a) |> Int
    while numVertices%b != 0
        b -= 1
    end

    a = numVertices÷b
    return Graphs.grid([a,b])
end

"""NetworkX's KL baseline, retaining isolated vertices and its ten-pass limit."""
function sandbox_kl_partition(g; seed=0)
    nx = pyimport("networkx")
    py_g = nx.Graph()
    py_g.add_nodes_from(collect(vertices(g)))
    py_g.add_edges_from([(src(e), dst(e)) for e in edges(g)])
    # Use the public entry point; NetworkX moved the implementation module.
    parts = nx.algorithms.community.kernighan_lin_bisection(py_g; max_iter=10, seed)
    labels = zeros(Int, nv(g))
    for (label, part) in enumerate(parts)
        labels[pyconvert(Vector{Int}, pybuiltins.list(part))] .= label
    end
    return GraphPartition(labels; nparts=2)
end

# numSamples counts independently generated graphs at each size. For k=2,
# SA starts from a random balanced partition of each of those same graphs.
# Keep the best of sa_restarts complete SA runs per graph, then average across
# graphs; error bars show the standard deviation across graphs, not restarts.
# One start is the default because the two full plots already sample 2,100
# graphs. sa_seed and kl_seed control their respective solvers. An optional
# graph_seed seeds Julia's RNG (graph generation and random partitions).
# Both SA and KL only support k=2, so larger-k comparisons omit them.
function compare_partition_methods(graph_generator, numHamlets; name=string(graph_generator), numSamples=50,
                                   sizes=20:4:100, sa_restarts=1, sa_seed=0,
                                   kl_seed=0, random_samples=100, graph_seed=nothing,
                                   data_path=nothing)
    for (key, value) in ((:numSamples, numSamples), (:random_samples, random_samples))
        value isa Integer && !(value isa Bool) && value > 0 ||
            throw(ArgumentError("$key must be a positive integer"))
    end
    sa_restarts isa Integer && !(sa_restarts isa Bool) && sa_restarts > 0 ||
        throw(ArgumentError("sa_restarts must be a positive integer"))
    sa_seed isa Integer && !(sa_seed isa Bool) && sa_seed >= 0 ||
        throw(ArgumentError("sa_seed must be a nonnegative integer"))
    kl_seed isa Integer && !(kl_seed isa Bool) && kl_seed >= 0 ||
        throw(ArgumentError("kl_seed must be a nonnegative integer"))
    if graph_seed !== nothing
        graph_seed isa Integer && !(graph_seed isa Bool) && graph_seed >= 0 ||
            throw(ArgumentError("graph_seed must be a nonnegative integer"))
        Random.seed!(graph_seed)
    end
    next_sa_seed = sa_seed
    next_kl_seed = kl_seed
    sizes = collect(sizes)
    isempty(sizes) && throw(ArgumentError("sizes must not be empty"))
    sample_std(values) = length(values) == 1 ? 0.0 : std(values)
    if data_path !== nothing
        mkpath(dirname(abspath(data_path)))
        open(data_path, "w") do io
            println(io, "hamlet_size\tn\tsample\tmethod\tcut_rank")
        end
    end
    f = Figure(size=(900, 750), fontsize=22)

    ax = f[1,1] = Axis(f[1,1], xlabel="Logical Qubits per Hamlet", ylabel=COMPARISON_OBJECTIVE_LABEL)
    
    # Should maybe make this less hardcoded
    colors = vcat(Makie.wong_colors()[1:6], [RGBf(0, 0, 0)])

    bury_costs = []
    bury_stds = []

    bury_costs_local = []
    bury_stds_local = []

    metis_costs = []
    metis_stds = []

    sa_costs = []
    sa_stds = []

    saran_costs = []
    saran_stds = []
    
    kl_costs = []
    kl_stds = []

    randommin_costs = []
    randommin_stds = []

    for hamletSize in sizes
        bury_sample_arr = []
        bury_sample_arr_local = []

        metis_sample_arr = []
        sa_sample_arr = []

        saran_sample_arr = []
        randommin_sample_arr = []
        kl_sample_arr = []
        for sample in 1:numSamples
            g = graph_generator(numHamlets*hamletSize)

            bury_reg = QuantumHamlets.bury_k(g, numHamlets)
            bury_cost = comparison_score(g, bury_reg, numHamlets)

            push!(bury_sample_arr, bury_cost)

            bury_reg_local = QuantumHamlets.bury_k_seeded(g, numHamlets)
            bury_cost_local = comparison_score(g, bury_reg_local, numHamlets)

            push!(bury_sample_arr_local, bury_cost_local)

            metis_reg = Dict()
            metis_part = Metis.partition(g,numHamlets)
            for a in eachindex(metis_part)
                metis_reg[a] = metis_part[a]
            end

            metis_cost = comparison_score(g, metis_reg, numHamlets)

            push!(metis_sample_arr, metis_cost)

            saran_reg, _ = QuantumHamlets.k_partition_saran_vazirani(g, numHamlets)
            saran_cost = comparison_score(g, saran_reg, numHamlets)

            push!(saran_sample_arr, saran_cost)

            if numHamlets == 2
                sa_best = typemax(Int)
                for _ in 1:sa_restarts
                    sa_part = QuantumHamlets.min_cutrank(g; seed=next_sa_seed, keep_best=true)
                    sa_cost = comparison_score(g, membership(sa_part), numHamlets)
                    sa_best = min(sa_best, sa_cost)
                    next_sa_seed += 1
                end
                push!(sa_sample_arr, sa_best)
            end

            if numHamlets == 2
                kl_part = sandbox_kl_partition(g; seed=next_kl_seed)
                push!(kl_sample_arr, comparison_score(g, membership(kl_part), numHamlets))
                next_kl_seed += 1
            end

            # Select and evaluate random candidates by the same cut-rank score
            # used by every other curve, without allocating visualization figures.
            random_best = minimum(comparison_score(g, QuantumHamlets.k_partition_random(g, numHamlets), numHamlets)
                                  for _ in 1:random_samples)
            push!(randommin_sample_arr, random_best)
            if data_path !== nothing
                scores = ["BURY" => bury_cost, "BURY-SEEDED" => bury_cost_local,
                          "METIS" => metis_cost, "Saran-Vazirani" => saran_cost,
                          "Random (best of $random_samples)" => random_best]
                if numHamlets == 2
                    append!(scores, ["SA" => last(sa_sample_arr), "KL" => last(kl_sample_arr)])
                end
                open(data_path, "a") do io
                    for (method, score) in scores
                        println(io, join((hamletSize, nv(g), sample, method, score), '\t'))
                    end
                end
            end
        end
        push!(bury_costs, mean(bury_sample_arr))
        push!(bury_stds, sample_std(bury_sample_arr))

        push!(bury_costs_local, mean(bury_sample_arr_local))
        push!(bury_stds_local, sample_std(bury_sample_arr_local))


        push!(metis_costs, mean(metis_sample_arr))
        push!(metis_stds, sample_std(metis_sample_arr))
        push!(saran_costs, mean(saran_sample_arr))
        push!(saran_stds, sample_std(saran_sample_arr))

        if numHamlets == 2
            push!(sa_costs, mean(sa_sample_arr))
            push!(sa_stds, sample_std(sa_sample_arr))
        end

        if numHamlets == 2
            push!(kl_costs, mean(kl_sample_arr))
            push!(kl_stds, sample_std(kl_sample_arr))
        end

        push!(randommin_costs, mean(randommin_sample_arr))
        push!(randommin_stds, sample_std(randommin_sample_arr))
        @info "Completed partition comparison" graph=name hamlet_size=hamletSize samples=numSamples
    end
    scatter!(ax, sizes, bury_costs, color=colors[1], marker=:circle)
    errorbars!(ax, sizes, bury_costs, bury_stds, color=colors[1], whiskerwidth=10)

    scatter!(ax, sizes, bury_costs_local, color=colors[2], marker=:circle)
    errorbars!(ax, sizes, bury_costs_local, bury_stds_local, color = colors[2], whiskerwidth=10)

    scatter!(ax, sizes, saran_costs, color=colors[3], marker=:circle)
    errorbars!(ax, sizes, saran_costs, saran_stds, color = colors[3], whiskerwidth=10)

    if numHamlets == 2
        scatter!(ax, sizes, kl_costs, color=colors[4], marker=:diamond)
        errorbars!(ax, sizes, kl_costs, kl_stds, color = colors[4], whiskerwidth=10)
    end

    scatter!(ax, sizes, randommin_costs, color=colors[5], marker=:rect)
    errorbars!(ax, sizes, randommin_costs, randommin_stds, color = colors[5], whiskerwidth=10)

    scatter!(ax, sizes, metis_costs, color=colors[6], marker=:circle)
    errorbars!(ax, sizes, metis_costs, metis_stds, color = colors[6], whiskerwidth=10)

    if numHamlets == 2
        scatter!(ax, sizes, sa_costs, color=colors[7], marker=:utriangle)
        errorbars!(ax, sizes, sa_costs, sa_stds, color=colors[7], whiskerwidth=10)
    end

    #lines!(ax, [0,0], [0,0], label="n(k-1)/2 Bound", color=:black)
    
    lines!(ax, [0,0], [0,0], label="BURY", color=colors[1], linewidth=12)
    lines!(ax, [0,0], [0,0], label="BURY -\nSEEDED", color=colors[2], linewidth=12)
    if numHamlets == 2
        lines!(ax, [0,0], [0,0], label="KL", color=colors[4], linewidth=12)
    end
    lines!(ax, [0,0], [0,0], label="Saran -\nVazirani", color=colors[3], linewidth=12)
    lines!(ax, [0,0], [0,0], label="Random\n - $random_samples", color=colors[5], linewidth=12)
    
    lines!(ax, [0,0], [0,0], label="METIS", color=colors[6], linewidth=12)
    if numHamlets == 2
        sa_label = sa_restarts == 1 ? "SA - 1" : "SA - $sa_restarts"
        lines!(ax, [0,0], [0,0], label=sa_label, color=colors[7], linewidth=12)
    end
    #lines!(ax, [0, maximum(sizes)], [0, (maximum(sizes)*numHamlets)*(numHamlets-1)/2], color=:gray)
 
    xlims!(ax, low=minimum(sizes) - 2)
    ylims!(ax, low=0)
    f[1,2] = Legend(f, ax, "Partition\nMethod")
    note = numSamples == 1 ? "1 graph per size; no error bars. Lower cut rank is better." :
           "Mean ± 1 standard deviation across $numSamples graphs per size. Lower cut rank is better."
    # Label(f[2, 1:2], note; fontsize=17)
    return f
end

function compare_generation_methods(graph_generator, numHamlets)
    pt = 4/3
    f = Figure(size=(900, 700),px_per_unit = 5.0, fontsize = 15pt)

    ax = f[1,1] = Axis(f[1,1],  xlabel="Logical Qubits per Hamlet",ylabel="Required Bell pairs",title=string(numHamlets)*" Hamlets on "*string(graph_generator))
    
    sizes = 5:5:100

    bury_costs = []; bury_ghz_costs_optimistic = []; bury_ghz_costs_pessimistic = [];
    for hamletSize in sizes
        g = graph_generator(numHamlets*hamletSize)

        bury_reg = QuantumHamlets.bury_k(g, numHamlets)
        buryLand = quantumLand(bury_reg, numHamlets, numHamlets*hamletSize)
        bury_cost, _ = QuantumHamlets.matching_cost_of_partition(buryLand, g)
        cheap, expen = QuantumHamlets.vertex_cover_cost_of_partition(buryLand,g)
        push!(bury_costs, bury_cost)
        push!(bury_ghz_costs_optimistic, cheap)
        push!(bury_ghz_costs_pessimistic,expen)
    end
    scatter!(ax, sizes, bury_costs, color=:blue, marker=:circle)
    scatter!(ax, sizes, bury_ghz_costs_optimistic, color=:blue, marker=:utriangle)
    scatter!(ax, sizes, bury_ghz_costs_pessimistic, color=:blue, marker=:cross)

    #lines!(ax, [0,0], [0,0], label="n(k-1)/2 Bound", color=:black)
    lines!(ax, [0,0], [0,0], label="Bury heuristic - Global", color=:blue)

    scatter!(ax, [0,0], [0,0], label="m party GHZ states\nhave cost m-1", color=:gray, marker=:cross)
    scatter!(ax, [0,0], [0,0], label="Bell pairs only", color=:gray, marker=:circle)
    scatter!(ax, [0,0], [0,0], label="Cheap GHZ states", color=:gray, marker=:utriangle)

    #lines!(ax, [0, maximum(sizes)], [0, (maximum(sizes)*numHamlets)*(numHamlets-1)/2], color=:gray)
 
    f[1,2] = Legend(f, ax, "Graph Preparation method")
    return f
end

"""Save both regular-graph comparisons and their per-graph scores; return the figures."""
function sandbox_regular_plots(; output_dir=joinpath(@__DIR__, "..", "docs", "results", "regular_graph_comparison"),
                               numSamples=50, sizes=20:4:100, sa_restarts=1, random_samples=100,
                               graph_seed=0, sa_seed=0, kl_seed=0)
    mkpath(output_dir)
    figures = Figure[]
    for (degree, generator) in ((3, random_regular_graph_deg3), (6, random_regular_graph_deg6))
        prefix = joinpath(output_dir, "$(degree)reg_comparison")
        f = compare_partition_methods(generator, 2; name="Random $degree-Regular Graphs",
            numSamples, sizes, sa_restarts, random_samples, graph_seed, sa_seed, kl_seed,
            data_path=prefix * ".tsv")
        save(prefix * ".png", f; px_per_unit=2)
        save(prefix * ".pdf", f)
        push!(figures, f)
    end
    return figures[1], figures[2]
end

if !isdefined(@__MODULE__, :SANDBOX_AUTORUN) || SANDBOX_AUTORUN
    sandbox_options = isdefined(@__MODULE__, :SANDBOX_OPTIONS) ? SANDBOX_OPTIONS : (;)
    f_3reg, f_6reg = sandbox_regular_plots(; sandbox_options...)
end
