# Specification oracle for corrected BURY capacity accounting. Unlike production,
# recompute every closed-neighborhood cost and the available capacity directly
# from membership each round. No incremental weights or budget debits are used.
# The historical implementation in bury_original.jl remains frozen separately.
module CorrectedSeededBury
using Graphs, Random
using QuantumHamlets: quantumLand, matching_cost_of_partition

function weights(g, colored, processed)
    return Float64[processed[v] ? Inf :
                   Int(!colored[v]) + count(u -> !colored[u], neighbors(g, v))
                   for v in vertices(g)]
end

function bury_seeded(g, target, seed; verbose=false)
    colored = fill(false, nv(g))
    processed = fill(false, nv(g))
    region = fill(isnothing(seed), nv(g))
    if !isnothing(seed)
        region[seed] = true
        region[neighbors(g, seed)] .= true
    end
    float_budget = false
    if verbose
        println("Initial weights and colors:")
        println("\nWeights table")
        println(weights(g, colored, processed))
        println("Colored table")
        println(colored)
    end
    while count(colored) < target
        costs = weights(g, colored, processed)
        eligible = findall(region .& .!processed)
        isempty(eligible) && (eligible = findall(.!processed))
        # Vertex IDs in eligible are ascending, so the first minimum wins.
        choice = eligible[argmin(costs[eligible])]
        cost = costs[choice]
        remaining = target - count(colored)
        if verbose
            println("\n\n###########################\nStarting round. r=",
                    float_budget ? Float64(remaining) : remaining)
            println("Chose vertex ", choice, " for the price of ", cost)
        end
        take_neighborhood = cost <= remaining
        visited = take_neighborhood ? [choice; neighbors(g, choice)] : [choice]
        colored[visited] .= true
        region[visited] .= true
        processed[choice] = true
        float_budget |= take_neighborhood
        if verbose
            println("\nUpdated weights table")
            println(weights(g, colored, processed))
            println("Updated Colored table")
            println(colored)
        end
    end
    return Dict{Any,Any}(v => Int(colored[v]) + 1 for v in vertices(g)), colored
end

bury(g, target=nv(g) ÷ 2; verbose=false) = bury_seeded(g, target, nothing; verbose)

function select_seed(g, target, seeds; verbose=false, log_improvements=true)
    best_score = Inf
    winner = 1
    for (i, seed) in enumerate(seeds)
        verbose && println("Trying seed ", i, " out of ", length(seeds))
        reg, _ = bury_seeded(g, target, seed)
        score, _ = matching_cost_of_partition(quantumLand(reg, 2, nv(g)), g)
        if score < best_score
            winner, best_score = seed, score
            log_improvements && println("Found better. Seed: ", winner, ". Cost: ", best_score)
        end
    end
    return winner
end

best_seed(g, target; verbose=false) =
    select_seed(g, target, collect(vertices(g)); verbose)

function best_sqrt_seed(g, target; verbose=false, rng=Random.default_rng(), log_improvements=true)
    # Separate scalar draws preserve sampling with replacement and its RNG stream.
    seeds = [rand(rng, vertices(g)) for _ in 1:ceil(Int, sqrt(nv(g)))]
    return select_seed(g, target, seeds; verbose, log_improvements)
end

function bury_seeded(g, target=nv(g) ÷ 2; verbose=false,
                     rng=Random.default_rng(), log_improvements=true)
    seed = best_sqrt_seed(g, target; rng, log_improvements)
    return bury_seeded(g, target, seed; verbose)
end

function bury_k_seeded(g, k; verbose=false)
    remaining_ids = collect(vertices(g))
    result = Dict{Any,Any}()
    for part in 1:k
        subgraph, ids = induced_subgraph(g, remaining_ids)
        seed = argmin(degree(subgraph))
        _, colored = bury_seeded(subgraph, nv(g) ÷ k, seed; verbose)
        for v in findall(colored)
            result[ids[v]] = part
        end
        remaining_ids = ids[.!colored]
    end
    return result
end

end # module CorrectedSeededBury
