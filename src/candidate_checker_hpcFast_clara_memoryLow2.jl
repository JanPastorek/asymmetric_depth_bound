
# === Package Setup and Imports ===

import Pkg
using Pkg
Pkg.activate("test_env")
Pkg.add(PackageSpec(name="NautyGraphs", version="0.4.0"))
Pkg.add(["GraphIO", "Graphs", "SQLite", "DataFrames", "DBInterface", "Combinatorics", "Transducers","TimerOutputs", "BenchmarkTools", "Glob", "Plots", "ThreadsX", "JET", "LoggingExtras", "FLoops"])

using SparseArrays, LinearAlgebra
using NautyGraphs, Graphs
using NautyGraphs: WordType, DenseNautyGraph, AbstractNautyGraph
using TimerOutputs, BenchmarkTools, Glob
using GraphIO.Graph6
using Combinatorics
using Base.Threads
using SQLite, Serialization
using ThreadsX
using Logging, LoggingExtras
using FLoops

# Set the global logger to output INFO level and above.
# global_logger(SimpleLogger(stderr, Logging.Info))

if length(ARGS) < 1
    println("Usage: julia trial_clara.jl <index>  # index riadku v graphs.g6")
    exit(1)
end
idx = parse(Int, ARGS[1])

global_logger(TeeLogger(SimpleLogger(stderr, Logging.Info), FileLogger("experiments/candidate_checkpoints/logfile_$(idx).log")))


# --- Global constants ---
# (HASH_THRESHOLD no longer matters because we never flush midway)
const SIZE_HINT = 15905368710
const NUM_THREADS = Threads.nthreads()
const BATCH_SIZE = cld(binomial(37, 17),16)

@info "Number of threads: $NUM_THREADS" 

# # # --- Duplicate Checker (unchanged) ---
# @inline function check_duplicates(arr::Vector{UInt64})
#     duplicates = UInt64[]
#     @inbounds @simd for i in 1:length(arr)-1
#         if arr[i] == arr[i+1]
#             push!(duplicates, h)
#         end
#     end
#     return duplicates
# end
try
    BASE_FLUSH_DIR = get(ENV, "JULIA_TMPDIR", "experiments/candidate_checkpoints")
    @info "Using flush path: $BASE_FLUSH_DIR"
catch e
    @warn "Failed to determine flush path, defaulting to fallback." exception = e
end



@inline function check_duplicates(arr::AbstractVector{UInt64})
    dup = Vector{UInt64}()
    @inbounds for i in 1:length(arr)-1
        x = arr[i]
        if x == arr[i+1]
            push!(dup, x)
        end
    end
    return dup
end


# @inline function check_duplicates(iter)
#     duplicates = UInt64[]
#     prev::UInt64 = zero(UInt64)   # or nothing, but this avoids Union‑slowdowns
#     prev = first(iter)
#     for h in iter
#         if h == prev
#             push!(duplicates, h)
#         end
#         prev = h
#     end 
#     return duplicates
# end
# @inline function check_duplicates(iter)::Vector{UInt64}
#     # if you have an upper bound on duplicates, you could sizehint! here
#     dup = UInt64[]  
#     st = iterate(iter)
#     st === nothing && return dup
#     prev, state = st

#     while true
#         nxt = iterate(iter, state)
#         nxt === nothing && break
#         h, state = nxt
#         if h === prev
#             push!(dup, h)
#         end
#         prev = h
#     end

#     return dup
# end



function asymmetric_depth_checkpoint(g::NautyGraph, heuristics::Bool, verbose::Bool=false,
                                       max_depth::Int=typemax(Int), start_depth::Int=1,
                                       checkpoint_file::String="checkpoint.jls",
                                       result_file::String="final_result.jls", idx::Int=1)
    @info "Size hint"
    global_table = zeros(UInt64, SIZE_HINT)
    next_pos    = Atomic{Int}(1)
    n = g.n_vertices
    candidate_flag = Atomic{Bool}(false)

    @inbounds for d in start_depth:(n - 1)
        if verbose
            @info "Processing depth: $d"
        end

        # Process combinations in batches.
        # ThreadsX.foreach(comb -> begin                # Quickly check whether a candidate has already been detected.
        for batch in Iterators.partition(combinations(1:n, n - d), BATCH_SIZE)
            Threads.@threads for comb in batch
                if candidate_flag[]
                    continue
                end
                @inbounds  begin
                    # Get the current thread identifier.
                    subg, _ = Graphs.induced_subgraph(g, comb)
                    groupsize, _, _, canon_hash_sub = NautyGraphs._nautyhash(subg)
                    
                    if groupsize > 1
                        @info "Candidate found at depth $d for combination: $comb"
                        sorted_filename = "experiments/candidate_checkpoints/combination_$(idx).txt"
                        mkpath(dirname(sorted_filename))
                        open(sorted_filename, "w") do io
                            write(io, "$comb\n")
                        end
                        candidate_flag[] = true
                    else
                        local pos = atomic_add!(next_pos, 1)
                        global_table[pos] = canon_hash_sub
                        # push!(thread_canonical_tables[tid], canon_hash_sub)
                    end
                end  # End of inbounds block
            end  # End of batching loop
            @info "Hashes $BATCH_SIZE batches at depth $d"
            if candidate_flag[]
                @info "Candidate detected in batch at depth $d; breaking out of batching."
                break
            end
        end

        # Exit the batching loop early if a candidate was detected.

        # Gc.gc()  # Force garbage collection to free up memory.

        # When no candidate has been found at this depth, merge and process the results.
        if !candidate_flag[]
            # Merge thread-local arrays into a single vector
            
            @info "Sorting thread-local tables at depth $d"
            
            used = next_pos[] - 1
            ThreadsX.sort!(view(global_table, 1:used))   # now each tbl is sorted
            duplicates = check_duplicates(view(global_table, 1:used))
            
            @info "Merging thread-local tables at depth $d"
            
            # combined_hashes = reduce(vcat, thread_canonical_tables)
            # ThreadsX.sort!(combined_hashes)

            # duplicates = check_duplicates(merged) 
            # Check for duplicates among the sorted hash values.
            if !isempty(duplicates)
                @info "Duplicates found at depth $d"
                candidate_flag[] = true
                # Write all sorted canonical hash values using a single I/O call.
                sorted_filename = "experiments/candidate_checkpoints/duplicates_$(idx).txt"
                mkpath(dirname(sorted_filename))
                open(sorted_filename, "w") do io
                    for h in duplicates
                        write(io, "$h\n")
                    end
                end
            end
        end

        # If a candidate was detected, serialize the result and exit.
        if candidate_flag[]
            serialize(result_file, d)
            return d
        end

        # Clear the thread-local storage for the next depth iteration.
        # for tbl in thread_canonical_tables
        #     empty!(tbl)
        # end
    end

    serialize(result_file, max_depth + 1)
    return max_depth + 1
end

using Serialization
using Base.Threads: ReentrantLock

progress_file_set = "progress_set.jls"
results_file = "all_results.jls"
processed_indices = isfile(progress_file_set) ? deserialize(progress_file_set) : Set{Int}()
results = isfile(results_file) ? deserialize(results_file) : Dict{Int, Int}()

const progress_lock = ReentrantLock()
results_list = []

@inline function save_progress(idx, res)
    lock(progress_lock) do
        processed_indices = isfile(progress_file_set) ? deserialize(progress_file_set) : Set{Int}()
        push!(processed_indices, idx)
        serialize(progress_file_set, processed_indices)
        results = isfile(results_file) ? deserialize(results_file) : Dict{Int, Int}()
        results[idx] = res
        serialize(results_file, results)
        push!(results_list, (idx, res))
    end
end

# načítame len ten jeden riadok
all_lines = split(read("experiments/candidates_asymdepth_bound.txt", String), "\n")
g6 = all_lines[idx]
if isempty(strip(g6))
    error("Riadiaci index $idx neobsahuje platný graph6 reťazec")
end

# vytvorenie grafu
g = Graph6._g6StringToGraph(g6)
A = adjacency_matrix(g)
ng = NautyGraph(A)

# tu už voláte svoju funkciu na spracovanie jednotlivo
@info "Processing graph $idx: $(all_lines[idx])"


# Build checkpoint and result file paths.
ckpt_file = joinpath("experiments", "candidate_checkpoints", "checkpoint_$(idx).jls")
res_file  = joinpath("experiments", "candidate_checkpoints", "final_result_$(idx).jls")

res = asymmetric_depth_checkpoint(ng, false, true, 17, 17, ckpt_file, res_file, idx)


@info "Result for graph $idx: $res"
@info "All results saved in $results_file"