#!/usr/bin/env julia

# Activate environment and ensure dependencies
import Pkg
using Pkg
Pkg.activate("test_env")
Pkg.add(PackageSpec(name="NautyGraphs", version="0.4.0"))
Pkg.add([
    "GraphIO", "Graphs", "SQLite", "DataFrames", "DBInterface",
    "Combinatorics", "Transducers", "TimerOutputs", "BenchmarkTools",
    "Glob", "Plots", "ThreadsX", "JET", "LoggingExtras"
])

# Bring in required packages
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

# --- Disk‐backed flushing to avoid RAM spikes ---
const flush_lock = ReentrantLock()
const batch_counters = Dict{Int, Int}()

# --- Main execution ---
if length(ARGS) < 1
    println("Usage: julia candidate_checker_combined.jl <index>")
    exit(1)
end
idx = parse(Int, ARGS[1])

global_logger(TeeLogger(SimpleLogger(stderr, Logging.Info), FileLogger("experiments/candidate_checkpoints/logfile_$(idx).log")))

function flush_hash_batch!(arr::Vector{UInt64}, len::Int, idx::Int)
    lock(flush_lock) do
        counter = get_next_batch_counter(idx)
        fname = "experiments/candidate_checkpoints/hash_batches_$(idx)_batch_$(counter).txt"
        mkpath(dirname(fname))
        open(fname, "w") do io
            @inbounds for i in 1:len
                println(io, arr[i])
            end
        end
    end
end

# Helper function to get the next batch number for a given idx.
function get_next_batch_counter(idx::Int)
    pattern = "experiments/candidate_checkpoints/hash_batches_$(idx)_batch_*.txt"
    files = Glob.glob(pattern)
    max_counter = 0
    re = Regex("hash_batches_$(idx)_batch_(\\d+)\\.txt")  # use interpolation in a normal string
    @inbounds for file in files
        m = match(re, basename(file))
        if m !== nothing
            counter = parse(Int, m.captures[1])
            max_counter = max(max_counter, counter)
        end
    end
    return max_counter + 1
end


# --- Duplicate detection helpers ---
function check_duplicates_unix(fname::String)
    total = countlines(fname)
    lines = readlines(`uniq -d $fname`)
    dups = parse.(UInt64, strip.(lines))
    return dups, total
end

# --- Asymmetric depth‐first search with checkpointing ---

function asymmetric_depth_checkpoint(g::NautyGraph, heuristics::Bool, verbose::Bool=false,
                                       max_depth::Int=typemax(Int), start_depth::Int=1,
                                       checkpoint_file::String="checkpoint.jls",
                                       result_file::String="final_result.jls", idx::Int=1)

    HASH_THRESHOLD = 40_000_000
    BATCH_SIZE = HASH_THRESHOLD * Threads.nthreads()
    nthreads = Threads.nthreads()

    # Preallocate per-thread buffers and position counters
    tables = [Vector{UInt64}(undef, HASH_THRESHOLD) for _ in 1:nthreads]
    positions = [Ref(0) for _ in 1:nthreads]

    n = g.n_vertices
    candidate = Ref(false)

    for d in start_depth:(n-1)
        verbose && @info("Depth $d")

        for batch in Iterators.partition(combinations(1:n, n-d), BATCH_SIZE)
            Threads.@threads for comb in batch
                tid = Threads.threadid()
                if candidate[]
                    continue
                end
                subg, _ = Graphs.induced_subgraph(g, comb)
                groupsize, _, _, h = NautyGraphs._nautyhash(subg)
                if groupsize > 1
                    candidate[] = true
                    @info("Candidate found at depth $d for combination: $comb")
                    sorted_filename = "experiments/candidate_checkpoints/combination_$(idx).txt"
                    mkpath(dirname(sorted_filename))
                    open(sorted_filename, "w") do io
                        println(io, comb)
                    end
                else
                    # append into preallocated buffer
                    pos = positions[tid][] + 1
                    positions[tid][] = pos
                    tables[tid][pos] = h
                end
            end

            @info "Batch finished"

            # Flush when any thread's buffer grows too big
            for tid in 1:nthreads
                len = positions[tid][]
                if len >= HASH_THRESHOLD - 1_000_000
                    ThreadsX.sort!(view(tables[tid], 1:len))
                    flush_hash_batch!(tables[tid], len, idx)
                    positions[tid][] = 0
                end
            end
            candidate[] && break
        end

        if candidate[]
            serialize(result_file, d)
            return d
        end

        @info "Flushing remaining buffers"

        # Flush any remaining in buffers
        for tid in 1:nthreads
            len = positions[tid][]
            if len > 0
                ThreadsX.sort!(view(tables[tid], 1:len))
                flush_hash_batch!(tables[tid], len, idx)
                positions[tid][] = 0
            end
        end

        # Merge, sort, check for duplicates
        sorted_out = "experiments/candidate_checkpoints/sorted_hashes_$(idx).txt"
        cmd = "sort -n -m experiments/candidate_checkpoints/hash_batches_$(idx)_batch_*.txt -o $sorted_out"
        run(`bash -c $cmd`)

        dups, total = check_duplicates_unix(sorted_out)
        @info("Depth $d: checked $total hashes, found $(length(dups)) duplicates")
        if !isempty(dups)
            serialize(result_file, d)
            return d
        end
    end

    # No candidate found
    serialize(result_file, max_depth+1)
    return max_depth+1
end

all_lines = split(read("experiments/candidates_asymdepth_bound.txt", String), "\n")
g6 = all_lines[idx]
isempty(strip(g6)) && error("Invalid graph6 at index $idx")

# Build graph
g = Graph6._g6StringToGraph(g6)
A = Graphs.adjacency_matrix(g)
ng = NautyGraph(A)

# Define checkpoint/result paths
ckpt_file = "experiments/candidate_checkpoints/checkpoint_$(idx).jls"
res_file  = "experiments/candidate_checkpoints/final_result_$(idx).jls"

res = asymmetric_depth_checkpoint(ng, false, true, 17, 17, ckpt_file, res_file, idx)

@info("Finished index $idx with result: $res")
