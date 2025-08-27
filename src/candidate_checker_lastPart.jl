idx = 12

function check_duplicates(sorted_filename::String)
    duplicates = UInt64[]
    prev = nothing
    count = 0
    open(sorted_filename, "r") do io
        @inbounds for line in eachline(io)
            count += 1
            h = parse(UInt64, strip(line))
            if prev == h
                push!(duplicates, h)
            end
            prev = h
        end
    end
    return duplicates, count
end

function check_duplicates_unix(filename::String)
    # Count total number of lines
    total_lines = countlines(filename)

    # Run `uniq -d` and collect output lines
    cmd = `uniq -d $filename`
    duplicates = readlines(cmd)  # each line is a duplicate

    # Convert to UInt64
    duplicates = parse.(UInt64, strip.(duplicates))

    return duplicates, total_lines
end

sort_input = joinpath("experiments", "candidate_checkpoints",
                              "hash_batches_$(idx)_batch_*.txt")
sorted_output = joinpath("experiments", "candidate_checkpoints",
                            "sorted_hashes_$(idx).txt")
cmd_str = "sort -n -m $sort_input -o $sorted_output"
mkpath(dirname(sorted_output)) 
open(sorted_output, "w") do io
end
try
    run(`bash -c $cmd_str`)
catch e
    println("Error during sort command: ", e)
    # Optionally, rethrow(e) or handle the error accordingly
end

dups, n = check_duplicates_unix(joinpath("experiments", "candidate_checkpoints",
                                      "sorted_hashes_$(idx).txt"))

println("Duplicates: ", dups)
println("Number of lines: ", n)
