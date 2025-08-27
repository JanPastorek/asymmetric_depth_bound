for i in {1..173}; do
  subjulia.sh \
    -i experiments/candidate_checker_hpcFast_clara_memoryLow2.jl \
    -c 32 \
    -m 710 \
    -f $i \
    -J "g_$i" 
done