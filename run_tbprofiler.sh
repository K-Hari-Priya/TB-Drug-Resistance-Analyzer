#!/bin/bash
mkdir -p tbprofiler_results

complete_genomes=(
"1773.247" "1773.26999" "1773.27069" "1773.30617" "1773.43937"
)

# Get all complete genomes (>=4MB)
for fasta_file in bvbrc_sequences/*.fasta; do
    size=$(wc -c < "$fasta_file")
    if [ "$size" -gt 4000000 ]; then
        genome_id=$(basename "$fasta_file" .fasta)
        echo "Processing $genome_id (size: $size bytes)..."
        tb-profiler profile \
            --fasta "$fasta_file" \
            --prefix "$genome_id" \
            --dir tbprofiler_results \
            --txt
        echo "Done: $genome_id"
    fi
done

echo "All done!"
