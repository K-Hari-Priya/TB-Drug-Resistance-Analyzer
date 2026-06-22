from Bio import SeqIO

# Expected gene lengths (approximate)
gene_lengths = {
    "rpoB": (300, 4000),    # rpoB gene ~3534 bp
    "katG": (300, 2500),    # katG gene ~2223 bp
    "inhA": (100, 1200),    # inhA gene ~813 bp
    "gyrA": (100, 2800),    # gyrA gene ~2400 bp
}

for gene, (min_len, max_len) in gene_lengths.items():
    input_file = f"{gene}_sensitive_all.fasta"
    output_file = f"{gene}_sensitive_filtered.fasta"
    
    all_seqs = list(SeqIO.parse(input_file, "fasta"))
    
    # Keep only sequences within expected gene length range
    filtered = [s for s in all_seqs 
                if min_len <= len(s.seq) <= max_len]
    
    with open(output_file, "w") as f:
        for s in filtered:
            f.write(f">{s.id}\n{str(s.seq)}\n")
    
    print(f"{gene}:")
    print(f"  Before filter: {len(all_seqs)} sequences")
    print(f"  After filter:  {len(filtered)} sequences")
    print(f"  Removed {len(all_seqs)-len(filtered)} whole-genome sequences")
    print(f"  Saved to {output_file}\n")
