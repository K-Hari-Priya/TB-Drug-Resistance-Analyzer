from Bio import SeqIO

genes = ["rpoB", "katG", "inhA", "gyrA"]

for gene in genes:
    all_seqs = []
    seen_ids = set()
    
    for version in ["sensitive", "sensitive2"]:
        fname = f"{gene}_{version}.fasta"
        try:
            seqs = list(SeqIO.parse(fname, "fasta"))
            for s in seqs:
                if s.id not in seen_ids:
                    all_seqs.append(s)
                    seen_ids.add(s.id)
            print(f"  {fname}: {len(seqs)} sequences")
        except FileNotFoundError:
            print(f"  {fname}: not found, skipping")
    
    # Save merged
    with open(f"{gene}_sensitive_all.fasta", "w") as f:
        for s in all_seqs:
            f.write(f">{s.id}\n{str(s.seq)}\n")
    
    print(f"✅ {gene}_sensitive_all.fasta: {len(all_seqs)} total unique sequences\n")
