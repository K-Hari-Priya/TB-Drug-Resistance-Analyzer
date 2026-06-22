from Bio import SeqIO
import pandas as pd

# Expected gene lengths (nucleotide level)
gene_length_ranges = {
    "rpoB": (200, 5000),    # full rpoB ~3534 bp
    "katG": (200, 3000),    # full katG ~2223 bp  
    "inhA": (200, 1500),    # full inhA ~813 bp
    "gyrA": (200, 3000),    # full gyrA ~2400 bp
}

# Known resistance codons at DNA level
# These are the actual mutant codons found in resistant strains
# For each gene: {wild_type_codon: [resistant_codons]}

RESISTANCE_CODONS = {
    "rpoB": {
        # Ser531 (TCG) → Leu (TTG/CTG) most common mutation!
        "TCG": ["TTG", "CTG", "CCG", "ACG", "TGG", "TAG", "TCA", "TCT"],
        # His526 (CAC) → Tyr(TAC), Asp(GAC), Arg(CGC), Leu(CTC)
        "CAC": ["TAC", "GAC", "CGC", "CTC", "AAC", "CCC", "CAA", "CAG"],
        # Asp516 (GAC) → Val(GTC), Tyr(TAC), Gly(GGC)
        "GAC": ["GTC", "TAC", "GGC", "AAC", "TTC"],
    },
    "katG": {
        # Ser315 (AGC) → Thr(ACC) most common!
        "AGC": ["ACC", "ATC", "AAC", "CGC", "GGC", "TGC"],
        # Also written as AGC→ACA, AGC→ACT
        "TCG": ["ACG", "TTG"],
    },
    "inhA": {
        # Ile21 (ATC) → Val(GTC) or Thr(ACC)
        "ATC": ["GTC", "ACC"],
        # Ser94 (TCG) → Ala(GCG)
        "TCG": ["GCG", "ACG"],
    },
    "gyrA": {
        # Asp94 (GAC) → Gly(GGC), Ala(GCC), Asn(AAC) most common!
        "GAC": ["GGC", "GCC", "AAC", "TAC", "TGC", "CAC"],
        # Ala90 (GCG) → Val(GTG)
        "GCG": ["GTG", "TTG"],
    }
}

def find_resistance_mutations(dna_seq, gene_name):
    """
    Scan DNA sequence for known resistance-associated codons
    Uses sliding window to find codons anywhere in sequence
    """
    dna = dna_seq.upper().replace("-", "")
    mutations_found = []
    
    resistance_map = RESISTANCE_CODONS.get(gene_name, {})
    
    # Scan all 3 reading frames
    for frame in range(3):
        for i in range(frame, len(dna)-2, 3):
            codon = dna[i:i+3]
            if codon in resistance_map:
                resistant_codons = resistance_map[codon]
                # Check nearby codons (within 10 positions) for resistant variants
                window_start = max(0, i-30)
                window_end = min(len(dna), i+30)
                window = dna[window_start:window_end]
                
                for res_codon in resistant_codons:
                    if res_codon in window:
                        mutations_found.append(f"{codon}→{res_codon}")
    
    return list(set(mutations_found))  # remove duplicates

all_results = []

for gene_name, (min_len, max_len) in gene_length_ranges.items():
    print(f"\nProcessing {gene_name}...")
    
    sequences = list(SeqIO.parse(f"{gene_name}_filtered.fasta", "fasta"))
    
    # Filter by length first
    valid_seqs = [s for s in sequences if min_len <= len(s.seq) <= max_len]
    removed = len(sequences) - len(valid_seqs)
    
    print(f"  Total: {len(sequences)} | Valid length: {len(valid_seqs)} | Removed: {removed}")
    
    resistant = 0
    sensitive = 0
    
    for seq in valid_seqs:
        mutations = find_resistance_mutations(str(seq.seq), gene_name)
        label = 1 if mutations else 0
        
        if label == 1:
            resistant += 1
        else:
            sensitive += 1
        
        all_results.append({
            'id': seq.id,
            'gene': gene_name,
            'label': label,
            'mutations': ";".join(mutations) if mutations else "none",
            'seq_length': len(seq.seq)
        })
    
    print(f"  Resistant (label=1): {resistant}")
    print(f"  Sensitive (label=0): {sensitive}")

df = pd.DataFrame(all_results)
df.to_csv("labels.csv", index=False)

print(f"\n{'='*50}")
print(f"FINAL SUMMARY")
print(f"{'='*50}")
print(f"Total labeled: {len(df)}")
print(f"\nLabel distribution:")
print(df['label'].value_counts())
print(f"\nPer gene breakdown:")
for gene in gene_length_ranges.keys():
    g = df[df['gene']==gene]
    r = len(g[g['label']==1])
    s = len(g[g['label']==0])
    print(f"  {gene:6s}: {r:4d} resistant | {s:4d} sensitive | total {len(g)}")

print("\n✅ Saved to labels.csv")
