from Bio import SeqIO, pairwise2
from Bio.pairwise2 import format_alignment
import pandas as pd

# Known resistance mutations for each gene
# Format: {position: {mutant_amino_acid: 1}} 
# Position is in the PROTEIN sequence

RESISTANCE_MUTATIONS = {
    "rpoB": {
        516: ["V", "Y", "G", "D"],      # Asp516 → Val/Tyr/Gly/Asp
        526: ["L", "Q", "R", "P", "H"], # His526 → Leu/Gln/Arg/Pro
        531: ["L", "W"],                 # Ser531 → Leu/Trp  ← most common!
        522: ["L"],                      # Ser522 → Leu
        533: ["P"],                      # Leu533 → Pro
    },
    "katG": {
        315: ["T", "N", "I", "R", "S"], # Ser315 → Thr/Asn/Ile/Arg ← most common!
        381: ["G"],                      # Asp381 → Gly
        463: ["L"],                      # Arg463 → Leu
    },
    "inhA": {
        94:  ["A"],                      # Ser94 → Ala
        21:  ["V"],                      # Ile21 → Val
        16:  ["V"],                      # Ile16 → Val
    },
    "gyrA": {
        90:  ["V", "A"],                 # Ala90 → Val
        91:  ["P"],                      # Asp91 → Pro
        94:  ["G", "A", "N", "H", "Y"], # Asp94 → Gly/Ala/Asn ← most common!
    }
}

def translate_dna(dna_seq):
    """Translate DNA to protein, handling incomplete codons"""
    codon_table = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
    }
    protein = ""
    dna_seq = dna_seq.upper().replace("-", "")
    for i in range(0, len(dna_seq) - 2, 3):
        codon = dna_seq[i:i+3]
        aa = codon_table.get(codon, "X")
        if aa == "*":
            break
        protein += aa
    return protein

def check_resistance(protein_seq, gene_name, ref_protein):
    """
    Align query protein to reference and check resistance mutations
    Returns: (label, list of mutations found)
    """
    mutations_found = []
    
    if not protein_seq or len(protein_seq) < 10:
        return 0, []
    
    # Align query to reference protein
    alignments = pairwise2.align.globalms(
        ref_protein, protein_seq,
        2, -1, -5, -0.5,  # match, mismatch, gap open, gap extend
        one_alignment_only=True
    )
    
    if not alignments:
        return 0, []
    
    aligned_ref, aligned_query = alignments[0][0], alignments[0][1]
    
    # Walk through alignment and check mutation positions
    resistance_positions = RESISTANCE_MUTATIONS.get(gene_name, {})
    
    ref_pos = 0  # position in reference (1-indexed for biology)
    for i in range(len(aligned_ref)):
        ref_aa = aligned_ref[i]
        query_aa = aligned_query[i]
        
        if ref_aa != "-":
            ref_pos += 1
        
        # Check if this position is a known resistance position
        if ref_pos in resistance_positions:
            mutant_aas = resistance_positions[ref_pos]
            if query_aa != "-" and query_aa != ref_aa:
                if query_aa in mutant_aas:
                    mutations_found.append(f"{ref_aa}{ref_pos}{query_aa}")
    
    label = 1 if mutations_found else 0
    return label, mutations_found


# ─── MAIN ───
genes = {
    "rpoB": "rpoB_filtered.fasta",
    "katG": "katG_filtered.fasta",
    "inhA": "inhA_filtered.fasta",
    "gyrA": "gyrA_filtered.fasta"
}

all_results = []

for gene_name, fasta_file in genes.items():
    print(f"\nProcessing {gene_name}...")
    
    # Load reference protein
    ref_record = list(SeqIO.parse(f"{gene_name}_reference.fasta", "fasta"))[0]
    ref_protein = str(ref_record.seq)
    print(f"  Reference length: {len(ref_protein)} aa")
    
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    print(f"  Query sequences: {len(sequences)}")
    
    resistant_count = 0
    sensitive_count = 0
    
    for i, seq in enumerate(sequences):
        dna = str(seq.seq).upper()
        
        # Translate DNA to protein
        protein = translate_dna(dna)
        
        # Check for resistance mutations
        label, mutations = check_resistance(protein, gene_name, ref_protein)
        
        if label == 1:
            resistant_count += 1
        else:
            sensitive_count += 1
        
        all_results.append({
            'id': seq.id,
            'gene': gene_name,
            'label': label,
            'mutations': ";".join(mutations) if mutations else "none",
            'protein_length': len(protein)
        })
        
        if (i+1) % 100 == 0:
            print(f"  Processed {i+1}/{len(sequences)}...")
    
    print(f"  ✅ Resistant (label=1): {resistant_count}")
    print(f"  ✅ Sensitive (label=0): {sensitive_count}")

# Save labels
df = pd.DataFrame(all_results)
df.to_csv("labels.csv", index=False)

print(f"\n{'='*50}")
print(f"FINAL LABEL SUMMARY")
print(f"{'='*50}")
print(f"Total sequences: {len(df)}")
print(f"\nOverall distribution:")
print(df['label'].value_counts())
print(f"\nPer gene:")
for gene in genes.keys():
    g = df[df['gene'] == gene]
    r = len(g[g['label']==1])
    s = len(g[g['label']==0])
    print(f"  {gene}: {r} resistant, {s} sensitive")

print(f"\nTop mutations found:")
all_muts = []
for m in df['mutations']:
    if m != "none":
        all_muts.extend(m.split(";"))
from collections import Counter
for mut, count in Counter(all_muts).most_common(10):
    print(f"  {mut}: {count} sequences")

print("\n✅ Saved to labels.csv")
