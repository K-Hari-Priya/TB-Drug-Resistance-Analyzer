from Bio import SeqIO
import pandas as pd

genes = {
    "rpoB": "rpoB_filtered.fasta",
    "katG": "katG_filtered.fasta",
    "inhA": "inhA_filtered.fasta",
    "gyrA": "gyrA_filtered.fasta"
}

all_results = []

for gene_name, fasta_file in genes.items():
    print(f"\nProcessing {gene_name}...")
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    print(f"  Loaded {len(sequences)} sequences")

    for seq in sequences:
        s = str(seq.seq).upper()

        # Feature 1: GC Content
        gc = (s.count('G') + s.count('C')) / len(s) * 100

        # Feature 2: Length
        length = len(s)

        # Feature 3: All 16 dinucleotide (2-mer) frequencies
        kmers = ['AA','AT','AG','AC',
                 'TA','TT','TG','TC',
                 'GA','GT','GG','GC',
                 'CA','CT','CG','CC']
        kmer_freq = {}
        for k in kmers:
            kmer_freq[k] = s.count(k) / len(s)

        row = {
            'id': seq.id,
            'gene': gene_name,       # ← which gene this sequence belongs to
            'gc_content': gc,
            'length': length
        }
        row.update(kmer_freq)
        all_results.append(row)

df = pd.DataFrame(all_results)
df.to_csv("sequence_features_all.csv", index=False)

print(f"\n✅ Done!")
print(f"Total sequences processed: {len(df)}")
print(f"Shape: {df.shape}")
print(df['gene'].value_counts())
