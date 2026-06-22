from Bio import SeqIO
import pandas as pd
import os

print("Extracting sequence features from BV-BRC sequences...")

seq_folder = "bvbrc_sequences"
all_results = []

files = os.listdir(seq_folder)
print(f"Total files: {len(files)}")

for i, fname in enumerate(files):
    if not fname.endswith(".fasta"):
        continue
    
    genome_id = fname.replace(".fasta", "")
    filepath = os.path.join(seq_folder, fname)
    
    try:
        records = list(SeqIO.parse(filepath, "fasta"))
        if not records:
            continue
        
        # Use first record (some genomes have multiple contigs)
        # Concatenate all contigs into one sequence
        full_seq = "".join([str(r.seq).upper() for r in records])
        
        if len(full_seq) < 100:
            continue
        
        # Feature 1: GC Content
        gc = (full_seq.count('G') + full_seq.count('C')) / len(full_seq) * 100
        
        # Feature 2: Length
        length = len(full_seq)
        
        # Feature 3: 2-mer frequencies
        kmers = ['AA','AT','AG','AC',
                 'TA','TT','TG','TC',
                 'GA','GT','GG','GC',
                 'CA','CT','CG','CC']
        
        kmer_freq = {}
        for k in kmers:
            kmer_freq[k] = full_seq.count(k) / len(full_seq)
        
        row = {
            'genome_id': genome_id,
            'gc_content': gc,
            'seq_length': length
        }
        row.update(kmer_freq)
        all_results.append(row)
        
    except Exception as e:
        continue
    
    if (i+1) % 200 == 0:
        print(f"  Processed {i+1}/{len(files)}...")

df = pd.DataFrame(all_results)
df.to_csv("bvbrc_seq_features.csv", index=False)

print(f"\n✅ Done!")
print(f"Sequences processed: {len(df)}")
print(f"Features per sequence: {df.shape[1]}")
print(df.head(3))
