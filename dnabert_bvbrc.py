# Bidirectional Encoder Representations from Transformers
import os
import torch
import pandas as pd
import numpy as np
from Bio import SeqIO
from transformers import AutoTokenizer, AutoModel

print("Loading DNABERT model...")
tokenizer = AutoTokenizer.from_pretrained("zhihan1996/DNA_bert_6", trust_remote_code=True)
model = AutoModel.from_pretrained("zhihan1996/DNA_bert_6", trust_remote_code=True)
model.eval()

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = model.to(device)
print(f"Using device: {device}")

def seq_to_kmers(seq, k=6):
    seq = seq.upper().replace('N', 'A')
    return " ".join([seq[i:i+k] for i in range(len(seq) - k + 1)])

def get_embedding(seq, max_len=512):
    # Use middle portion if too long
    if len(seq) > max_len * 6:
        mid = len(seq) // 2
        seq = seq[mid - max_len*3 : mid + max_len*3]
    
    kmer_seq = seq_to_kmers(seq)
    tokens = tokenizer(kmer_seq, return_tensors="pt",
                       max_length=512, truncation=True,
                       padding="max_length")
    tokens = {k: v.to(device) for k, v in tokens.items()}
    
    with torch.no_grad():
        output = model(**tokens)
    
    # CLS token embedding
    embedding = output.last_hidden_state[:, 0, :].squeeze().cpu().numpy()
    return embedding

seq_folder = "bvbrc_sequences"
files = [f for f in os.listdir(seq_folder) if f.endswith(".fasta")]
print(f"Total files to process: {len(files)}")

results = []
failed = 0

for i, fname in enumerate(files):
    genome_id = fname.replace(".fasta", "")
    filepath = os.path.join(seq_folder, fname)
    
    try:
        records = list(SeqIO.parse(filepath, "fasta"))
        if not records:
            failed += 1
            continue
        
        # Use concatenated sequence (cap at reasonable length)
        full_seq = "".join([str(r.seq).upper() for r in records])
        if len(full_seq) < 100:
            failed += 1
            continue
        
        emb = get_embedding(full_seq)
        row = {"genome_id": genome_id}
        for j, val in enumerate(emb):
            row[f"bert_{j}"] = val
        results.append(row)
        
    except Exception as e:
        failed += 1
        continue
    
    if (i + 1) % 100 == 0:
        print(f"  Progress: {i+1}/{len(files)} | Done: {len(results)} | Failed: {failed}")

df = pd.DataFrame(results)
df.to_csv("dnabert_bvbrc.csv", index=False)

print(f"\n✅ Done!")
print(f"Embeddings generated: {len(df)}")
print(f"Failed: {failed}")
print(f"Shape: {df.shape}")
