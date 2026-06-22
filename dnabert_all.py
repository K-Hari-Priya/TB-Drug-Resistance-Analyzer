from transformers import AutoTokenizer, AutoModel
import torch
from Bio import SeqIO
import numpy as np
import pandas as pd

print("Loading DNABERT model...")
tokenizer = AutoTokenizer.from_pretrained("zhihan1996/DNA_bert_6", trust_remote_code=True)
model = AutoModel.from_pretrained("zhihan1996/DNA_bert_6", trust_remote_code=True)
model.eval()
print("Model loaded! ✅")

genes = {
    "rpoB": "rpoB_filtered.fasta",
    "katG": "katG_filtered.fasta",
    "inhA": "inhA_filtered.fasta",
    "gyrA": "gyrA_filtered.fasta"
}

all_embeddings = []
all_ids = []
all_genes = []

for gene_name, fasta_file in genes.items():
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    print(f"\nProcessing {gene_name} ({len(sequences)} sequences)...")

    for i, seq in enumerate(sequences):
        s = str(seq.seq).upper()

        # Convert to 6-mers
        kmers = [s[j:j+6] for j in range(len(s)-5)]
        kmer_sentence = " ".join(kmers)

        tokens = tokenizer(kmer_sentence, return_tensors="pt",
                          max_length=512, truncation=True, padding=True)

        with torch.no_grad():
            output = model(**tokens)

        embedding = output.last_hidden_state[:, 0, :].squeeze().numpy()
        all_embeddings.append(embedding)
        all_ids.append(seq.id)
        all_genes.append(gene_name)

        if (i+1) % 50 == 0:
            print(f"  {gene_name}: {i+1}/{len(sequences)} done")

    print(f"  {gene_name} complete ✅")

# Save
embeddings_array = np.array(all_embeddings)
cols = [f"BERT_{i}" for i in range(768)]
df = pd.DataFrame(embeddings_array, columns=cols)
df.insert(0, 'gene', all_genes)
df.insert(0, 'id', all_ids)
df.to_csv("dnabert_all.csv", index=False)
print(f"\n✅ All done! Shape: {df.shape}")
print("Saved to dnabert_all.csv")
