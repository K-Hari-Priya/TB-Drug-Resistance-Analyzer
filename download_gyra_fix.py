from Bio import Entrez, SeqIO
import time

Entrez.email = "kharipriya1002@gmail.com"

print("Downloading gyrA sensitive sequences in batches...")

handle = Entrez.esearch(db="nucleotide", 
                         term='gyrA[gene] AND Mycobacterium tuberculosis[organism] AND H37Rv[All Fields]',
                         retmax=600)
record = Entrez.read(handle)
handle.close()

ids = record["IdList"]
print(f"Found {len(ids)} sequences")

# Download in small batches of 50
batch_size = 50
all_seqs = []

for i in range(0, len(ids), batch_size):
    batch = ids[i:i+batch_size]
    print(f"  Downloading batch {i//batch_size + 1}...")
    
    try:
        fetch_handle = Entrez.efetch(db="nucleotide", id=batch,
                                      rettype="fasta", retmode="text")
        batch_seqs = list(SeqIO.parse(fetch_handle, "fasta"))
        all_seqs.extend(batch_seqs)
        fetch_handle.close()
        print(f"    Got {len(batch_seqs)} sequences")
    except Exception as e:
        print(f"    Batch failed: {e}, skipping...")
    
    time.sleep(1)

# Save
with open("gyrA_sensitive2.fasta", "w") as f:
    for seq in all_seqs:
        f.write(f">{seq.id} {seq.description}\n{str(seq.seq)}\n")

print(f"\n✅ Saved {len(all_seqs)} gyrA sensitive sequences!")
