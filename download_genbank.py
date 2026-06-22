from Bio import Entrez, SeqIO
import time

Entrez.email = "kharipriya1002@gmail.com"

genes = {
    "rpoB": "rpoB[gene] AND Mycobacterium tuberculosis[organism]",
    "katG": "katG[gene] AND Mycobacterium tuberculosis[organism]",
    "inhA": "inhA[gene] AND Mycobacterium tuberculosis[organism]",
    "gyrA": "gyrA[gene] AND Mycobacterium tuberculosis[organism]"
}

for gene_name, query in genes.items():
    print(f"\nDownloading {gene_name} in GenBank format...")
    
    # Search
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=600)
    record = Entrez.read(handle)
    handle.close()
    ids = record["IdList"]
    print(f"  Found {len(ids)} sequences")
    
    # Download in batches of 50 (genbank format is heavier)
    all_records = []
    batch_size = 50
    
    for i in range(0, len(ids), batch_size):
        batch = ids[i:i+batch_size]
        print(f"  Batch {i//batch_size + 1}/{(len(ids)-1)//batch_size + 1}...")
        try:
            fetch = Entrez.efetch(db="nucleotide", id=batch,
                                   rettype="gb", retmode="text")
            records = list(SeqIO.parse(fetch, "genbank"))
            all_records.extend(records)
            fetch.close()
        except Exception as e:
            print(f"  Batch failed: {e}, skipping...")
        time.sleep(1)
    
    # Save as genbank
    with open(f"{gene_name}.gb", "w") as f:
        SeqIO.write(all_records, f, "genbank")
    
    print(f"  ✅ Saved {len(all_records)} records to {gene_name}.gb")

print("\n✅ All done!")
