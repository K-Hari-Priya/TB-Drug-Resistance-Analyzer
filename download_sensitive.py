from Bio import Entrez, SeqIO
import time

Entrez.email = "kharipriya1002@gmail.com"

# Search for drug-SENSITIVE strains
# H37Rv is the standard drug-sensitive reference strain
# We search for wild-type sequences WITHOUT resistance mutations

genes = {
    "rpoB": 'rpoB[gene] AND Mycobacterium tuberculosis[organism] AND "wild type"[All Fields]',
    "katG": 'katG[gene] AND Mycobacterium tuberculosis[organism] AND "wild type"[All Fields]',
    "inhA": 'inhA[gene] AND Mycobacterium tuberculosis[organism] AND "wild type"[All Fields]',
    "gyrA": 'gyrA[gene] AND Mycobacterium tuberculosis[organism] AND "wild type"[All Fields]'
}

for gene_name, query in genes.items():
    print(f"\nSearching sensitive sequences for {gene_name}...")
    
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=600)
    record = Entrez.read(handle)
    handle.close()
    
    ids = record["IdList"]
    print(f"  Found {len(ids)} sequences")
    
    if len(ids) == 0:
        print(f"  Skipping {gene_name} - no results")
        continue
    
    # Download them
    fetch_handle = Entrez.efetch(db="nucleotide", id=ids,
                                  rettype="fasta", retmode="text")
    with open(f"{gene_name}_sensitive.fasta", "w") as f:
        f.write(fetch_handle.read())
    fetch_handle.close()
    
    # Count
    seqs = list(SeqIO.parse(f"{gene_name}_sensitive.fasta", "fasta"))
    print(f"  Saved {len(seqs)} sequences to {gene_name}_sensitive.fasta")
    
    time.sleep(1)  # be nice to NCBI

print("\n✅ Done downloading sensitive sequences!")
