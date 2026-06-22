from Bio import Entrez, SeqIO
import time

Entrez.email = "kharipriya1002@gmail.com"

# Broader search - just get H37Rv and drug-sensitive strains
genes = {
    "rpoB": 'rpoB[gene] AND Mycobacterium tuberculosis[organism] AND H37Rv[All Fields]',
    "katG": 'katG[gene] AND Mycobacterium tuberculosis[organism] AND H37Rv[All Fields]',
    "inhA": 'inhA[gene] AND Mycobacterium tuberculosis[organism] AND H37Rv[All Fields]',
    "gyrA": 'gyrA[gene] AND Mycobacterium tuberculosis[organism] AND H37Rv[All Fields]'
}

for gene_name, query in genes.items():
    print(f"\nSearching {gene_name}...")
    
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=600)
    record = Entrez.read(handle)
    handle.close()
    
    ids = record["IdList"]
    print(f"  Found {len(ids)} sequences")
    
    if len(ids) == 0:
        print(f"  No results for {gene_name}")
        continue
    
    fetch_handle = Entrez.efetch(db="nucleotide", id=ids,
                                  rettype="fasta", retmode="text")
    with open(f"{gene_name}_sensitive2.fasta", "w") as f:
        f.write(fetch_handle.read())
    fetch_handle.close()
    
    seqs = list(SeqIO.parse(f"{gene_name}_sensitive2.fasta", "fasta"))
    print(f"  Saved {len(seqs)} to {gene_name}_sensitive2.fasta")
    time.sleep(1)

print("\n✅ Done!")
