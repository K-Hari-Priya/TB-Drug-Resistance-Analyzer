from Bio import Entrez, SeqIO
import time

Entrez.email = "kharipriya1002@gmail.com"

# H37Rv reference gene accession numbers (standard reference strain)
references = {
    "rpoB": "CCP44182",   # rpoB from H37Rv
    "katG": "CCP43797",   # katG from H37Rv  
    "inhA": "CCP43070",   # inhA from H37Rv
    "gyrA": "CCP45384"    # gyrA from H37Rv
}

for gene, accession in references.items():
    print(f"Downloading {gene} reference ({accession})...")
    
    try:
        handle = Entrez.efetch(db="protein", id=accession,
                               rettype="fasta", retmode="text")
        record = SeqIO.read(handle, "fasta")
        handle.close()
        
        with open(f"{gene}_reference.fasta", "w") as f:
            f.write(f">{record.id} {record.description}\n{str(record.seq)}\n")
        
        print(f"  ✅ Saved {gene}_reference.fasta ({len(record.seq)} aa)")
    except Exception as e:
        print(f"  ❌ Failed: {e}")
    
    time.sleep(1)

print("\nAll references downloaded!")
