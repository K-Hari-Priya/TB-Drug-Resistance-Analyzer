import requests
import pandas as pd
import time
from Bio import SeqIO
import os

# Load our labeled data
df = pd.read_csv("bvbrc_amr_clean.csv")
print(f"Total labeled records: {len(df)}")

# Get unique genome IDs (one genome can have multiple drug labels)
unique_genomes = df['genome_id'].unique()
print(f"Unique genomes: {len(unique_genomes)}")

# We don't need ALL genomes - let's take a balanced sample
# 500 resistant + 500 susceptible per gene = manageable size

sampled_ids = []

for gene in df['gene'].dropna().unique():
    g = df[df['gene'] == gene]
    resistant = g[g['label'] == 1]['genome_id'].unique()
    susceptible = g[g['label'] == 0]['genome_id'].unique()
    
    # Take up to 300 of each
    n = min(300, len(resistant), len(susceptible))
    
    sampled_ids.extend(resistant[:n].tolist())
    sampled_ids.extend(susceptible[:n].tolist())
    
    print(f"  {gene}: {n} resistant + {n} susceptible sampled")

# Remove duplicates
sampled_ids = list(set(sampled_ids))
print(f"\nTotal unique genomes to download: {len(sampled_ids)}")

# Save the sampled labels for these genomes
sampled_df = df[df['genome_id'].isin(sampled_ids)]
sampled_df.to_csv("bvbrc_sampled_labels.csv", index=False)
print(f"Saved sampled labels: {len(sampled_df)} records")

# Now download sequences from BV-BRC
# BV-BRC has a sequence download API
print("\nDownloading sequences...")

os.makedirs("bvbrc_sequences", exist_ok=True)

downloaded = 0
failed = 0

for i, genome_id in enumerate(sampled_ids):
    outfile = f"bvbrc_sequences/{genome_id}.fasta"
    
    # Skip if already downloaded
    if os.path.exists(outfile):
        downloaded += 1
        continue
    
    url = (f"https://www.bv-brc.org/api/genome_sequence/"
           f"?eq(genome_id,{genome_id})"
           f"&select(genome_id,accession,sequence)"
           f"&limit(1)")
    
    try:
        r = requests.get(url, 
                        headers={"Accept": "application/json"},
                        timeout=20)
        
        if r.status_code == 200:
            data = r.json()
            if data and 'sequence' in data[0]:
                seq = data[0]['sequence']
                acc = data[0].get('accession', genome_id)
                
                with open(outfile, 'w') as f:
                    f.write(f">{genome_id}|{acc}\n{seq}\n")
                downloaded += 1
            else:
                failed += 1
        else:
            failed += 1
            
    except Exception as e:
        failed += 1
    
    if (i+1) % 50 == 0:
        print(f"  Progress: {i+1}/{len(sampled_ids)} | "
              f"Downloaded: {downloaded} | Failed: {failed}")
    
    time.sleep(0.2)

print(f"\n✅ Done!")
print(f"Downloaded: {downloaded}")
print(f"Failed: {failed}")
print(f"Sequences saved in: bvbrc_sequences/")
