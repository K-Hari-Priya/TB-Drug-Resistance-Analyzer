import requests
import pandas as pd
import os
import time

complete = pd.read_csv('complete_labeled_genomes.csv')
complete['genome_id'] = complete['genome_id'].astype(str)
print(f"Total complete+labeled genomes: {len(complete)}")

# Check which ones we already have
already_have = []
need_download = []

for gid in complete['genome_id']:
    fpath = f"bvbrc_sequences/{gid}.fasta"
    if os.path.exists(fpath):
        # Check if it's actually complete (>4MB)
        size = os.path.getsize(fpath)
        if size > 4000000:
            already_have.append(gid)
        else:
            need_download.append(gid)
    else:
        need_download.append(gid)

print(f"Already have complete: {len(already_have)}")
print(f"Need to download: {len(need_download)}")

# Download missing ones
failed = 0
downloaded = 0

for i, genome_id in enumerate(need_download):
    outfile = f"bvbrc_sequences/{genome_id}.fasta"
    
    url = (f"https://www.bv-brc.org/api/genome_sequence/"
           f"?eq(genome_id,{genome_id})"
           f"&select(genome_id,accession,sequence)"
           f"&limit(10)")
    
    try:
        r = requests.get(url,
                        headers={"Accept": "application/json"},
                        timeout=30)
        
        if r.status_code == 200:
            data = r.json()
            if data:
                # Concatenate all contigs
                with open(outfile, 'w') as f:
                    for contig in data:
                        if 'sequence' in contig:
                            acc = contig.get('accession', genome_id)
                            f.write(f">{genome_id}|{acc}\n")
                            f.write(f"{contig['sequence']}\n")
                downloaded += 1
            else:
                failed += 1
        else:
            failed += 1
            
    except Exception as e:
        print(f"  Error {genome_id}: {e}")
        failed += 1
    
    if (i+1) % 10 == 0:
        print(f"  Progress: {i+1}/{len(need_download)} | "
              f"Downloaded: {downloaded} | Failed: {failed}")
    
    time.sleep(0.3)

print(f"\n✅ Done!")
print(f"Downloaded: {downloaded}")
print(f"Failed: {failed}")

# Verify sizes
print(f"\nVerifying downloaded files...")
complete_ok = 0
for gid in complete['genome_id']:
    fpath = f"bvbrc_sequences/{gid}.fasta"
    if os.path.exists(fpath):
        size = os.path.getsize(fpath)
        if size > 1000000:  # at least 1MB
            complete_ok += 1

print(f"Usable genomes (>1MB): {complete_ok}")
