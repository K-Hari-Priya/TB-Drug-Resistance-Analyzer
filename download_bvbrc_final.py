import requests
import pandas as pd
import time

print("Downloading TB AMR labels from BV-BRC...")

# Our 4 genes target these antibiotics:
# rpoB → rifampin
# katG/inhA → isoniazid  
# gyrA → fluoroquinolones (ciprofloxacin/levofloxacin)

antibiotics = ["rifampin", "isoniazid", "ciprofloxacin", 
               "levofloxacin", "moxifloxacin", "ethambutol"]

all_records = []

for antibiotic in antibiotics:
    print(f"\nDownloading {antibiotic}...")
    offset = 0
    batch_size = 500
    
    while True:
        url = (
            f"https://www.bv-brc.org/api/genome_amr/?"
            f"eq(taxon_id,1773)"
            f"&eq(antibiotic,{antibiotic})"
            f"&limit({batch_size},{offset})"
            f"&select(genome_id,genome_name,antibiotic,"
            f"resistant_phenotype,evidence,laboratory_typing_method)"
        )
        
        headers = {"Accept": "application/json"}
        
        try:
            r = requests.get(url, headers=headers, timeout=30)
            if r.status_code != 200:
                print(f"  Error {r.status_code}, stopping")
                break
            
            data = r.json()
            if not data:
                break
                
            all_records.extend(data)
            print(f"  Got {len(data)} records (total so far: {len(all_records)})")
            
            if len(data) < batch_size:
                break
                
            offset += batch_size
            time.sleep(0.5)
            
        except Exception as e:
            print(f"  Error: {e}")
            break

# Convert to dataframe
df = pd.DataFrame(all_records)
print(f"\n{'='*50}")
print(f"TOTAL DOWNLOADED: {len(df)} records")
print(f"\nAntibiotic distribution:")
print(df['antibiotic'].value_counts())
print(f"\nResistant phenotype distribution:")
print(df['resistant_phenotype'].value_counts())
print(f"\nEvidence types:")
print(df['evidence'].value_counts())

# Map antibiotics to genes
drug_to_gene = {
    "rifampin": "rpoB",
    "isoniazid": "katG_inhA",
    "ciprofloxacin": "gyrA",
    "levofloxacin": "gyrA",
    "moxifloxacin": "gyrA",
    "ethambutol": "embB"
}

df['gene'] = df['antibiotic'].map(drug_to_gene)

# Create binary label: Resistant=1, Susceptible=0
df['label'] = df['resistant_phenotype'].apply(
    lambda x: 1 if str(x).lower() == 'resistant' else 0
)

# Save everything
df.to_csv("bvbrc_amr_labels.csv", index=False)

# Save only Resistant and Susceptible (drop intermediate etc)
clean = df[df['resistant_phenotype'].isin(['Resistant', 'Susceptible'])]
clean.to_csv("bvbrc_amr_clean.csv", index=False)

print(f"\nClean labeled records: {len(clean)}")
print(f"\nPer gene:")
for gene in clean['gene'].unique():
    g = clean[clean['gene']==gene]
    r = len(g[g['label']==1])
    s = len(g[g['label']==0])
    print(f"  {gene}: {r} resistant | {s} susceptible | total {len(g)}")

print("\n✅ Saved bvbrc_amr_labels.csv and bvbrc_amr_clean.csv")
