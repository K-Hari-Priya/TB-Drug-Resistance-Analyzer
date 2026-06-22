import requests
import pandas as pd
import time

print("Downloading TB AMR labels from BV-BRC...")

antibiotics = ["rifampin", "isoniazid", "ciprofloxacin", 
               "levofloxacin", "moxifloxacin", "ethambutol"]

# Max per antibiotic - 5000 is more than enough!
MAX_PER_ANTIBIOTIC = 5000

all_records = []

for antibiotic in antibiotics:
    print(f"\nDownloading {antibiotic}...")
    offset = 0
    batch_size = 500
    drug_count = 0
    
    while drug_count < MAX_PER_ANTIBIOTIC:
        url = (
            f"https://www.bv-brc.org/api/genome_amr/?"
            f"eq(taxon_id,1773)"
            f"&eq(antibiotic,{antibiotic})"
            f"&limit({batch_size},{offset})"
            f"&select(genome_id,genome_name,antibiotic,resistant_phenotype,evidence)"
        )
        
        try:
            r = requests.get(url, headers={"Accept": "application/json"}, timeout=30)
            if r.status_code != 200:
                break
            
            data = r.json()
            if not data:
                break
                
            all_records.extend(data)
            drug_count += len(data)
            print(f"  {antibiotic}: {drug_count} records")
            
            if len(data) < batch_size:
                break
                
            offset += batch_size
            time.sleep(0.3)
            
        except Exception as e:
            print(f"  Timeout/error, moving on: {e}")
            break
    
    print(f"  ✅ {antibiotic} done: {drug_count} records")
    
    # Save after EVERY antibiotic so we don't lose data!
    df_temp = pd.DataFrame(all_records)
    df_temp.to_csv("bvbrc_amr_labels.csv", index=False)
    print(f"  💾 Saved checkpoint: {len(df_temp)} total records so far")

# Final processing
df = pd.DataFrame(all_records)

drug_to_gene = {
    "rifampin": "rpoB",
    "isoniazid": "katG_inhA",
    "ciprofloxacin": "gyrA",
    "levofloxacin": "gyrA",
    "moxifloxacin": "gyrA",
    "ethambutol": "embB"
}

df['gene'] = df['antibiotic'].map(drug_to_gene)
df['label'] = df['resistant_phenotype'].apply(
    lambda x: 1 if str(x).lower() == 'resistant' else 0
)

clean = df[df['resistant_phenotype'].isin(['Resistant', 'Susceptible'])]
clean.to_csv("bvbrc_amr_clean.csv", index=False)

print(f"\n{'='*50}")
print(f"FINAL SUMMARY")
print(f"{'='*50}")
print(f"Total records: {len(df)}")
print(f"Clean labeled: {len(clean)}")
print(f"\nLabel distribution:")
print(clean['resistant_phenotype'].value_counts())
print(f"\nPer gene:")
for gene in clean['gene'].dropna().unique():
    g = clean[clean['gene']==gene]
    r = len(g[g['label']==1])
    s = len(g[g['label']==0])
    print(f"  {gene}: {r} resistant | {s} susceptible | total {len(g)}")

print("\n✅ Done! Saved bvbrc_amr_labels.csv and bvbrc_amr_clean.csv")
