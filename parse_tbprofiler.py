# reads every JSON and converts it into a flat row of numbers your ML model can use.
import json
import os
import pandas as pd

results_dir = "tbprofiler_results/results"
all_results = []

json_files = [f for f in os.listdir(results_dir) if f.endswith('.json')]
print(f"Found {len(json_files)} TB-Profiler results")

for fname in json_files:
    genome_id = fname.replace('.results.json', '')
    
    with open(f"{results_dir}/{fname}") as f:
        data = json.load(f)
    
    row = {'genome_id': genome_id}
    
    # Drug resistance predictions
    drugs = ['rifampicin', 'isoniazid', 'ethambutol',
             'moxifloxacin', 'levofloxacin', 'streptomycin',
             'amikacin', 'kanamycin', 'capreomycin']
    
    for drug in drugs:
        row[f'resistant_{drug}'] = 0
    
    # Parse resistance variants
    mutations_found = []
    for var in data.get('dr_variants', []):
        gene = var.get('gene', '')
        change = var.get('change', '')
        mutations_found.append(f"{gene}_{change}")
        
        # Mark drug resistant
        for drug in var.get('drugs', []):
            drug_name = drug.get('drug', '').lower().replace('-', '_')
            col = f'resistant_{drug_name}'
            if col in row:
                row[col] = 1
    
    row['mutations'] = ';'.join(mutations_found)
    row['total_mutations'] = len(mutations_found)
    row['tb_profiler_resistance'] = data.get('drtype', 'Susceptible')
    row['lineage'] = data.get('main_lin', 'unknown')
    
    all_results.append(row)

df = pd.DataFrame(all_results)
df.to_csv("tbprofiler_features.csv", index=False)

print(f"\nShape: {df.shape}")
print(f"\nResistance summary:")
print(df['tb_profiler_resistance'].value_counts())
print(f"\nMutations found:")
all_muts = []
for m in df['mutations']:
    if m:
        all_muts.extend(m.split(';'))
from collections import Counter
for mut, cnt in Counter(all_muts).most_common(10):
    print(f"  {mut}: {cnt}")
print("\n✅ Saved tbprofiler_features.csv")
