from Bio import SeqIO
import pandas as pd

# Keywords that indicate RESISTANT in the notes/annotations
RESISTANT_KEYWORDS = [
    "resistant", "resistance", "MDR", "XDR", "multi-drug resistant",
    "multidrug resistant", "rifampicin resistant", "isoniazid resistant",
    "drug resistant", "rifampin resistant"
]

# Keywords that indicate SENSITIVE
SENSITIVE_KEYWORDS = [
    "susceptible", "sensitive", "drug sensitive", "drug susceptible",
    "H37Rv", "wild type", "wildtype", "wild-type"
]

def get_label_from_record(record):
    """Extract resistance label from GenBank record annotations"""
    
    # Collect all text from the record to search through
    text_to_search = []
    
    # Check description
    text_to_search.append(record.description.lower())
    
    # Check all features
    for feat in record.features:
        for key, values in feat.qualifiers.items():
            for val in values:
                text_to_search.append(val.lower())
    
    # Check annotations
    for key, val in record.annotations.items():
        text_to_search.append(str(val).lower())
    
    full_text = " ".join(text_to_search)
    
    # Check for resistant keywords
    for kw in RESISTANT_KEYWORDS:
        if kw.lower() in full_text:
            return 1, kw  # Resistant
    
    # Check for sensitive keywords
    for kw in SENSITIVE_KEYWORDS:
        if kw.lower() in full_text:
            return 0, kw  # Sensitive
    
    # Can't determine
    return -1, "unknown"

genes = ["rpoB", "katG", "inhA", "gyrA"]
all_results = []

for gene_name in genes:
    print(f"\nProcessing {gene_name}.gb ...")
    
    records = list(SeqIO.parse(f"{gene_name}.gb", "genbank"))
    print(f"  Total records: {len(records)}")
    
    resistant = 0
    sensitive = 0
    unknown = 0
    
    for rec in records:
        label, reason = get_label_from_record(rec)
        seq_len = len(rec.seq)
        
        if label == 1:
            resistant += 1
        elif label == 0:
            sensitive += 1
        else:
            unknown += 1
        
        all_results.append({
            'id': rec.id,
            'gene': gene_name,
            'label': label,
            'reason': reason,
            'seq_length': seq_len
        })
    
    print(f"  Resistant (1): {resistant}")
    print(f"  Sensitive (0): {sensitive}")
    print(f"  Unknown  (-1): {unknown}")

df = pd.DataFrame(all_results)

print(f"\n{'='*50}")
print(f"FULL SUMMARY")
print(f"{'='*50}")
print(f"Total: {len(df)}")
print(f"\nLabel counts:")
print(df['label'].value_counts())

print(f"\nPer gene:")
for gene in genes:
    g = df[df['gene']==gene]
    r = len(g[g['label']==1])
    s = len(g[g['label']==0])
    u = len(g[g['label']==-1])
    print(f"  {gene}: {r} resistant | {s} sensitive | {u} unknown")

# Save all
df.to_csv("labels_genbank.csv", index=False)

# Save only labeled (drop unknowns)
labeled = df[df['label'] != -1]
labeled.to_csv("labels_final.csv", index=False)
print(f"\nWith unknowns dropped: {len(labeled)} sequences")
print(f"✅ Saved labels_genbank.csv (all) and labels_final.csv (labeled only)")
