import pandas as pd

print("Loading files...")
seq_features = pd.read_csv("bvbrc_seq_features.csv")
dnabert = pd.read_csv("dnabert_bvbrc.csv")
labels = pd.read_csv("bvbrc_amr_labels.csv")

print(f"Seq features shape: {seq_features.shape}")
print(f"DNABERT shape:       {dnabert.shape}")
print(f"Labels shape:        {labels.shape}")

# Merge seq features + dnabert on genome_id
merged = pd.merge(seq_features, dnabert, on="genome_id", how="inner")
print(f"\nAfter merging features: {merged.shape}")

# Merge with labels
# labels has genome_id + gene + label columns
final = pd.merge(merged, labels[["genome_id", "gene", "antibiotic", "resistant_phenotype", "label"]], 
                 on="genome_id", how="inner")
print(f"After merging labels:   {final.shape}")

print(f"\nLabel distribution:")
print(final["label"].value_counts())
print(f"\nPer gene:")
print(final.groupby("gene")["label"].value_counts())

final.to_csv("final_bvbrc_features.csv", index=False)
print(f"\n✅ Saved: final_bvbrc_features.csv")
print(f"Final shape: {final.shape}")
print(final[["genome_id", "gene", "label", "gc_content", "seq_length"]].head(5))
