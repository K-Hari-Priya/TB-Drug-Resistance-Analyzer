import pandas as pd

seq_df = pd.read_csv("sequence_features_all.csv")
bert_df = pd.read_csv("dnabert_all.csv")

# bert_df already has 'gene' column, drop it before merging to avoid duplicate
bert_df = bert_df.drop(columns=['gene'])

final_df = pd.merge(seq_df, bert_df, on='id')
final_df.to_csv("final_features_all.csv", index=False)

print(f"✅ Combined shape: {final_df.shape}")
print(f"  → {final_df.shape[0]} sequences")
print(f"  → {final_df.shape[1]} features")
print(f"\nPer gene:")
print(final_df['gene'].value_counts())
