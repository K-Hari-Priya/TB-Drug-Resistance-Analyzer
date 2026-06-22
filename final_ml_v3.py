import pandas as pd
import numpy as np
import json
import os
from sklearn.model_selection import train_test_split, cross_val_score, StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.metrics import (accuracy_score, f1_score, roc_auc_score,
                              precision_score, recall_score,
                              classification_report)
from sklearn.preprocessing import LabelEncoder
from xgboost import XGBClassifier
import warnings
warnings.filterwarnings('ignore')

# ── STEP 1: Parse ALL TB-Profiler results
print("="*50)
print("STEP 1: Parsing TB-Profiler Results")
print("="*50)

results_dir = 'tbprofiler_results/results'
all_results = []

for fname in os.listdir(results_dir):
    if not fname.endswith('.json') or 'test_genome' in fname:
        continue
    genome_id = fname.replace('.results.json', '')
    with open(f'{results_dir}/{fname}') as f:
        data = json.load(f)
    row = {'genome_id': genome_id}
    drugs = ['rifampicin', 'isoniazid', 'ethambutol', 'moxifloxacin',
             'levofloxacin', 'streptomycin', 'amikacin', 'kanamycin',
             'capreomycin', 'ethionamide', 'pyrazinamide']
    for drug in drugs:
        row[f'mut_{drug}'] = 0
    mutations = []
    for var in data.get('dr_variants', []):
        mutations.append(var.get('change', ''))
        for drug in var.get('drugs', []):
            col = f"mut_{drug.get('drug','').lower().replace('-','_')}"
            if col in row:
                row[col] = 1
    row['total_mutations'] = len(mutations)
    row['drtype'] = data.get('drtype', 'Susceptible')
    row['lineage'] = data.get('main_lin', 'unknown')
    mut_str = ';'.join(mutations)
    row['has_rpoB_S450L'] = 1 if 'Ser450Leu' in mut_str or 'S450L' in mut_str else 0
    row['has_katG_S315T'] = 1 if 'Ser315Thr' in mut_str or 'S315T' in mut_str else 0
    row['has_gyrA_D94G'] = 1 if 'Asp94Gly' in mut_str or 'D94G' in mut_str else 0
    row['has_gyrA_A90V'] = 1 if 'Ala90Val' in mut_str or 'A90V' in mut_str else 0
    row['has_inhA_mut'] = 1 if 'inhA' in mut_str else 0
    row['has_embB_mut'] = 1 if 'embB' in mut_str else 0
    all_results.append(row)

tbp = pd.DataFrame(all_results)
tbp['genome_id'] = tbp['genome_id'].astype(str)
print(f"TB-Profiler results parsed: {len(tbp)}")
print(tbp['drtype'].value_counts())

# ── STEP 2: Merge with BV-BRC labels
print("\n" + "="*50)
print("STEP 2: Merging with BV-BRC Labels")
print("="*50)
labels = pd.read_csv('bvbrc_amr_clean.csv')
labels['genome_id'] = labels['genome_id'].astype(str)
merged = pd.merge(tbp,
                  labels[['genome_id','gene','antibiotic',
                           'resistant_phenotype','label']],
                  on='genome_id', how='inner')
print(f"After merging: {merged.shape}")
print(f"Label distribution:\n{merged['label'].value_counts()}")
print(f"\nPer gene:\n{merged.groupby('gene')['label'].value_counts()}")

# ── STEP 3: Feature Engineering
print("\n" + "="*50)
print("STEP 3: Feature Engineering")
print("="*50)
merged['drtype_enc'] = LabelEncoder().fit_transform(merged['drtype'])
merged['lineage_enc'] = LabelEncoder().fit_transform(merged['lineage'])
merged['gene_enc'] = LabelEncoder().fit_transform(merged['gene'].fillna('unknown'))
merged['antibiotic_enc'] = LabelEncoder().fit_transform(merged['antibiotic'].fillna('unknown'))

drop_cols = ['genome_id','gene','antibiotic',
             'resistant_phenotype','label','drtype','lineage']
feature_cols = [c for c in merged.columns if c not in drop_cols]

X = merged[feature_cols].fillna(0)
y = merged['label']
print(f"Features: {len(feature_cols)}")
print(f"Total samples: {len(X)}")
print(f"Class balance: {y.value_counts().to_dict()}")

# ── STEP 4: Cross Validation
print("\n" + "="*50)
print("STEP 4: Training ML Models (5-Fold CV)")
print("="*50)
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

def evaluate_cv(name, model, X, y):
    scores = {
        'accuracy': cross_val_score(model, X, y, cv=skf, scoring='accuracy'),
        'f1': cross_val_score(model, X, y, cv=skf, scoring='f1'),
        'roc_auc': cross_val_score(model, X, y, cv=skf, scoring='roc_auc')
    }
    print(f"\n── {name} (5-Fold CV) ──")
    print(f"  Accuracy:  {scores['accuracy'].mean():.4f} +/- {scores['accuracy'].std():.4f}")
    print(f"  F1-Score:  {scores['f1'].mean():.4f} +/- {scores['f1'].std():.4f}")
    print(f"  ROC-AUC:   {scores['roc_auc'].mean():.4f} +/- {scores['roc_auc'].std():.4f}")
    return scores

# All 4 models
rf  = RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1)
xgb = XGBClassifier(n_estimators=300, random_state=42, eval_metric='logloss', verbosity=0)
gb  = GradientBoostingClassifier(n_estimators=200, random_state=42)
dt  = DecisionTreeClassifier(random_state=42, max_depth=10)

rf_scores  = evaluate_cv("Random Forest", rf, X, y)
xgb_scores = evaluate_cv("XGBoost", xgb, X, y)
gb_scores  = evaluate_cv("Gradient Boosting", gb, X, y)
dt_scores  = evaluate_cv("Decision Tree", dt, X, y)

# ── STEP 5: Hold-out Test
print("\n" + "="*50)
print("STEP 5: Final Hold-out Test Evaluation")
print("="*50)
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y)
print(f"Train: {len(X_train)} | Test: {len(X_test)}")

def evaluate_test(name, model):
    model.fit(X_train, y_train)
    y_pred = model.predict(X_test)
    y_prob = model.predict_proba(X_test)[:, 1]
    print(f"\n── {name} ──")
    print(f"  Accuracy:  {accuracy_score(y_test, y_pred):.4f}")
    print(f"  Precision: {precision_score(y_test, y_pred):.4f}")
    print(f"  Recall:    {recall_score(y_test, y_pred):.4f}")
    print(f"  F1-Score:  {f1_score(y_test, y_pred):.4f}")
    print(f"  ROC-AUC:   {roc_auc_score(y_test, y_prob):.4f}")
    return y_pred, y_prob

y_pred_rf,  y_prob_rf  = evaluate_test("Random Forest", rf)
y_pred_xgb, y_prob_xgb = evaluate_test("XGBoost", xgb)
y_pred_gb,  y_prob_gb  = evaluate_test("Gradient Boosting", gb)
y_pred_dt,  y_prob_dt  = evaluate_test("Decision Tree", dt)

# Detailed report for best model (RF)
print(f"\n{'='*50}")
print("DETAILED REPORT — Random Forest (Best Model)")
print("="*50)
print(classification_report(y_test, y_pred_rf,
      target_names=['Susceptible', 'Resistant']))

# ── STEP 6: Feature Importance
print("="*50)
print("TOP 15 FEATURES — Random Forest")
print("="*50)
importance = pd.Series(rf.feature_importances_, index=feature_cols)
for feat, val in importance.nlargest(15).items():
    print(f"  {feat}: {val:.4f}")

# ── STEP 7: Save
results_df = pd.DataFrame([
    {'Model': 'Random Forest',
     'CV_Accuracy': rf_scores['accuracy'].mean(),
     'CV_F1': rf_scores['f1'].mean(),
     'CV_ROC_AUC': rf_scores['roc_auc'].mean(),
     'Test_Accuracy': accuracy_score(y_test, y_pred_rf),
     'Test_F1': f1_score(y_test, y_pred_rf),
     'Test_ROC_AUC': roc_auc_score(y_test, y_prob_rf)},
    {'Model': 'XGBoost',
     'CV_Accuracy': xgb_scores['accuracy'].mean(),
     'CV_F1': xgb_scores['f1'].mean(),
     'CV_ROC_AUC': xgb_scores['roc_auc'].mean(),
     'Test_Accuracy': accuracy_score(y_test, y_pred_xgb),
     'Test_F1': f1_score(y_test, y_pred_xgb),
     'Test_ROC_AUC': roc_auc_score(y_test, y_prob_xgb)},
    {'Model': 'Gradient Boosting',
     'CV_Accuracy': gb_scores['accuracy'].mean(),
     'CV_F1': gb_scores['f1'].mean(),
     'CV_ROC_AUC': gb_scores['roc_auc'].mean(),
     'Test_Accuracy': accuracy_score(y_test, y_pred_gb),
     'Test_F1': f1_score(y_test, y_pred_gb),
     'Test_ROC_AUC': roc_auc_score(y_test, y_prob_gb)},
    {'Model': 'Decision Tree',
     'CV_Accuracy': dt_scores['accuracy'].mean(),
     'CV_F1': dt_scores['f1'].mean(),
     'CV_ROC_AUC': dt_scores['roc_auc'].mean(),
     'Test_Accuracy': accuracy_score(y_test, y_pred_dt),
     'Test_F1': f1_score(y_test, y_pred_dt),
     'Test_ROC_AUC': roc_auc_score(y_test, y_prob_dt)},
])
results_df.to_csv("final_ml_results_v3.csv", index=False)

merged.to_csv("final_dataset_with_mutations.csv", index=False)
print(f"\n✅ Saved final_ml_results_v3.csv")
print(f"✅ Saved final_dataset_with_mutations.csv")
print(f"\n🎉 Done!")
# Round percentages properly for CSV
results_df['CV_Accuracy'] = (results_df['CV_Accuracy'] * 100).round(0).astype(int).astype(str) + '%'
results_df['Test_Accuracy'] = (results_df['Test_Accuracy'] * 100).round(0).astype(int).astype(str) + '%'
results_df['CV_F1'] = results_df['CV_F1'].round(2)
results_df['CV_ROC_AUC'] = results_df['CV_ROC_AUC'].round(2)
results_df['Test_F1'] = results_df['Test_F1'].round(2)
results_df['Test_ROC_AUC'] = results_df['Test_ROC_AUC'].round(2)

results_df.to_csv("final_ml_results_v3.csv", index=False)

# ── STEP 8: Plots
import matplotlib.pyplot as plt
import matplotlib
matplotlib.rcParams['figure.dpi'] = 150
from sklearn.metrics import (roc_curve, confusion_matrix,
                              precision_recall_curve, ConfusionMatrixDisplay)

os.makedirs("plots", exist_ok=True)

# ── 1. MODEL COMPARISON BAR CHART
metrics_names = ['Accuracy', 'Precision', 'Recall', 'F1', 'ROC-AUC']
models_data = {
    'Random Forest':      [accuracy_score(y_test, y_pred_rf),
                           precision_score(y_test, y_pred_rf),
                           recall_score(y_test, y_pred_rf),
                           f1_score(y_test, y_pred_rf),
                           roc_auc_score(y_test, y_prob_rf)],
    'XGBoost':            [accuracy_score(y_test, y_pred_xgb),
                           precision_score(y_test, y_pred_xgb),
                           recall_score(y_test, y_pred_xgb),
                           f1_score(y_test, y_pred_xgb),
                           roc_auc_score(y_test, y_prob_xgb)],
    'Gradient Boosting':  [accuracy_score(y_test, y_pred_gb),
                           precision_score(y_test, y_pred_gb),
                           recall_score(y_test, y_pred_gb),
                           f1_score(y_test, y_pred_gb),
                           roc_auc_score(y_test, y_prob_gb)],
    'Decision Tree':      [accuracy_score(y_test, y_pred_dt),
                           precision_score(y_test, y_pred_dt),
                           recall_score(y_test, y_pred_dt),
                           f1_score(y_test, y_pred_dt),
                           roc_auc_score(y_test, y_prob_dt)],
}

x = np.arange(len(metrics_names))
width = 0.2
colors = ['steelblue', 'coral', 'mediumseagreen', 'mediumpurple']

fig, ax = plt.subplots(figsize=(11, 6))
for i, (model_name, scores) in enumerate(models_data.items()):
    bars = ax.bar(x + i*width, scores, width, label=model_name, color=colors[i])
    for bar, score in zip(bars, scores):
        ax.text(bar.get_x() + bar.get_width()/2,
                bar.get_height() + 0.01,
                f"{score:.2f}", ha='center', va='bottom', fontsize=7)

ax.set_xticks(x + width*1.5)
ax.set_xticklabels(metrics_names)
ax.set_ylim(0, 1.15)
ax.set_ylabel("Score")
ax.set_title("Model Comparison — All Metrics (Test Set)")
ax.legend(loc='lower right')
plt.tight_layout()
plt.savefig("plots/1_model_comparison.png")
plt.close()
print("Saved: plots/1_model_comparison.png")

# ── 2. ROC CURVE
fig, ax = plt.subplots(figsize=(7, 6))
for model_name, y_prob, color in zip(
        ['Random Forest', 'XGBoost', 'Gradient Boosting', 'Decision Tree'],
        [y_prob_rf, y_prob_xgb, y_prob_gb, y_prob_dt],
        colors):
    fpr, tpr, _ = roc_curve(y_test, y_prob)
    auc_score = roc_auc_score(y_test, y_prob)
    ax.plot(fpr, tpr, label=f"{model_name} (AUC={auc_score:.3f})", color=color, lw=2)

ax.plot([0,1],[0,1], 'k--', lw=1, alpha=0.4, label='Random baseline')
ax.set_xlabel("False Positive Rate")
ax.set_ylabel("True Positive Rate")
ax.set_title("ROC Curve — All Models")
ax.legend()
plt.tight_layout()
plt.savefig("plots/2_roc_curve.png")
plt.close()
print("Saved: plots/2_roc_curve.png")

# ── 3. CONFUSION MATRICES (2x2 grid)
fig, axes = plt.subplots(2, 2, figsize=(10, 8))
for ax, model_name, y_pred in zip(
        axes.flatten(),
        ['Random Forest', 'XGBoost', 'Gradient Boosting', 'Decision Tree'],
        [y_pred_rf, y_pred_xgb, y_pred_gb, y_pred_dt]):
    cm = confusion_matrix(y_test, y_pred)
    disp = ConfusionMatrixDisplay(cm, display_labels=['Susceptible', 'Resistant'])
    disp.plot(ax=ax, colorbar=False, cmap='Blues')
    ax.set_title(model_name)
plt.suptitle("Confusion Matrices — All Models", fontsize=13, y=1.01)
plt.tight_layout()
plt.savefig("plots/3_confusion_matrices.png", bbox_inches='tight')
plt.close()
print("Saved: plots/3_confusion_matrices.png")

# ── 4. PRECISION-RECALL CURVE
fig, ax = plt.subplots(figsize=(7, 6))
for model_name, y_prob, color in zip(
        ['Random Forest', 'XGBoost', 'Gradient Boosting', 'Decision Tree'],
        [y_prob_rf, y_prob_xgb, y_prob_gb, y_prob_dt],
        colors):
    prec, rec, _ = precision_recall_curve(y_test, y_prob)
    ax.plot(rec, prec, label=model_name, color=color, lw=2)

ax.set_xlabel("Recall")
ax.set_ylabel("Precision")
ax.set_title("Precision-Recall Curve — All Models")
ax.legend()
plt.tight_layout()
plt.savefig("plots/4_precision_recall.png")
plt.close()
print("Saved: plots/4_precision_recall.png")

# ── 5. FEATURE IMPORTANCE (RF, top 20)
importance = pd.Series(rf.feature_importances_, index=feature_cols)
top20 = importance.nlargest(20).sort_values()

fig, ax = plt.subplots(figsize=(8, 8))
top20.plot(kind='barh', ax=ax, color='steelblue')
ax.set_xlabel("Importance Score")
ax.set_title("Top 20 Feature Importances — Random Forest")
plt.tight_layout()
plt.savefig("plots/5_feature_importance.png")
plt.close()
print("Saved: plots/5_feature_importance.png")

# ── 6. PER-GENE PERFORMANCE
gene_results = []
for gene in merged['gene'].dropna().unique():
    g = merged[merged['gene'] == gene]
    Xg = g[feature_cols].fillna(0)
    yg = g['label']
    if len(yg) < 10 or yg.nunique() < 2:
        continue
    Xg_tr, Xg_te, yg_tr, yg_te = train_test_split(
        Xg, yg, test_size=0.2, random_state=42, stratify=yg)
    rf_g = RandomForestClassifier(n_estimators=100, random_state=42)
    rf_g.fit(Xg_tr, yg_tr)
    yg_pred = rf_g.predict(Xg_te)
    gene_results.append({
        'Gene': gene,
        'Accuracy': accuracy_score(yg_te, yg_pred),
        'F1': f1_score(yg_te, yg_pred)
    })

gene_df = pd.DataFrame(gene_results)
x_g = np.arange(len(gene_df))
w = 0.35

fig, ax = plt.subplots(figsize=(8, 5))
b1 = ax.bar(x_g - w/2, gene_df['Accuracy'], w, label='Accuracy', color='steelblue')
b2 = ax.bar(x_g + w/2, gene_df['F1'],       w, label='F1 Score',  color='coral')
for bar in b1:
    ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.01,
            f"{bar.get_height():.2f}", ha='center', fontsize=9)
for bar in b2:
    ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.01,
            f"{bar.get_height():.2f}", ha='center', fontsize=9)
ax.set_xticks(x_g)
ax.set_xticklabels(gene_df['Gene'])
ax.set_ylim(0, 1.15)
ax.set_ylabel("Score")
ax.set_title("Per-Gene Performance — Random Forest")
ax.legend()
plt.tight_layout()
plt.savefig("plots/6_per_gene_performance.png")
plt.close()
print("Saved: plots/6_per_gene_performance.png")

# ── 7. CV SCORES WITH ERROR BARS
cv_data = {
    'Random Forest':     rf_scores,
    'XGBoost':           xgb_scores,
    'Gradient Boosting': gb_scores,
    'Decision Tree':     dt_scores,
}
metric_keys = ['accuracy', 'f1', 'roc_auc']
metric_labels = ['Accuracy', 'F1', 'ROC-AUC']

fig, axes = plt.subplots(1, 3, figsize=(13, 5))
for ax, mkey, mlabel in zip(axes, metric_keys, metric_labels):
    means = [cv_data[m][mkey].mean() for m in cv_data]
    stds  = [cv_data[m][mkey].std()  for m in cv_data]
    bars  = ax.bar(list(cv_data.keys()), means, yerr=stds,
                   color=colors, capsize=5, error_kw={'linewidth':1.5})
    for bar, mean in zip(bars, means):
        ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.02,
                f"{mean:.2f}", ha='center', fontsize=9)
    ax.set_ylim(0, 1.15)
    ax.set_title(f"CV {mlabel}")
    ax.set_xticklabels(list(cv_data.keys()), rotation=15, ha='right', fontsize=8)
    ax.set_ylabel("Score")

plt.suptitle("5-Fold Cross Validation Scores with Std Dev", fontsize=12)
plt.tight_layout()
plt.savefig("plots/7_cv_scores.png")
plt.close()
print("Saved: plots/7_cv_scores.png")

print("\n✅ All 7 plots saved to plots/ folder!")
