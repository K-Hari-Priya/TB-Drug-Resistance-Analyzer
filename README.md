# Tuberculosis Drug Resistance Evolution Analyzer

End Semester Project — IBS2
Student: K. Hari Priya | Roll: BL.SC.U4AIE24225

## Project Overview
An end-to-end bioinformatics and ML pipeline to predict 
drug resistance in Mycobacterium tuberculosis using 
multi-gene sequence analysis, DNABERT embeddings, 
TB-Profiler alignment, and machine learning.

## Genes Analyzed
- rpoB (Rifampicin resistance)
- katG (Isoniazid resistance)  
- inhA (Isoniazid/Ethionamide resistance)
- gyrA (Fluoroquinolone resistance)

## Final Results
| Model | Accuracy | F1 | ROC-AUC |
|---|---|---|---|
| Random Forest | 90% | 0.87 | 0.9567 |
| Gradient Boosting | 90% | 0.87 | 0.9231 |
| Decision Tree | 90% | 0.87 | 0.8846 |
| XGBoost | 83% | 0.76 | 0.9135 |

## Pipeline Steps
1. Data Retrieval — NCBI + BV-BRC
2. Redundancy Removal — CD-HIT v4.8.1
3. Sequence Feature Extraction — GC%, k-mers
4. DNABERT Embeddings — 768-dimensional vectors
5. AMR Label Download — BV-BRC (25,556 records)
6. Sequence Alignment — TB-Profiler v6.7.0
7. ML Training — Random Forest, XGBoost, GB, DT

## Tools Used
- Python 3.10
- BioPython, pandas, scikit-learn, XGBoost
- DNABERT (zhihan1996/DNA_bert_6)
- CD-HIT v4.8.1
- TB-Profiler v6.7.0
- minimap2 v2.30

## How to Run
```bash
# 1. Extract sequence features
python3 sequence_features_all.py

# 2. Generate DNABERT embeddings
python3 dnabert_all.py

# 3. Download AMR labels from BV-BRC
python3 download_bvbrc_v2.py

# 4. Download complete genomes
python3 download_complete_genomes.py

# 5. Run TB-Profiler alignment
bash run_tbprofiler.sh

# 6. Parse TB-Profiler results
python3 parse_tbprofiler.py

# 7. Train ML models
python3 final_ml_v3.py
```

## Data Sources
- NCBI Nucleotide: https://www.ncbi.nlm.nih.gov/nucleotide/
- BV-BRC: https://www.bv-brc.org
- TB-Profiler DB: WHO v2+ mutation database
