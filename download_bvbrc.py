import requests
import pandas as pd
import json

print("Downloading TB AMR data from BV-BRC...")

# BV-BRC AMR data for Mycobacterium tuberculosis
url = "https://www.bv-brc.org/api/genome_amr/"

params = {
    "eq(taxon_lineage_names,Mycobacterium tuberculosis)": "",
    "in(antibiotic,(rifampicin,isoniazid,fluoroquinolones))": "",
    "limit(10000)": "",
    "select(genome_id,genome_name,antibiotic,resistant_phenotype,laboratory_typing_method)": ""
}

headers = {"Accept": "application/json"}

# Query BV-BRC
query_url = (
    "https://www.bv-brc.org/api/genome_amr/?"
    "eq(taxon_lineage_names,Mycobacterium%20tuberculosis)"
    "&in(antibiotic,(rifampicin,isoniazid,fluoroquinolones,ethambutol))"
    "&limit(5000)"
    "&select(genome_id,genome_name,antibiotic,resistant_phenotype)"
)

print("Querying BV-BRC API...")
response = requests.get(query_url, headers=headers)

if response.status_code == 200:
    data = response.json()
    df = pd.DataFrame(data)
    print(f"Downloaded {len(df)} AMR records!")
    print(f"\nColumns: {list(df.columns)}")
    print(f"\nSample:")
    print(df.head(10))
    print(f"\nResistant phenotype distribution:")
    print(df['resistant_phenotype'].value_counts())
    print(f"\nAntibiotic distribution:")
    print(df['antibiotic'].value_counts())
    df.to_csv("bvbrc_amr_labels.csv", index=False)
    print("\n✅ Saved to bvbrc_amr_labels.csv")
else:
    print(f"Failed: {response.status_code}")
    print(response.text[:500])
