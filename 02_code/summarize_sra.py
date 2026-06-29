import pandas as pd
df = pd.read_csv("out/discovery_sra.csv")
pub = df[df.n_downloadable > 0].copy()
print("public-downloadable studies:", len(pub))
print(pub.data_type.value_counts())
print("\n--- acc | title | organism | type | #runs ---")
for _, r in pub.iterrows():
    print(f"{r.accession} | {str(r.title)[:60]:60} | {str(r.organism)[:20]:20} | {r.data_type} | {r.n_downloadable}")
