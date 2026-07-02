import pandas as pd
import numpy as np
df_blast = pd.read_csv("data/real_blast_results.csv")
gene_list = ["MHC-I", "MHC-II", "TLR3", "TLR7", "RIG-I", "MDA5", "IL-1b", "IL-10", "TNF-a", "IFN-g", "HSP70", "HSP90"]
blast_pct = df_blast[gene_list].copy()
blast_clean = blast_pct.replace(0, np.nan)
order = blast_clean.mean().sort_values(ascending=False).index.tolist()
print("Order:", order)
