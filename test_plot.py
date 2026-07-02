import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
blast_pct = pd.DataFrame({"G1": [80, 90, 85], "G2": [60, 70, 65], "G3": [0, 0, 0], "G4": [0, 0, 0]})
blast_clean = blast_pct.replace(0, np.nan)
melted = blast_clean.reset_index().melt(id_vars="index", var_name="Gene", value_name="pct_id")
order = blast_clean.mean().sort_values(ascending=False).index.tolist()
fig, ax = plt.subplots()
sns.boxplot(data=melted, x="Gene", y="pct_id", order=order, ax=ax)
for xtick, txt in zip(ax.get_xticklabels(), order):
    print("Label:", txt)
fig.savefig("test_plot.svg")
