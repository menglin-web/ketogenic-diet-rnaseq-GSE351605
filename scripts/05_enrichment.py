import pandas as pd
import gseapy as gp
import matplotlib.pyplot as plt

df = pd.read_csv("GSE351605_deg_results.csv")
down_df = df[(df["FDR"] < 0.05) & (df["log2FC"] < -0.5)]
down_genes = down_df["Gene.name"].dropna().unique().tolist()

print("准备做富集分析的下调基因数：", len(down_genes))

with open("GSE351605_down_genes.txt", "w", encoding="utf-8") as f:
    for g in down_genes:
        f.write(g + "\n")

enr = gp.enrichr(
    gene_list=down_genes,
    gene_sets=["GO_Biological_Process_2023", "KEGG_2021_Human"],
    organism="human",
    outdir=None,
)

res = enr.results.sort_values("Adjusted P-value")
res.to_csv("GSE351605_enrichment_down.csv", index=False)

print("\n=== 最显著的前 10 条通路/功能 ===")
print(res[["Gene_set", "Term", "Overlap", "Adjusted P-value"]].head(10).to_string(index=False))

top10 = res.head(10).copy()
top10 = top10.iloc[::-1]  

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

res = pd.read_csv("GSE351605_enrichment_down.csv").sort_values("Adjusted P-value")
top10 = res.head(10).copy().iloc[::-1]

plt.figure(figsize=(10.5, 5.5))
plt.barh(top10["Term"], -np.log10(top10["Adjusted P-value"].clip(lower=1e-300)), color="steelblue")
plt.xlabel("-log10(Adjusted P-value)")
plt.title("GSE351605 Downregulated: Top 10 Pathways", fontsize=12, fontweight="bold")
plt.tight_layout()
plt.savefig("GSE351605_enrichment_bar.png", dpi=200, bbox_inches="tight")
print("已更新柱状图：GSE351605_enrichment_bar.png")