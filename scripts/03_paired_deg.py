import numpy as np
import pandas as pd
from scipy import stats

expr_df = pd.read_csv("GSE351605_counts_filtered.csv")
meta = pd.read_csv("GSE351605_metadata.csv")

pre_meta = meta[meta["group"] == "Pre"].sort_values("subject")
post_meta = meta[meta["group"] == "Post"].sort_values("subject")

assert (pre_meta["subject"].values == post_meta["subject"].values).all(), "配对顺序不一致！"

pre_cols = pre_meta["library_name"].tolist()
post_cols = post_meta["library_name"].tolist()

pre_log = np.log2(expr_df[pre_cols].values + 1)
post_log = np.log2(expr_df[post_cols].values + 1)

diff = post_log - pre_log
log2fc = diff.mean(axis=1)

t_stat, pvals = stats.ttest_rel(post_log, pre_log, axis=1)

pvals = np.nan_to_num(pvals, nan=1.0)

n = len(pvals)
order = np.argsort(pvals)
q_sorted = pvals[order] * n / np.arange(1, n + 1)
q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
fdr = np.empty(n)
fdr[order] = np.clip(q_sorted, 0, 1)

res = pd.DataFrame({
    "Gene.stable.ID": expr_df["Gene.stable.ID"],
    "Gene.name": expr_df["Gene.name"],
    "log2FC": log2fc,
    "pvalue": pvals,
    "FDR": fdr,
})
res = res.sort_values("FDR")

print("检测基因总数：", len(res))
print("FDR < 0.05 基因数：", (res["FDR"] < 0.05).sum())
print("FDR < 0.05 且 |log2FC| > 0.5 基因数：", ((res["FDR"] < 0.05) & (res["log2FC"].abs() > 0.5)).sum())
print("\n=== 变化最显著的前 15 个基因 ===")
print(res.head(15).to_string(index=False))

res.to_csv("GSE351605_deg_results.csv", index=False)
print("\n已保存：GSE351605_deg_results.csv")
