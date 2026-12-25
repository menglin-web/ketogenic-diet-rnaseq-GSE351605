import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("GSE351605_deg_results.csv")
df["neg_log10_fdr"] = -np.log10(df["FDR"].clip(lower=1e-300))

cond_up = (df["FDR"] < 0.05) & (df["log2FC"] > 0.5)
cond_down = (df["FDR"] < 0.05) & (df["log2FC"] < -0.5)

print("显著上调基因数：", cond_up.sum())
print("显著下调基因数：", cond_down.sum())

plt.figure(figsize=(8.5, 6))
plt.scatter(df.loc[~(cond_up | cond_down), "log2FC"],
            df.loc[~(cond_up | cond_down), "neg_log10_fdr"],
            color="lightgray", s=10, alpha=0.6, label="Not sig")
plt.scatter(df.loc[cond_down, "log2FC"],
            df.loc[cond_down, "neg_log10_fdr"],
            color="steelblue", s=14, alpha=0.8, label=f"Down ({cond_down.sum()})")
plt.scatter(df.loc[cond_up, "log2FC"],
            df.loc[cond_up, "neg_log10_fdr"],
            color="crimson", s=14, alpha=0.8, label=f"Up ({cond_up.sum()})")

plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
plt.axvline(0.5, color="black", linestyle="--", linewidth=0.8)
plt.axvline(-0.5, color="black", linestyle="--", linewidth=0.8)

def label_points(sub_df, y_offsets, x_offset=0):
    for (i, (_, row)) in enumerate(sub_df.iterrows()):
        if pd.notna(row["Gene.name"]):
            dy = y_offsets[i % len(y_offsets)]
            plt.annotate(
                row["Gene.name"],
                xy=(row["log2FC"], row["neg_log10_fdr"]),
                xytext=(x_offset, dy),
                textcoords="offset points",
                fontsize=8,
                ha="center",
                arrowprops=dict(arrowstyle="-", color="gray", lw=0.6),
            )

top_down = df[cond_down].sort_values(["FDR", "log2FC"]).head(5)
top_up = df[cond_up].sort_values(["FDR", "log2FC"], ascending=[True, False]).head(3)

label_points(top_down, y_offsets=[10, 22, 10, 22, 10], x_offset=0)
label_points(top_up, y_offsets=[10, 24, 38], x_offset=0)

plt.ylim(bottom=-0.05, top=df["neg_log10_fdr"].max() * 1.18)
plt.xlabel("log2 Fold Change (Post vs Pre)")
plt.ylabel("-log10(FDR)")
plt.title("GSE351605: Human Ketogenic Diet (8w Paired Blood)")
plt.legend()
plt.tight_layout()
plt.savefig("GSE351605_volcano.png", dpi=200, bbox_inches="tight")
print("已更新火山图：GSE351605_volcano.png")