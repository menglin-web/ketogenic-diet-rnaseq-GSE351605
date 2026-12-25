import pandas as pd

df = pd.read_csv("GSE351605_counts_40samples.csv")
print("过滤前基因总数：", len(df))

sample_cols = df.columns[2:]
expr = df[sample_cols]

keep = (expr > 1).sum(axis=1) >= 10

df_filtered = df[keep]
print("过滤后保留基因数：", len(df_filtered))
print("剔除的噪音基因数：", len(df) - len(df_filtered))

df_filtered.to_csv("GSE351605_counts_filtered.csv", index=False)
print("已保存：GSE351605_counts_filtered.csv")
