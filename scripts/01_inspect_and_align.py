import pandas as pd

gsm_list = []
title_list = []
lib_list = []
batch_list = []

with open("GSE351605_series_matrix.txt", "r", encoding="utf-8") as f:
    for line in f:
        parts = [x.strip().strip('"') for x in line.strip().split("\t")]
        if not parts:
            continue

        if parts[0] == "!Sample_geo_accession":
            gsm_list = parts[1:]
        elif parts[0] == "!Sample_title":
            title_list = parts[1:]
        elif parts[0] == "!Sample_description" and "Library name:" in parts[1]:
            lib_list = [x.replace("Library name: ", "").strip() for x in parts[1:]]
        elif parts[0] == "!Sample_characteristics_ch1" and "batch:" in parts[1]:
            batch_list = [x.replace("batch: ", "").strip() for x in parts[1:]]

meta = pd.DataFrame({
    "gsm": gsm_list,
    "library_name": lib_list,
    "title": title_list,
    "batch": batch_list,
})

meta["subject"] = meta["title"].str.extract(r"Individual#\s*(\d+)")
meta["group"] = meta["title"].str.extract(r"(Pre|Post)_Ketogenic")

print("=== 样本花名册（前 10 行）===")
print(meta.head(10))
print("\n分组计数：")
print(meta["group"].value_counts())

meta.to_csv("GSE351605_metadata.csv", index=False)

counts = pd.read_csv("GSE351605_normalized_counts.txt", sep="\t")
print("\n=== 表达矩阵维度（行=基因数, 列=2个基因列+样本数）===")
print(counts.shape)

matrix_samples = set(counts.columns[2:]) 
meta_samples = set(meta["library_name"])

print("\n=== 样本 ID 对账 ===")
print("花名册有、矩阵没有：", meta_samples - matrix_samples)
print("矩阵有、花名册没有：", matrix_samples - meta_samples)

keep_cols = ["Gene.stable.ID", "Gene.name"] + meta["library_name"].tolist()
counts_40 = counts[keep_cols]

print("\n=== 清洗后 40 样本矩阵维度 ===")
print(counts_40.shape)
counts_40.to_csv("GSE351605_counts_40samples.csv", index=False)