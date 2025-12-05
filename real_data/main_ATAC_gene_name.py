import pyranges as pr
import pandas as pd
from gtfparse import read_gtf

# 1) 读 peaks (bed)
peaks = pr.read_bed("processed_data/atac_peaks.bed")

# 2) 读 GTF 注释（hg38）
gtf = read_gtf("gencode.v43.basic.annotation.gtf")  # 你需要自己准备hg38 gtf
gtf_row_gene = gtf.filter(gtf["feature"] == "gene")
genes = gtf_row_gene[["seqname","start","end","gene_id","gene_name"]]
# genes = gtf[gtf["feature"] == "gene"][["seqname","start","end","gene_id","gene_name"]]
genes.columns = ["Chromosome","Start","End","gene_id","gene_name"]
genes = pr.PyRanges(genes.to_pandas())

# 3) 找最近基因（或用 join 看重叠）
nearest = peaks.nearest(genes)   # 最近基因
df = nearest.df

# 4) 整理出 ENSEMBL / SYMBOL / geneId
gene_names = df[["gene_id","gene_name"]].rename(
    columns={"gene_id":"ENSEMBL", "gene_name":"SYMBOL"}
)

# 如果你还想补 Entrez geneId，可用 mygene 映射（见下）

# 5) 前面加 64 行 NA
pad = pd.DataFrame({"ENSEMBL":[pd.NA]*64, "SYMBOL":[pd.NA]*64, "geneId":[pd.NA]*64})
gene_names["geneId"] = pd.NA  # 先占位
out = pd.concat([pad, gene_names], ignore_index=True)

out.to_csv("processed_data/train_multi_input.h5.gene_name.csv", index=False)
