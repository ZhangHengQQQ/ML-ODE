import pandas as pd
from pybiomart import Dataset

# 读取蛋白名称列表（基因符号）
df = pd.read_csv("Prot_id.csv", header=None, names=["hgnc_symbol"])

# 连接 Ensembl 数据库（human gene dataset）
dataset = Dataset(name='hsapiens_gene_ensembl', host='http://www.ensembl.org')

# 查询：获取基因符号、Ensembl Gene ID 和 Entrez Gene ID
res = dataset.query(
    attributes=['hgnc_symbol', 'ensembl_gene_id', 'entrezgene_id'],
    filters={'hgnc_symbol': df['hgnc_symbol'].tolist()}
)

# 将查询结果合并到原始数据框
merged = df.merge(res, how='left', on='hgnc_symbol')

# 保存结果到新的 CSV 文件
merged.to_csv("processed_data/Prot_gene_id_python.csv", index=False)

print("查询并保存结果完成！")
