import pandas as pd
from pybiomart import Dataset

# 读取包含 Ensembl Gene ID 的数据
data = pd.read_csv("processed_data/train_multi_targets.h5.gene_ids.csv", header=None, names=["Gene stable ID"])

# 连接到 Ensembl 数据集
dataset = Dataset(name='hsapiens_gene_ensembl', host='http://www.ensembl.org')

# 查询基因符号 (HGNC Symbol) 和 Entrez Gene ID
# gene_symbols = dataset.query(
#     attributes=['ensembl_gene_id', 'hgnc_symbol', 'entrezgene_id'],
#     filters={'ensembl_gene_id': data['ensembl_gene_id'].tolist()}
# )
gene_symbols = dataset.query(
    attributes=['ensembl_gene_id', 'hgnc_symbol', 'entrezgene_id']
)
merged = data.merge(gene_symbols, on="Gene stable ID", how="left")
# 将查询到的基因符号和 Entrez Gene ID 合并到原始数据
# gene_name = []
# gene_id = []
#
# for idx in range(len(data)):
#     # 找到当前行的 Ensembl Gene ID 在查询结果中的位置
#     pos = gene_symbols[gene_symbols['Gene stable ID'] == data['ensembl_gene_id'][idx]]
#     if not pos.empty:
#         gene_name.append(pos['HGNC symbol'].values[0])
#         # gene_id.append(pos['entrezgene_id'].values[0])
#     else:
#         gene_name.append(None)
#         # gene_id.append(None)
#
# # 将结果添加到原始数据框
# data['gene_name'] = gene_name
# data['gene_id'] = gene_id

# 保存结果到新的 CSV 文件
data.to_csv("processed_data/train_multi_targets.h5.gene_name.csv", index=False)

# 查看转换结果
print(gene_symbols)
