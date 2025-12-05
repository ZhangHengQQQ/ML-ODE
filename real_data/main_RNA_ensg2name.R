library(biomaRt)
data <- read.csv("processed_data/train_multi_targets.h5.gene_ids.csv", header = FALSE)
colnames(data) <- 'ensembl_gene_id'
# data$order <- 1:nrow(data)
ensembl <- useMart("ensembl")
ensembl <- useDataset("hsapiens_gene_ensembl", mart = ensembl)

gene_symbols <- getBM(
    attributes = c('ensembl_gene_id', 'hgnc_symbol', 'entrezgene_id'),  # 'hgnc_symbol' 是基因名称（Gene Symbol）
    filters = 'ensembl_gene_id',
    values = data,
    mart = ensembl
)
gene_name <- rep(NA, nrow(data))
gene_id <- rep(NA, nrow(data))
for (idx in 1:nrow(data)) {
  pos <- which(gene_symbols$ensembl_gene_id == data$ensembl_gene_id[idx])
  if (length(pos) != 0) {
    gene_name[idx] <- gene_symbols$hgnc_symbol[pos]
    gene_id[idx] <- gene_symbols$entrezgene_id[pos]
  }
}
data$gene_name <- gene_name
data$gene_id <- gene_id
write.csv(data, "processed_data/train_multi_targets.h5.gene_name.csv", row.names = FALSE)
# 查看转换结果
print(gene_symbols)
