library(biomaRt)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# 蛋白名称列表，例如p53, BRCA1

data <- read.csv("Prot_id.csv", header = FALSE)
colnames(data) <- "hgnc_symbol"

# 使用getBM进行查询
result <- getBM(attributes = c('hgnc_symbol', 'ensembl_gene_id', 'entrezgene_id', 'hgnc_symbol'),
                  filters = 'hgnc_symbol',
                  values = data,
                  mart = ensembl)


gene_id <- rep(NA, nrow(data))
for (idx in 1:nrow(data)) {
  pos <- which(result$hgnc_symbol == data$hgnc_symbol[idx])
  if (length(pos) != 0) {
    gene_id[idx] <- result$entrezgene_id[pos]
  }
}

data$gene_id <- gene_id
write.csv(data, "processed_data/Prot_gene_id.csv", row.names = FALSE)