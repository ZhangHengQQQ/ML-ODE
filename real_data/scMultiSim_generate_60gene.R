############################
# 此代码是根据已经随机生成好的GRN生成对应的RNA和ATAC数据
# 其中的参数是GPT推荐的
############################

library("scMultiSim")
library(dplyr)
library(R.matlab)
source("./function/R_function.R")

# 生成GRN的参数
n_genes <- 60
tf_ratio <- 0.2
n_modules <- 4
edge_density <- 0.01
self_loop_prob <- 0.05
feedforward_prob <- 0.1
# 重复的次数
rep_num <- 5
for (rep in 1:rep_num){
  print(rep)
  # 设置随机种子
  set.seed(rep)
  file_name <- paste0("simGRN-", "n_genes-", n_genes, "-tf_ratio-", tf_ratio, "-n_modules-",
                      n_modules, "-edge_density-", edge_density, "-self_loop_prob-", self_loop_prob,
                      "-feedforward_prob-", feedforward_prob, "-rep-", rep
  )
  res <- generate_connected_grn(
    n_genes=n_genes,
    tf_ratio=tf_ratio,
    n_modules=n_modules,
    edge_density=edge_density,
    self_loop_prob=self_loop_prob,
    feedforward_prob=feedforward_prob
  )
  g <- res$g
  cat("孤立节点数：", sum(degree(g, mode="all")==0), "\n")  # ✅ 应该=0
  cat("最终边密度：", res$final_edge_density, "\n")         # ✅ 接近目标密度
  cat("节点个数：", n_genes, "\n")
  png(paste0("scMultiSim_data/", file_name, ".png"), width = 3000, height = 2500, res = 300)
  # 可视化
  E(g)$color <- ifelse(E(g)$Strength > 0, "red", "blue")
  E(g)$width <- abs(E(g)$Strength)*2 + 0.5
  V(g)$color <- ifelse(V(g)$name %in% res$tf_genes, "orange", "lightgreen")
  plot(g,
       vertex.size=12,
       vertex.label.cex=1,
       edge.arrow.size=0.4,
       main=paste("GRN (", n_genes, "genes, density=", edge_density,")")
  )
  dev.off()
  # 保存simGRN table
  regulation_table <- res$regulation_table
  write.csv(regulation_table, paste0("scMultiSim_data/", file_name, ".csv"), row.names = FALSE)
}


# 重复100次开始生成RNA和ATAC
for(rep in 1:rep_num){
  print(rep)
  file_name <- paste0("n_genes-", n_genes, "-tf_ratio-", tf_ratio, "-n_modules-",
                      n_modules, "-edge_density-", edge_density, "-self_loop_prob-", self_loop_prob,
                      "-feedforward_prob-", feedforward_prob, "-rep-", rep
  )
  GRN_params <- read.csv(paste0("scMultiSim_data/", "simGRN-",file_name, ".csv"), header = TRUE, sep = ",")
  # 教程给的默认的参数
  # options <- list(
  #   rand.seed = 0,
  #   GRN = GRN_params,
  #   num.cells = 1000,
  #   num.cifs = 50,
  #   tree = Phyla1(),
  #   diff.cif.fraction = 0.8,
  #   do.velocity = FALSE,
  #   # unregulated.gene.ratio = 0.01,
  #   dynamic.GRN = list(
  #     cell.per.step = 3,
  #     num.changing.edges = 5,
  #     weight.mean = 0,
  #     weight.sd = 4
  #   )
  # )

  # 这是GPT推荐的当基因个数为100时其他参数的设置
  options <- list(
    rand.seed = 0,
    GRN = GRN_params,
    num.cells = 5000,
    num.cifs = 35,
    tree = Phyla1(),
    diff.cif.fraction = 0.8,
    sigma.i = 0.7,
    do.velocity = FALSE,
    dynamic.GRN = list(
      cell.per.step = 3,
      num.changing.edges = 8,
      weight.mean = 0,
      weight.sd = 4
    )
  )
  
  
  
  results <- sim_true_counts(options)
  
  # 保存至本地anndata
  counts <- results[["counts"]]
  cellmeta <- results[["cell_meta"]]
  gene_name <- row.names(counts)
  atac_counts <- results[["atac_counts"]]
  grn_params <- results[["grn_params"]]
  cell_specific_grn <- results[["cell_specific_grn"]]
  geff <- results[[".grn"]][["geff"]]
  region_to_gene <- results[["region_to_gene"]]
  region_to_tf <- results[["region_to_tf"]]


  GRN <- matrix(0, length(gene_name), length(gene_name),
              dimnames = list(gene_name, gene_name))
  GRN[cbind(GRN_params$Target, GRN_params$Regulator)] <- GRN_params$Strength

  atac_counts_gene <- t(region_to_gene) %*% atac_counts
  counts_t <- t(counts)
  T_mrna <- array(counts_t, dim = c(nrow(counts_t)/50, ncol(counts_t), 50))
  atac_counts_gene_t <- t(atac_counts_gene)
  T_atac <- array(atac_counts_gene_t, dim = c(nrow(atac_counts_gene_t)/50, ncol(atac_counts_gene_t), 50))
  RNA.ATAC.data.time <- array(c(T_mrna, T_atac), dim = c(dim(T_mrna), 2))
  writeMat(paste0("scMultiSim_data/", "simGRN-",file_name, ".mat"), RNA.ATAC.data.time = RNA.ATAC.data.time, GRN=GRN, counts=counts)
  
}

