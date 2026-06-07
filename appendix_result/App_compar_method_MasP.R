# This code is used to calculate the performance of SAODE, CSIEF, and SCODE in constructing GRN on the MasP cell type.
# rm(list = ls())
library(R.matlab)
library(splines)
source("../function/R_function.R")
source("../function/Pipeline.R")
source("../function/GRADE_function.R")


cell_type <- "MasP"
path <- paste0("../real_data/data/RNA_ATAC_", cell_type, "_real_data.mat")
label_path <- "../real_data/data"
data <- readMat(path)
time_series_data <- data[["RNA.ATAC.data.time"]]
times <- c(2, 3, 4, 7)
times <- (times - min(times)) / (max(times) - min(times))
num_basis <- c(3, 3)
sizes <- dim(time_series_data)
num_samples <- sizes[1]
num_node <- sizes[2]
time_len <- sizes[3]
num_omics <- sizes[4]
# ===========================SAODE==========================
lambda_SAODE <- 0.1
all_graph_SAODE <- array(0, dim = c(num_node, num_node, num_omics))
for (omics_idx in 1:num_omics) {
  data_omics <- time_series_data[, , , omics_idx]
  data_node  <- apply(data_omics, MARGIN = c(2, 3), FUN = mean)
  all_graph_SAODE[, , omics_idx] <- SAODE(
    t(data_node),
    time.grad  = as.vector(times),
    num_basis1 = num_basis[omics_idx],
    num_basis2 = 5,
    lambda     = lambda_SAODE
  )
}
graph_SAODE  <- apply(all_graph_SAODE, MARGIN = c(1, 2), FUN = sum)
SAODE_result <- real_data_performance(graph_SAODE, cell_type, label_path)
print("===========================SAODE==========================")
print(SAODE_result$AUC)

# ===========================CSIEF==========================
lambda_CSIEF <- 0.1
all_graph_CSIEF <- array(0, dim = c(num_node, num_node, num_omics))
for (omics_idx in 1:num_omics) {
  data_omics <- time_series_data[, , , omics_idx]
  data_node <- apply(data_omics, MARGIN = c(2, 3), FUN = mean)
  sec_result <- secstep(t(data_node), tt.grid = as.vector(times), lambda = lambda_CSIEF)
  all_graph_CSIEF[, , omics_idx] <- abs(sec_result$coefs)
}
graph_CSIEF  <- apply(all_graph_CSIEF, MARGIN = c(1, 2), FUN = mean)
CSIEF_result <- real_data_performance(graph_CSIEF, cell_type, label_path)
print("# ===========================CSIEF==========================")
print(CSIEF_result$AUC)

# ===========================SCODE==========================
all_graph_SCODE <- array(0, dim = c(num_node, num_node, num_omics))
for(omics_idx in 1:num_omics){
  data_omics <- time_series_data[, , , omics_idx]
  data_node <- apply(data_omics, MARGIN = c(2,3), FUN = mean)
  all_graph_SCODE[, , omics_idx] <- SCODE(data_node, as.vector(times))
}
graph_SCODE  <- apply(all_graph_SCODE, MARGIN = c(1, 2), FUN = mean)
SCODE_result <- real_data_performance(graph_SCODE, cell_type, label_path)
print("===========================SCODE==========================")
print(SCODE_result$AUC)

