library(R.matlab)
library(splines)
source("function/R_function.R")
source("function/Pipeline.R")
source("function/GRADE_function.R")



data <- readMat("real_data/data/RNA_ATAC_HSC_real_data.mat")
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
# lambda_SAODE <- 1
# all_graph_SAODE <- array(0, dim = c(num_node, num_node, num_omics))
# for (omics_idx in 1:num_omics) {
#   data_omics <- time_series_data[, , , omics_idx]
#   data_node  <- apply(data_omics, MARGIN = c(2, 3), FUN = mean)
#   all_graph_SAODE[, , omics_idx] <- SAODE(
#     t(data_node),
#     time.grad  = as.vector(times),
#     num_basis1 = num_basis[omics_idx],
#     num_basis2 = 5,
#     lambda     = lambda_SAODE
#   )
# }
# graph_SAODE  <- apply(all_graph_SAODE, MARGIN = c(1, 2), FUN = sum)
# SAODE_result <- real_data_performance(graph_SAODE)
# print(SAODE_result$AUC)

# # ===========================CSIEF==========================
lambda_CSIEF <- 0.1
all_graph_CSIEF <- array(0, dim = c(num_node, num_node, num_omics))
for (omics_idx in 1:num_omics) {
  data_omics <- time_series_data[, , , omics_idx]
  data_node <- apply(data_omics, MARGIN = c(2, 3), FUN = mean)
  sec_result <- secstep(t(data_node), tt.grid = as.vector(times), lambda = lambda_CSIEF)
  all_graph_CSIEF[, , omics_idx] <- abs(sec_result$coefs)
}
graph_CSIEF  <- apply(all_graph_CSIEF, MARGIN = c(1, 2), FUN = sum)
CSIEF_result <- real_data_performance(graph_CSIEF)
print(CSIEF_result$AUC)

# ===========================SCODE==========================
all_graph_SCODE <- array(0, dim = c(num_node, num_node, num_omics))
for(omics_idx in 1:num_omics){
  data_omics <- time_series_data[, , , omics_idx]
  data_node <- apply(data_omics, MARGIN = c(2,3), FUN = mean)
  all_graph_SCODE[, , omics_idx] <- SCODE(data_node, as.vector(times))
}
graph_SCODE  <- apply(all_graph_SCODE, MARGIN = c(1, 2), FUN = mean)
SCODE_result <- real_data_performance(graph_SCODE)
print(SCODE_result$AUC)

# ===========================GRADE==========================
# all_graph_GRADE <- array(0, dim = c(num_node, num_node, num_omics))
# lambda_GRADE <- 0.0001
# for(omics_idx in 1:num_omics){
#     #-----------------------------------------------------------------------
#     observations <- list()
#     for(sample_idx in 1:num_samples){
#       observations[[sample_idx]] <- t(time_series_data[sample_idx, , , omics_idx])
#       observations[[sample_idx]] <- cbind(times, observations[[sample_idx]])
#     }
#     type_reg <- "Y"; type_smooth <- "smoothspline"; type_data <- "Perturbations"
#     times_e<-seq(from=0.001,to=1,by=0.001)# dense time grid for estimating the integrals
#     smthed<-smoothX(observations=observations,times_e=as.vector(times),deg=deg,h=h,type_smooth=type_smooth,type_data=type_data)
#     xhat<-smthed$Xhat
#     fits<-GRADE(observations=observations, times_e=as.vector(times),type_reg=type_reg, type_data=type_data,type_basis="monomial",
#                 type_smooth=type_smooth, xhat=xhat, xprime=NULL,lambdas=lambda_GRADE,nbasis=2)
#     all_graph_GRADE[, , omics_idx] <- fits$neighbour
#     # ------------------------------------------------------------------
# }



