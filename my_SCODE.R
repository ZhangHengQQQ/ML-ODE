
library(MASS)
library("R.matlab")
library(pROC)


classification_result <- function (label, graph){
  graph <- as.integer(graph != 0)
  fac_graph <- factor(graph, levels = c(1, 0))
  fac_label <- factor(label, levels = c(1, 0))
  C <- table(fac_label, fac_graph)
  TP <- C[1,1]
  TN <- C[2,2]
  FP <- C[2,1]
  FN <- C[1,2]

  accuracy <- (TP + TN) / sum(C)
  precision <- TP / (TP + FP)
  recall <- TP / (TP + FN)
  f1_score <- 2 * (precision * recall) / (precision + recall)
  TPR <- TP / (TP + FN)
  FPR <- FP / (TN + FP)
  return(list(accuracy=accuracy, precision=precision, recall=recall, f1_score=f1_score, tpr=TPR, fpr=FPR))
}


perfromance <- function(Label, graph){
  label <- as.vector(Label)
  graph <- as.vector(graph)
  idx <- diag(dim(Label)[[1]])
  idx <- as.vector(idx)
  label <- label[idx == 0]
  graph <- graph[idx == 0]

  thr <- seq(0, 3, by=0.01)
  # accuracy <- matrix(0,1, length(thr))
  # precision <- matrix(0,1, length(thr))
  # recall <- matrix(0, 1, length(thr))
  # f1_score <- matrix(0, 1, length(thr))
  # tpr <- matrix(0, 1, length(thr))
  # fpr <- matrix(0, 1, length(thr))

  accuracy <- list()
  precision <- list()
  recall <- list()
  f1_score <- list()
  tpr <- list()
  fpr <- list()
  auc_value <- list()
  for(i in seq_along(thr)){
    graph[graph<thr[i]] <- 0
    class_result <- classification_result(label, graph)
    if(all(graph == 0)){obs <-  graph}else{obs <- graph/max(graph)}
    roc_obj <- roc(label, obs)
    auc_value <- c(auc_value, auc(roc_obj))
    accuracy <-  c(accuracy, class_result$accuracy)
    precision <- c(precision, class_result$precision)
    recall <- c(recall, class_result$recall)
    f1_score <- c(f1_score, class_result$f1_score)
    tpr <- c(tpr, class_result$tpr)
    fpr <- c(fpr, class_result$fpr)

  }
  return(list(accuracy=accuracy, precision=precision, recall=recall, f1_score=f1_score, tpr=tpr, fpr=fpr, auc=as.numeric(auc_value)))
}



SCODE <- function(X, pseudotime){
	maxite <- 1000
	maxB <- 2.0
	minB <- -10.0
	# system(paste("mkdir", dir, sep=" "))
	# X <- as.matrix(read.table(fdata, sep="\t"))
	tfnum <- dim(X)[1]
	pnum <- 10
	cnum <- dim(X)[2]
	W <- matrix(rep(0,tfnum*pnum), nrow=tfnum, ncol=pnum)
	Z <- matrix(rep(0,pnum*cnum), nrow=pnum, ncol=cnum)
	WZ <- matrix(nrow=tfnum, ncol=cnum)
	#read pseudo-time and normalize pseudo-time
	# pseudotime <- read.table(ftime, sep="\t")[1:cnum,2]
	pseudotime <- pseudotime/max(pseudotime)
	new_B <- rep(0, pnum)
	old_B <- rep(0, pnum)
	#	initialization
	RSS <- Inf
	for(i in 1:pnum){
		new_B[i] <- runif(1, min=minB, max=maxB)
		old_B[i] <- new_B[i]
	}
	#function to sample Z
	sample_Z <- function(){
		for(i in 1:pnum){
			for(j in 1:cnum){
				Z[i,j] <<- exp(new_B[i]*pseudotime[j]) + runif(1, min=-0.001, max=0.001)
			}
		}
	}
	#optimize W and B iteratively
	for(ite in 1:maxite){
		#sampling B
		target <- floor(runif(1, min=1, max=pnum+1))
		new_B[target] <- runif(1, min=minB, max=maxB)
		#for last calculation
		if(ite == maxite){
			for(i in 1:pnum){
				new_B[i] <- old_B[i]
			}
		}
		#sample Z from new B
 		sample_Z()
		#regression
		for(i in 1:tfnum){
			X.lm <- lm(X[i,] ~ t(Z)-1)
			for(j in 1:pnum){
	    		W[i,j] <- X.lm$coefficients[j]
	  		}
			WZ[i,] <- W[i,] %*% Z
		}
		#RSS
		tmp_RSS <- sum((X-WZ)**2)
		if(tmp_RSS < RSS){
			RSS <- tmp_RSS
			old_B[target] <- new_B[target]
		}
		else{
			new_B[target] <- old_B[target]
		}
	}
	#output RSS
	# write.table(RSS, paste(dir,"/RSS.txt",sep=""), row.names=F, col.names=F, sep="\t")
	# #output W
	# write.table(W, paste(dir,"/W.txt",sep=""), row.names=F, col.names=F, sep="\t")
	#infer A
	B <- matrix(rep(0,pnum*pnum), nrow=pnum, ncol=pnum)
	for(i in 1:pnum){
		B[i,i] <- new_B[i]
	}
	invW <- ginv(W)
	A <- W %*% B %*% invW
	#output A and B
	# write.table(A, paste(dir,"/A.txt",sep=""), row.names=F, col.names=F, sep="\t")
	# write.table(B, paste(dir,"/B.txt",sep=""), row.names=F, col.names=F, sep="\t")
	return(A)
}

node_density <- function(num_nodes, edge_density){
	noise <- 0.3
  	num_samples <- 500
  	num_basis <- c(3, 5, 7)

	obj_num_basis <- 5  # 低维表示基的个数
  	# 将数组转换为字符串并去除空格
  	str <- paste(c(num_basis, obj_num_basis), collapse = "")
  	file_path <- '/home/zh/zhangheng_file/RNWcode_python_2/data/'
  	file_name <- sprintf('synth_myzh_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s.mat',
    	num_nodes, num_samples, edge_density, as.character(noise), str)
  	data <- readMat(paste0(file_path, file_name))
  	time_series_data <- data[["time.series.data"]]
  	times <- data[['times']]
  	true_graph <- data[['S']]
  	sizes <- dim(time_series_data)
  	num_node <- sizes[2]
  	time_len <- sizes[3]
  	num_omics <- sizes[4]

	all_graph <- array(0, dim = c(num_node, num_node, num_omics))
  	for(omics_idx in 1:num_omics){
    	data_omics <- time_series_data[, , , omics_idx]
    	data_node <- apply(data_omics, MARGIN = c(2,3), FUN = mean)
    	all_graph[, , omics_idx] <- SCODE(data_node, as.vector(times))
  	}
	graph <- apply(all_graph, MARGIN = c(1, 2), FUN = sum)
  	result <- perfromance(true_graph, graph)
  	accuracy <-  result$accuracy
  	precision <- result$precision
  	recall <- result$recall
  	f1_score <- result$f1_score
  	TPR <- result$tpr
  	FPR <- result$fpr
  	AUC <- result$auc
  	return(AUC)

}


num_nodes_set <- c(50, 100)
edge_density_set <- c(0.1, 0.3, 0.5)
AUC_mean <- matrix(0,3,3)
std_mean <- matrix(0,3,3)
for(node_idx in seq_along(num_nodes_set)){
  for(edge_idx in seq_along(edge_density_set)){
    num_nodes <- num_nodes_set[node_idx]
    edge_density <- edge_density_set[edge_idx]
    AUC <- node_density(num_nodes, edge_density)
    for(ci in 1:4){
      print(c(node_idx, edge_idx, ci))
      AUC <- rbind(AUC, node_density(num_nodes, edge_density))
    }
    all_mean <-  colMeans(AUC)
    max_value <- max(unlist(all_mean))
    max_idx <- which.max(unlist(all_mean))
    column_sd <- apply(AUC, 2, sd)
    AUC_mean[node_idx, edge_idx] <- max_value
    std_mean[node_idx, edge_idx] <- column_sd[max_idx]
  }

}
print(AUC_mean)