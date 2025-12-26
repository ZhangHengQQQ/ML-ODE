library(pROC)
library(fda)
library(gglasso)
library(MASS)
library(igraph)

SAODE <- function(data.all.note, time.grad=seq(0,1,length.out = nrow(data.all.note)), num_basis1=5, num_basis2=10, lambda=0.01){
  num_node <- ncol(data.all.note)
  graph <- matrix(0, nrow = num_node, ncol = num_node)
  # Step 1: Nonparametric Smoothing
  # data.all.note <- data_m[[1]]
  fitted_values <- matrix(0, nrow = length(time.grad), ncol = num_node)
  derivative_values <- matrix(0, nrow = length(time.grad), ncol = num_node)
  # df <- 5
  # 使用样条基
  # basis1 <- bs(time.grad, df=num_basis1)
  # basis_deriv <- dbs(time.grad, df=num_basis1)
  # for(i in 1:num_node){
  #   fit_result <- lm(data.all.note[,i] ~ basis1)
  #   fitted_values[, i] <- predict(fit_result, newdata=data.frame(time=time.grad))
  #   derivative_values[, i] <- basis_deriv %*% coef(fit_result)[-1]
  # }
  # 使用傅里叶基
  fourier_basis <- create.fourier.basis(rangeval = c(0, 1), nbasis = num_basis1)
  for(i in 1:num_node){
    smooth_fit <- smooth.basis(time.grad, data.all.note[,i], fourier_basis)
    fitted_values[, i] <- eval.fd(time.grad, smooth_fit$fd)
    derivative_values[, i] <- eval.fd(time.grad, smooth_fit$fd, Lfdobj=1)
  }


  # Step 2: Pseudo-Sparse Additive Model
  # K <- 10
  X <- bs(fitted_values[, 1], df=num_basis2)
  for(i in 2:num_node){
    X <- cbind(X, bs(fitted_values[, i], df=num_basis2))
  }
  for(node_idx in 1:num_node){
    # Step 3: Group LASSO
    group <- rep(1:(num_node-1), each = num_basis2)

    col_idx <- ((node_idx-1) * num_basis2 + 1) : (node_idx * num_basis2)
    # X_temp <- X[,-col_idx]

    fit_initial <- gglasso(x = X[,-col_idx], y = derivative_values[, node_idx], group = group, loss = "ls", lambda = lambda)

    # Step 4: Adaptive Group LASSO
    beta_initial <- coef(fit_initial)
    beta_initial <- beta_initial[-1]

    # epsilon <- 1e-5  # 小常数以避免除零
    # weights <- sapply(unique(group), function(g) {
    #   group_indices <- which(group == g)
    #   1 / (norm(as.matrix(beta_initial[group_indices]), type = '2') + epsilon)
    #   })
    # fit_adaptive <- gglasso(x = X, y = derivative_values[, node_idx], group = group, loss = "ls", pf = weights, lambda = lambda)
    # beta_final <- coef(fit_adaptive)
    # beta_final <- beta_final[-1]
    # 按组计算二范数
    group_norms <- sapply(unique(group), function(g) {
      group_indices <- which(group == g)
      norm(as.matrix(beta_initial[group_indices]), type = '2')
    })

    # 打印每个组的二范数
    cidx <- 1:num_node

    graph[node_idx, cidx[-node_idx]] <- group_norms

  }
  return(graph)
}


real_data_performance <- function(RNet, cell_type, data_dir = "real_data/data") {
  label_name <- c(
    "label_DoRothEA",
    "label_KEGG",
    "label_RegNetwork",
    "label_TRRUST"
  )
  
  label_set <- vector("list", length(label_name))
  ACC <- vector("list", length(label_name))
  F1  <- vector("list", length(label_name))
  FPR <- vector("list", length(label_name))
  TPR <- vector("list", length(label_name))
  AUC <- vector("list", length(label_name))
  
  for (i in seq_along(label_name)) {
    file_path <- file.path(data_dir, paste0(label_name[i], "_", cell_type, ".csv"))
    
    # MATLAB: readtable 后取第2:end列作为 label 矩阵；第1列是 index
    T <- read.csv(file_path, check.names = FALSE)
    label_set[[i]] <- as.matrix(T[, -1, drop = FALSE])
    
    perf <- performance(label_set[[i]], RNet)
    ACC[[i]] <- perf$ACC
    F1[[i]]  <- perf$F1
    FPR[[i]] <- perf$FPR
    TPR[[i]] <- perf$TPR
    AUC[[i]] <- perf$AUC
  }
  
  list(
    ACC = ACC, F1 = F1, FPR = FPR, TPR = TPR, AUC = AUC,
    label_set = label_set, label_name = label_name
  )
}


performance <- function(Label, RNet) {
  if (!all(dim(Label) == dim(RNet))) {
    stop("Label and RNet must have the same dimensions.")
  }
  
  n <- nrow(Label)
  idx <- diag(TRUE, n)
  
  Label_vec <- as.vector(Label)
  RNet_vec  <- abs(as.vector(RNet))
  idx_vec   <- as.vector(idx)
  
  # MATLAB: 去掉对角线
  Label_vec <- Label_vec[!idx_vec]
  RNet_vec  <- RNet_vec[!idx_vec]
  
  # 保证是 0/1
  Label_vec <- as.integer(Label_vec)
  
  # -------- ROC / AUC：优先用 pROC；不可用则用纯R实现 --------
  roc_obj <- pROC::roc(
    response  = Label_vec,
    predictor = RNet_vec,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  
  thresholds <- roc_obj$thresholds
  TPR <- roc_obj$sensitivities
  FPR <- 1 - roc_obj$specificities
  AUC <- as.numeric(pROC::auc(roc_obj))
  
  # MATLAB: 对每个阈值 T(i)，把 RNet < T(i) 置0，再算 ACC/F1
  ACC <- numeric(length(thresholds))
  F1  <- numeric(length(thresholds))
  
  for (i in seq_along(thresholds)) {
    Rr <- RNet_vec
    Rr[Rr < thresholds[i]] <- 0
    
    cr <- classification_result(Label_vec, Rr)
    ACC[i] <- cr$accuracy
    F1[i]  <- cr$f1_score
  }
  
  list(ACC = ACC, F1 = F1, FPR = FPR, TPR = TPR, AUC = AUC, T = thresholds)
}

classification_result <- function(true_labels, predicted_scores) {
  predicted_labels <- as.integer(predicted_scores != 0)
  
  TP <- sum(true_labels == 1 & predicted_labels == 1)
  TN <- sum(true_labels == 0 & predicted_labels == 0)
  FP <- sum(true_labels == 0 & predicted_labels == 1)
  FN <- sum(true_labels == 1 & predicted_labels == 0)
  
  total <- TP + TN + FP + FN
  accuracy <- if (total == 0) NA_real_ else (TP + TN) / total
  
  precision <- if ((TP + FP) == 0) 0 else TP / (TP + FP)
  recall    <- if ((TP + FN) == 0) 0 else TP / (TP + FN)
  
  f1_score <- if ((precision + recall) == 0) 0 else 2 * (precision * recall) / (precision + recall)
  
  list(accuracy = accuracy, f1_score = f1_score)
}


SCODE <- function(X, pseudotime) {
  set.seed(2026)
  maxite <- 1000
  maxB <- 1.0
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
    # for(i in 1:tfnum){
    #   X.lm <- lm(X[i,] ~ t(Z)-1)
    #   for(j in 1:pnum){
    #     W[i,j] <- X.lm$coefficients[j]
    #   }
    #   WZ[i,] <- W[i,] %*% Z
    # }
    
    # A <- t(Z)  # 设计矩阵：n × p（假设 X[i,] 的长度 = n）
    # for (i in seq_len(tfnum)) {
    #   y <- as.numeric(X[i, ])
    #   # 极小范数最小二乘解：beta = pinv(A) %*% y
    #   beta <- as.vector(MASS::ginv(A) %*% y)
    #   # 等价于原来 W[i,j] <- X.lm$coefficients[j]
    #   W[i, ] <- beta
    #   # 等价于原来 WZ[i,] <- W[i,] %*% Z
    #   WZ[i, ] <- W[i, ] %*% Z
    # }

    A <- t(Z)
    lambda <- 1
    for (i in seq_len(tfnum)) {
      y <- as.numeric(X[i, ])
      beta <- solve(t(A) %*% A + lambda * diag(ncol(A)), t(A) %*% y)
      W[i, ]  <- as.vector(beta)
      WZ[i, ] <- W[i, ] %*% Z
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



generate_connected_grn <- function(
  n_genes = 50,
  tf_ratio = 0.1,
  n_modules = 3,
  edge_density = 0.05,
  self_loop_prob = 0.05,
  feedforward_prob = 0.1
){
  gene_names <- paste0("Gene", 1:n_genes)
  n_tfs <- ceiling(n_genes * tf_ratio)
  tf_genes <- gene_names[1:n_tfs]
  target_genes <- gene_names[(n_tfs+1):n_genes]

  module_assign <- sample(1:n_modules, n_genes, replace = TRUE)

  adj_matrix <- matrix(0, nrow=n_genes, ncol=n_genes)
  rownames(adj_matrix) <- colnames(adj_matrix) <- gene_names

  ### Step1: 生成“骨架网络”，确保无孤立点 ###
  # 每个target gene 至少被1个TF调控
  for(g in target_genes){
    tf <- sample(tf_genes, 1)
    adj_matrix[tf, g] <- runif(1, -1, 1)
  }
  # 每个TF至少调控1个target
  for(tf in tf_genes){
    g <- sample(target_genes, 1)
    adj_matrix[tf, g] <- runif(1, -1, 1)
  }

  # 目前骨架边数
  base_edges <- sum(adj_matrix!=0)

  ### Step2: 计算目标边数 ###
  total_possible_edges <- n_tfs * (n_genes - 1) # TF->所有其他基因（不含自己）
  target_edges <- round(edge_density * total_possible_edges)
  extra_edges_needed <- max(0, target_edges - base_edges)

  ### Step3: 随机添加剩余的边(模块内优先) ###
  for(m in 1:n_modules){
    module_genes <- gene_names[module_assign == m]
    module_tfs <- intersect(module_genes, tf_genes)
    module_targets <- module_genes

    if(length(module_tfs) > 0){
      for(tf in module_tfs){
        # 随机决定添加多少额外边
        k <- rpois(1, lambda = 2)
        k <- min(k, length(module_targets))
        if(k>0){
          new_targets <- sample(module_targets, k)
          adj_matrix[tf, new_targets] <- runif(k, -1, 1)
        }
      }
    }
  }

  # 如果还不够，跨模块添加剩余边
  while(sum(adj_matrix!=0) < target_edges){
    tf <- sample(tf_genes, 1)
    tg <- sample(target_genes, 1)
    if(adj_matrix[tf,tg]==0){
      adj_matrix[tf,tg] <- runif(1,-1,1)
    }
  }

  ### Step4: 自调控 ###
  self_loops <- sample(tf_genes, size = ceiling(length(tf_genes)*self_loop_prob))
  for(tf in self_loops){
    adj_matrix[tf, tf] <- runif(1, -1, 1)
  }

  ### Step5: 添加 feed-forward motifs ###
  ff_count <- ceiling(feedforward_prob * n_tfs)
  for(i in 1:ff_count){
    A <- sample(tf_genes, 1)
    B <- sample(tf_genes, 1)
    C <- sample(target_genes, 1)
    adj_matrix[A, B] <- runif(1, -1, 1)
    adj_matrix[B, C] <- runif(1, -1, 1)
    adj_matrix[A, C] <- runif(1, -1, 1)
  }
  adj_matrix <- abs(adj_matrix)

  ### 转换成调控表 ###
  edges <- which(adj_matrix != 0, arr.ind = TRUE)
  regulation_table <- data.frame(
    Target    = gene_names[edges[,2]],
    Regulator = gene_names[edges[,1]],
    Strength  = adj_matrix[edges]
  )

  g <- graph_from_data_frame(data.frame(
    Regulator = gene_names[edges[,1]],
    Target    = gene_names[edges[,2]],
    Strength  = adj_matrix[edges]
  ), directed = TRUE, vertices = data.frame(name=gene_names))

  return(list(
    adj_matrix = adj_matrix,
    regulation_table = regulation_table,
    g = g,
    tf_genes = tf_genes,
    target_genes = target_genes,
    module_assign = module_assign,
    final_edge_density = sum(adj_matrix!=0)/total_possible_edges
  ))
}

