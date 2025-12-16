library(MASS)
# library(akima)
# library(gss)


################################################################################

pipeline.lin <-  function(dat,tt,rr,
    logtran=TRUE,thresh=FALSE,thresh.level=NULL,sig.percent=0.1,                                                       # input for step 0
    miss=0,bwxcov=c(0,0),ngrid=51,ngrid1=30,kern=c("gauss","epan","rect"),error=1,selection_k="FVE",FVE_threshold=0.9, # input for FPCA
    H0="mean",delta="auto",permute=1,B=1000,p.adjust.methods="BH",FDR=0.05,top=1000,                                   # input for hypothesis test
    standard=TRUE,nclust=NULL,max.clust=50,rss.thresh=0.75,iter.max=1000,nstart=10,                                    # input for clustering
    smooth.str=c("longi","indep"),smooth.tune=NULL,tout=seq(min(tt),max(tt),length=100),                               # input for smoothing
    input.fun=NULL,augment=FALSE,augment.size=10*length(tout),lambda=c(0.0001,0.05,0.0001),                            # input for variable selection
    a=3.7,eps=1e-5,select.method=c("BIC","AIC","EBIC","GCV"),weight=c(NULL,"trunc","sin"),
    verbose="on")
#############
### INPUT ###
# dat: n*m data matrix, with missing values denoted as NA; each row corresponds to one gene
# tt: length mm vector, unique time points
# rr: number of repetitions at each unique time point
# logtran: if TRUE, log2 transformation is carried out
# thresh: if TRUE, genes with all values below thresh.level are removed before futher analysis
# thresh.level: threshold value; used when thresh = TRUE
# sig.percent: a positive number before 0 and 1, indicating the proportion of genes with 
#              the largest interquantile ranges used for computing the signal-to-noise ratio (SNR);
#              SNR = signal/noise-1, where noise is calculated as the median of row-wise variance and
#              signal is calculated as the median of the variances of the top sig.percent genes with largest interquantile ranges
#-------------------------------------------------------------------------------
# miss: 0-1 indicator for whether the data have missing values
# bwxcov: bandwidth for smoothing the covariance function;
#         default c(0,0), choose the bandwidth by generalized cross-validation (GCV).
# ngrid: number of support points for output time grid
# ngrid1: number of support points for the covariance surface in the GCV procedure
# kern: a character string to define the kernel to use in the smoothing;
#       options include: "gauss" Gaussian kernel (default)
#                        "epan" Epanechnikov kernel
#                        "rect" Rectangular kernel
# error: 0-1 indicator for additional measurement errors
# selection_k: the method of choosing the number of principal components;
#              "FVE" (fraction of variance explained) : use scree plot
#                           approach to select number of principal
#                           components), see "FVE_threshold" below;
#              positive integer K: user-specified number of principal components
# FVE_threshold: a positive number between 0 and 1; It is used with the option 
#                selection_k = "FVE" to select the number of principal components 
#                that explain at least "FVE_threshold" of total variation
#-------------------------------------------------------------------------------
# H0: "mean" null hypothesis is that the time course data are equal to the mean;
#     "base" null hypothesis is that the time course data are equal to the baseline
# delta: small nonnegative constant used in the modified F-statistics to stabilize 
#        the variance; if is 0, the regular F statistics are used; 
#        default is "auto", the program uses the estimated measurement error variance (see 
#        output sigma in PCA)
# permute: 1 for permutation test, which returns a list of significant genes with certain FDR
#          This option is used with arguments B, p.adjust.methods and FDR;
#          0 for ranking, which returns a list of top ranked genes (used with argument top)
# B: number of permutations
# p.adjust.methods: multiple testing ajustment method to be used; options include:
#        c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY","fdr", "none");
#        see ?p.adjust for more details
# FDR: level of false discovery rate (default is 0.05)
# top: the number of top ranked genes to be selected; it is used with permute = 0
#-------------------------------------------------------------------------------
# standard: if TRUE, a gene(row)-wise standardization is applied
# nclust: number of clusters; if NULL, try all the numbers in clust.range and select 
#         the final number of clusters as the minimum K such that the percentage of
#         variance explained exceeds rss.thresh
# max.clust: the maximum numbers of clusters to try if nclust = NULL
# rss.thresh: a positive value between 0 and 1; it is used when nclust = NULL to determine the number of clusters
# iter.max: the maximum number of iterations allowed
# nstart: the number of random starts in Kmeans algorithm
#         see ?kmeans for more details 
#-------------------------------------------------------------------------------
# smooth.str: sampling scheme of the data, "indep" = independent, "longi" = longitudinal (default).
#             for independent data, smoothing spline is used to estimate the mean expression curve 
#             for each gene; for longitudinal data, smoothing spline ANOVA is used.
# smooth.tune: method for smoothing parameter selection; 
#              if dat.str = "indep", method = "gcv" for GCV (default), or "cv" for CV;
#              if dat.str = "longi", method = "gcv" for GCV (default), or "gml" for GML (REML), 
#                               or "mcl" for Mallows' CL.
# tout: time grid for output smoothed curves 
#-------------------------------------------------------------------------------
# input.fun: matrix with 2 rows; the first rwo is the time grid and the second is the input function;
#            the input function will be interplated to the same time grid as the smoothed curves
# augment: if TRUE, the number of time points for the smoothed curves will be augmented to augment.size
# augment.size: the number of time points for the smoothed curves after augmentation; used with augment = TRUE
# lambda: length-3 vector (lambda0,lambda1,step), the min, max
#         and step length of lambda candidates used in the SCAD penalty 
# a: parameter in the SCAD penalty function
# eps: convergence tolerance
# select.method: 'GCV', 'AIC', 'BIC' (default) or 'EBIC' for model selection score
# weight: if NULL (default), no weight function used
#         if "trunc", truncate 5% of data at each end of the time interval 
#         if "sin", a sin function is used as the weight function
# verbose: "on" display diagnostic messages; "off" suppress diagnostic messages
##############
### OUTPUT ###
# SNR: signal-to-noise ratio
# eigens: estimated eigenfunctions (column)
# tout.eigens: time grid for eigenfunctions
# id.sig: index for significant genes (permute = 1) or top ranked genes (permute = 0),
#         sorted in the descending order of the test statistics
# gen.sig: gene names for significant genes (permute = 1) or top ranked genes (permute = 0),
#          sorted in the descending order of the test statistics
# nclust: number of clusters selected
# clust: a vector of integers with the same length as id.sig, indicating the cluster 
#        to which each significant gene is allocated
# center.sm: smoothed mean curve for each cluster (column)
# deriv.sm: estimated first derivative of the mean curve for each cluster (column) 
# tout.sm: time grid for center.sm and deriv.sm
# ode.int: intercept estimates for the linear ODE model
# ode.coef: estimated coefficient matrix for the linear ODE model;
#           if there is an input function, the last column includes the coefficients of the input function
#           for each node, and the last row includes the coefficients for the equation of the input
# ode.coefsd: standard deviations of ODE coefficients, excluding the intercept
# node.in: if there is an input function, this is the network nodes(clusts) that 
#          are affected by the input (nonzeros in the last column of coefs)
# node.out: if there is an input function, this is the network nodes (clusts) that 
#           affect the input (nonzeros in the last row of coefs)
# test.res: output from FPCAtest
# clust.res: output from Clust.kmeans
# smooth.res: output from GeneSmooth
# ode.res: output from secstep
{
  if(!is.matrix(dat)){
    dat <- as.matrix(dat)
  }
  N <- nrow(dat)
  M <- ncol(dat)
  m <- length(tt)
  
  if(is.null(row.names(dat))){
    row.names(dat) <- paste0("Gene", 1:N)
  }
  gen.nam <- row.names(dat)
  
  kern <- kern[1]
  smooth.str <- smooth.str[1]
  select.method <- select.method[1]
  weight <- weight[1]
  
  ### Step 0: log transformation, thresholding and compute signal-to-noise ratio
  if(verbose == "on"){
    cat("Step 0: log transformation, thresholding and signal-to-noise ratio \n")
  }
  if(logtran){
    dat <- log2(dat)
  }
  if(thresh){
    dat <- dat[rowSums(dat<thresh.level)<M,]
  }
  
  iqr <- apply(dat, 1, function(x) IQR(x, na.rm=TRUE))
  noise <- median(apply(dat, 1, function(x) var(x, na.rm=TRUE)))
  signal <- median(apply(dat[iqr>=quantile(iqr, probs=1-sig.percent),], 1, function(x) var(x, na.rm=TRUE))-noise)
  SNR <- signal/noise
  if(verbose == "on"){
    cat(paste("Signal-to-noise ratio:",SNR,"\n\n"))
  }
  
  ### Step I: FPCA and test for significant genes ###
  if(verbose == "on"){
    cat("Step I: FPCA and test for significant genes \n")
  }
  test.res <- FPCAtest(dat, tt, rr, miss, bwxcov, ngrid, ngrid1, kern, error, selection_k,
                       FVE_threshold, H0, delta, permute, B, p.adjust.methods, FDR, top, verbose)
  if(verbose == "on"){
    cat(paste("The number of significant genes selected:",length(test.res$id.sig),"\n\n"))
  }
  
  ### Step II: clustering ###
  if(verbose == "on"){
    cat("Step II: clustering \n")
  }
  dat.sig <- dat[test.res$id.sig,]
  clust.res <- Clust.kmeans(dat.sig, tt, rr, miss, standard, nclust, max.clust, rss.thresh, iter.max, nstart)
  if(verbose == "on"){
    cat(paste("The number of clusters selected:",clust.res$nclust,"\n\n"))
  }
  
  ### Step III: smoothing ###
  if(verbose == "on"){
    cat("Step III: smoothing \n\n")
  }
  dat.clust <- cbind(clust.res$clust, clust.res$dat.clust)
  smooth.res <- GeneSmooth(dat.clust, tt, dat.str=smooth.str, method=smooth.tune, tout=tout)
  
  ### Step IV: ODE network construction (variable selection) ###
  if(verbose == "on"){
    cat("Step IV: ODE network construction (variable selection) \n")
  }
  curv <- smooth.res$yfit
  tt.grid <- smooth.res$tout
  if(!is.null(input.fun)){
    input <- TRUE
    input.fun1 <- predict(interpSpline(input.fun[2,]~input.fun[1,]), tt.grid)$y
    curv <- cbind(curv, input.fun1)
  }else{ input <- FALSE }
  ode.res <- secstep(curv, tt.grid, input, augment=augment, augment.size=augment.size, lambda=lambda,
                     betaint=rep(0,ncol(curv)), a=a, eps=eps, select.method=select.method, weight=weight)
  
  ### Step V: ODE model refinement (to be completed by Patrice) ###
  #if(verbose == "on"){
  #  cat("\n Step IV: ODE network refinement \n")
  #}
  
  return(list(SNR=SNR,eigens=test.res$PCA.res$eigens,tout.eigens=test.res$PCA.res$out21,
      id.sig=test.res$id.sig,gen.sig=test.res$gen.sig,nclust=clust.res$nclust,
      clust=clust.res$clust,center.sm=smooth.res$yfit,deriv.sm=ode.res$FrstD,
      tout.sm=clust.res$tout,ode.int=ode.res$intercept,ode.coef=ode.res$coefs,
      ode.coefsd=ode.res$std,node.in=ode.res$node.in,node.out=ode.res$node.out,
      test.res=test.res,clust.res=clust.res,smooth.res=smooth.res,ode.res=ode.res))
}


################################################################################
### FPCA and hypothesis test ###

FPCAtest <- function(y, tt, rr,
                     miss=0, bwxcov=c(0,0), ngrid=51, ngrid1=30, kern="gauss", error=1, selection_k="FVE", FVE_threshold=0.9,
                     H0="mean", delta="auto", permute=1, B=1000, p.adjust.methods="BH", FDR=0.05, top=1000,
                     verbose="on")
### INPUT ###
# y: n*m data matrix, with missing values denoted as NA.
# tt: length mm vector, unique time points.
# rr: number of repetitions at each unique time point.
# miss: 0-1 indicator for whether the data have missing values.
# Please refer to function PCA for "bwxcov" to "FVE_threshold"
#
# H0: "mean" null hypothesis is that the time course data are equal to the mean;
#     "base" null hypothesis is that the time course data are equal to the baseline.
# delta: small nonnegative constant used in the modified F-statistics to stabilize 
#        the variance; if is 0, the regular F statistics are used; 
#        default is "auto", the program uses the estimated measurement error variance (see 
#        output sigma in PCA).
# permute: 1 for permutation test, which returns a list of significant genes with certain FDR
#          This option is used with arguments "B", "p.adjust.methods", "FDR".
#          0 for ranking, which returns a list of top ranked genes. Used with argument "top"
# B: number of permutations
# p.adjust.methods: multiple testing ajustment method to be used; options include:
#        c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY","fdr", "none");
#        see ?p.adjust for more details.
# FDR: level of false discovery rate
# top: the number of top ranked genes to be selected. Used with "permute = 0".
# verbose: "on" display diagnostic messages; "off" suppress diagnostic messages.
### OUTPUT ###
# PCA.res: output from PCA
# p: vector of p-values
# stat: vector of statistics
# id.sig: index for significant genes (permute = 1) or top ranked genes (permute = 0)
# gen.sig: gene names for significant genes (permute = 1) or top ranked genes (permute = 0)
{
  if(!is.matrix(y)){
    y <- as.matrix(y)
  }
  if(is.null(row.names(y))){
    row.names(y) <- paste0("Gene", 1:N)
  }
    
  res <- PCA(y, tt, rr, miss, bwxcov, ngrid, ngrid1, kern, error, selection_k, FVE_threshold, verbose)
  stat.res <- getstat(res, y, tt, rr, miss, H0, delta)
  stat <- stat.res$stat
  if(permute == 1){
    r <- permtest(res, dat, tt, rr, stat.res, miss, H0, B)
    p <- r$p
    id.sig <- r$id.sig
  }else{
    p <- NULL
    id.sig <- order(stat, decreasing=T)[1:top]
  }
  gen.sig <- row.names(y)[id.sig]
    
  list(PCA.res=res,p=p,stat=stat,id.sig=id.sig,gen.sig=gen.sig)
}


getstat <- function(res, y, tt, rr, miss=0, H0="mean", delta="auto")
# delta: small nonnegative constant used in the modified F-statistics to stabilize 
#        the variance; if is 0, the regular F statistics are used; 
#        default is "auto", the program uses the estimated measurement error variance (see 
#        output sigma in PCA).
{
    n <- nrow(y)
    m <- ncol(y)
    mm <- length(tt)
    rr1 <- rep(1:mm, rr)
    mu <- res$mu
    yfit = res$yfit_orig
    if(delta=="auto"){ delta = res$sigma }
    
    if(H0 == "mean"){
      ss0 = rowSums((y-matrix(rep(mu,m),,m))^2,na.rm=T)
      ss1 = rowSums((y-yfit)^2,na.rm=T)
      stat = (ss0-ss1)/(ss1+delta)
    }else{
      ss0 = rowSums((y-matrix(rep(yfit[,1],m),,m))^2,na.rm=T)
      ss1 = rowSums((y-yfit)^2,na.rm=T)
      stat = (ss0-ss1)/(ss1+delta)
    }
    list(stat=stat,delta=delta)
}


permtest = function(res,y,tt,rr,stat.res,miss=0,H0="mean",B=1000,p.adjust.methods="BH",FDR=0.05)
### INPUT ###
# res: output from PCA.
# y: n*m data matrix, with missing values denoted as NA.
# tt: length mm vector, unique time points.
# rr: number of repetitions at each unique time point.
# stat.res: output from function getstat
# miss: 0-1 indicator for whether the data have missing values.
# H0: "mean" null hypothesis is that the time course data are equal to the mean;
#     "base" null hypothesis is that the time course data are equal to the baseline.
# B: number of permutations
# p.adjust.methods: multiple testing ajustment method to be used; options include:
#        c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY","fdr", "none");
#        see ?p.adjust for more details.
# FDR: level of false discovery rate
### OUTPUT ###
# p: vector of pvalues
# stat: vector of statistics
# id.sig: index for significant genes 
{
    if(!is.matrix(y)){
      y = as.matrix(y)
    }
    
    n = nrow(y)
    m = ncol(y)
    mm = length(tt)
    rr1 = rep(1:mm,rr)
    mu = res$mu
    yfit = res$yfit_orig

    stat = stat.res$stat
    ss = sort(stat,index.return=T)
    edge = c(min(stat)-1e+10,ss$x,max(stat)+1e+10)
    delta = stat.res$delta
    
    nbt = rep(0,length=length(edge)-1)
    if(H0 == "mean"){
      ss0 = rowSums((y-matrix(rep(mu,m),,m))^2,na.rm=T)
      for(i in 1:B){
        tmp = sample(1:mm)
        tmprr = rr[tmp]
        ind = sapply(1:mm,function(j) which(rr1==tmp[j]))
        samp = y[,unlist(ind)]
        sampfit = PCApred(res,samp,tt,tmprr,miss)$yfit_orig
        ss1bt = rowSums((samp-sampfit)^2,na.rm=T)
        bt = (ss0-ss1bt)/(ss1bt+delta)
        nbt = nbt+hist(bt,breaks=edge,plot=F)$count
      }
    }else{
      for(i in 1:B){
        tmp = sample(1:mm)
        tmprr = rr[tmp]
        ind = sapply(1:mm,function(j) which(rr1==tmp[j]))
        samp = y[,unlist(ind)]
        sampfit = PCApred(res,samp,tt,tmprr,miss)$yfit_orig
        ss0bt = rowSums((samp-matrix(rep(sampfit[,1],m),,m))^2,na.rm=T)
        ss1bt = rowSums((samp-sampfit)^2,na.rm=T)
        bt = (ss0bt-ss1bt)/(ss1bt+delta)
        nbt = nbt+hist(bt,breaks=edge,plot=F)$count
      }
    }   
    
    p = 1-cumsum(nbt[-length(nbt)])/(n*B)
    p = p[sort(ss$ix,index.return=T)$ix]
    p.adj = p.adjust(p,method=p.adjust.methods)
    id.sig = which(p.adj<=FDR)
    id.sig = id.sig[order(stat[id.sig],decreasing=T)]

    list(p=p,stat=stat,id.sig=id.sig)
}


PCA = function(y,tt,rr,miss=0,bwxcov=c(0,0),ngrid=51,ngrid1=30,kern="gauss",error=1,
               selection_k="FVE",FVE_threshold=0.9,verbose="on")
### INPUT ###
# y: n*m data matrix, with missing values denoted as NA.
# tt: length mm vector, unique time points.
# rr: number of repetitions at each unique time point.
# miss: 0-1 indicator for whether the data have missing values.
# bwxcov: bandwidth for smoothing the covariance function;
#         default c(0,0), choose the bandwidth by generalized cross-validation (GCV).
# ngrid: number of support points for output time grid
# ngrid1: number of support points for the covariance surface in the GCV procedure.
# kern: a character string to define the kernel to use in the smoothing;
#       options include: "gauss" Gaussian kernel (default)
#                        "epan" Epanechnikov kernel
#                        "rect" Rectangular kernel
# error: 0-1 indicator for additional measurement errors.
# selection_k: the method of choosing the number of principal components;
#              "FVE" (fraction of variance explained) : use scree plot
#                           approach to select number of principal
#                           components), see "FVE_threshold" below;
#              positive integer K: user-specified number of principal components.
# FVE_threshold: a positive number between 0 and 1; It is used with the option 
#                selection_k = "FVE" to select the number of principal components 
#                that explain at least "FVE_threshold" of total variation.
# verbose: "on" display diagnostic messages; "off" suppress diagnostic messages.
### OUTPUT ###
# noeig: number of selected principal components.
# sigma: estimate of measurement error variance.
# lambda: estimated eigenvalues.
# phi: estimated eigenfunctions at original time points tt.
# eigens: estimated eigenfunctions at output time grid out21.
# xi: estimated principal component scores.
# mu: mean level of each subject (each row of y).
# xcov: smoothed covariance function, corresponding to grid out21.
# bw_xcov: bandwidth for smoothed covariance.
# xcovfit: fitted covariance function, based on truncated estimate of eigenvalues
#          ("lambda") and eigenfunctions ("eigens"), corresponding to out21.
# FVE: fraction of variance explained.
# yfit: fitted curves for each subject, corresponding to out21.
# yfit_orig: fitted curves evaluated at the same time points as original y.
# out21: output time grid.
{
  if(!is.matrix(y)){
    y = as.matrix(y)
  }
  n = nrow(y)
  m = ncol(y)
  mm = length(tt)
  
  mu = rowMeans(y,na.rm=T)
  cy = y-matrix(rep(mu,m),nrow=n,ncol=m)
  # calculate raw covariance from centered y
  rcov = rawcov(cy,tt,rr,miss)
  
  # select bandwidth by GCV
  if(bwxcov[1] == 0 || bwxcov[2] == 0){
      bw_xcov = gcv_mullwlsn(tt,ngrid1,miss,error,kern,rcov,verbose)$bw_xcov
          
      if(any(is.na(bw_xcov))){
          cat("Error: FPCA is aborted because the observed data is too sparse to estimate the covariance function!\n")
             return(NULL)
          }
      bw_xcov = adjustBW2(kern,bw_xcov,1,0,miss,verbose)       
  }else if(all(bwxcov > 0)){
      bw_xcov = bwxcov 
  }else if(bwxcov[1] < 0 || bwxcov[2] < 0){
      cat("Error: Bandwidth choice for the covariance function must be positive!\n")
      return(NULL)
  }

  # smooth raw covariance
  out21 = seq(min(tt),max(tt),length=ngrid)
  rcov1 = rcov
  if(error == 1){
     tpairn = rcov1$tpairn
     tneq = tpairn[1,] != tpairn[2,]
     cyy = rcov1$cyy
     rcov1$tpairn = tpairn[,tneq]
     rcov1$cxxn = cyy[tneq]
     rcov1$win = rep(1,len = length(rcov1$cxxn))
     if(miss == 1){
        rcov1$count = rcov1$count[tneq]
     }
  }
  
  if(miss == 1){  #smooth raw covariance
     r = mullwlsk(bw_xcov,kern,rcov1$tpairn,rcov1$cxxn,rcov1$win,out21,out21,rcov1$count) 
  }else{             #smooth raw covariance
     r = mullwlsk(bw_xcov,kern,rcov1$tpairn,rcov1$cxxn,rcov1$win,out21,out21)
  }
  invalid = r$invalid
  xcov = r$mu
  xcov = (xcov+t(xcov))/2
   
   # select number of components
   if(invalid == 0){
     r = no_FVE(xcov,FVE_threshold)    
     no_opt = r$no_opt
     FVE = r$FVE
   }else{
     cat("FPCA is aborted because enough points to estimate the smooth covariance function!\n")
     return(NULL)
   }
   
   pc_options = c("FVE","user")
   if(selection_k == "FVE"){
       k_id = 1; 
   }else if(is.numeric(selection_k) && selection_k > 0){
     no_opt = selection_k;
     k_id = 2;
   }else{
     cat(paste('"selection_k" must be a positive integer! Reset to "FVE" method with threshold =', FVE_threshold, '!\n'))
     k_id = 1; 
   }
   
   if(verbose == "on"){
        cat(paste("Best number of principal components selected by ", pc_options[k_id]," : ", no_opt, ".\n", sep = ""))
        if(k_id != 1){
            cat(paste("It accounts for ", round(FVE[no_opt], digits = 4)*100, "% of total variation.\n", sep = ""))
        }else{
            cat(paste("It accounts for ", round(FVE[no_opt], digits = 4)*100, "% of total variation (threshold = ", FVE_threshold, ").\n", sep = ""))
        }
        cat(paste("FVE calculated from ", ngrid, " possible eigenvalues: \n", sep = ""))
        print(FVE)
   }
   
   # compute the eigenvalues, eigenfunctions and fitted covariance
   if(error == 1){
     r = pc_covE(tt,bw_xcov,ngrid,1,kern,rcov)
     invalid = r$invalid
     sigma = r$sigma

     if(invalid == 0){
         r = getEigens(xcov,tt,out21,no_opt,1)
         lambda = r$lambda
         phi = r$phi
         eigens = r$eigens
         if(length(lambda)==1){
             xcovfit = lambda*eigens%*%t(eigens)
         }else{    
             xcovfit = eigens%*%diag(lambda)%*%t(eigens)
         }
         rm(r)
     }else{
         lambda = NULL; phi = NULL; eigens = NULL; xcovfit = NULL
     }
   }else{
     sigma = NULL
     r = getEigens(xcov,tt,out21,no_opt,1)
     lambda = r$lambda
     phi = r$phi
     eigens = r$eigens
     xcovfit = eigens%*%diag(lambda)%*%t(eigens)
     rm(r)
  }
  
  # compute the principal component scores
  phi1 = sapply(1:no_opt,function(i) rep(phi[,i],rr))
  w = ginv(t(phi1)%*%phi1)
  if(miss == 1){
    if(no_opt == 1){
      xi = matrix(sapply(1:n,function(i) cy[i,!is.na(y[i,])]%*%phi1[!is.na(y[i,]),]%*%w),nrow=n)
    }else{
      xi = t(sapply(1:n,function(i) cy[i,!is.na(y[i,])]%*%phi1[!is.na(y[i,]),]%*%w))
    }
  }else{
    xi = cy%*%phi1%*%w
  }
  yfit_orig = matrix(rep(mu,m),,m)+xi%*%t(phi1)
  yfit = matrix(rep(mu,ngrid),,ngrid)+xi%*%t(eigens)
  
  list(noeig=no_opt,sigma=sigma,lambda=lambda,phi=phi,eigens=eigens,xi=xi,mu=mu,
       xcov=xcov,bw_xcov=bw_xcov,xcovfit=xcovfit,FVE=FVE,yfit=yfit,
       yfit_orig=yfit_orig,out21=out21) 
}


PCApred = function(res,y,tt,rr,miss)
# res: output of PCA
{
    n = nrow(y)
    m = ncol(y)
    mm = length(tt)
    rr1 = rep(1:mm,rr)
    
    noeig = res$noeig
    out21 = res$out21
    phi = res$phi
    eigens = res$eigens
    
    mu = rowMeans(y,na.rm=T)
    cy = y-matrix(rep(mu,m),,m)
    phi1 = sapply(1:noeig,function(i) rep(phi[,i],rr))
    w = ginv(t(phi1)%*%phi1)
    if(miss == 1){
      #xi = t(sapply(1:n,function(i) cy[i,!is.nan(y[i,])]%*%phi1[!is.nan(y[i,]),]%*%w))
      if(noeig == 1){
        xi = matrix(sapply(1:n,function(i) cy[i,!is.na(y[i,])]%*%phi1[!is.na(y[i,]),]%*%w),nrow=n)
      }else{
        xi = t(sapply(1:n,function(i) cy[i,!is.na(y[i,])]%*%phi1[!is.na(y[i,]),]%*%w))
      }
    }else{
      xi = cy%*%phi1%*%w
    }
    yfit_orig = matrix(rep(mu,m),,m)+xi%*%t(phi1)
    yfit = matrix(rep(mu,length(out21)),,length(out21))+xi%*%t(eigens)
    
    list(yfit=yfit,yfit_orig=yfit_orig,xi=xi)    
}


adjustBW2 = function(kern=c("gauss","epan","rect","quar"),bw_xcov,npoly=nder+1,nder=0,miss=1,verbose="on")
{
    kern = kern[1]
    if(kern == "gauss"){
        if(miss == 0){
          bwxcov_fac = c(1.1,0.8,0.8)
        }else{
          bwxcov_fac = c(1.1, 1.2, 2)
        }
       if(nder > 2){
          facID = 3
       }else if(nder >= 0 && nder <= 2){
          facID = nder+1
       }else{
          facID = 1
       }
       bw_xcov = bw_xcov*bwxcov_fac[facID]
       if(verbose == "on")
         cat("Adjusted GCV bandwidth choice for COV function (npoly = ", npoly, "): (", bw_xcov[1],",", bw_xcov[2], ")\n")
    }
    bw_xcov   
}


gcv_mullwlsn = function(tt,ngrid=30,miss=1,error=1,kern=c("gauss","epan","rect","quar"),rcov,verbose="on")
{
   #library(akima)
   kern = kern[1]
   out1 = tt
   a0 = min(out1)
   b0 = max(out1)
   
   h0 = getMinb(tt,miss)
   if(kern == "gauss"){
      if(is.na(h0)){
         h0 = b0
      }
      h0 = h0*0.2
   }
   if(is.na(h0)){
       cat("Error: the data is too sparse, no suitable bandwidth can be found! Try Gaussian kern instead!\n")
       return(list(bw_xcov = NA, gcv = NA))
   }

   rcovcount = rcov$count
   if(error == 1){
      tpairn = rcov$tpairn
      tneq = tpairn[1,]!=tpairn[2,]
      cyy = rcov$cyy
      tpairn = tpairn[,tneq]
      cxxn=cyy[tneq]
      win= rep(1,len = length(cxxn))
      if(miss == 1){
          rcovcount = rcovcount[tneq]
      }
   }else{
       tpairn = rcov$tpairn
       cxxn = rcov$cxxn
       win = rcov$win
   }
   rm(rcov,cyy,tneq)
   N = length(cxxn)
   r = b0-a0
   rm(out1)

   qq = (r/(4*h0))^(1/9)
   bw = sort(qq^(0:9)*h0)                                                                                                                    
   bw = matrix(rep(bw,2),,2)                                                                                                                        
   k0 = mykern(0,kern)                                                                                                                           
   out21 = seq(a0,b0,len=ngrid)

   leave = 0
   nleave = 0
   tooSparse = 0

   while(leave == 0){
       gcv = rep(Inf,nrow(bw))
       for(k in 1:nrow(bw)){
          if(miss == 1){
            xcov = mullwlsk(bw=bw[k,],kern=kern,xin=tpairn,yin=cxxn,win=win,out1=out21,out2=out21,count=rcovcount)  
          }else{
            xcov = mullwlsk(bw=bw[k,],kern=kern,xin=tpairn,yin=cxxn,win=win,out1=out21,out2=out21)
          }
          invalid = xcov$invalid
          xcov = xcov$mu
         
          if(invalid != 1){
               o21 = expand.grid(out21,out21)
               xcov = as.vector(xcov)
               #require package akima for 2-D interpolation
               #it seems to me that only linear interpolation works
               #do not allow extrapolation
               newxcov =interpp(o21[,1],o21[,2],xcov,tpairn[1,],tpairn[2,])$z
               
               rm(xcov)
               if(miss == 1){
                   cvsum = sum((cxxn/rcovcount-newxcov)^2)
               }else{
                   cvsum = sum((cxxn-newxcov)^2)
               }
               rm(newxcov)  
               bottom = 1-(1/N)*((r*k0)/bw[k])^2
             
               gcv[k] = cvsum/(bottom)^2
               tmp = gcv[gcv != Inf]
               if(length(tmp) > 1 && gcv[k] > gcv[k-1]){
                    leave = 1
                    break
               }             
          }
       }
       
       if(all(gcv == Inf)){
           if(nleave == 0 && bw[10,1] < r){
                bw_xcov = bw[10,]
                tooSparse = 1
           }else{
                cat("Error: the data is too sparse, no suitable bandwidth can be found! Try Gaussian kern instead!\n");
                return(list(bw_xcov = NA, gcv = NA))
           }
       }else{
           bw_xcov = bw[which(gcv == min(gcv))[1],]
       }

       if(bw_xcov[1] == r){
           leave = 1
           cat("data is too sparse, optimal bandwidth includes all the data!You may want to change to Gaussian kern!\n")
       }else if(bw_xcov[1] == bw[10,1] && nleave == 0){
           if((tooSparse == 1) || (sum(gcv == Inf) == 9)){
               cat("data is too sparse, retry with larger bandwidths!\n")
               h0 = bw[10,1]*1.01
           }else{
              cat("Bandwidth candidates are too small, retry with larger choices now!\n")
              h0 = bw[9,1]
           }
           newr = seq(0.5,1,by = 0.05)*r
           id = which(h0 < newr)[1]
           qq = (newr[id]/h0)^(1/9)
           bw = sort(qq^(0:9)*h0);
           bw = matrix(rep(bw,2),,2)
           if(verbose == "on"){
              cat("New bwxcov candidates:\n")
              print(bw)
           }
       }else if(bw_xcov[1] < bw[10,1] || nleave > 0){
           leave = 1
       }
       nleave = nleave+1
  }
    
    if(kern != "gauss" && verbose == "on")
       cat(paste("GCV bandwidth choice for COV function : (", bw_xcov[1],",",bw_xcov[2],")\n", sep = ""))
    
    return(list(bw_xcov=bw_xcov,gcv=gcv))
}


getEigens = function(xcov,out1,out21,noeig,disp=FALSE)
{
  r = range(out21)
  h = (r[2]-r[1])/(length(out21)-1)
  
  ngrid = nrow(xcov)
    
  r = eigen(xcov)
  eigens = r$vectors
  d = r$values
  rm(r)
  
  idx = which(Im(d)!=0)      #find indices for imaginary eigenvalues
  if(length(idx) >  0){
      stop(paste(length(idx),"eigenvalues are complex. The estimated auto-covariance surface is not symmetric!"))
  }
  idx = which(d <= 0)
  if(length(idx) > 0){
       if(disp)
          cat(paste(length(idx), "real eigenvalues are negative or zero and are removed!\n"))
       eigens = eigens[,d>0]
       d = d[d>0]
  }
 
  if(noeig > length(d)){
    noeig = length(d)
    cat(paste("At most",noeig,"number of PC can be selected!\n"))
  }

  eigens = eigens[,1:noeig]
  if(!is.matrix(eigens))
     eigens = matrix(eigens,length(out21),noeig)
  d = d[1:noeig]
  eigens = eigens/sqrt(h)
  lambda = h*d
  
  for(i in 1:noeig){
      eigens[,i] = eigens[,i]/sqrt(romb2(out21,eigens[,i]^2))
      if(eigens[2,i] < eigens[1,i])
        eigens[,i] = -eigens[,i]
  }
  
  #interpolate from the normalized the eigenfunctions
  phi = interp11(out21,eigens,out1)

  #normalize smoothed eigenfunctions
  for(i in 1:noeig){
      phi[,i] = phi[,i]/sqrt(romb2(out1,phi[,i]^2))
  }
  list(lambda=lambda,phi=phi,eigens=eigens,noeig=noeig)  
}


getMinb = function(tt,miss=1,npoly=1)
{
   if(miss == 1){
      dstar = minb(tt,1+npoly)*2;
   }else{
      dstar = minb(tt,2+npoly)*1.5;
   }
   dstar
}


interp1 = function(x,y,newx = x,method="natural",nder = 0)
{
#use splinefun() in the stats package of R to perform 1-D interpolation
#default is used natual cubic spline, other possible values, see
#the description for splinefun().    
    f = splinefun(x,y,method = method)
    if(is.matrix(newx)){
      res = f(newx[,1],deriv=nder) 
      cols = ncol(newx)
      for(i in 2:cols){
        res = cbind(res,f(newx[,i],deriv=nder))
      }
   }else{
     res = f(newx,deriv=nder)
   }
   res
}


interp11 = function(xx,y,newx=xx,method="natural",nder = 0)
{
#xx is a vector, where all rows of y are evaluated at
#y is a matrix
   apply(y,2,function(x) interp1(xx,x,newx,method=method,nder = nder))
}


lwls = function(bw,kern=c("gauss","epan","rect","quar"),nwe=0,npoly=nder+1,nder=0,xin,yin,win,xou,bwmuLocal=0)
{
   if(npoly < nder)
      stop("Degree of polynomial should be no less than the order of derivative!")
   
   kern = kern[1]
   #require(MASS)
   actobs = which(win!=0)
   xin = xin[actobs]
   yin = yin[actobs]
   win = win[actobs]
   invalid = 0

   aa = 1
   if(nwe == -1)
      aa = 4
   mu = numeric(length(xou))
   gap = mu

   search_ht = function(t1,h0){
     tmp = -(t1-75)^2/6000
     h0*(1+exp(tmp))
   }

   if(bw > 0){
      if(bwmuLocal){
         bw = search_ht(xou,bw)
      }else{
         bw = rep(bw,length(xou)) 
      }
   }else{
      stop("Bandwidth choice for mu(t) and/or its derivative must be positive!")
   }
   
   #LWLS with different weight functions
   for(i in 1:length(xou))
   {
       #(3-1) Locating local window
       if(kern != "gauss" && kern != "gausvar"){
          idx = xin <= xou[i] + aa*bw[i] & xin >= xou[i]-aa*bw[i]       
       }else{
          idx = 1:length(xin)
       }
       lx = xin[idx]
       ly = yin[idx]
       lw = win[idx]

       if(length(unique(lx)) >= (npoly+1)){

          #Sepcify weight matrix
          llx = (lx-xou[i])/bw[i]
          
          if(kern == "epan"){
              w = lw*(1-llx^2)*0.75
          }else if(kern == "rect"){
              w = lw
          }else if(kern == "optp"){
              w = lw*(1-llx^2)^(nwe-1)
          }else if(kern == "gauss"){
              w = lw*dnorm(llx)
          }else if(kern == "gausvar"){
              w = lw*dnorm(llx)*(1.25-0.25*llx^2)
          }else if(kern == "quar"){
              w = lw*(15/16)*(1-llx^2)^2
          }else{
              cat("Invalid kernel, Epanechnikov kernel is used!\n")
              w = lw*(1-llx^2)*0.75
          }
          W = diag(w)
          # Define design matrix
          dx = matrix(1,length(lx),npoly+1)
          for(j in 1:npoly){
            dx[,j+1] = (xou[i]-lx)^j
          }       
          
          p = ginv(t(dx)%*%W%*%dx)%*%t(dx)%*%W%*%ly  

          #Find estimate
          mu[i] = p[(nder+1)*gamma(nder+1)*((-1)^nder)]            
       }else{
          gap[i] = 1
          invalid = 1
       }
   }
   indx = which(gap == 0)
   if((length(indx)>= 0.9*length(xou))&& (length(indx)<length(xou))){
        mu1 = mu[indx]
        rr = myunique(xou[indx])
        mu = interp1(rr$out1,mu1[rr$id],xou)
   }else if(length(indx) < 0.9*length(xou)){
        mu = NULL
        cat("Too many gaps, please increase bandwidth!\n")
        invalid = 1
   }
   return(list(invalid = invalid, mu = mu))
}


minb = function(x,numPoints=2)
{
   n = length(x)
   x = sort(x)
   if(numPoints > 1){
     max(x[numPoints:n]-x[1:(n-numPoints+1)])  
   }else{
     max((x[2:n]-x[1:(n-1)])/2)
   }
}


mullwlsk = function(bw,kern=c("gauss","epan","rect","quar"),xin,yin,win=rep(1,length(xin)),out1,out2,count=NULL)
{
    #require(MASS) #for generalized inverse
    kern = kern[1]
    active = which(win!= 0)
    xin = xin[,active]
    yin = yin[active]
    win = win[active]
    invalid = 0
    mu = matrix(NA,length(out2),length(out1))
    for(i in 1:length(out2)){
        for(j in i:length(out1)){
           #locating local window
           if(kern != "gauss"){
               list1 = (xin[1,] >= out1[j]-bw[1]-10^(-6)) & (xin[1,] <= out1[j] + bw[1]+10^(-6))
               list2 = (xin[2,] >= out2[i]-bw[2]-10^(-6)) & (xin[2,] <= out2[i] + bw[2]+10^(-6))
               ind = list1 & list2 
           }else{
               ind = !logical(dim(xin)[2])
           }
           lx = xin[,ind]
           ly = yin[ind]
           lw = win[ind]
           #computing weight matrix
           if(dim(unique(t(lx)))[1]>=3){     #at least 3 unique number of time pairs in the local window
               llx = rbind((lx[1,]-out1[j])/bw[1],(lx[2,]-out2[i])/bw[2])
               #deciding the kern used
               k = dim(llx)[2]
               if(kern == "epan"){
                   temp = lw*(1-llx[1,]^2)*(1-llx[2,]^2)*(9/16)               
               }else if(kern == "rect"){
                   temp = lw*rep(1,dim(lx)[2])/4
               }else if(kern == "gauss"){
                   temp = lw*dnorm(llx[1,])*dnorm(llx[2,])
               }else if(kern == "gausvar"){
                   temp = lw*dnorm(llx[1,])*(1.25-0.25*llx[1,]^2)*(dnorm(llx[2,])*(1.5-0.5*llx[2,]^2))
               }else if(kern == "quar"){
                   temp = lw*((1-llx[1,]^2)^2)*((1-llx[2,]^2)^2)*(225/256)
               } 
               W = diag(temp)
  
               #computing design matrix
               X = matrix(1,length(ly),3)
               X[,2] = t(lx[1,])-out1[j]
               X[,3] = t(lx[2,])-out2[i]
               if(!is.null(count)){
                   temp = temp*count[ind]
                   W1 = diag(temp)
               }else{
                   W1 = W
               }
              
               beta = ginv(t(X)%*%W1%*%X)%*%t(X)%*%W%*%ly
               rm(X,W,W1)
               mu[i,j] = beta[1]
           }else{
               invalid = 1
               cat("Not enough points in local window, please increase bandwidth!\n")
               return(list(invalid = invalid, mu = NULL))
           }
        }
    }
    
    if(!is.null(mu)){
       #mu[lower.tri(mu)] = mu[upper.tri(mu)] #assign lower triangular part of the mu matrix
                                             #to be the same as the upper triangular part
       a = matrix(0, dim(mu)[1], dim(mu)[2]);
       a[upper.tri(a)] = mu[upper.tri(mu)]
       mu = diag(mu)*diag(1, dim(mu)[1],dim(mu)[2])+a+t(a)
    }
    return(list(invalid = invalid, mu = mu))
}


mykern = function(x,kern="gauss")
{
   if(kern == "quar"){
      (15/16)*(abs(x) <= 1)*(1-x^2)^2
   }else if(kern == "epan"){
      0.75*(abs(x)<=1)*(1-x^2)
   }else if(kern == "rect"){
      0.5*(abs(x)<=1)
   }else if(kern == "gausvar"){
      (1/sqrt(2*pi))*exp(-0.5*x^2)*(1.25-0.25*x^2)
   }else if(kern == "gausvar1"){
      (1/sqrt(2*pi))*exp(-0.5*x^2)*(1.5-0.5*x^2)
   }else if(kern == "gausvar2"){
      k1 = (1/sqrt(2*pi))*exp(-0.5*x^2)*(1.25-0.25*x^2);
      k2 = (1/sqrt(2*pi))*exp(-0.5*x^2)*(1.5-0.5*x^2);
      k1*k2
   }else{
      (1/sqrt(2*pi))*exp(-0.5*x^2);
   }
}


myunique = function(xx,sorted=TRUE)
{
#get the unique value or unique sorted value of input vector "xx"
#any missing values from "xx" are ignored
#out1[id] is same as "xx" (without missing values)
   xx = xx[!is.na(xx)]
   if(sorted){
     out1 = unique(sort(xx))
   }else{
     out1 = unique(xx)
   }
   id = sapply(xx,function(x) which(out1==x))
   list(out1 = out1, id = id)
}


no_FVE = function(xcov,FVE_threshold=0.9,disp=FALSE)
{
   d = eigen(xcov,only.values=FALSE)$values
   idx = which(Im(d)!=0)      #find indices for imaginary eigenvalues
   if(length(idx) >  0){
      stop(paste(length(idx), "eigenvalues are complex. The estimated auto-covariance surface is not symmetric!"));
   } 
   idx = which(d <= 0)
   if(length(idx) > 0){
       if(disp){
         cat(paste(length(idx), "real eigenvalues are negative or zero and are removed!\n"))
       }
       d = d[d > 0]
   }
   lambda = sort(d,decreasing=TRUE)   
   FVE = cumsum(lambda)/sum(lambda)
   no_opt = which(FVE > FVE_threshold)[1]
   list(no_opt = no_opt,FVE = FVE,lambda = lambda)
}


pc_covE = function(tt,bw_xcov,ngrid=51,cut=1,kern=c("gauss","epan","rect","quar"),rcov,npoly=1)
{
    kern = kern[1]
    out1 = tt
    a0 = min(out1)
    b0 = max(out1)
    lint = b0-a0
    h = (b0-a0)/(ngrid-1)
    out21 = seq(a0,b0,len=ngrid)
    out22 = out21

    tpairn = rcov$tpairn
    tneq = tpairn[1,] != tpairn[2,]
    cyy = rcov$cyy

    #This is for the case when miss = 1, the raw covariance
    #matrix needs to be divided by the number of individual sums
    #for each element in the matrix. In the case of miss = 0,
    #the division is n for each of the element.
    if(!is.null(rcov$count))
       cyy = cyy/rcov$count

    cxx = cyy[tneq]
    rm(rcov)

    win1 = rep(1,length(cxx))
    #get smoothed variance function for y(t) using lwls
    teq = !tneq
    vyy = cyy[teq]
    win2 = rep(1,length(vyy))
    #yvar is the variance function
   
    r = lwls(bw_xcov[1],kern,1,npoly,0,tpairn[1,teq],vyy,win2,out21,0)
    yvar = r$mu
    invalid = r$invalid

    if(invalid == 0){
       #estimate variance of measurement error term
       #use quadratic form on diagonal to estimate Var(x(t))
       r = rotate_mlwls(bw_xcov,kern,tpairn[,tneq],cxx,win1,rbind(out21,out22),npoly)
       invalid = r$invalid
       xvar = r$mu
       rm(r)

       if(invalid == 0){
           if(cut == 0){
              sigma = romb(out21,yvar-xvar)/lint
           }else if(cut == 1){
              a = a0+lint*0.25
              b = a0+lint*0.75
              ind1 = out21 > a & out21 < b
              yvar1 = yvar[ind1]
              xvar1 = xvar[ind1]
              sigma = romb(out21[ind1],yvar1-xvar1)*2/lint      
           }
       }
    }
    if(sigma < 0){
       cat("Estimated sigma is negative, reset to zero now!\n")
       sigma = 0
    }
    list(invalid = invalid,sigma = sigma,xvar = xvar,yvar = yvar)
}


rawcov = function(cy,tt,rr,miss=1)
# cy: centered y
{
  n = nrow(cy)
  mm = length(tt)
  rr1 = rep(1:mm,rr)
  count = NULL
  
  if(miss == 0){
    cy1 = matrix(NA,n,mm)
    for(i in 1:mm){
      ind = which(rr1==i)
      if(length(ind) == 1){
        cy1[,i] = cy[,ind]
      }else{
        cy1[,i] = rowMeans(cy[,ind])
      }
    }
    cyy = t(cy1)%*%cy1/n
    cyy = as.vector(cyy)
    cxxn = cyy
    tpairn = rbind(rep(tt,each=mm),rep(tt,mm))
    win = rep(1,length(cxxn))
  }else{
    cy1 = matrix(NA,n,mm)
    for(i in 1:mm){
      ind = which(rr1==i)
      if(length(ind) == 1){
        cy1[,i] = cy[,ind]
      }else{
        cy1[,i] = rowMeans(cy[,ind])
      }
    }
    ID = matrix(1,n,mm)
    for(i in 1:n){
          id = which(is.na(cy1[i,]))
          cy1[i,id] = 0
          ID[i,id] = 0
    }
    count = t(ID)%*%ID
    count = as.vector(count)
    idx = count!=0
    count = count[idx]    
    cyy = t(cy1)%*%cy1
    cyy = as.vector(cyy)         
    cyy = cyy[idx]
    cxxn = cyy
    tpairn = rbind(rep(tt,each=mm),rep(tt,mm))
    tpairn = tpairn[,idx]
    win = rep(1,length(cxxn))
  }
  list(tpairn=tpairn,cxxn=cxxn,win=win,cyy=cyy,count=count)
}


romb = function(x,y,decdigs=10)
{
  rom = matrix(0,2,decdigs)
  romall = numeric(2^(decdigs-1)+1)
  a = min(x)
  b = max(x)
  romall = interp1(x,y,seq(a,b,by = (b-a)/2^(decdigs-1)))
  h = b-a
  rom[1,1] = h*(romall[1]+romall[length(romall)])/2
  for(i in 2:decdigs){
      st = 2^(decdigs-i+1)
      rom[2,1] = (rom[1,1]+h*sum(romall[st/2+seq(1,2^(decdigs-1),by=st)]))/2    
      for(k in 1:(i-1)){
         rom[2,k+1] = ((4^k)*rom[2,k]-rom[1,k])/((4^k)-1)
      }
      rom[1,1:i] = rom[2,1:i]
      h = h/2
  }
  res = rom[1,decdigs]
  return(res)
}


romb2 = function(x,y,decdigs = 10)
{
#perform romberg integration for each column of y
  if(is.matrix(y)){
     m = dim(y)[2]
  }else{
     res = romb(x,y,decdigs)
     return(res)
  }
  res = numeric(m)
  for(i in 1:m){
    res[i] = romb(x,y[,i],decdigs)
  }
  res
}


rotate_mlwls = function(bw,kern =c("gauss","epan","rect","quar"),xin,yin,win,d,npoly = 1)
{
   active = win!=0
   xin = xin[,active]
   yin = yin[active]
   win = win[active]

   #rotating coordinates of predictors by pi/4
   R = sqrt(2)/2*matrix(c(1,-1,1,1),2,2,byrow = TRUE)
   xn = R%*%xin
   yn = yin
   dn = R%*%d
   
   invalid = 0
   #minimizing local weighted least squares
   m = ncol(d)
   mu = numeric(m)
   for(i in 1:m){
      #locating local window
      if(kern != "gauss" && kern != "gausvar"){
          list1 = which(xn[1,] >= dn[1,i]-bw[1] & xn[1,] <= dn[1,i]+bw[1])
          list2 = which(xn[2,] >= dn[2,i]-bw[2] & xn[2,] <= dn[2,i]+bw[2])
          ind = intersect(list1,list2)
      }else{
          ind = 1:ncol(xn)
      }

      lx = xn[,ind]
      ly = yn[ind]
      lw = win[ind]
      #computing weight matrix
      if(length(ly) >= npoly+1){
           llx = rbind((lx[1,]-dn[1,i])/bw[1],(lx[2,]-dn[2,i])/bw[2])
           #deciding the kernel to use
           if(kern == "epan"){
              w = lw*(1-llx[1,]^2)*(1-llx[2,]^2)*(9/16)
           }else if(kern == "rect"){
              w = lw*rep(1,dim(lx)[2])/4
           }else if(kern == "gauss"){
              w = lw*dnorm(llx[1,])*dnorm(llx[2,])
           }else if(kern == "gausvar"){
              w = lw*dnorm(llx[1,])*(1.25-0.25*llx[1,]^2)*dnorm(llx[2,])*(1.5-0.5*llx[2,]^2)
           }else if(kern == "quar"){
              w = lw*((1-llx[1,]^2)^2)*((1-llx[2,]^2)^2)*(225/256)
           }
           W = diag(w)
           #computing design matrix
           X = matrix(1,length(ly),3)
           #X[,1] = rep(1,len = length(ly))
           X[,2] = (lx[1,]-dn[1,i])^2
           X[,3] = lx[2,]-dn[2,i]
    
           beta = ginv(t(X)%*%W%*%X)%*%t(X)%*%W%*%ly
           mu[i] = beta[1]
      }else if(length(ly) == 1){
           mu[i] = ly
      }else{
           cat("No points in local window, please increase bandwidth!\n")
           invalid = 1;
           return(list(invalid = invalid, mu = NULL))
      }
   }
   list(invalid = invalid,mu = mu)
}


xeig = function(tt,lint=c(0,1),numPhi=3)
{
   if(length(lint) == 1){
      lb = 0
      T = lint
   }else{
      lb = lint[1]
       T = lint[2]
   }

   id = which(tt < lb | tt > T)
   if(length(id) > 0){
      cat("tt must be in [",lb,",",T,"]. Invalid elements in tt are removed!\n")
      tt = tt[-id]
   }

   phi = matrix(NA,numPhi, length(tt))
   
   if(numPhi == 1){
      phi = -sqrt(2/T)*cos(2*pi*tt/T)
      phi = matrix(phi, 1, length(phi))
    
   }else if(numPhi == 2){
      phi[1,] = -sqrt(2/T)*cos(2*pi*tt/T)
      phi[2,] = sqrt(2/T)*sin(2*pi*tt/T)    
   }else{
      phi = matrix(0, numPhi, length(tt))
      id = 1:numPhi
      oddID = id%%2
      oddFactor = 1:sum(oddID)
      evenID = oddID==0
      evenFactor = 1:sum(evenID)

      phiOdd = matrix(0,sum(oddID),length(tt))
      phiEven = matrix(0,sum(evenID),length(tt))
      for(i in 1:sum(oddID)){
         phiOdd[i,] = -sqrt(2/T)*cos(2*oddFactor[i]*pi*tt/T)
      }
      phi[which(oddID==1),] = phiOdd

      for(i in 1:sum(evenID)){
         phiEven[i,] = sqrt(2/T)*sin(2*evenFactor[i]*pi*tt/T)
      }
      phi[which(evenID==1),] = phiEven
   }
   phi      
}


################################################################################
### Kmeans clustering ###

Clust.kmeans = function(dat,tt,rr,miss=0,standard=TRUE,nclust=NULL,
    max.clust=50,rss.thresh=0.75,iter.max=1000,nstart=10)
### INPUT ###
# dat: n*m data matrix, with missing values denoted as NA.
# tt: length mm vector, unique time points.
# rr: number of repetitions at each unique time point.
# miss: 0-1 indicator for whether the data have missing values.
# standard: if TRUE, a row-wise standardization is applied before clustering
# nclust: number of clusters; if NULL, try all the numbers in clust.range and select 
#         the final number of clusters as the minimum K such that the percentage of
#         variance explained exceeds rss.thresh
# max.clust: the maximum numbers of clusters to try if nclust = NULL
# rss.thresh: a positive value between 0 and 1; it is used when nclust = NULL to determine the number of clusters
# iter.max: the maximum number of iterations allowed
# nstart: the number of random starts in Kmeans algorithm
#         see ?kmeans for more details 
### OUTPUT ###
# nclust: number of clusters selected
# clust: a vector of integers, indicating the cluster to which each gene is allocated 
# center: a matrix of cluster centers
# totss: the total sum of squares
# withinss: vector of within-cluster sum of squares (one for each cluster)
# tot.withinss: total within-cluster sum of squares (sum of withinss)
# betweenss: the between-cluster sum of squares (totss-tot.withinss)
# size: the size of each cluster
# dat.clust: data matrix with replicates combined and standardized (if standard=TRUE)
{
  if(!is.matrix(dat)){
    dat = as.matrix(dat)
  }
  m = length(tt)

  # combine replicates at each time point
  if(any(rr>1)){
    tim = rep(tt,times=rr)
    tmp = matrix(0,nrow=nrow(dat),ncol=m)
    for(i in 1:m){
      if(rr[i]>1){
        tmp[,i] = rowMeans(dat[,tim==tt[i]],na.rm=TRUE)
      }else{ tmp[,i] = dat[,tim==tt[i]] }
    }
    dat = tmp; rm(tmp)
  }

  # gene-wise standardization
  if(standard){
    dat = t(apply(dat,1,function(x) (x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE)))
  }
  
  # remove columns with missing data
  if(miss == 1 & any(is.na(dat))){
    ind = apply(dat,2,function(x) any(is.na(x)))
    dat1 = dat[,!ind]
  }else{ dat1 = dat }

  if(is.null(nclust)){
    for(nclust in 2:max.clust){
      clust.res = kmeans(dat1,centers=nclust,iter.max=iter.max,nstart=nstart)
      rss.ratio = 1-clust.res$tot.withinss/clust.res$totss
      if(rss.ratio >= rss.thresh){
        break
      }
    }
    if(nclust == max.clust & rss.ratio < rss.thresh){
      cat("Warning: the maximum number of clusters reached before the percentage of variance explained exceeds threshold! \n")
    }
  }else{
    clust.res = kmeans(dat1,centers=nclust,iter.max=iter.max,nstart=nstart)
  }
  
  list(nclust=nclust,clust=clust.res$cluster,center=clust.res$centers,totss=clust.res$totss,
      withinss=clust.res$withinss,tot.withinss=clust.res$tot.withinss,betweenss=clust.res$betweenss,
      size=clust.res$size,dat.clust=dat)
}


################################################################################
### Nonparametric smoothing ###

GeneSmooth <- function(dat,tt,dat.str=c("longi","indep"),method=NULL,tout=NULL)
### INPUT ###
# dat: data matrix, with the first column being the gene index (replicate possible),
#      and the rest columns being the gene expression measurements; missing values
#      are denoted as NaN.
# tt: time points corresponding to the gene expression measurements.
# dat.str: sampling scheme of the data, "indep" = independent, "longi" = longitudinal (default).
#      for independent data, smoothing spline is used to estimate the mean expression curve 
#      for each gene; for longitudinal data, smoothing spline ANOVA is used.
# method: Method for smoothing parameter selection; 
#         if dat.str = "indep", method = "gcv" for GCV (default), or "cv" for CV;
#         if dat.str = "longi", method = "gcv" for GCV (default), or "gml" for GML (REML), 
#                               or "mcl" for Mallows' CL.
# tout: time grid for output curves
### OUTPUT ###
# yfit: each column is the estimated mean expression curve for one gene
# tout: time grid for yfit
{    
    genid = dat[,1]; id = sort(unique(genid)); n = length(id)
    nt = length(tt)
    nn = sapply(1:n,function(j) sum(genid==id[j]))
    dat.str = dat.str[1]
    
    if(dat.str=="longi" & min(nn)==1){
        cat("Error: No replicates available for longitudinal modeling. Reset to independent sampling!\n")
        return(NULL)
    }
    if(is.null(method)) { method = "gcv" }
    if(dat.str=="indep"){
        if(method == "cv") { cv = T }
        else if(method == "gcv") {cv = F }
        else{
            cat("Error: Method not implemented!\n")
            return(NULL)
        }
    }else{
        if(method == "gcv") { cv = "v" }
        else if(method=="gml") { cv = "m" }
        else if(method=="mcl") { cv = "u" }
        else{
            cat("Error: Method not implemented!\n")
            return(NULL)
        }
    }        
            
    if(is.null(tout)) { tout = seq(min(tt),max(tt),length=1000) }
    
    genexp = dat[,-1]
    yfit = matrix(nrow=length(tout),ncol=n)
    obj = vector("list",length=n)
    for(i in 1:n){
        gendat = c(t(genexp[genid==id[i],]))
        tim = rep(tt,nn[i])
        ind = which(is.nan(gendat)==F)
        gendat = gendat[ind]
        tim = tim[ind]
        
        if(dat.str=="indep"){            
            obj[[i]] = smooth.spline(tim,gendat,cv=cv)
            yfit[,i] = predict(obj[[i]],tout)$y
        }else if(dat.str=="longi"){
            subj = rep(1:nn[i],each=nt); subj = subj[ind]
            obj[[i]] = ssanovafit(cbind(subj,tim,gendat),method=cv,xfit=tout)
            yfit[,i] = obj[[i]]$yfit
        }
    }

    return(list(yfit=yfit,tout=tout,obj=obj))
}


ssanovafit <- function(data,method=c("v","m","u"),alpha=1.4,xfit=NULL)
# Fit smoothing spline ANOVA models
### INPUT ###
# data = cbind(subj,x,y)  nx3  data matrix.
# method: Method for smoothing parameter selection; method="v" for GCV (default), 
#         method="m" for GML (REML), and method="u" for Mallows' CL.
# alpha: Parameter modifying GCV or Mallows' CL; larger absolute values yield 
#        smoother fits; negative value invokes a stable and more accurate GCV/CL 
#        evaluation algorithm but may take two to five times as long.
# xfit:  fitting locations
### OUTPUT ###
# yfit:  fitted mean curve, evaluated at xfit
# xfit:  fitting locations
# ssaobj: results returned from function ssanova
{
    usubj = unique(data[,1])
    nn = length(usubj)    
    
    my.which = which(is.na(data[,3])==F)
    y = data[my.which,3]
    my.time = data[my.which,2]
    geneid = as.factor(sort(data[,2]))[my.which]

    formula = ~1|geneid
    form.wk = terms.formula(formula)[[2]]
    term.wk = strsplit(deparse(form.wk), " \\| ")[[1]]
    z2.wk = eval(parse(text = term.wk[2]))
    z = NULL
    lvl.z2 = levels(z2.wk)
    for(k in lvl.z2) { z = cbind(z, as.numeric(z2.wk==k)) }

    init = -1
    env = length(levels(z2.wk))
    fun = function(zeta,env) diag(10^(-zeta),env)
    sigma = list(fun=fun,env=env)    	
    my.ran = list(z=z,sigma=sigma,init=init)
    parm = list(nphi=1,mkphi=mkphi.cubic,mkrk=mkrk.cubic,
           env=c(min(my.time),max(my.time))+c(-1,1)*(max(my.time)-min(my.time))*.00)
 
    method = method[1]
    ssaobj = ssanova(y~my.time,random=my.ran,type=list(my.time=list("custom",parm)),
           method=method,alpha=alpha)
    
    if(is.null(xfit)) { xfit = sort(unique(data[,2]))}
    yfit = predict(ssaobj,data.frame(my.time=xfit),se.fit=FALSE)   
    
    return(list(yfit=yfit,xfit=xfit,ssaobj=ssaobj))
}


################################################################################
### SCAD-based variable selection for linear ODE model ###

secstep <- function(curv,tt.grid,input=FALSE,augment=FALSE,augment.size=10*length(tt.grid),lambda=c(0.0001,0.05,0.0001),
    betaint=rep(0,ncol(curv)),a=3.7,eps=1e-5,select.method="BIC",weight=c(NULL,"trunc","sin"))
# SCAD-based variable selection for linear ODE model (main function)
####INPUT####
# curv: n-by-p matrix, mean curves for each module, p is the number of modules
# tt.grid: length-n vector, the time grid for the mean curves
# input: if TRUE, the last row of "curv" will be treated as the input variable
# augment: if TRUE, the number of time points per module will be augmented to "augment.size"
# augment.size: the number of time points per module; used with augment=TRUE
# betaint: initial values for coefficient beta
# lambda: if a length-3 vector (lambda0,lambda1,step), the min, max
#         and step length of lambda candidates used in the SCAD penalty;
#         if a length-p vector, the lambda for each module 
# a: parameter in the SCAD penalty function
# eps: convergence tolerance
# select.method: 'GCV', 'BIC' or 'AIC' for model selection score
# weight: if NULL (default), no weight function used
#         if "trunc", truncate 5% of data at each end of the time interval 
#         if "sin", a sin function is used as the weight function
####OUTPUT####
# A list with the following components:
# coefs: p-by-p matrix, coefficient estimates
#        if input=TRUE, the last column includes the coefficients of the input function for each node, 
#        and the last row includes the coefficients for the equation of the input
# intercept: estimates for the intercept
# std: p-by-p matrix, standard deviations of coefficients, excluding the intercept
# lambda, a: parameters of the SCAD penalty function used in optimization
# crit: model selection scores, GCV scores if select.method = 'GCV', BIC socres if 'BIC', AIC scores if 'AIC'
# FrstD: n-by-p matrix, first derivative of the mean for each module
# is.corr: if 1, high correlations between selected predictors
# error: residual sum of squares for fitted model
# node.in: if input=TRUE, the network nodes(clusts) that are affected by the input (nonzeros in the last column of coefs)
# node.out: if input=TRUE, the network nodes (clusts) that affect the input (nonzeros in the last row of coefs)
{
    nclust <- ncol(curv)
    # augment the number of time points  
    if(augment){
      tt.aug <- seq(min(tt.grid),max(tt.grid),length=augment.size)
      x.curv <- matrix(nrow=augment.size,ncol=nclust)
      FrstD <- matrix(nrow=augment.size,ncol=nclust)
      for(i in 1:nclust){
        inter <- interpSpline(curv[,i]~tt.grid)
        x.curv[,i] <- predict(inter.tt.aug)$y
        FrstD[,i] <- predict(inter,tt.aug,deriv=1)$y
      }
      tt.grid <- tt.aug
    }else{
      x.curv <- curv
      FrstD <- apply(x.curv,2,function(xx) predict(interpSpline(xx~tt.grid),tt.grid,deriv=1)$y)
    }
    
    # weight function
    weight <- weight[1]
    if(is.null(weight)){
      weight <- rep(1,length(tt.grid))
    }else{
      if(weight=="trunc"){
        tmp <- ceiling(length(tt.grid)*0.05)
        weight <- c(rep(0,tmp),rep(1,length(tt.grid)-2*tmp),rep(0,tmp))
      }else{
        weight <- sin(pi*(tt.grid-min(tt.grid))/(max(tt.grid)-min(tt.grid)))
      }
    }
    
    coefs <- matrix(nrow=nclust,ncol=nclust+1)
    sdbeta <- matrix(nrow=nclust,ncol=nclust)
    is.corr <- rep(0,nclust)
    ERROR <- rep(0,nclust)
    
    if(length(lambda)==3){
        lambda0 <- lambda[1]
        lambda1 <- lambda[2]
        step <- lambda[3]
        lambdai <- seq(lambda0,lambda1,by=step)
        num <- length(lambdai)
        lam <- rep(0,nclust)
        gcv <- matrix(nrow=nclust,ncol=num)
    }else{ 
        lam <- lambda
        gcv <- rep(0,nclust)
    }
    
    for (i in 1:nclust){
        if(length(lambda)==3){
            for(j in 1:num){
                hdscad0 <- hdscad(Xorg=x.curv,yorg=FrstD[,i],betaint=betaint,lambda=lambdai[j],stand.mean=F,
                          stand.scale=T,select.method=select.method,weight=weight)
                gcv[i,j] <- hdscad0$crit
            }
            dd <-  which.min(gcv[i,])
            lam <- lambdai[dd]
        }

        hdscad1 <-  hdscad(Xorg=x.curv,yorg=FrstD[,i],betaint=betaint,lambda=lam,stand.mean=T,
                          stand.scale=F,select.method=select.method,weight=weight)
        if(length(lambda)==nclust){ gcv[i] <- hdscad1$crit }
        coefs[i,] <- hdscad1$coefficients
        sdbeta[i,] <- hdscad1$std
        is.corr[i] <- hdscad1$is.corr
        ERROR[i] <- hdscad1$ERROR
    }
    int <- coefs[,1]
    coefs <- coefs[,-1]
    
    if(input){
      node.in <- which(coefs[-nclust,nclust]!=0)
      node.out <- which(coefs[nclust,-nclust]!=0)
    }else{
      node.in <- NULL
      node.out <- NULL
    }

    return(list(coefs=coefs,intercept=int,std=sdbeta,lambda=lam,a=a,crit=gcv,
        FrstD=FrstD,is.corr=is.corr,error=ERROR,node.in=node.in,node.out=node.out))
}


hdscad <- function(Xorg,yorg,betaint,lambda,a=3.7,stand.mean=T,stand.scale=F,eps=1e-5,trace=F,select.method="BIC",weight=NULL)
# Variable selection in linear regression via high dimensional SCAD
####INPUT####
# High dimensional SCAD
# Xorg: n-by-p matrix, p-dimensional predictors
# yorg: length-n vector, response
# betaint: initial values for coefficient beta
# lambda, a: parameters in the SCAD penalty function
# stand.mean: indicator for centering of Xorg
# stand.scale: indicator for rescaling of Xorg
# eps: convergence tolerance
# trace: indictor for printing convergence status
# select.method: 'GCV', 'BIC', 'AIC' or 'EBIC' for model selection score
# weight: weight function
####OUTPUT####
# A list with the following components:
# coefficients: length-(p+1) vector, coefficient estimates, the first is the intercept
# std: length-p vector, standard deviations of coefficients, excluding the intercept
# lambda, a: parameters of the SCAD penalty function used in optimization
# crit: model selection scores, GCV scores if select.method = 'GCV', BIC socres if 'BIC', AIC scores if 'AIC', EBIC scores if 'EBIC' 
# meanx: mean of each predictor
# meany: mean of response
# gradient: gradient upon convergence
# fitted.values: estimates for the responses
# convergence: convergence path of the algorithm
# is.corr: if 1, high correlations between selected predictors
# ERROR: residual sum of squares for fitted model
# ETHETA: the number of effective parameters in the penalized LS fit
# iter: the number of iterations before convergence
# nonzero: the number of nonzeros coefficients, excluding the intercept
# objective: the value of the penalized LS objective function upon convergence
{
    large <- 1000000*(lambda+1)
    ndim = ncol(Xorg); nobs = nrow(Xorg)
    beta = rep(0,ndim)
    if(is.null(weight)){  weight=rep(1,nobs)  }
    
    #### normalization
    muy = mean(yorg)
    y   = yorg-muy
    ####################################################
    #### Center x and scale x, and save the means and sds
    if(stand.mean == T){
        mu = apply(Xorg, 2, mean)
        X  = sweep(Xorg, 2, mu, "-")   # centers x
    }
    if(stand.scale ==T){
        sdx = apply(Xorg, 2, sd)
        X   = sweep(Xorg, 2, sdx, "/")    # scales x
    }
    if(stand.mean == F & stand.scale == F)   X = Xorg
    
    X1 = X; y1 = y
    y = y*sqrt(weight)
    X = apply(X,2,function(xx) xx*sqrt(weight))

    ####################################################
    #### CCCP-SCAD algorithm
    boolcccp = 1
    betac = betaint
    #dd    = c(1:ndim)
    conv = c()
    iter = 1
    inner.iter = 0

    # For a fixed betac, Q(beta) = almost quadratic loss + L1 penalty,
    # similar as Lasso
    # Minimize Q(beta) and update betac = argmin(Q(beta)) until convergence
    while(boolcccp==1){
        # Initialize
        JD         = J1(betac,lambda,a)
        beta       = rep(0,ndim)
        #residual   = y-X%*%beta
        gradient   = -t(X)%*%(y-X%*%beta)/nobs+JD    # gradiant of L(beta)
        #gmax       = max(abs(gradient))
        po         = which.max(abs(gradient))
        gamma      = rep(0,ndim)
        gamma[po]  = -sign(gradient[po])
        # indicator for the active set
        active     = rep(0,ndim)
        active[po] = 1

        # Update
        boollasso = 1
        if(abs(gradient[po])<lambda)
            boollasso = 0
        while(boollasso==1){
            inner.iter = inner.iter+1
            numer = t(X) %*% X%*% gamma/nobs
            agradient = gradient[po]
            anumer = numer[po]

            # step length = min(d)
            d1 = (agradient-gradient)/(numer-anumer)
            d2 = -(agradient+gradient)/(numer+anumer)
            d1[d1<=0] = large
            d2[d2<=0] = large
            d = pmin(d1,d2)
            d[active==1] = -beta[active==1]/gamma[active==1]
            d[(active==1) & (d<=0)] = large
            po = which.min(d)

            # take step, beta = beta+min(d)*gamma
            if(d[po]>large-eps){
                beta      = beta+abs(gradient)*gamma
                gradient  = -t(X)%*%(y-X%*%beta)/nobs+JD
                boollasso = 0
            }else{
                add      = 0
                beta     = beta+d[po]*gamma
                gradient = -t(X)%*%(y-X%*%beta)/nobs+JD

                if(max(abs(gradient))<=lambda){
                    potmp = min(which(active==1))
                    if(abs(gradient[potmp])<lambda){
                        eta = lambda-abs(gradient[potmp])
                        beta = beta-eta*gamma
                        boollasso = 0
                        gradient = -t(X)%*%(y-X%*%beta)/nobs+JD
                    }
                }else{
                    # add or remove variables from the active set
                    if(active[po] == 1)
                        active[po] = 0
                    else{
                        active[po] = 1
                        add = 1
                        poadd = po
                    }
                    if(max(abs(gradient))<eps)
                        boollasso = 0
                    po = min(which(active==1))
                    XA = X[,active==1]
                    C = t(XA)%*%XA/nobs
                    if(det(C)<1e-5){
                        boollasso = 0
                        #cat("Selected variables are strongly correlated!!!\n")
                    }
                    gamma = sign(beta)

                    # calculate new direction
                    if(add==1){
                        gamma[poadd]<- -sign(gradient[poadd])
                    }
                    gammaA = ginv(C)%*%gamma[active==1]
                    gamma[active==1] = gammaA
                    gamma[active==0] = 0
                }
            }
        }    # End of Lasso
        #cat("inner iteration", inner.iter, "\n")

        #### Determine the convergence status
        # Penalized LS with SCAD penalty evaluated at "betac" and "beta"
        #optc = 1/2/nobs*sum((y-X%*%betac)^2) + Jlambda(betac,lambda,a)
        #opt  = 1/2/nobs*sum((y-X%*%beta)^2)  + Jlambda(beta,lambda,a)
        optc = 1/2/nobs*sum((y-X%*%betac)^2) + JD%*%betac+ lambda*sum(abs(betac))
        opt = 1/2/nobs*sum((y-X%*%beta)^2) + JD%*%beta+ lambda*sum(abs(beta))
        conv[iter] <- optc
        if(abs(optc-opt)<eps){
            if(trace==T)
                cat("Convergence of optimization !!\n")
            iter = iter+1
            conv[iter] = opt
            boolcccp = 0
        }else if(sum(abs(J1(beta,lambda,a)-JD))<eps){
            if(trace==T)
                cat("Convergence of penalty gradient !!\n")
            iter = iter+1
            conv[iter] = opt
            boolcccp = 0
        }else if(sum(abs(beta-betac)) < eps){
            if(trace==T)
                cat("Convergence of coefficients !!\n")
            iter = iter+1
            conv[iter] = opt
            boolcccp = 0
        }else if(optc+eps < opt & iter >1){
            if(trace==T)
                cat("Convergence 00000 !!\n")
            beta = betac
            opt  = optc
            boolcccp = 0
        }else{
            iter <- iter + 1
            betac = beta
        }
    }    # End of CCCP
    #ERROR = mean((y-X%*%beta)^2)      # model error


    dd = which(abs(beta)>0)
    is.corr = 0
    Varbeta = rep(0,ndim)
    if(length(dd)!=0){
        XA  = X[,dd]
        tXA = t(XA)
        CA  = tXA %*% XA

        # Calculate GCV or BIC scores for model selection (compare different lambda)
        Sigma = rep(0,ndim)
        #p1 = abs(J1(beta,lambda,a)+lambda*sign(beta))
        p1 = J1(beta,lambda,a)+lambda*sign(beta)
        Sigma[dd] = p1[dd]/abs(beta)[dd]
        Sigma = diag(Sigma)
        #PX = XA %*% ginv(CA +nobs*Sigma[dd]) %*% tXA
        inv.CA_lambda = ginv(CA + nobs*Sigma[dd,dd])
        PX = XA %*% inv.CA_lambda %*% tXA
        ERROR = mean((y1-X1%*%beta)^2)
        ETHETA = sum(diag(PX))/nobs
        if(select.method=='GCV'){
            GCV = ERROR/(1-ETHETA)^2
        }else if(select.method=='BIC'){
            #GCV = log(ERROR)+ETHETA*log(nobs) 
            GCV = log(ERROR)+length(dd)*log(nobs)/nobs
        }else if(select.method=='AIC'){
            #GCV = log(ERROR)+ETHETA*2
            GCV = log(ERROR)+length(dd)*2/nobs
        }else if(select.method=="EBIC"){
            GCV = log(ERROR)+length(dd)*log(nobs)/nobs+0.5*length(dd)*log(ndim)/nobs
        }

        # Variance of estimated coefficients beta
        if(det(CA/nobs)<1e-5){
            is.corr = 1
            #cat("Selected variables are strongly correlated!!!\n")
        }
        residual = y1-X1%*%beta
        sigma2 = diag(drop(residual^2))
        covl = tXA%*%sigma2%*%XA/nobs-(tXA%*%residual/nobs)%*%t(tXA%*%residual/nobs)
        Varbeta[dd]   = diag(inv.CA_lambda %*% covl %*% inv.CA_lambda)
        Varbeta[dd]   = ifelse(Varbeta[dd] <1e-10, 0, Varbeta[dd])
        Varbeta[dd]   = sqrt(nobs*Varbeta[dd])
    }else{
        ERROR  = mean((y1^2))
        ETHETA = ndim/nobs
        GCV = mean((y1^2))
        #Varbeta = NULL
    }

    # Prepare the output
    if(stand.scale==F){
        sdx = rep(1,ndim)
    }
    if(stand.mean==T){
        beta0 = muy-sum(beta/sdx*mu)
        beta  = beta/sdx
    }else{
        beta0 = muy
        beta  = beta/sdx
    }
    return(list(coefficients = c(beta0, beta),
                         std = Varbeta,
                      lambda = lambda,
                           a = a,
                         crit = GCV,
                       meanx = mu,
                       meany = muy,
                    gradient = drop(gradient),
               fitted.values = drop(X %*% beta+beta0),
                 convergence = conv,
                     is.corr = is.corr,
                       ERROR = ERROR,
                      ETHETA = ETHETA*nobs,
                       iter  = iter,
                     nonzero = length(dd),
                   objective = opt)
          )
}


Jlambda = function(beta,lambda,a)
# sum of the SCAD penalty function J evaluated at beta
{
    ndim  <- length(beta)
    abeta <- abs(beta)
    J <- rep(0,ndim)
    J[abeta<lambda] <- lambda*abeta[abeta<lambda]
    dd <- which(abeta>lambda & abeta<=a*lambda)
    J[dd] <- (a*lambda*(abeta[dd]-lambda)-(abeta[dd]^2-lambda^2)/2)/(a-1) + lambda^2
    J[(abeta> a*lambda)]<- (a-1)*lambda^2/2 + lambda^2
    return(sum(J))
}


J1 = function(beta,lambda,a)
# first derivative of the concave penalty function \tilde{J}
# J = \tilde{J} + lambda*abs(beta)
{
    ndim  <- length(beta)
    abeta <- abs(beta)
    J1    <- rep(0,ndim)
    J1[abeta>a*lambda] <- -lambda
    dd <- which(abeta>lambda & abeta<=a*lambda)
    J1[dd] <- (lambda-abeta[dd])/(a-1)
    J1[beta<0] <- -J1[beta<0]
    return(J1)
}


################################################################################