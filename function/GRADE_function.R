library(grplasso) #install.packages('grplasso');
library(locfit)#install.packages('locfit');
## Smoothing: smooth the data

smoothX<-function(observations,times_e,deg,h=NULL,maxk=5000,
                       type_smooth=c("local polynomial","smoothspline" ,"linear interpolation"),
                       type_data="Replicates"){
  Xprime<-Xhat<-list()
  gcvscore<-list()
  if(type_data=="Replicates"){
      obs<-do.call(rbind,observations)
      p<-dim(obs)[2]-1

      Xprime[[1]]<-Xhat[[1]]<-matrix(0,nrow=length(times_e),ncol= p)

      if( type_smooth=="linear interpolation") {
        for(i in 1:p){Xhat[[1]][,i]<-approx(x=obs[,1],y=obs[,i+1] ,xout=times_e,rule=2)$y
          gcvscore[[1]]<-NULL
          Xprime[[1]]<-NULL
          deg<-NULL
        }
      } else if(type_smooth=="local polynomial"){
        gcvscore[[1]]<-matrix(0,nrow=length(h),ncol= p)

        # Get the LP estimates
        for(i in 1:p){
          # For the lp estimates, we pick the bandwidth that minimize the generalized cross-validation
          # for each node.
          for(j in 1:length(h)){
            h_temp<-h[j]
            temp <- locfit(obs[,i+1]~lp(obs[,1],deg=deg,h= h_temp),maxk=maxk)
            gcvscore[[1]][j,i]<-gcv(obs[,i+1]~lp(obs[,1],deg=deg,h= h_temp),maxk=maxk)[4]
          }
          h_temp<-h[which.min(gcvscore[[1]][,i])]
          temp <- locfit(obs[,i]~lp(obs[,1],deg=deg,h= h_temp),maxk=maxk)
          Xhat[[1]][,i]<-predict(temp,newdata=times_e)
          Xprime[[1]][,i]<-  NULL
        }

      } else if (type_smooth == "smoothspline"){
        for(i in 1:p){
          gcvscore[[1]]<-numeric(p)

          temp <- smooth.spline(obs[,1], obs[,i+1], all.knots = T)
          gcvscore[[1]][i]<-temp$cv.crit
          Xhat[[1]][,i]<-predict(temp,times_e)$y
          Xprime[[1]][,i]<-  predict(temp,times_e,deriv=1)$y
        }

      }
  } else if (type_data=="Perturbations"){
    # Similar to the previous function, but create a list for every experiment
    R<-length(observations)
    for(r in 1:R){
      obs<-observations[[r]]
      p<-dim(obs)[2]-1

      Xprime[[r]]<-Xhat[[r]]<-matrix(0,nrow=length(times_e),ncol= p)

      if( type_smooth=="linear interpolation") {
        for(i in 1:p){
          Xhat[[r]][,i]<-approx(x=obs[,1],y=obs[,i+1] ,xout=times_e,rule=2)$y
          gcvscore[[r]]<-NULL
          Xprime[[r]]<-NULL
          deg<-NULL
        }
      } else if(type_smooth=="local polynomial"){
        # Get the LP estimates
         gcvscore[[r]]<-matrix(0,nrow=length(h),ncol= p)
        for(i in 1:p){

          for(j in 1:length(h)){
            h_temp<-h[j]
            temp <- locfit(obs[,i+1]~lp(obs[,1],deg=deg,h= h_temp),maxk=maxk)
            gcvscore[[r]][j,i]<-gcv(obs[,i+1]~lp(obs[,1],deg=deg,h= h_temp),maxk=maxk)[4]
          }
          h_temp<-h[which.min(gcvscore[[r]][,i])]
          temp <- locfit(obs[,i]~lp(obs[,1],deg=deg,h= h_temp),maxk=maxk)
          Xhat[[r]][,i]<-predict(temp,newdata=times_e)
          Xprime[[r]][,i]<-  NULL
        }

      } else if (type_smooth == "smoothspline"){
          gcvscore[[r]]<-numeric(p)
        for(i in 1:p){


          temp <- smooth.spline(obs[,1], obs[,i+1], all.knots = T)
          gcvscore[[r]][i]<-temp$cv.crit
          Xhat[[r]][,i]<-predict(temp,times_e)$y
          Xprime[[r]][,i]<-  predict(temp,times_e,deriv=1)$y
        }

      }


    }

    }

  return(list(Xhat=Xhat,Xprime=Xprime,times_e=times_e,gcvscore=gcvscore,type_smooth=type_smooth))

}


# The main function

# Need to scale the observations before any regression!


GRADE<-function(observations, times_e,type_reg, lambdas, lambdas.fun=NULL,
                type_data,type_basis, type_smooth, xhat, xprime=NULL,...){

  p<-dim(observations[[1]])[2]-1
  if(type_basis=="penalized spline"){
   # Need to use the groupCD appraoch
    bases<-getPsi(xhat=xhat,times_e=times_e,type_basis=type_basis,  ...)
    lambda2s<-lambdas
    lambda1s<-lambdas.fun
      if(type_data=="Replicates"){
	  scores<-groupSearch.Y(observations=observations,bases=bases,times_e=times_e,
                            lambda1s=lambda1s,lambda2s=lambda2s)
      lambda1s.M<-array(0,dim=c(length(lambda2s),p ))
      l1l2.M<-array(0,dim=c(2,p ))
      bicl2<-gcvl2<-array(0,dim=c(length(lambda2s),p ))
      for(j in 1:p){
        for(l in 1:length(lambda2s)){
          lambda1s.M[l,j]<-lambda1s[which.min(scores$gcv[,l,j])]
          bicl2[l,j]<-scores$bic[which.min(scores$gcv[,l,j]),l,j]
        }
      }
      l1l2.M[2,]<-lambda2s[which.min(apply(bicl2,1,sum))]
        fits<-neighbourhood.Y(observations=observations,bases=bases,
                            lambda1s.M=lambda1s.M,times_e=times_e,
                            lambda2s=lambda2s,l1l2.M=l1l2.M)

      } else if(type_data=="Perturbations"){
	  	  if(length(lambdas.fun)==1){
		  lambda1s.M<-array(lambdas.fun,dim=c(length(lambda2s),p ))
		  l1l2.M<-NULL
	  } else{
		scores<-groupSearch.Y.P(observations=observations,bases=bases,times_e=times_e,
                                  lambda1s=lambda1s,lambda2s=lambda2s)
            lambda1s.M<-array(0,dim=c(length(lambda2s),p ))
            l1l2.M<-array(0,dim=c(2,p ))
            bicl2<-gcvl2<-array(0,dim=c(length(lambda2s),p ))
            for(j in 1:p){
              for(l in 1:length(lambda2s)){
                lambda1s.M[l,j]<-lambda1s[which.min(scores$gcv[,l,j])]
                bicl2[l,j]<-scores$bic[which.min(scores$gcv[,l,j]),l,j]
              }
            }
            l1l2.M[2,]<-lambda2s[which.min(apply(bicl2,1,sum))]
	  }

            fits<-neighbourhood.Y.P(observations=observations,bases=bases,
                                  lambda1s.M=lambda1s.M,times_e=times_e,
                                  lambda2s=lambda2s,l1l2.M=l1l2.M)
      }


 } else{

   # Prepare the basis
   bases<-getPsi(xhat=xhat,times_e=times_e,type_basis=type_basis,  ...)
     # check if the basis expansion is nonfullrank


   # Call the regression with the basis (keep things simple)
   if(type_reg=="Y"){
     # Call regression that comes with BICs
     if(type_data=="Replicates"){
       fits<-grpNeighbours.Y(observations=observations,bases=bases,
                             times_e=times_e,lambdas=lambdas,std_reg=T)
     } else if(type_data=="Perturbations"){
       fits<-grpNeighbours.Y.P(observations=observations,bases=bases,
                             times_e=times_e,lambdas=lambdas,std_reg=T)
     }

   }

     # Return the estimated neighbours


 }

# fits should be the return value of the intermediate function
 return(fits)

}



getGraph<-function(estimates,type="Y"){
  #observations is useless here)

  R_sm<-  estimates$R_sm
  deg_basis<-estimates$deg_basis
  if(type=="Derivative"){
    p<-(max(estimates$fits[[1]]$group)-R_sm)
  } else{p<-(max(estimates$fits[[1]]$group)-R_sm-1) }
  neighs<-array(0,dim=c(p,length(estimates$fits[[1]]$lambda),p) )
  for(j in 1:p){
    fits<-estimates$fits[[j]]
    # Get the estimated neighbours
    neighs[,,j]<-Neighbours(est=fits$beta,grp=fits$group,deg=deg_basis,p=p)
  }
  return(neighbours=neighs)
}

### Neigh_Recover
## Turn the estimated coefficients to a neighbourhood (regulators) of a node
##
##
CoeftoNeigh<-function(theta,group,deg,p,pre=0.001){
  neigh<-numeric(p)
  # Ignore the first two components of vectors theta and group
  NumInt<-(max(group)-p)
  for(i in (NumInt+1):length(group)){
    neigh[group[i]-NumInt]<-neigh[group[i]-NumInt]+theta[i]^2
  }
  return((sqrt(neigh)>pre))
}
Neighbours<-function(est,grp,pre=0.001,deg,p){
  neigh<-matrix(0,ncol=dim(est)[2],nrow=p)
  for(i in 1:dim(est)[2]){
    neigh[,i]<-CoeftoNeigh(theta=est[,i],group=grp,pre=pre,deg=deg,p=p)
  }
    return(neigh)
}

Betas<-function(est,grp,pre=0.001,deg,p,m){
  betas<-array(0,c(p,dim(est)[2],m ))
  for(i in 1:dim(est)[2]){
    betas[,i,]<-CoeftoBeta(theta=est[,i],group=grp,pre=pre,deg=deg,p=p,m=m)
  }
    return(betas)
}

CoeftoBeta<-function(theta,group,deg,p,pre=0.001,m){
  beta<-array(0,c(p,m))
  # Ignore the first two components of vectors theta and group
  NumInt<-(max(group)-p)
  grpcount<-rep(1,p)
  for(i in (NumInt+1):length(group)){
    itemp<-group[i]-NumInt
	beta[itemp,grpcount[itemp]]<- beta[itemp]+theta[i]^2
	grpcount[itemp]<-grpcount[itemp]+1
  }
  return(beta)
}
countGraph<-function(graph_est,graph_true,self=T){
  dims<-dim(graph_est)
  NP<-TP<-matrix(0,nrow=dims[1],ncol=dims[2])
  if(self==T){
    if(length(dims)==3) {
    for(j in 1:dims[3]){
      for(i in 1:dims[2]){
        NP[j,i]<-sum(graph_est[,i,j]) #NP
        TP[j,i]<-sum( (graph_est[,i,j]==graph_true[,j])&(graph_true[,j]==1) ) #TP
      }
    }
  } else{
    for(j in 1:dims[2]){
      NP[j,1]<-sum(graph_est[,j]) #NP
      TP[j,1]<-sum( (graph_est[,j]==graph_true[,j])&(graph_true[,j]==1) ) #TP
    }

  }

  } else{

    if(length(dims)==3) {
    for(j in 1:dims[3]){
      for(i in 1:dims[2]){
        NP[j,i]<-sum(graph_est[-j,i,j]) #NP minus diagonal
        TP[j,i]<-sum( (graph_est[-j,i,j]==graph_true[-j,j])&(graph_true[-j,j]==1) ) #TP  minus diagonal
      }
    }
  } else{
    for(j in 1:dims[2]){
      NP[j,1]<-sum(graph_est[-j,j]) #NP
      TP[j,1]<-sum( (graph_est[-j,j]==graph_true[-j,j])&(graph_true[-j,j]==1) ) #TP
    }

  }

  }

  NP_sum<-apply(NP,2,sum)
  TP_sum<-apply(TP,2,sum)
  return(list(NP=NP,TP=TP,NP_sum=NP_sum,TP_sum=TP_sum))
}





grpNeighbours.Y<-function(observations,bases,times_e,lambdas,std_reg,type_data="Replicates"){
  R<-length(observations)
  p<-dim(observations[[1]])[2]-1
  B<-list()
  Bobs<-list()
    for(r in 1:R){
      bases$Psi[[r]]<-bases$Psi[[1]]
    }
  for(r in 1:R){
    indexes<-match(round(observations[[r]][,1],5), round(times_e,5) )
    Bobs[[r]]<-list()
    for(j in 1:p){
      Bobs[[r]][[j]]<-scale(bases$Psi[[r]][[j]][indexes,],center=T,scale=F)
    }

  }
  B<-Bobs[[1]]
  if(R > 1){
    for(r in 2:R){
      for(j in 1:p)
        B[[j]]<-rbind(B[[j]],Bobs[[r]][[j]])
    }
  }

  m<-dim(B[[1]])[2]
  n<-dim(B[[1]])[1]

  # create intercepts if data is from perturbation experiments
    response<-do.call(rbind,observations)[,-1]
    response<-scale(response,T,F)
    intercepts<-rep(1,dim(response)[1])
    times<-do.call(rbind,observations)[,1]
    group<-c(1,2,2+rep(1:p,each=m))
    group_t<-group
    group_t[c(1,2)]<-NA;cInd<-T

    covariate<-do.call(cbind,B)
    covariate<-cbind(intercepts,times, covariate)
    scaleInd<-T;

  # check if the basis expansion is nonfullrank
  minimunvalue<-1
  for(j in 1:p){
    minimunvalue<-min(minimunvalue,min(svd(B[[j]])$d))
  }
  if(minimunvalue<1e-5){
    gcvscore<-bicscore<-array(Inf,dim=c(length(lambdas),p ))


    return(list(neighbour=NULL, neighbour.path=NULL,coefficients.path=NULL,BIC=bicscore,GCV=gcvscore, covariate=covariate,psi=bases$psi,group=group))
  } else{

  out<-list()
  gcvscore<-bicscore<-array(0,dim=c(length(lambdas),p ))
  for(j in 1:p){

    out[[j]]<-grplasso(x=covariate, y=scale(response[,j],center=F,scale=scaleInd),
                       center=cInd,index=group_t,lambda=(lambdas*2*n),
                       penscale=sqrt,model=LinReg(),standardize=std_reg)
    out[[j]]$beta<-out[[j]]$coef

    for(l in 1:length(lambdas)){
      betaest<-out[[j]]$beta[,l]
      MSE<-mean((scale(response[,j],F,scaleInd)-covariate%*%betaest)^2)
      nonezero<-round(abs(betaest),8)
      df<-sum(nonezero>0)
      bicscore[l,j]<- n*log(MSE)+log(n)*df
      gcvTemp<-MSE/(1-df/n)^2
      if(df<n){
        gcvscore[l,j]<-gcvTemp
      } else{
        gcvscore[l,j]<- Inf
      }

    }

  }

  neighs<-array(0,dim=c(p,length(lambdas),p) )
  BICneighs<-array(0,dim=c(p,p) )
  temp<-which.min( apply(bicscore,1,sum))
  beta.path<-list()
  for(j in 1:p){
    # Get the estimated neighbours
    neighs[,,j]<-Neighbours(est=out[[j]]$beta,grp=group,deg=dim(B[[1]])[2],p=p)
    BICneighs[,j]<-neighs[,temp,j]
	beta.path[[j]]<-out[[j]]$beta
  }

  return(list(neighbour=BICneighs, neighbour.path=neighs,coefficients.path=beta.path,BIC=bicscore,GCV=gcvscore, covariate=covariate,psi=bases$psi,group=group))
  }
  }


grpNeighbours.Y.P<-function(observations,bases,times_e,lambdas,std_reg){
  R<-length(observations)
  p<-dim(observations[[1]])[2]-1
  B<-list()
  Bobs<-list()
  for(r in 1:R){
    indexes<-match(round(observations[[r]][,1],5), round(times_e,5) )
    Bobs[[r]]<-list()
    for(j in 1:p){
      Bobs[[r]][[j]]<-scale(bases$Psi[[r]][[j]][indexes,],center=T,scale=F)
    }
  }
  B<-Bobs[[1]]
  if(R > 1){
    for(r in 2:R){
      for(j in 1:p)
        B[[j]]<-rbind(B[[j]],Bobs[[r]][[j]])
    }
  }

  m<-dim(B[[1]])[2]
  n<-dim(B[[1]])[1]

    obs<-list()
  intercepts<-numeric(0)
    for(r in 1:R){
      obs[[r]]<-scale(observations[[r]],T,T)
      temp<-numeric(R)
      temp[r]<-1
      intercepts<-rbind(intercepts,do.call(rbind,rep(list(temp),dim(obs[[r]])[1] )))

    }
    response<-do.call(rbind,obs)[,-1]

    times<-do.call(rbind,observations)[,1]
    times<-scale(times,T,F)
    group<-c(1:R,R+1,R+1+rep(1:p,each=m))
    group_t<-group
    group_t[1:(R+1)]<-NA;
    cInd<-T

    covariate<-do.call(cbind,B)
    covariate<-cbind(intercepts,times, covariate)
    scaleInd<-F;

  out<-list()
    gcvscore<-bicscore<-array(0,dim=c(length(lambdas),p ))
  for(j in 1:p){
    out[[j]]<-grplasso(x=covariate, y=scale(response[,j],center=F,scale=scaleInd),
                       center=cInd,index=group_t,lambda=(lambdas*2*n),
                       penscale=sqrt,model=LinReg(),standardize=std_reg)
    out[[j]]$beta<-out[[j]]$coef
    for(l in 1:length(lambdas)){
      betaest<-out[[j]]$beta[,l]
      MSE<-mean((scale(response[,j],T,scaleInd)-covariate%*%betaest)^2)
      nonezero<-round(abs(betaest),8)
      df<-sum(nonezero>0)
      bicscore[l,j]<- n*log(MSE)+log(n)*df
      gcvTemp<-MSE/(1-df/n)^2
      if(df<n){
        gcvscore[l,j]<-gcvTemp
      } else{
        gcvscore[l,j]<- Inf
      }
    }
  }
  neighs<-array(0,dim=c(p,length(lambdas),p) )
  BICneighs<-array(0,dim=c(p,p) )
  temp<-which.min( apply(bicscore,1,sum))
  beta.path<-list()
  for(j in 1:p){
    # Get the estimated neighbours
    neighs[,,j]<-Neighbours(est=out[[j]]$beta,grp=group,deg=dim(B[[1]])[2],p=p)
    BICneighs[,j]<-neighs[,temp,j]
	beta.path[[j]]<-out[[j]]$beta

  }
  return(list(neighbour.path=neighs,neighbour=BICneighs,coefficients.path=beta.path,BIC=bicscore,GCV=gcvscore,covariate=covariate,psi=bases$psi,group=group))
}
# Need edits
grpNeighbours.Xprime.P<-function(observations,bases,times_e,lambdas,std_reg){
  R<-length(observations)
  p<-dim(observations[[1]])[2]-1
  B<-list()
  Bobs<-list()
  for(r in 1:R){
    indexes<-match(round(observations[[r]][,1],5), round(times_e,5) )
    Bobs[[r]]<-list()
    for(j in 1:p){
      Bobs[[r]][[j]]<-scale(bases$psi[[r]][[j]][indexes,],center=T,scale=F)
    }
  }
  B<-Bobs[[1]]
  if(R > 1){
    for(r in 2:R){
      for(j in 1:p)
        B[[j]]<-rbind(B[[j]],Bobs[[r]][[j]])
    }
  }

  m<-dim(B[[1]])[2]
  n<-dim(B[[1]])[1]

    obs<-list()
  intercepts<-numeric(0)
    for(r in 1:R){
      obs[[r]]<-scale(observations[[r]],T,T)
      temp<-numeric(R)
      temp[r]<-1
      intercepts<-rbind(intercepts,do.call(rbind,rep(list(temp),dim(obs[[r]])[1] )))

    }
    response<-do.call(rbind,obs)[,-1]

    times<-do.call(rbind,observations)[,1]
    times<-scale(times,T,F)
    group<-c(1,1+rep(1:p,each=m))
    group_t<-group
    group_t[1:(R+1)]<-NA;
    cInd<-T

    covariate<-do.call(cbind,B)
    covariate<-cbind(intercepts,times, covariate)
    scaleInd<-F;

  out<-list()
    gcvscore<-bicscore<-array(0,dim=c(length(lambdas),p ))
  for(j in 1:p){
    out[[j]]<-grplasso(x=covariate, y=scale(response[,j],center=FALSE,scale=scaleInd),
                       center=cInd,index=group_t,lambda=(lambdas*2*n),
                       penscale=sqrt,model=LinReg(),standardize=std_reg)
    out[[j]]$beta<-out[[j]]$coef
    for(l in 1:length(lambdas)){
      betaest<-out[[j]]$beta[,l]
      MSE<-mean((scale(response[,j],T,scaleInd)-covariate%*%betaest)^2)
      nonezero<-round(abs(betaest),8)
      df<-sum(nonezero>0)
      bicscore[l,j]<- n*log(MSE)+log(n)*df
      gcvTemp<-MSE/(1-df/n)^2
      if(df<n){
        gcvscore[l,j]<-gcvTemp
      } else{
        gcvscore[l,j]<- Inf
      }
    }
  }
  neighs<-array(0,dim=c(p,length(lambdas),p) )
  BICneighs<-array(0,dim=c(p,p) )
  temp<-which.min( apply(bicscore,1,sum))
  beta.path<-list()
  for(j in 1:p){
    # Get the estimated neighbours
    neighs[,,j]<-Neighbours(est=out[[j]]$beta,grp=group,deg=dim(B[[1]])[2],p=p)
    BICneighs[,j]<-neighs[,temp,j]
	beta.path[[j]]<-out[[j]]$beta

  }
  return(list(neighbour.path=neighs,neighbour=BICneighs,coefficients.path=beta.path,BIC=bicscore,GCV=gcvscore,covariate=covariate,psi=bases$psi,group=group))
}



###########
# Start of function: getPsi
# Output should be a list of Basis matrices and penalty matrices (if any)
# For each system, create one set of estimates

getPsi<-function(xhat,times_e,type_basis, std=T, ...){

  R<-length(xhat)  # For replicates, R_sm=1; For Pertubations, R_sm>1;
  Psi<-psi<-list()
  K<-list()
  if(type_basis=="penalized spline"){
    bsb<-list()
    p<-dim(xhat[[1]])[2]
    N<-length(times_e)
    xall<-do.call(rbind,xhat)
    for(j in 1:p){
      x_temp<-xall[,j]
      specs<-getPercentile(x=x_temp,...)
      brs<-specs$percentile
      bsb[[j]]<-create.bspline.basis(norder=specs$norder,breaks=brs )
      temp2<-getbasispenalty(bsb[[j]])
      K[[j]]<-temp2
    }
    for(r in 1:R){
      psi[[r]]<-list()
      Psi[[r]]<-list()
      for(j in 1:p){
        temp<-getbasismatrix(xhat[[r]][,j], bsb[[j]])
        deg_basis<-dim(temp)[2]
        psi[[r]][[j]]<-temp
        tempPsi<-temp
        for(k in 1:deg_basis){
          tempPsi[,k]<-cumsum(temp[,k])*max(times_e)/N
        }
        Psi[[r]][[j]]<-tempPsi
      }
    }
  } else {


    for(r in 1:R){
      p<-dim(xhat[[r]])[2]
      N<-length(times_e)
      psi[[r]]<-list()
      Psi[[r]]<-list()

      for(j in 1:p){
        temp2<-numeric(0)
        if(type_basis== "bspline"){
          specs<-getPercentile(x=xhat[[r]][,j],...)
          knts<-specs$percentile[-c(1,length(specs$percentile))]
          temp<-bs(xhat[[r]][,j],degree=specs$norder,knots=knts )
        } else  if(type_basis=="SAODEspline") {

          specs<-getPercentile(x=xhat[[r]][,j],...)
          brs<-c(rep(min(xhat[[r]][,j]),3), specs$percentile, rep(max(xhat[[r]][,j]),3))
          bsb = SplineBasis(brs)
          temp<-evaluate(bsb,xhat[[r]][,j])

        }  else if(type_basis=="fourier"){
          rangevalue<-range(xhat[[r]][,j])+c(-0.1,0.1)
          bsb <- create.fourier.basis(rangeval=rangevalue, ...)
          temp<-eval.basis(xhat[[r]][,j],bsb)

        } else if(type_basis=="monomial") {
          rangevalue<-range(xhat[[r]][,j])+c(-0.1,0.1)
          bsb <- create.monomial.basis(rangeval=rangevalue, ...)
          temp<-eval.basis(xhat[[r]][,j],bsb)
        }
        deg_basis<-dim(temp)[2]
        psi[[r]][[j]]<-temp
        tempPsi<-temp
        for(k in 1:deg_basis){
          tempPsi[,k]<-cumsum(temp[,k])*max(times_e)/N
        }
        Psi[[r]][[j]]<-tempPsi
      }
    }

  }
  return(list(Psi=Psi,psi=psi,deg_basis=deg_basis,K=K))
}

getPercentile<-function(x,nspecs){
  nknots<-nspecs[2]
  norder<-nspecs[1]
  if(nknots>0){
  out<-seq(from=0, to=1, length.out=(nknots+2) )
  out<-quantile(x,probs=out )
  } else{out=NULL }
  return(list(percentile=out,norder=norder))
}


# use the Gram-Schimit process to orthogonalized the basis

#
#       if(std==T){
#         temp<-scale(temp,center=T,scale=F)
#         temp[,1]<-temp[,1]/sqrt(sum(temp[,1]^2))
#         if( deg_basis>1){
#           for(k in 2:deg_basis){
#             temp[,k]<-residuals(lsfit(x=temp[,1:(k-1)],y=temp[,k],intercept=F))
#             temp[,k]<-temp[,k]/sqrt(sum(temp[,k]^2))
#           }
#         }
#       }


### Extract values at measured time points
#     if(type=="Y"){
#       d<-1
#       times<-observations[[r]][,1]
#       covariate[[r]]<-matrix(0,nrow=length(times),ncol=dim(Psi[[r]])[2])
#       for(k in 1:length(smoothed$times_e)){
#         if(abs(times[d]-smoothed$times_e[k])<1e-5){
#           covariate[[r]][d,]<-c(Psi[[r]][k,])
#           d<-d+1
#         }
#         if(d > length(times)) break;
#       }
#     }



#######################
# Data generation code
EulerM<-function(Initial_value=NULL, range=NULL, gap=0.001, f, theta,... ){
  T=(range[2]-range[1])/gap + 1
  P<-length(Initial_value)
  out_full<-matrix(0,T,P)
  out_full[1,]<-Initial_value

  for(i in 1:(T-1)){
    out_full[i+1,]<-out_full[i,]+f(out_full[i,],theta)*gap
  }
  return(out_full)
}

LinearODE<-function(X,theta){
  #theta=(alpha,beta,gamma, dealta)
  XPrime<- theta[,-1]%*%X+theta[,1]
  return( XPrime)
  }



#######################

###############
# Example data:
#
# upp<-2*pi
# n=250
# tgrid<-seq(from=0,to=upp,by=0.001)
#
# set.seed(1)
# p<-10
#
# initialvalue<- {runif(p)-0.5}*2
# ks<-seq(from=1,to= p/2,length.out=p/2)
#
# thetas<-matrix(0,p,p)
#
# for(j in 1:{p/2}){
#   thetas[ 2*j-1  ,2*j]<- ks[j]
#   thetas[2*j, 2*j-1]<- {-ks[j]}
# }
# thetas<-cbind(rep(0,p),thetas)
#
# # initial values are pertubed around SP and bounded away from zero
# Xs<-EulerM(initialvalue,range=c(0,upp),gap=0.001,f=LinearODE,theta=thetas)
# #Xprime<-t(apply(Xs,1,Lotka_Volterra,theta=c(1,0.2,0.2,1))
# plot(Xs[,1]~tgrid,type="l",xlab="t",ylab="X",ylim=c(min(Xs),max(Xs)),col='white')
# for(j in 1:p){
#   lines(Xs[,j]~tgrid, col="red")
#   }
#
# Xprime = Xs
# for(i in 1:{dim(Xs)[1]}){
#   Xprime[i,]<-LinearODE(X=Xs[i,], theta=thetas )
# }
#
# plot(Xprime[,1]~tgrid,type="l",lty=2,xlab="t", ylab="X'",col='red',ylim=range(Xprime))
# for(j in 1:p){
#   lines(Xprime[,j]~tgrid, col="red",lty=2)
# }
#
# # Note: need to sample the observations
#
#
# corrupt<-function(X,times,sigma,gap=0.001){
#   Y<-X[times/gap+1,]
#   total_samples<-dim(Y)[1]*dim(Y)[2]
#   noise<-matrix(rnorm(total_samples, mean=0,sd=sigma), nrow=dim(Y)[1], ncol =dim(Y)[2] )
#   Y<-Y+noise
#   return(Y)
# }
#
# tobs<-seq(from=0,to=1,length.out=n)
# observations<-corrupt(X=Xs,times=tobs,sigma=0.5,gap=0.001)
#
# plot(Xs[,1]~tgrid,type="l",xlab="t",ylab="X",ylim=c(min(Xs),max(Xs)),col='red')
# for(j in 1:p){
#   lines(Xs[,j]~tgrid, col="red")
# }
#
# for(j in 1:p){
#   points(observations[,j]~tobs, col="red",pch=16)
# }

###################
## Apply our methods on this data set:

grpNeighbours.Linear.integral<-function(Ys, Xhat,times,times_e,lambdas){
  # Evaluate the integrals at times
  dels=times_e[2]-times_e[1]
  n=length(times)
  p=dim(Ys)[2]
  Psi=matrix(0, nrow=n,ncol=p )
  for(i in 1:length(times)){
    Psi[i,] = apply(Xhat[ times_e<times[i],],2,sum)*dels
  }
  response <- Ys
  intercepts<-rep(1,n)
  group<-c(1,1+{1:p})
  group_t<-group
  group_t[1]<-NA;cInd<-T

  covariate<-cbind(intercepts,Psi)
  scaleInd<-F;
  std_reg<-T
  out<-list()
  for(j in 1:p){

    out[[j]]<-grplasso(x=covariate, y=scale(response[,j],center=F,scale=scaleInd),
                       center=cInd,index=group_t,lambda=(lambdas*2*n),
                       penscale=sqrt,model=LinReg(),standardize=std_reg)
    out[[j]]$beta<-out[[j]]$coef
  }

  neighs<-array(0,dim=c(p,length(lambdas),p) )
  beta.path<-list()
  for(j in 1:p){
    # Get the estimated neighbours
    neighs[,,j]<-Neighbours(est=out[[j]]$beta,grp=group,deg=dim(B[[1]])[2],p=p)
    beta.path[[j]]<-out[[j]]$beta
  }
  return(list(neighbour.path=neighs,coefficients.path=beta.path,covariate=covariate,group=group))

}

grpNeighbours.Linear.derivative<-function(Xdot, Xhat,times,lambdas){

  response <- Xdot
  intercepts<-rep(1,dim(response)[1])
  n<-dim(response)[1]
  group<-c(1,1+{1:p})
  group_t<-group
  group_t[1]<-NA;cInd<-T

  covariate<-Xhat
  covariate<-cbind(intercepts,covariate)
  scaleInd<-F;
  std_reg<-T
  out<-list()
  for(j in 1:p){

    out[[j]]<-grplasso(x=covariate, y=scale(response[,j],center=F,scale=scaleInd),
                       center=cInd,index=group_t,lambda=(lambdas*2*n),
                       penscale=sqrt,model=LinReg(),standardize=std_reg)
    out[[j]]$beta<-out[[j]]$coef
  }

  neighs<-array(0,dim=c(p,length(lambdas),p) )
  beta.path<-list()
  for(j in 1:p){
    # Get the estimated neighbours
    neighs[,,j]<-Neighbours(est=out[[j]]$beta,grp=group,deg=dim(B[[1]])[2],p=p)
    beta.path[[j]]<-out[[j]]$beta
  }
  return(list(neighbour.path=neighs,coefficients.path=beta.path,covariate=covariate,group=group))

}