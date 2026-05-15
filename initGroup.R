dztpoisR <- function(k,lambda){
  return(lambda^k/((exp(lambda)-1)*factorial(k)))
}

init.group <- function(data,M=NA,inits=NA){
  buff <- data$buff
  X <- as.matrix(data$X)
  xlim <- c(min(X[,1]),max(X[,1]))+c(-buff, buff)
  ylim <- c(min(X[,2]),max(X[,2]))+c(-buff, buff)
  lambda.G <- inits$lambda.G
  p0.G <- inits$p0.G
  sigma.G <- inits$sigma.G
  p.I <- inits$p.I
  y.I <- data$y.I.obs
  ni <- nrow(y.I)
  J <- dim(y.I)[2]
  K <- dim(y.I)[3]
  groupID <- data$groupID.obs
  
  #initialize group activity centers
  s <- cbind(runif(M,xlim[1],xlim[2]),runif(M,ylim[1],ylim[2]))
  
  #make sure groups with captured individuals turned on
  z <- rep(0,M)
  z[unique(groupID)] <- 1
  
  #improve initial s for captured groups
  capgroups <- unique(groupID)
  y.I2D <- apply(y.I,c(1,2),sum)
  for(i in 1:length(capgroups)){
    these.guys <- which(groupID==capgroups[i])
    y.tmp <- y.I2D[these.guys,]
    if(length(these.guys)>1){
      y.tmp <- colSums(y.tmp)
    }
    trapcaps <- which(y.tmp>0)
    if(length(trapcaps)>1){
      meanloc <- colMeans(X[trapcaps,])
    }else{
      meanloc <- X[trapcaps,]
    }
    s[capgroups[i],] <- meanloc
  }
  
  
  D<- e2dist(s, X)
  pd <- p0.G*exp(-D*D/(2*sigma.G*sigma.G))
  y.G <- array(0,dim=c(M,J,K))
  for(i in 1:M){
    for(j in 1:J){
      for(k in 1:K){
        y.G[i,j,k] <- rbinom(1,1,pd[i,j])
      }
    }
  }
  #make sure y.G>0 if sample assigned to it
  for(i in 1:ni){
    idx <- which(y.I[i,,]>0,arr.ind=TRUE)
    if(K>1){
      for(j in 1:nrow(idx)){
        if(y.G[groupID[i],idx[j,1],idx[j,2]]==0){
          y.G[groupID[i],idx[j,1],idx[j,2]] <- 1
        }
        
      }
    }else{
      for(j in 1:length(idx)){
        if(y.G[groupID[i],idx[j],1]==0){
          y.G[groupID[i],idx[j],1] <- 1
        }
      }
    }
  }
  
  #group site use likelihood
  D <- e2dist(s, X)
  pd <- p0.G*exp(-D*D/(2*sigma.G*sigma.G))
  ll.yp <- dbinom(y.G,1,pd,log=TRUE)
  ll.yp.sum <- sum(ll.yp)
  if(!is.finite(sum(ll.yp.sum)))stop("Initial site visitation likelihood not finite. Try raising lam0.G and/or sigma.G")
  
  #individual likelihood given group site use
  lambda.tmp <- y.G[groupID,,]*p.I #reorder by individual groupID
  ll.yi <- dpois(y.I,lambda.tmp,log=TRUE)
  ll.yi.sum <- sum(ll.yi)
  if(!is.finite(sum(ll.yi.sum)))stop("Initial individual detection likelihood not finite. Shouldn't happen.")
  
  c.G <- c.G.det <- ll.group <- rep(0,M)
  for(i in 1:M){
    if(z[i]==1){
      c.G[i] <- sum(groupID==i)
      c.G.det[i] <- c.G[i]
      ll.group[i] <- log(dztpoisR(c.G[i],lambda.G))
    }else{
      c.G[i] <- rzapois(1,lambda.G)
      ll.group[i] <- log(dztpoisR(c.G[i],lambda.G))
    }
  }
  ll.group.sum <- sum(ll.group)
  if(!is.finite(sum(ll.group.sum)))stop("Initial group size likelihood not finite. Shouldn't happen.")
  return(list(z=z,s=s,y.I=y.I,y.G=y.G,c.G=c.G,c.G.det=c.G.det,groupID=groupID))
}