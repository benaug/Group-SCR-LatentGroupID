dztpoisR <- function(k,lambda){
  return(lambda^k/((exp(lambda)-1)*factorial(k)))
}

init.group.Latent <- function(data,M=NA,inits=NA,init.multiplier=1.5,initTrue=FALSE,plot.it=TRUE){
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
  
  #simulate group activity centers (will replace some for initialized detected groups below)
  s <- cbind(runif(M,xlim[1],xlim[2]),runif(M,ylim[1],ylim[2]))
  z <- rep(0,M) #only turn on z's for initialized detecetd groups
  #get mean individual detection locations
  y.I2D <- apply(y.I,c(1,2),sum)
  u <- matrix(NA,ni,2)
  for(l in 1:ni){
    trapcaps <- which(y.I2D[l,]>0)
    if(length(trapcaps)>1){
      u[l,] <- colMeans(X[trapcaps,])
    }else{
      u[l,] <- X[trapcaps,]
    }
  }
  
  if(initTrue){ #if we initialize from truth (for simulated data set)
    groupID <- data$groupID.obs
    #get better s inits for detected groups
    detgroups <- unique(groupID)
    for(i in 1:length(detgroups)){
      these.guys <- which(groupID==detgroups[i])
      s[detgroups[i],] <- colMeans(u[these.guys,,drop=FALSE])
    }
    z[detgroups]<- 1
  }else{ #otherwise, use kmeans clustering of u
    n.init <- min(ni,M,max(2,ceiling(init.multiplier*ni/lambda.G)))
    n.init <- min(n.init, nrow(unique(u)))
    if(n.init < ni){
      km <- kmeans(u,centers=n.init,nstart=20,iter.max=1000)
      cl <- km$cluster
    }else{
      cl <- 1:ni
    }
    active.labels <- sample(1:M,n.init)
    groupID <- active.labels[cl]
    z <- rep(0,M)
    z[active.labels] <- 1
    for(k in 1:n.init){
      s[active.labels[k],] <- colMeans(u[cl==k,,drop=FALSE])
    }
  }
  
  D <- e2dist(s, X)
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
  
  # z <- rep(0,M)
  # z[unique(groupID)] <- 1
   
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
  if(plot.it){
    par(mfrow=c(1,1),ask=FALSE)
    xlim <- data$xlim
    ylim <- data$ylim
    plot(NA,pch=16,xlim=xlim,ylim=ylim,xlab="X",ylab="Y",main="Initial States")
    # visiti <- which(rowSums(y.G)>0)
    # y.G2D <- apply(y.G,c(1,2),sum)
    # for(i in visiti){
    #   trapcap <- which(y.G2D[i,]>0)
    #   for(j in trapcap){
    #     lines(x=c(s[i,1],X[j,1]),y=c(s[i,2],X[j,2]),lty=3)
    #   }
    # }
    capi <- which(rowSums(y.I)>0)
    y.I2D <- apply(y.I,c(1,2),sum)
    for(i in capi){
      trapcap <- which(y.I2D[i,]>0)
      for(j in trapcap){
        lines(x=c(s[groupID[i],1],X[j,1]),y=c(s[groupID[i],2],X[j,2]),lty=1,col="#999999",lwd=2)
      }
    }
    points(s,cex=2,col="#56B4E9",pch=16)
    text(s[,1],s[,2],data$c.G,cex=0.65)
    points(X,pch=4)
  }
  return(list(z=z,s=s,y.I=y.I,y.G=y.G,c.G=c.G,c.G.det=c.G.det,groupID=groupID))
}