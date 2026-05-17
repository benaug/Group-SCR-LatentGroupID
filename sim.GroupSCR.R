e2dist <- function (x, y){
  i <- sort(rep(1:nrow(y), nrow(x)))
  dvec <- sqrt((x[, 1] - y[i, 1])^2 + (x[, 2] - y[i, 2])^2)
  matrix(dvec, nrow = nrow(x), ncol = nrow(y), byrow = F)
}

sim.GroupSCR <- function(N.group=NA,lambda.G=NA,p0.G=NA,sigma.G=NA,p.I=NA,K=NA,X=NA,buff=NA){
  library(VGAM)
  # # simulate a population of group activity centers
  s <- cbind(runif(N.group, min(X[,1])-buff,max(X[,1])+buff), runif(N.group,min(X[,2])-buff,max(X[,2])+buff))
  D <- e2dist(s,X)
  pd.G <- p0.G*exp(-D*D/(2*sigma.G*sigma.G))
  J <- nrow(X)
  # Simulate latent group site use history
  y.G <- array(0,dim=c(N.group,J,K))
  for(i in 1:N.group){
    for(j in 1:J){
      for(k in 1:K){
        y.G[i,j,k] <- rbinom(1,1,pd.G[i,j])
      }
    }
  }
  #Group membership stuff
  c.G <- rzapois(N.group,lambda.G) #per group individual abundance
  N.ind <- sum(c.G) #total individual abundance
  groupID <- rep(1:N.group,times=c.G) #assign individuals group IDs
  
  #Simulate individual detection history
  y.I <- array(0,dim=c(N.ind,J,K))
  for(i in 1:N.ind){
    for(j in 1:J){
      for(k in 1:K){
        y.I[i,j,k] <- rbinom(1,1,p.I*y.G[groupID[i],j,k])
      }
    }
  }
  si <- cbind(rep(s[,1],times=c.G),rep(s[,2],times=c.G))
  keep <- which(rowSums(y.I)>0)
  y.I.obs <- y.I[keep,,]
  if(K==1){
    y.I.obs <- array(y.I.obs,dim=c(dim(y.I.obs),K))
  }
  si.obs <- si[keep,]
  groupID.obs <- groupID[keep]
  n.group <- length(unique(groupID.obs))
  xlim <- c(min(X[,1]),max(X[,1]))+c(-buff, buff)
  ylim <- c(min(X[,2]),max(X[,2]))+c(-buff, buff)
  out <- list(y.G=y.G,s=s,X=X, K=K,y.I=y.I,si=si,y.I.obs=y.I.obs,si.obs=si.obs,c.G=c.G,
            groupID=groupID,groupID.obs=groupID.obs,buff=buff,N.ind=N.ind,n.group=n.group,
            xlim=xlim,ylim=ylim)
  return(out)
}