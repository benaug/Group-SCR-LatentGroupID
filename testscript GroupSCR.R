library(nimble)
source("sim.GroupSCR.R")
source("initGroup.R")
source("NimbleModel GroupSCR.R")
source("NimbleFunctions GroupSCR.R")
source("sSampler.R")

#Simulate some data
N.group <- 40 #number of groups
lambda.G <- 10 #group size parameter (zero-truncated Poisson lambda)
p0.G <- 0.5 #probability of group visit at activity center
sigma.G <- 0.5 #group site visit spatial scale parameter
p.I <- 0.5 #individual detection probability|group site visitation
K <- 5 #number of occasions
X <- expand.grid(1:10,1:10) #trapping array
buff <- 2 #state space buffer

data <- sim.GroupSCR(N.group=N.group,lambda.G=lambda.G,p0.G=p0.G,sigma.G=sigma.G,p.I=p.I,K=K,X=X,buff=buff)

#plot simulated data
par(mfrow=c(1,1),ask=FALSE)
xlim <- c(min(X[,1]),max(X[,1]))+c(-buff, buff)
ylim <- c(min(X[,2]),max(X[,2]))+c(-buff, buff)
plot(NA,pch=16,xlim=xlim,ylim=ylim,xlab="X",ylab="Y")
visiti <- which(rowSums(data$y.G)>0)
y.G2D <- apply(data$y.G,c(1,2),sum)
for(i in visiti){
  trapcap <- which(y.G2D[i,]>0)
  for(j in trapcap){
    lines(x=c(data$s[i,1],X[j,1]),y=c(data$s[i,2],X[j,2]),lty=3)
  }
}
capi <- which(rowSums(data$y.I)>0)
y.I2D <- apply(data$y.I,c(1,2),sum)
for(i in capi){
  trapcap <- which(y.I2D[i,]>0)
  for(j in trapcap){
    ID <- data$groupID[i]
    lines(x=c(data$s[ID,1],X[j,1]),y=c(data$s[ID,2],X[j,2]),lty=1,col="#999999",lwd=2)
  }
}
points(data$s,cex=2,col="#56B4E9",pch=16)
text(x=data$s[,1],y=data$s[,2],labels=as.character(data$c.G),cex=0.75)
points(X,pch=4)

####Fit model
M <- 80 #group data augmentation level

#initialize some data objects/latent variables
inits <- list(lambda.G=lambda.G,p0.G=p0.G,sigma.G=sigma.G,p.I=p.I)
nimbuild <- init.group(data=data,M=M,inits=inits)

#inits for nimble. must init N.group=sum(nimbuild$z) for NPDA to work
#Starting at true parameter values to speed convergence. Don't do this in practice.
Niminits <- list(z=nimbuild$z,N.group=sum(nimbuild$z),lambda.N.group=sum(nimbuild$z),
                 s=nimbuild$s,c.G=nimbuild$c.G,
                 lambda.G=inits$lambda.G,p0.G=inits$p0.G,sigma.G=inits$sigma.G,p.I=inits$p.I)

#constants for Nimble
J <- nrow(data$X)
K <- data$K
ni <- nrow(data$y.I.obs) #number of captured individuals
constants <- list(M=M,J=J,K=K,xlim=data$xlim,ylim=data$ylim,ni=ni,
                c.G.det=nimbuild$c.G.det,groupID=nimbuild$groupID)

#Supply data to Nimble.
Nimdata <- list(y.I=data$y.I.obs,y.I.unobs=array(0,dim=c(M,J,K)),X=data$X)

#set parameters to monitor
parameters <- c('lambda.N.group',"lambda.G","p0.G","sigma.G","p.I","N.group","N.ind")
nt <- 1 #set thinning rate

start.time <- Sys.time()
Rmodel <- nimbleModel(code=NimModel, constants=constants, data=Nimdata,check=FALSE,
                      inits=Niminits)
config.nodes <- c('lambda.G','p0.G','sigma.G',"p.I","lambda.N.group") #we will add samplers for N.group/z, c.G, and s below
conf <- configureMCMC(Rmodel,monitors=parameters,thin=nt,nodes=config.nodes)

#add update for c.G/N.ind
for(i in 1:M){
  y.I.unobs.nodes <- Rmodel$expandNodeNames(paste("y.I.unobs[",i,",1:",J,",1:",K,"]"))
  c.G.node <- Rmodel$expandNodeNames(paste("c.G[",i,"]", sep=""))
  c.G.undet.node <- Rmodel$expandNodeNames(paste("c.G.undet[",i,"]", sep=""))
  c.G.nodes <- c(c.G.node,c.G.undet.node)
  N.ind.node <- "N.ind"
  calcNodes <- c(c.G.nodes,y.I.unobs.nodes,N.ind.node)
  conf$addSampler(target = paste("c.G[",i,"]", sep=""),
                  type = 'cSampler',
                  control=list(i=i,y.I.unobs.nodes=y.I.unobs.nodes,c.G.nodes=c.G.nodes,
                               N.ind.node=N.ind.node,calcNodes=calcNodes,
                               c.G.det=nimbuild$c.G.det[i],
                               count.ups=5),silent = TRUE)
}

#add update for N.group/z/N.ind
z.ups <- round(M*0.25) # how many N.group/z proposals per iteration? Not sure what is optimal, setting to 25% of M here.
#nodes used for update
y.I.unobs.nodes <- Rmodel$expandNodeNames(paste("y.I.unobs[1:",M,",1:",J,",1:",K,"]"))
pd.G.nodes <- Rmodel$expandNodeNames(paste("pd.G[1:",M,",1:",J,"]"))
N.group.node <- "N.group"
N.ind.node <- "N.ind"
z.nodes <- Rmodel$expandNodeNames(paste("z[1:",M,"]"))
calcNodes <- c(N.group.node,N.ind.node,pd.G.nodes,y.I.unobs.nodes,z.nodes)
y.I2D <- apply(data$y.I,c(1,2),sum)
group.detected <- rep(0,M)
group.detected[unique(data$groupID.obs)] <- 1
conf$addSampler(target = c("N.group"),
                type = 'zSampler',control = list(z.ups=z.ups,M=M,group.detected=group.detected,
                                                 y.I.unobs.nodes=y.I.unobs.nodes,pd.G.nodes=pd.G.nodes,
                                                 N.group.node=N.group.node,
                                                 calcNodes=calcNodes),silent = TRUE)


#"sSampler" is a RW block update for the x and y locs with no covariance,
#that only tunes when z=1. When z=0, it draws from the prior, assumed to be uniform. 
conf$removeSampler(paste("s[1:",M,", 1:2]", sep=""))
for(i in 1:M){
  conf$addSampler(target = paste("s[",i,", 1:2]", sep=""),
                  type = 'sSampler',control=list(i=i,xlim=data$xlim,ylim=data$ylim),silent = TRUE)
}

#p0.G and sigma.G likely correlated, consider blocking. If data very sparse, p.I may be correlated with p0.G and sigma.G, too.
#AF slice really improves mixing, but slower than block RW samplers. Probably a good trade-off.
#remove independent samplers and add AF_slice
conf$removeSampler(c("p0.G","sigma.G"))
conf$addSampler(target = c("p0.G","sigma.G"),
                type = 'AF_slice',
                control = list(adaptive=TRUE),
                silent = TRUE)
#keep independent samplers and add RW block
# conf$addSampler(target = c("p0.G","sigma.G"),
#                 type = 'RW_block',
#                 control = list(adaptive=TRUE),
#                 silent = TRUE)

# Build and compile
Rmcmc <- buildMCMC(conf)
# runMCMC(Rmcmc,niter=1) #this will run in R, used for better debugging
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc, project = Rmodel)

# Run the model
start.time2 <- Sys.time()
Cmcmc$run(2500,reset=FALSE) #short run for demonstration. Can run again to continue sampling where it stopped.
end.time <- Sys.time()
end.time-start.time  # total time for compilation, replacing samplers, and fitting
end.time-start.time2 # post-compilation run time

library(coda)
mvSamples <- as.matrix(Cmcmc$mvSamples)
plot(mcmc(mvSamples[250:nrow(mvSamples),]))

N.group
data$N.ind #true number of individuals

#check posterior correlation
round(cor(mcmc(mvSamples[250:nrow(mvSamples),])),2)


#final posterior state, can compare to data plot above
par(mfrow=c(1,1),ask=FALSE)
plot(NA,pch=16,xlim=xlim,ylim=ylim,xlab="X",ylab="Y",main="Final Posterior States")
capi <- which(rowSums(Cmodel$y.I)>0)
y.I2D <- apply(Cmodel$y.I,c(1,2),sum)
for(i in capi){
  trapcap <- which(y.I2D[i,]>0)
  for(j in trapcap){
    ID <- Cmodel$groupID[i]
    lines(x=c(Cmodel$s[ID,1],X[j,1]),y=c(Cmodel$s[ID,2],X[j,2]),lty=1,col="#999999",lwd=2)
  }
}
points(Cmodel$s[Cmodel$z==1,],cex=2,col="#56B4E9",pch=16)
text(Cmodel$s[Cmodel$z==1,1],Cmodel$s[Cmodel$z==1,2],Cmodel$c.G[Cmodel$z==1],cex=0.65)
points(X,pch=4)
