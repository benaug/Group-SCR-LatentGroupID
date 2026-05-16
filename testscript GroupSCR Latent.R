library(nimble)
library(coda)
source("sim.GroupSCR.R")
source("initGroupLatent.R")
source("NimbleModel GroupSCR Latent.R")
source("NimbleFunctions GroupSCR Latent.R")
source("sSampler.R")

#must run this line 
nimbleOptions(determinePredictiveNodesInModel = FALSE)

#Simulate some data
N.group <- 40 #number of groups
lambda.G <- 5 #group size parameter (zero-truncated Poisson lambda)
p0.G <- 0.5 #probability of group visit at activity center
sigma.G <- 0.5 #group site visit spatial scale parameter
p.I <- 0.5 #individual detection probability|group site visitation
K <- 5 #number of occasions.
X <- expand.grid(1:12,1:12) #trapping array
buff <- 2 #state space buffer

data <- sim.GroupSCR(N.group=N.group,lambda.G=lambda.G,p0.G=p0.G,sigma.G=sigma.G,p.I=p.I,K=K,X=X,buff=buff)
#Is data sufficient to fit model?
rowSums(data$y.I.obs) #number of detections per detected individual. This model requires some minimal level
mean(rowSums(data$y.I.obs))
#but unsure how many is not enough

#latent group membership is informed by detection locations but also
#by individual co-detections at same site-occasion
detected.per.group <- table(data$groupID.obs)# detected members per true group
y.ind.occ <- apply(data$y.I.obs, c(1,2), sum) > 0 # number of detected individuals per group-occasion
group.occ.counts <- table(data$groupID.obs[row(y.ind.occ)[y.ind.occ]],
                          col(y.ind.occ)[y.ind.occ])
sum(group.occ.counts >= 2) #how many detection events with this many co-detected group members
mean(group.occ.counts[group.occ.counts > 0]) #mean number of co-detected group members|at least 1 detected

#plot simulated data
par(mfrow=c(1,1),ask=FALSE)
xlim <- c(min(X[,1]),max(X[,1]))+c(-buff, buff)
ylim <- c(min(X[,2]),max(X[,2]))+c(-buff, buff)
plot(NA,pch=16,xlim=xlim,ylim=ylim,xlab="X",ylab="Y",main="Simulated Data")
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
text(data$s[,1],data$s[,2],data$c.G,cex=0.65)
points(X,pch=4)

####Fit model
M <- 80 #group data augmentation level
J <- nrow(data$X) #number of traps
K <- data$K #number of occasions

#initialize some data objects/latent variables
#Starting at true parameter values to speed convergence. Don't do this in practice.
inits <- list(lambda.G=lambda.G,p0.G=p0.G,sigma.G=sigma.G,p.I=p.I)
#initTrue: can init groupIDs to truth for development/testing
#otherwise, uses k-means clustering of mean individual detection locations
#init.multiplier controls mean number of initial groups. can init multiple chains with different multipliers
#you may get warning about kmeans not converging for data sets with weak spatial structure in individual
#detections that is fine since these are just inits.
#Observation: it is easier to converge from too many groups via splits than from too few via merges
init.multiplier <- 2
nimbuild <- init.group.Latent(data=data,M=M,inits=inits,initTrue=FALSE,init.multiplier=init.multiplier)
length(unique(nimbuild$groupID)) #initial clusters

#inits for nimble. must init N.group=sum(nimbuild$z) for NPDA to work
Niminits <- list(z=nimbuild$z,N.group=sum(nimbuild$z),lambda.N.group=sum(nimbuild$z), #initializing expected group size to match realized
                 s=nimbuild$s,y.I.unobs=array(0,dim=c(M,J,K)),#y.I.unobs must go in inits 
                 c.G=nimbuild$c.G,groupID=nimbuild$groupID,
                 c.G.det=nimbuild$c.G.det,
                 lambda.G=inits$lambda.G,p0.G=inits$p0.G,sigma.G=inits$sigma.G,p.I=inits$p.I)

#constants for Nimble
ni <- nrow(data$y.I.obs) #number of captured individuals
constants <- list(M=M,J=J,K=K,xlim=data$xlim,ylim=data$ylim,ni=ni)

#Supply data to Nimble.
Nimdata <- list(y.I=data$y.I.obs,X=data$X) #supply y.I.unobs in inits, not here

#set parameters to monitor
parameters <- c('lambda.N.group',"lambda.G","p0.G","sigma.G","p.I","N.group","N.ind","n")
parameters2 <- "groupID"

start.time <- Sys.time()
Rmodel <- nimbleModel(code=NimModel, constants=constants, data=Nimdata,check=FALSE,
                      inits=Niminits)
#we will add samplers for N.group/z, c.G, s and group stuff below
config.nodes <- c('lambda.G','p0.G','sigma.G',"p.I","lambda.N.group")
conf <- configureMCMC(Rmodel,monitors=parameters,thin=2,
                      monitors2=parameters2,thin2=25,
                      nodes=config.nodes)

#add update for c.G/N.ind
#if z=0, we propose from count prior, if z=1, we propose to add/subtract 1 at a time
#how many count proposals per iteration when z=1. maybe good rule of thumb below?
lambda.G.use <- lambda.G #can use lambda.G for simulated data sets, or best guess/prelimnary point estimate for real data
count.ups <- max(1,round(sqrt(lambda.G.use + 1)))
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
                               count.ups=count.ups),silent = TRUE)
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
conf$addSampler(target = c("N.group"),
                type = 'zSampler',control = list(z.ups=z.ups,M=M,
                                                 y.I.unobs.nodes=y.I.unobs.nodes,pd.G.nodes=pd.G.nodes,
                                                 N.group.node=N.group.node,
                                                 calcNodes=calcNodes),silent = TRUE)

#Two types of groupID updates
#1) Move single individual updates
#1a) Move 1 detected individual to another group
#1b) Swap 1 detected individual between groups
#1c) Swap 1 detected individual for an undetected individual
#I am unsure if all 3 types are required, may depend on data set
#number of proposals of each type. Using a fraction of detected individuals ni
n.move.d <- round(ni*0.25) #move 1 detected
n.swap.dd <- round(ni*0.25) #swap 2 detected
n.swap.du <- round(ni*0.25) #swap detected for undetected
#spatial proposals are a function of current sigma.G: sigma.prop <- prop.multiplier*sigma.G
#not sure what is optimal, but it should be at least 1. I think this is less important than in the merge/split update
prop.multiplier <- 1.5
y.I.nodes <- Rmodel$expandNodeNames(paste0("y.I.unobs"))
c.G.nodes <- Rmodel$expandNodeNames(paste0("c.G"))
groupID.nodes <- Rmodel$expandNodeNames(paste0("groupID"))
c.G.det.nodes <- Rmodel$expandNodeNames(paste0("c.G.det"))
c.G.undet.nodes <- Rmodel$expandNodeNames(paste0("c.G.undet"))
calcNodes <- c(groupID.nodes,c.G.nodes,c.G.det.nodes,c.G.undet.nodes,y.I.nodes,'n')
conf$addSampler(target = paste0("y.I.unobs[1:",M,",1:",J,",1:",K,"]"),
                type = 'IDSamplerMove1All',control = list(M=M,ni=ni,y.I.nodes=y.I.nodes,
                                                   c.G.nodes=c.G.nodes,calcNodes=calcNodes,
                                                   n.move.d=n.move.d,n.swap.dd=n.swap.dd,
                                                   n.swap.du=n.swap.du,prop.multiplier=prop.multiplier),
                silent = TRUE)
#2) Move individuals and turn on/off a group at the same time
#get average individual detection locations, used for both
y.I2D <- apply(data$y.I.obs,c(1,2),sum)
x.ind <- y.ind <- rep(NA,ni)
for(i in 1:ni){
  trapcap <- which(y.I2D[i,]>0)
  if(length(trapcap)>1){
    x.ind[i] <- mean(X[trapcap,1])
    y.ind[i] <- mean(X[trapcap,2])
  }else{
    x.ind[i] <- X[trapcap,1]
    y.ind[i] <- X[trapcap,2]
  }
}

#2a) Split/Merge Sampler: proposes to split 1 group into 2 or merge 2 groups into 1
#Split proposals use two anchor individuals, one for each proposed daughter group
#Remaining detected individuals are assigned by relative spatial proximity to the two anchors
#This tends to propose partitions of the whole group into two spatially coherent pieces
split.ups <- round(M*0.125) #number of split/merge proposals per iteration. No idea what is optimal.
#spatial proposals are a function of current sigma.G: sigma.prop <- prop.multiplier*sigma.G
#not sure what is optimal, but I think we want it to be more broad than sigma.G so >1
prop.multiplier <- 1.5
#probability of proposing a split (vs. merge). no idea what is optimal
p.split <- 0.5 #probability of split vs. merge
y.I.nodes <- Rmodel$expandNodeNames(paste0("y.I.unobs"))
pd.G.nodes <- Rmodel$expandNodeNames(paste0("pd.G"))
c.G.nodes <- Rmodel$expandNodeNames(paste0("c.G"))
groupID.nodes <- Rmodel$expandNodeNames(paste0("groupID"))
z.nodes <- Rmodel$expandNodeNames(paste0("z"))
c.G.det.nodes <- Rmodel$expandNodeNames(paste0("c.G.det"))
c.G.undet.nodes <- Rmodel$expandNodeNames(paste0("c.G.undet"))
N.group.node <- "N.group"
calcNodes <- c(groupID.nodes,c.G.nodes,c.G.det.nodes,c.G.undet.nodes,
               z.nodes,N.group.node,pd.G.nodes,y.I.nodes,'n')
conf$addSampler(target = paste0("y.I.unobs[1:",M,",1:",J,",1:",K,"]"),
                type = 'IDSamplerSplitMerge',control = list(M=M,ni=ni,
                                                   split.ups=split.ups,p.split=p.split,
                                                   prop.multiplier=prop.multiplier,
                                                   y.I.nodes=y.I.nodes,pd.G.nodes=pd.G.nodes,
                                                   c.G.nodes=c.G.nodes,N.group.node=N.group.node,
                                                   c.G.undet.nodes=c.G.undet.nodes,
                                                   calcNodes=calcNodes,x.ind=x.ind,y.ind=y.ind),
                silent = TRUE)

#2b) Peel/Merge Sampler: proposes to split 1 group into 2 or merge 2 groups into 1
#Split proposals use one anchor individual to seed a peeled-off daughter group
#Remaining detected individuals join the peeled-off group based on proximity to that anchor
#This tends to propose local subcluster splits, often peeling a smaller group from a larger parent

peel.ups <- round(M*0.125) #number of peel/merge proposals per iteration. No idea what is optimal.
#rho.peel controls the balance of the peel split 
#larger values put more detected individuals with the peel anchor
#smaller values leave more detected individuals in the original group
#an individual with same x.ind and y.ind as anchor has roughly a rho.peel/(1+rho.peel) prob of moving with anchor
#so, rho.peel=0.5 -> 0.33, rho.peel=1 -> 0.5, rho.peel=2 -> 0.67
#no idea what is optimal, but it seems like you should favor moving individuals with same mean detection location together
rho.peel <- 2
#probability of proposing a split (vs. merge). no idea what is optimal
p.split <- 0.5
#spatial proposals are a function of current sigma.G: sigma.prop <- prop.multiplier*sigma.G
#not sure what is optimal, but I think we want it to be more broad than sigma.G so >1
prop.multiplier <- 1.5
conf$addSampler(target = paste0("y.I.unobs[1:",M,",1:",J,",1:",K,"]"),
                type = 'IDSamplerPeelMerge',
                control = list(M=M,ni=ni,
                               peel.ups=peel.ups,p.split=p.split,
                               prop.multiplier=prop.multiplier,
                               rho.peel=rho.peel,
                               y.I.nodes=y.I.nodes,pd.G.nodes=pd.G.nodes,
                               c.G.nodes=c.G.nodes,N.group.node=N.group.node,
                               c.G.undet.nodes=c.G.undet.nodes,
                               calcNodes=calcNodes,x.ind=x.ind,y.ind=y.ind),
                silent = TRUE)

#add activity center sampler. MH when z==1, propose from prior when z==0
for(i in 1:M){
  conf$addSampler(target = paste("s[",i,", 1:2]", sep=""),
                  type = 'sSampler',control=list(i=i,xlim=data$xlim,ylim=data$ylim),silent = TRUE)
}

#AF slice really improves mixing, but slower than independent RW samplers. Probably a good trade-off.
#But does improved mixing for these params propagate to N.ind and N.group?
#Anyways, they won't help if posterior correlation is not strong. Depends on true parameter values, design, etc.
#RW_block may be efficient, but probably keep independent samplers, too.
# conf$removeSampler(c("p.I","p0.G","sigma.G"))
# conf$addSampler(target = c("p.I","p0.G","sigma.G"),
#                 type = 'AF_slice',
#                 control = list(adaptive=TRUE),
#                 silent = TRUE)
#keep independent samplers and add RW block
conf$addSampler(target = c("p0.G","sigma.G"),
                type = 'RW_block',
                control = list(adaptive=TRUE),
                silent = TRUE)

#Build and compile
Rmcmc <- buildMCMC(conf)
# runMCMC(Rmcmc,niter=10) #this will run in R, used for better debugging
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc, project = Rmodel)

#Run the model
start.time2 <- Sys.time()
Cmcmc$run(5000,reset=FALSE) #short run for demonstration. Can run again to continue sampling where it stopped.
end.time <- Sys.time()
end.time-start.time  # total time for compilation, replacing samplers, and fitting
end.time-start.time2 # post-compilation run time

burnin <- 500
mvSamples <- as.matrix(Cmcmc$mvSamples)
plot(mcmc(mvSamples[burnin:nrow(mvSamples),]))

N.group #number of groups
data$N.ind #true number of individuals
data$n.group #true number of detected groups

#Posterior probability we detected n = x groups
round(table(mvSamples[-c(1:burnin),"n"])/(nrow(mvSamples)-burnin),2)

library(MCMCglmm)
mvSamples2 <- as.matrix(Cmcmc$mvSamples2)
burnin2 <- 25
ID.idx <- grep("groupID",colnames(mvSamples2))
IDpost <- round(posterior.mode(mcmc(mvSamples2[burnin2:nrow(mvSamples2),ID.idx])))
#For simulated data sets, comparing posterior mode ID to truth.
#Numbers will not be the same, but all samples with same true ID will have
#same ID in posterior mode when posterior mode is exactly correct. Numbers just don't match up.
cbind(data$groupID.obs,round(IDpost))

#calculate posterior probability of pairwise sample matches
#P(sample x belongs to same individual as sample y)
n.iter <- nrow(mvSamples2)-burnin2+1
pair.probs <- matrix(NA,ni,ni)
for(i in 1:ni){
  for(j in 1:ni){
    count <- 0
    for(iter in burnin2:nrow(mvSamples2)){
      count <- count+1*(mvSamples2[iter,ID.idx[j]]==mvSamples2[iter,ID.idx[i]])
    }
    pair.probs[i,j] <- count/n.iter
  }
}

this.ind <- 1 #sample number to look at
this.ind <- this.ind + 1
pair.probs[this.ind,] #probability this individual is from same group as all other individuals
pair.probs[this.ind,data$groupID.obs==data$groupID.obs[this.ind]] #for simulated data, these are the other individuals truly from same group

data$si.obs[this.ind,] #true location
sum(data$groupID==data$groupID.obs[this.ind]) #true group size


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