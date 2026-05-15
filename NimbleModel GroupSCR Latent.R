NimModel <- nimbleCode({
  #group size prior
  lambda.G ~ dunif(0,100)
  #group site visitation priors
  p0.G ~ dunif(0,1)
  sigma.G ~ dunif(0,100)
  #individual detection prior
  p.I ~ dunif(0,1)
  #expected and realized abundance, N.group/z updated in custom update
  lambda.N.group ~ dunif(0,1000)
  N.group ~ dpois(lambda.N.group)
  for(i in 1:M){
    s[i,1] ~ dunif(xlim[1],xlim[2])
    s[i,2] ~ dunif(ylim[1],ylim[2])
    #group size
    c.G[i] ~ dztpois(lambda.G) #zero-truncated Poisson
    c.G.undet[i] <- c.G[i] - c.G.det[i] #number of undetected group members
    #site visitation - can skip z[i]=0 when marginalizing over y.G (latent group detection events)
    pd.G[i,1:J] <- GetVisitProb(s=s[i,1:2],X=X[1:J,1:2],p0.G=p0.G,sigma.G=sigma.G,J=J,z=z[i])
    #Marginal observation likelihood for each group
    #Trickery here to make nimble do what we want
    #y.I.unobs are all 0 capture histories for undetected group members
    #y.I captured ind data fed in as an argument. Subsetting for group i inside function
    y.I.unobs[i,1:J,1:K] ~ dGroupVisitDetect(y.I[1:ni,1:J,1:K],this.group=i,groupID=groupID[1:ni],
                                             p.I=p.I,pd.G=pd.G[i,1:J],z=z[i],
                                             c.G.undet=c.G.undet[i],c.G.det=c.G.det[i],
                                             J=J,K=K)
  }
  N.ind <- sum(c.G[1:M]*z[1:M])
  n <- Getncap(groupID=groupID[1:ni],M=M,ni=ni)
})
#data augmentation ordering priors not in model file, but used in custom updates
#1) [z|N] = 1/(M choose N.group): inverse of number of ways to assign N.group groups to M slots, order does not matter
#2) [z2|c.G[i]] = 1/(M2[i] choose c.G[i]): inverse of number of ways to assign c.G[i] individuals to M2[i] slots,
#order does not matter. But we don't need to track individuals so z2 is not in the model and we use approximation for 
#M2 -> infinity. NPDA in disguise.