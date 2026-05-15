#Vectorized function to get group visit probs, returns 0 vector if z=0
GetVisitProb <- nimbleFunction(
  run = function(s = double(1), X=double(2),p0.G=double(0), sigma.G=double(0), J=double(0), z=double(0)){ 
    returnType(double(1))
    if(z==0){
      return(rep(0,J))
    }else{
      d2 <- ((s[1]-X[1:J,1])^2 + (s[2]-X[1:J,2])^2)
      pd.G <- p0.G*exp(-d2/(2*sigma.G^2))
    }
    return(pd.G)
  }
)
#Vectorized marginal (over group site visits) likelihood.
#Must be modified if model file changes such that group visit prob or individual detection prob|group visit varies by occasion
dGroupVisitDetect <- nimbleFunction(
  run = function(x = double(2),y.I = double(3),this.group = double(0),groupID = double(1),
                 p.I = double(0),pd.G = double(1),
                 z = double(0),c.G.undet = double(0),c.G.det = double(0),
                 J = double(0),K = double(0),
                 log = integer(0)){
    returnType(double(0))
    if(z==0){
      if(c.G.det>0){
        logProb <- -Inf
      }else{
        logProb <- 0
      }
      if(log){
        return(logProb)
      }else{
        return(exp(logProb))
      }
    }else{
      if(c.G.undet<0){#keeps c.G >= c.G.det
        if(log){
          return(-Inf)
        }else{
          return(0)
        }
      }else{
        group.idx <- which(groupID==this.group)
        n.group <- length(group.idx)
        logProb.sum <- 0
        logp.I <- log(p.I)
        log1mp.I <- log(1-p.I)
        logProb.nodetect0 <- 0
        logProb.nodetect1 <- 0
        if(c.G.undet > 0){
          logProb.nodetect1 <- c.G.undet * log1mp.I
        }
        for(j in 1:J){
          fill.zeros <- FALSE
          lp.zero <- 0
          logProb.visit0 <- log(1-pd.G[j])
          logProb.visit1 <- log(pd.G[j])
          for(k in 1:K){
            detects <- 0
            if(n.group > 0){
              for(i in 1:n.group){
                detects <- detects + y.I[group.idx[i],j,k]
              }
            }
            if((!fill.zeros)|(detects > 0)){
              if(detects > 0){
                logProb.detect0 <- -Inf
              }else{
                logProb.detect0 <- 0
              }
              logProb.detect1 <- detects*logp.I + (n.group-detects)*log1mp.I
              lp0 <- logProb.visit0 + logProb.detect0 + logProb.nodetect0
              lp1 <- logProb.visit1 + logProb.detect1 + logProb.nodetect1
              maxlp <- max(lp0,lp1)
              lp.curr <- maxlp + log(exp(lp0-maxlp) + exp(lp1-maxlp))
              logProb.sum <- logProb.sum + lp.curr
              if(detects == 0){
                fill.zeros <- TRUE
                lp.zero <- lp.curr
              }
            }else{
              logProb.sum <- logProb.sum + lp.zero
            }
          }
        }
      }
      if(log){
        return(logProb.sum)
      }else{
        return(exp(logProb.sum))
      }
    }
  }
)

#dummy RNG to make nimble happy,not used
rGroupVisitDetect <- nimbleFunction(
  run = function(n=integer(0), y.I = double(3),this.group = double(0),groupID = double(1),
                 p.I = double(0),pd.G = double(1),
                 z = double(0),c.G.undet = double(0),c.G.det = double(0),
                 J = double(0),K = double(0)){
    returnType(double(2))
    return(matrix(0,J,K))
  }
)

#Group size distribution. Can use any count model*, but need to replace RNG in countSampler
#*in theory, no guarantee more than 1 parameter is well identified for a give data set
#**also, custom samplers would need to be modified if singleton "groups" not allowed
dztpois <- nimbleFunction(
  run = function(x=double(0), lambda.G = double(0), log = integer(0)){
    returnType(double(0))  
    if(x==0){
      prob <- 0
    }else{
      prob <- dpois(x, lambda.G)/(1 - exp(-lambda.G))
    }
    if(log){
      return(log(prob))
    }else{
      return(prob)
    }
  }
)

rztpois <- nimbleFunction(
  run = function(n=integer(0), lambda.G = double(0)){
    returnType(double(0))
    if(n>1){
      print("rztpois only handles n=1")
    }else{
      tol <- 1e-10
      if(lambda.G < tol){
        x <- 1 #if lambda practically 0, all obs will be 1
      }else{
        tmp <- runif(n, dpois(0, lambda.G), 1)
        x <- qpois(tmp[1], lambda.G)
      }
      return(x)
    }
  }
)

#NPDA update for number of individuals in a group/N.ind. But don't need to set an augmentation limit.
# [z2|c.G[i]] = 1/(M2[i] choose c.G[i]): inverse of number of ways to assign c.G[i] individuals to M2[i] slots,
#order does not matter. But we don't need to track individuals so z2 is not in the model. In the cSampler,
#the individual selection probabilities cancel with the ordering prior, so M2 does not need to be set.
#So, this is NPDA in disguise.
cSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control){
    i <- control$i
    y.I.unobs.nodes <- control$y.I.unobs.nodes
    c.G.nodes <- control$c.G.nodes
    N.ind.node <- control$N.ind.node
    calcNodes <- control$calcNodes
    count.ups <- control$count.ups
    c.G.det <- control$c.G.det
  },
  run = function(){
    if(model$z[i]==0){ #if z is off, propose from prior, update count nodes only
      c.G.cand <- rztpois(1,model$lambda.G[1])
      model$c.G[i] <<- c.G.cand
      model$calculate(c.G.nodes)
      copy(from = model, to = mvSaved, row = 1, nodes = c.G.nodes, logProb = TRUE)
    }else{ #if z is on, use Metropolis-Hastings
      #we'll propose to add or subtract 1 individual with equal probability.
      #if adding, we can always choose a individual to turn on
      #if subtracting, we need to consider that if we choose a detected individual
      #it cannot be turned off. This could be incorporated into the proposal probs
      #but I'm just rejecting the update if you select a detected individual to subtract.
      #You must account for this or it won't work.
      for(up in 1:count.ups){ #how many updates per iteration?
        #propose to add/subtract 1
        updown <- rbinom(1,1,0.5) #p=0.5 is symmetric
        reject <- FALSE #we reject if 1) proposed c.G <1 (bc zero-truncation) or
        #2) you select a detected individual
        if(updown==0){ #subtract
          c.G.cand <- model$c.G[i] - 1
          N.ind.cand <- model$N.ind[1] - 1
          if(c.G.cand<1){
            reject <- TRUE
          }else{
            tmp <- rcat(1,rep(1/model$c.G[i],model$c.G[i])) #select one of the individuals in this group
            if(tmp<=c.G.det){ #is it one of the detected individuals?
              reject <- TRUE #if so, we reject
            }
          }
        }else{ #add
          c.G.cand <- model$c.G[i] + 1
          N.ind.cand <- model$N.ind[1] + 1
        }
        if(!reject){
          lp.initial.c.G <- model$getLogProb(c.G.nodes)
          lp.initial.y.I.unobs <- model$getLogProb(y.I.unobs.nodes)
          model$c.G[i] <<- c.G.cand
          lp.proposed.c.G <- model$calculate(c.G.nodes) #c.G and c.G.undet
          lp.proposed.y.I.unobs <- model$calculate(y.I.unobs.nodes)
          lp.initial.total <- lp.initial.c.G + lp.initial.y.I.unobs
          lp.proposed.total <- lp.proposed.c.G + lp.proposed.y.I.unobs
          log_MH_ratio <- lp.proposed.total - lp.initial.total
          accept <- decide(log_MH_ratio)
          if(accept){
            model$N.ind[1] <<- N.ind.cand
            copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
          }else{
            copy(from = mvSaved, to = model, row = 1, nodes = calcNodes, logProb = TRUE)
          }
        }
      }
    }
  },
  methods = list( reset = function () {} )
)

#NPDA update for z/N.group
zSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control){
    M <- control$M
    z.ups <- control$z.ups
    y.I.unobs.nodes <- control$y.I.unobs.nodes
    pd.G.nodes <- control$pd.G.nodes
    N.group.node <- control$N.group.node
    calcNodes <- control$calcNodes
    group.detected <- control$group.detected
  },
  run = function(){
    for(up in 1:z.ups){ #how many updates per iteration?
      #propose to add/subtract 1
      updown <- rbinom(1,1,0.5) #p=0.5 is symmetric. If you change this, must account for asymmetric proposal
      reject <- FALSE #we auto reject if you select a group with a detected individual
      if(updown==0){ #subtract
        # find all z's currently on
        z.on <- which(model$z==1)
        n.z.on <- length(z.on)
        pick <- rcat(1,rep(1/n.z.on,n.z.on)) #select one of these groups
        pick <- z.on[pick]
        #prereject turning off groups with detected individuals
        if(group.detected[pick]==1){#is this a group with a detected individual?
          reject <- TRUE
        }
        if(!reject){
          #get initial logprobs for N and y
          lp.initial.N <- model$getLogProb(N.group.node)
          lp.initial.y <- model$getLogProb(y.I.unobs.nodes[pick])
          
          #propose new N/z
          model$N.group[1] <<-  model$N.group[1] - 1
          model$z[pick] <<- 0
          model$N.ind[1] <<- model$N.ind[1] - model$c.G[pick]
          
          #turn pd off
          model$calculate(pd.G.nodes[pick])
          
          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.group.node)
          lp.proposed.y <- model$calculate(y.I.unobs.nodes[pick]) #will always be 0
          
          #MH step
          log_MH_ratio <- (lp.proposed.N + lp.proposed.y) - (lp.initial.N + lp.initial.y)
          accept <- decide(log_MH_ratio)
          if(accept){
            mvSaved["N.group",1][1] <<- model[["N.group"]]
            mvSaved["N.ind",1][1] <<- model[["N.ind"]]
            mvSaved["pd.G",1][pick,] <<- model[["pd.G"]][pick,]
            mvSaved["z",1][pick] <<- model[["z"]][pick]
          }else{
            model[["N.group"]] <<- mvSaved["N.group",1][1]
            model[["N.ind"]] <<- mvSaved["N.ind",1][1]
            model[["pd.G"]][pick,] <<- mvSaved["pd.G",1][pick,]
            model[["z"]][pick] <<- mvSaved["z",1][pick]
            model$calculate(y.I.unobs.nodes[pick])
            model$calculate(N.group.node)
          }
        }
      }else{ #add
        if(model$N.group[1] < M){ #cannot update if z maxed out. Need to raise M
          z.off <- which(model$z==0)
          n.z.off <- length(z.off)
          pick <- rcat(1,rep(1/n.z.off,n.z.off)) #select one of these groups
          pick <- z.off[pick]
          #get initial logprobs for N and y
          lp.initial.N <- model$getLogProb(N.group.node)
          lp.initial.y <- model$getLogProb(y.I.unobs.nodes[pick]) #will always be 0
          
          #propose new N/z
          model$N.group[1] <<-  model$N.group[1] + 1
          model$z[pick] <<- 1
          model$N.ind[1] <<- model$N.ind[1] + model$c.G[pick]
          
          #turn pd on
          model$calculate(pd.G.nodes[pick])
          
          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.group.node)
          lp.proposed.y <- model$calculate(y.I.unobs.nodes[pick])
          
          #MH step
          log_MH_ratio <- (lp.proposed.N + lp.proposed.y) - (lp.initial.N + lp.initial.y)
          accept <- decide(log_MH_ratio)
          if(accept){
            mvSaved["N.group",1][1] <<- model[["N.group"]]
            mvSaved["N.ind",1][1] <<- model[["N.ind"]]
            mvSaved["pd.G",1][pick,] <<- model[["pd.G"]][pick,]
            mvSaved["z",1][pick] <<- model[["z"]][pick]
          }else{
            model[["N.group"]] <<- mvSaved["N.group",1][1]
            model[["N.ind"]] <<- mvSaved["N.ind",1][1]
            model[["pd.G"]][pick,] <<- mvSaved["pd.G",1][pick,]
            model[["z"]][pick] <<- mvSaved["z",1][pick]
            model$calculate(y.I.unobs.nodes[pick])
            model$calculate(N.group.node)
          }
        }
      }
    }
    #copy back to mySaved to update logProbs which was not done above
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list( reset = function (){} )
)