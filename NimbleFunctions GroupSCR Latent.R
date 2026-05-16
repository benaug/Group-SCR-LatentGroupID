#Vectorized function to get group visit probs, returns 0 vector if z=0
GetVisitProb <- nimbleFunction(
  run = function(s = double(1),X=double(2),p0.G=double(0),sigma.G=double(0),J=double(0),z=double(0)){ 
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
  run = function(x=double(0),lambda.G = double(0),log = integer(0)){
    returnType(double(0))  
    if(x==0){
      prob <- 0
    }else{
      prob <- dpois(x,lambda.G)/(1 - exp(-lambda.G))
    }
    if(log){
      return(log(prob))
    }else{
      return(prob)
    }
  }
)

rztpois <- nimbleFunction(
  run = function(n=integer(0),lambda.G = double(0)) {
    returnType(double(0))
    if(n>1){
      print("rztpois only handles n=1")
    }else{
      tol <- 1e-10
      if(lambda.G < tol){
        x <- 1 #if lambda practically 0,all obs will be 1
      }else{
        tmp <- runif(n,dpois(0,lambda.G),1)
        x <- qpois(tmp[1],lambda.G)
      }
      return(x)
    }
  }
)

Getncap <- nimbleFunction(
  run = function(groupID=double(1),M=double(0),ni=double(0)){
    returnType(double(0))
    occupied <- rep(0,M)
    for(i in 1:ni){
      occupied[groupID[i]] <- 1
    }
    n.cap <- sum(occupied)
    return(n.cap)
  }
)

#NPDA update for number of individuals in a group/N.ind. But don't need to set an augmentation limit.
# [z2|c.G[i]] = 1/(M2[i] choose c.G[i]): inverse of number of ways to assign c.G[i] individuals to M2[i] slots,
#order does not matter. But we don't need to track individuals so z2 is not in the model. In the cSampler,
#the individual selection probabilities cancel with the ordering prior, so M2 does not need to be set.
#So, this is NPDA in disguise. In the cluster split/merge, we use approximation for M2 -> infinity, so
#again, we don't have to set an M2.
cSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control){
    i <- control$i
    y.I.unobs.nodes <- control$y.I.unobs.nodes
    c.G.nodes <- control$c.G.nodes
    N.ind.node <- control$N.ind.node
    calcNodes <- control$calcNodes
    count.ups <- control$count.ups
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
            if(tmp<=model$c.G.det[i]){ #is it one of the detected individuals?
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
  },
  run = function(){
    for(up in 1:z.ups){ #how many updates per iteration?
      #propose to add/subtract 1
      updown <- rbinom(1,1,0.5) #p=0.5 is symmetric. If you change this, must account for asymmetric proposal
      reject <- FALSE #we auto reject if you select a detected call
      if(updown==0){ #subtract
        # find all z's currently on
        z.on <- which(model$z==1)
        n.z.on <- length(z.on)
        pick <- rcat(1,rep(1/n.z.on,n.z.on)) #select one of these individuals
        pick <- z.on[pick]
        #prereject turning off detected individuals
        if(model$c.G.det[pick]>0){#is this an individual with captured?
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
          pick <- rcat(1,rep(1/n.z.off,n.z.off)) #select one of these individuals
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

IDSamplerMove1All <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    ni <- control$ni
    M <- control$M
    y.I.nodes <- control$y.I.nodes
    c.G.nodes <- control$c.G.nodes
    calcNodes <- control$calcNodes
    n.move.d <- control$n.move.d
    n.swap.dd <- control$n.swap.dd
    n.swap.du <- control$n.swap.du
    prop.multiplier <- control$prop.multiplier
  },
  run = function(){
    #compute spatial proposal probs once before updates
    sigma.prop <- prop.multiplier*model$sigma.G[1]
    base.probs <- matrix(0,M,M)
    for(i in 1:(M-1)){
      if(model$z[i]==1){
        for(i2 in (i+1):M){
          if(model$z[i2]==1){
            d2 <- (model$s[i,1]-model$s[i2,1])^2 + (model$s[i,2]-model$s[i2,2])^2
            p <- exp(-d2/(2*sigma.prop^2))
            base.probs[i,i2] <- p
            base.probs[i2,i] <- p
          }
        }
      }
    }
    for(i in 1:M){
      if(model$z[i]==1){
        base.probs[i,i] <- 1
      }
    }
    #Do move 1 detected individual updates
    #c.G.undetect doesn't change here
    if(n.move.d>0){
      for(ii in 1:n.move.d){
        l <- rcat(1,rep(1/ni,ni))
        ID.curr <- model$groupID
        ID.cand <- ID.curr
        if(model$c.G[ID.curr[l]]>1){
          prop.probs <- base.probs[ID.curr[l],]
          prop.probs[model$z==0] <- 0
          sum.prop.probs <- sum(prop.probs)
          if(sum.prop.probs>0){
            prop.probs <- prop.probs/sum.prop.probs
            ID.cand[l] <- rcat(1,prob=prop.probs)
            if(ID.cand[l]!=ID.curr[l]){
              log.prop.for <- log(prop.probs[ID.cand[l]])
              swapped <- c(ID.curr[l],ID.cand[l])
              lp.initial.y.I <- model$getLogProb(y.I.nodes[swapped])
              lp.initial.count <- model$getLogProb(c.G.nodes[swapped])
              lp.initial.order <- lgamma(model$c.G[swapped[1]] + 1) + lgamma(model$c.G[swapped[2]] + 1)
              model$groupID[l] <<- ID.cand[l]
              model$c.G[ID.curr[l]] <<- model$c.G[ID.curr[l]] - 1
              model$c.G[ID.cand[l]] <<- model$c.G[ID.cand[l]] + 1
              model$c.G.det[ID.curr[l]] <<- model$c.G.det[ID.curr[l]] - 1
              model$c.G.det[ID.cand[l]] <<- model$c.G.det[ID.cand[l]] + 1
              lp.proposed.count <- model$calculate(c.G.nodes[swapped])
              lp.proposed.y.I <- model$calculate(y.I.nodes[swapped])
              lp.proposed.order <- lgamma(model$c.G[swapped[1]] + 1) + lgamma(model$c.G[swapped[2]] + 1)
              back.probs <- base.probs[ID.cand[l],]
              back.probs[model$z==0] <- 0
              back.probs <- back.probs/sum(back.probs)
              log.prop.back <- log(back.probs[ID.curr[l]])
              lp.initial.total <- lp.initial.y.I + lp.initial.count + lp.initial.order
              lp.proposed.total <- lp.proposed.y.I + lp.proposed.count + lp.proposed.order
              log_MH_ratio <- (lp.proposed.total + log.prop.back) - (lp.initial.total + log.prop.for)
              accept <- decide(log_MH_ratio)
              if(accept){
                mvSaved["groupID",1][l] <<- model[["groupID"]][l]
                mvSaved["c.G",1][swapped[1]] <<- model[["c.G"]][swapped[1]]
                mvSaved["c.G",1][swapped[2]] <<- model[["c.G"]][swapped[2]]
                mvSaved["c.G.det",1][swapped[1]] <<- model[["c.G.det"]][swapped[1]]
                mvSaved["c.G.det",1][swapped[2]] <<- model[["c.G.det"]][swapped[2]]
              }else{
                model[["groupID"]][l] <<- mvSaved["groupID",1][l]
                model[["c.G"]][swapped[1]] <<- mvSaved["c.G",1][swapped[1]]
                model[["c.G"]][swapped[2]] <<- mvSaved["c.G",1][swapped[2]]
                model[["c.G.det"]][swapped[1]] <<- mvSaved["c.G.det",1][swapped[1]]
                model[["c.G.det"]][swapped[2]] <<- mvSaved["c.G.det",1][swapped[2]]
                model$calculate(c.G.nodes[swapped[1]])
                model$calculate(c.G.nodes[swapped[2]])
                model$calculate(y.I.nodes[swapped[1]])
                model$calculate(y.I.nodes[swapped[2]])
              }
            }
          }
        }
      }
    }
    #Do swap 1 detected for 1 detected updates
    #c.G.undet does not change here
    if(n.swap.dd>0){
      for(ii in 1:n.swap.dd){
        l <- rcat(1,rep(1/ni,ni))
        ID.curr <- model$groupID
        ID.cand <- ID.curr
        prop.probs <- base.probs[ID.curr[l],]
        prop.probs[model$z==0] <- 0
        prop.probs[model$c.G.det==0] <- 0
        prop.probs[ID.curr[l]] <- 0
        sum.prop.probs <- sum(prop.probs)
        if(sum.prop.probs>0){
          prop.probs <- prop.probs/sum.prop.probs
          ID.cand[l] <- rcat(1,prob=prop.probs)
          eligible <- which(ID.curr==ID.cand[l])
          n.eligible <- length(eligible)
          pick <- rcat(1,rep(1/n.eligible,n.eligible))
          l2 <- eligible[pick]
          log.prop.for <- log(prop.probs[ID.cand[l]]) - log(n.eligible)
          swapped <- c(ID.curr[l],ID.cand[l])
          lp.initial.y.I <- model$getLogProb(y.I.nodes[swapped])
          model$groupID[l] <<- ID.cand[l]
          model$groupID[l2] <<- ID.curr[l]
          lp.proposed.y.I <- model$calculate(y.I.nodes[swapped])
          back.probs <- base.probs[ID.cand[l],]
          back.probs[model$z==0] <- 0
          back.probs[model$c.G.det==0] <- 0
          back.probs[ID.cand[l]] <- 0
          back.probs <- back.probs/sum(back.probs)
          n.eligible.back <- model$c.G.det[ID.curr[l]]
          log.prop.back <- log(back.probs[ID.curr[l]]) - log(n.eligible.back)
          log_MH_ratio <- (lp.proposed.y.I + log.prop.back) - (lp.initial.y.I + log.prop.for)
          accept <- decide(log_MH_ratio)
          if(accept){
            mvSaved["groupID",1][l] <<- model[["groupID"]][l]
            mvSaved["groupID",1][l2] <<- model[["groupID"]][l2]
          }else{
            model[["groupID"]][l] <<- mvSaved["groupID",1][l]
            model[["groupID"]][l2] <<- mvSaved["groupID",1][l2]
            model$calculate(y.I.nodes[swapped[1]])
            model$calculate(y.I.nodes[swapped[2]])
          }
        }
      }
    }
    #Do swap one detected for one undetected updates
    #c.G.undet changes here
    if(n.swap.du>0){
      for(ii in 1:n.swap.du){
        l <- rcat(1,rep(1/ni,ni))
        ID.curr <- model$groupID
        ID.cand <- ID.curr
        prop.probs <- base.probs[ID.curr[l],]
        prop.probs[model$z==0] <- 0
        prop.probs[ID.curr[l]] <- 0
        prop.probs[model$c.G.undet==0] <- 0
        sum.prop.probs <- sum(prop.probs)
        if(sum.prop.probs>0){
          prop.probs <- prop.probs/sum.prop.probs
          ID.cand[l] <- rcat(1,prob=prop.probs)
          log.prop.for <- log(prop.probs[ID.cand[l]])
          swapped <- c(ID.curr[l],ID.cand[l])
          lp.initial.y.I <- model$getLogProb(y.I.nodes[swapped])
          model$groupID[l] <<- ID.cand[l]
          model$c.G.det[ID.curr[l]] <<- model$c.G.det[ID.curr[l]] - 1
          model$c.G.det[ID.cand[l]] <<- model$c.G.det[ID.cand[l]] + 1
          model$c.G.undet[ID.curr[l]] <<- model$c.G.undet[ID.curr[l]] + 1
          model$c.G.undet[ID.cand[l]] <<- model$c.G.undet[ID.cand[l]] - 1
          lp.proposed.y.I <- model$calculate(y.I.nodes[swapped])
          back.probs <- base.probs[ID.cand[l],]
          back.probs[model$z==0] <- 0
          back.probs[model$c.G.undet==0] <- 0
          back.probs[ID.cand[l]] <- 0
          back.probs <- back.probs/sum(back.probs)
          log.prop.back <- log(back.probs[ID.curr[l]])
          log_MH_ratio <- (lp.proposed.y.I + log.prop.back) - (lp.initial.y.I + log.prop.for)
          accept <- decide(log_MH_ratio)
          if(accept){
            mvSaved["groupID",1][l] <<- model[["groupID"]][l]
            mvSaved["c.G.undet",1][swapped[1]] <<- model[["c.G.undet"]][swapped[1]]
            mvSaved["c.G.undet",1][swapped[2]] <<- model[["c.G.undet"]][swapped[2]]
            mvSaved["c.G.det",1][swapped[1]] <<- model[["c.G.det"]][swapped[1]]
            mvSaved["c.G.det",1][swapped[2]] <<- model[["c.G.det"]][swapped[2]]
          }else{
            model[["groupID"]][l] <<- mvSaved["groupID",1][l]
            model[["c.G.undet"]][swapped[1]] <<- mvSaved["c.G.undet",1][swapped[1]]
            model[["c.G.undet"]][swapped[2]] <<- mvSaved["c.G.undet",1][swapped[2]]
            model[["c.G.det"]][swapped[1]] <<- mvSaved["c.G.det",1][swapped[1]]
            model[["c.G.det"]][swapped[2]] <<- mvSaved["c.G.det",1][swapped[2]]
            model$calculate(y.I.nodes[swapped[1]])
            model$calculate(y.I.nodes[swapped[2]])
          }
        }
      }
    }
    model$n[1] <<- Getncap(groupID=model$groupID[1:ni],M=M,ni=ni)
    copy(from = model,to = mvSaved,row = 1,nodes = calcNodes,logProb = TRUE)
  },
  methods = list(reset = function(){})
)

#Jain-Neal-like anchor-based split-merge approach adapted for group SCR
#Using spatial capture information of detected individuals instead of likelihoods to inform
#which individuals to split together so that it is reasonably fast
#Uses spatial weighting to select:
#1) assignment of non-anchor detected individuals to g vs h in the split move,
#using distance to anchors a and b
#2) the inactive daughter group label h in the split move, using distance from
#daughter anchor b to inactive group center s[h,] - need to split with a nearby latent group
#3) the active merge partner h in the merge move, using distance between group 
#centers s[g,] and s[h,] - need to merge two nearby groups
IDSamplerSplitMerge <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    ni <- control$ni
    M <- control$M
    split.ups <- control$split.ups
    p.split <- control$p.split
    y.I.nodes <- control$y.I.nodes
    pd.G.nodes <- control$pd.G.nodes
    c.G.nodes <- control$c.G.nodes
    c.G.undet.nodes <- control$c.G.undet.nodes
    N.group.node <- control$N.group.node
    prop.multiplier <- control$prop.multiplier
    calcNodes <- control$calcNodes
    x.ind <- control$x.ind
    y.ind <- control$y.ind
  },
  run = function(){
    sigma.prop <- prop.multiplier*model$sigma.G[1]
    for(up in 1:split.ups){
      move.type <- rbinom(1,1,p.split) #1 is split, 0 is merge
      if(move.type==1){ #Split move
        a.raw <- rcat(1,rep(1/ni,ni))
        g <- model$groupID[a.raw]
        G0 <- which(model$groupID[1:ni]==g)
        n.G0 <- length(G0)
        if(n.G0>1){
          a <- min(G0)
          b.cands <- G0[G0!=a]
          b <- b.cands[rcat(1,rep(1/length(b.cands),length(b.cands)))]
          groupID.old <- model$groupID[1:ni]
          c.G.g.old <- model$c.G[g]
          c.G.det.g.old <- model$c.G.det[g]
          z.g.old <- model$z[g]
          N.group.old <- model$N.group[1]
          propID <- groupID.old
          propID[a] <- g
          propID[b] <- -1
          log.q.part <- 0
          scan.inds <- G0
          n.scan.inds <- length(scan.inds)
          for(ii in 1:n.scan.inds){
            ind <- scan.inds[ii]
            if(ind!=a & ind!=b){
              d2.g <- (x.ind[ind]-x.ind[a])^2 + (y.ind[ind]-y.ind[a])^2
              d2.h <- (x.ind[ind]-x.ind[b])^2 + (y.ind[ind]-y.ind[b])^2
              w.g <- exp(-d2.g/(2*sigma.prop^2)) + 1e-12
              w.h <- exp(-d2.h/(2*sigma.prop^2)) + 1e-12
              p.h <- w.h/(w.g+w.h)
              to.h <- rbinom(1,1,p.h)
              if(to.h==1){
                propID[ind] <- -1
                log.q.part <- log.q.part + log(p.h)
              }else{
                propID[ind] <- g
                log.q.part <- log.q.part + log(1-p.h)
              }
            }
          }
          G <- which(propID[1:ni]==g)
          H <- which(propID[1:ni]==-1)
          c.G.det.g.new <- length(G)
          c.G.det.h.new <- length(H)
          c.G.undet.total <- c.G.g.old - c.G.det.g.old
          if(b==min(H)){
            eligible.h <- which(model$z==0 & model$c.G>=c.G.det.h.new & model$c.G<=(c.G.det.h.new+c.G.undet.total))
            n.eligible.h <- length(eligible.h)
            if(n.eligible.h>0){
              prop.h <- rep(0,n.eligible.h)
              for(jj in 1:n.eligible.h){
                hh <- eligible.h[jj]
                d2 <- (x.ind[b]-model$s[hh,1])^2 + (y.ind[b]-model$s[hh,2])^2
                prop.h[jj] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
              }
              prop.h <- prop.h/sum(prop.h)
              pick.h <- rcat(1,prob=prop.h)
              h <- eligible.h[pick.h]
              log.q.h.for <- log(prop.h[pick.h])
              swapped <- c(g,h)
              c.G.h.old <- model$c.G[h]
              c.G.det.h.old <- model$c.G.det[h]
              z.h.old <- model$z[h]
              lp.initial.y <- model$getLogProb(y.I.nodes[swapped])
              lp.initial.count <- model$getLogProb(c.G.nodes[swapped])
              lp.initial.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
              lp.initial.N.group <- model$getLogProb(N.group.node)
              lp.initial.order <- lgamma(c.G.g.old + 1)
              lp.initial <- lp.initial.y + lp.initial.count + lp.initial.z + lp.initial.N.group + lp.initial.order
              propID[H] <- h
              model$groupID[1:ni] <<- propID[1:ni]
              model$z[h] <<- 1
              model$N.group[1] <<- model$N.group[1] + 1
              model$c.G.det[g] <<- c.G.det.g.new
              model$c.G.det[h] <<- c.G.det.h.new
              model$c.G[g] <<- c.G.g.old - c.G.h.old
              model$calculate(pd.G.nodes[h])
              model$calculate(c.G.undet.nodes[swapped])
              lp.proposed.y <- model$calculate(y.I.nodes[swapped])
              lp.proposed.count <- model$calculate(c.G.nodes[swapped])
              lp.proposed.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
              lp.proposed.N.group <- model$calculate(N.group.node)
              lp.proposed.order <- lgamma(model$c.G[g] + 1) + lgamma(model$c.G[h] + 1)
              lp.proposed <- lp.proposed.y + lp.proposed.count + lp.proposed.z + lp.proposed.N.group + lp.proposed.order
              n.keep.back <- 0
              active.detected <- which(model$z==1 & model$c.G.det>0)
              h.cands.back <- active.detected[active.detected!=g]
              n.h.cands.back <- length(h.cands.back)
              prop.merge.back <- rep(0,n.h.cands.back)
              pick.h.back <- 0
              if(n.h.cands.back>0){
                for(jj in 1:n.h.cands.back){
                  hh <- h.cands.back[jj]
                  H.tmp <- which(model$groupID[1:ni]==hh)
                  if(min(G)<min(H.tmp)){
                    n.keep.back <- n.keep.back + 1
                    d2 <- (model$s[g,1]-model$s[hh,1])^2 + (model$s[g,2]-model$s[hh,2])^2
                    prop.merge.back[n.keep.back] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
                    if(hh==h) pick.h.back <- n.keep.back
                  }
                }
              }
              if(n.keep.back > 0 & pick.h.back > 0){
                prop.merge.back[1:n.keep.back] <- prop.merge.back[1:n.keep.back]/sum(prop.merge.back[1:n.keep.back])
                log.q.h.back <- log(prop.merge.back[pick.h.back])
                log.q.for <- log(p.split) + log(n.G0) - log(ni) - log(n.G0-1) +
                  log.q.h.for + log.q.part
                log.q.back <- log(1-p.split) + log(c.G.det.g.new) - log(ni) + log.q.h.back
                log.MH <- (lp.proposed + log.q.back) - (lp.initial + log.q.for)
                accept <- decide(log.MH)
              }else{
                accept <- FALSE
              }
              if(accept){
                mvSaved["groupID",1][1:ni] <<- model[["groupID"]][1:ni]
                mvSaved["c.G",1][g] <<- model[["c.G"]][g]
                mvSaved["c.G",1][h] <<- model[["c.G"]][h]
                mvSaved["c.G.det",1][g] <<- model[["c.G.det"]][g]
                mvSaved["c.G.det",1][h] <<- model[["c.G.det"]][h]
                mvSaved["c.G.undet",1][g] <<- model[["c.G.undet"]][g]
                mvSaved["c.G.undet",1][h] <<- model[["c.G.undet"]][h]
                mvSaved["z",1][g] <<- model[["z"]][g]
                mvSaved["z",1][h] <<- model[["z"]][h]
                mvSaved["pd.G",1][h,] <<- model[["pd.G"]][h,]
                mvSaved["N.group",1][1] <<- model[["N.group"]]
              }else{
                model[["groupID"]][1:ni] <<- groupID.old
                model[["c.G"]][g] <<- c.G.g.old
                model[["c.G"]][h] <<- c.G.h.old
                model[["c.G.det"]][g] <<- c.G.det.g.old
                model[["c.G.det"]][h] <<- c.G.det.h.old
                model[["z"]][g] <<- z.g.old
                model[["z"]][h] <<- z.h.old
                model[["N.group"]] <<- N.group.old
                model[["pd.G"]][h,] <<- mvSaved["pd.G",1][h,]
                model$calculate(c.G.undet.nodes[swapped])
                model$calculate(y.I.nodes[swapped])
                model$calculate(c.G.nodes[swapped])
                model$calculate(N.group.node)
              }
            }
          }
        }
      }
      if(move.type==0){ #Merge move
        a.raw <- rcat(1,rep(1/ni,ni))
        g <- model$groupID[a.raw]
        G <- which(model$groupID[1:ni]==g)
        active.detected <- which(model$z==1 & model$c.G.det>0)
        h.cands <- active.detected[active.detected!=g]
        n.h.cands <- length(h.cands)
        n.keep <- 0
        h.keep <- h.cands
        if(n.h.cands>0){
          for(jj in 1:n.h.cands){
            hh <- h.cands[jj]
            H.tmp <- which(model$groupID[1:ni]==hh)
            if(min(G)<min(H.tmp)){
              n.keep <- n.keep + 1
              h.keep[n.keep] <- hh
            }
          }
        }
        if(n.keep>0){
          prop.merge <- rep(0,n.keep)
          for(jj in 1:n.keep){
            hh <- h.keep[jj]
            d2 <- (model$s[g,1]-model$s[hh,1])^2 + (model$s[g,2]-model$s[hh,2])^2
            prop.merge[jj] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
          }
          prop.merge <- prop.merge/sum(prop.merge)
          pick.h <- rcat(1,prob=prop.merge)
          h <- h.keep[pick.h]
          log.q.h.for <- log(prop.merge[pick.h])
          H <- which(model$groupID[1:ni]==h)
          a <- min(G)
          b <- min(H)
          swapped <- c(g,h)
          groupID.old <- model$groupID[1:ni]
          c.G.g.old <- model$c.G[g]
          c.G.h.old <- model$c.G[h]
          c.G.det.g.old <- model$c.G.det[g]
          c.G.det.h.old <- model$c.G.det[h]
          z.g.old <- model$z[g]
          z.h.old <- model$z[h]
          N.group.old <- model$N.group[1]
          c.G.undet.total.old <- c.G.g.old + c.G.h.old - c.G.det.g.old - c.G.det.h.old
          lp.initial.y <- model$getLogProb(y.I.nodes[swapped])
          lp.initial.count <- model$getLogProb(c.G.nodes[swapped])
          lp.initial.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
          lp.initial.N.group <- model$getLogProb(N.group.node)
          lp.initial.order <- lgamma(c.G.g.old + 1) + lgamma(c.G.h.old + 1)
          lp.initial <- lp.initial.y + lp.initial.count + lp.initial.z + lp.initial.N.group + lp.initial.order
          inds.h <- which(model$groupID[1:ni]==h)
          if(length(inds.h)>0){
            model$groupID[inds.h] <<- g
          }
          model$c.G[g] <<- c.G.g.old + c.G.h.old
          model$c.G.det[g] <<- c.G.det.g.old + c.G.det.h.old
          model$c.G.det[h] <<- 0
          model$z[h] <<- 0
          model$N.group[1] <<- model$N.group[1] - 1
          model$calculate(pd.G.nodes[h])
          model$calculate(c.G.undet.nodes[swapped])
          lp.proposed.y <- model$calculate(y.I.nodes[swapped])
          lp.proposed.count <- model$calculate(c.G.nodes[swapped])
          lp.proposed.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
          lp.proposed.N.group <- model$calculate(N.group.node)
          lp.proposed.order <- lgamma(model$c.G[g] + 1)
          lp.proposed <- lp.proposed.y + lp.proposed.count + lp.proposed.z + lp.proposed.N.group + lp.proposed.order
          log.q.part.back <- 0
          all.inds <- which(groupID.old==g | groupID.old==h)
          n.all.inds <- length(all.inds)
          for(ii in 1:n.all.inds){
            ind <- all.inds[ii]
            if(ind!=a & ind!=b){
              d2.g <- (x.ind[ind]-x.ind[a])^2 + (y.ind[ind]-y.ind[a])^2
              d2.h <- (x.ind[ind]-x.ind[b])^2 + (y.ind[ind]-y.ind[b])^2
              w.g <- exp(-d2.g/(2*sigma.prop^2)) + 1e-12
              w.h <- exp(-d2.h/(2*sigma.prop^2)) + 1e-12
              p.h <- w.h/(w.g+w.h)
              if(groupID.old[ind]==h){
                log.q.part.back <- log.q.part.back + log(p.h)
              }else{
                log.q.part.back <- log.q.part.back + log(1-p.h)
              }
            }
          }
          inactive.back <- which(model$z==0 & model$c.G>=c.G.det.h.old & model$c.G<=(c.G.det.h.old+c.G.undet.total.old))
          n.inactive.back <- length(inactive.back)
          n.det.merged <- c.G.det.g.old + c.G.det.h.old
          if(n.inactive.back>0){
            prop.h.back <- rep(0,n.inactive.back)
            pick.h.back <- 0
            for(jj in 1:n.inactive.back){
              hh <- inactive.back[jj]
              d2 <- (x.ind[b]-model$s[hh,1])^2 + (y.ind[b]-model$s[hh,2])^2
              prop.h.back[jj] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
              if(hh==h){
                pick.h.back <- jj
              }
            }
            if(pick.h.back > 0){
              prop.h.back <- prop.h.back/sum(prop.h.back)
              log.q.h.back <- log(prop.h.back[pick.h.back])
              log.q.for <- log(1-p.split)+ log(length(G)) - log(ni) + log.q.h.for
              log.q.back <- log(p.split) + log(n.det.merged) - log(ni) - log(n.det.merged-1) + log.q.h.back + log.q.part.back
              log.MH <- (lp.proposed + log.q.back) - (lp.initial + log.q.for)
              accept <- decide(log.MH)
            }else{
              accept <- FALSE
            }
          }else{
            accept <- FALSE
          }
          if(accept){
            mvSaved["groupID",1][1:ni] <<- model[["groupID"]][1:ni]
            mvSaved["c.G",1][g] <<- model[["c.G"]][g]
            mvSaved["c.G",1][h] <<- model[["c.G"]][h]
            mvSaved["c.G.det",1][g] <<- model[["c.G.det"]][g]
            mvSaved["c.G.det",1][h] <<- model[["c.G.det"]][h]
            mvSaved["c.G.undet",1][g] <<- model[["c.G.undet"]][g]
            mvSaved["c.G.undet",1][h] <<- model[["c.G.undet"]][h]
            mvSaved["z",1][g] <<- model[["z"]][g]
            mvSaved["z",1][h] <<- model[["z"]][h]
            mvSaved["pd.G",1][h,] <<- model[["pd.G"]][h,]
            mvSaved["N.group",1][1] <<- model[["N.group"]]
          }else{
            model[["groupID"]][1:ni] <<- groupID.old
            model[["c.G"]][g] <<- c.G.g.old
            model[["c.G"]][h] <<- c.G.h.old
            model[["c.G.det"]][g] <<- c.G.det.g.old
            model[["c.G.det"]][h] <<- c.G.det.h.old
            model[["z"]][g] <<- z.g.old
            model[["z"]][h] <<- z.h.old
            model[["N.group"]] <<- N.group.old
            model[["pd.G"]][h,] <<- mvSaved["pd.G",1][h,]
            model$calculate(c.G.undet.nodes[swapped])
            model$calculate(y.I.nodes[swapped])
            model$calculate(c.G.nodes[swapped])
            model$calculate(N.group.node)
          }
        }
      }
    }
    model$n[1] <<- Getncap(groupID=model$groupID[1:ni],M=M,ni=ni)
    copy(from = model,to = mvSaved,row = 1,nodes = calcNodes,logProb = TRUE)
  },
  methods = list(reset = function(){})
)

IDSamplerPeelMerge <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    ni <- control$ni
    M <- control$M
    peel.ups <- control$peel.ups
    p.split <- control$p.split
    y.I.nodes <- control$y.I.nodes
    pd.G.nodes <- control$pd.G.nodes
    c.G.nodes <- control$c.G.nodes
    c.G.undet.nodes <- control$c.G.undet.nodes
    N.group.node <- control$N.group.node
    prop.multiplier <- control$prop.multiplier
    rho.peel <- control$rho.peel
    calcNodes <- control$calcNodes
    x.ind <- control$x.ind
    y.ind <- control$y.ind
  },
  run = function(){
    sigma.prop <- prop.multiplier*model$sigma.G[1]
    for(up in 1:peel.ups){
      move.type <- rbinom(1,1,p.split)
      if(move.type==1){ #Peel move
        a.raw <- rcat(1,rep(1/ni,ni))
        g <- model$groupID[a.raw]
        G0 <- which(model$groupID[1:ni]==g)
        n.G0 <- length(G0)
        if(n.G0>1){
          a <- min(G0)
          b.cands <- G0[G0!=a]
          b <- b.cands[rcat(1,rep(1/length(b.cands),length(b.cands)))]
          groupID.old <- model$groupID[1:ni]
          c.G.g.old <- model$c.G[g]
          c.G.det.g.old <- model$c.G.det[g]
          z.g.old <- model$z[g]
          N.group.old <- model$N.group[1]
          propID <- groupID.old
          propID[a] <- g
          propID[b] <- -1
          log.q.part <- 0
          scan.inds <- G0
          n.scan.inds <- length(scan.inds)
          for(ii in 1:n.scan.inds){
            ind <- scan.inds[ii]
            if(ind!=a & ind!=b){
              d2.h <- (x.ind[ind]-x.ind[b])^2 + (y.ind[ind]-y.ind[b])^2
              w.h <- exp(-d2.h/(2*sigma.prop^2)) + 1e-12
              p.h <- rho.peel*w.h/(1+rho.peel*w.h)
              to.h <- rbinom(1,1,p.h)
              if(to.h==1){
                propID[ind] <- -1
                log.q.part <- log.q.part + log(p.h)
              }else{
                propID[ind] <- g
                log.q.part <- log.q.part + log(1-p.h)
              }
            }
          }
          G <- which(propID[1:ni]==g)
          H <- which(propID[1:ni]==-1)
          c.G.det.g.new <- length(G)
          c.G.det.h.new <- length(H)
          c.G.undet.total <- c.G.g.old - c.G.det.g.old
          if(b==min(H)){
            eligible.h <- which(model$z==0 & model$c.G>=c.G.det.h.new & model$c.G<=(c.G.det.h.new+c.G.undet.total))
            n.eligible.h <- length(eligible.h)
            if(n.eligible.h>0){
              prop.h <- rep(0,n.eligible.h)
              for(jj in 1:n.eligible.h){
                hh <- eligible.h[jj]
                d2 <- (x.ind[b]-model$s[hh,1])^2 + (y.ind[b]-model$s[hh,2])^2
                prop.h[jj] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
              }
              prop.h <- prop.h/sum(prop.h)
              pick.h <- rcat(1,prob=prop.h)
              h <- eligible.h[pick.h]
              log.q.h.for <- log(prop.h[pick.h])
              swapped <- c(g,h)
              c.G.h.old <- model$c.G[h]
              c.G.det.h.old <- model$c.G.det[h]
              z.h.old <- model$z[h]
              lp.initial.y <- model$getLogProb(y.I.nodes[swapped])
              lp.initial.count <- model$getLogProb(c.G.nodes[swapped])
              lp.initial.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
              lp.initial.N.group <- model$getLogProb(N.group.node)
              lp.initial.order <- lgamma(c.G.g.old + 1)
              lp.initial <- lp.initial.y + lp.initial.count + lp.initial.z + lp.initial.N.group + lp.initial.order
              propID[H] <- h
              model$groupID[1:ni] <<- propID[1:ni]
              model$z[h] <<- 1
              model$N.group[1] <<- model$N.group[1] + 1
              model$c.G.det[g] <<- c.G.det.g.new
              model$c.G.det[h] <<- c.G.det.h.new
              model$c.G[g] <<- c.G.g.old - c.G.h.old
              model$calculate(pd.G.nodes[h])
              model$calculate(c.G.undet.nodes[swapped])
              lp.proposed.y <- model$calculate(y.I.nodes[swapped])
              lp.proposed.count <- model$calculate(c.G.nodes[swapped])
              lp.proposed.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
              lp.proposed.N.group <- model$calculate(N.group.node)
              lp.proposed.order <- lgamma(model$c.G[g] + 1) + lgamma(model$c.G[h] + 1)
              lp.proposed <- lp.proposed.y + lp.proposed.count + lp.proposed.z + lp.proposed.N.group + lp.proposed.order
              n.keep.back <- 0
              active.detected <- which(model$z==1 & model$c.G.det>0)
              h.cands.back <- active.detected[active.detected!=g]
              n.h.cands.back <- length(h.cands.back)
              prop.merge.back <- rep(0,n.h.cands.back)
              pick.h.back <- 0
              if(n.h.cands.back>0){
                for(jj in 1:n.h.cands.back){
                  hh <- h.cands.back[jj]
                  H.tmp <- which(model$groupID[1:ni]==hh)
                  if(min(G)<min(H.tmp)){
                    n.keep.back <- n.keep.back + 1
                    d2 <- (model$s[g,1]-model$s[hh,1])^2 + (model$s[g,2]-model$s[hh,2])^2
                    prop.merge.back[n.keep.back] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
                    if(hh==h) pick.h.back <- n.keep.back
                  }
                }
              }
              if(n.keep.back>0 & pick.h.back>0){
                prop.merge.back[1:n.keep.back] <- prop.merge.back[1:n.keep.back]/sum(prop.merge.back[1:n.keep.back])
                log.q.h.back <- log(prop.merge.back[pick.h.back])
                log.q.for <- log(p.split) + log(n.G0) - log(ni) - log(n.G0-1) + log.q.h.for + log.q.part
                log.q.back <- log(1-p.split) + log(c.G.det.g.new) - log(ni) + log.q.h.back
                log.MH <- (lp.proposed + log.q.back) - (lp.initial + log.q.for)
                accept <- decide(log.MH)
              }else{
                accept <- FALSE
              }
              if(accept){
                mvSaved["groupID",1][1:ni] <<- model[["groupID"]][1:ni]
                mvSaved["c.G",1][g] <<- model[["c.G"]][g]
                mvSaved["c.G",1][h] <<- model[["c.G"]][h]
                mvSaved["c.G.det",1][g] <<- model[["c.G.det"]][g]
                mvSaved["c.G.det",1][h] <<- model[["c.G.det"]][h]
                mvSaved["c.G.undet",1][g] <<- model[["c.G.undet"]][g]
                mvSaved["c.G.undet",1][h] <<- model[["c.G.undet"]][h]
                mvSaved["z",1][g] <<- model[["z"]][g]
                mvSaved["z",1][h] <<- model[["z"]][h]
                mvSaved["pd.G",1][h,] <<- model[["pd.G"]][h,]
                mvSaved["N.group",1][1] <<- model[["N.group"]]
              }else{
                model[["groupID"]][1:ni] <<- groupID.old
                model[["c.G"]][g] <<- c.G.g.old
                model[["c.G"]][h] <<- c.G.h.old
                model[["c.G.det"]][g] <<- c.G.det.g.old
                model[["c.G.det"]][h] <<- c.G.det.h.old
                model[["z"]][g] <<- z.g.old
                model[["z"]][h] <<- z.h.old
                model[["N.group"]] <<- N.group.old
                model[["pd.G"]][h,] <<- mvSaved["pd.G",1][h,]
                model$calculate(c.G.undet.nodes[swapped])
                model$calculate(y.I.nodes[swapped])
                model$calculate(c.G.nodes[swapped])
                model$calculate(N.group.node)
              }
            }
          }
        }
      }
      if(move.type==0){ #Merge move
        a.raw <- rcat(1,rep(1/ni,ni))
        g <- model$groupID[a.raw]
        G <- which(model$groupID[1:ni]==g)
        active.detected <- which(model$z==1 & model$c.G.det>0)
        h.cands <- active.detected[active.detected!=g]
        n.h.cands <- length(h.cands)
        n.keep <- 0
        h.keep <- h.cands
        if(n.h.cands>0){
          for(jj in 1:n.h.cands){
            hh <- h.cands[jj]
            H.tmp <- which(model$groupID[1:ni]==hh)
            if(min(G)<min(H.tmp)){
              n.keep <- n.keep + 1
              h.keep[n.keep] <- hh
            }
          }
        }
        if(n.keep>0){
          prop.merge <- rep(0,n.keep)
          for(jj in 1:n.keep){
            hh <- h.keep[jj]
            d2 <- (model$s[g,1]-model$s[hh,1])^2 + (model$s[g,2]-model$s[hh,2])^2
            prop.merge[jj] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
          }
          prop.merge <- prop.merge/sum(prop.merge)
          pick.h <- rcat(1,prob=prop.merge)
          h <- h.keep[pick.h]
          log.q.h.for <- log(prop.merge[pick.h])
          H <- which(model$groupID[1:ni]==h)
          a <- min(G)
          b <- min(H)
          swapped <- c(g,h)
          groupID.old <- model$groupID[1:ni]
          c.G.g.old <- model$c.G[g]
          c.G.h.old <- model$c.G[h]
          c.G.det.g.old <- model$c.G.det[g]
          c.G.det.h.old <- model$c.G.det[h]
          z.g.old <- model$z[g]
          z.h.old <- model$z[h]
          N.group.old <- model$N.group[1]
          c.G.undet.total.old <- c.G.g.old + c.G.h.old - c.G.det.g.old - c.G.det.h.old
          lp.initial.y <- model$getLogProb(y.I.nodes[swapped])
          lp.initial.count <- model$getLogProb(c.G.nodes[swapped])
          lp.initial.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
          lp.initial.N.group <- model$getLogProb(N.group.node)
          lp.initial.order <- lgamma(c.G.g.old + 1) + lgamma(c.G.h.old + 1)
          lp.initial <- lp.initial.y + lp.initial.count + lp.initial.z + lp.initial.N.group + lp.initial.order
          inds.h <- which(model$groupID[1:ni]==h)
          if(length(inds.h)>0){
            model$groupID[inds.h] <<- g
          }
          model$c.G[g] <<- c.G.g.old + c.G.h.old
          model$c.G.det[g] <<- c.G.det.g.old + c.G.det.h.old
          model$c.G.det[h] <<- 0
          model$z[h] <<- 0
          model$N.group[1] <<- model$N.group[1] - 1
          model$calculate(pd.G.nodes[h])
          model$calculate(c.G.undet.nodes[swapped])
          lp.proposed.y <- model$calculate(y.I.nodes[swapped])
          lp.proposed.count <- model$calculate(c.G.nodes[swapped])
          lp.proposed.z <- lgamma(model$N.group[1]+1) + lgamma(M-model$N.group[1]+1)
          lp.proposed.N.group <- model$calculate(N.group.node)
          lp.proposed.order <- lgamma(model$c.G[g] + 1)
          lp.proposed <- lp.proposed.y + lp.proposed.count + lp.proposed.z + lp.proposed.N.group + lp.proposed.order
          log.q.part.back <- 0
          all.inds <- which(groupID.old==g | groupID.old==h)
          n.all.inds <- length(all.inds)
          for(ii in 1:n.all.inds){
            ind <- all.inds[ii]
            if(ind!=a & ind!=b){
              d2.h <- (x.ind[ind]-x.ind[b])^2 + (y.ind[ind]-y.ind[b])^2
              w.h <- exp(-d2.h/(2*sigma.prop^2)) + 1e-12
              p.h <- rho.peel*w.h/(1+rho.peel*w.h)
              if(groupID.old[ind]==h){
                log.q.part.back <- log.q.part.back + log(p.h)
              }else{
                log.q.part.back <- log.q.part.back + log(1-p.h)
              }
            }
          }
          inactive.back <- which(model$z==0 & model$c.G>=c.G.det.h.old & model$c.G<=(c.G.det.h.old+c.G.undet.total.old))
          n.inactive.back <- length(inactive.back)
          n.det.merged <- c.G.det.g.old + c.G.det.h.old
          if(n.inactive.back>0){
            prop.h.back <- rep(0,n.inactive.back)
            pick.h.back <- 0
            for(jj in 1:n.inactive.back){
              hh <- inactive.back[jj]
              d2 <- (x.ind[b]-model$s[hh,1])^2 + (y.ind[b]-model$s[hh,2])^2
              prop.h.back[jj] <- exp(-d2/(2*sigma.prop^2)) + 1e-12
              if(hh==h){
                pick.h.back <- jj
              }
            }
            if(pick.h.back>0){
              prop.h.back <- prop.h.back/sum(prop.h.back)
              log.q.h.back <- log(prop.h.back[pick.h.back])
              log.q.for <- log(1-p.split) + log(length(G)) - log(ni) + log.q.h.for
              log.q.back <- log(p.split) + log(n.det.merged) - log(ni) - log(n.det.merged-1) + log.q.h.back + log.q.part.back
              log.MH <- (lp.proposed + log.q.back) - (lp.initial + log.q.for)
              accept <- decide(log.MH)
            }else{
              accept <- FALSE
            }
          }else{
            accept <- FALSE
          }
          if(accept){
            mvSaved["groupID",1][1:ni] <<- model[["groupID"]][1:ni]
            mvSaved["c.G",1][g] <<- model[["c.G"]][g]
            mvSaved["c.G",1][h] <<- model[["c.G"]][h]
            mvSaved["c.G.det",1][g] <<- model[["c.G.det"]][g]
            mvSaved["c.G.det",1][h] <<- model[["c.G.det"]][h]
            mvSaved["c.G.undet",1][g] <<- model[["c.G.undet"]][g]
            mvSaved["c.G.undet",1][h] <<- model[["c.G.undet"]][h]
            mvSaved["z",1][g] <<- model[["z"]][g]
            mvSaved["z",1][h] <<- model[["z"]][h]
            mvSaved["pd.G",1][h,] <<- model[["pd.G"]][h,]
            mvSaved["N.group",1][1] <<- model[["N.group"]]
          }else{
            model[["groupID"]][1:ni] <<- groupID.old
            model[["c.G"]][g] <<- c.G.g.old
            model[["c.G"]][h] <<- c.G.h.old
            model[["c.G.det"]][g] <<- c.G.det.g.old
            model[["c.G.det"]][h] <<- c.G.det.h.old
            model[["z"]][g] <<- z.g.old
            model[["z"]][h] <<- z.h.old
            model[["N.group"]] <<- N.group.old
            model[["pd.G"]][h,] <<- mvSaved["pd.G",1][h,]
            model$calculate(c.G.undet.nodes[swapped])
            model$calculate(y.I.nodes[swapped])
            model$calculate(c.G.nodes[swapped])
            model$calculate(N.group.node)
          }
        }
      }
    }
    model$n[1] <<- Getncap(groupID=model$groupID[1:ni],M=M,ni=ni)
    copy(from = model,to = mvSaved,row = 1,nodes = calcNodes,logProb = TRUE)
  },
  methods = list(reset = function(){})
)