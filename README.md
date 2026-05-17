# Group-SCR-LatentGroupID

MCMC samplers for group SCR where individual ID is observed, but group ID is unobserved.

## Overview

This repository contains a group SCR model with known and unknown group IDs. This is the cluster SCR model of Emmet et al. (2022), where there is a process for group site visitation and then another process for independent individual detection given site visitation.

It is assumed that groups do not move, change size, or change membership during the survey. It is also assumed that group aggregation and cohesion are perfect, meaning individuals in a group share an activity center (aggregation) and always travel together (cohesion).

Emmet et al. (2022):  [https://esajournals.onlinelibrary.wiley.com/doi/full/10.1002/ecy.3576](https://esajournals.onlinelibrary.wiley.com/doi/full/10.1002/ecy.3576)

See Bischof et al. (2020) for more on the challenges of group aggregation and cohesion in SCR models assuming individual independence:

[https://nsojournals.onlinelibrary.wiley.com/doi/full/10.2981/wlb.00649](https://nsojournals.onlinelibrary.wiley.com/doi/full/10.2981/wlb.00649)

The model in this repository differs from that of Emmet et al. in that it considers Bernoulli site visits and individual 
detections rather than Poisson. The observation model is also marginalized over latent group site visitation states. Here is
the Bernoulli-Bernoulli model being used:

```r
# Simulate group sizes
c.G <- rzapois(N.group,lambda.G) # per group individual abundance
N.ind <- sum(c.G) # total individual abundance

# Assign individuals group IDs
groupID <- rep(1:N.group,times=c.G)

# Simulate latent group site use history
# pd.G is group by trap detection probability
y.G <- array(0,dim=c(N.group,J,K))
for(i in 1:N.group){
  for(j in 1:J){ # traps
    for(k in 1:K){ # occasions
      y.G[i,j,k] <- rbinom(1,1,pd.G[i,j])
    }
  }
}

# Simulate individual detection history
# p.I is P(detect individual | group visit)
y.I <- array(0,dim=c(N.ind,J,K))
for(i in 1:N.ind){
  for(j in 1:J){ # traps
    for(k in 1:K){ # occasions
      y.I[i,j,k] <- rbinom(1,1,p.I*y.G[groupID[i],j,k])
    }
  }
}
```

See this repository for known-ID group SCR models with either Bernoulli or Poisson site visitation and individual detection, 
marginalized and conditional versions:  [https://github.com/benaug/Group-SCR](https://github.com/benaug/Group-SCR)

## General Notes About the Model

1. Group ID is informed by the spatial locations where individuals are detected. Individuals detected closer together in space are more likely to be in the same group than those detected farther apart.

2. Group ID is also informed by time. Individuals detected at the same location on the same occasion are more likely to be in the same group than those detected at the same location on different occasions.

3. Uncertainty in group IDs increases when there is greater overlap in group space use and when site visitation probabilities are high enough that neighboring groups are frequently detected at the same location on the same occasion.

4. For a fixed expected individual detection probability, more occasions with lower site visitation probabilities are likely preferable to fewer occasions with higher site visitation probabilities.

5. The probability of individual detection given group site visitation, `p.I`, strongly influences uncertainty in group IDs.

* If `p.I` is low, members of the same group are rarely detected together.
* If `p.I = 1`, members of the same group are always detected together.
* So far, simulations have only been explored with `p.I = 0.5`.

6. Given the importance of individual co-detections at the same site-occasion for informing group membership in a model with group cohesion,
I do not believe we can fit this model without individual IDs.

## Simulation Testing Notes
So far, I have tested scenarios with group size parameters $\lambda_G$ = 5 and 10 with 40 groups, 5 occasions, and $p.I$ = 0.5. Together with the
site visitation parameters, this produced data sets with about 2 expected detections per individual and a mode of 1. These are challenging 
conditions for this model. Members of smaller groups are often never co-detected together.

With $\lambda_G$ = 5, bias in the number of groups was about -4.8% and number of individuals about -2.2%. Coverage was
generally good. With $\lambda_G$ = 10, bias in the number of groups was about -2.7% and number of individuals about -1.7%. The bias can be reduced
by splitting site visits over more occasions (so different groups visit the same site less on the same occasion), raising $p.I$, group size, or
the number of groups. Conversely, performance will be worse in the opposite direction. 

#### $\lambda_G$ = 5
| Statistic | N.group | N.ind | lambda.G | lambda.N.group | n | p.I | p0.G | sigma.G |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| true | 40.000 | 201.644 | 5.000 | 40.000 | 27.900 | 0.500 | 0.500 | 0.500 |
| est | 38.092 | 197.332 | 5.161 | 38.731 | 26.987 | 0.491 | 0.509 | 0.496 |
| rel.bias | -4.770 | -2.182 | 3.220 | -3.173 | -3.267 | -1.714 | 1.702 | -0.747 |
| cover | 0.940 | 0.948 | 0.960 | 1.000 | 0.916 | 0.936 | 0.944 | 0.936 |
| CV | 12.527 | 12.898 | 11.104 | 20.593 | 4.780 | 6.461 | 15.256 | 6.416 |

#### $\lambda_G$ = 10
| Statistic | N.group | N.ind | lambda.G | lambda.N.group | n | p.I | p0.G | sigma.G |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| true | 40.000 | 399.396 | 10.000 | 40.000 | 28.584 | 0.500 | 0.500 | 0.500 |
| est | 38.922 | 392.760 | 10.140 | 39.444 | 27.984 | 0.498 | 0.507 | 0.495 |
| rel.bias | -2.694 | -1.658 | 1.399 | -1.391 | -2.106 | -0.494 | 1.427 | -0.968 |
| cover | 0.940 | 0.960 | 0.952 | 1.000 | 0.916 | 0.940 | 0.932 | 0.924 |
| CV | 10.940 | 11.713 | 6.902 | 19.536 | 2.060 | 3.924 | 13.765 | 5.905 |

I am roughly 95% confident this level bias for these simulation scenarios with weaker group ID information is
due to weak identifiability of smaller groups, particularly singletons, which tend to get merged with larger neighbors, 
and the MCMC algorithm is correct with no critical bugs in the code. I will interrogate this more later.


## MCMC Notes

Both models use N-prior data augmentation for both the number of groups and the number of individuals in each group.

Since individuals do not have individual covariates, it is not necessary to explicitly represent an individual inclusion vector, `z.ind`, and there is no need to set an augmentation limit for individuals. This differs from the approach used in Emmet et al. and is more computationally efficient.

For more on N-prior data augmentation:  [https://github.com/benaug/SCR-N-Prior-Data-Augmentation](https://github.com/benaug/SCR-N-Prior-Data-Augmentation)

## Unknown Group ID Samplers

There are several custom MCMC updates to update the latent group IDs. It is unclear whether all are necessary for every data set, and they may or may not always be sufficient for situations involving many large groups with substantial space-use overlap.

The samplers appear sufficient for simulations with group-size parameters of 5 and 10, at least when latent group IDs are initialized with more groups than are truly present. 
Merging groups appears easier than splitting groups, especially when initialization starts with fewer than the true number of groups.
In simulations, I always initialized in a state with many small groups so we converge from above and have not seen convergence problems. 
I expect convergence will be harder for larger groups.

### Single-Individual Updates

There are three types of updates that move individual group assignments without changing the number of groups:

1. Move one detected individual to another group.
2. Swap one detected individual in one group with a detected individual in another group.
3. Swap one detected individual in one group with an undetected individual in another group.

### Two-Anchor Split/Merge Update

The split/merge update proposes either to split one group into two groups or to merge two groups into one group.

The split proposal uses two anchor individuals. One anchor remains in the original group, and the other anchor starts a new group. Remaining detected individuals are assigned to one of the two proposed groups based on their relative spatial proximity to the two anchors, where spatial proximity is calculated using each individual’s mean detection location. This tends to propose partitions of the whole group into two spatially coherent pieces.

#### Split Move

1. Pick one group that currently has at least two detected members.
2. Choose two members of that group as anchors.
3. Keep the first anchor in the original group and use the second anchor to start a new group.
4. For each remaining detected member of the original group, probabilistically assign it to either the original group or the new group, with assignments guided by relative spatial proximity of individuals’ mean detection locations to the two anchors.
5. Apply a canonical ordering rule so the same split cannot be proposed in multiple equivalent ways.
6. Choose an available inactive augmented group label for the new group, favoring labels whose activity centers are spatially close to the new group’s anchor.
7. Update the group assignments, group counts, and group data augmentation inclusion indicators.
8. Compute the probability of the proposed split and the probability of reversing it with a merge.
9. Accept or reject the split with a Metropolis-Hastings step.

#### Merge Move

1. Pick one group that currently has at least one detected individual.
2. Identify other groups with at least one detected individual that are eligible to merge with it.
3. Apply a canonical ordering rule so the same pair of groups cannot be proposed as two equivalent merges.
4. Choose one eligible second group, favoring groups with nearby activity centers.
5. Merge the second group into the first group.
6. Update the group assignments, group counts, and group data augmentation inclusion indicators.
7. Compute the probability of the proposed merge and the probability of reversing it with a split.
8. Accept or reject the merge with a Metropolis-Hastings step.

### Peel/Merge Update

The peel/merge update also proposes either to split one group into two groups or to merge two groups into one group. The difference is in the split proposal.

The peel move uses one anchor individual to seed a peeled-off daughter group. Other detected individuals join the peeled-off group based on spatial proximity to that anchor, where spatial proximity is calculated using each individual’s mean detection location. The original group is the default, so this proposal tends to peel off a local subset of detected individuals from a larger parent group rather than partitioning the entire group into two competing anchor-defined pieces.

This move is intended to help when one current group may contain several true groups. In that situation, it may be easier to split off one local subgroup at a time than to propose a single clean two-way partition of the entire group.

#### Peel Move

1. Pick one group that currently has at least two detected members.
2. Choose one member of that group as the peel anchor.
3. Keep the lowest-index detected member in the original group and use the peel anchor to start a new group.
4. For each remaining detected member of the original group, probabilistically assign it to either the original group or the peeled-off group, with assignment to the peeled-off group favored for individuals whose mean detection locations are spatially close to the peel anchor.
5. Apply a canonical ordering rule so the same peel move cannot be proposed in multiple equivalent ways.
6. Choose an available inactive augmented group label for the peeled-off group, favoring labels whose activity centers are spatially close to the peel anchor.
7. Update the group assignments, group counts, and group data augmentation inclusion indicators.
8. Compute the probability of the proposed peel move and the probability of reversing it with a merge.
9. Accept or reject the peel move with a Metropolis-Hastings step.

#### Peel/Merge Merge Move

The merge move for the peel/merge update is the same general merge move used in the split/merge update:

1. Pick one group that currently has at least one detected individual.
2. Identify other groups with at least one detected individual that are eligible to merge with it.
3. Apply a canonical ordering rule so the same pair of groups cannot be proposed as two equivalent merges.
4. Choose one eligible second group, favoring groups with nearby activity centers.
5. Merge the second group into the first group.
6. Update the group assignments, group counts, and group data augmentation inclusion indicators.
7. Compute the probability of the proposed merge and the probability of reversing it with a peel move.
8. Accept or reject the merge with a Metropolis-Hastings step.
