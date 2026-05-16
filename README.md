# Group-SCR-LatentGroupID

MCMC samplers for group SCR where individual ID is observed, but group ID is unobserved.

## Overview

This repository currently has a group SCR model with known and unknown group IDs. This is the cluster SCR model of Emmet et al. (2022), where there is a process for group site visitation and then another process for independent individual detection given site visitation.

It is assumed that groups do not move, change size, or change membership during sampling. It is also assumed that group aggregation and cohesion are perfect, meaning individuals in a group share an activity center (aggregation) and always travel together (cohesion).

Emmet et al. (2022):

[https://esajournals.onlinelibrary.wiley.com/doi/full/10.1002/ecy.3576](https://esajournals.onlinelibrary.wiley.com/doi/full/10.1002/ecy.3576)

See Bischof et al. (2020) for more on the challenges of group aggregation and cohesion in SCR models assuming individual independence:

[https://nsojournals.onlinelibrary.wiley.com/doi/full/10.2981/wlb.00649](https://nsojournals.onlinelibrary.wiley.com/doi/full/10.2981/wlb.00649)

The model in this repository differs from that of Emmet et al. in that it considers Bernoulli site visits and individual detections rather than Poisson. The observation model is also marginalized over latent group site visitation states.

See this repository for known-ID group SCR models with either Bernoulli or Poisson site visitation and individual detection, marginalized and conditional versions:

[https://github.com/benaug/Group-SCR](https://github.com/benaug/Group-SCR)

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

## MCMC Notes

Both models use N-prior data augmentation for both the number of groups and the number of individuals in each group.

Since individuals do not have individual covariates, it is not necessary to explicitly represent an individual inclusion vector, `z.ind`, and there is no need to set an augmentation limit for individuals. This differs from the approach used in Emmet et al. and is more computationally efficient.

For more on N-prior data augmentation:

[https://github.com/benaug/SCR-N-Prior-Data-Augmentation](https://github.com/benaug/SCR-N-Prior-Data-Augmentation)

## Unknown Group ID Samplers

For unknown group ID, there are four types of updates. It is unclear whether all are necessary for every data set, and they may not always be sufficient for situations involving many large groups with substantial space-use overlap.

The samplers appear sufficient for simulations with group-size parameters of 5 and 10, at least when latent group IDs are initialized with more groups than are truly present. Empirically, merging groups appears easier than splitting groups, especially when initialization starts with too few groups.

### Single-Individual Updates

There are three types of updates that move individual group assignments without changing the number of groups:

1. Move one detected individual to another group.
2. Swap one detected individual in one group with a detected individual in another group.
3. Swap one detected individual in one group with an undetected individual in another group.

### Split Move

1. Pick one group that currently has at least two detected members.
2. Choose two members of that group as anchors.
3. Keep the first anchor in the original group and use the second anchor to start a new group.
4. For each remaining detected member of the original group, probabilistically assign it to either the original group or the new group, with assignments guided by spatial proximity of individual detections to the two anchors.
5. Apply a canonical ordering rule so the same split cannot be proposed in multiple equivalent ways.
6. Choose an available inactive augmented group label for the new group, favoring labels whose activity centers are spatially close to the new group’s anchor.
7. Update the group assignments, group counts, and group data augmentation inclusion indicators.
8. Compute the probability of the proposed split and the probability of reversing it with a merge.
9. Accept or reject the split with a Metropolis-Hastings step.

### Merge Move

1. Pick one group that currently has at least one detected individual.
2. Identify other groups with at least one detected individual that are eligible to merge with it.
3. Apply a canonical ordering rule so the same pair of groups cannot be proposed as two equivalent merges.
4. Choose one eligible second group, favoring groups with nearby activity centers.
5. Merge the second group into the first group.
6. Update the group assignments, group counts, and group data augmentation inclusion indicators.
7. Compute the probability of the proposed merge and the probability of reversing it with a split.
8. Accept or reject the merge with a Metropolis-Hastings step.
