# Group-SCR-LatentGroupID
MCMC samplers for group SCR where individual ID is observed, but group ID is unobserved 

This repository currently has a group SCR model with known and unknown group IDs. This is the cluster SCR model of Emmet et al. (2022)
where there is a process for group site visitation and then another process for independent individual detection given site visitation.
It is assumed that groups do not move, change size, or change membership during sampling. It is also assumed that group aggregation and 
cohesion are perfect, meaning individuals in a group share an activity center (aggregation) and always travel together (cohesion).

https://esajournals.onlinelibrary.wiley.com/doi/full/10.1002/ecy.3576

See Bischof et al. (2020) for more on the challenges of group aggregation and cohesion in SCR models assuming individual independence:

https://nsojournals.onlinelibrary.wiley.com/doi/full/10.2981/wlb.00649

The model in this repository differs from that of Emmet et al. in that it considers Bernoulli site visits and individual detections
rather than Poisson. We also marginalize the observation model over group site visitation states. See this repository for known ID
group SCR models with either Bernoulli or Poisson site visitation and individual detection, marginalized and conditional versions.

https://github.com/benaug/Group-SCR

Some general notes about this model:
1. Group ID is informed by the spatial locations where individuals are detected. Individuals detected closer together in space
are more likely to be in the same group than those detected farther apart. Group ID is also informed by time. Individuals 
detected at the same location on the same occasion are more likely to be in the same group than those detected at the same
location on different occasion. Thus, uncertainty in group IDs will be greater when there is greater group space use overlap
and when site visitation probabilies are high and different groups are more often detected at the same location on the same
occasion as their neighbors. Presumably, for a fixed expected individual detection probability, more occasions with lower
site visitation probabilities is better than few occasions with a higher site visitation probability.

2. The probability of individual detection given group site visitation p.I has a large impact on the uncertainty in individual ID.
If p.I is low, you rarely detect members of the same group together on each of their site visits. If p.I=1, you always detect them
together. I have only tried simulations with p.I=0.5.

MCMC notes:

Both models use N-prior data augmentation for both the number of groups and the number of individuals in each group.
Since individuals do not have individual covariates, we do not need to explicitly represent an individual inclusion 
vector, z_ind, and we do not need to set a data augmentation limit. This differs from what was done in Emmet et al.
and it is more efficient. See here for more about N-prior data augmentation that allows you to use any prior for N.

https://github.com/benaug/SCR-N-Prior-Data-Augmentation

For unknown group ID, there are 4 types of updates. I am unsure if they are all needed for any given data set. I am also unsure if they
will always be sufficient. I suspect they may not be with many very large groups with substantial space use overlap. They appear
sufficient for the simulations with group size parameters of 5 and 10 that I've done so far--at least when you initialize
the latent group IDs such that there are more groups than in reality. Merging groups is easier than splitting, especially when
you start with very few groups.

First, there are 3 flavors of moving single individuals without changing the number of groups
1. Move one detected individual to a new group
2. Swap one detected individual in one group for a detected individual in another group
3. Swap one detected individual in one group with an undetected individual in another group

Then, there is a group merge/split update that merges two groups into one or splits one group into two. Here is the general
algorithm:

Split move:
1. Pick one group that currently has at least two detected members.
2. Choose two members of that group as anchors.
3. Keep the first anchor in the original group and use the second anchor to start a new group.
4. For each remaining detected member of the original group, probabilistically assign it to either the original group or the new group, with assignments guided by spatial proximity of individual detections to the two anchors.
5. Apply a canonical ordering rule so the same split cannot be proposed in multiple equivalent ways.
6. Choose an available z=0 augmented group label for the new group, favoring labels whose activity centers are spatially close to the new group’s anchor.
7. Update the group assignments, group counts, and group data augmentation inclusion indicators.
8. Compute the probability of the proposed split and the probability of reversing it with a merge.
9. Accept or reject the split with a Metropolis-Hastings step.

Merge move:
1. Pick one group that currently has at least one detected individual.
2. Identify other groups with at least one detected individual that are eligible to merge with it.
3. Apply a canonical ordering rule so the same pair of groups cannot be proposed as two equivalent merges.
4. Choose one eligible second group, favoring groups with nearby activity centers.
5. Merge the second group into the first group.
6. Update the group assignments, group counts, and group data augmentation inclusion indicators.
7. Compute the probability of the proposed merge and the probability of reversing it with a split.
8. Accept or reject the merge with a Metropolis-Hastings step.