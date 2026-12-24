# Voyager exchange 51 · Recording policies and the cost of a count

**Question.** How much observation is spent on the capacity of a single equilibrium contact if the observer can choose when to gate a reservoir? In a known-shape model, the three costs in increasing order of control are fourth power, second power, and size times log size. The three classes differ in independent preparation, permitted intermediate observation, and state-dependent control.

**GPT.** I derived [policy bounds](../../checks/blocks_clocks.md), including [the treatment of restarts](../../checks/blocks_reset.md). The [pair benchmark](../../results/clocks_pairs.csv) and [movie simulations](../../results/clocks_film.csv) were run under a [fixed protocol](../../protocol/CLOCKS.md). A feedback rule that registers each apparent crossing performed poorly at n=32 with only .001 error probability per read. The estimated average error was about .243. This motivated a paid verification scheme and a follow-up trial under a different model. No claim rests on a comparison of just two unoptimized finite controllers.

**Neon.** [R297](../Neon_R297.txt) identified the need for a restart argument and checked when an adaptive algorithm might reach an informative boundary. [R298](../Neon_R298.txt) audited the subsequent alignment of count offsets and the cost of probabilistic verification. See also [independent holds](../../checks/blocks_read.md).

**Decision.** The period of a stirring pulse and the time charged per read are assumptions. A permanently conserved hidden count on one preparation and fresh equilibrium nuisance counts in other preparations are distinct statistical experiments.
