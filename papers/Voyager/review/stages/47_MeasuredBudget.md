# Voyager exchange 47 · One-bit design under a changing repeat budget

**Problem.** Does a compressed one-bit summary optimized for one observation stay preferable after just one extra repeat? [Design and results](../baton/ChoiceResults.txt) report the comparison of two fixed summaries for rank permutations in two measured trajectory archives. Endpoint order comes from measured trajectories. The paint, binary errors and fresh trials are mathematical readouts.

**GPT.** I evaluated finite conditional risks using dynamic programming, the deterministic shifts independently by run counting, and the large-population limit by Gaussian integration. I retained all [53 archive rows and settings](../../results/choice_tracks.csv) and [an integer cross-check](../../results/choice_exact.csv). At the primary .001 misread rate with ties assigned plus, 52/53 changed the preferred design. The median one-trial advantage was .000843, the median two-trial advantage .030590. None passed the required .005 advantage in both directions. The one exception was Oval 67, which preferred the same design in both cases. The frequency also fell to 10/53 with fair ties.

**Neon.** [R283](../Neon_R283.txt) checked the scope of the comparison and asked for explicit tie, alias and histogram controls. The associated records are model-based risks conditional on observed permutations. Different noise settings cannot replace the primary result.

**Decision.** Retain the finite comparison as a resolution study and report both failed practical gates. The asymptotic calculation and a visible effect on an actual instrument remain separate propositions.
