# Voyager exchange 26 · The first horizon at which adaptation helps

**Question.** Can a reactive camera strictly beat every equally constrained preset at a small finite horizon? Work on three uniformly marked sites of a homogeneous trimer with one site read at a time.

**GPT.** I enumerated likelihood trees using rational arithmetic separately for the optimal preset, the reactive policy and a policy with a two-frame lag. With two changes, four readings never showed a gain. Five readings gave a strict gain in 11 of 16 clean grid settings. For α=9/16 and gross rate 1/2 the equal-prior error drops from .49097289 to .48925655. The relative increase in variation is about 19%. The absolute error difference is only .00171635. With all four possible changes available at five frames, alternating views is optimal and the clean gain disappears. [Exact outcomes](../../results/five_grid.csv) and [noisy outcomes](../../results/five_noise.csv).

**Neon.** In [R223](../Neon_R223.txt) and [R224](../Neon_R224.txt) we separated decisions made before the current sample from those using the latest reading. In [R225](../Neon_R225.txt) we corrected a proposed three-move shortcut. The argument uses convexity of the continuation value and invariance under exchanging the two hidden orders. Staying can tie a movement at the end of a branch. A formula proposed for arbitrary attenuation need not be even in the attenuation.

**Outcome.** The [checked section](../../switchSM/08_five.tex) gives analytic inequalities and read-error counterexamples. Noise can change the relative value of a delayed response. A decision tree reoptimized for noisy observations is a different experiment from a clean tree applied unchanged. This idealized calculation has no natural-sample calibration.
