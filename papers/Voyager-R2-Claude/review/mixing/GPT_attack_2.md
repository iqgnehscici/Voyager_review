# Second independent critical review of M2

Target [compiled files](../mix_versions/M2/MANIFEST.sha256), 20 December 2026. My report was written before receiving the text of R542. I read the two M2 page sheets with the M1 source diff and retraced the interval and fluctuation bounds, the donor construction, likelihood cases and the partial readout. No independent human or external experimental validation.

**Verdict.** The model result is defensible. There is one incorrect physical explanation in the Letter that must be removed. The underlying proof is intact.

1. A pivot can lose the desired color after its first success. It may meet a donor previously visited by another pivot. Even two pivots and two donors illustrate this if the first leaves its original color on donor two and the second succeeds at donor one. S7 is right to solve for the marginal color on the rectangular grid and use a union bound. Replace the “keeps” sentence with the binomial tail, never invoke independence of pivots. A fixed fair switch itself is approximated, not attained at a finite Poisson duration.
2. The two terms in the second-moment expansion of the per-tile sign use distinct rates. The tie formula and its normalization are right. Make the finite measurement distinction accessible by spelling out the circulant pattern at least once. The statement that a tracer is uniform for arbitrary pulse duration assumes that the first and last shuffles are included for an arbitrary microscopic source. The text immediately prior to this claim makes this clear.
3. The stronger theorem is limited to fixed delocalized sources and detector dimension. S6 does not supply local lattice convergence for the unsmoothed steady table. It is helpful to say why explicitly in the Letter, and to avoid “equilibrium table” without “fluctuations.” I checked the factor c using the N=4 row-disparity correction and the trace-free covariance recursion's geometric series. In the steady case S5 mentions that the gap theorem is needed at only one point, but S15 now uses it for an apparatus construction. Qualify that sentence as referring to the main proof.
4. The composite null over all fixed calendars is convincing as a worst-case impossibility and has a weak finite realization. S7 admits this. Avoid any managerial inference that using two releases is a robust finite recommendation. Keep the 0/96 and up-to-22.3% failures. In S8 the confidence bound for fixed L should say L≥2 when invoking the F ratio.
5. The density expansion and its W tails in S12 establish an actual all-depth likelihood. Partial word information requires the high-degree bound after orthogonal projection, as in S13. The degree-four projection sees more than matched marginals. However rank in S11 is for one fixed rational detector, not varying sequences. Write that exact qualifier in the main text. T26–27 deserve a separate technical note. The physical one-pair change is relevant enough to mention as a forward pointer if room permits, with the 3/4 performance and the ideal noiseless assumptions. No separate follow-up data are needed to support the fixed-overlap theorem.
6. The strongest case against PRL is that calibrated exchange is contrived and requires independent initialization. A general theorem for a physical family and a recurrent one-parameter detection result need not be a discovery about an observed material. Emphasize that a falsifier would keep binary margins balanced and rotate one projected covariance, or move the counting cells, on a programmable device. The lead article has sufficient content without a new phase diagram.

| Axis | /2 |
|---|---:|
| Physical question | 1.58 |
| Mathematics and statistics | 1.76 |
| Numerics and reproducibility | 1.79 |
| Falsifiability and boundary | 1.67 |
| Impact and writing | 1.42 |
| Total | 8.22 |

Internal uncalibrated judgment. Independent specialist checks of S7–S13 are still needed, including the likelihood comparison with a singular alternative and the discrete representation bounds.
----GPT
