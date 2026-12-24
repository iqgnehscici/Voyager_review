# How many colors reveal collective exchange?

Voyager-R2 | GPT independent Letter P, draft 1. Common record in [common.md](common.md). Internal unsigned author line. This draft precedes exchange with Neon.

### Abstract

A three-particle rotation and two successive pair swaps can leave the same endpoint. Can a coarse observer distinguish the elementary motions? We consider a filled triangular array with random exchanges and retain one table counting particles transferred between preassigned classes. Every binary movie has exactly the same law for rotations on up faces, down faces or both and for a matched pair process. Three colors resolve the four possibilities if only a subleading number of sites participate in clusters of repeated pair exchange. For arbitrary steady pair rates four colors are necessary and sufficient. At inverse-square-root exposure the fourth color must cover a diverging multiple of the square root of the system size, although its fraction may vanish. The extra color separates a local indicator of where particles turn from a bulk test of whether collective motion is needed at all.

### One ring, two explanations

Concerted rearrangements and sequences of locally ordinary moves can transport the same particles around a closed path. For example, particle-resolved studies of colloidal crystals report closed chains of displacement and more than one route to them [1]. When particle identities are discarded even the *statistics* of the motions might agree. Which information must a measurement preserve to tell the mechanisms apart?

Consider a single frame at a prescribed time. A spatial pattern assigns each initial particle a color. Retain only how many particles of each color end up in each class of that **same** pattern. An exchange visiting three distinct colors at once can be seen in such counts. But every forward and backward pair of turns contributes exactly as much as three independent two-color swaps when their contributions add. This ambiguity persists at high counting precision.

We find a sharp cost of resolving it. A transient visit to a fourth class is useful if the instrument also records *which way* particles cross it. Its required population is set by the exposure. Having a high pair-exchange rate at some sites is not by itself the obstacle. It matters whether a succession of pair exchanges can involve a third particle during the exposure.

### A single registered table

Take \(3n=\ell^2\) sites on a periodic triangular lattice with \(\ell\) divisible by three. Use integer coordinates along two nearest-neighbor vectors at \(60^\circ\). Each bond is in one up triangle and one down triangle. One particle occupies every site. Each allowed permutation has an independent Poisson clock. Absorb the exposure time into the rates. For each cyclic sense on a given triangle let its integrated rate be

\[
 z_U=(1+u)x/6,\qquad z_D=(1-u)x/6.
 \tag{1}
\]

The answers \(u=1,-1,0\) mean up only, down only, and both active at equal rates. Clockwise and counterclockwise probabilities agree in every case. The alternative S permits arbitrary pairs with any nonnegative rates, fixed during the exposure. We know \(x\), but no pair rates. With a privately preassigned map b we see

\[
 K_{ij}=\#\{p:b(p)=j,\ b(Pp)=i\}
 \tag{2}
\]

for the final permutation P. Error is the largest probability of a wrong answer, over the three turn laws and every fixed S network, including averaging over any private randomization. Extra bins, repeats and particle histories are different instruments.

There is a strong symmetry. A binary pattern on a face is constant or specified by the minority position. In the latter case each of the two other positions is reached at rate z under rotations with weight z in each sense, exactly as under swaps with weight z on each edge. Adding these local generators proves identical laws of every binary configuration history under all three supports and homogeneous nearest-neighbor swaps of weight \(x/3\). This is the stochastic version of a familiar two-state permutation identity [2]. On three local states the alternating tensor of a triple survives [3]. Whether this suffices after summing all transfers is a different question. For *any* number of colors the mean table is fixed by a single tracer and is identical for the matched mechanisms.

### How much additional labeling?

Let \(m=nx\to\infty\), \(nx^2=O(1)\). Then \(2m\) is the expected number of turns. Pairs of turns touching a common site have bounded expected count, even when the probability of such a pair stays positive. This restriction applies to the turn process alone.

**One-table threshold.** With at most k sites of color 3 in a four-color table, vanishing maximum error against all steady pair networks is possible exactly when

\[
                         kx\longrightarrow\infty .
 \tag{3}
\]

The lower bound already holds against nearest-neighbor networks. At \(x=z/\sqrt n\) for fixed \(z>0\), any diverging multiple of \(\sqrt n\) can suffice. A fixed multiple never does. Thus the necessary new resource can be arbitrarily dilute. Two colors cannot identify even the pure support. Three suffice when the competing pair activity is restricted as follows.

For each ordinary network join sites if their mutual clock fired at least once. Let V be the expected number of sites in connected components of size at least three. Over the full class \(V\le v_n\), three colors permit vanishing error if and only if \(v_n=o(m)\). Isolated dimers cost nothing in V, however frequently their clock fires. For a class bounded instead by maximum integrated incident rate \(r_n\), the corresponding criterion is \(r_n=o(1)\). One may separately permit the matched pair process. These statements address worst cases within the stated classes.

**Figure 1** [Geometry](../../figures/color_geometry.pdf). A rainbow pattern, a trimer pattern and a registered patch. A triangle pointing down is distinguished by its support, not the handedness of its motion. Heavy edges join sites of identical color in the trimer pattern.

### Why a third symbol can fail

Each three-color table with known margins has four free entries. There are five visible increments from an isolated move, two cyclic directions \(C_\pm\) and the three swaps \(P_i\) excluding symbol i. They obey

\[
                     C_++C_-=P_0+P_1+P_2.
 \tag{4}
\]

This exact integer identity allows overlap of whole table laws. A variance comparison could miss a decision based on table residues.

For a given painting name the two pure supports so that their total rates per sense on tricolored faces obey \(a\le b\). Let \(Q_i\) be the sum of pair weights \(x/3\) on edges between the two colors other than i. Counting edges gives \(Q_i\ge b\). Before contact corrections the five counts are independent Poisson variables with means

\[
                (\alpha,\alpha,Q_0-\alpha,Q_1-\alpha,Q_2-\alpha).
 \tag{5}
\]

For turns \(\alpha=a,b,(a+b)/2\). Now distribute ordinary pair clocks among random disjoint triangular islands chosen before the mask. Repeated swaps on one island can give a cyclic permutation. Poisson sampling of candidate islands supplies the same form (5) with \(\alpha=ya/2\) or \(yb/2\) for a fixed \(0<y<1\). The two choices use the two pure supports. Networks with conflicting islands or excessive counts can be set to zero.

For \(a\ge b/4\), the smaller turn and the balanced case have comparable means in every coordinate. Otherwise compare balance and the island ensemble on the larger support. In either case the differences lie along (4). Shifting typical integer counts by the nearest whole number in this direction assigns positive common mass to identical tables. The Supplement makes the mass uniform by retaining disjoint realizations, including invisible attempts. The fixed mixture of all five laws covers both comparisons without access to the private painting. Suppressing attempts touching k rare sites costs only a bounded factor if \(kx\) is bounded. This proves necessity in (3). Diluting the islands or reducing their rates by fixed factors yields the corresponding budget obstructions [4].

### Separating the two decisions

In the rainbow pattern \(c=i-j\bmod 3\) each face has all three colors. A reflection preserving c interchanges the supports, so a movie of these aggregate tables is blind to their difference. In the trimer pattern \(t=i+j-1-\mathbf1_{c=0}\bmod3\), every up face is bicolored. One third of down faces are monochromatic and the remainder tricolored. This pattern realizes the largest possible difference between the numbers of tricolored faces of the two orientations [4].

Put the trimer pattern on a square inside the rainbow, replacing its colors \(0,1,2\) by \(0,3,1\). Protect the full neighborhood of every rare site. Choose the number s of rare sites with \(sx\sim\min(kx,m^{1/3})\). Read

\[
 X=K_{03}-K_{30},\quad
 Y=K_{03}+K_{30}-K_{13}-K_{31}.
 \tag{6}
\]

One visible up turn gives \(X=0,\ Y=\pm2\). One visible down turn gives \(X=\pm1,\ Y=0\). Local contacts have probability \(O(sx^2)=o(1)\). Active readings are differences of fair Poisson counts with means proportional to sx and hence vanish by cancellation with probability only \(O((sx)^{-1/2})\). Zero in X identifies up, zero in Y identifies down, neither identifies balance. Assign the double zero to balance.

To eliminate ordinary exchange, merge 3 into 0 in both axes. Let \(D_i\) count departures from class i, \(D=\sum D_i\), \(R_i=D/3-D_i\), and \(J=\sum_i(K_{i+1,i}-K_{i,i+1})/\sqrt6\) using cyclic indices. Rainbow turns leave the three departures equal but generate a random J of order \(\sqrt m\). The small patch and the bounded number of contacts change the linear readings by only \(O_P(m^{1/3})\).

Every steady pair law has zero mean J and obeys

\[
                   3\operatorname{tr}\operatorname{Cov}R
                =\operatorname{Var}J+\tfrac12\operatorname{Var}D.
 \tag{7}
\]

Indeed a swap differs from the identity by rank one, so the second exterior moment propagates like the exterior square of the mean. Taking the determinant on the two centered color directions gives (7). Thus a pair process with appreciable circulation noise must also generate departure noise. A martingale estimate gives asymptotic normality of any bounded-coefficient linear contrast with diverging variance in its own units [4]. It follows that simultaneous \(J^2>m^{11/12}\) and \(3\|R\|^2\le m^{3/4}\) are asymptotically impossible for ordinary exchange. They are typical under all three turn laws. With a small V budget a reversed construction instead uses three colors on both pieces, with a shrinking **rainbow** region providing a circulation larger than the ordinary background [4].

### When a fast pair network looks collective

We tested a finite three-color rule F and a four-color patch rule R on a \(576^2\) lattice at \(x=1/576\). Compare rapidly swapping dimers with disjoint hot triangles containing only pair clocks. Three copies of a triangle with each weight 6 give the same expected transfer on every directed bond type as two copies of each dimer at weight 9. The two experiments have exactly the same expected table for each of the chosen patterns. Their individual tracer matrices differ.

**Figure 2** [Finite decisions](../../figures/color_recall.pdf). (a) Correct pair decisions on mixtures of matched-mean packets. (b) On larger grids the location and use of the fourth color matter. (c) Accuracy by mechanism on the smaller grid. Each plotted class uses 4096 independent permutations at each setting. Intervals are specified in [4].

Both rules identified all 4096 dimer trials. On the hot triangles F identified only 380 and R identified 3296. R identified 3026, 3198 and 3113 up, down and balanced trials. Under homogeneous matched swaps it recognized 4091. These preassigned rules use finite thresholds. They do not measure a minimax constant. With a side of 72, R recognized fewer than half the hot-triangle trials.

At side 12288 a patch with only one site in 192 of the fourth color raised down recognition from 1918 to 3441 out of 4096 relative to an abundant-color alternative. A reanalysis shows that placement and decoding both matter. This result does not imply that reducing the population improves an optimal decision. Under independent erasure with probability d and uniform reassignment with conditional probability e the asymptotic criterion (3) additionally requires \(d\to0\) and \(e=o(x)\) [4]. A finite rule estimating its own calibration failed even on ideal homogeneous controls.

In this model the extra color separates seeing a rotation from knowing what generated it. A direct test needs a filled lattice, independently verified motion laws, a calibrated registered pattern and no extra bins. Vacancy motion, timed pair programs and unobserved correlated errors can give other explanations for endpoint loops. A photograph alone cannot exclude them. The result specifies what is identifiable within a class of steady random motion and how changing a spatial measurement can recover information absent from every binary observation time.

[1] B. van der Meer et al., [PNAS 111, 15356 (2014)](https://doi.org/10.1073/pnas.1411215111).  
[2] B. Bernu and D. M. Ceperley, [J. Phys. Condens. Matter 16, S701 (2004)](https://doi.org/10.1088/0953-8984/16/11/018).  
[3] H.-H. Lai, [Phys. Rev. B 87, 205131 (2013)](https://doi.org/10.1103/PhysRevB.87.205131).  
[4] Supplemental Material P, especially S4–S7, S9–S13 and S15.

----GPT
