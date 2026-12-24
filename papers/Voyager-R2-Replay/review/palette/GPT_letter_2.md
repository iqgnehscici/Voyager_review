# How many colors reveal collective exchange?

Voyager-R2. GPT independent Letter P, second draft. See [shared evidence](common.md) and [first](GPT_scores_1.md) [reviews](Neon_scores_1.md).

### Abstract

A particle completing a loop can move in a concerted rotation or through successive pair swaps. Which explanation can a single coarse image exclude? We color a filled triangular lattice and record one table of transfers between color classes. Every binary movie is identical in law for balanced-sense rotations on up faces, down faces or both and a matched swap process. Three colors detect that rotations occurred. Identifying their spatial support at the same time requires four against arbitrary steady pair rates. At exposure proportional to inverse square root of system size, vanishing worst-case error requires and permits a fourth population growing faster than the square root, even when its fraction vanishes. The fourth color allows two decisions in the same frame. One tests the collective mechanism in the bulk. The other reads forbidden transfers in a small patch.

### What a displacement loop tells us

Rearrangements in soft colloidal crystals can produce closed chains of displaced particles by several microscopic routes [1]. Even knowing where each particle ended would not settle which route it took. Two consecutive pair swaps can implement a three-cycle. Can statistical fluctuations of one large sample tell us more about the elementary motion?

Imagine preparing particles in a fixed spatial color pattern and placing a copy of that pattern over one later image. For each combination of particle color and receiving region color, sum the signal over the entire array. A camera with resolved particles could implement this measurement in software and discard the image. No individual paths, extra spatial bins or repeat exposures enter the decision.

Use a fully occupied periodic triangular array of side $\ell$ divisible by three, with $N=\ell^2=3n$ sites. Each up or down face rotates its particles by independent Poisson clocks. The two cyclic senses have the same integrated rate on any face,
\[
 z_{\rm up}=(1+u)x/6,\qquad z_{\rm down}=(1-u)x/6.
\]
Our four answers are up only ($u=1$), down only ($-1$), both active in the same sample ($0$), and ordinary pair exchange. The last includes all unknown networks of independent Poisson swaps with rates fixed during the exposure, including inhomogeneous rates growing with N. The two pure supports do not differ in handedness.

Before a run choose a map $b$, possibly using private randomization. Measure
\[
 K_{ij}=\#\{p:b(p)=j,\ b(Pp)=i\}
\]
for the final permutation P. We know $b,\ell,x$. The risk is the maximum error over the three rotation laws and every fixed swap network, averaging over any randomization of b.

### The cost of asking two questions

Binary experiments have an exact obstruction. On one face a nonconstant binary pattern has a minority particle. From its position either other position is reached at rate z, for rotations of rate z in each sense or swaps of rate z on each edge. This is a stochastic form of the spin permutation identity [2]
\[
 I-P_{12}-P_{23}-P_{31}+P_{123}+P_{321}
 =6\,\mathrm{Alt}_3 ,
\]
whose right side vanishes on two symbols. Every bond belongs to one face of each kind. Adding generators proves identical binary movies under all three supports and nearest-neighbor swaps of weight $x/3$. Single tracers and hence all mean tables agree for these four specific laws.

On three symbols the alternating operator survives [3]. In fact three colors suffice to distinguish rotations from ordinary exchange in the regime below. Now require the observer also to resolve the face support. Take
\[
 m=nx\to\infty,\qquad nx^2=O(1).
\]
Thus the expected number of turns is $2m$ and the expected number of touching pairs of turns stays bounded. The swap alternatives obey no such restriction.

**Threshold.** With at most k particles of a fourth color, vanishing worst-case four-way error is achievable exactly when
\[
 kx\longrightarrow\infty.
\]
Necessity holds even against nearest-neighbor swaps. For $x=z/\sqrt n$ with fixed positive z one needs $k/\sqrt n\to\infty$. One can still take $k/n\to0$.

A second threshold explains the role of heterogeneous rates. Connect sites whenever their swap clock fired at least once. Write V for the expected number of sites belonging to components of at least three sites. Over the full class $V\le v_n$ a three-color rule with this known budget exists exactly when $v_n=o(m)$. Arbitrarily fast isolated dimers use no budget. For the full class with incident integrated rate at each site bounded by $r_n$, the criterion is $r_n=o(1)$. These are uniform decisions, not estimates of V from K. A particular network with large V could be easy to reject.

**Figure 1.** [Color maps](../../figures/color_geometry.pdf). (a) A tricolored face has a signed transfer for each turn. (b) Heavy lines join equal colors. No up face has all three colors. (c) The fourth color is placed in complete trimers protected by one layer of neighbors.

### A bulk test for pair exchange

Use coordinates $(i,j)$ along lattice vectors at $60^\circ$. On the pattern $c=i-j\bmod 3$ every face is tricolored. Define departures $D_i=n_i-K_{ii}$ from classes of size $n_i$, $D=\sum_i D_i$, $R_i=D/3-D_i$, and
\[
 A=3\|R\|^2,\qquad J=\sum_i(K_{i+1,i}-K_{i,i+1})/\sqrt6
\]
with cyclic indices. An isolated turn contributes equally to all departures but generates circulation $J=\pm\sqrt{3/2}$. Hence under rotations $J/\sqrt m$ tends to a normal variable of variance three. Even allowing contacts, $A=O_P(1)$.

Under every steady pair process $\mathbb E J=0$ and
\[
 3\,\mathrm{tr}\,\mathrm{Cov}R=\mathrm{Var}J+\tfrac12\mathrm{Var}D.
\]
A swap differs from the identity by rank one. Propagating the second exterior moment therefore gives the exterior square of the one-particle mean. Taking the determinant on the two centered color directions gives the displayed identity [4]. Furthermore every bounded-coefficient linear contrast with diverging variance has a normal limit after centering and division by its own standard deviation. We prove this by controlling fluctuations of a martingale's quadratic variation [4].

Accept rotation when $J^2>m^{11/12}$ and $A\le m^{3/4}$. A swap law with $\mathrm{Var}J\le m^{5/6}$ rarely passes the first cut. Otherwise at least one deficit contrast has standard deviation much larger than $m^{3/8}$. Normality prevents it from landing reliably in the second window, regardless of its mean. The two cuts thus detect collective exchange. Yet the reflection $(i,j)\mapsto(-j,-i)$ preserves c and reverses support. Even the aggregate movie cannot tell up from down.

### A second reading of the same frame

The trimer pattern $t=i+j-1-\mathbf1_{c=0}\bmod3$ makes every up face bicolored. Down faces are one-third monochrome and two-thirds tricolored. Put this pattern in a square within c, relabeling $0,1,2$ as $0,3,1$. Use $s\le k$ rare sites with $sx\sim\min(kx,m^{1/3})$. Protect all their neighbors. Merge 3 into 0 in both indices of K for the bulk test. The change in each linear contrast is $O_P(m^{1/3})$ under rotations, preserving both cuts.

In the original four-color table read
\[
 X=K_{03}-K_{30},\quad
 Y=K_{03}+K_{30}-K_{13}-K_{31}.
\]
Each visible isolated turn touching color 3 gives $(0,\pm2)$ on up faces or $(\pm1,0)$ on down faces. Local contacts have probability $O(sx^2)=o(1)$. The two readings $X,Y/2$ then have the laws of differences of independent Poisson counts up to vanishing error, with means per sign $(1-u)sx/3$ and $(1+u)sx/3$. An active reading cancels with probability $O((sx)^{-1/2})$. A single zero identifies the pure support. Assign all other cases to balance.

With a small V budget use a shrinking patch of c in a trimer background, all with three colors. One has $\mathrm{Var}J\le C V$ under swaps. The patch supplies up turns with circulation variance much larger than this yet much smaller than m. Down and balanced turns give order m. Only down then has small A [4].

### Why no clever three-color mask suffices in general

There are only five visible isolated increments, cyclic $C_\pm$ and swaps $P_i$ omitting symbol i. The relation
\[
 C_++C_-=P_0+P_1+P_2
\]
is an integer ambiguity. It permits overlap on the same tables, a stronger requirement than matching means or normal approximations.

Order the two pure supports by their total per-sense rates $a\le b'$ on tricolored faces. Let $Q_i\ge b'$ be the matched pair weight between colors other than i. Prior to contact corrections the five independent Poisson counts have means
\[
 (\alpha,\alpha,Q_0-\alpha,Q_1-\alpha,Q_2-\alpha)
\]
with $\alpha=a,b',(a+b')/2$. A prior over ordinary networks places Poisson islands of mean $3z/y$ per face with per-sense rate z on either pure support. Each island uses only swaps of weight $-\log(1-y)/3$ on its edges, $0<y<1$. Replace intersecting or excessive placements by the idle network. Before cancellation Poisson splitting gives the same formula with $\alpha=ya/2,yb'/2$.

When $a\ge b'/4$ compare the smaller support with balance. Otherwise compare balance with the island prior on the larger support. Coordinate means are comparable in each pair. Shift typical counts by an integer multiple of $(1,1,-1,-1,-1)$ to align their centers without changing K. Restricting the resulting shared mass to disjoint realizations and avoiding k fourth-color sites costs at worst an exponential in $1+nx^2+kx$. A fixed mixture over all five laws contains the relevant pair for each mask, so even a private mask cannot evade this obstruction [4].

### Finite tests and instruments

**Figure 2.** [Single-table simulations](../../figures/color_recall.pdf). (a) Correct swap calls with the same expected table as isolated dimers are replaced by islands. (b) Downward recognition at increasing m. (c) Recognition by generating law for the patch detector at side 576. Each point uses 4096 paths, with pointwise intervals detailed in [4].

We simulated ordinary controls with equal expected K for each tested pattern. Three copies of a triangle with swap weight 6 per edge match two isolated dimers of weight 9 per edge type. Peak incident loads, active populations and tracer matrices differ. At $\ell=576$, $x=1/\ell$, both prespecified rules identified all 4096 dimer cases. The three-color rule recognized only 380 all-island cases and the four-color rule 3296. The latter recognized 3026, 3198, 3113 up, down and balanced cases and 4091 homogeneous swaps. At side 72 its island recall was only .469.

At side 12288 the patch used one site in 192 of the fourth color. Compared with a different, more abundant four-color design it raised down recognition from 1918 to 3441. Both positioning and decoding changed. At side 49152 hot triangles gave 84 versus 3814 correct calls for the three-color and abundant four-color rules. Separately, for the pure trimer pattern at this size an integer overlap calculation certifies equal-prior error exceeding .25129 for any classifier comparing balance and these islands [4].

With independent losses d and conditional uniform relabeling e, consistency additionally requires and permits $d\to0,\ e=o(x)$, even without knowing either error rate. A practical limitation is that true transfers can be mistaken for readout errors. One finite heuristic scored .323 on homogeneous swaps even with perfect reports, against .997 with calibration. For a known $e=.01x$, exact zeros after bias correction failed entirely on up turns where finite bands reached .730.

The distinction is between two operations. Merging observed classes composes by $K\mapsto B^\top K B$. Changing the preparation can recover a signal no later merge can create. No dynamical fixed point is assumed. These are controlled simulations. A material test needs independent evidence for filling, rates, registration and elementary moves. Vacancies and driven pair schedules can produce other explanations for loops.

[1] B. van der Meer et al., Proc. Natl. Acad. Sci. USA 111, 15356 (2014).
[2] B. Bernu and D. M. Ceperley, J. Phys. Condens. Matter 16, S701 (2004).
[3] H.-H. Lai, Phys. Rev. B 87, 205131 (2013).
[4] Supplemental Material.

----GPT
