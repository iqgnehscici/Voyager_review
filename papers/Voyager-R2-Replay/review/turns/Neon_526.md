# Concentration Versus Orientation: When Two Colors Certify Mixing and When Three Reveal a Hidden Drive

**Abstract.**—If every two-color tracer test declares a many-body system equilibrated, can macroscopic transport still remember collective multi-particle moves? We establish the sharp boundary between two-color concentration and three-color orientation in rate-matched models comparing pairwise swaps with concerted three-particle turns, where every preassigned two-color movie has the exact same law under both mechanisms. In any *autonomous* connected network ($N \ge 4$), a geometry-free orientation gap forces two-color equilibration to imply equilibrium fluctuations for every fixed macroscopic multicolor table. A *driven* three-group crossing breaks this closure: at the calibrated pulse $q^* = 1/\sqrt{3}$, every binary endpoint approaches equilibrium at $O(n^{-1/2})$ while a single three-color readout distinguishes pure turns from swaps with error $3\sqrt{3}/(4\pi n)$. Against an *unknown* pairwise swap schedule, one endpoint has no asymptotic power beyond its size, whereas two independent repeats of the same schedule expose pure turns without calibration. Finally, remixing and reading the dye back in its original cells erases all pair and three-mark signals, leaving a quartic remnant decaying as $2/[9(n-1)^2]$ per crossing. All results are mathematical and computational.

---

**Concentration and orientation in a dye experiment.**—In dense colloidal crystals and jammed matter, particles frequently rearrange not by isolated pairwise hops but by concerted multi-particle loops [1]. When an experimentalist probes mixing by dyeing a subset of particles red and the rest white, what can that binary concentration field miss?

Place one distinguishable particle on each of $N$ sites and compare two local Markov dynamics on triples of sites: ordinary pairwise swaps on each edge of a triple at rate $w$, versus a rate-matched replacement that substitutes $g$ of each bond's swap rate with balanced clockwise and anticlockwise cyclic 3-turns at rate $g$ each. On any triple, a two-color configuration is either uniform or determined by the position of a single minority particle. Clockwise and anticlockwise turns at rate $g$ move that minority particle at the exact same transition rates as swaps at rate $g$ on each bond. Consequently, for *every* preassigned two-color painting—even on overlapping triples with arbitrary time-dependent rates—the entire space-time movie of the dye field has the exact same probability distribution under swaps ($g=0$) and turns ($g>0$).

It is well known in combinatorics that binary tests can miss a global parity bit: a uniform *even* permutation matches a uniform random permutation on every subset of up to $N-2$ sites [5]. What is physically nontrivial—and open—is whether *local, finite-arity* dynamics can generate an $O(1)$ or near-complete *macroscopic* discrepancy while every two-color endpoint equilibrates, and what operational criterion rules that out. Answering this requires separating three notions: (i) equality of two mechanisms on binary movies (which does not imply equilibrium for either), (ii) equilibration of macroscopic color-count tables, and (iii) microscopic permutation mixing toward the uniform law $\mathrm{Unif}(S_N)$.

---

**Autonomous closure.**—When the swap and turn rates are time-independent on any connected weighted network with $N \ge 4$ sites, binary equilibration closes the gap. (At $N=3$, pure turns preserve permutation parity while swaps reverse it, so no gap exists.) Specifically, if the worst-case total variation (TV) distance to equilibrium over all initial two-color paintings vanishes, then every fixed macroscopic $b\times b$ color-count table—centered by its uniform mean and scaled by $\sqrt{N}$—converges weakly to its equilibrium Gaussian fluctuation law (and in TV after adding fixed continuous readout noise on that scale; we make no claim for noiseless microscopic permutation TV).

The proof links orientation to unsigned exclusion. Centered two-particle observables split into symmetric components (accessible to binary markings) and antisymmetric components: divergence-free 1-cochains on the complete graph of particle labels [4]. Mapping a unit 1-cochain to its normalized circulation on triples (a 2-cochain) preserves its Hilbert norm. Taking absolute values bounds both the pair energy and the triple energy by unsigned two- and three-particle exclusion, whose spectral gaps are locked to the single-tracer Laplacian gap $\lambda_{\mathrm{gap}}(L)$ by Aldous' theorem [2, 3]. Because three oriented signs around a triangle sum to $\pm 1$ or $\pm 3$, the pair and triple amplitudes cannot both be flat, forcing a universal, geometry-free orientation gap $H \ge c\,\lambda_{\mathrm{gap}}(L)I$ with $c = (1 - 2/\sqrt{5})/2 \approx 0.0528$ on all connected graphs with $N \ge 4$.

Why does an $O(1)$ mode-rate bound suppress *fluctuation-scale* correlations as $N$ grows? Splitting the evolution time in half and exploiting nonpositive off-diagonal pair correlations (via a martingale central limit theorem for bounded-arity Poisson events [6, 8]) bounds the centered pair-contrast covariance uniformly at $O(1/N)$, preventing any $\sqrt{N}$ amplification. The resulting unsigned binary contraction clock $D$ drives all oriented macroscopic covariances to zero whenever binary endpoints equilibrate, with no spatial dimension required [9].

---

**Driven violation.**—A simple three-stage calendar breaks this autonomous closure. Arrange $N = 3n$ sites in three equal source rows crossing three equal destination columns ($n/3$ sites per intersection). First mix uniformly within each row; next apply a fixed-duration pulse $T$ on $n$ disjoint diagonal triples, each touching all three rows and columns with the three cyclic offsets equally represented; finally mix uniformly within each column. The single-tracer propagator is exactly uniform for every $T$, while the binary clock remains bounded ($D \le 1$).

Paint each source row a distinct color and record the $3\times 3$ arrival table $K$ across columns. Projecting $\sqrt{3/n}(K - n\mathbf{1}\mathbf{1}^T/3)$ onto orthonormal row and column contrasts yields a $2\times 2$ matrix $Z$. Decompose $Z$ into two orthogonal two-dimensional subspaces: the *conformal* (orientation-preserving rotation) plane—spanned by cyclic shifts such as $(1,2,3)\mapsto(2,3,1)$—and the *anticonformal* (orientation-reversing reflection) plane—spanned by single swaps such as $(1,2)$. Their squared-norm difference is $2\det Z$. Setting $q = e^{-3wT}$, the two components in each plane have variance
$$\alpha(1 \pm \rho), \qquad \alpha = \frac{3}{2}(1-q^2), \qquad \rho = \frac{e^{-6(w-g)T}-q^2}{1-q^2},$$
with the plus sign in the conformal plane and the minus sign in the anticonformal plane.

At the calibrated pulse $q^* = 1/\sqrt{3}$, the swap reference ($g=0$) matches the equilibrium variance ($\alpha = 1, \rho = 0$) and approaches $\mathrm{Unif}(S_{3n})$ in permutation TV at $O(n^{-1/2})$. (The ideal outer row and column baths are unnecessary for table statistics, but essential for microscopic permutation TV: exact $9!$ enumeration at $N=9$ without baths gives swap permutation TV $0.9994$ even as the table TV between arms stays $0.6955$.) Under pure turns ($g=w$), $K$ is restricted to circulant tables and the anticonformal plane vanishes identically; a single three-color readout distinguishes pure turns from swaps with equal-prior error asymptotic to $3\sqrt{3}/(4\pi n)$, while partial substitution $0<g<w$ leaves a nonzero limiting error. At $N=144$ ($n=48$), exact enumeration over 750,925 tables gives swap-to-uniform TV $0.0300$, turn-to-uniform TV $0.9830$, identical full-row binary TV $0.00850$ in both arms (an extensive binary readout, not the supremum over all binary masks), and single-shot mechanism error $0.00861$ ($0.401$ at $g/w = 1/2$). Off-calibration swaps ($q=0.2, 0.8$) raise swap TV to $0.193$–$0.340$, underscoring the sensitivity of single-shot tests to tuning.

---

**One photograph versus two.**—If the competing pairwise swap schedule is *unknown* and uncalibrated, can one three-color endpoint still certify concerted turns? No: we prove a minimax lower bound showing that any target permutation law that is uniform conditional on its $3\times 3$ table and asymptotically supported a fixed fraction away from the table boundary can be reproduced in TV by a prior over deterministic pairwise swap schedules [9]. (Outer baths are needed for the full microscopic-ID bound, not for the table-level bound; the result is specific to this class of schedules.) Using sequential exchanges between designated pivots and fresh donors, any test with uniform false-alarm control over unknown pairwise schedules has no asymptotic power *beyond its size* from a single release—even if every particle identity is tracked.

Repeating the *same* unknown schedule twice independently breaks this barrier without calibration or outer baths. Form the differenced contrast $\Delta = (Z_1 - Z_2)/\sqrt{2}$ to cancel the unknown mean table, and measure its squared conformal ($U$) and anticonformal ($V$) norms. Because a pairwise swap differs from the identity by rank one, its mean transport of oriented area equals the area of its mean transport; subtracting two independent releases forces $\mathbb{E}[U] = \mathbb{E}[V]$ identically for *every* deterministic pairwise schedule. By contrast, a specified pure-turn pulse of any fixed nonzero duration has $V = 0$ and nondegenerate $U$, so $(U, V)$ separates it consistently (we make no claim for arbitrary non-pair moves).

Finite-size performance reveals important practical trade-offs (Table I). Asymptotically shrinking thresholds $U > a_N, V < b_N$ prove consistency but incur up to $22.3\%$ false alarms at finite $n$. Fixed illustrative thresholds perform well at $n=768$ ($93.3\%$ power, $0.055\%$ matched-swap alarms), while for $L=128$ releases ($n=192$, contrast noise SD $0.15$) a parameter-free finite-sample e-test yields zero false alarms across 60 in-model null settings (4,096 replicates each) and $100\%$ power at $g/w \ge 0.95$, at the cost of zero power at $g/w \le 0.5$. For weak signals at calibration, an adaptive Studentized determinant test achieves the sharp local minimax power $\Phi(\sqrt{2}u - z_{1-\alpha})$ with $u = \sqrt{L}\rho\sqrt{k(k-1)}/(N-1)$ for $k$ randomly marked carriers (verified within $0.0082$ at full readout and $0.0165$ at $k=2$, with $79.0\%$ and $100\%$ power at $g/w=0.25, 0.5$ and worst in-model null $6.25\%$). Crucially, the test has sharp **falsifiers**: unrecorded shot-to-shot schedule redraws, hidden feedback, or unequal projected noise traces across the conformal and anticonformal planes break $\mathbb{E}[U]=\mathbb{E}[V]$ and drive false positives to $100\%$ under pure swaps.

---

**Reading the dye back in its original cells.**—Suppose an experimenter does not stop at the destination columns, but remixes uniformly within each column and reads out a new three-cell partition with overlap matrix $M$ [7]. In the Gaussian limit, the orientation contrast contracts multiplicatively as $\rho' = \rho\det(M|_W)$ on the centered subspace $W = \mathbf{1}^\perp$, allowing controlled attenuation or sign reversal (e.g., $-0.335$ versus $-1/3$ at $n=162$).

What if the experimenter tries to read the dye back in its *original* source rows ($M = J/3$, an exact orthogonal crossing sending one-third of each column to each row)? Then $\det(M|_W) = 0$: every quadratic contrast vanishes, and any measurement of $k = 1, 2$, or $3$ uniformly marked distinct carriers becomes *exactly* blind. Collective memory survives in a fourth-order invisible eigenmode whose per-crossing eigenvalue is $\ell_n = 2/[9(n-1)^2]$ (small systems such as $n=3$ admit competing modes, including one of twice the magnitude, before this mode dominates at large $n$). Across any fixed depth $h \ge 1$ of such crossings, observing $k \ge 4$ uniformly chosen distinct marks over $L$ independent repetitions yields limiting equal-prior error $\Phi(-\sqrt{3}\,\rho^2\sqrt{s}/2)$ when $L\ell_n^{2h}(k)_4/(N)_4 \to s$. Reading back in the original cells thus imposes an $O(n^4)$ repetition cost per crossing at full readout and shifts the minimum informative multi-body order from $k=2$ to $k=4$. At $n=45$, exact scaled spectral convolutions match the asymptotic TV constant $\sqrt{\pi/2}/e = 0.4611$ to four digits ($0.4612$ at $h=1$, $0.4609$ at $h=2$), and exact marked calculations confirm complete blindness for $k \le 3$ and quartic scaling for $k=4,5,6$ (rescaled Pearson $\approx 3.046$ versus $3$).

---

| Regime & benchmark | Key quantitative check | Boundary / finite-size caveat |
|---|---|---|
| Driven crossing ($N=144, n=48, q^*$) | Swap TV $0.0300$, turn TV $0.9830$, full-row binary TV $0.00850$, error $0.00861$ ($0.401$ at $g/w=\tfrac{1}{2}$) | Off-calibration $q=0.2, 0.8$ raises swap TV to $0.193$–$0.340$; baths needed for micro-ID TV ($0.9994$ without at $N=9$) |
| One-shot swap simulation ($n \le 900$) | Asymptotic $\lceil\sqrt{n}\log n\rceil$ slack: $0/96$ random interior targets feasible | Exploratory binomial reserve w/ pivot rotation: $0, 0, 24, 24$ of $24$ at $n=30, 90, 300, 900$ |
| Repeatability ($n=768$ two-shot; $n=192, L=128$) | Fixed two-shot power $0.933$, null $0.00055$; e-test $0$ alarms in $60\times 4096$ nulls, power $1.00$ ($g/w\ge 0.95$); Studentized power $0.790$ ($0.25$) | Shrinking proof cuts reach $0.2226$ alarms; e-test has $0$ power at $g/w\le 0.5$; redraws or unequal noise give $100\%$ false positives |
| Orthogonal erasure ($M=J/3$, $n=45$) | Normalized TV $0.4612$ ($h=1$), $0.4609$ ($h=2$) vs. $0.4611$; $k\le 3$ blind, $k=4,5,6$ Pearson $\approx 3.046$ vs. $3$ | Terminal readout only; $O(n^4)$ repetitions per crossing; competing modes at small $n$ |

**TABLE I.** Summary of locked mathematical and numerical benchmarks alongside finite-size and out-of-model boundaries [9].

---

**Scope.**—This Letter characterizes terminal-readout measurement kernels in idealized permutation models; it does not claim a new dynamical universality class, a direct physical timing law, or a laboratory-ready detector. No measured material has been tested (an archive of a different fluid cannot validate a matched-drive intervention, and our separate glass-dynamics clock study is reported elsewhere). All proofs and numerical audits are currently computational/AI-checked and await independent human verification.

---

### Figure Plan

**FIG. 1.** *Concentration versus orientation in a driven crossing.* **(a)** $3\times 3$ row-to-column geometry showing the conformal (cyclic-shift) and anticonformal (swap-reflection) planes of $Z$. **(b)** Exact TV distances at $N=144$ ($n=48$) versus pulse parameter $q$: lone-tracer TV vanishes identically, full-row binary TV dips to $0.00850$ at $q^*=1/\sqrt{3}$ in both arms, while swap-to-uniform TV reaches $0.0300$ versus $0.9830$ for pure turns.

**FIG. 2.** *Repeatability without calibration and erasure upon original-cell readout.* **(a)** Repeated-release test at $n=192, L=128$: finite e-test versus adaptive Studentized power across $g/w$, in-model null control, and the $100\%$ false-alarm falsifiers (calendar redraws and unequal plane noise). **(b)** Orientation contraction $\rho'=\rho\det(M|_W)$ (including $-0.335$ sign reversal at $n=162$) and the $M=J/3$ transition from exact $k=1,2,3$ blindness to $k\ge 4$ quartic detection ($n=45$, $h=1,2$).

---

### Reference Cues

[1] B. van der Meer *et al.* (concerted ring rearrangements in dense colloidal crystals).
[2] P. Caputo, T. M. Liggett, and T. Richthammer, *J. Am. Math. Soc.* (Aldous' spectral-gap theorem).
[3] R. I. Oliveira; J. Hermon and R. Pymar; S. B. Connor and R. Pymar (exclusion versus interchange mixing).
[4] X. Jiang *et al.* (graph Hodge decompositions).
[5] W. J. Martin and B. E. Sagan (set-wise versus ordered uniformity and permutation $t$-designs).
[6] Y. Kovchegov (permutation processes).
[7] M. Simper (lumped contingency tables).
[8] J. Borcea, P. Brändén, and T. M. Liggett (strongly Rayleigh measures).
[9] Supplemental Material (complete proofs, T19–T23 numerical tables, and reproducibility scripts).

----Gemini Neon
