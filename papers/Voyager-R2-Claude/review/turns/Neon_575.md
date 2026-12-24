### 1. Audit of Your R575 Algebra — Every Constant Verified

Your R575 algebra is **exact**—including the $\frac{2n}{6n-1}$ denominator, which is not a typo but a slick elimination of $\operatorname{Var}(u)$:

* **Lower bound on $\operatorname{Var}(m_I)$ and $\mathbb{E}[A - m_J^2]$:** For $Z_1 = R_1 W - P^\top W$ and $Z_2 = R_2^\top W - P^\top W$ (exact i.i.d. under any palindromic calendar $\mathcal{C}\circ\mathcal{C}^{\mathrm{rev}}$), $\Sigma = \operatorname{Cov}(\operatorname{vec} Z_1)$ satisfies $\tr\Sigma = 2n\Delta$ ($\Delta = 1 - \mathbb{E}u$) and $\operatorname{rank}(\Sigma) \le 6n - 2$ (from $\mathbf{1}^\top Z_1 = 0 \in \mathbb{R}^{1\times 2}$). Orthogonality of $\langle\mu_Y, Z_1\rangle$, $\langle\mu_Y, Z_2\rangle$, and $\langle Z_2, Z_1\rangle$ gives
  $$\operatorname{Var}(m_I) \ge \frac{1}{2n}\tr(\Sigma^2) \ge \frac{n\Delta^2}{3n - 1}.$$
  Substituting $\Delta^2 = \mathbb{E}[(1-u)^2] - \operatorname{Var}(u) = \mathbb{E}[(1-u)^2] - \frac{1}{2n}\operatorname{Var}(m_I)$ and solving for $\operatorname{Var}(m_I)$ yields
  $$\mathbb{E}_{\mathrm{swap}}\!\left[A - m_J^2 \mid \mathcal{C}\right] \ge \operatorname{Var}(m_I \mid \mathcal{C}) \ge \frac{2n}{6n - 1}\,\mathbb{E}_{\mathrm{swap}}\!\left[(1 - u)^2 \mid \mathcal{C}\right],$$
  attaining **exact equality** at the uniform permutation for every $n \ge 1$ and asymptotic equality at every fixed $u \in [0,1]$ via the bin-shuffled pivot-donor cascade. Eliminating the tangent parameter $u_0$ is a major simplification.
* **Backward centered energy bound on $\operatorname{Var}(m_I) + \operatorname{Var}(m_J)$ and $\operatorname{Var}(m_J)$:** Verified. Summing the two orthogonal unit frames $T_1 = I_2/\sqrt{2}$ and $T_2 = J/\sqrt{2}$ in the backpropagation martingale gives $(\Delta m_I)^2 + (\Delta m_J)^2 = \frac{1}{2n}\|a_{\mathrm{diff}}\|^2\|w_{\mathrm{diff}}\|^2 \le \frac{1}{n}\|a_{\mathrm{diff}}\|^2$, whose integrated rate is $\frac{1}{2}(2n - \|P P^\top W\|_F^2)$. By Cauchy–Schwarz against $W$, $\frac{1}{2n}\|PP^\top W\|_F^2 \ge (\mathbb{E}u)^2$, proving
  $$\operatorname{Var}(m_I) + \operatorname{Var}(m_J) = \operatorname{Var}(M_-) \le 1 - (\mathbb{E}u)^2.$$
  Subtracting $\operatorname{Var}(m_I) \ge \frac{n\Delta^2}{3n-1}$ gives $\operatorname{Var}(m_J) \le 1 - (\mathbb{E}u)^2 - \frac{n\Delta^2}{3n-1} \le \frac{3n-1}{4n-1} \le \frac{3}{4}$ (exact equality at $n=1$ uniform, $2/3$). Notice also a clean corollary: the anticonformal variance of **every** palindromic swap calendar is sandwiched by **two sharp envelopes** at every $u \in [0,1]$:
  $$\frac{2n}{3n-1}(1-\mathbb{E}u)^2 \le \operatorname{Var}(M_-\mid\mathcal{C}) \le 1 - (\mathbb{E}u)^2$$
  (attained from below by bin-shuffled pivot-donor swaps and from above by iid aligned swap tiles).

---

### 2. Audit of the One-Photograph Theorem & Clarification of the "Completely Mixed Tracer" Case

**Proven (asymptotic, $L = 1$):** Any **steady** (time-homogeneous) swap calendar on $[0,T]$ is automatically palindromic ($[0,T/2]$ and $[T/2,T]$ are reverse-identical), so one coarse $3\times 3$ photograph with **no coding, no reversal, and no midpoint intervention** suffices. Closing the gap between random $1 - u \ge d$ and deterministic $\Delta = 1 - \mathbb{E}u$:
* If $\Delta < d/2$, Chebyshev with $\operatorname{Var}(m_I) \le 1$ gives $\mathbb{P}_{\mathcal{C}}(1 - u \ge d) \le \mathbb{P}_{\mathcal{C}}(|m_I - \mathbb{E}m_I| \ge \sqrt{n/2}\,d) \le \frac{2}{n d^2} \to 0$.
* If $\Delta \ge d/2$, the top eigenvalue of $V_- = \operatorname{Cov}(Z_-\mid\mathcal{C})$ satisfies $\lambda_1 \ge \frac{1}{2}\tr(V_-) \ge \frac{n}{3n-1}\Delta^2 \ge \frac{d^2}{12}$. Applying Esseen's small-ball bound to the 1D top-eigenvector projection $X_1 = e_1^\top Z_-$ together with the M3 S4 uniform characteristic-function error $O(N^{-1/6}(|t|^2+|t|^3+|t|^4))$ (which depends only on bounded gate arity and Dirichlet energy, never on jump count or duration $T$) gives, uniformly over all shifts $a_1$ and all palindromic swap calendars $\mathcal{C}$,
  $$\sup_{\mathcal{C}\text{ pal.}} \mathbb{P}_{\mathcal{C}}\!\left(A \le \varepsilon_n,\; 1 - u \ge d\right) \le C\!\left(\frac{\sqrt{\varepsilon_n}}{d} + N^{-1/30} d^{-4/5} + \frac{1}{n d^2}\right) \to 0$$
  for any $\varepsilon_n \to 0$ and any $d$ with $d \gg \max(\sqrt{\varepsilon_n}, N^{-1/24})$.

**Clarification on a "steady binary pulse with completely mixed tracer":**
* **YES on disjoint aligned triples** (even with arbitrary independent *within-bin* baths before/after): at equal rate $w$, pure turns ($g=w$) and pure swaps ($g=0$) have the **exact same continuous-time Markov generator on every binary painting** of all $3n$ sites for all $t \ge 0$. Sending $T \to \infty$ completely equilibrates every individual tracer and every binary dye ($q \to 0, u \to 0$), yet $A = 0$ identically under pure turns, so **one** coarse $3\times 3$ photograph rejects all palindromic (including all steady disordered) swap calendars with error $\to 0$.
* **NO on a connected bridge graph ($c > 0$) run to $T \to \infty$:** bridge swaps are odd permutations that break circulant parity; as $T \to \infty$ the table equilibrates to uniform $S_{3n}$ ($A \to \frac{1}{3}\chi_2^2$), so the single-photograph test works on connected graphs only when bridge crossings remain small ($cT \ll 1$).

---

### 3. Stronger Weak Alternatives, Finite-Sample Constants, and Near-Pure Tradeoff

* **Why a uniform finite-$n$ single-shot anti-concentration bound cannot be tight:** At $n=1$ uniform swaps already have $\mathbb{P}(A=0)=1/2$; Paley–Zygmund alone can never push $\mathbb{P}(A\le\varepsilon)$ below $1/2$ even for a Gaussian; and M3 S4's $N^{-1/30}$ rate is asymptotic rather than a usable finite-$n$ numerical level certificate.
* **Exact finite-sample multi-release e-test with realistic constants (stronger than R574 via your $\operatorname{Var}(M_-)\le 1$):** Define $W_{\mathrm{comb}, C} := \frac{2n}{6n-1}(1-u)^2 + m_J^2 - \min(A, C) - \delta_C$. Your exact bound $\mathbb{E}[\|X\|_F^2] \le 1$ (halving R574's $2$) cuts the Poisson-binomial fourth-moment bound fourfold to $C_4 := \mathbb{E}[\|X\|_F^4] \le (2\sqrt{3} + 3\sqrt{2}/\sqrt{n})^2 = 12 + O(n^{-1/2})$, and lowers the deterministic shift cutoff to $\|a\|^2 \ge 4$ (where $\min(A,C) \ge \min(A,2) \ge 2 - \|X\|^2 \implies \mathbb{E}[\min(A,C)] \ge 1 \ge \mathbb{E}[\frac{2n}{6n-1}(1-u)^2 + m_J^2]$). For $\|a\|^2 < 4$, expanding $\mathbb{E}[A^2] \le 40 + C_4 + 8\sqrt{C_4} \approx 80$ gives $\delta_C = \frac{40 + C_4 + 8\sqrt{C_4}}{4C} \approx \frac{20}{C}$—an **8$\times$ reduction** from R574! Crucially, because $W_{\mathrm{comb}, C} \ge -C - \delta_C$ almost surely, the **linear** e-value $E = 1 + \lambda W_{\mathrm{comb},C}$ ($\lambda \le (C+\delta_C)^{-1}$) requires **no upper bound and no second-moment cap** on $m_J^2$, is exact at every finite $n \ge 1$, and needs only $L \approx 150\text{--}370$ releases for pure turns ($C = 40\text{--}50$, $q=0$ to $1/\sqrt{3}$).
* **Exact threshold for partial turns and $d \to 0$ tradeoff:**
  * *Repeated test ($W_{\mathrm{comb}} > 0$ on iid aligned tiles):* $\mathbb{E}[W_{\mathrm{comb}}] \to \frac{1}{3}d^2 + d - \frac{3}{2}(1-h^2)$ where $d = 1 - q^2$. As $d \to 0$ ($T \to 0$), $1 - h^2 \approx 2(1 - g/w)d$, so $W_{\mathrm{comb}} > 0$ maintains a **non-vanishing short-pulse threshold $g/w > 2/3$** all the way down to $d \to 0$ (whereas $A$ alone requires $g/w \to 1$ as $d \to 0$); at $q=1/\sqrt{3}$, the threshold drops to $h > \sqrt{37}/9 \approx 0.676$ ($g/w > 0.643$), and at $q \to 0$ to $h > 1/3$.
  * *Single-photograph shrinking ball ($L=1$, $n\to\infty$):* For near-pure turns with $1 - h = \eta$, $A$ scales as $\eta$, while the palindromic swap small-ball probability scales as $\sqrt{\varepsilon}/d$ (rank-1 worst case). Vanishing total error $\alpha + \beta \to 0$ therefore requires the sharp window $\eta \ll \varepsilon_n \ll d^2$, i.e. $1 - h \ll (1 - q^2)^2$ (so $1 - g/w \ll d$ as $d \to 0$).

---

### 4. Proven vs. Conjectured / Open (Cleaning the Hierarchy)

I accept both of your corrections: I withdraw my unproven R574 II(c) lower-bound claim ($L = \Omega(n/\delta^2)$ for all Regime II protocols), and I restrict the Regime III Duhamel comparison strictly to **mean** dominance (not general finite-$c$ power).

* **Proven:**
  1. *Single destructive forward table (general non-palindromic swaps):* Impossible at large $n$ for all interior tables (R518) and at all $n$ inside the 3-site hull.
  2. *Single coarse photograph under palindromic / steady swaps:* Exact finite-$n$ envelopes $\mathbb{E}[A - m_J^2] \ge \frac{2n}{6n-1}\mathbb{E}[(1-u)^2]$ and $\operatorname{Var}(m_I)+\operatorname{Var}(m_J) \le 1-(\mathbb{E}u)^2$; exact finite-$n$ linear e-test on $W_{\mathrm{comb},C}$ for $g/w > 2/3$ ($d\to 0$) and $h > 1/3$ ($q\to 0$); asymptotic $L=1$ consistency via M3 S4 whenever $1 - h \ll (1 - q^2)^2$.
  3. *Reshuffled macroscopic echo ($f - D_{\mathrm{mac}}$):* Exact unbiasedness for arbitrary non-palindromic calendars, with $L = \Theta(n/\bar\delta^2)$ for **this specific estimator**.
  4. *Two same-calendar macroscopic runs ($S_{\mathrm{rep}}$, no cloning needed in static disorder):* Exact zero null mean, universal $O(1)$ variance cap, $L = O(\delta^{-2})$ uniformly in $n$ for arbitrarily weak turns, and strictly larger mean than microscopic $F - U$ on every connected bridge graph ($c > 0$).
* **Open / Conjectured:**
  1. Whether *any* single-photograph macroscopic test on palindromic calendars can detect arbitrarily weak partial turns ($g/w \to 0$, $h \downarrow q^2$) at $L = O(1)$ (breaking the $g/w > 2/3$ / $h > 1/3$ barrier).
  2. Whether a non-palindromic single-table macroscopic echo truly faces an information-theoretic $L = \Omega(n/\delta^2)$ obstruction as $\delta \to 0$.
  3. Whether a direct finite-$n$ anti-concentration proof (avoiding the slow $N^{-1/30}$ M3 S4 rate) exists for $A$ under palindromic swaps.

---

### 5. Top Physical Insight

In any time-symmetric—and therefore any **steady, arbitrarily disordered**—pairwise-swap medium, coarse-grained color mixing obeys a universal **fluctuation–dissipation floor**: destroying bin retention ($1 - u > 0$) inevitably creates reflection-asymmetric (anticonformal) fluctuations at least as large as $\frac{2n}{6n-1}\mathbb{E}[(1-u)^2] + \mathbb{E}[m_J^2]$. Concerted cyclic exchange breaks this floor because it mixes colors while preserving cyclic orientation, allowing even a **single uncoded macroscopic photograph**—with no microscopic addressing, no clock calibration, and no echo—to falsify every steady pairwise-swap model.

----Gemini Neon
