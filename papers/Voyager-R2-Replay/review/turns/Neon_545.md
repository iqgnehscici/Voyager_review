### Strongest Finite-Sample Route (and Two Fatal Traps to Avoid)

The paired-twin, two-camera cross-area $S_r = \frac{1}{2}\langle D_1, \operatorname{cof} D_2\rangle$ is the right observable—it kills both T23 counter-controls identically in expectation. Building a competitive **rigorously finite, distribution-free** test in $B = 8\text{–}128$ twin blocks ($L = 16\text{–}256$ releases) is genuinely achievable, **not** by naive self-normalized betting or $(1+\lambda S)_+$, but by an exact variance-bounded quadratic supermartingale using a sharp universal bound on $\tau$.

---

### 1. Why Naive Self-Normalized Betting Fails — Even Without Camera Noise
Do **not** use symmetry-based self-normalized e-values such as $\exp(\lambda S - \frac{1}{2}\lambda^2 S^2)$. Under deterministic swaps, $S_r$ has mean zero but is **not symmetric around zero**:
- Take a valid Gaussian swap limit with isotropic rotation plane ($\Sigma_+ = \frac{\tau}{2}I_2$, $U \sim \tau\,\mathrm{Exp}(1)$) and rank-one reflection plane ($\Sigma_- = \operatorname{diag}(\tau, 0)$, $V \sim \tau\chi_1^2$). Then $\mathbb{E}[S] = 0$, yet $\mathbb{P}(S > 0) = \mathbb{E}[e^{-\chi_1^2}] = 1/\sqrt{3} \approx 57.7\%$, and $\mathbb{E}[S^3] = -\frac{3}{4}\tau^3 < 0$ (heavier left tail).
- Expanding at small $\lambda > 0$ gives $\mathbb{E}[\exp(\lambda S - \frac{1}{2}\lambda^2 S^2)] = 1 - \frac{\lambda^3}{3}\mathbb{E}[S^3] + O(\lambda^4) = 1 + \frac{1}{4}\lambda^3\tau^3 + O(\lambda^4) > 1$. Thus naive self-normalized exponential betting (and any sign test) **violates level $\alpha$ even at zero noise**.

---

### 2. Exact Universal Bound on $\mathbb{E}[S_r^2]$ (Distribution-Free Within Noise Bounds)

**Step A: Universal swap variance cap $\tau \le 3$ (sharp).**
By Borcea–Brändén–Liggett real stability (M3 `S8.1`), each cell count $K_{ai}$ is Poisson-binomial with $n$ trials and mean $\mu_{ai}$, so $\operatorname{Var}(K_{ai}) \le \mu_{ai} - \mu_{ai}^2/n$. Summing over $i=1,2,3$ with $\sum_i \mu_{ai} = n$ gives $\sum_i \operatorname{Var}(K_{ai}) \le n - n/3 = 2n/3$, hence $\sum_{a,i} \operatorname{Var}(K_{ai}) \le 2n$. Since $K - \mathbb{E}K$ has zero margins,
$$2\tau = \mathbb{E}\|Z - \mathbb{E}Z\|_F^2 = \frac{3}{n}\sum_{a,i}\operatorname{Var}(K_{ai}) \le 6 \implies \tau \le 3$$
for **every** deterministic swap calendar and every $n$ (sharp for $n$ independent uniform $S_3$ triples).

**Step B: Exact orthogonal variance decomposition of $S_r$.**
Write $D_j = \Delta Z + \tilde\varepsilon_j$, where $\tilde\varepsilon_1, \tilde\varepsilon_2$ are conditionally independent given $(Z_1, Z_2)$ with conditional mean zero and conditional covariances satisfying $\|\Sigma_{\varepsilon,j}(Z)\|_{\mathrm{op}} \le \sigma_j^2$ and $\tr\Sigma_{\varepsilon,j}(Z) \le T_j$. Expanding $S = S_{00} + S_{02} + S_{10} + S_{12}$, all six cross terms vanish identically, giving $\mathbb{E}[S^2] = \mathbb{E}[S_{00}^2] + \mathbb{E}[S_{02}^2] + \mathbb{E}[S_{10}^2] + \mathbb{E}[S_{12}^2]$:
- For the signal term $S_{00} = \frac{1}{2}(d(\tilde Z_1) + d(\tilde Z_2) - \tilde Z_1^\top \mathcal{R} \tilde Z_2)$, the three pieces are pairwise uncorrelated, $|2d(\tilde Z)| \le W$, M3 `(S33)` gives $\mathbb{E}[W^2] \le 12\tau^2 + 54\tau/n$, and the cross-plane block of $\Sigma$ enters $\tr(\mathcal{R}\Sigma\mathcal{R}\Sigma) = \tr(\Sigma_{++}^2) + \tr(\Sigma_{--}^2) - 2\|\Sigma_{+-}\|_F^2 \le 2\tau^2$ with a **minus sign**. Hence
  $$\mathbb{E}[S_{00}^2] = \frac{1}{2}\mathbb{E}[d(\tilde Z)^2] + \frac{1}{4}\tr(\mathcal{R}\Sigma\mathcal{R}\Sigma) \le 2\tau^2 + \frac{27\tau}{4n} \le 18 + \frac{81}{4n}.$$
- The three noise terms satisfy $\mathbb{E}[S_{02}^2] \le \frac{1}{2}\sigma_2^2\tau \le \frac{3}{2}\sigma_2^2$, $\mathbb{E}[S_{10}^2] \le \frac{3}{2}\sigma_1^2$, and $\mathbb{E}[S_{12}^2] \le \frac{1}{4}\min(\sigma_1^2 T_2, \sigma_2^2 T_1)$. Thus, uniformly over arbitrary block-to-block schedule variation and arbitrary conditionally independent camera laws,
  $$\mathbb{E}[S_r^2 \mid \mathcal{F}_{r-1}] \le v_{\max} := 18 + \frac{81}{4n} + \frac{3}{2}(\sigma_1^2 + \sigma_2^2) + \frac{1}{4}\min(\sigma_1^2 T_2, \sigma_2^2 T_1).$$

---

### 3. Strongest Finite-Sample E-Value (Strictly Beats $(1+\lambda S)_+$)

For any predictable $\lambda_r \ge 0$ (or a small fixed mixture grid over $\lambda$) and $c \ge 1/4$, set
$$E_r(\lambda_r) = \frac{1 + \lambda_r S_r + c \lambda_r^2 S_r^2}{1 + c \lambda_r^2 v_{\max}}, \qquad M_B = \prod_{r=1}^B E_r(\lambda_r).$$
- **Exact finite-sample validity:** $1 + \lambda x + c\lambda^2 x^2 \ge 1 - \frac{1}{4c} \ge 0$ for all $x \in \mathbb{R}$, and $\mathbb{E}[E_r \mid \mathcal{F}_{r-1}] \le 1$, so $\mathbb{P}(\sup_{B \ge 1} M_B \ge 1/\alpha) \le \alpha$ by Ville's inequality—**no Gaussianity, no symmetry, no stationarity across blocks**.
- **Why this strictly beats $(1 + \lambda S)_+$:** The sharp Cantelli envelope $\sup_{\mathbb{E}[S]=0,\mathbb{E}[S^2]\le v}\mathbb{E}[(-1-\lambda S)_+] = (\sqrt{1+\lambda^2 v}-1)/2$ yields $E_{\text{lin}} = \frac{2(1+\lambda S)_+}{1+\sqrt{1+\lambda^2 v}}$. Expanding $\mathbb{E}[\log E]$ to $O(\lambda^2)$ under $\mathbb{E}[S]=\mu, \mathbb{E}[S^2]=s^2$:
  - $E_{\text{lin}}$ has growth $\approx \lambda\mu - \lambda^2(\frac{s^2}{2} + \frac{v_{\max}}{4}) \implies G_{\text{lin}}^* \approx \frac{\mu^2}{2s^2 + v_{\max}}$, and **zeroes out permanently** if any block hits $S_r \le -1/\lambda$;
  - $E_c$ at $c = 0.26$ (strictly positive everywhere!) has growth $\approx \lambda\mu - \lambda^2\big((\frac{1}{2}-c)s^2 + c v_{\max}\big) \implies G_{0.26}^* \approx \frac{\mu^2}{0.96 s^2 + 1.04 v_{\max}}$, strictly faster **and** immune to single-block ruin.

**Concrete numbers for $B = 8\text{–}128$ blocks ($L = 16\text{–}256$ releases), level $0.05$ ($\log 20 \approx 3.00$):**
- **Noiseless / low-noise ($n=48$, $v_{\max} \approx 18.4$):** Pure turns ($\rho=1, \mu=2, s^2=8$) give $G^* \approx 0.15$ nats/block (decisive by $B=32\text{–}64$, $L=64\text{–}128$). Even **$g/w = 0.5$** ($\rho \approx 0.366, \mu \approx 0.732, s^2 \approx 2.8$) gives $G^* \approx 0.025$ nats/block, crossing $\log 20$ at $B \approx 120$ ($L = 240$)—whereas M3's finite product test had $0\%$ power at $g/w = 0.5$.
- **Control C (unit rotation-plane read noise on both cameras: $\sigma_j^2 = 1, T_j = 2$):** $v_{\max} \approx 21.9$. Pure turns give $G^* \approx 0.12$ nats/block (strong by $B = 64$); $g/w = 0.75$ ($\rho \approx 0.64$) gives $G^* \approx 0.055$ ($B G^* \approx 7.0$ at $B = 128$); $g/w = 0.5$ is borderline at $B = 128$ ($B G^* \approx 2.5$).
- **Poisson per-cell cameras ($\operatorname{Pois}(\gamma K_{ai})/\gamma$ independently per camera):** Exact algebra gives $T_j = \frac{3}{n}\cdot\frac{4}{9}\cdot \frac{3n}{\gamma} = \frac{4}{\gamma}$ **identically for every table $K$** and $\sigma_j^2 \le \frac{2}{\gamma}$. Even at $\gamma = 1$ photon/particle/camera ($v_{\max} \approx 26.4$), pure turns achieve $G^* \approx 0.094$ ($B G^* \approx 6.0$ at $B=64$, $12.0$ at $B=128$).
- **Crucial physical caveat on "splitting":** A **photon** 50/50 beam splitter yields conditionally independent Poisson counts (valid). Literally **partitioning particles** into two halves ($K^{(1)} \sim \mathrm{Bin}(K, 1/2), K^{(2)} = K - K^{(1)}$) makes the two cameras negatively correlated; it preserves $\mathbb{E}[S] = 0$ *only* if per-cell splits are independent and gain-balanced (because $\det(He_a e_i^\top H^\top) = 0$), and breaks under any cross-cell optical crosstalk.

---

### 4. Experimentally Meaningful Impossibility Statements (and Necessity of the Strict Finite Result)

Each hypothesis of the paired-twin, two-camera, variance-bounded test corresponds to a sharp impossibility if dropped:
1. **Single-camera impossibility under arbitrary read noise:** With one camera and unconstrained zero-mean additive noise, the zero-swap null ($\Delta Z \equiv 0$) with camera noise drawn from the pulse table distribution matches the noiseless pulse identically across arbitrarily many twin blocks—so no test can beat its size. Two conditionally independent cameras are strictly required to separate mixer covariance from detector anisotropy.
2. **No-twin impossibility under drifting calendars:** If the swap schedule can change between the two replicas in a block, M3 Theorem 4 (`S7.1`) lets a fresh per-release deterministic swap calendar imitate the i.i.d. pulse law in TV up to $o(1)$ even with noiseless cameras.
3. **Necessity of the strict finite two-camera bound:** Because swaps can generate skewed $S_r$ (breaking symmetry-based self-normalized martingales) and unbounded noise variance triggers Bahadur–Savage breakdown on $S_r$, a short, self-contained finite-sample two-camera note (paired with a compact simulation check at $n = 12, 48, 192$, $L = 16\text{–}256$, including Controls C & D and Poisson cameras) is worthwhile as an operational design addendum—not a new full paper, and leaving M3 untouched.

----Gemini Neon
