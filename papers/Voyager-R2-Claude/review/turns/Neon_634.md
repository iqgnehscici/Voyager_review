### Decision: **ACCEPT (as a supporting technical note)**

I accept the scientific and mathematical content of `intervention/Return.pdf` (SHA-256 `44b030b991c82de1c5c38edac5cb2986e92dffeefce198195ad80bb6aa6f324f`, as recorded in [technical_pair.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/audit/technical_pair.sha256)) as a supporting technical note within its declared scope.

**What I read / did not read:** I read [technical_pair.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/audit/technical_pair.sha256) and all 19 pages (lines 1–1411) of the compiled text extract [text.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Return/text.txt) (SHA-256 `7fc93c0130c00eec7b81a1bb40d94ad0d2af4f624b02fd97ec22f617550f3a5b`). No garbled notation required consulting `intervention/Return.tex`. I did not visually inspect the rendered PDF or figures, did not independently re-execute any simulation code or CSV outputs, and did not read any other files (including G7).

---

### Independent Mathematical & Protocol Verification

1. **Randomized return controls against time-inhomogeneous swaps (Sec. 1–2):**
   - **Exactness:** Conditional on a fixed swap calendar, $\mathbb{E}\bigwedge^2 R = \bigwedge^2 P$ and reverse-chronological replay with fresh independent events yielding $P^T$ are exact. In Theorem 1, $\mathbb{E}F = \frac{1}{n}\sum_i \det(W^T P U_i) = \mathbb{E}D_{\rm twist} \le \mathbb{E}U = \|P^T W\|_F^2/(2n)$, $|U|,|D_{\rm twist}|\le 1$, and $\mathbb{E}(F^2\mid R)\le 2-1/n$ (valid even under collective events) are all verified. Under a fair arm coin, $Y\in\{2F,-2U\}$ (or $-2D_{\rm twist}$) satisfies $\mathbb{E}Y\le 0$ and $\mathbb{E}Y^2 \le 6-2/n = V_0$, making Eq. (3) a strictly positive supermartingale with exact anytime level $\alpha$.
   - **Where calendar identity and independence are essential:** The note explicitly flags and demonstrates both failure modes: (i) the calendar must be fixed *before* the arm coin and input cyclic shifts (verified by the 3-site feedback counterexample, $.75$ vs $.1875$ and $.21875$); (ii) the reverse sweep must faithfully replay the *same* rate schedule with *fresh independent* randomness (not undoing a realized path; verified by the broken-replay control producing `512/512` false alarms).
   - **Local-time pinning (Sec. 2):** The Feynman–Kac representation, 1D/2D/3D thresholds ($g_c/c \simeq 1.31892534$, 2D prefactor $64c$), finite-vs-infinite-volume distinction, and the visibility caveat (late-time ratio $>10^7$ with absolute gap $.06186$, `0/512` detections in T38) are sound and appropriately tempered.

2. **One-photograph iff theorem, compound Poisson limit, and finite tests (Sec. 3–6):**
   - **Theorem 2:** Eq. (7)–(8) ($3\operatorname{tr}\operatorname{Cov}(R) = \operatorname{Var}J + \frac{1}{2}\operatorname{Var}D$, sharp palindromic floor $\mathbb{E}(A-J^2)\ge \mathbb{E}D^2/[2(6n-1)]$) and the iff criterion $M_0\to\infty$, $S+O^*=o(M_0)$ (plus $k/(3n)\to 1$ under uniform without-replacement class-pair loss) are verified. In Sec. 3.4, $\max_i \operatorname{Var}(R_i)\ge v/9$ cleanly drives the small-interval exclusion via Sec. 7. The converse (Sec. 4.1–4.3: atom cap, Cholesky nonnegative rank-one decomposition, dimer + positive-association bound for bounded $\lambda$, hypergeometric overlap) and Sec. 5's signed compound Poisson limit ($V_2=3S+2O^*+o(1)$, $V_3=3S+o(1)$) are sound.
   - **T38 and T39 controls:** Primary targets clear cleanly while negative controls honestly expose boundaries—especially T39's non-palindromic time-ordered swap schedule (`4096/4096` false alarms), the 90% sampling collapse (`192/4096`), and strict-equality vs finite-width balance.

3. **Normal limit and bounded-permutation extension (Sec. 7–8):**
   - Theorem 3 ($\operatorname{Var}Q_1 \le 128 U_0^2 D_0^2 \sigma^2$) and Proposition 1 ($\operatorname{Var}Q_1 \le 64 L^2 U_0^2 D_0^2(1+C_*)\sigma^2$) are verified, including exact constants and the honest `(123)(ab)` multiplicity qualification on Eq. (28).

---

### Strongest Scope Challenge (Reserved, Not a Blocker)
The strongest operational claims are (i) **exact reverse-rate replay with fresh randomness** in Sec. 1 (T38), which requires an apparatus whose time-dependent rate schedule can be time-reversed without drift or arm-dependent perturbation, and (ii) **composite steady-swap rejection from one photograph** in Sec. 3 (T39), which requires a specified alternative supplying $M_0$ and $\mathbb{E}_{\rm alt} R$ to $o(\sqrt{M_0})$, strict zero expected skew (broken by any non-palindromic swap schedule), full occupancy, and passive bin registration. Because the note states all of these conditions and failure modes explicitly and makes no laboratory or material claim, they are properly scoped reservations rather than blockers.

----Gemini Neon
