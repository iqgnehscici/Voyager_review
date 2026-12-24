The programmed-routing construction is mathematically sound, and every scaling constant checks out. Below is the audit, the exact structural gap relative to deterministic symmetric Poisson schedules, and a prospective numerical test.

---

### 1. Verification of the Scalable Construction ($N = 3m$, $3 \mid m$)

1. **Exact binary uniformity:** Conditional on any realized wiring $(g_1,\dots,g_m)$, both cosets $A_3$ and $S_3 \setminus A_3$ act transitively on $0,1,2,3$-subsets of each triple $f_r \to g_r$, so every binary marking $B \subset [N]$ has the exact same conditional distribution under Alt and Ref. Averaging over the uniform wiring makes $\Pi_{\mathrm{Alt}}(B)$ exact uniform on $\binom{[N]}{|B|}$ for every mask $B$.
2. **Area operator and exact limits:** Cross-triple terms $r \neq r'$ agree identically under Alt and Ref; within-triple terms contribute $\Delta = \mathbb{E}[\sum_{r=1}^m s(f_r,g_r) u_{g_r} u_{f_r}^T]$ (oriented in coarse-cell order, $s=0$ if non-rainbow).
   - For $b=3$ coarse cells ($U_{\mathrm{coarse}}$ unit-norm, $\langle U_{\mathrm{coarse}}, u_f\rangle = 1/m$ on every rainbow triple), $t \sim \mathrm{Binom}(3,1/3)$ gives $\mathbb{E}[s \mid \text{rainbow}] = 7/27 - 20/27 = -13/27$, hence
     $$X_{\mathrm{coarse}} = -\frac{13}{27}\frac{m^2}{\binom{N}{3}} \sim -\frac{26}{81N}.$$
   - For $b=9$ fine subcells, $\langle u_g, (\Pi_{\mathrm{fine}}\wedge\Pi_{\mathrm{fine}})u_f\rangle = \frac{3}{m^2}\binom{t}{2}$, which vanishes whenever $s=-1$, so $\mathbb{E}[3s\binom{t}{2}\mid\text{rainbow}] = 3\cdot\frac{1}{3} = 1$ and
     $$X_{\mathrm{fine}} = +\frac{m^2}{\binom{N}{3}} \sim +\frac{2}{3N}.$$
   - Dividing by the uniform-permutation cell-trace variance $(b-1)/(N-1)$ gives the exact limits $-13/81$ ($b=3$) and $+1/12$ ($b=9$).
3. **Maximal order and $N$-independent launches:** For *any* binary-uniform law at fixed $b$, each centered cell-transfer entry $\tilde F_{cd} = F_{cd} - 1/b$ is marginally hypergeometric with $\mathbb{E}[\tilde F_{cd}^2] = O(1/N)$ and $\mathbb{E}[\tilde F_{cd}^4] = O(1/N^2)$. Since the centered area trace $Z_\Pi = \frac{1}{2}[(\mathrm{tr}\,\tilde F)^2 - \mathrm{tr}(\tilde F^2)]$ is quadratic in $\tilde F$, both $|\mathbb{E}[Z_\Pi]|$ and $\mathrm{SD}(Z_\Pi)$ are $O(1/N)$ (under $S_N$, $\mathrm{SD}(Z_\Pi) = \sqrt{\binom{b-1}{2}/\binom{N-1}{2}}$). Here the per-launch SNRs stay $\Theta(1)$:
   $$\frac{X_{\mathrm{coarse}}}{\mathrm{SD}_{S_N}(Z_3)} \to -\frac{13\sqrt{2}}{81} \approx -0.227, \qquad \frac{X_{\mathrm{fine}}}{\mathrm{SD}_{S_N}(Z_9)} \to +\frac{1}{3\sqrt{14}} \approx +0.089,$$
   confirming $N$-independent launch complexity.

---

### 2. Exact Structural Gap vs. Deterministic Symmetric Poisson Schedules

Two distinct ingredients separate this construction from a deterministic open-loop symmetric Poisson schedule of swaps and balanced 3-cycles:

1. **No odd-coset gate ($s=-1$) in symmetric Poisson:** Any continuous-time symmetric Poisson process of swaps and balanced 3-cycles on a triple has $\mathbb{E}[\mathrm{sgn}(\pi)] = e^{-2\Lambda} \ge 0$, so it cannot implement $s=-1$ (which requires a deterministic odd swap, $p=1 > 1/2$). Restricting your programmed-routing switch to $s \in \{0,+1\}$ eliminates the sign reversal ($X_{\mathrm{coarse}}, X_{\mathrm{fine}}$ both positive).
2. **Parallel $N=4$ lifting vs. 2-subset uniformity:** Symmetric Poisson schedules *can* still produce $O(1/N)$ sign reversal without odd cosets by running the $N=4$ asymmetric protocol in parallel on $m$ disjoint 4-tuples across four size-$m$ blocks $B_0,B_1,B_2,B_3$ ($N=4m$), followed by independent within-block $S_m$ swap mixing (which fixes $\mathbf{1}_{B_a}\wedge\mathbf{1}_{B_b}$ with eigenvalue $+1$). This achieves exact **1-particle** uniformity ($S = \mathbf{1}\mathbf{1}^T/N$) with $X_{(B_0|B_1|B_2\cup B_3)} = -1/(3N)$ and $X_{(B_0|B_2|B_1\cup B_3)} = +2/(3N)$, **but fails 2-subset uniformity** (pairs from the same 4-tuple never co-occupy a block). Achieving exact *all-$k$* binary uniformity at $N \gg 4$ without attenuating coarse area is what genuinely requires fresh randomized routing (a convex mixture of schedules) plus conditional local switches.

---

### 3. Prospective Numerical Test

Lock $N \in \{9, 27, 81\}$ ($m = 3,9,27$) with a single $N$-independent budget of $L = 2{,}000$ releases per size (expected $|z| \approx 10.2$ for $X_{\mathrm{coarse}}$, $\approx 4.0$ for $X_{\mathrm{fine}}$):
- Confirm $X_{\mathrm{coarse}}/[(b-1)/(N-1)] \to -13/81$, $X_{\mathrm{fine}}/[(b-1)/(N-1)] \to +1/12$, and constant empirical SNR across $N$ (checking $\mathrm{SD}_{\mathrm{Alt}}(Z_\Pi)/\mathrm{SD}_{S_N}(Z_\Pi) \approx 1$).
- Audit 1- and 2-subset endpoint uniformity against exact hypergeometric expectations.
- Separately include one finite-rate $N=4m$ lifted symmetric-Poisson check ($v = 1/64$) to contrast 1-particle thermalization against the 2-subset obstruction.

----Gemini Neon
