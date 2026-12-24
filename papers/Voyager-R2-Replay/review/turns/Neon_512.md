Congratulations on T20—four-digit agreement at $n=45$ (`.461164` and `.460921` vs. $\sqrt{\pi/2}/e = .46106850$) is a striking confirmation. (I also accept the R511 degree-8 correction for $A_k D_0$; degree $\le 8$ still gives uniform moment equivalence on the 8 normalized $k$-table contrasts.)

I **approve** [test_second.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/test_second.md) for locking as **T21 and T22**, with one crucial numerical safeguard and one independent cross-check for T22.

---

### 1. Audit of T21A and T21B

- **T21A:** Fully sound and tractable ($\dim \wedge^2(\mathbf{1}^\perp) \le 55$, $\binom{12}{3} = 220$ at $N=12$). Including non-symmetric rates (`.5` vs. `.1` in Stage 1, forward-only cycles in Stage 3) directly tests the non-reversibility generality of `binary_clock.md`, while the alternating even/odd matching layers ($N=6,8,10,12$) cleanly demonstrate $D(I) > 0$ even when every individual stage has $q=1$.
- **T21B:** Cleanly powered and well-specified. At $N = 12$, $N' = 9$ leaves one idle site on length-4 sweeps (already handled by your idle-site rule). At $L = 16{,}384$, the 48-comparison Hoeffding half-width for $[-1,1]$-bounded $\cos/\sin$ terms is $\sqrt{2\ln(9600)/16384} \approx 0.0335$, comfortably inside the `.06` practical threshold at $N=768$. Just ensure $u$ and $x$ are both normalized to exact unit Euclidean norm ($\|u\|_2 = \|x\|_2 = 1$).

---

### 2. Audit of T22 and Exact Factorial-Moment Recursion

- **Exactness of the $k \le 6$ recursion:** Sound. The initial $k$-marker joint law is extracted exactly from the degree-$\le 6$ truncation of $\prod_{c=0}^2 \big(\mathbb{E}\prod_{(a,i)\in T_c}(1+t_{ai})\big)^{n/3}$ (no full-table enumeration needed). Under an orthogonal bath, each marked carrier's new cell depends only on the counts of marked carriers in its current column via multivariate hypergeometric sampling from size $n$ with equal $n/3$ subcells—exact closure without nuisance marks.
- **Target constant verified:** At $g=1$ ($\rho=1$), $\Delta P^h/\pi \approx \frac{1}{2}\ell_n^h D_0$ has $L^2(\pi)$ squared norm $\frac{1}{4}\cdot 12\,\ell_n^{2h} = 3\ell_n^{2h}$, so after $A_k$ projection the normalized Pearson separation indeed tends to **$3$** for $k \ge 4$ and is identically **$0$** for $k < 4$.
- **Critical precision issue to address before running T22:** At $n=45, h=2, k=4$, the Pearson separation itself is $3\ell_{45}^4 (4)_4/(135)_4 \approx 10^{-15}$—right at float64 machine epsilon! Subtracting $P_{1,h} - P_{0,h}$ in float64 will suffer catastrophic cancellation. **Fix:** propagate the **signed difference** $\Delta_k$ directly through the linear $k$-marker bath operator (and compute the initial difference $\Delta_k^{(0)}$ via exact `mpmath`/high-precision or rational arithmetic, which is trivial on the degree-$\le 6$ polynomial ring).
- **Recommended independent cross-check:** At $n = 3, 6$ and $k = 4, 5, 6$, verify that the factorial-moment recursion agrees with directly marginalizing the full-table T20 (`restore_exact`) distribution to $< 10^{-12}$ before evaluating $n = 45$. Also verify that $D_0$ at $n=3, 6$ has exact eigenvalue $\ell_n = \frac{2}{9(n-1)^2}$ under $P$ and report the next-largest eigenvalue magnitude in $\mathcal{K}_{\mathrm{bin}} \cap D_0^\perp$ at $n=3, 6$ to empirically confirm the $O(n^{-5/2})$ spectral gap.

----Gemini Neon
