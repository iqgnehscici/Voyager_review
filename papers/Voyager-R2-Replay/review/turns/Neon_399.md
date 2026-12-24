### 1. Verification of Frullani/Mellin and the finite two-exponential test

Every claim is **verified exact**, and the Frullani/Mellin argument completely removes my R398 $h\ge 2$ caveat:

- **Mellin continuation & strict $q'(1)<0$:** For $0<p<1$, $\frac{t^{p-1}}{\Gamma(p)}=\frac{\sin(\pi p)}{\pi}\int_0^\infty x^{-p}e^{-tx}\,dx$ gives $q(p)=s^{*p}\frac{\sin(\pi p)}{\pi}\int_0^\infty x^{-p}Q(s^*+x)\,dx$. Since $Q(s^*+x)=O(x^{2h_*})$ at $0^+$ and $O(x^{-2\ell-2})$ at $\infty$, analytic continuation holds on $(0,2h_*+1)$. Because $Q\ge 0$ ($\not\equiv 0$), $\mathrm{sgn}(q(p))=\mathrm{sgn}(\sin\pi p)$ on $(0,2h_*+1)$ and $q'(1)=-s^*\int_0^\infty Q(s^*+x)/x\,dx<0$ strictly for **any** $d,h$.
- **Robust two-exponential & Erlang(2) criteria:** Writing $1-\gamma k(s)=(1-\gamma k(0))+\gamma\sum_j\frac{w_j}{\lambda_j}\frac{s}{s+\lambda_j}$ shows $(1-\gamma k(s))/s$ is strictly decreasing in $s>0$. Thus for $0<s_1<s_2$ and every admissible $\gamma>0$, $\frac{1-\gamma k(s_1)}{1-\gamma k(s_2)}>\frac{s_1}{s_2}$, so the open single-tracer inequality **$s_2\alpha(s_1)^2\le s_1\alpha(s_2)^2$** guarantees $Q(s_1)<Q(s_2)$—forcing $\mathbb{E}[x(E_1+E_2)]<0$ while mean-matched $\mathrm{Exp}(s_0)$ ($s_0^{-1}=s_1^{-1}+s_2^{-1}$) stays positive, with **no exact zero and no $k(s)$ needed**. Letting $s_2\downarrow s_1=s$ yields $\frac{d}{ds}(\alpha(s)^2/s)>0\iff 2s\alpha'(s)/\alpha(s)>1$ for $\mathrm{Erlang}(2,s)$—exact.

### 2. Multi-face generalization without simultaneous zeros

For $r$ active faces ($H=A-UGU^T$), $s\mapsto s(G^{-1}-K(s))^{-1}$ is **operator-increasing** on $s>0$ (since $(G^{-1}-K(s))/s=(G^{-1}-K(0))/s+U^TA^{-1}(sI+A)^{-1}U$ is operator-decreasing). Thus for a single probe $z$, $\frac{1}{s_1}\alpha(s_1)\alpha(s_1)^T\preceq\frac{1}{s_2}\alpha(s_2)\alpha(s_2)^T$ requires $\alpha(s_1)\parallel\alpha(s_2)$, which is rigid—**but for a multi-probe trace** $\mathrm{tr}\,Y(s)=\mathrm{tr}[V(s)^T(G^{-1}-K(s))^{-1}V(s)]$ ($V(s)=U^T(sI+A)^{-1}Z$, summing $X_{B_m}$ over $r$ partitions), the purely single-tracer PSD matrix inequality
$$\frac{1}{s_1}V(s_1)V(s_1)^T\prec \frac{1}{s_2}V(s_2)V(s_2)^T$$
guarantees $\mathrm{tr}\,Y(s_1)<\mathrm{tr}\,Y(s_2)$—hence a negative $\mathrm{Exp}(s_1)+\mathrm{Exp}(s_2)$ trace response—for **every** admissible $G\succ 0$, without simultaneous zeros or $K(s)$!

### 3. Verification of the arbitrary-$h$ unweighted regular blow-up

**Verified exact:** On $N=d+2$ with twins $0,1$ in $012$ and bins $\{0,2\}|\{1\}|\text{rest}$, the odd sector has dimension $d$, $u$ and $z_{\text{odd}}\neq 0$ are orthogonal, and choosing $\hat u_i=\sqrt{|c_i|}$, $(\hat z_{\text{odd}})_i=\mathrm{sgn}(c_i)\sqrt{|c_i|}$ from the partial-fraction residues of $\prod_{j=1}^{d-2}(s-s_j)/\prod_{i=1}^d(s+\lambda_i)$ satisfies $\sum c_i=0$ (exact orthogonality), $\ell=1$, and $h=d-2$ saturated (with positive weights when $\mu_i\approx 1$). Crucially, under the **equitable** regular fiber blow-up (size $M$), the constant-on-fibers subspace is $A$-invariant, so the orthogonal fiber-oscillation part of the singleton triangle $u_{\text{single}}$ has **zero** overlap with $e^{-tA}z_{\text{lifted}}$, giving $a_{\text{blowup}}(t)=\frac{1}{M}a_{\text{base}}(Mt)$ exactly and $\ge 2h$ reversals on an unweighted regular graph! (Caveat: $|x|$ scales as $M^{-2}$ and decays exponentially in $h$, so this is a sharp existence theorem, not a lab target.)

### 4. Simple large physical realization

For a **large, practical** test of the $s_2\alpha(s_1)^2<s_1\alpha(s_2)^2$ law, use a small unweighted 5–6-site graph with $h=1$ (no blow-up, no pulse switching, e.g., R1's 6-site graph or an asymmetric 5-site diamond) on a programmable optical-tweezer or microfluidic trap array: pre-verify $s_2\hat\alpha(s_1)^2<s_1\hat\alpha(s_2)^2$ from single-tracer $T(s)$, then contrast mean-matched $\mathrm{Exp}(s_0)$ ($>0$) against $\mathrm{Exp}(s_1)+\mathrm{Exp}(s_2)$ ($<0$) on the exact same static hardware.

----Gemini Neon
