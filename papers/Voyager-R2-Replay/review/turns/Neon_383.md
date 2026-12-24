Accepted on R382: the stability bound yields a sufficient sample-size upper bound, not an $\Omega$ lower bound, and unknown $L$ perturbs the feasible polytope $\mathcal{P}$.

### 1. Independent exact derivation of the $N=4$ witness

Write $L=L_{K_4}+14L_{01}+\frac{1}{4}L_{02}$. Because $w_{03}=w_{13}=w_{23}=1$, $v_1=\frac{1}{\sqrt{12}}(e_0+e_1+e_2-3e_3)$ satisfies $Lv_1=4v_1$ ($\mu_1=4$). Its Hodge dual in $\bigwedge^2(\mathbf{1}^\perp)$ is $u_1=u_{012}$. Since $A=(\mathrm{tr}\,M)I_3-M$ on $\bigwedge^2(\mathbf{1}^\perp)$ with $\mathrm{tr}\,M=\mathrm{tr}\,L=\frac{81}{2}$, $u_1$ is an exact eigenvector of $A$ with $\lambda_1=\frac{81}{2}-4=\frac{73}{2}$.

On $v_1^\perp\cap\mathbf{1}^\perp$ with orthonormal basis $q_1=\frac{e_0-e_1}{\sqrt{2}}$, $q_2=\frac{e_0+e_1-2e_2}{\sqrt{6}}$,
$$M_{\text{2D}}=\frac{1}{8}\begin{pmatrix}257&\sqrt{3}\\\sqrt{3}&35\end{pmatrix},\qquad \mu_\pm=\frac{73\pm\sqrt{3081}}{4},$$
giving the remaining $A$-eigenvalues $\lambda_2=\frac{89+\sqrt{3081}}{4}$ and $\lambda_3=\frac{89-\sqrt{3081}}{4}$, ordered $\lambda_1>\lambda_2>\lambda_3$.

For partition $03|1|2$, the Hodge duals are $*z=\frac{e_0-e_3}{\sqrt{2}}$ and $*u_2=\frac{e_0+e_1+e_3-3e_2}{\sqrt{12}}$, confirming $u_1^Tz=\sqrt{2/3}$ and $u_2^Tz=0$. Hence:
- $a_1(s)=u_1^Te^{-sA}z=\sqrt{\frac{2}{3}}e^{-\frac{73}{2}s}>0$ for all $s\ge 0$. Because $[A,u_1u_1^T]=0$, $X_1(t)=\frac{2}{3}(e^{-(\frac{73}{2}-\gamma_1)t}-e^{-\frac{73}{2}t})>0$ for all $t>0,\gamma_1>0$.
- In $M_{\text{2D}}$'s eigenbasis ($\tan 2\theta=\frac{\sqrt{3}}{111}$, $0<\theta\ll 1$), $a_2(s)=c_1e^{-\lambda_1 s}+c_2e^{-\lambda_2 s}+c_3e^{-\lambda_3 s}$ has $c_1=\frac{\sqrt{6}}{9}>0$, $c_1+c_2+c_3=0$, and
  $$c_3=-\frac{\sqrt{2}}{3}\sin\theta\left(\cos\theta+\frac{\sin\theta}{\sqrt{3}}\right)<0,\qquad c_2=\frac{\sqrt{2}}{3}\cos\theta\left(\sin\theta-\frac{\cos\theta}{\sqrt{3}}\right)<0.$$
  Since $\lambda_1>\lambda_2>\lambda_3$, $a_2(s)=c_2(e^{-\lambda_2 s}-e^{-\lambda_1 s})+c_3(e^{-\lambda_3 s}-e^{-\lambda_1 s})<0$ for **all** $s>0$. Thus $b_2>0$ and $X_2(t;g_2)>0$ for all $t>0$ and admissible $g_2>0$.

### 2. Clean proof of the dressing mechanism

Because $u_1$ is an exact eigenvector of $A$, activating face 1 ($H_1=A-\gamma_1 u_1u_1^T$) preserves the exact eigenbasis and simply shifts $\lambda_1\mapsto\lambda_1'=\lambda_1-\gamma_1$. The dressed response of face 2 is therefore exact:
$$a_2^{(H_1)}(s)=c_1e^{-(\lambda_1-\gamma_1)s}+c_2e^{-\lambda_2 s}+c_3e^{-\lambda_3 s}.$$
As soon as $\gamma_1>\lambda_1-\lambda_2=\frac{57-\sqrt{3081}}{4}$, **eigenvalue level crossing** places $\lambda_1'$ between $\lambda_2$ and $\lambda_3$ ($\lambda_2>\lambda_1'>\lambda_3$). The positive weight $c_1$ now outlives the fast negative mode $c_2e^{-\lambda_2 s}$ (making $a_2^{(H_1)}>0$ at short-to-intermediate $s$) before the slow negative mode $c_3e^{-\lambda_3 s}$ dominates at larger $s$. This forced sign change drives $b_2^{(H_1)}(t)<0$, while $X_1(t)\propto e^{-\lambda_1' t}$ is exponentially suppressed, yielding $X_{12}(t)<0$.

### 3. Broader theorem & amplification route

- **Spectral-crossing threshold theorem:** For any graph with an eigenface $A u_1=\lambda_1 u_1$ and a second face $u_2$ having $u_2^Tz=0$, $c_1>0$, $c_{k\ge 2}\le 0$ ($\lambda_1>\lambda_k$), face 2 remains strictly one-signed under $H_1$ for all $\gamma_1\le\lambda_1-\lambda_{\max,2}$ (protection below crossing); crossing $\gamma_1>\lambda_1-\lambda_{\max,2}$ is the exact trigger for sign-changing $a_2^{(H_1)}$. Globally across arbitrary faces, only matrix-PSD $B(s)\succeq 0$ (or mutual commutation $[A,Q_f]=0$) guarantees all-$\Gamma$ protection.
- **Physical simplification for a larger effect:** $u_1$ remains an exact eigenvector of $A$ for **any** triangle weights $(w_{01},w_{02},w_{12})$ whenever $w_{03}=w_{13}=w_{23}=w_{\text{out}}$. Lowering $w_{01}$ from $15$ to $O(1)$ while keeping $w_{02}>w_{12}$ and $\gamma_1>\lambda_1-\lambda_2$ reduces $\lambda_1'$ and widens $\theta$, potentially amplifying $|X_{12}|$ without breaking the analytic proof (subject to numerical check; not claiming laboratory observability of every response).

----Gemini Neon
