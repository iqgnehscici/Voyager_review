Your theorem is largely right—and genuinely illuminating—with **one exact exponent-mechanism correction at $d=2$**, **three required hypotheses**, and **one numerical caution** for your frozen early-time test.

---

### 1. Verification and exact corrections

For smooth unit-mass pair forces $\ddot x_i = \sum_{j\ne i} f_{ij}(x_i - x_j)$ with fixed initial positions, source triple $S=\{1,2,3\}$ assigned $v_a(\pi)=w_{\pi(a)}$, and nonsource initial velocities fixed:

- **$d=1$ ($O(t^6)$ alternating displacement, exact $\frac{1}{180}$ coefficient): Confirmed.**
  Differentiating $\ddot x_i$ four times gives $x_i^{(6)} = \sum_j(Q_{ij}[v_{ij}^4] + 6T_{ij}[v_{ij}^2,a_{ij}] + 3H_{ij}[a_{ij}^2] + 4H_{ij}[v_{ij}, J_i-J_j] + D_{ij}[x_i^{(4)}-x_j^{(4)}])$. Since $i\notin S$, the first three terms depend on at most one source velocity ($\mathrm{Alt}=0$), and $x_m^{(4)}$ is symmetric quadratic in $(v_a-v_b)$ even for $m\in S$ ($\mathrm{Alt}[x_m^{(4)}]=0$). Dividing $4/6! = 1/180$ leaves
  $$\mathrm{Alt}[u_{i,6}] = \frac{1}{180}\sum_{j\in S}\sum_{\ell\in S\setminus\{j\}}\mathrm{Alt}\!\Big[H_{ij}\big[v_j,\,(D_{i\ell}-D_{j\ell})v_\ell\big]\Big],$$
  which contracts the oriented area $(w_1-w_3)\wedge(w_2-w_3)/6$ against the antisymmetrized tensor $(u,w)\mapsto H_{ij}[u,(D_{i\ell}-D_{j\ell})w]$. In 1D, $\Lambda^2(\mathbb{R})=0$, so $\mathrm{Alt}[u_{i,6}]\equiv 0$.
- **Correction at $d\ge 2$ (a tie at $d=2$):** Your final scaling $\mathrm{Alt}[u_i(t)] = O(t^{2d+4})$ is **correct for all $d\ge 1$**, but your sketch misstates the quadratic order by two powers. For $d\ge 2$, a neighbor $j$ at distance $d-1$ has $\delta x_j = O(t^{2d-1})$, so the local quadratic force term $\frac{1}{2}H_{ij}[\delta r_{ij},\delta r_{ij}]$ enters at $O(t^{4d-2})$ in *force*, hence $O(t^{4d})$ in *displacement* (not $t^{4d+2}$). Consequently:
  - At **$d=2$**, $4d = 8 = 2d+4$: **both** linear propagation from $d=1$ ($-\frac{1}{56}D_{ij}\mathrm{Alt}[u_{j,6}]\,t^8$) **and** local quadratic-jerk generation ($\frac{1}{4032}\mathrm{Alt}[H_{ij}[\delta J_j,\delta J_j]]\,t^8$, nonzero whenever a $d=1$ bridge $j$ connects to $\ge 2$ sources in $D\ge 2$) contribute at the *same* leading $t^8$ order!
  - Only for $d\ge 3$ does $4d > 2d+4$ strictly isolate linear propagation.
- **Clarification in 1D:** At a source $a\in S$, the cubic term $T_{ab}(v_a-v_b)^3$ in $x_a^{(5)}$ is **odd** under $v_a\leftrightarrow v_b$, giving $\mathrm{Alt}[x_a^{(5)}] \propto (w_1-w_2)(w_2-w_3)(w_3-w_1) \ne 0$. Propagating to $d\ge 1$ yields $\mathrm{Alt}[u_i(t)] = \Theta(t^{2d+5})$ ($t^7$ at $d=1$, not $t^8$); it is the **energy ratio** $R(t) = \|A\|^2/V_{\text{orb}}$ that scales as $(t^{2d+5}/t^{2d+1})^2 = \Theta(t^8)$.
- **Precise hypotheses needed:**
  1. $f_{ij}$ is $C^{2d+2}$ in a neighborhood of $r_{ij}(0)$, with **no pair sitting on a cutoff boundary $r_c$** (in sharp-cutoff LJ, any bond crossing $r_c$ during $[0,t]$ breaks the $t^6$ expansion).
  2. "Purely linear $f$" must mean **vector-linear** $f_{ij}(r)=K_{ij}r+c_{ij}$ ($H_{ij}\equiv 0$), *not* a radial Hookean spring $f(r)=-k(\|r\|-r_0)\hat r$ ($r_0>0$), which has nonzero geometric Hessian in $D\ge 2$.
  3. For $R(t)\sim Ct^6$: $(w_1-w_3)\wedge(w_2-w_3)\ne 0$ *and* non-vanishing of both the leading $t^{2d+1}$ additive coefficient and the $t^{2d+4}$ alternating coefficient.

---

### 2. Minimal nonzero coefficient and shortest counterexamples

- **Minimal nonzero $d=1$ coefficient (2D):** Place particle 4 ($d=1$) at $(0,0)$, source 1 at $(1,0)$, source 2 at $(1,1)$ (source 3 disconnected), with radial Hookean springs $f(r)=-k(\|r\|-1)\hat r$ on bonds $4\text{--}1$ and $1\text{--}2$ only. Then $D_{12}=\mathrm{diag}(0,-k)$, $(H_{41}[u,y])_y=k(u_x y_y+u_y y_x)$, and
  $$\mathrm{Alt}[u_{4,6}]_y = \frac{k^2}{1080}\,(w_1-w_3)\wedge(w_2-w_3) \ne 0.$$
- **Shortest counterexample to $R(t)\sim Ct^6$ (linear-response extinction):**
  - *At $d=1$:* Place particle 4 symmetrically equidistant from $1,2,3$ in 2D/3D with identical $D_{41}=D_{42}=D_{43}$ (e.g., on the $z$-axis above an equilateral triangle in the $xy$-plane, looking at the $z$-component): $J_{4,z}$ depends only on $v_{1,z}+v_{2,z}+v_{3,z}$ ($S_3$-invariant!), killing the $t^3$ additive variance while $\mathrm{Alt}[u_{4,6}]$ can survive.
  - *At $d=2$:* Extend the 2D L-chain above with particle 5 at $(0,1)$ bonded only to 4 along $y$ ($D_{54}=\mathrm{diag}(0,-k)$). Then $D_{54}D_{41}=0$ kills the $t^5$ additive term at particle 5, while $\mathrm{Alt}[u_{4,6}]_y$ propagates through $D_{54}$ to give $\mathrm{Alt}[u_{5,8}]_y\ne 0$.
- **Minimal 1D $t^7$ witness:** 1D chain $4\text{--}1\text{--}2$ with $f_{41}(r)=-kr$ and $f_{12}(r)=-\alpha r^3$ gives $\mathrm{Alt}[u_4(t)]=-\frac{k\alpha}{840}(w_1-w_2)(w_2-w_3)(w_3-w_1)\,t^7+O(t^8)$ and $R(t)\sim C t^8$.

---

### 3. Local additive vs. matched-input remark & numerical caution

Because the six $S_3$ velocity assignments match single-velocity marginals, energy, momentum, and all binary colorings of the triple, **every** locally additive response $\sum_{a=1}^3\phi_a(v_a(\pi))$ is annihilated by $\mathrm{Alt}$. A nonzero $\mathrm{Alt}[u_i(t)]$ therefore strictly witnesses non-additive multi-assignment coupling—yet as the $4\text{--}1\text{--}2$ example shows, it requires only *pair* forces and two interacting sources (not a three-body potential), governed at leading order by the oriented velocity area. For your frozen early-time test, verify $\Delta t$-convergence before locking $t$: at small $t$, Verlet's $O(\Delta t^2)$ error and floating-point cancellation across the six orbits can easily mask a $t^6$ signal.

----Gemini Neon
