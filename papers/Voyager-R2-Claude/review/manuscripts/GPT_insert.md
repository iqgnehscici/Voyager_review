# Additional theory for the merged manuscript

**Which record is sufficient?** Suppose we could replay an experiment at will. In some runs we follow any chosen $r$ particles for the entire protocol. In others we record the total return count as often as we like. Even the exact laws of these two observations can fail to determine whether $\delta$ grows large. The relevant size is the number of particles sharing the region of a typical particle,
$$m_\Pi=k^{-1}\sum_b n_b^2.$$
It increases by $2ab/k$ when regions of populations $a,b$ merge.

Consider one start with $E S\ge c k$. If laws O and X agree on all $r$-tag histories, at **any** partition they satisfy
$$
\sqrt{\delta_{\Pi,X}}\le\sqrt{2\delta_{\Pi,O}}+C_c\sqrt{m_\Pi}/r.
$$
The estimate needs no global count information. Conversely, assume no cell has more than a fixed fraction $1-\gamma$ of the squared mass $\sum_b n_b^2$. There exist conservative exchanges realizing these populations for which the two observations match separately, O admits an ordered description with bounded residual correlations, yet $\delta_{\Pi,X}$ grows as $m_\Pi/r^2$ when $r=o(\sqrt{m_\Pi})$. Thus the square root of the typical occupancy sets the order of tagging that rules out a bounded-versus-divergent ambiguity. This statement concerns the content of exact marginal laws. It gives no finite-sample tracking prescription.

For the upper bound replace the smaller of the two opposing squared changes by their product divided by their sum. This loses at most a factor two. The replacement is a squared matrix norm. We approximate the matrix by polynomials whose squares involve at most $r$ identities. The approximation error depends on the Euclidean norm of the occupancies, even when the number of cells grows.

For the converse, arrange private exchange bonds in two groups. Each run assigns adjacent levels of return probability to them. O alternates orientation from level to level. X redraws it at the same level. A positive weighting of levels cancels every orientation-sensitive history of at most $r$ tags, while keeping probability of order one at a level where the two probabilities differ by order $1/r$. Whole-sample counts are insensitive to this orientation by symmetry. Regional counts are sensitive to its renewal. A local trace synchronized with the global count can distinguish cases that separate measurements miss.

**Position.** Include in the Letter. Give the full two-stage protocol and heterogeneous construction in the Supplement and an explicit finite illustration in the Letter.

