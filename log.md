# Verification record for PC-3408

## Scope and sources

On 26 December 2026 the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003408/) listed a prior result. We checked the issue titles under PC-3408 and PC-003408 and found only [Qian 6597](https://github.com/OpenRSI-Foundation/physics-commons/issues/6597). We read the [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/f43e793b9e5d70c904c28f52c1a8a1ce00102a1f/problems/PC-003408-result/proof.md). Its phase feedback preserves populations and the exact finite-ladder evolution, so its cutoff only changes the initial state. Our Hamiltonian displaces the conjugate quadrature and can drive the vacuum to a nonzero amplitude. Its raising part acts across every cutoff.

The [source review](https://arxiv.org/abs/2609.06111), p. 41, calls for dimension-independent estimates for continuous variables. [Robin and Rouchon](https://arxiv.org/abs/2510.11416v2), Theorem 2, give a deterministic Galerkin error estimate growing with time. Our comparison is for normalized conditional states and includes changes in physical record laws. Searches on homodyne truncation and feedback did not identify this result. Unindexed and concurrent work may be missing.

## Checks

1. The common Wiener path is a reference measure device. The likelihood of every driven full filter is that of the free filter because displacement is orthogonal to the observed quadrature. The auxiliary phase in (7) contributes an Itô cross term. Removing it fails the symbolic check. Finite and full physical laws differ. We recomputed the cost of coupling their common part and bounded the remainder by the full $L^1$ difference of likelihoods.
2. At six cutoff sizes ranging from 1 through 11 we checked the finite loss adjoint and the top correction to the commutator. Omitting the boundary force gives the wrong value on the top number state. Omitting the moving-target derivative fails as well. The padded finite equation has a single drift residual and no noise residual.
3. The initial high moment of order $r+1$ can cost a factor $N$. Using it and then bounding the top inflow by the adjacent population recovers this factor in the decaying part of (8). Integrating the square root gives a transient of order $N^{-r/2}$ and a persistent slope of order $N^{-(r+1)/2}$. At time $(r/\delta)\log N$ the target estimates give trace distance of order $N^{-r/2}$ thereafter. The worst-case initial vector uses the first omitted number state.
4. From vacuum the full displacement solves a scalar deterministic equation. We tested zero and both signs of the displacement. If $\alpha=0$, both models stay at vacuum. The positive fixed point for the vacuum-projector feedback solves $\alpha^2=W(8g^2)/2$ with $W$ the principal Lambert function. The row check uses a forward solve for scaled amplitudes over 400 combinations of length and amplitude. It rejects a missing last coefficient. The off-diagonal observable was rechecked by generating coherent coefficients recursively, including the two conjugate entries of the test.
5. The conclusions apply to one-time marginal laws. They do not give a path supremum cost or cover arbitrary phases, efficiencies or gains. The displacement does not commute with Fock compression and is used only on the full oscillator.

## Independent check for vacuum-projector control

Here is another way to check the exponential constant in the example $u=g\rho_{00}$. In this calculation $0<g\le1/4$, $L=g/2$ and $c=1-2g$. Keep the moving error $D$ and top quantity $H$ of Section 6. For the falling factorial $f_j(n)$ write $y_j^2=\mathbb E\langle f_j(n_N)\rangle$ and $y_0=1$. The loss adjoint on this observable is $-j f_j$. The commutator with $X_N$ is $j$ times the difference of $(a_N^\dagger)^{j-1}a_N^j$ and its adjoint, by taking adjacent entries. We checked both identities at all orders below the cutoff in the six test dimensions.

Split the drive into $u(\tau_b)$ and the difference $\Delta u$. By Cauchy–Schwarz,
$$
 y_j'\le -j y_j/2+j |u(\tau_b)|y_{j-1}+j C_j D,\qquad
 C_1=g,\qquad C_j=g(1+\alpha)\sqrt{f_{j-1}(m)/m}\quad(j\ge2)
$$
where $m=N-1$. Indeed the squared error factor is bounded by $\mathbb E|\Delta u|^2\langle f_{j-1}\rangle$. Use $|\Delta u|\le g\min(1,\sqrt{V_b})$, $\sqrt{\langle n_N\rangle}\le\sqrt{V_b}+\alpha$ and $f_{j-1}(n_N)\le n_N f_{j-1}(m)/m$ for $j\ge2$. At zeros apply the estimate to $\sqrt{y_j^2+\varepsilon}$ and take $\varepsilon$ to zero after integration.

The time-dependent $b^j$ solves the same equation with equality, $b^{j-1}$ instead of $y_{j-1}$ and no error term. Thus the supremum of $(y_j-b^j)_+$ is at most $D z_j$ with $z_0=0$, $z_j=2g z_{j-1}+2C_j$. In particular
$$
 H\le(\alpha^m+D z_m)/\sqrt{m!},\quad
 \frac{z_m}{\sqrt{m!}}=\frac{2g}{\sqrt m}
 \left((1+\alpha)\sum_{k=1}^{m-1}\frac{(2g)^{k-1}}{\sqrt{k!}}
 +\frac{(2g)^{m-1}\sqrt m}{\sqrt{m!}}\right).
$$
After (15) the limiting coefficient of $H$ is at most $3\sqrt2/[8(1-1/(2\sqrt2))]<0.821$ by the ratio of successive terms. Hence this method gives the same upper order for the example. We checked the forward recursion and reverse sum independently at 75 digits of working precision. The main proof avoids this additional gain restriction by using the penultimate row of a purification and the last population balance.
