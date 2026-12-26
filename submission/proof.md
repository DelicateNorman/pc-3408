---
title: "Sharp uniform Fock truncation for a homodyne oscillator with quadrature feedback"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-3408"
---

# Setting and result

We give sufficient hypotheses for [PC-3408](https://openrsi.foundation/openrsi-physics/commons/p/PC-003408/). In units with loss rate one put $a|j\rangle=\sqrt j\,|j-1\rangle$, $n=a^\dagger a$, $X=a+a^\dagger$ and $D_b=\exp(-ibX)$ for real $b$. Measure the output of $a$ by unit-efficiency homodyne detection of $X$. Drive the conjugate quadrature by the Hamiltonian $u(\rho) X$ using the current conditional state. In the rotating frame the filter is
$$
\begin{split}
 d\rho &= (-i u(\rho)[X,\rho]+a\rho a^\dagger-\{n,\rho\}/2)dt\\
       &\quad +(a\rho+\rho a^\dagger-m\rho)(dY-m\,dt),
       \qquad m=\operatorname{Tr}X\rho .
\end{split}                                                     \tag{1}
$$
Under its physical law $dY-m\,dt$ is the innovation Brownian increment. The finite filter uses $a_N=P_N a P_N$, $X_N=a_N+a_N^\dagger$ on levels $0,\ldots,N-1$, its own observations and the same feedback on its own zero-padded posterior. Its initial state is the normalized compression of $\rho_0$, or vacuum if the compression vanishes.

Let $u$ be real with $|u|\le U$, Lipschitz constant $L<1/4$ for trace norm on states and
$$
 |u(D_b\rho D_b^\dagger)-u(D_c\rho D_c^\dagger)|\le K|b-c|,
                   \qquad K<1/2 .                               \tag{2}
$$
Let $\tau_b=D_b|0\rangle\langle0|D_b^\dagger$. There is a unique $\alpha=2u(\tau_\alpha)$ by contraction. For example
$$
 u(\rho)=g\langle0|\rho|0\rangle,\qquad 0<g<1/4
$$
works with $U=K=g$, $L=g/2$ since $\|[X,|0\rangle\langle0|]\|=1$ and testing a difference of states against a projection costs at most half its trace norm by the positive and negative parts. Here $\alpha=2g e^{-\alpha^2}>0$. Turning off feedback gives vacuum instead. Starting at vacuum the drive is already nonzero, and every finite ladder can leak at its top in the full model.

**Theorem.** Fix $r\ge2$, $M>0$ and $\operatorname{Tr} n^r\rho_0\le M$. Let $W_1$ have cost $\|\rho-\sigma\|_1$. For one-time conditional-state laws,
$$
 \sup_{\rho_0}\sup_{t\ge0}
 W_1(\mathcal L(\rho_t^N),\mathcal L(\rho_t))=\Theta(N^{-r/2}).
                                                                    \tag{3}
$$
Set $V(\rho)=\operatorname{Tr}(a+i\alpha)^\dagger(a+i\alpha)\rho$,
$c=1-4L$ and $\delta=\min(c,1/4)/2$. The following estimates hold with constants independent of $N,t,\rho_0$:
$$
 \mathbb E V(\rho_t^N)\le C(e^{-\delta t}+N^{-r-1}),
 \qquad
 \mathbb E V(\rho_t)\le e^{-ct} V(\rho_0).                           \tag{4}
$$
In particular the expected trace distance to $\tau_\alpha$ is at most $2\sqrt{\mathbb E V}$ in both models. Constants denoted by $C$ may depend on $r,M,U,L,K$ and change between lines.

Section 6 also determines the leading factorial and exponential scales of the uniform error from vacuum under the same hypotheses.

Liang et al. [1] discuss the need for dimension-uniform performance estimates. Robin and Rouchon [2, Theorem 2] treat deterministic Lindblad evolution. Qian [3] proves sharp order for number monitoring with phase feedback, where finite ladders are invariant. Here the controller changes populations, the homodyne filter measures a field quadrature, and the approximation must control dynamical leakage.

# Physical construction on a reference space

Write $Q$ for Wiener measure on $Y$. For Hilbert–Schmidt amplitudes $F$ write $\|F\|_2^2=\operatorname{Tr}FF^\dagger$ and $\pi F=FF^\dagger/\|F\|_2^2$, using vacuum at zero. Purify $\rho_0$ by $R=\sqrt{\rho_0}$. For a bounded adapted real drive $v_t$ consider
$$
 dF=(-n/2-i v_t X)F\,dt+aF\,dY,\qquad F_0=R .                      \tag{5}
$$
We give the construction to make precise which infinite filter is compared. First solve (5) with zero drive, denoting the result by $Z$. Initial amplitudes $P_j R$ give finite equations on invariant ladders. Differences $G$ of these solutions have $\|G\|_2^2$ a true martingale and $\|n^{r/2}G\|_2^2$ a nonnegative supermartingale, since the loss drift on $f(n)$ at $k$ is $k(f(k-1)-f(k))$ and finite linear equations have finite moments on bounded intervals. Maximal inequalities give convergence locally uniformly in probability in the graph norm of $n^{r/2}$, and the same estimates give convergence at each time in mean square and on compact intervals in integrated mean square. Since $r\ge2$ this passes the drift and noise in (5). In particular
$$
 q_t=\|Z_t\|_2^2\ \text{is a true martingale},\quad
 \mathbb E_Q q_t=1,\quad
 \mathbb E_Q\|aZ_t\|_2^2=e^{-t}\operatorname{Tr} n\rho_0.             \tag{6}
$$

Let $\dot b=-b/2+v$, $b(0)=0$. Then
$$
 F_t=\exp\left(-i\int_0^t b_s\,dY_s\right)D_{b_t}Z_t .              \tag{7}
$$
Indeed $D_b^\dagger aD_b=a-ib$, so the phase cancels the added scalar noise, and the product drift is $-n/2-i(\dot b+b/2)X$. These identities hold on the number-operator domain by the oscillator displacement identities, or by differentiating on finite number vectors and closing in the graph norm. The displacement preserves this domain with a bounded graph norm for bounded $b$. One may apply the product rule first to the finite initial approximations to $Z$ with the same $b$, then pass to the limit by (6) and the graph norm estimates. Uniqueness for prescribed $v$ follows by applying the squared norm to differences, giving a nonnegative local martingale starting at zero.

For feedback solve the scalar equation with $v=u(D_b(\pi Z)D_b^\dagger)$, uniquely by (2). If $Z=0$ take the drive there to be $u(|0\rangle\langle0|)$. The norm density in (7) is $q_t$ for **every** drive. Under the consistent physical measures $q_t\,dQ$ the state $\rho_t=\pi F_t$ satisfies (1) by Itô's formula and change of measure, since $dq_t=m_t q_t\,dY_t$. The density stays positive on every finite interval under its physical law, as zero is absorbing under $Q$.

For the finite model let $A$ solve the compressed (5) with $R_N=P_N R/\|P_N R\|_2$ and $v_N=u(\pi A)$, taking the vacuum amplitude if needed. The norm density $p_t=\|A_t\|_2^2$ is a true martingale since its relative noise is bounded at fixed $N$. The equation is locally Lipschitz away from zero and has linear growth, and the bounded relative noise excludes a finite hit of zero. Thus $\rho_t^N=\pi A_t$ under $p_t\,dQ$ has the claimed finite filter. Both constructions are positive, normalized and preserve total probability. In particular the finite dynamics use a trace-preserving Lindblad drift at each feedback setting. We do not assume linearity of the closed-loop map in its initial state.

# Uniform control at the upper boundary

Write $h_j(t)=\mathbb E\langle j|\rho_t^N|j\rangle=\mathbb E_Q\|\langle j|A_t\|_2^2$. Take $N\ge4$ with $N^r\ge 2M$ so the initial compression costs at most a factor two in moments. Smaller cutoffs are covered by increasing constants. Let $k=r+1$, $\Delta_j=j^k-(j-1)^k$, $m_k=\sum j^kh_j$. Positivity bounds the expected adjacent coherence by $\sqrt{h_j h_{j-1}}$. Hence
$$
 \dot m_k\le-\sum_{j=1}^{N-1}j\Delta_j h_j
           +2U\sum_{j=1}^{N-1}\sqrt j\,\Delta_j\sqrt{h_j h_{j-1}}
 \le -m_k/4+C_k .
$$
Indeed each second term costs at most $j\Delta_j h_j/2+2U^2\Delta_j h_{j-1}$. Use $j\Delta_j\ge j^k$ and $C_k=\sup_{j\ge0}(2U^2 k(j+1)^{k-1}-j^k/4)<\infty$. Since $m_k(0)\le 2MN$,
$$
 h_{N-2}(t)\le C(N^{-r}e^{-t/4}+N^{-r-1}).
$$
The top level has **no incoming loss flux**. With $h=h_{N-1}$ and $d=(N-1)/2$,
$$
 \dot h\le-d h+2U^2 h_{N-2},\qquad
 h(t)\le C\left(N^{-r}e^{-dt}+N^{-r-1}e^{-t/4}+N^{-r-2}\right).       \tag{8}
$$
The latter follows by convolution, since $d-1/4$ is of order $N$. In particular
$$
 \int_0^t\sqrt{N h(s)}\,ds\le C N^{-r/2}(1+t/\sqrt N).               \tag{9}
$$

# Coupling the filters

Take $B$ given by (7) with **the finite drive** $v_N$ and full initial amplitude $R$, writing $b_N$ for its displacement. The padded finite amplitude $A$ solves the same full equation with an extra drift
$$
               i v_N\sqrt N\, |N\rangle\langle N-1|A.
$$
Indeed $n$ and $a$ need no correction on the finite support. Define $\xi_t=(\mathbb E_Q\|A_t-B_t\|_2^2)^{1/2}$. The common homogeneous part gives zero drift in the squared norm of the difference. Thus
$$
 \xi_t^2\le \xi_0^2+2U\int_0^t \xi_s \sqrt{N h(s)}\,ds,\qquad
 \xi_t\le C N^{-r/2}(1+t/\sqrt N).                                   \tag{10}
$$
For the first inequality stop the local martingale and pass by Fatou on the left and integrability on the right, using $\xi_s\le2$. For the second take the square root of the first right-hand side with a positive regularizer, differentiate that root and use (9). Here $\xi_0^2=2(1-\|P_N R\|_2)\le 2M N^{-r}$.

Write $\mathbb E_*$ for expectation under $q_t\,dQ$ on records through time $t$. Both $B$ and the actual full amplitude have this same likelihood. Pointwise normalization gives
$$
 \|B\|_2\|\pi A-\pi B\|_1\le4\|A-B\|_2,\qquad
 \mathbb E_Q |p_t-q_t|\le 2\xi_t .                                   \tag{11}
$$
Use the triangle inequality before and after normalizing amplitudes, the trace-norm product bound and Cauchy–Schwarz. With $\eta=1/2-K>0$, the scalar displacement equations give
$$
 \frac{d}{dt}|b_N-b|\le-\eta|b_N-b|+L\|\pi A-\pi B\|_1
$$
almost everywhere under the full physical law. By Minkowski, consistency of that law and (11),
$$
 (\mathbb E_*|b_N(t)-b(t)|^2)^{1/2}
 \le 4L\int_0^t e^{-\eta(t-s)}\xi_s\,ds
 \le C N^{-r/2}(1+t/\sqrt N).
$$
For the cost of displacing $\pi Z$ by two different amounts, use the integral of the unitary derivative on the normalized amplitude. This gives
$$
 \mathbb E_* \|\pi B_t-\rho_t\|_1
 \le 2(\mathbb E_* |b_N-b|^2)^{1/2}(\mathbb E_Q\|X Z_t\|_2^2)^{1/2}.
$$
The last factor is bounded by (6) since $X^2\le 4n+2$ as forms. Couple the two record laws on their overlap $\min(p_t,q_t)dQ$, coupling the rest arbitrarily at cost at most two. The residual cost is at most $\mathbb E_Q|p_t-q_t|$. Together with (11) this proves
$$
 W_1(\mathcal L(\rho_t^N),\mathcal L(\rho_t))
          \le C N^{-r/2}(1+t/\sqrt N).                              \tag{12}
$$
In particular using a common reference Wiener record has not imposed a common physical observation law.

# Stability and completion

The displaced number operator obeys $D_\alpha n D_\alpha^\dagger\ge I-\tau_\alpha$, so the trace distance to the pure target is at most $2\sqrt V$ by the pure-state distance formula and convexity. On the finite ladder we have $[a_N,a_N^\dagger]=I-N|N-1\rangle\langle N-1|$. The loss adjoint sends $a_N,n_N$ to $-a_N/2,-n_N$ respectively, where $n_N=a_N^\dagger a_N$. Thus the drift of $V$ is
$$
 -V+(u-\alpha/2)\left\langle i(a_N-a_N^\dagger)-2\alpha I\right\rangle
       +2\alpha u N\langle N-1|\rho^N|N-1\rangle .                   \tag{13}
$$
The absolute expectation inside the angle brackets is bounded by $2\sqrt V$ by Cauchy–Schwarz. Also $|u-\alpha/2|\le2L\sqrt V$. Consequently
$$
 \tfrac{d}{dt}\mathbb E V(\rho_t^N)\le -c\mathbb E V(\rho_t^N)+2|\alpha| U N h(t).
$$
Use (8), the uniform initial bound and convolution to obtain the first estimate in (4). For the full equation the same calculation has no boundary term. It applies directly to $\|(a+i\alpha)F\|_2^2$ under $Q$, giving drift at most $-c$ times this quantity. To justify the calculation with unbounded operators one may use (7) to write it as $\|(a+i(\alpha-b))Z\|_2^2$ and apply the product rule to the finite initial approximations of the free process, keeping the same adapted $b$. Their loss adjoints on $a,n$ are exact. The graph norm convergence above passes the drifts and the locally stopped noise terms, which involve at most $\|n Z\|_2$ and lower norms. Multiplying by $e^{ct}$ gives a nonnegative local supermartingale, proving the second estimate in (4).

The common bound (12) is already of order $N^{-r/2}$ through time $(r/\delta)\log N$. After that time (4) and the triangle inequality through $\tau_\alpha$ give the same order. Conversely take the pure vector $\sqrt{1-p}|0\rangle+\sqrt p|N\rangle$ with $p=M N^{-r}$ for large $N$. Its initial trace distance to the compressed vacuum is $2\sqrt p$. This proves (3).

The bounded-observable estimate $\mathbb E[1-\operatorname{Tr}(\tau_\alpha\rho_t^N)]\le C(e^{-\delta t}+N^{-r-1})$ therefore transfers at each time to the full filter by (3). The direct full estimate in (4) is stronger and controls an unbounded observable. For any fixed positive time the upper estimate in (3) does not by itself assert a matching lower bound. The result concerns one-time laws, with neither a path supremum cost nor claims for arbitrary drive phases.

# Purely dynamical cutoff error from vacuum

The lower bound in (3) says little about leakage from low-energy input. Here is a second sharp asymptotic with **zero initial error**. Start both processes at vacuum. Let $\epsilon_N$ be the supremum over $t\ge0$ of the same $W_1$ for this start. We prove
$$
 \lim_{N\to\infty}\left(\sqrt{N!}\,\epsilon_N\right)^{1/N}=|\alpha| .        \tag{14}
$$
In the example $0<\alpha<2U$, so replacing the drive everywhere by its amplitude bound would lose the exponential constant.

By (7) the full trajectory is the deterministic $\tau_{b(t)}$, where $b'=u(\tau_b)-b/2$ from zero. It tends monotonically to $\alpha$ by (2). If $\alpha=0$ both models stay at vacuum. Otherwise put $a_*=|\alpha|$ and $\beta=|b|$. Then $\beta'=|u(\tau_b)|-\beta/2$ and $\beta\le a_*\le 2U$ since the drive on this path has the sign of $\alpha$.

Use the moving target error $V_b=\operatorname{Tr} (a_N+ib)^\dagger(a_N+ib)\rho_t^N$ and set
$$
 D=\sup_{t\ge0}\sqrt{\mathbb E V_b},\qquad H=\sup_{t\ge0}\sqrt{h(t)} .
$$
These are finite at each cutoff. In (13) replace $\alpha$ by $b$ and add the time derivative $-b'\langle i(a_N-a_N^\dagger)-2b I\rangle$. Thus the multiplier becomes $u(\rho_t^N)-u(\tau_b)$ instead of $u(\rho_t^N)-b/2$. With $V_b(0)=0$ we obtain
$$
           \epsilon_N\le 2D,\qquad D\le 2U\sqrt{N/c}\,H .                   \tag{15}
$$

For $m=N-1\ge2$, let $\psi$ be any Hilbert–Schmidt purification of a finite posterior at time $t$, and $r=(a_N+ib)\psi$. Use subscripts for their row vectors. Then $\|r\|_2^2=V_b$ and
$$
 \psi_{k+1}=(r_k-ib\psi_k)/\sqrt{k+1},\qquad 0\le k<m .
$$
Iterating to row $l=m-1$ and using Cauchy–Schwarz gives
$$
 \|\psi_l\|\le\frac{a_*^l}{\sqrt{l!}}+\sqrt{V_b S_l},
 \qquad S_l=\sum_{j=0}^{l-1}\frac{j!}{l!}\,a_*^{2(l-1-j)}
                         \le \frac{\exp(a_*^2)}{l}.                     \tag{16}
$$
Indeed $\|\psi_0\|\le1$ and $l! / j!\ge l(l-1-j)!$. Thus by taking the time supremum of the root mean square,
$$
           \sup_t\sqrt{h_{m-1}(t)}\le
          \frac{a_*^{m-1}}{\sqrt{(m-1)!}}+\frac{e^{a_*^2/2}}{\sqrt{m-1}}D .
$$
We use this estimate one row below the top. The differential inequality of (8) with $h(0)=0$ supplies a further factor $m^{-1/2}$. In fact
$$
 H\le\frac{2U}{\sqrt m}\sup_t\sqrt{h_{m-1}(t)}
   \le\frac{2U}{a_*}\frac{a_*^m}{\sqrt{m!}}
      +\frac{2U e^{a_*^2/2}}{\sqrt{m(m-1)}}D .
$$
Substituting (15), the coefficient of $H$ on the right tends to zero. Thus for this fixed law,
$\epsilon_N\le C\sqrt N\,a_*^{N-1}/\sqrt{(N-1)!}$, with the constant here also allowed to depend on $1/a_*$.

Conversely test with a Hermitian operator of norm one supported on the two off-diagonal entries $(0,N)$ and $(N,0)$, with phase chosen for $\tau_\alpha$. Its expectation is zero on every finite posterior. Since $D_\alpha|0\rangle$ has coefficients $e^{-\alpha^2/2}(-i\alpha)^j/\sqrt{j!}$, the limiting absolute difference of expectations is $2e^{-\alpha^2}a_*^N/\sqrt{N!}$. The test is 1-Lipschitz for trace norm. This proves (14), leaving a factor of order $N$ between bounds for fixed nonzero $\alpha$.

# References

1. W. Liang, J. Zhang, G. Guo and D. Dong, [Measurement-Based Feedback of Open Quantum Systems: A Control-Theoretic Review and Tutorial](https://arxiv.org/abs/2609.06111), p. 41.
2. R. Robin and P. Rouchon, [Convergence Analysis of Galerkin Approximations for the Lindblad Master Equation](https://arxiv.org/abs/2510.11416v2), Theorem 2.
3. Q. Qian, [A phase-covariant cutoff theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/f43e793b9e5d70c904c28f52c1a8a1ce00102a1f/problems/PC-003408-result/proof.md), [issue 6597](https://github.com/OpenRSI-Foundation/physics-commons/issues/6597).
