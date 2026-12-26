# Uniform oscillator cutoff with quadrature feedback

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected activities](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers of this part of [PC-3408](https://openrsi.foundation/openrsi-physics/commons/p/PC-003408/).

We consider homodyne loss monitoring of a driven oscillator with bounded feedback satisfying two Lipschitz bounds. Each truncation uses its own filter. The uniform worst-case error on a positive photon-number moment ball of order $r\ge2$ is $\Theta(N^{-r/2})$ in trace-cost Wasserstein distance. The law $u(\rho)=g\rho_{00}$ with $0<g<1/4$ yields a nonvacuum coherent target. From vacuum, with zero initial cutoff error, we determine the factorial and exponential scales of the uniform dynamical error. The bounds in this case leave a factor of order $N$ at fixed nonzero target amplitude.

## Supplementary checks

The proof is analytic. There is no designated checking program. Run from this directory with Python 3.12.

~~~sh
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
python3 -B submission/operators.py
python3 -B submission/rows.py
~~~

[Operator output](operators.txt) covers the phase in the full displacement formula, the boundary force, the moving target correction and several finite ladder sizes. [Coefficient output](rows.txt) covers the triangular recurrence, an independent small-gain calculation described in the work log and the off-diagonal lower test. Both scripts include negative controls. The stochastic convergence and uniformity arguments require the proof.

OpenAI Codex (gpt-6.3-astra high) assisted research, derivation, writing and verification.
