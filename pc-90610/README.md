# PC-90610: Absence of Zero-Energy Flat Bands at Nonzero Same-Sublattice Tunnelling

## Result

We prove the full conjecture of PC-90610 (Theorem 1.1 in `PROOF.md`): for every
simple real magic parameter $\alpha_\star \in \mathbb{R}$ of the standard
first-harmonic chiral model of twisted bilayer graphene (that is,
$\dim_{\mathbb{C}} \ker(D_{\alpha_\star} + k I_2) = 1$ for every
$k \in \mathbb{C}$), the set of real same-sublattice tunnelling strengths
yielding a zero-energy flat band in the first-harmonic Bistritzer--MacDonald
model is

$$\mathcal{F}(\alpha_\star) = \{ \lambda \in \mathbb{R} : \dim_{\mathbb{C}} \ker H_k(\alpha_\star, \lambda) \ge 1 \text{ for every } k \in \mathbb{C}/\Lambda^\ast \} = \{0\}.$$

The proof is purely analytic and self-contained; it does not rely on any
computer-assisted bounds.

## Method

Assuming $\lambda = c K \in \mathcal{F}(\alpha_\star) \setminus \{0\}$ (reduced
to $\alpha_\star > 0$, $c > 0$ by sign symmetries), we complexify
$(k, \overline{k})$ to independent $(k_1, k_2) \in \mathbb{C}^2$ and perform a
two-center Grushin reduction at $(0, \overline{G})$ for large rescaled
reciprocal lattice vectors $G \in \Lambda^\ast / K$. Any nonzero formal
asymptotic moment of the diagonal Schur entry $S_{11}(G)$ in powers of
$\overline{G}^{-1}$ immediately contradicts
$S_{12}(G)^2 = S_{11}(G) S_{22}(G)$. When all moments vanish, a symmetric
$J$-step expansion in an interpolated scale of factorial weights on the
honeycomb Fourier lattice forces
$|S_{11}(G)|, |S_{22}(G)|, |S_{12}(G)| \le \exp(-\frac{4}{\sqrt{3}}(1 - \varepsilon)|G|\ln|G|)$,
so along a zigzag shift $G(M, q_0)$ ($M + q_0$ even, $M \to \infty$,
$q_0 \in \mathbb{Z}$ fixed) the midpoint Wronskian satisfies
$|\mathcal{W}_{s_\ast}(M, q_0)| \le \exp(-1.9 M \ln M)$.

On the other hand, slicing the honeycomb lattice by zigzag coordinates
$(s, q)$, passing to the dual transverse angle $\eta$, eliminating the backward
coupling by a backward Riccati recursion, and establishing a nonzero entire
$2\pi$-antiperiodic asymptotic tail $\Phi_0$ for the chiral zero mode $u_0$, we
prove a lower bound $|\mathcal{W}_{s_\ast}(M_n, q_0)| \ge \exp(-M_n \ln M_n - C M_n)$
along a sequence $M_n \to \infty$ ($M_n \equiv q_0 \pmod 2$) for a suitable
fixed $q_0 \in \mathbb{Z}$ in all three regimes of $\kappa = 2\alpha_\star/\sqrt{3}$
and $\mu = 2c/\sqrt{3}$:

- $0 < \mu < \kappa$: discrete WKB without turning points and a resonant
  layer-flip near $t = 1/2$.
- $\mu = \kappa$: rank-one collapse to a $2 \times 2$ recurrence, a bilateral
  Gamma-function identity, and a Laplace evaluation near $\eta = \pi$ with
  $q_0 = 2$.
- $\mu > \kappa$: a priori analytic-weight bound and transverse Fourier
  truncation, discrete WKB matched through a self-contained Airy turning-point
  window, and an explicit Mellin-integral gluing of the transport factor.

For large $n$, the lower and upper bounds contradict each other.

## Role of `verify.py`

Theorem 1.1 does not depend on `verify.py`. The script is an independent
verification, using exact integer/rational arithmetic (`fractions.Fraction`),
symbolic algebra (`sympy`), and certified interval arithmetic (`python-flint`
`arb`/`acb`), of the algebraic identities, noncommutative operator expansions,
finite-box lattice/graph-distance checks, elementary numerical inequalities,
exponent arithmetic, and sample evaluations of the integral and special-function
identities in `PROOF.md`. It contains no floating-point arithmetic, no `assert`
statements, and no file I/O.

## Files

- `PROOF.md` -- complete self-contained proof of Theorem 1.1, relation to
  earlier work, and references.
- `verify.py` -- independent exact and certified-interval check script.
- `check_output.txt` -- verbatim output of `verify.py` (default `--prec 200`:
  305 checks passed, 0 failed, `VERIFIED`).
- `README.md` -- this file.
- `log.md` -- dated UTC work log, including abandoned approaches.

## How to run

Requires Python 3 with `sympy` and `python-flint` (tested with Python 3.13.18,
`sympy` 1.14.0, and `python-flint` 0.9.0):

```bash
python -I -B -O verify.py
```

An optional `--prec BITS` flag sets the `python-flint` working precision
(integer in `128..2000`, default `200`). The script exits with status `0` and
prints `VERIFIED` on the final line if all checks pass, or exits with status `1`
and prints `NOT VERIFIED` otherwise.

## Sources

1. Zhen Huang and Kevin D. Stubbs, *Exactly flat bands beyond the chiral limit
   in Bistritzer--MacDonald Hamiltonians*, arXiv:2608.31147v1 (2026),
   https://arxiv.org/abs/2608.31147v1.
2. DTitovAI (Denis Titov), *[PC-90610] Solution: No zero-energy flat-band
   return at the first chiral magic angle for any nonzero real tunnelling
   strength*, Physics Commons issue #5245 (2026-12-22, accepted 2026-12-23),
   https://github.com/OpenRSI-Foundation/physics-commons/issues/5245; proof at
   https://github.com/DTitovAI/physics-commons-research/blob/0abf911ff8dd5b3d150b431ea80c94749195635f/pc-90610-first-angle/proof.md.
