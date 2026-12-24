# PC-90759: Partial results on the periodic Lorentz gas with infinite horizon

## Result and scope

This package contains an **unconditional partial result** for PC-90759 (OpenRSI-Foundation/physics-commons#5796). The main Task — proving or disproving (A) and (B) for $d \ge 3$ — remains **open**, along with Milestones 1–4, Milestone 5(a) in $d \ge 3$, and Milestone 5(b). No unproved hypotheses or unrefereed preprints are used in any proof.

Proved in `PROOF.md`:

- **Theorem 1** ($d = 2$, $L = \mathbb{Z}^2$, $\mathcal{H} \neq \emptyset$): logarithmic-step contraction $\|\hat{R}(ib)^m\|_b \le 2 C_0 \exp(-c(\theta, \delta_*) m / \ln(|b|+2))$ for all $|b| \ge \delta_* > 0$ and $m \ge 0$ of the twisted transfer operator on the Gibbs–Markov quotient of the Young tower.
- **Theorem 2** ($d = 2$, $L = \mathbb{Z}^2$, $\mathcal{H} \neq \emptyset$): Dettmann's Conjecture 3 with a power saving, $\bigl|\int_{\{\tau < t\}} \phi_1\,(\phi_2 \circ \Phi_t)\,d\mu\bigr| \le C \|\phi_1\|_{C^\eta}\|\phi_2\|_{C^\eta} t^{-1-\delta} = o(F(t))$ for zero-mean $\phi_1, \phi_2 \in C^\eta(M)$ ($\eta \in (0, 1]$, $\delta \in (0, 1/4]$), and $\rho_{\phi_1, \phi_2}(t) = O(t^{-1})$ for all $\phi_1, \phi_2 \in C^\eta(M)$, including the velocity components $v_1, v_2$. This resolves **Milestone 5(c)** on $\mathbb{T}^2 = \mathbb{R}^2/\mathbb{Z}^2$ (and the $d = 2$ case of Milestone 5(a) on $\mathbb{T}^2$, since $\mathcal{H} \neq \emptyset \iff F(t) > 0$ for all $t > 0$ in $d = 2$).
- **Corollary 3** ($d = 2$, $L = \mathbb{Z}^2$, $\mathcal{H} \neq \emptyset$): exact velocity autocorrelation $C_{ij}(t) = D^{\mathrm{Det}}_{ij} t^{-1} + O(t^{-1-\delta})$ and $\int_M \Delta_i(t)\Delta_j(t)\,d\mu = 2 D^{\mathrm{Det}}_{ij} t \ln t + 2 B_{ij} t + O(t^{1-\delta})$, yielding the $d = 2$ analogue of (A).
- **Theorem 4** (all $d \ge 2$, arbitrary rank-$d$ lattice $L$, $\mathcal{H} \neq \emptyset$): exact collision-free velocity autocorrelation $D^{\mathrm{Det}}_{ij} t^{-1} + o(t^{-1})$ ($O(t^{-2})$ in $d = 2$), Green–Kubo reduction of (A) to $C^{\mathrm{coll}}_{ij}$, linear lower bound $\liminf_{t\to\infty} t^{-1}\int_M \langle \xi, \Delta(t)\rangle^2\,d\mu \ge \langle \xi, D^{\mathrm{Det}}\xi\rangle$, and billiard-map free-flight tail and truncated second-moment asymptotics.
- **Theorem 5** (all $d \ge 3$, arbitrary rank-$d$ lattice $L$, $\mathcal{H} \neq \emptyset$): proof of Conjecture C of Nándori–Szász–Varjú (the next free flight $\tau_1 = \tau \circ \Phi_\tau$ is typically of order $\tau^{1/d}$ and $t^{1/d}$ given $\tau > t$), and $\mu(\{N(t) = 1\}) = o(t^{-1}) = o(F(t))$, reducing (A) in $d \ge 3$ to orbits with $N(s) \ge 2$ collisions.

## Method

In $d = 2$, the exact billiard contact-form identity $dh = f^*\alpha - \alpha$ ($\alpha = \sin\varphi\,dr$) expresses the phase difference between two inverse branches of the Young-tower quotient as the symplectic area of a vertically simple rectangle up to $O(\gamma^{n_0})$. A third vertically separated cylinder gives a uniform lower bound on that area in terms of $\bar{\mu}$, yielding an $L^1$ cylinder-average contraction in $O(\ln |b|)$ steps without a Dolgopyat cone. Splitting the correlation of the returning part $g(t) = \rho(t) - J_0(t)$ into a mollification error at scale $\epsilon = t^{-2/\eta}$, a high-frequency part (split at $N = \lfloor (\ln t)^3\rfloor$ returns, where Theorem 1 gives $\exp(-c_2(\ln t)^2)$ decay), and a low-frequency part (handled by smooth flow-direction deconvolution, a $C^{1, 3/4}$ spectral decomposition, a weighted Fourier-decay norm $\mathcal{W}$, and zero-mean pole cancellation) proves $g(t) = O(t^{-3/2})$ for arbitrary $C^\eta(M)$ observables; comparing $J_0(t)$ with $\{\tau \ge t\}$ via Lemma 9.8 of Bálint–Butterley–Melbourne yields $O(t^{-1-\delta})$.

In $d \ge 3$, Theorem 5 combines the Bourgain–Golse–Wennberg lattice-ball bound (bounding penetration depth above by $O(v_d^{2/d})$), a one-dimensional fiber Jacobian bound along local $C^3$ scatterer graphs (bounding $-v'_d$ below by $\Omega(v_d^{1/d})$), collision-free exit across the slab, and Weyl equidistribution on the opposite boundary slice (bounding $\tau_1$ above by $O(v_d^{-1/d})$). Time-reversibility then yields $\mu(\{N(t) = 1\}) = o(t^{-1})$.

## Files

- `PROOF.md` — full self-contained proofs, relation to earlier work, role of computation, and references.
- `verify.py` — independent symbolic, interval-arithmetic, and deterministic numerical cross-checks (all proofs in `PROOF.md` are purely analytical; `verify.py` ends with `VERIFIED` or `NOT VERIFIED` and exits with code 2 on extra CLI arguments).
- `check_output.txt` — exact stdout produced by `verify.py`.
- `log.md` — dated UTC work log, including abandoned approaches and all opened sources with SHA-256 digests.
- `README.md` — this file.

## How to run

Requires Python 3 (tested on Python 3.13.18) with `sympy` (1.14.0) and `mpmath` (1.3.0). From the directory containing `verify.py`, run:

```sh
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
```

(Replace `python3` with the Python interpreter of your virtual environment if `sympy` and `mpmath` are installed there.) Compare stdout with `check_output.txt`; both normal mode and `-O` produce identical output, and passing an extra argument (such as `--extra`) exits with status 2.

## Sources

All proofs depend logically only on:

- P. Bálint, O. Butterley, and I. Melbourne, *Polynomial decay of correlations for flows, including Lorentz gas examples*, Commun. Math. Phys. 368, 55–111 (2019), arXiv:1710.02671v4.
- P. Nándori, D. Szász, and T. Varjú, *Tail asymptotics of free path lengths for the periodic Lorentz process. On Dettmann's geometric conjectures*, Commun. Math. Phys. 331, 111–137 (2014), arXiv:1210.2231v3.

Additional sources cited for context are listed in `PROOF.md` Section 7; the full list of inspected PDFs and queries is in `log.md`.
