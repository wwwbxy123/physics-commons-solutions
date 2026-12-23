# PC-90671: Efimov's geometric law for three identical bosons with finite-range resonant pair potentials

## Result

This package contains a complete, self-contained proof of Theorem 1.1 in `PROOF.md`, establishing Milestones 1, 2 (the full Task), and 3 of PC-90671 (proposal issue #5274).

For every real-valued, radial, nonpositive, not identically zero $V_0 \in C_c^\infty(\mathbb{R}^3)$, with $\lambda_0 = \sup\{\lambda > 0 : -\Delta + \lambda V_0 \ge 0\}$ and $V = \lambda_0 V_0$, the restriction $H_{\mathcal{H}_0}$ of the three-boson Schrödinger operator
$$H = -\Delta_x - \frac{3}{4}\Delta_y + V(x) + V\!\left(y - \frac{x}{2}\right) + V\!\left(y + \frac{x}{2}\right)$$
to the $SO(3)$-invariant bosonic subspace $\mathcal{H}_0 \subset L^2_{\mathrm{sym}}(\mathbb{R}^6)$ (domain $\mathcal{H}_0 \cap H^2(\mathbb{R}^6)$) is self-adjoint, bounded below, and has purely discrete negative spectrum consisting of infinitely many eigenvalues $E_1 \le E_2 \le \cdots < 0$ (listed in nondecreasing order and repeated according to multiplicity). There exists a constant $E_* > 0$ (depending on $V$) such that
$$E_n = -E_* e^{-2\pi n / s_0}\Bigl(1 + O\bigl(e^{-\pi n / (16 s_0)}\bigr)\Bigr) \qquad \text{as } n \to \infty,$$
where $s_0 \in [1.006237825102781, 1.006237825102782]$ is the unique positive root of $s \cosh(\pi s / 2) = \frac{8}{\sqrt{3}}\sinh(\pi s / 6)$. In particular, $E_n = -E_* e^{-2\pi n / s_0}(1 + o(1))$ (Milestone 3),
$$\lim_{n \to \infty} \frac{E_{n+1}}{E_n} = e^{-2\pi / s_0} \in [0.001941615613, 0.001941615614]$$
(Milestone 2), and there exists $n_0 \ge 1$ such that $E_n$ is simple and $\frac{1}{1000} \le E_{n+1}/E_n \le \frac{3}{1000} < 1$ for all $n \ge n_0$ (Milestone 1, with $c = 1/1000$, $C = 3/1000$, and e.g. $V_0(x) = -e^{-1/(1 - \lvert x \rvert^2)}\mathbf{1}_{\lvert x \rvert < 1}$).

## Method

An exact symmetrized Faddeev–Birman–Schwinger factorization and a holomorphic, complex-symmetric two-body Schur factorization on a small sector around $\kappa \in (0, \infty)$ ($E = -\kappa^2$) reduce $\ker(H_{\mathcal{H}_0} + \kappa^2)$ to $\ker \mathcal{L}(\kappa)$ on $L^2(\mathbb{R}_t) \oplus \mathcal{Q}$, with $t = -\log \lvert p \rvert$. In the intermediate logarithmic window $0 \ll t \ll L = \log(1/\kappa)$, $\mathcal{L}(\kappa)$ approaches the Efimov convolution operator $I - M$, whose symbol $\sigma(s) = G(s)/\cosh(\pi s / 2)$ is certified by `verify.py` (using `python-flint` ball arithmetic) to have no zeros of $G$ in $\lvert \mathrm{Im}\, s \rvert \le 2$ other than $\pm s_0$ and winding number $-1$ along $\mathrm{Im}\, s = 1/8$. A self-contained weighted Wiener–Hopf factorization yields Fredholm index $-1$ and scattering phases $\delta_{\mathrm{UV}}$ and $\delta_{\mathrm{IR}}$ for the UV and IR limiting operators (with $\ker_{L^2}\mathcal{L}_{\mathrm{IR}}(1) = \{0\}$ proved via an exact resolvent identity and dilation continuity, and a holomorphic IR Wronskian obtained by the identity theorem). Any finite-dimensional decaying UV kernel ($d \ge 0$) is handled unconditionally by bootstrapping across the simple pole of $\sigma$ at $s = i$ to $e^{-5t/4}$ decay, obtaining genuine zero-energy eigenfunctions $\Psi_j \in \mathcal{H}_0 \cap H^2(\mathbb{R}^6)$ with strictly positive definite Gram matrix $G_0$. A tent-weighted two-end Grushin gluing and basis-changed Schur elimination of $-\kappa^2(G_0 + o(1))$ reduce $\ker \mathcal{L}(\kappa)$ to a holomorphic $2 \times 2$ matrix of rank at least $1$, and Rouché's theorem isolates a unique, real, simple eigenvalue near each $\Lambda_k = (k\pi + \delta_{\mathrm{IR}} - \delta_{\mathrm{UV}})/s_0$ and none between windows.

## Files

- `PROOF.md`: Complete proof of Theorem 1.1 (Sections 1–9), including the summary of certified checks, the parameter-dependence table, and relation to earlier work.
- `verify.py`: Standalone rigorous verifier (Python 3 standard library plus `python-flint` `arb`/`acb`; no floating-point literals, no `assert` statements, no file I/O) reproducing all seven checks cited in `PROOF.md`.
- `check_output.txt`: Exact stdout of `verify.py` run with `-I -B -O` at the default `--prec 128` (Python 3.13.18, `python-flint` 0.9.0; 0.938 s reported, 1.24 s wall, 36404 kB peak RSS, exit 0, ending in `VERIFIED`).
- `README.md`: This overview.
- `log.md`: Dated UTC work log, including failed attempts and independent audit results.

## How to run

Requires Python 3 and `python-flint` (tested with Python 3.13.18 and `python-flint` 0.9.0). From this directory, run:

```bash
python -I -B -O verify.py
```

Optional working precision (ASCII integer in `64..1024`, default `128`):

```bash
python -I -B -O verify.py --prec 256
```

The script exits with status `0` and prints `VERIFIED` on the final line if all seven checks pass, or exits nonzero (printing `NOT VERIFIED` on verification or range failure, or status `2` on invalid CLI syntax). Outputs at `--prec 64`, `--prec 128`, and `--prec 256` match byte-for-byte apart from the `prec` header and elapsed time.

## Sources (directly opened)

- **[FFT]** D. Fermi, D. Ferretti, and A. Teta, *Rigorous derivation of the Efimov effect in a simple model*, Lett. Math. Phys. 113(6): 113 (2023), doi:10.1007/s11005-023-01734-3, arXiv:2306.12157v1.
- **[BFT]** G. Basti, D. Ferretti, and A. Teta, *A Zero-Range Model for the Efimov Effect in the Born-Oppenheimer Approximation*, Complex Anal. Oper. Theory 20(4): 110 (2026), doi:10.1007/s11785-026-01965-x, arXiv:2601.20762v1.
- **[BCFT]** G. Basti, C. Cacciapuoti, D. Finco, and A. Teta, *Three-Body Hamiltonian with Regularized Zero-Range Interactions in Dimension Three*, Ann. Henri Poincaré (2022), doi:10.1007/s00023-022-01214-9, arXiv:2107.07188v2.

Earlier historical works listed in the PC-90671 proposal were not opened directly (only the arXiv:1610.09805v3 abstract of Naidon and Endo was inspected); see Section 9 of `PROOF.md` for full disclosure. The proof does not rely on any of them.
