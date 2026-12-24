# PC-7567: Microscopic Index Test of the First Higher-Derivative Correction for a Flat Black Lens

- **Problem:** PC-7567 (PC-007567) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-7567
- **Claim:** `partial result`
- **Verification mode:** Expert review (`no checking program for this problem`), accompanied by a standalone offline exact-arithmetic verifier (`verify.py`).

## Summary of Results

We test the Cassani–Turetta on-shell action prediction (arXiv:2606.16986v2, Eq. (4.24), $\sigma = 1$),
$$I_{\mathrm{lens}}(\varphi; \omega_1, \omega_2; q) = F(\varphi; \omega_1, \omega_2) - F(\varphi - \omega_2 q; \omega_1 + 2\omega_2, \omega_2), \qquad \omega_1 + \omega_2 = 2\pi i,$$
including its conjectured four-derivative $k_I$ term, for the asymptotically flat supersymmetric $L(2,1)$ black lens across three flat-space microscopic realizations (distinct from the settled two-derivative decoupled $\mathrm{AdS}_3 \times S^3 \times K3$ analysis of arXiv:2608.25438v3):

1. **Exact 4D–5D OSV/Mukai-vector identity and constrained Legendre transform (`proof.md`, Section 2; unconditional).** For arbitrary $N$, $k_{IJK} = \kappa_{IJK}$, and $k_I = -\frac{1}{2} c_{2,I}$, setting $\omega_2 = -u^0$ and $\varphi^I = -u^I - i\pi q^I$ removes the apparent $\omega_2 = 0$ pole and maps the lens entropy functional identically (to all orders in $k_I$) to the genus-$0+1$ OSV/CDWM functional of the $p^0 = 2$ center $\Gamma_1$ in the $(+2, -1)$ split $\Gamma_{\mathrm{tot}} = \Gamma_1 + \Gamma_2$ with $\Gamma_2 = -e^q(1 + c_2/24)$, plus $i\pi(\langle \Gamma_2, \Gamma_1\rangle - 2 J_R)$ where $\langle \Gamma_2, \Gamma_1\rangle = d \cdot q - m - \chi(\mathcal{O}_X(q))$. The exact reality constraint is $2 J_1 = d \cdot q - \chi(\mathcal{O}_X(q))$. With $D_I = d_I - \frac{1}{4} k_{IJK} q^J q^K$, $M = m - \frac{1}{2} d \cdot q$, $\frac{1}{2} k_{IJK} y^J y^K = D_I$, $V = \frac{1}{6} k_{IJK} y^I y^J y^K$, and $\Delta = \sqrt{2 V^2 - M^2} > 0$, the nondegenerate saddle gives $S_0 = 2\pi \Delta$ and $\delta S = \frac{\pi}{6}\frac{k_I y^I}{V}\frac{M^2}{\Delta} = -\frac{\pi}{12}\frac{c_{2,I} y^I}{V}\frac{M^2}{\Delta}$ (vanishing identically at $M = 0$, uniquely at $p^0 = 2$ among $p^0 > 0$).
2. **Flat-space Type IIB D1–D5–P on $T^4 \times S^1$ and $K3 \times S^1$ (`proof.md`, Section 3).** We construct two infinite pairwise-coprime families of Kunduri–Lucietti $L(2,1)$ black lenses and prove global stable causality ($g^{tt} < 0$ on all of $r > 0$, including $r_1 = 0$) via exact 30-term Bernstein-type certificates. On $T^4 \times S^1$ ($k_I = 0$), $C_6 = 0$ identically for all $K \ge 1$ on Family A, and $\lvert C_6 \rvert < e^{S_{\mathrm{lens}}}$ for all $K \ge 1$ on Family B ($S_{\mathrm{lens}}/S_{\mathrm{BMPV}} \to \sqrt{44/31}$). On flat-space $K3 \times S^1$ ($k = (0, 0, -12)$, including center-of-mass/hair modes), an exact contour-shift theorem reduces $C_2$ on Family A solely to $\frac{1}{2} + \frac{1}{2}$-BPS $p_{24}$ residues, giving $\lvert C_2 \rvert < \exp(\pi(1120 K^2 + 100 K + 20)) < e^{S_{\mathrm{lens}}}$ for all $K \ge 4$. In the 4D $K3 \times T^2$ lift, $(\Gamma_1, \Gamma_2)$ is a $\frac{1}{4} + \frac{1}{2}$-BPS pair with linearly independent $(P_1, Q_1, P_2)$ (codimension-$4$ probe-level non-contribution) and unit torsion $\gcd(Q_1 \wedge P_1) = 1$, while the $n_2 = 1$ Humbert-divisor saddle of $1/\Phi_{10}$ for the *isolated* center $\Gamma_1$ matches $S_{\mathrm{lens}} = 2\pi\sqrt{2 D_1 D_2 D_3 - M^2 D_3/(D_3 - 2)}$ to all orders in $k_3 = -12$.
3. **Eight-supercharge M-theory on smooth elliptic CY$_3$ and the Schoen manifold (`proof.md`, Section 4).** An exact relative Fourier–Mukai transform maps $\Gamma_1$ for every $q^1 \in \mathbb{Z}$ (even and odd) to a $p'^0 = 0$ MSW D4–D2–D0 charge whose Cardy entropy matches $S_0 + \delta S$ at $O(RS)$ and $O(R)$ (remainder $O(R/S)$) iff $k_\alpha = -\frac{1}{2} c_{2,\alpha}$ on the base. On the Schoen manifold $X = B_1 \times_{\mathbb{P}^1} B_2$ ($\pi_1 = 1$, $h^{1,1} = 19$, $\chi = 0$), a uniform family of integral, primitive, regular, stably causal lenses with verified two-derivative split attractor flows across both fibrations $\pi_1, \pi_2$—conditional on the four explicitly stated standard $\mathcal{N}=2$ hypotheses (H1)–(H4)—matches $S_{\mathrm{lens}}$ and the inverse Legendre transform exponent $-I_{\mathrm{lens}}$ through the $k_I$ order in the iterated Cardy limit, uniquely fixing all $19$ components of $k_I$ to $-\frac{1}{2} c_{2,I}$.

See `proof.md` Section 5.1 for the full table of what is unconditional versus conditional and why the claim is `partial result`.

## Files

- `proof.md` — Complete, self-contained proof, exact certificates, limitations, and 23 verified references (arXiv PDF/HTML versions inspected, not publisher-typeset PDFs; Crossref `filter=updates:` returned 0 on all 21 journal DOIs).
- `verify.py` — Standalone offline exact-arithmetic verifier using only Python stdlib (`__future__`, `fractions`, `sys`) and SymPy (no user-level floats, no float literals, no `evalf` calls, no `assert` statements; all inequalities checked on exact `int`/`Fraction`; no claim is made about SymPy internals outside the calls issued).
- `check_output.txt` — Exact captured output of `verify.py` from a clean directory (byte-identical across all four invocation modes below).
- `log.md` — Timestamped work log covering prior-art/collision checks, literature verification, attempts/fixes, and verification runs.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (with contributor/tool/materials/trajectory placeholders and unchecked consent boxes).

## Reproduction

Requires Python 3.13 (tested with 3.13.18) and SymPy (tested with 1.14.0). From a clean directory containing `verify.py`, run:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

(If SymPy is installed in a virtual environment, invoke that environment's `python` binary directly so `-I` locates its `site-packages`.) All four runs exit with status `0` and produce output byte-identical to `check_output.txt`.

## Primary Sources

Full bibliographic details and all 23 references appear in `proof.md` Section 5.2. Key sources:
- Cassani & Turetta (2026), arXiv:2606.16986v2 — https://arxiv.org/abs/2606.16986
- Kunduri & Lucietti (2016), Phys. Rev. D 94, 064007 — https://arxiv.org/abs/1605.01545
- Cassani, Ruipérez & Turetta (2025), SciPost Phys. 19, 134 — https://arxiv.org/abs/2507.12650
- Cassani, Ruipérez & Turetta (2026), JHEP 12 (2026) 200 — https://arxiv.org/abs/2608.25438
- Alexandrov, Klemm & Pioline (2026), SciPost Phys. 21, 118 — https://arxiv.org/abs/2605.19552
- Dabholkar, Gomes, Murthy & Sen (2011), JHEP 04 (2011) 034 — https://arxiv.org/abs/1009.3226
- Denef & Moore (2011), JHEP 11 (2011) 129 — https://arxiv.org/abs/hep-th/0702146
