# PC-10339: Dispersive Bootstrap Bounds on the Planar QCD Gluon Condensate

- **Problem:** PC-10339 (`PC-010339`), `https://openrsi.foundation/openrsi-physics/#commons/p/PC-10339`
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`). A standalone offline exact and ball-arithmetic verifier is provided in `verify.py`, with its exact captured output in `check_output.txt`.

## Summary

We analyze whether finite-energy Shifman–Vainshtein–Zakharov (SVZ) and spacelike dispersive bootstrap sum rules in the planar mixed system $(\Pi(s), F(s), M(s, u))$ of four-dimensional massless $SU(N)$ QCD ($N \to \infty$, $\lambda = 4\pi \alpha_s N$ fixed, $N_f \ge 1$ for $\Pi$-alone bounds, $N_f \ge 2$ for mixed bounds) bound the normalized gluon condensate $\hat c_4 = 24\pi^2 C_4 / (N M^4)$ (and the three-loop RGI condensate $\hat g_{\mathrm{RGI}} = \pi^2 G_{\mathrm{RGI}} / (N M^4)$), where $M = m_\rho$.

Every finite-scale bound is a **conditional statement** under four explicit hypotheses defined in `proof.md`, Section 2.3 (with $\tau = m^2/M^2 \ge 1$, $\phi = 24\pi^2 f_\pi^2 / (N M^2)$ in the $f_\pi \simeq 92\text{ MeV}$ convention, $\hat o_6 = 24\pi^2 \mathcal{O}_6 / (N M^6)$, $b_0 = F(0) = 1$, $\hat b_1 = \frac{1}{6}\langle r_\pi^2\rangle M^2$, $\mu_B = \Lambda_{\overline{\mathrm{MS}}}$, $t_2 = (M_2/M)^2 \ge 1$, and dimensionless spectral measures $d\hat\mu, d\hat\nu_J, d\sigma$ and $d\hat s = \sqrt{\phi}\,d\sigma$ from Lemma 2.1):

- **`(H_disp)` (planar dispersive axioms):** $\hat\Pi(z)$ is meromorphic with simple poles on a discrete subset of $[1, \infty)$ and $d\hat\mu \ge 0$ obeying $\int_1^\infty \tau^{-2}\,d\hat\mu < \infty$ (sufficient for $\Pi$-alone bounds at all $N_f \ge 1$; for $N_f = 1$, $F \equiv 0$). For mixed bounds ($N_f \ge 2$), $F(z M^2)$ is meromorphic with simple poles on a discrete subset of $[1, \infty)$ and $F(0) = 1$; $M(s, u) = M(u, s)$ has Adler zero $M(0, 0) = 0$, $g_{1,0} = 1/(2 f_\pi^2) > 0$, only discrete simple poles on $[M^2, \infty)$ for fixed $u \le 0$, $d\hat\nu_J \ge 0$ and $2\times 2$ spin-1 positivity (Lemma 2.1), once-subtracted Regge boundedness $M(s, u)/s \to 0$ and $M(s, -s-t)/s \to 0$ along pole-avoiding circles for $u, t \le 0$ near $0$ (extended to $u \in [-t_2 M^2/2, 0]$ in Theorem 4.2(c)), and finite moments $\sum_{J=0}^\infty \int_1^\infty (J(J+1)/\tau)^{n_{\max}-1}\,d\hat\nu_J < \infty$ up to the used order $n_{\max}$.
- **`(H_OPE)` (finite-scale FESR matching):** at a pole-free scale $x = \Lambda^2/M^2 > 1$ and fixed perturbative moments $\hat I_\ell$, the truncated moments $m_{\ell-1} = \int_{[1, x)} \tau^{\ell-1}\,d\hat\mu$ satisfy $m_0 = \hat I_1 + \hat R_1$, $m_1 = \hat I_2 - \hat c_4 + \hat R_2$, and $m_2 = \hat I_3 + \hat o_6 + \hat R_3$ (or, in the three-loop RGI scheme at $\mu = \Lambda$ with $K_0 = K_{\mathrm{RGI}}(a(\Lambda), 0)$ and $\eta = -\frac{35}{6} a(\Lambda)^2$, $\hat c_4$ terms replaced by $-(\eta/x)\hat g_{\mathrm{RGI}}$, $-K_0 \hat g_{\mathrm{RGI}}$, and $+\eta x \hat g_{\mathrm{RGI}}$ in $m_0, m_1, m_2$, so $W_1$ carries $(K_0 - \eta)\hat g_{\mathrm{RGI}}$ and $W_2$ carries $2 x K_0 \hat g_{\mathrm{RGI}}$), with integrated envelopes $\lvert\hat R_\ell\rvert \le \varepsilon_\ell$ and/or pinched-weight envelopes $\lvert\hat R_{W_p}\rvert \le \varepsilon_{W_p}$ for $W_p(\tau) = (x - \tau)^p$ collecting omitted perturbative orders, the $u = 2$ IR renormalon prescription, higher-dimension logarithmic terms, and planar quark-hadron duality violations (illustrative digamma-comb benchmark: $\varepsilon_{W_1} = 1/3$, $\varepsilon_{W_2} = 2/(9\sqrt{3})$).
- **`(H_F)` (finite-scale form-factor arc envelopes):** on $\lvert z\rvert = x$, the contour arcs $\hat R_{F,k}(\Lambda) = \frac{1}{2\pi i}\oint_{\lvert z\rvert = x} z^{-k-1} F(z M^2)\,dz$ satisfy $\lvert\hat R_{F,k}(\Lambda)\rvert \le \varepsilon_{F,k}$ for $k = 0$ (and $k = 1$ when $\hat b_1$ is used), giving $\lvert b_0^{(\Lambda)} - 1\rvert \le \varepsilon_{F,0}$ and $\lvert\hat b_1^{(\Lambda)} - \hat b_1\rvert \le \varepsilon_{F,1}$.
- **`(H_SL)` (spacelike Adler and Borel matching):** at $q = Q^2/M^2 > 0$, $\hat D_1, \hat D_2$ match their perturbative plus $\hat c_4, \hat o_6$ OPE (or three-loop RGI $(2 K_0 + \eta, 6 K_0 + 5\eta)\hat g_{\mathrm{RGI}}$ at $\mu = Q$) up to $\lvert\hat R_{D,k}(q)\rvert \le \varepsilon_{D,k}$ ($k = 1, 2$); at $b = M_B^2/M^2 > 0$, Borel moments $\hat L_k(b) = \int_1^\infty \tau^k e^{-\tau/b}\,d\hat\mu$ match up to $\lvert\hat R_{B,k}(b)\rvert \le \varepsilon_{B,k}$ ($k = 0, 1, 2$); and mixed spacelike bounds assume the once-subtracted dispersion relation $F(z M^2) - 1 = z \int_1^\infty d\sigma(\tau)/(\tau - z)$.

Under these hypotheses, the main results are:

1. **Asymptotic unboundedness (Theorem 3.1):** Without a finite-scale matching envelope, an explicit meromorphic triple with finite spin at every pole realizes every $\hat c_4 \in \mathbb{R}$, $\phi > 0$, and $\hat b_1 \in \mathbb{R}$ with vanishing dimension-two term. Without $M$ (unconstrained $\phi$), $(\Pi, F)$ does not tighten $\Pi$-alone bounds.
2. **Duality-violation benchmark and $\Pi$-alone bounds (Proposition 3.2, Theorem 3.3):** On the Shifman digamma comb, pinched FESR remainders obey $\hat R_{W_p}(2K+\theta) = -\frac{2^{p+1}}{p+1} B_{p+1}(\frac{1+\theta}{2})$ (independent of $K$), whereas unpinched $\hat R_2 = O(x)$ and $\hat R_3 = O(x^2)$. Exact 1-, 2-, 3-moment, and purely pinched $(W_1, W_2)$ bounds are proved with 1- and 2-pole realizations on $[1, x)$.
3. **All-spin, all-mass spin-1 crossing bounds (Theorem 4.2):** Closed-form $n_{\max}=3$ affine-profile bounds ($63/79$ at $t_2 = 1$, $(2t_2+3)/(3t_2+3)$ for all $t_2 \ge 1$); nine exact-rational dual certificates verified over all spins and masses via 1D and two-rectangle 2D Bernstein subdivision (including $C = 310671/400000 = 0.7766775$, within $3.4402 \times 10^{-6}$ of $c_1^* = (9\ln 2 - 6)/(1 - \ln 2)$, and $C = 5053/8000 = 0.631625$ for $M_2/M = 33/20$); a closed-form finite-$M_2$ bound converging to $1/3$ as $M_2/M \to \infty$; and two four-integer three-mass primal infinite-spin-tower (IST) amplitudes proving $\chi_0^{\max}(x) > 310671/400000$ for $x > 387/250$ and $x > 4$.
4. **Mixed $(\Pi, F, M)$ bounds (Lemma 5.1, Theorems 5.2–5.5):** Three-regime analysis for $(b_0, f_\pi)$ alone (with a closed-form affine-profile tightening and proved nonemptiness of the ungapped crossing-active window at $x = 1.549$); pinched $W_1$, exact $\{1, t_*\}$ and $\{1, x\}$ two-pole bounds, and 31 exact-rational mixed dual/infeasibility tuples when $\hat b_1 = \frac{1}{6}\langle r_\pi^2\rangle M^2$ is included; a $3\times 3$ Schur–Hankel three-moment bound and doubly-pinched $W_2$ bound (with exact cancellation of the three-loop logarithmic Wilson-coefficient term $\eta$); and purely spacelike Adler and Borel bounds avoiding timelike contour crossing.
5. **Conditional truncated-model benchmarks (`proof.md`, Section 6):** Five-loop planar $\overline{\mathrm{MS}}$ FOPT, five-loop $\beta$, three-loop $C_{GG}$, scale variation $\mu = \xi \Lambda$, $\pm 1\sigma$ lattice bands, and explicit nonzero-remainder envelopes, all certified in 256-bit `arb` ball arithmetic (outward-rounded to four decimals).

## Method and Verification

Candidate dual functionals were discovered numerically using linear and second-order-cone programming (SciPy/HiGHS, CVXPY/Clarabel) and rounded to exact rationals. The standalone verifier `verify.py` does not rely on any numerical solver or floating-point arithmetic: it uses only `int`, `fractions.Fraction`, `sympy`, and `python-flint` (`fmpq`, `arb`, `acb`), contains no float literals, no `float()` calls, and no `assert` statements (all 7,208 checks use a strict `require()` raising `RuntimeError`), and certifies:
- all symbolic algebraic, flavor-trace, five-loop pQCD, three-loop $C_{GG}$, digamma-comb, null-constraint, and moment-problem identities;
- all 9 crossing certificates (1D and 2D exact `fmpq` Bernstein subdivision, zero spin/mass truncation) and all 31 mixed dual/infeasibility tuples (130 total 1D Bernstein nodes);
- both three-mass primal IST amplitudes (exact `fmpq` tail bounds plus 512-bit `arb` finite-spin checks);
- all 48 RGE coupling brackets of width $10^{-24}$ via `acb.integral` and strict monotonicity;
- every outward-rounded benchmark interval and reference constant in `proof.md`.

## Files

- `proof.md` — Complete self-contained proofs, prior-art comparison table, conditional benchmark tables, limitations, and references.
- `verify.py` — Standalone offline exact and ball-arithmetic verifier (all certificates embedded as integer pairs).
- `check_output.txt` — Exact stdout captured from `verify.py` (177 lines, 16,625 bytes, 0 bytes stderr; byte-identical across 4 isolated replays).
- `log.md` — Timestamped (UTC) research, literature-search, and verification log.
- `issue_draft.md` — Draft Physics Commons solution issue (not posted; identity/materials/tools/trajectory fields left as placeholders, consent boxes unchecked).
- `README.md` — This file.

## Sources

Key opened sources include the posed-problem preprint Albert, Kosva, and Rastelli (arXiv:2606.19420v1, unrefereed; not used as a premise) and published works by Albert and Rastelli (arXiv:2203.11950v2), Fernandez et al. (arXiv:2211.12488v1), Karateev, Kuhn, and Penedones (arXiv:1912.08940v3), Caron-Huot and Van Duong (arXiv:2011.02957v2), Arkani-Hamed et al. (arXiv:2201.11575v1), Herzog et al. (arXiv:1701.01404v2, arXiv:1707.01044v2), Brüser, Hoang, and Stahlhofen (arXiv:2408.03989v2), Benitez-Rathgeb et al. (arXiv:2202.10957v2), Bonanno et al. (arXiv:2508.05446v2), Butti and González-Arroyo (arXiv:2311.18696v1, conference proceedings), Gubler and Satow (arXiv:1812.00385v2), Golterman and Peris (arXiv:hep-ph/0101098v1), Beneke (arXiv:hep-ph/9807443v2), Maltman (arXiv:hep-ph/9901239v1), Benmerrouche, Orlandini, and Steele (arXiv:hep-ph/9507304v1), Catà, Golterman, and Peris (arXiv:0803.0246v2), Shifman (arXiv:hep-ph/0009131v1), and Colangelo and Khodjamirian (arXiv:hep-ph/0010175v1). Full bibliographic details, DOIs, and separation of opened vs. unopened classic references appear in `proof.md` (References) and `issue_draft.md`.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` 1.14.0, and `python-flint` 0.9.0. From a directory containing `verify.py` (with `python3` pointing to that environment; runs in roughly 17–18 seconds on one CPU core and under 1.5 GiB virtual memory):

```bash
env -i PATH="$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=11 python3 -W error -I -B verify.py > out.txt
cmp out.txt check_output.txt
```

To verify that all checks remain active under bytecode optimization and across hash seeds, also run with `-W error -I -B -O` and `-W error -B -s -P -O` (`PYTHONHASHSEED=11` and `22`).
