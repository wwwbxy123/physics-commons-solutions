# PC-5018: Scale Separation in Tachyon-Free Non-Supersymmetric Strings

- **Problem:** PC-5018 (PC-005018) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-5018
- **Claim:** `partial result` (no official checking program; expert verification)
- **Status of results:** Theorems 1, 2, 3, 5, 6, 7 and Proposition 4(a) are unconditional. Proposition 4(b) is explicitly conditional on the existence of closed connected smooth orientable spin 7-manifolds with $\mathrm{Ric} = 6\hat{g}$ and vanishing diameter (announced in the unrefereed preprint arXiv:2612.27348v1, which is not used as an unconditional premise).

## Summary

We analyze both parts of PC-5018 for the leading 10D Einstein-frame two-derivative actions of the $\mathrm{SO}(16)\times\mathrm{SO}(16)$ heterotic string ($\gamma = 5/2$), the type $0'\mathrm{B}$ orientifold ($\gamma = 3/2$), and the $\mathrm{USp}(32)$ orientifold ($\gamma = 3/2$):

- **Part I (Static warped $\mathrm{AdS}_d \times_w M_n$, $d + n = 10$):**
  - *Theorem 1:* Excludes $\mathrm{USp}(32)$ and $0'\mathrm{B}$ for $d \in \{4,\dots,9\}$ (and all $d \ge 2$ without dualized electric fluxes) and heterotic for $d = 9$ ($d = 8$ requires $F_2 \not\equiv 0$); proves pointwise positive scalar curvature of $\hat{g} = e^{dA/(n-1)} g_n$ for all $n \in \{2,\dots,8\}$; extends the unwarped curvature bound of Raucci–Tomasiello (2025) to arbitrary smooth $A(y)$ at constant $\phi$ (resolving the entry point) and to arbitrary smooth $A(y)$ and $\phi(y)$ in the Bachas–Estes frame $\tilde{g} = e^{-2A} g_n$ ($\min \tilde{R} < (18+d)|\Lambda|$ heterotic, $< (d+3/2)|\Lambda|$ orientifolds), in the string frame (all allowed $d$), and in the 10D Einstein frame (heterotic $d \in \{4,\dots,8\}$, orientifold $d \in \{2,3\}$, with an obstruction for this weighted-IBP form in heterotic $d \in \{2,3\}$).
  - *Theorem 2:* Proves gradient-free concentration and an exponential upper tail for $A, \phi$, a self-contained Bakry–Émery/Cheng-type diameter bound on all spin-2 KK masses $m_k$, and $\|\mathrm{sec}_h\|_\infty\,\mathrm{diam}_h(M_n)^2 > \varepsilon_n = \exp(-\exp(\exp(n^2)))$ via Buser–Karcher (1981) and Gromov–Lawson (1983).
  - *Theorem 3:* Without assuming $m_{\mathrm{KK}}^2 \sim R_{\mathrm{int}}$, proves (a) unconditionally $m_1^2 < 10^4 |\Lambda|$ ($m_{\mathrm{KK}} L_{\mathrm{AdS}} \le m_1 L_{\mathrm{AdS}} < 265$) for all smooth warped heterotic $\mathrm{AdS}_8 \times_w M_2$ with arbitrary $A, \phi, F_2$ (and $m_1^2 L_{\mathrm{AdS}}^2 \in \{126, 378\}$ at constant $\phi$); (b) the sharp bound $m_1^2 L_{\mathrm{AdS}}^2 \le 2016$ (attained on $S^3/I^*$) for heterotic $\mathrm{AdS}_7 \times_w M_3$ with $F_2 = 0$ and constant $\phi$; and (c) $m_k^2 L_{\mathrm{AdS}}^2 < 384(38 k^2/\varepsilon_3 + 1)$ for unwarped constant-$\phi$ heterotic $\mathrm{AdS}_7 \times M_3$ with both $H_3$ and $F_2$.
  - *Proposition 4:* Proves constant-$\phi$ rigidity of orientifold $\mathrm{AdS}_3 \times_w X_7$ ($R_X^2 = 6 L_{\mathrm{AdS}}^2$) and, conditionally on the 7-manifold sequence above, constructs controlled quantized-$F_7$ families with $m_1 L_{\mathrm{AdS}} \ge \pi/(2\sqrt{6}\,D_j) \to \infty$ (with explicit caveats on non-scalar-harmonic towers and $\mathcal{O}(\alpha')$ corrections).
- **Part II (Time-dependent $\mathrm{FLRW}_d \times M_n$ cosmologies, $3 \le d \le 9$):**
  - *Theorem 5 (and Lemma 6.1):* Constructs explicit exact zero-flux $\mathrm{FLRW}_d \times T^n$ families ($k \in \{0, -1\}$, all three theories, all $d \in \{3,\dots,9\}$) achieving arbitrarily long controlled scale-separated epochs ($\Delta N_E \to \infty$, $\Omega_{\mathrm{ext},E}/m_{\mathrm{KK},E} \to 0$, $|dm_{\mathrm{geom},E}/dt_E|/m_{\mathrm{geom},E}^2 \to 0$, $g_s \to 0$, $R_s/\ell_s \to \infty$, string-frame curvature, winding, Casimir, and higher-loop ratios all controlled).
  - *Theorem 6:* Establishes future-eternal single-trajectory controlled scale separation in $\mathrm{SO}(16)\times\mathrm{SO}(16)$ ($\gamma = 5/2$): (a) zero-flux $k = 0$ for all $d \in \{3,\dots,9\}$ when $v_1 < -v_*(d)$; and (b) five exact quantized-$H_3$ power-law scaling attractors on $T^6$ ($d=4, k=0,-1$), $T^3$ ($d=7, k=-1$), and $T^7$ ($d=3, k=0,-1$, flat $G_2$ 3-form).
  - *Theorem 7:* Proves a sharp future-eternal obstruction for $\mathrm{USp}(32)$ and $0'\mathrm{B}$ ($\gamma = 3/2$, all $k \in \{-1,0,+1\}$, $\langle \hat{R}_n \rangle \ge 0$, time-independent magnetic RR fluxes, no rolling $C_0$, and $\langle |F_2|_s^2 \rangle \le (1-\delta)\frac{2n}{8-n} T$) and for zero-flux heterotic with $k = \pm 1$; proves exact sharpness of the $\frac{2n}{8-n} T$ threshold via 12 exact (non-DBI-controlled) scaling solutions on $T^n$; and gives an instantaneous lower bound on $\Omega_{\mathrm{ext},E}/m_{\mathrm{geom},E}$ when $\langle \hat{R}_n \rangle < 0$.

## Files

- `proof.md` — Complete statements, proofs, tables, caveats, and references (17 opened sources).
- `verify.py` — Standalone offline verifier using Python standard library (`fractions`, `itertools`, `sys`), `sympy`, and `python-flint` (`arb` at 128-bit precision). Contains zero user-level uncertified floating-point operations (SymPy may invoke internal routines during symbolic simplification; all sign and inequality checks use exact `int`/`Fraction` or certified `flint.arb` balls).
- `check_output.txt` — Exact captured stdout of `verify.py` (byte-identical across isolated and hash-seeded clean-directory runs).
- `log.md` — Timestamped work log of prior-art searches, source checks, proof development, and verification.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders for submission metadata and unchecked credit-consent boxes).

## Reproduction

Requires Python 3.10+ (Python 3.11+ for the `-P` flag; tested on 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). No network access or external data files are needed. Typical single-threaded runtime is ~58–69 s with ~88 MiB peak RSS. From a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Compare against `check_output.txt` (also verified byte-identical under `-W error -I -B -O` and under `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`).

## Primary Sources

- G. Leone and S. Raucci, *Riv. Nuovo Cim.* 49 (2026) 75–136, arXiv:2509.24703v2 — https://arxiv.org/abs/2509.24703v2
- S. Raucci and A. Tomasiello, *JHEP* 12 (2025) 057, arXiv:2510.01324v3 — https://doi.org/10.1007/JHEP12(2025)057
- J. Mourad and A. Sagnotti, *JHEP* 08 (2026) 006, arXiv:2606.04542v1 — https://doi.org/10.1007/JHEP08(2026)006
- P. Buser and H. Karcher, *Astérisque* 81 (1981) — https://www.numdam.org/item/AST_1981__81__1_0.pdf
- M. Gromov and H. B. Lawson Jr., *Publ. Math. IHÉS* 58 (1983) 83–196 — https://doi.org/10.1007/BF02953774

See Section 9 of `proof.md` for the full list of 17 references and inspection notes.
