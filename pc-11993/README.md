# PC-11993: Five-Point Local Constructions and Six-Point Obstructions for the 4D Uniform-Mass Double Copy

- **Problem:** PC-11993 (PC-011993), *A local double copy for intrinsically four-dimensional massive gravity*
- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11993
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`; `no checking program for this problem`).

## Summary

For four-dimensional uniform-mass, adjoint, Kleiss–Kuijf (KK)-satisfying massive spin-1 theories, `proof.md` proves six theorems establishing a sharp threshold between $n = 5$ and $n = 6$ together with an exact five-point decomposition of the massive Yang–Mills (mYM) double copy:

1. **Theorem 1:** Exact Petersen-graph/Woodbury formula for the five-point massive BCJ/KLT double copy and $m_5^{-1}$, yielding $M_5^{\mathrm{mYM}\otimes\mathrm{mYM}} = M_5^{\mathrm{local}} + \frac{m^2}{2}(y_4^L)^T G_4^{-1} y_4^R$. The numerator-level amplitude $M_5^{\mathrm{local}} = \sum_{g=1}^{15} n_g^L n_g^R / D_g - \sum_{i=1}^5 y_i^L y_i^R$ is local, $S_5$-invariant, two-derivative (no $1/m^2$), factorizes on all ten poles into $M_3 \times M_4$ (exchanging $h + \phi$ on pure spin-2 external states), and satisfies $\Lambda_3$ scaling $O(m^{-6})$ across all $9^5$ polarization states (including $\det G_4 = 0$), with exact 4D decoupling limits $\frac{32}{9\sqrt{6}} \det G_4 / m^6$ for $h_0^5$, $-\frac{8}{9\sqrt{3}} \det G_4 / m^6$ for $\phi^5$, and $-\frac{1}{3} C_1 / m^6$ for $h_{\pm 2} h_0^4$.
2. **Theorem 2:** Classification of 4D on-shell massive spin-1 cubic couplings (3 $f^{abc}$, 0 $d^{abc}$, 0 $f^{abc}$-coupled $A A \phi$) and proof that $A_4[1234], A_4[1324]$ are linearly independent for every nonzero $(g_1, g_2, g_3) \in \mathbb{C}^3 \setminus \{0\}$ and arbitrary local four-point contact terms (no rank-1 BCJ/monodromy relation).
3. **Theorem 3:** (a) No local five-point KK contact term of any derivative order (even with an arbitrary dimension-4 KK quartic shift) cancels the $\det G_4 = 0$ spurious pole of 4D mYM under $m_5^{-1}$, even on pure five-graviton states. (b) Any gapped ($0 \notin \mathcal{M}$) on-shell five-point KLT kernel $S_5(p)$ for 4D mYM (plus arbitrary five-point KK contacts) forces $S_4^{\mathrm{sym}}[0,0] = S_4^{\mathrm{sym}}[0,1] = 0$ at $s = 0$, excluding $m_4^{-1}$, forcing $S_4^{\mathrm{sym}} = 0$ at the physical threshold $(4m^2, 0, 0)$ (for $S_4$-invariant $M_4$ with regular dihedral coefficient), and fixing a unique degree-5 polynomial kernel $S_4^{(f)}$.
4. **Theorem 4:** Using an explicit $S_5$-equivariant degree-3 polynomial matrix $K_{15}$ over $\frac{1}{12}\mathbb{Z}[x_0, \dots, x_4]$ (Appendix A of `proof.md`), exact positive constructions through $n = 5$: (a) a local 4D mYM + (4, 5)-point higher-derivative EFT with exact local polynomial BCJ numerators (local under standard $m_n^{-1}$, both symmetric and heterotic with mYM); and (b) a universal symmetric, $S_n$-invariant, polynomial on-shell KLT kernel $(S_3 = 1, S_4^{\mathrm{sym}}, S_5^{\mathrm{sym}})$ of degrees 8 and 12 for unmodified 4D mYM (and any local uniform-mass KK-satisfying pair).
5. **Theorem 5:** At $n = 6$, on the triple cut $D_{123} = D_{124} = D_{34} = 0$ ($s_{12} + s_{56} = m^2$), no on-shell KLT kernel family $(S_3, S_4, S_5, S_6)$ with $S_3 \neq 0$ produces local, factorizing amplitudes (finite pole-mass set, even allowing $m_X = 0$) for 4D mYM plus arbitrary six-point KK contacts, even on pure six-graviton external states. Hence no universal kernel family exists at $n = 6$ in $D \ge 4$.
6. **Theorem 6:** $m_6$ is generically invertible in 4D, and no 4D single-species uniform-mass KK-satisfying spin-1 EFT with the two-derivative Yang–Mills cubic coupling ($g_1 \neq 0, g_2 = g_3 = 0$) and arbitrary local polynomial four-, five-, and six-point contact operators of any finite derivative order (parity-even or parity-odd) admits local six-point BCJ numerators or a local standard $m_6^{-1}$ double copy (symmetric or asymmetric), even on pure six-graviton external states.

See `proof.md` ("Why the Claim Is `partial result` and What Remains Open") for the exact scope and remaining open directions (higher-derivative cubic deformations, non-KK color structures, extended/non-uniform spectra, dilaton decoupling, finite-$m$ dRGT matching of $M_5^{\mathrm{local}}$, and non-KLT pairings at $n \ge 6$).

## Files

- `proof.md` — Complete statements, proofs, scope, references, and Appendix A (explicit $K_{15}$ orbit representatives).
- `verify.py` — Standalone offline exact verification script (Python standard library + `python-flint`; zero floating-point arithmetic, zero randomness, zero `assert` statements).
- `check_output.txt` — Exact stdout of `verify.py` (71,598 exact checks passed: 3,152 algebraic/structural checks plus 68,446 modular-inversion nonzero guards; byte-identical across all four replay modes below).
- `log.md` — Timestamped (UTC) research, prior-art, and verification log.
- `issue_draft.md` — Draft GitHub solution issue (with placeholders left for the submitter and unchecked consent boxes).

## Reproduction

Requires Python 3.13 (tested with 3.13.18) and `python-flint` (tested with 0.9.0). Copy `verify.py` into a clean directory and run:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Each run completes in about 4–10 seconds on one CPU thread using about 50 MB RAM and produces output byte-identical to `check_output.txt`.

## Sources Used

For all seven sources below, arXiv TeX sources (not publisher PDFs) were inspected; Crossref `filter=updates:` queries on all six journal DOIs returned 0 updates/errata.

1. L. A. Johnson, C. R. T. Jones, S. Paranjape, *JHEP* 02 (2021) 148, DOI 10.1007/JHEP02(2021)148, https://arxiv.org/abs/2004.12948 (v2)
2. A. Momeni, J. Rumbutis, A. J. Tolley, *JHEP* 12 (2020) 030, DOI 10.1007/JHEP12(2020)030, https://arxiv.org/abs/2004.07853 (v3)
3. A. Momeni, J. Rumbutis, A. J. Tolley, *JHEP* 08 (2021) 081, DOI 10.1007/JHEP08(2021)081, https://arxiv.org/abs/2012.09711 (v2)
4. M. Carrillo González, A. Momeni, J. Rumbutis, *JHEP* 08 (2021) 116, DOI 10.1007/JHEP08(2021)116, https://arxiv.org/abs/2107.00611 (v2)
5. H.-H. Chi, H. Elvang, A. Herderschee, C. R. T. Jones, S. Paranjape, *JHEP* 03 (2022) 077, DOI 10.1007/JHEP03(2022)077, https://arxiv.org/abs/2106.12600 (v1)
6. T. Adamo et al., *Snowmass White Paper: the Double Copy and its Applications* (2022, unrefereed white paper; cited only for problem context), https://arxiv.org/abs/2204.06547 (v1)
7. L. Engelbrecht, C. R. T. Jones, S. Paranjape, *JHEP* 10 (2022) 130, DOI 10.1007/JHEP10(2022)130, https://arxiv.org/abs/2205.12982 (v2)
