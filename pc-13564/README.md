# PC-13564: Classification of Interacting 4d $\mathcal{N}=2$ Chiral Algebras with Nilpotency Index Two

- **Problem:** PC-13564 (`PC-013564`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-13564
- **Claim:** `partial result`
- **Official checker:** None (`no checking program for this problem`; `verification: expert`). An author-written, standalone, offline exact verifier is provided in `verify.py`.

## Summary of Results

Deb, Meneghelli, and Rastelli (arXiv:2503.05975v2, JHEP 12 (2026) 092, Sec. 5.2) classified interacting 4d $\mathcal{N}=2$ chiral algebras with stress-tensor nilpotency index $\mathfrak{n} = 2$ (least $n \ge 1$ with $T^n \in C_2(\mathcal{V})$) assuming that weight-$3/2$ Higgs-branch bilinears $\partial W \cdot W$ keep $R$-filtration degree $3$ and do not cancel the $T$-term in the primary condition (Eqs. (5.6) and (5.9)), and assuming rational $c$.

1. **VOA-level classification (Theorem 1.1, proved under explicit axioms (H1)–(H5)).** Removing the $R$-filtration, rationality, and finite-strong-generation assumptions, and allowing the complete weight-$4$ subspace $C_2(\mathcal{V})_4$ (including $\partial W \cdot W$ and the previously omitted $\partial J \cdot Y$ terms), a conformal VOSA satisfying (H1)–(H5) (conical $\frac{1}{2}\mathbb{Z}_{\ge 0}$-graded with nondegenerate invariant form and $c < 0$; free-field-free low-weight Schur spectrum; $\mathcal{N}=3, 4$ flavor/SCA structure; unique stress-tensor multiplet with strictly positive-definite weight-$2$ current-bilinear form on $\mathcal{B}_{2,\mathbb{R}}^{JJ}$; and $c \le -22/5$ plus the single-factor Lemos–Liendo bound) has $\mathfrak{n}(\mathcal{V}) = 2$ if and only if it is isomorphic to one of **12** simple VOSAs:
   - $L(-22/5, 0)$ ($c = -22/5$);
   - the 8 Deligne–Cvitanović simple affine VOAs $L_{-h^\vee/6 - 1}(\mathfrak{g})$ for $\mathfrak{g} \in \{\mathfrak{a}_1, \mathfrak{a}_2, \mathfrak{g}_2, \mathfrak{d}_4, \mathfrak{f}_4, \mathfrak{e}_6, \mathfrak{e}_7, \mathfrak{e}_8\}$ ($c = -2 - 2h^\vee$);
   - the simple small $\mathcal{N}=4$ superconformal algebra $L^{\mathcal{N}=4}_{-9}$ ($c = -9$, $k = -3/2$);
   - $\mathcal{W}_{-29/2}(\mathfrak{e}_8, 2A_1) \cong L_{-9/2}(\mathfrak{so}_{13}) \oplus L_{-9/2}(\mathfrak{so}_{13}; \varpi_6)$ ($c = -54$, $k_{4d} = 9$, $\mathcal{W} = \mathbf{64}$, $\Lambda - \frac{1}{2} Q_J - \frac{45}{8} Q_W(I) = 0$);
   - $\mathcal{W}_{-29/2}(\mathfrak{e}_8, A_1) \cong L_{-17/2}(\mathfrak{e}_7) \oplus L_{-17/2}(\mathfrak{e}_7; \varpi_7)$ ($c = -119$, $k_{4d} = 17$, $\mathcal{W} = \mathbf{56}$, $\Lambda - \frac{1}{2} Q_J - \frac{153}{4} Q_W(I) = 0$).

   In addition, decoupled tensor products of $m \ge 2$ conical VOSAs with $(\mathcal{V}_i)_0 = \mathbb{C}|0\rangle_i$, $(\mathcal{V}_i)_{1/2} = 0$, $L_{i,1}(\mathcal{V}_i)_1 = 0$, and $T_i \ne 0$, and their conformal sub(super)algebras containing $T$ (including finite-group orbifolds), satisfy $\mathfrak{n} \ge 3$ (allowing $\mathfrak{n} = \infty$; Proposition 2.1), and the vacuum characters of entries 10–12 obey explicit monic second-order $\Gamma^0(2)$-modular linear differential equations (Corollary 6.4).

2. **Associated varieties (Proposition 7.1, proved without [AEM24, Conjecture 4.4]).** Using an extremal $2L_0 - H$ grading, we prove $X_{\mathcal{W}_{-29/2}(\mathfrak{e}_8, 2A_1)} = \mathcal{S}_{4A_1, 2A_1}$ (dimension $36$) and show that $X_{\mathcal{W}_{-29/2}(\mathfrak{e}_8, A_1)}$ contains the $54$-dimensional symplectic leaf of $\mathcal{S}_{A_1}$ through $x_0 = f_{r_0} + f_{r_1} + f_{r_2} \in \mathbb{O}_{3A_1} \cap \mathcal{S}_{A_1}$. (Equality $X_{\mathcal{W}_{-29/2}(\mathfrak{e}_8, A_1)} = \mathcal{S}_{4A_1, A_1}$ is not proved here.)

3. **Conditional 4d-SCFT exclusion (Theorem 1.2 and Corollary 7.2, conditional on (A1)–(A3)).** Assuming (A1) Higgs branch identification $\mathcal{M}_H \cong X_{\mathcal{V}}$ and standard leaf IR physics, (A2) unbroken, unmixed $U(1)_r$ anomaly matching, and (A3) no anomalous $k_{4d}^{\mathrm{res}} = 0$ or gapped/topological contribution to $\pi_4(SU(2))$, none of $\mathcal{W}_{-29/2}(\mathfrak{e}_8, 2A_1)$, $\mathcal{W}_{-29/2}(\mathfrak{e}_8, A_1)$, or $L_{-5/2}(\mathfrak{f}_4)$ is realized by a local, unitary 4d $\mathcal{N}=2$ SCFT: a long-root $SU(2)_F$ sees $9$, $17$, and $5$ (all odd) half-hypermultiplet doublets saturating $k_{4d}$, contradicting the vanishing UV Witten anomaly. This leaves the 8 known SCFT VOAs plus $L_{-5/3}(\mathfrak{g}_2)$, which remains open. Because Theorem 1.2 depends on (A1)–(A3) and $L_{-5/3}(\mathfrak{g}_2)$ remains open (and (H4) assumes a unique $\hat{\mathcal{C}}_{0(0,0)}$ outside products/orbifolds), the submission is claimed as a `partial result`.

## Method

- Project $T^2 + \phi = 0$ onto $\mathcal{V}_4^{\mathrm{qp, bos}, r=0, \mathfrak{g}}$ to get $\mathfrak{N} = \Lambda + Q_J(a) + b_G Q_G + Q_W(A) + Q_{JY}(Y) = 0$.
- Eliminate $Q_{JY}$ via $\pi_{\mathrm{qp}} J^b_2 \mathfrak{N} = 0$, leaving only affine-primary $O^{(I)}$ at $k_I = -h_I^\vee/2$, which decouples from all subsequent equations (and drops out at $\mathfrak{sl}_3$, $k = -3/2$ via the Cayley–Hamilton identity on $d_{abc} S^{bc} = 0$).
- Derive exact $\langle WWWW \rangle$ and $\langle G\tilde{G}WW \rangle$ four-point crossing identities using the $z \mapsto -1/z$ BPZ form, yielding closed-form $(a_{J,I}, s_{2,I}^{\mathrm{tot}})$, an operator equation for $L_A = -\Omega A$ on the symplectic-symmetric commuting algebra $\mathcal{E}_+$ (with $b_G$ canceling identically), and a unified weight-$3$ equation from $\sum_a (P_3(S_B^a), J^a_1 \mathfrak{N}) = 0$ forcing $u_\alpha = 3(y - 1)$ and $y > 1$ for every charged summand of $\mathcal{W}$.
- Combine with $s_{2,I} \le 0$ (equality iff Deligne) and (H4) to exclude $\mathcal{N}=3$, fix $\mathcal{N}=4$ to $c = -9$ with $\mathcal{W} = 0$, and reduce pure $\mathcal{N}=2$ ($\mathfrak{g} \ne 0$) to a single simple subcritical factor. Apply $(S, S_2 \mathfrak{N}) = 0$ to obtain $c = c_{\mathrm{Sug}}$ and $T = T_{\mathrm{Sug}}$, then run an analytic $\mathfrak{so}(n \ge 14)$ bound and an exhaustive Cartan–Killing scan (10 dominant-weight hits, 2 positive-integer: $E_7$ $\mathbf{56}$ and $B_6$ $\mathbf{64}$).
- Rule out proper extensions uniformly via $\mathfrak{N}_0 \bar{v} = h(h - h_1) \bar{v} = 0$ ($h_1 < 0$), prove $\mathbb{Z}_2$-decomposition and uniqueness of $L_k(\mathfrak{g}) \oplus L_k(\mathfrak{g}; \varpi)$ by BPZ invariance, verify existence and $\mathfrak{n} = 2$ for all 12 VOAs (including a self-contained singular-locus check of $\mathcal{S}_{4A_1, 2A_1} \not\cong \overline{\mathbb{O}_{[2^6, 1]}(\mathfrak{so}_{13})}$), and derive the $\Gamma^0(2)$ MLDEs via twisted Zhu recursion.
- Use the $2L_0 - H$ grading on $R_{\mathcal{V}}$ and $\mathfrak{e}_8$ root-system decompositions of Slodowy-slice tangent spaces to establish the $9$, $17$, and $5$ odd $SU(2)_F$ doublets.

## Package Contents

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete proof, axioms (H1)–(H5), assumptions (A1)–(A3), prior-art comparison table, and full bibliography (23 directly opened published references: 22 journal articles and 1 edited-volume chapter).
- `verify.py` — standalone offline exact verifier (Python standard library + SymPy; exact integer, `Fraction`, and symbolic arithmetic; no floating-point literals or conversions, no `assert` statements; 15,036 exact checks).
- `check_output.txt` — exact stdout of `verify.py` (2,099 bytes, 0 bytes stderr).
- `log.md` — timestamped UTC work log.
- `issue_draft.md` — submission issue draft with placeholder fields and unchecked consent boxes.

## Sources Used

See Section 8 of `proof.md` and `Sources used:` in `issue_draft.md` for the full list of 23 directly opened published references (22 journal articles and 1 edited-volume chapter; key sources: arXiv:2503.05975v2, 1312.5344v3, 1509.00033v2, 1511.07449v1, 1812.06099v2, 1707.07679v4, 1604.00893v3, 2102.13462v3, 2508.18889v3, 1004.1554v5, 1610.05865v4, and 1703.01013v1), together with the separate note listing standard unopened classic background works.

## Reproduction

Requires Python 3.13 (tested with 3.13.18) and SymPy (tested with 1.14.0 and mpmath 1.3.0; python-flint 0.9.0 was active as SymPy's optional `GROUND_TYPES` backend in the test environment, though not directly imported by `verify.py`). From the package directory (or from an empty directory after copying `verify.py` in or passing its path), run:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
```

The script completes in roughly 8–25 seconds on one CPU core depending on host load (under `ulimit -v 1572864`) and prints output matching `check_output.txt` byte-for-byte on Python 3.13.18 and SymPy 1.14.0 (line 1 prints both version strings), ending with `ALL CHECKS PASSED: 15036 exact checks.`. It was also verified byte-identical (0 bytes stderr) under `-W error -I -B -O` (note `-I` ignores `PYTHON*` environment variables) and under `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.
