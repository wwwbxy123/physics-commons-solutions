# PC-3013: Rigid Tachyon-Free Nonsupersymmetric Heterotic Orbifolds in Odd Dimensions

- **Problem:** PC-3013 (`PC-003013`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-3013
- **Claim:** `full solution` (answers the existential question "in $D = 3, 5, 7$ or $9$ ... Construct an example" by constructing an explicit example in $D = 3$, counting scalars before dualizing vectors as specified by the problem; $D = 5, 7, 9$ are excluded only in the stated $\mathbb{Z}_2$ orbifold classes and remain open in general)
- **Official checker:** none (`verification: expert`)

## Summary of Results

1. **Explicit $D = 3$ vacuum (Theorem 1.1).** We exhibit a rootless, even, positive-definite, $2$-elementary lattice $N_{23}$ of rank $23$, determinant $128 = 2^7$, minimum squared norm $4$, and discriminant form isomorphic to $(A_1^7)^*/A_1^7$ (with $16{,}320$ vectors of norm $4$, and dual-lattice short-vector counts $b_1 = b_2 = 0$, $b_3 = 10$, $d_3 = 0$, $b_4 = 330$, $b_5 = 3{,}216$). Gluing $N_{23}$ to $A_1^7(-1)$ yields an even self-dual Narain lattice $\Gamma_{23,7}$ of signature $(23, 7)$. Combining the exact unitary order-$2$ lift $g_{\mathrm{lat}} = \hat\theta \circ S_v$ of $\theta = (-1_{N_{23}}, +1_{A_1^7})$ (with quarter-shift $v_R = \frac{1}{2\sqrt{2}}(1,1,1,1,1,1,1)$) with spacetime fermion parity $(-1)^{F_s}$ (equivalently, Arf fermionization of $V_{\Gamma_{23,7}}$) leaves all right-moving internal fermions and the $\mathcal{N}=(0,1)$ supercurrent $T_F^{\mathrm{int}}$ strictly invariant. We prove $g_{\mathrm{lat}}$ is conjugate in $\mathrm{Aut}(V_{\Gamma_{23,7}})$ to the canonical involution $-1_{\Gamma_{23,7}}$ and has vanishing 't Hooft anomaly in $H^3(\mathbb{Z}_2, U(1)) \cong \mathbb{Z}_2$ (with $H^2(\mathbb{Z}_2, U(1)) = 0$). At tree level in flat $\mathbb{R}^{1,2}$ with constant dilaton (no linear dilaton), the resulting vacuum has:
   - zero physical level-matched tachyons (lightest massive untwisted level at $M^2 = 1/\alpha'$ with $6{,}432$ bosonic and $6{,}432$ fermionic dof; every twisted state has $E_L \ge 7/16$, lightest twisted level at $M^2 = 7/(4\alpha')$ with $229{,}376$ bosonic and $262{,}144$ fermionic dof);
   - zero massless gravitini, zero dilatini, and zero unbroken spacetime supersymmetry;
   - the $3\mathrm{d}$ metric $g_{\mu\nu}$ ($0$ local dof), Kalb–Ramond $2$-form $B_{\mu\nu}$ ($0$ local dof), $1$ real neutral dilaton $\phi$ ($1$ dof), and $7$ massless abelian graviphotons $A_\mu^i$ ($7$ dof) generating $G_{\mathrm{gauge}} = \mathbb{R}^7/(2\pi \Lambda_e^*) \cong U(1)^7$ with electric charge lattice $\Lambda_e = \frac{1}{\sqrt{2}} D_7^*$ and dual $\Lambda_e^* = \sqrt{2}\, D_7 \cong D_7(2)$;
   - zero other massless scalars before dualizing vectors (neither singlet nor charged; all $161$ untwisted Narain moduli are strictly projected out);
   - $184$ massless $U(1)^7$-neutral $3\mathrm{d}$ Majorana fermions ($N_B^{(0)} - N_F^{(0)} = 8 - 184 = -176$);
   - vanishing local and oriented global gravitational and $U(1)^7$ gauge anomalies: $\pi_3(U(1)^7) = 0$ and $(I_{\mathbb{Z}}\Omega^B)^5(\mathrm{pt}) = (I_{\mathbb{Z}}\Omega^B)^5(BU(1)^7) = 0$ for $B \in \{\mathrm{spin}, \mathrm{string}\}$.
2. **Certified one-loop cosmological constant (Theorem 1.2).** The regularized fundamental-domain integral $I_{\mathrm{tot}} = I_0 + I_1$ and string-frame one-loop cosmological constant $\Lambda_{1\text{-loop}} = -I_{\mathrm{tot}} / (16\pi^3 (\alpha')^{3/2})$ satisfy:
   - $-220.623560768783311 < I_0 < -220.623560768783310$,
   - $-134.297935582718862 < I_1 < -134.297935582718861$,
   - $-354.921496351502172 < I_{\mathrm{tot}} < -354.921496351502171$,
   - $0.715422678791447447 < \Lambda_{1\text{-loop}}\,(\alpha')^{3/2} < 0.715422678791447448$.
3. **Non-existence in the $\mathbb{Z}_2$ class for $D = 5, 7, 9$ (Theorem 1.3 and Corollary 1.4).** Using a self-contained $M_{n/2}(\Gamma_0(4))$ basis and exact linear root-count identities ($a_1 \ge 306$ for $(17, 1)$, sharp at $A_{17}^+$; $a_1 \ge 102$ for $(19, 3)$; $a_1 \ge 42$ for $(21, 3)$; $a_1 \ge 10$ for $(21, 5)$; and emptiness of $(19, 1)$ and $(21, 1)$), no $\mathbb{Z}_2$ asymmetric orbifold of the supersymmetric heterotic string on an even self-dual Narain lattice $\Gamma_{16+d, d}$ with $\theta = (\Theta_L, \Theta_R) \in \mathrm{O}(16+d) \times \mathrm{SO}(d)$ projects out all internal-space moduli at tree level for $D \in \{5, 7, 9\}$. In $D = 3$, a rootless even $2$-elementary $N$ of rank $23$ and $\det 2^a$ ($a \le 7$) requires $a \in \{5, 7\}$ ($a_1 \ge 46$ for $a = 1$, $a_1 \ge 14$ for $a = 3$). For odd unimodular Narain parents in $D \in \{7, 9\}$ under $\theta = (-1_{16+d}, +1_d)$, assuming the even sublattice $N_0$ of $N$ is $2$-elementary (equivalently, $N$ is even or a characteristic vector $u_L \in N$ has $u_L^2 \in 2\mathbb{Z}$), one has $a_1(N_0) \ge 138$ ($D = 9$) and $a_1(N_0) \ge 34$ ($D = 7$).

## Scope and Limitations

- **Open dimensions and classes:** Only $D = 3$ is constructed (one example with $a = 7$; $a = 5$ is not tested). Whether rigid tachyon-free nonsupersymmetric heterotic vacua exist in $D = 5, 7, 9$ via higher-order cyclic, non-cyclic abelian, or non-abelian orbifolds, odd right-moving reflections $\Theta_R \in \mathrm{O}(d) \setminus \mathrm{SO}(d)$, non-toroidal $\mathcal{N}=(0,1)$ SCFTs, or general nonsupersymmetric parents (including $O(16) \times O(16)$ in $D = 5$ and odd-lattice cases with $u_L^2$ odd such as $N = \mathbb{Z}^{17}$, $N_0 = D_{17}$) remains open.
- **Dualization in $D = 3$:** Dualizing the $7$ massless $U(1)$ graviphotons in $3\mathrm{d}$ effective field theory below $M = (\alpha')^{-1/2}$ yields $7$ periodic dual-photon scalars; these are excluded from the scalar count per the explicit specification of PC-3013.
- **Loop and non-perturbative effects:** Flatness with constant dilaton holds at tree level. Because $\Lambda_{1\text{-loop}} > 0$, the one-loop Einstein-frame potential $V_E(\phi) = \Lambda_{1\text{-loop}} e^{6\phi}$ induces a dilaton tadpole and runaway toward weak coupling. Higher-loop corrections and non-perturbative stability are not analyzed.
- **Higher-genus and anomaly scope:** Higher-genus ($g \ge 2$) consistency relies on the standard 2d CFT framework for gauging/Arf-fermionizing a non-anomalous $\mathbb{Z}_2$ symmetry of a unitary bosonic Narain CFT. The $3\mathrm{d}$ bordism proof covers oriented untwisted $\mathrm{Spin}$ and $\mathrm{String}$ structures for $\mathrm{pt}$ and $BU(1)^7$ without assuming the Segal–Stolz–Teichner conjecture; unrefereed preprints (`[2, 15, 16, 17]` in `proof.md`) are never used as premises.

## Package Contents

- `README.md` — this overview, scope, and reproduction instructions.
- `proof.md` — complete, self-contained proof, per-theorem prior-art comparison table (Section 1.4), explicit $N_{23}$ data (Appendix A), and references `[1]`–`[27]`.
- `verify.py` — standalone offline verifier using exact integer/rational arithmetic (`int`, `Fraction`, `fmpz_mat`, `fmpq_mat`) and certified $160$-bit ball arithmetic (`arb`, `acb`), with zero floating-point literals, zero `float()` calls, and zero `assert` statements.
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across four isolated single-threaded runs).
- `log.md` — UTC-timestamped work log of searches, exploratory attempts, verification runs, and checks.
- `issue_draft.md` — submission issue draft with placeholder fields and unchecked consent boxes.

## Offline Reproduction

Requires Python 3 (tested with Python 3.13.18; standard library modules `__future__`, `collections`, `fractions`) and `python-flint` (tested with `python-flint 0.9.0`). No network access or external data files are used. From a directory containing `verify.py`, run (about 2–3 seconds on a single core):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

(If `python-flint` is installed in a virtual environment, invoke that environment's `python3` binary with the same flags.) Compare the output with `check_output.txt`; the final line is `ALL CHECKS PASSED.` and stderr is empty.

## Sources Overview

Full bibliographic details, DOIs, and URLs are in `proof.md` (References) and `issue_draft.md`. Directly opened primary sources are `[1]`–`[17]` (13 refereed papers, including Baykara–Tarazi–Vafa `arXiv:2406.00185v1` / `10.1103/3c5v-yv16`, plus 4 unrefereed preprints `[2, 15, 16, 17]` cited strictly for context and never used as premises, including Hamada `arXiv:2612.08404v1`). Note that `[9]` (`10.1007/s00220-023-04761-2`) has a 2023 publisher correction (`10.1007/s00220-023-04804-8`, HTTP 503 when queried); only its classical Eq. (1.2) and App. A Table 1 are used. Ten classic references `[18]`–`[27]` were not opened directly; their metadata were verified via INSPIRE-HEP and Crossref, and they are listed separately in `proof.md` and in `Notes:` of `issue_draft.md`.
