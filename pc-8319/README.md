# PC-8319: Higher-Genus Vacuum Energy of the 17 Non-Abelian Type II Orbifolds

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-8319
Claim: `partial result` (no official checking program; expert verification).

## Summary

We classify all 17 four-dimensional Type II (IIA and IIB) asymmetric toroidal orbifolds in Table 1 of Fraiman, Larotonda, and Tartaglia (`arXiv:2607.15349v1`, published as *JHEP* **12** (2026) 133; both `v1` and the official CC-BY-4.0 JHEP PDF via CERN SCOAP3 were inspected, with no substantive changes to the 17 models) in the factorized setup ($\Gamma^{5,5} \oplus \Gamma^{1,1}$ or $\Gamma^{4,4} \oplus \Gamma^{2,2}$, geometric base shifts, full orbifold group isomorphic to the point group $G$):

- **5 models (`#6, #13, #14, #16, #17`):** No even self-dual Narain lattice $\Gamma^{6,6}$ exists (even non-split, for any shifts).
- **1 model (`#8`, $S_3 \times \mathbb{Z}_3$, $G_B = \mathbb{Z}_3 \oplus S_3$):** No factorized $\Gamma^{5,5} \oplus \Gamma^{1,1}$ exists; on any non-split $\Gamma^{6,6}$, the invariant sublattice $K'$ is 3-adically anisotropic (no nonzero rational null vector).
- **6 models (`#2, #3, #4, #10, #11, #15`):** Anomalous as specified, carrying $4 \in H^3(Q_8, U(1)) \cong \mathbb{Z}_8$ ($Q_8$-invariant massless NS-NS vector multiplicity $-2$ in the $(-1)$-twisted sector). With arbitrary internal shifts preserving $G \cong P_G$, `#15` stays anomalous (a 1D $Q_8$-irrep $\chi$ has multiplicity $-2$), while `#2–#4` and `#10–#11` are either anomalous or acquire $\mathcal{N} \ge 2$ massless twisted gravitini ($V_g = 0$ for all $g \ge 0$ under Premise P1).
- **4 models (`#5, #7, #9, #12`):** As specified (no internal shift on the order-3 commutator $r$), two massless 4D gravitini survive ($\mathcal{N} = 2$), giving $V_g = 0$ for all $g \ge 0$ under Premise P1. With a gravitino-lifting order-3 shift on $r$, the exact two-loop 5D Scherk–Schwarz free energy density $F_5^{(2)}(\beta) = c_2 \, g_5^2 \zeta(3)^2 / (\pi^4 \beta^6)$ ($\beta = 2\pi R / K$) is negative: $c_2 = -\frac{49}{32} m$ (`#5`, $K=4$, and `#7`, $K=2$, $m \in \{1, 3\}$), $c_2 = -\frac{8281}{864}$ (`#9` on $\Gamma^{5,5}(A_1 \oplus A_2 \oplus A_2)$ with purely right-moving $v_2 = \omega_{1,2}$, $K=6$), and $c_2 = -\frac{1225}{2048} m$ (`#12`, $K=4$, $m \in \{1, 3\}$), giving $V_2^{\mathrm{1PI}}(R) < 0$ at large $R$ under Premise P2 (with $V_2 = V_2^{\mathrm{1PI}}$ for `#9`). An alternative mixed left-right shift repair of `#9` (abelian 5D $U(1)^3$) remains open.
- **1 model (`#1`, $S_3$, with gravitino-lifting shift on $r$):** On every valid $\Gamma^{5,5}$ and every lifting shift preserving $G \cong S_3$, the 5D parent has $SU(2)_3^m \times U(1)^{3-m}$ ($m \in \{1, 3\}$, $g_5^2 = 4\kappa_5^2/(3\alpha') > 0$) and $c_2 = -\frac{49}{8} m < 0$ ($K=2$, $\beta = \pi R$), giving $V_2^{\mathrm{1PI}}(R) < 0$ at large $R$ under Premise P2 (and $V_2(R) = V_2^{\mathrm{1PI}}(R)$ on $\Gamma^{5,5}(A_2 \oplus A_1^3)$, where all 14 massless 4D scalars have strictly zero one-loop tadpole).

## Method

1. Exact group-theoretic and $\mathrm{Hom}(\pi_1(\Sigma_2), G)$ enumeration in $\mathbb{Z}[\zeta_{12}]$, checked against Mednykh's formula, plus $H^2(G, U(1))$ and cyclic-restriction injectivity of $H^3(G, U(1))$.
2. Self-contained coinvariant-lattice classification using Hermite's bound, discriminant-group matching, and Milgram's formula.
3. Exact FKS involution-lift constraints, explicit $\mathrm{Spin}(8)$, $SU(3)$, and $SU(2)$ lifts, and an exact symbolic $SL(2, \mathbb{Z})$ theta-function engine in $\mathbb{Q}(\zeta_{288})$ (cross-checked with 160-bit `python-flint` `acb` ball arithmetic and rigorous geometric-series tail bounds) for massless spectra, anomalies, and level matching.
4. Exact, UV-finite, $R_\xi$-independent two-loop 5D Scherk–Schwarz free-energy factorization for 16-supercharge SYM and $\mathbb{Z}_2$-projected 8-supercharge $U(1) + N_f = 2$ SQED, plus an exact integer $q$-series computation of the genus-two left-moving D'Hoker–Phong measure $\Upsilon_8[\alpha]$ and $\Psi_{10}$ for `#1`.

## Files

- `proof.md` — Complete self-contained proofs, explicit Premises P1 and P2, full 17-model tables, open items, and verified bibliography.
- `verify.py` — Standalone offline verification script (Python stdlib, `sympy`, `python-flint`; zero floating-point literals or float operations in `verify.py` itself, zero `assert` statements; raises `RuntimeError` via `require()`).
- `check_output.txt` — Exact stdout from running `verify.py` in a clean directory (`ALL 47582 CHECKS PASSED.`, byte-identical under `-W error -I -B`, `-W error -I -B -O`, `-W default -I -B -O`, and `PYTHONHASHSEED=11, 22` under `-W error -B -s -P -O`).
- `log.md` — UTC-timestamped record of prior-art searches, derivations, errors found and corrected, and final verification.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (with placeholders to be filled before submission).

## Reproduction

Requires Python 3.10+ (tested on Python 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0), with no network access:

```bash
python3 -W error -I -B verify.py > out1.txt
python3 -W error -I -B -O verify.py > out2.txt
cmp out1.txt out2.txt && cmp out1.txt check_output.txt
```

## Sources

Primary defining source: B. Fraiman, V. Larotonda, and M. Tartaglia, `arXiv:2607.15349v1` (*JHEP* **12** (2026) 133, DOI `10.1007/JHEP12(2026)133`), https://arxiv.org/abs/2607.15349

See Section 8 of `proof.md` for all 13 opened and verified references (11 DOIs, all with zero Crossref updates on 2026-12-23).
