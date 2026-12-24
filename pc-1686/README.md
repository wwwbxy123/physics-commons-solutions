# PC-1686: Cross-Loop Relations Among Vacuum Integrals for Leading Ultraviolet Divergences

- **Problem:** PC-1686 (`PC-001686`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-1686
- **Claim:** `partial result`
- **Checker:** `no checking program for this problem`

## Summary

Under the explicit assumptions (A1)–(A3) in `proof.md` ($D$-dimensional uplift of the planar $f$-graph integrand, $K_4$-freeness, and the triangle rule), this submission proves the two-loop-down planar four-point $\mathcal{N}=4$ sYM leading-UV formula $\mathcal{V}_L = 24\,\mathcal{E}(\mathcal{F}^{(L-2)})$ ($L \ge 3$), combines an exact $m^2$-regulated Laplacian IBP with $\mathcal{E}(\mathcal{F}^{(\ell)}) = \mathcal{Q}(\mathcal{F}^{(\ell-1)})$ (verified for $\ell = 2, \dots, 9$) to obtain $\mathcal{V}_L \stackrel{\mathrm{IBP}}{=} \frac{144(L-1)}{L}\mathcal{M}(\mathcal{F}^{(L-3)})$ for $L = 4, \dots, 11$ (10 terms at $L = 7$, $D_c = 34/7$), proves pattern (i) for small loop steps at all $L$ and all $1 \le L' < L$ through $L = 9$ (raw) and $L = 10$ (reduced) while showing (i) is not IBP-basis-invariant at $L = 7$, and proves via Schur-complement Baikov maximal-cut functionals and certified `arb` bounds that pattern (ii) fails at $L = 7$ across three explicit monomial-$x_{ij}^2$ basis classes (plus an all-$L \ge 7$ bipyramid Diophantine obstruction). For six-loop $\mathcal{N}=8$ SUGRA at $D_c = 13/3$, exhaustive enumeration and $\mathrm{diam}(M_8) = 2$ show none of the 7 connected bridgeless scalar 13-propagator graphs of weighted girth $\ge 4$ contains $M_8$. Full references and source-access notes (12 cited works, including arXiv:1804.09311, arXiv:2204.06547, arXiv:1512.07912, arXiv:2410.09859, and arXiv:2503.15593) appear in `proof.md` Sec. 8.

## Contents

- `proof.md` — Complete, self-contained mathematical write-up (Theorems 1–4, Propositions 2, 3, and 5, Lemmas 1–4, explicit assumptions (A1)–(A3), open parts, and references).
- `verify.py` — Standalone offline verifier using only the Python standard library and `python-flint` (`arb` ball arithmetic). Every combinatorial, graph-theoretic, and IBP identity is checked in exact integer/`Fraction` arithmetic (modular LU is used only to propose rational row combinations, which are then checked directly in exact integer arithmetic). The hyperbolic-cycle separation for the seven-loop hexagonal-bipyramid (HBP) maximal cut uses certified `arb` ball arithmetic (100-bit precision) with explicit analytic tail bounds. Contains zero `assert` statements, zero uncertified floating-point arithmetic, and zero network or subprocess calls.
- `data/fgraphs_1_9.txt` — Plain-ASCII contributing planar $f$-graphs for $\ell = 1, \dots, 9$ (6,534 data lines plus a 17-line header), uncompressed verbatim from the arXiv ancillary files `anc/local_data/correlator_contributions_{1..9}.txt` of Bourjaily, He, Shi, and Tang, *Phys. Rev. D* 112, 126029 (2025), arXiv:2503.15593 (with source SHA-256 digests in the header; $\ell = 1, \dots, 8$ cross-checked identically against `4pt_loop_integrand_data.m` of Bourjaily, Heslop, and Tran, *Phys. Rev. Lett.* 116, 191602 (2016), arXiv:1512.07912).
- `data/cert_hbp2.txt` — Exact integer-scaled $\mathfrak{sl}(7)$-IBP certificates on the HBP maximal cut for the two remaining $\mathrm{dt} = 2$ no-triangle integrals (`68`: 656 rows, `72`: 406 rows, 312 seeds).
- `data/cert_v32.txt` — Exact integer-scaled full $\mathfrak{sl}(7)$-IBP certificate for the $L = 7$ $\mathrm{dt} \le 1$ no-triangle relation expressing $S_2$ ($v_{32}$) in terms of 12 other $\mathrm{dt} = 1$ no-triangle graphs modulo 4 connected degree-1 factorized graphs (7,880 rows, 741 seeds, common denominator 640).
- `check_output.txt` — Exact stdout of `verify.py`, verified byte-identical across clean-directory runs with `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` under `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.
- `log.md` — Chronological UTC research and prior-art/collision log.
- `issue_draft.md` — Draft submission issue following the Physics Commons template (with contributor/materials/tools/trajectory placeholders and unchecked consent boxes).

## Running the verifier

Requires Python 3.11+ (tested with Python 3.13.18) and `python-flint` (tested with 0.9.0). From this directory:

```bash
python3 -W error -I -B verify.py
```

The script exits with status `0` and prints `ALL CHECKS PASSED` on the final line (matching `check_output.txt` byte-for-byte), or raises `RuntimeError` on any failure. (Note: if `python-flint` is installed in a virtual environment, invoke that environment's `python` binary.)
