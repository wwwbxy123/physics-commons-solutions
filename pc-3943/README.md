# PC-3943: Conditional Upper Bounds and EFT Obstructions for Nonabelian Gauge Rank Below Sixteen Supercharges

- **Problem:** PC-3943 (`PC-003943`) — *Universal upper bound on the rank of nonabelian gauge groups in quantum gravity below sixteen supercharges* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-3943)
- **Claim:** `partial result` (no official milestones; verification mode: `expert`; no official checking program)
- **Scope:** Every upper bound is explicitly conditional on the named hypotheses in `proof.md` Section 1.2 (or on a smooth projective Calabi–Yau threefold with a chosen ample divisor). Throughout, $r_{\mathrm{NA}}$ denotes the sum of ranks of all compact simple factors of the unbroken massless gauge algebra, strictly excluding $\mathfrak{u}(1)$ factors. No assumption-free universal upper bound (or UV-complete unbounded family) is claimed for all $(d, N)$ with $d > 3$ and $0 \le N < 16$.

## Summary of Results (with Explicit Hypotheses)

1. **Lie-algebraic and Sugawara preliminaries (Lemmas 1–2):** Uniform level-weighted bound $c(\mathfrak{g}, k)/r \ge 3k/(k+2)$ with equality characterization; exact $\dim/c = 1 + h^\vee/k$ bounds giving $V_{\mathrm{tot}} \le 496$ for $c_{\mathrm{tot}} \le 16$ (and $\le 465$ without $D_{16}, E_8$), $V_{\mathrm{tot}} \le 780$ for $c_{\mathrm{tot}} \le 20$, $\dim/c \le 16$ for $k \ge 2$ and $c \le 16$, and embedding ratios for $\mathfrak{su}(M)$, $\mathfrak{so}(M)$, $\mathfrak{sp}(s)$; plus small-deficit semisimple subalgebra lemmas for $\mathfrak{su}(n)$ and maximal-rank subalgebras of $\mathfrak{so}(2n)$.
2. **5D $\mathcal{N}=1$, $(d, N) = (5, 8)$ (Theorems 1–3, Corollary 2.1):**
   - *Theorem 1:* Under 5D BPS-string unitarity (H-5D-BPS), $r_{\mathrm{NA}} \le q^3 + C \cdot q - m - 2$ for an interior $G_{\mathrm{NA}}$-neutral probe $q$, with level weighting, covering bound, and optional Virasoro coset filter (H-FQS). In tensor limits, $\operatorname{rk}(\mathfrak{g}_{\mathrm{pert}}) \le 21$ ($C_0 = 24$) and $\le 9$ ($C_0 = 12$), leaving $h_{i,0} = 0$ spectators unconstrained by $e_0$. For (possibly freely-acting discretely twisted) $S^1$ reductions of 6D $\mathcal{N}=(1,0)$ supergravity obeying (H-6D-KVX) ($T + r(V) \le 489$), $r_{\mathrm{NA}} \le 490$ ($\le 489$ if the limit lies in the $G_{\mathrm{NA}}$-preserving cone, $m \ge 2$), while untwisted large-radius $S^1$ reduction of [AM97, Eq. (50)] gives an IR-free lower bound $r_{\mathrm{NA}} = 480$. On any smooth connected projective Calabi–Yau threefold $X$, every smooth connected ample $P$ gives $h^{1,1}(X) \le 4 P^3 + 30$ (even $P^3$) / $4 P^3 + 25$ (odd), and every ample Cartier divisor $P$ gives $P \cdot c_2(X) \le 100 P^3$ (even) / $100 P^3 + 6$ (odd) and $h^{1,1}(X) \le 500 P^3$ / $500 P^3 + 25$ via $|5P|$; on the resolved Weierstrass threefold $\mathbb{P}(1,1,1,6,9)[18]$, the reducible ample class $D = H + L$ ($D^3 = 21$, $D \cdot c_2 = 138$) violates unscaled Noether ($4 D^3 - D \cdot c_2 + 30 = -24 < 0$).
   - *Theorem 2 and Corollary 2.1:* For $m = 1$ ($U(1) \times G_{\mathrm{NA}}$) with vanishing one-loop cubic and $C_a = 0$, $\kappa_i = 0$, under an unobstructed single-chamber Coulomb cone (H-5D-Unob) and (H-5D-BPS), $\mu_h \ge 4$ yields the $C_{000}$-independent bound $r_{\mathrm{NA}} \le C_0 + 6h - 3$; adding scaled Noether (H-Noether$(K, B)$) (for $\mu_h \ge 5$, or $\mu_h \ge 4$ if $6 h C_{000}$ is nonsquare or under (H-Noether$^+(K, B)$)) yields $C_0 \le K d_{\min}(C_{000}, 6h)$, giving $r_{\mathrm{NA}} \le 27$ ($K = 4$) and $r_{\mathrm{NA}} \le 603$ ($K = 100$) when all $h_{i,0} = 1$. For $U(1) \times SU(2)^r$ with $N_f = 8$, $h = 1$, under (H-5D-Unob), (H-Miyaoka), and (H-Noether$(K, B)$), $r \le 9$ ($K = 4$), and with (H-5D-BPS), $r \le 615$ ($K = 100$; $645$ using only $q = (1, 0)$). Any unobstructed concave one-loop ray reaches a vector limit at exact geodesic distance $d = \sqrt{3} \ln \lambda + O(1)$ with $f^{IJ} F_I(u) F_J(u) = \lambda^{-4} + O(\lambda^{-7})$, yielding $r_{\mathrm{NA}} \le 490$ under (H-ESC) (with a rational limit ray when $P \not\equiv 0$) and (H-6D-KVX).
   - *Theorem 3:* Three explicit unbounded-rank ($r_{\mathrm{NA}} = N \to \infty$) two-derivative (plus $A \wedge \operatorname{tr} R^2$) 5D $\mathcal{N}=1$ EFT families (not claimed UV-complete) — A (compact Coulomb chamber, $h = 1$, $N_f = 16$), B (unobstructed, $h = N$, $N_{\mathrm{adj}} = 1$, excluded for $N > 490$ by Theorem 2(b) under (H-ESC) + (H-6D-KVX)), and C ($C_0 = 24$ tensor limit with unbounded spectators, $N_f = 16$, boundary wall $x^0 \ge 0$) — satisfying quantization, positivity, trilinear positivity, (H-Miyaoka), strict unscaled Noether and the geometric rank bound on $q^3 > 0$ probes, (H-5D-BPS), (H-FQS), and matter-weight bounds on unbroken coupled factors.
3. **6D $\mathcal{N}=(1,0)$, $(d, N) = (6, 8)$ (Lemma 3, Theorems 4–5):**
   - *Theorem 4:* Under 6D local anomaly cancellation, positivity, and lattice quantization (H-6D-Anom), allowing all $U(1)$, $SU(2)$, $SU(3)$, $Sp(2)$ factors and arbitrary multi-charged matter: at $T = 0$, $r_{\mathrm{NA}} \le 25$ (from (H-6D-Anom) alone if some $b_i = 1$; with (H-6D-BPS($1$)) if all $b_i \ge 2$, giving $r_{\mathrm{NA}} \le 21$), with unique EFT saturator $\mathfrak{su}(3) \oplus \mathfrak{su}(24)$, $n_{U(1)} = 0$, $H_0 = 0$ ([KPT10, Eq. (3.36)]); at $T = 1$ with an H-string $f$ ($f \cdot b_i \ge 0$) and (H-6D-BPS($f$)), $r_{\mathrm{NA}} \le 47$ under $c_{\mathrm{ext}} \le 20$ (EFT-saturated by $SU(18) \times SU(6)^6$, [HL24, Eq. (5.2)]) and $r_{\mathrm{NA}} \le 46$ under (H-6D-H16) ($c_{\mathrm{ext}} \le 16$ when some $b_i = f$), where every saturating theory has $\mathfrak{g}_{\mathrm{NA}} = \mathfrak{su}(16) \oplus \mathfrak{su}(32)$, $\Gamma \cong U$, and $n_{U(1)} \le 1$ (realized at $n_{U(1)} = 0$, $H_0 = 18$ by [HL24, Eq. (5.1)]). These saturators are not claimed to be UV-complete.
   - *Theorem 5:* Under (H-6D-Anom) and (H-6D-H16), an exact closed-form proof (replacing the numerical optimization of [KVX24, App. B]) that a *single* semi-classical LST on any of the nine tree bases of [KVX24, Eqs. (4.7)–(4.8)] (all $m$, including empty E-string/M-string nodes, $U(1)$s, and $T \ge n$) satisfies $r_{\mathrm{NA}} \le r(V) \le 480$ and $T + r(V) \le 489$, with equality iff [KVX24, Eq. (B.1)] / [AM97, Eq. (50)] at $T = 9$.
4. **4D $\mathcal{N}=3$ and perturbative closed strings (Proposition 6):**
   - Under two-derivative electric $SO(3, n)$ gauging (H-4D-N3-EFT), unbroken 4D $\mathcal{N}=3$ Minkowski vacua satisfy $\dim \mathfrak{g}_{\mathrm{NA}} \le n$, $r_{\mathrm{NA}} \le \lfloor n/3 \rfloor$, and $r_{\mathrm{NA}} \le n_C$ (with a converse unbounded EFT family having $\beta_0 = 0$). Within the four-integer $T^6/\mathbb{Z}_2$ flux ansatz of [FP02, Eq. (II.20)], $N_{\mathrm{D3}} \le 8$ (hence $r_{\mathrm{NA}}^{\mathrm{D3}} \le 8$) across all 16 flux-parity classes via $\mathrm{RM}(3, 6)$ coset weights, saturated at $g_s = 1$ by [FP02, Eq. (II.27)(A)] ($\mathfrak{so}(16)$ on an $O3^-$).
   - Under tree-level perturbative critical closed-string worldsheet assumptions (H-Pert-WS) ($4 \le d \le 10$), heterotic $r_{\mathrm{NA}} \le 26 - d$ for $0 < N < 16$ ($(4, 12)$ impossible) and $\le 36 - 2d$ for $N = 0$; Type II $r_{\mathrm{NA}} = 0$ for $(4, 12)$ and $(4, 8)$ with $(N_L, N_R) = (4, 4)$, $\le 6$ for $(4, 8)$ with $\{8, 0\}$ and $(4, 4)$, $\le 5$ for $(5, 8)$, $\le 4$ for $(6, 8)$, and $\le 20 - 2d$ for $N = 0$ (with one-loop dilaton-tadpole caveats at $N = 0$).

A per-theorem prior-art comparison table is in `proof.md` Section 1.4, and full limitations and open questions are in `proof.md` Section 7.

## Package Contents

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete self-contained proof, hypothesis list, prior-art table, and bibliography (28 opened refereed sources plus the opened published erratum to [BDKVX25], 3 opened unrefereed preprints used solely for context, and 6 unopened classic refereed references cited via bibliography).
- `verify.py` — standalone offline exact verification script (imports only Python standard-library `fractions`, `sys`, and `sympy`; zero floating-point literals, zero `float()`, zero `assert`, strict `type(cond) is bool` `require()` raising `RuntimeError`).
- `check_output.txt` — exact captured stdout of `verify.py` (`ALL CHECKS PASSED (77773 exact checks)`).
- `log.md` — UTC-timestamped work and verification log.
- `issue_draft.md` — formatted Physics Commons submission draft (with placeholder fields and unchecked consent boxes).

## Offline Reproduction

Requires Python 3.13 (tested with Python 3.13.18) and SymPy 1.14.0 (with mpmath 1.3.0); no network access or external data files are needed. From a directory containing `verify.py` and `check_output.txt`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
diff -u check_output.txt out.txt
```

To also verify under optimization and randomized hash seeds:

```bash
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Expected result: exit code 0, empty stderr, and 19-line stdout (1,796 bytes, SHA-256 `89790a3a0d7f30a259a60e449e6c2931779a94951d73b800b5a4e32ae2e2bdf3`) ending with `ALL CHECKS PASSED (77773 exact checks)`. Runtime is approximately 5 seconds per single-threaded run.

## Sources

Full bibliographic entries, DOIs, and arXiv URLs are listed in `proof.md` Section 8 (and separated into opened sources vs. unopened classic references in `issue_draft.md`). Unrefereed preprints (`arXiv:2507.20949v1`, `arXiv:2609.38307v1`, `arXiv:2612.27370v1`) are cited strictly for context and are never used as premises.
