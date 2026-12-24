# PC-7564: Four-derivative localization for toric five-dimensional black saddles

- **Problem:** PC-7564 (`PC-007564`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-7564
- **Claim:** `partial result` (no official checking program; no milestones)

## Summary of results

After restoring the overall prefactor $-i/(4\pi^2)$ corrected in Cassani and Turetta (arXiv:2606.16986v2, eq. (1.4), omitted in v1 and in the catalog statement; not treated as a counterexample), we distinguish two readings of the six-dimensional integral at first order $O(\alpha)$ in the four-derivative coupling parameter, under the explicit hypotheses (H1)–(H6) defined in `proof.md` Section 1.2:

- **(H1)** Smooth (possibly complexified, nowhere-degenerate) two-derivative BPS saddle with invertible $a_{IJ}$ and, for the corrected-saddle action, assumed existence of a smooth $O(\alpha)$ Reall–Santos perturbation in the same topological sector and fixed grand-canonical Dirichlet ensemble ($X^{(1)I} = o(1)$).
- **(H2)** Smooth effective $U(1)^3$ symmetry and nowhere-vanishing supersymmetric Killing vector $K \in \mathfrak{u}(1)^3_{\mathbb{C}}$ on the glued closed manifold $\bar M_5$ (loci where $S^2 = 0$ are allowed), with local $U(1)^3$-invariant gauge patches.
- **(H3)** Covered four-derivative superinvariants and frames: all three minimal 5D curvature-squared invariants (in GB frame); general-$n_V$ Weyl-squared (in GB frame) plus $R^2/RF/RF^3$; FI-gauged $C_{112}$ ($n_V = 1$, $X^1, X^3 \neq 0$) dilaton-Weyl $\mathrm{Log}$ invariant in the field-redefined Einstein frame; all permutations of the ungauged $C_{112}$/STU quartic vector invariants ($X^I, X^J \neq 0$); and the composite $L_{F^4}$ invariant at $g = 0$ (and on closed $\bar M_5$).
- **(H4)** Asymptotics and renormalization with shared flat boundary gauge connection $dA_{(0)}^I = 0$: either (H4a) FI-gauged global $\mathrm{AdS}_5$ in FG gauge with $S^1 \times S^3$ boundary, no $z^4\log z$ metric or $z^2\log z$ scalar modes, $\varepsilon - \varepsilon_0 = O(z^{3/2})$, and holographically renormalized subtraction $I_Z[M_5] - I_Z[N_5]$ with GHY, Myers, and the Cassani–Ruipérez–Turetta (2024) eq. (6.52) counterterms; or (H4b) ungauged flat $S^1 \times \mathbb{R}^4$ with $O(r^{-2})$ fall-off, $\varepsilon - \varepsilon_0 = O(r^{-1})$, and matched-boundary GHY plus Myers subtraction.
- **(H5)** Any $\alpha\tilde\lambda_{IJK}$ shift absorbed into $\tilde C_{IJK} = C_{IJK} + \alpha\tilde\lambda_{IJK}$ (or, in $\mathrm{AdS}_5$, obeying the vacuum-preservation condition eq. (6.64) of arXiv:2403.02410v2 with counterterm eq. (6.55)).
- **(H6)** Spin $\bar M_5$ and $M_6$, integral $U(1)$ bundles $P_I$, and $k_{IJK} n^I n^J n^K - k_I n^I \in 6\mathbb{Z}$ for all $n \in \mathbb{Z}^r$ (for $M_6$-independence modulo $2\pi i\mathbb{Z}$).

Main findings (full proofs and per-theorem prior-art table in `proof.md`):

1. **Reading (B) holds conditionally at $O(\alpha)$ (Lemma 2.1, Theorems 1–3, Corollary 2.2, Propositions 3.1, 4.1, 4.2).** Under (H1)–(H5), constructing the 5D off-shell Weyl-squared equivariant polyform directly (without 4D circle reduction) and gluing $M_5$ to $-N_5$ proves that the subtracted action equals the six-dimensional integral on $M_6$ with $R_{ab}$ replaced by the curvature $\tilde R_{ab}$ of a smooth extension of the shifted (basic) connection $\tilde\nabla = \nabla + L_\nabla \otimes \kappa$ (and $\eta_\kappa^I = -A^I - \Phi_0^I \kappa$), allowing patched $A^I$ and $S = 0$ loci, with no $U(1)^3$ action required on $M_6$. Under (H6), a spin $M_6$ always exists ($\Omega_5^{\mathrm{Spin}}(BU(1)^r) = 0$) and the result is independent of $M_6$ modulo $2\pi i\mathbb{Z}$. On a $U(1)^3$-equivariant $M_6$, this reduces to the BVAB fixed-point sum and matches the toric lens, ring, and $s = 4$ formulas via a four-ray tetrahedron identity.
2. **Reading (A) fails (Theorem 4).** If $R_{ab}$ is the unshifted Levi-Civita curvature of any smooth extension $(M_6, g_6)$ with a totally umbilical boundary (including product and warped collars, or any connection restricting to $\nabla^{(5)} \oplus d$ on $\bar M_5$), the identity fails on the smooth, real, positive-definite, unpatched minimal ungauged flat Euclidean Cvetič–Youm saddle for every $p > 0, a > 0$ whenever $k_1 \neq 0$ for the trivial bundle extension, and for arbitrary integral bundle extensions on spin $M_6$ when $k_1 \in \mathbb{R} \setminus \{0\}$ (where $I_{4\partial}$ alone shifts by $\frac{\pi i}{3} k_1 \mathbb{Z}$ and the combined $I_{2\partial} + I_{4\partial}$ shifts by $2\pi i\mathbb{Z}$ under (H6); for the first-order Reall–Santos functional, and for the corrected action under (H1)). With $u = p^2/a$, the discrepancy is $-\frac{\pi k_1}{24}\Delta(p, u)$ with $\Delta(p, u) > 0$ for all $u > 0$; at $u = 1$, $\Delta(p, 1)/p = \frac{6445}{512} - \frac{105}{8}\log 2 \in (3.490333880, 3.490333881)$.
3. **Counterterm-free $\mathrm{AdS}_5$ subtraction fails at $O(\alpha)$ (Theorem 3(3)).** Omitting $I_{\mathrm{count}}^{(1)}$ leaves a subtracted Myers density (in units of $\frac{\alpha}{16\pi G}\sqrt{g_{(0)}}$) of $32 l_2 z_c^{-2} + 40 l_2 t_2 + 32 l_0 q_2 + 32 l_4 + O(z_c^2)$ at fixed $z_c$ (and $+48 l_0 q_2$ when volume-matched for constant $q_2$, or $32 l_0 q_2 + 16 l_0 \langle q_2 \rangle_{S^3}$ in general).
4. **Explicit checks (Theorem 5).** Exact verification on the gauged unequal-charge $C_{112}$ $\mathrm{AdS}_5$ black hole ($t_1 = t_2 = 2, t_3 = 3, m = 1$, modulo the irreducible cubic $Y(y)$), and on patched three-center Gibbons–Hawking black-ring ($p_1 = 1, q = -1$) and $L(2,1)$ black-lens ($p_1 = -1, q = 2$) saddles via both four-nut disc filling and a two-patch $U_H + B_{I_1}$ decomposition, including explicit $\mathbb{Q}(i)$ globally smooth complex two-derivative saddles (neither Kontsevich–Segal–Witten allowability nor $O(\alpha)$ saddle existence is proved).

**What remains open:** Existence of the smooth $O(\alpha)$ saddle and higher orders in $\alpha$; standard-Weyl $\mathrm{Log}$ and gauged $F^4$ invariants for general $n_V \ge 2$ and any unclassified four-derivative invariants (plus $X^I = 0$ loci in Theorem 2(c)–(d)); the gauged $\mathrm{AdS}_5$ $O(z^0)$ holographic counterterm for $L_{F^4}$; non-normalizable $z^2\log z$ scalar sources, $z^4\log z$ metric terms, non-flat $dA_{(0)}^I \neq 0$, and other boundaries; $K = 0$ loci on $\bar M_5$; and non-spin ($\mathrm{spin}^c$), half-integral-flux, or orbifold-$M_6$ quantization.

## Package contents

- `README.md` — this summary and reproduction instructions.
- `proof.md` — complete proof, hypotheses (H1)–(H6), per-theorem prior-art table, and references.
- `verify.py` — standalone offline exact verification script (14,634 checks; zero float literals, zero `assert` statements).
- `check_output.txt` — exact stdout captured from `verify.py` (12 lines, 1,250 bytes).
- `log.md` — chronological UTC research and verification log.
- `issue_draft.md` — draft Physics Commons submission issue (with four placeholders and unchecked consent boxes).

## Reproduction

Requires Python 3.13.18 with SymPy 1.14.0 (with transitive dependency mpmath 1.3.0) and python-flint 0.9.0 (FLINT 3.6.0). From an empty directory, run (observed runtime 33–64 s single-threaded):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B /path/to/verify.py > out.txt 2> err.txt
cmp out.txt /path/to/check_output.txt && test ! -s err.txt
```

(If the packages live in a virtual environment, invoke that interpreter directly so `-I` still locates its `site-packages`.) All 14,634 checks are deterministic and offline; the same stdout was reproduced identically under `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.

## Sources

Full bibliographic details for all 19 directly opened refereed papers, 9 directly opened unrefereed preprints (never used as premises), and 6 unopened classic references (verified via Crossref) appear in `proof.md` Section 7.2 and `issue_draft.md`.
