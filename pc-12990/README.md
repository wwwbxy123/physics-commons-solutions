# PC-12990: Nonlinear N=4 ghost-free massive gravity in four dimensions

- **Problem:** PC-12990 (`PC-012990`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-12990
- **Claim:** `partial result`
- **Verification mode:** `expert` (no official checking program for this problem)

## Summary of Results

We study a single isolated 256-state (128 bosonic, 128 fermionic) massive spin-2 multiplet of 16 supercharges with zero central charges around four-dimensional Minkowski space, with the unique $\mathcal{N}=4$ three-graviton vertex in the Einstein–Hilbert plus dRGT family ($\alpha_3 = -1/2$, equivalently $c_3 = 1/4$). Throughout, neither $R$-symmetry nor parity is assumed unless explicitly stated. We do not resolve the full problem in either direction; instead, we prove four self-contained theorems at cubic and quartic order and report supporting five- and six-point consistency checks:

1. **Theorem 1 (Complete cubic classification and minimal-coupling obstruction).** The space of all on-shell $\mathcal{N}=4$ cubic superamplitudes has complex dimension $43 = 1 + 42$: the unique $U(4)_R$-singlet vertex $\mathcal{A}_3^{(\mathbf{1}_0)}$ at $\alpha_3 = -1/2$ (from [1], §3.2) plus $42$ non-singlet scalar-sector vertices in $\mathbf{1}_4 \oplus \mathbf{10}_2 \oplus \mathbf{20}'_0 \oplus \overline{\mathbf{10}}_{-2} \oplus \mathbf{1}_{-4}$. All $27$ vector-sector candidates are $S_3$-odd and vanish, so $A_3(h, h, A) = 0$ for all $27$ massive vectors. On every scalar irreducible representation $R$, the trace-averaged gravitational coupling satisfies $|\frac{1}{\dim R}\operatorname{Tr}_R(c)| = 1$ on $\mathbf{1}_4, \mathbf{1}_{-4}$ and $1/2$ on $\mathbf{10}_2, \mathbf{20}'_0, \overline{\mathbf{10}}_{-2}$ (even without $U(4)_R$), obstructing minimal coupling of all scalars to $g_{\mu\nu}$ and ruling out any $T^6$ reduction of a 10D $\mathcal{N}=(1,0)$ theory with a two-derivative $R_{10} + m^2 V(g)$ cubic vertex (a four-derivative $1/m^2$ Gauss–Bonnet term in 10D vanishes in 4D and is not excluded by this cubic test). All components of $\mathcal{A}_3^{(\mathbf{1}_0)}$ scale as $O(E^2/M_{\mathrm{P}})$ in both massless three-point limits.

2. **Theorem 2 (Exact four-point $\mathcal{N}=4$ superamplitude and non-selection without a growth bound).** We construct a manifestly local, $S_4$-symmetric, $U(4)_R$-invariant, four-point $\mathcal{N}=4$ superamplitude $\mathcal{A}_4^{\mathrm{PM}}$ (with only simple poles at $s, t, u = -m^2$ and exact 256-state factorization) whose four-graviton projection matches dRGT at the partially massless tuning $(\alpha_3, \alpha_4) = (-1/2, 1/8)$, i.e., $(c_3, d_5) = (1/4, -1/32)$, where $S_2(\mathcal{K}) - \frac{1}{2}S_3(\mathcal{K}) + \frac{1}{8}S_4(\mathcal{K}) = 3 - e_2(X) + 3 e_4(X)$. All $256^4$ components of $\mathcal{A}_4^{\mathrm{PM}}$ scale as $O(E^6/\Lambda_3^6)$, and its exact $\Lambda_3$ decoupling limit combines the four-vector-multiplet structure of [1] (§6) with a local two-gravitino, two-vector-multiplet structure. Conversely, both $[h^2]^2$ and $[h^4]$ (hence $S_4(\mathcal{K})$, every $\alpha_4$, and every non-dRGT zero-derivative quartic potential) admit exact local $U(4)_R$-invariant $\mathcal{N}=4$ lifts scaling as $\Theta(E^8/\Lambda_4^8)$, so $\mathcal{N}=4$ supersymmetry alone does not select the quartic dRGT tuning without a high-energy bound.

3. **Theorem 3 (No $O(E^7)$ contact lemma and uniqueness of $\alpha_4 = 1/8$ above $\Lambda_4$).** Using a real $w$-shift, we prove that no nonzero pole-free $U(4)_R$-singlet four-point $\mathcal{N}=4$ superamplitude grows as $O(E^7)$ at fixed nonzero scattering angle. Consequently, any local tree-level four-point completion whose $U(4)_R$-singlet sector is $O(E^7)$ (and, in a $\Lambda_p = (m^{p-1}M_{\mathrm{P}})^{1/p}$ EFT expansion with $3 \le p < 4$, the $O(1/M_{\mathrm{P}}^2)$ slice) equals $\mathcal{A}_4^{\mathrm{PM}} + c_0 \mathcal{E}_0 + c_1 \mathcal{E}_1 + c_2 \mathcal{E}_2$, where $\mathcal{E}_{0,1,2}$ are the three $O(E^6)$ scalar-exchange superamplitudes (with $c_r \ge 0$ for a unitary action at fixed $m, M_{\mathrm{P}}$, at $p = 3$, or when $g_A = O(1)$, i.e., $g_A/M_{\mathrm{P}} = O(1/M_{\mathrm{P}})$). No solution exists for $p < 3$. Every $m$-independent $\alpha_4 \neq 1/8$ is excluded for all $p < 4$, including the massive Yang–Mills double-copy value $\alpha_4 = 7/48$ ($d_5 = -7/192$) and the vanishing-Galileon value $\alpha_4 = 9/64$.

4. **Theorem 4 (Obstructions to two-derivative and strictly second-order-EOM actions).**
   - **(a) Two-derivative no-go (fixed $m, M_{\mathrm{P}}$):** For a canonical unmixed unitary-gauge quadratic action (Fierz–Pauli $h_{\mu\nu}$, Rarita–Schwinger $\psi_\mu$, Dirac/Majorana $\chi$, massive $p$-forms with $p \in \{0,3\}$ for scalars and $p \in \{1,2\}$ for vectors, plus finitely many auxiliary fields with invertible non-derivative quadratic terms), no local action with at most $1$ derivative on cubic $FFB$ vertices and at most $3$ derivatives on quartic $F^4$ vertices (in particular, no standard two-derivative action with $d + n_F/2 \le 2$, with no bound on purely bosonic vertices) can realize the 16 supercharges at tree level through quartic order.
   - **(a') Bosonic companion:** In any $O(E^7)$ (or $\Lambda_p$, $3 \le p < 4$, at $O(1/M_{\mathrm{P}}^2)$) completion with 0-form scalars and 1-form vectors, one cannot simultaneously have $d \le 2$ on cubic $B^3$ vertices and $d \le 5$ on quartic $B^4$ vertices.
   - **(b) Massless decoupling-limit EOM obstruction:** No Lorentz-invariant local massless Lagrangian of 0-form scalars, Maxwell 1-forms, optional internal Kalb–Ramond 2-forms and 3-forms, and linearized symmetric spin-2 tensors (without auxiliary fields) whose Euler–Lagrange equations are of order at most $2$ (even in time derivatives alone) reproduces the $O(E^6/\Lambda_3^6)$ four-scalar amplitude $A_4|_{\mathbf{1}_0}(\phi_{\overline{\mathbf{10}},00}, \phi_{\mathbf{10}}^{00}, \phi_{\mathbf{20}'}^{01}, \phi_{\mathbf{20}'}^{23})|_{E^6} = \frac{1}{60\Lambda_3^6} t u^2$.

5. **Supporting 5- and 6-point checks (not used in Theorems 1–4).** Deterministic modular/$p$-adic checks show that pure dRGT at $(\alpha_3, \alpha_4) = (-1/2, 1/8)$ passes the five-point $E^{8-H}$ $\mathcal{N}=4$ superamplitude match ($21/21$ helicities and $32/32$ collinear $\langle 0k\rangle \to 0$ residues across two primes), six-point $E^{10-H}$ scaling ($12/12$ helicities), and finite-mass collinear-$q$ vanishing for $n_0 \le 3$ at both five and six points.

**What remains open:** Whether an all-orders (or even off-shell quartic) local higher-derivative $\Lambda_3$ effective action exists at $(\alpha_3, \alpha_4) = (-1/2, 1/8)$ (with any extra Ostrogradsky or Boulware–Deser modes at or above $\Lambda_3$, or eliminated via degenerate higher-order / auxiliary-field structures), and whether a higher-derivative effective action exists at a lower cutoff $\Lambda \le \Lambda_4$ (or with non-canonical quadratic actions, derivative-mixed auxiliaries, or spontaneously broken/nonlinearly realized supercharges).

## Method

We formulate massive on-shell $\mathcal{N}=4$ superspace using little-group-invariant Grassmann variables $\xi_{a,i}^\alpha$, project onto the $U(4)_R$-singlet sector via the exact $SO(6)$ harmonic projection $\Pi_{\mathbf{1}_0}$ (which preserves supersymmetry Ward identities, locality, and spin/helicity without assuming $R$-symmetry of the action), and combine exact symbolic algebra (for the Einstein–Hilbert plus dRGT Lagrangian, the one-line massive Yang–Mills BCJ numerator in $S_{ij}$, and all $126$ components of the four-point superamplitude in $\mathbb{Q}(x, r)$) with a real $w$-shift, a 126-state maximal-helicity four-fermion probe, and Weyl-spinor / Euler–Lagrange power counting.

## Files

- `README.md` — this overview, reproduction command, and source list.
- `proof.md` — complete, self-contained statements and proofs of Theorems 1–4, supporting five- and six-point checks, scope, and references.
- `verify.py` — standalone offline exact verification script (no user-level floating-point arithmetic and no finite SymPy `Float` objects; SymPy `1.14.0` internally invokes `evalf` on symbol-free constants and constructs `Float` only for infinities; no network access, no external file reads; uses `require()` raising `RuntimeError`, zero `assert` statements).
- `check_output.txt` — exact stdout from running `verify.py` in a clean directory (byte-identical under `-W error -I -B` and `-W error -I -B -O`; this is our own verifier output, not an official problem checker).
- `log.md` — chronological UTC-timestamped work log, including prior-art checks, exploratory runs, and corrected errors.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons` with submission-time fields left as explicit placeholders and consent boxes unchecked.

## Reproduction

Requires Python 3.10+ (uses `int.bit_count()`; tested with Python `3.13.18`), `sympy` (`1.14.0`), and `python-flint` (`0.9.0`). Run from a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
```

The script also produces byte-identical output with `-O` added (`python3 -W error -I -B -O verify.py`), writes nothing to stderr, and ends with `ALL CHECKS PASSED`.

## Sources Used

1. L. Engelbrecht, C. R. T. Jones, S. Paranjape, *Supersymmetric Massive Gravity*, JHEP 10 (2022) 130, https://arxiv.org/abs/2205.12982 (v2), https://doi.org/10.1007/JHEP10(2022)130
2. J. Bonifacio, K. Hinterbichler, *Bounds on Amplitudes in Effective Theories with Massive Spinning Particles*, Phys. Rev. D 98, 045003 (2018), https://arxiv.org/abs/1804.08686 (v2), https://doi.org/10.1103/PhysRevD.98.045003
3. A. Momeni, J. Rumbutis, A. J. Tolley, *Massive Gravity from Double Copy*, JHEP 12 (2020) 030, https://arxiv.org/abs/2004.07853 (v3), https://doi.org/10.1007/JHEP12(2020)030
4. L. A. Johnson, C. R. T. Jones, S. Paranjape, *Constraints on a Massive Double-Copy and Applications to Massive Gravity*, JHEP 02 (2021) 148, https://arxiv.org/abs/2004.12948 (v2), https://doi.org/10.1007/JHEP02(2021)148
5. C. de Rham, G. Gabadadze, A. J. Tolley, *Resummation of Massive Gravity*, Phys. Rev. Lett. 106, 231101 (2011), https://arxiv.org/abs/1011.1232 (v2), https://doi.org/10.1103/PhysRevLett.106.231101
6. S. F. Hassan, R. A. Rosen, *Resolving the Ghost Problem in non-Linear Massive Gravity*, Phys. Rev. Lett. 108, 041101 (2012), https://arxiv.org/abs/1106.3344 (v3), https://doi.org/10.1103/PhysRevLett.108.041101
7. N. A. Ondo, A. J. Tolley, *Complete Decoupling Limit of Ghost-free Massive Gravity*, JHEP 11 (2013) 059, https://arxiv.org/abs/1307.4769 (v2), https://doi.org/10.1007/JHEP11(2013)059
8. H. Elvang, M. D. Mitchell, *On extended supersymmetry of 4d Galileons and 3-brane effective actions*, JHEP 02 (2023) 089, https://arxiv.org/abs/2111.12686 (v1), https://doi.org/10.1007/JHEP02(2023)089
9. C. de Rham, L. Heisenberg, R. H. Ribeiro, *On couplings to matter in massive (bi-)gravity*, Class. Quant. Grav. 32, 035022 (2015), https://arxiv.org/abs/1408.1678 (v3), https://doi.org/10.1088/0264-9381/32/3/035022
10. C. de Rham, L. Heisenberg, R. H. Ribeiro, *Ghosts and matter couplings in massive gravity, bigravity and multigravity*, Phys. Rev. D 90, 124042 (2014), https://arxiv.org/abs/1409.3834 (v2), https://doi.org/10.1103/PhysRevD.90.124042
