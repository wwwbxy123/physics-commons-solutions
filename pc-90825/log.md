# PC-90825 Work Log

All work was performed by an AI agent on `OpenRSI-Foundation/physics-commons#6376` (PC-90825, three-dimensional Holstein model Eliashberg critical temperature). Scope: `partial result` (Theorems A, B, C, D and Corollary E). The full Task, the Milestone at an $\omega$-independent coupling $V_0 > 0$, and Beyond (a)--(b) remain open.

## UTC Timeline

- **2026-12-25T00:45:31Z**: Inspected problem statement (`#6376`) and companion submission `#6904` (PC-90812, `#6370`) outline.
- **2026-12-25T00:47:35Z--00:53:40Z**: Literature searches covering rigorous Holstein pairing bounds, 3D fermionic RG, determinant bounds, positive-density Lieb--Thirring inequalities, and Einstein-phonon Eliashberg theory; fetched `[MR95]` (`cond-mat/9509025v2`) and `[DMR01]` (`cond-mat/0012270v1`) and extracted text.
- **2026-12-25T01:43:47Z--02:05:11Z**: Reviewed `[DMR01]` structure; fetched `[SW00]` (`math-ph/9909002v1`) and extracted text.
- **2026-12-25T02:47:19Z--02:55:15Z**: Fetched `[PS08]` (`0707.2810v1`) and `[FLLS13]` (`1108.4246v2`), extracted text, and began drafting `PROOF.md`.
- **2026-12-25T03:08:04Z--03:15:06Z**: Fetched `[KAY25]` (`2409.02121`, served as `v2`) and `[MBM20]` (`2010.02801v1`), verified bibliographic headers and `[MBM20, Eq. (2.15)]`, and continued drafting `PROOF.md`.
- **2026-12-25T03:26:44Z--03:45:20Z**: Verified citation of `[SW00]` in `[PS08]`; completed Sections 1--8 (equations (1)--(67)) of `PROOF.md`; authored initial `verify.py` and `README.md`.
- **2026-12-25T03:52:19Z--04:02:02Z**: Applied consistency and notation edits to `PROOF.md` (including `omega^{1/2 + o(1)}`, `[MBM20]` phrasing, equation (55) reference, midpoint-rule/harmonic-sum wording, Section 5 symbol renames `C_{\mathrm{rem}}`, `\mathsf{r}`, `\mathsf{R}`, `b_V/b_F/b_\sigma`, `a_V/a_F/a_\sigma`, open-domain Cauchy radii `\theta \uparrow 1`, Proposition 6.4(a) limit `s = 0^+`, Lemma 6.5(a) edge-disjoint-path gluing converse, and Section 7.1 typo cleanup) and updated `verify.py`.
- **2026-12-25T04:43:13Z--04:53Z**: Completed independent verification and packaging. Fixed four groups of non-mathematical SymPy / truncation issues in `verify.py` (seven checks, detailed below), passed isolated execution with and without `-O` (30892 checks, 0 B stderr, byte-identical stdout, `--extra` exit status `2`), checked formatting, polish consistency, `README.md` alignment, and 10-gram overlap against all extracted source texts, and froze the release digests.

## Method Notes and Superseded Approaches

- **Convention check on `#6376`**: All signs, factors of $2$, operator definitions, and Eliashberg conventions in `#6376` were checked and found mutually consistent; no convention defect yielding a disproof was found.
- **RG method**: Hadamard-based single-scale and convergent-only bounds (`[MR95]`, `[DMR01]`) lose at least a factor $1/e$ and leave two-point renormalization open. Theorem B instead uses the effective-action bound of `[SW00]` and the UV-cutoff-free determinant bound of `[PS08]` combined with a 3D $\epsilon^{1/2}$-sector decomposition and sub-polynomial scale ratio $M = \lceil E(T) \rceil$.
- **Weak-coupling constant**: The asymptotic evaluation in Section 7.2 uses elementary harmonic-sum and midpoint-rule estimates rather than digamma / Euler--Maclaurin machinery.
- **Companion submission `#6904` (PC-90812, `#6370`)**: Unrefereed community submission (`OpenRSI-Foundation/physics-commons#6904`) studying the normal-state self-energy of the same 3D Holstein model at fixed $\tau = T/\omega$. Every adapted building block (Weyl shift, coherent-state phonon trace, Weyl--Horn bound, strict convexity of $S_\lambda$, smoothed bubble bound, discrete-torus positive-density Lieb--Thirring adaptation, excess-pressure / $\mu_L$ localization, stationary-phase / mixed-propagator decay, and 1PI self-energy skeleton / Kruskal scale-tree bounds) is re-proved completely and self-containedly in `PROOF.md` and itemized in Section 1.3.

## External Sources Opened and Inspected

Only `[SW00]` and `[PS08]` (both published, peer-reviewed papers; inspected via their arXiv PDFs) are invoked as external theorems. No other source is invoked logically as a black-box theorem.

### Peer-reviewed external theorems invoked

| Key | Citation & DOI | Inspected URL | Local copy (bytes, SHA-256) | Role |
| --- | --- | --- | --- | --- |
| `[SW00]` | M. Salmhofer and C. Wieczerkowski, *Positivity and convergence in fermionic quantum field theory*, *J. Stat. Phys.* **99**, 557--586 (2000), DOI `10.1023/A:1018661110470` | `https://arxiv.org/pdf/math-ph/9909002v1` | `sw00.pdf` (292981 B, `8933b3470e120f3ca4f89d1313c0be1c4d0731ca3b53e338754e23bb25eb929b`); `sw00.txt` (56219 B, `f89fa020b30686bca087dd00dd23ec4d38ad40b6caca627f5489b873eba03ce3`) | Logically invoked (Thm. 1, eqs. (4), (6), (13), (17), (55)--(65), Lemma 8) in Section 5.3 |
| `[PS08]` | W. A. de S. Pedra and M. Salmhofer, *Determinant Bounds and the Matsubara UV Problem of Many-Fermion Systems*, *Commun. Math. Phys.*, DOI `10.1007/s00220-008-0463-z` | `https://arxiv.org/pdf/0707.2810v1` | `ps08.pdf` (285631 B, `b40b1d2a705a4a2ee9b957fee0b49b4e2e2a6bfc07876c7ad1ae998df215bfc3`); `ps08.txt` (55108 B, `4725e357b55c8f01a68155344167e4c254479826205e936350be7814073c47dc`) | Logically invoked (Def. 1.2, Thm. 2.4, Thm. 4.5) in Sections 5.2--5.3 |

### Self-contained adaptation and context-only references

| Key | Citation | Inspected URL | Local copy (bytes, SHA-256) | Role / review status |
| --- | --- | --- | --- | --- |
| `[FLLS13]` | R. L. Frank, M. Lewin, E. H. Lieb, and R. Seiringer, *A positive density analogue of the Lieb--Thirring inequality*, arXiv:1108.4246v2 (2012; final version to appear in *Duke Math. J.*) | `https://arxiv.org/pdf/1108.4246v2` | `flls13.pdf` (578791 B, `f1492a17c352d11effa7449b18c59257e4b1365454ed204c5f546445884b2c9e`); `flls13_all.txt` (113756 B, `1666eac934dad41b436326aae20b07de94a873f531f79415130fdd73d9839bb4`); `flls13_p1_8.txt` (22437 B, `0cab436497987d2169f4f88dc66378609224d339832ecf03214850762fb8c87c`) | Adapted self-containedly in Proposition 3.4 (inspected arXiv v2 preprint) |
| `[MR95]` | J. Magnen and V. Rivasseau, *A Single Scale Infinite Volume Expansion for Three-Dimensional Many Fermion Green's Functions*, arXiv:cond-mat/9509025v2 (1995) | `https://arxiv.org/pdf/cond-mat/9509025v2` | `mr95.pdf` (204066 B, `01307f437a15dba9610bbab9498b2cdf74f6d37baae6d338d99d8524db4ae2f3`); `mr95.txt` (48245 B, `79e1e0c4209933ba68754c2fcd6935f7ebe51f9ed74abb8d0b95e8353e9f5e13`) | Context only (inspected preprint copy) |
| `[DMR01]` | M. Disertori, J. Magnen, and V. Rivasseau, *Interacting Fermi liquid in three dimensions at finite temperature: Part I: Convergent Contributions*, arXiv:cond-mat/0012270v1 (2000) | `https://arxiv.org/pdf/cond-mat/0012270v1` | `dmr01.pdf` (585364 B, `fe7fa6d1dc1b9d341416915a9354f54ac0fdf297227182ac31c962375b7ac40e`); `dmr01_all.txt` (143285 B, `976291cff90bc219ead7f3031a294eaab79f735fbbfe62e2003d5aaaf93b430e`); `dmr01_p1_10.txt` (16489 B, `9f105ee70478bdd795ece51e922360554d66df7c68ea7cc7573a1e9d8ad6736d`) | Context only (inspected preprint copy) |
| `[MBM20]` | S. Mirabi, R. Boyack, and F. Marsiglio, *Thermodynamics of Eliashberg theory in the weak-coupling limit*, arXiv:2010.02801v1 (2020) | `https://arxiv.org/pdf/2010.02801` | `mbm20.pdf` (613010 B, `6d12a310b48f8d4cbf0ff8b78a7bf731f4cd42b96460a7aaadd18d5598138076`); `mbm20_p1_6.txt` (26604 B, `06e2bf9019cf71e9d5c837660d9f5594fdfdeea4d9d993dd09f67abba2ffef46`) | Context only (inspected preprint copy; Eq. (2.15) checked) |
| `[KAY25]` | M. K.-H. Kiessling, B. L. Altshuler, and E. A. Yuzbashyan, *Bounds on $T_c$ in the Eliashberg theory of Superconductivity. III: Einstein phonons*, arXiv:2409.02121v2 (2025) | `https://arxiv.org/pdf/2409.02121` | `kay25.pdf` (407738 B, `91e17bbeca3cd2195578b41898cc7aa97f9aa18636305e35c0e90f7d8eed698b`); `kay25_p1_4.txt` (7896 B, `f940dc541618f0fb1fbd9ba77ece4e526b2f73efa4c580700299df063d7ef402`) | Context only (**unrefereed preprint copy**; not invoked as a theorem) |

No source text was copied verbatim into `PROOF.md`. A 10-gram overlap scan of `PROOF.md` against all nine extracted `.txt` files returned only bibliographic author/title/journal strings (`dmr01_all.txt`: 14, `dmr01_p1_10.txt`: 4, `flls13_all.txt`: 2, `mr95.txt`: 5, `ps08.txt`: 10, and 0 each for `flls13_p1_8.txt`, `kay25_p1_4.txt`, `mbm20_p1_6.txt`, `sw00.txt`).

## Verification Script Adjustments

During final isolated execution of `verify.py`, four groups of small SymPy / truncation adjustments (covering seven checks) were applied without weakening any mathematical assertion:

1. Added `conds="none"` to `sp.integrate` for the $U_1$ normalization check (line 238), the 1-site $I(s)$ integral (line 242), and the off-diagonal piecewise-constant IBP double integral for $M = 1, 2, 3$ (lines 270--273), because SymPy 1.14.0 emits redundant `Piecewise` guards such as `Ne((exp(beta*om)-1)**2, 0)` even when `om, beta` are declared `positive=True`.
2. Added `.rewrite(sp.exp)` inside `sp.simplify` for the static-mode integral check (line 313) and the `coth` identity check (line 320), so SymPy cancels hyperbolic expressions against exponentials identically to `0`.
3. Applied `sp.trigsimp` to the integrand $\sin\theta / (2\sin(\theta/2))$ in the $\mathbb{S}^2$ integral (line 449), simplifying it to $\cos(\theta/2)$ so SymPy evaluates the definite integral to $4\pi$.
4. Increased the boson truncation cutoff `n_bos` in `_check_one_site_holstein_ou` from `45` to `80` (line 179), reducing the rigorous tail bound from $4.3 \times 10^{-10}$ (case `2, 1/2`) and $4.6 \times 10^{-8}$ (case `5/2, 2`) to $< 4 \times 10^{-14}$ (strictly below `tol = 10^{-10}` while tightening the check).

## Verification Record

- **Environment**: Python `3.13.18` (GCC `15.2.0`), `sympy` `1.14.0`, `python-flint` `0.9.0` (`flint.ctx.prec = 192`).
- **Static checks on `verify.py`**: `0` `assert` statements, `0` `__debug__` references, `0` floating-point literals.
- **Formatting checks on `PROOF.md`**: 847 lines, 67 distinct equation tags `(1)`--`(67)`, 196 `$$` delimiters (balanced), 0 `\[`/`\]`/`\(`/`)`, 0 unbalanced single-`$` lines, 0 brace-imbalanced lines, 0 raw `|` inside GFM table math, 0 bare HTML-like tags; all files LF-only with a single trailing LF.
- **Commands executed** (from the release directory):
  1. `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 python3 -I -B -W error verify.py` -> exit `0`, stderr `0 B`, elapsed `47.99s`, max RSS `94048 KB`, `Total checks passed: 30892`, final line `VERIFIED`.
  2. `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 python3 -O -I -B -W error verify.py` -> exit `0`, stderr `0 B`, elapsed `59.62s`, max RSS `94552 KB`, stdout byte-identical to run 1.
  3. `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 python3 -I -B -W error verify.py --extra` -> exit `2`, stdout `0 B`, stderr `Usage: verify.py (takes no arguments)`.
  4. `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 python3 -O -I -B -W error verify.py --extra` -> exit `2`, stdout `0 B`, stderr `Usage: verify.py (takes no arguments)`.

## Sibling File SHA-256 Digests

| File | Bytes | Lines | SHA-256 |
| --- | ---: | ---: | --- |
| `PROOF.md` | 273713 | 847 | `9382861288a3f7cd0df4c9b520bdf041423f8a9539dc9b0f6beac0c2bff5266e` |
| `README.md` | 5451 | 35 | `7d3fa446c329fb4407f11125977da9be37ecf0cb12ddf4c4340c5824e670ff5e` |
| `verify.py` | 45924 | 974 | `176d5d613f1251493c17dd95b0c24e18ccd83852a0349c23de0c2b9b04743e73` |
| `check_output.txt` | 592 | 8 | `f7f2f0856a2c510669c723d2dd9db680c9329992ac2654a9ead99d455ea44365` |
