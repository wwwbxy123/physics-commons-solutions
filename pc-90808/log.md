# Verification and Provenance Log

## 1. Problem, Baseline, and Software Environment

- Problem statement (`problem.md`, `6956` bytes): SHA-256 `495745341011513e843f32f3cf6bbb5245425c6d5a3fcf096c34b16641902526`.
- Baseline repository: `wjw12/openrsi-triangle-network-energy-bounds`, commit `c62516e9c63023b65500e81a7b2853e7c9e54dd6` (code under Apache-2.0, documentation under CC BY 4.0; upstream `LICENSE` contains the standard Apache-2.0 text with no `NOTICE` file and no per-file copyright headers).
- Baseline bound for $g = 5$: $-0.4573$ ($13$-spin $T_1(e)$ certificate). Partial Answer (a) threshold: $-0.4553$.
- Certified bound achieved here: $-0.45251 = -45251/100000$ ($+0.00479$ above baseline, $+0.00279$ above threshold).
- Independent submission metadata note: `#6856` (`[PC-90808] Solution: A certified energy lower bound of −0.45465 per spin for triangle networks of girth at least five`) was accepted on `2026-12-25T00:07:07Z`. Its body, comments, and any linked repositories were not opened; this proof and certificate were developed independently, and $-0.45251$ is $+0.00214$ higher than $-0.45465$.
- Software versions: Python `3.13.18`, NumPy `2.5.5`, SciPy `1.18.1`.

### Consulted / Adapted Baseline Files

| File | Bytes | SHA-256 | Role |
|---|---:|---|---|
| `THEOREM.md` | 17453 | `5ccbadae5f122caf2f09740c5fd4d5ca6116d221421b293367b831e83d708611` | Problem formulation, `(C0)`, Corollaries 1–2 structure |
| `LICENSE` | 11358 | `c95bae1d1ce0235ecccd3560b772ec1efb97f348a79f0fbe0a634f0c2ccefe2c` | Upstream Apache-2.0 text |
| `proof/racah.py` | 2163 | `ffe520079b5d8cab71ebf74dbd2c2628b9dab33abede557137965b312707ab2b` | Adapted/modified recoupling helpers |
| `checks/review_1/own.py` | 6070 | `5f7e0721f4af00b3e94722fcf3a8c52c6f7a3a43cd167820d0fcf6727e863f33` | Adapted/modified `hw_pair`, `TYPES`, `star_basis` |
| `search/tree21.py` | 15800 | `c46f62cf35bc9610bd02ac0f1f8c729013f109db9d510795af927a1016464b82` | Adapted/modified basis construction & grouping |
| `proof/ring6/check21.py` | 19038 | `e67bae71a19d11b34a9058611c62d47e44d0639e195dd2b9a61de7483ab8713c` | Adapted/modified `prove_positive`, `star_basis`, `TYPES` |
| `proof/check.py` | 13496 | `694ca4a8cf6b806bc982b18f0440109bb1d113b2b1ba7166644c2fd49da2e232` | Adapted/modified `prove_positive` structure & imports |
| `proof/ring6/certificate/certificate.json` | 34 | `4936044398a88ebe3976beb8c9d9ee70b81c3b90cf3802409835c752bfe37863` | Unoptimized $g = 6$ baseline check |
| `proof/ring6/certificate/coefficients.npz` | 75565 | `4a11f7b58e48e7ef73eacbfb488f98b3147b3412790fd0640dd995e446466998` | Unoptimized $g = 6$ baseline check |

## 2. Certificate Generation Summary

1. **Quotient enumeration:** Exhaustive enumeration of all $2^{12} = 4096$ cross-pair edge subsets on $\{0,1\},\{2,3\},\{4,5\}$ with $\deg \le 2$ and $\operatorname{girth}(\text{core} + Q) \ge 5$, modulo $S_2 \wr S_3 = S_2^3 \rtimes S_3$ (order $48$), yields exactly $15$ non-isomorphic girth-$5$ quotients $Q_0, \dots, Q_{14}$ ($46$ total outer pair-spin orbits).
2. **Baseline check:** With the unoptimized baseline $g = 6$ certificate (`proof/ring6/certificate`), $11$ of $15$ quotients already cleared $-0.45530$; the four below were $Q_9$ ($-0.4553869$), $Q_{11}$ ($-0.4554039$), $Q_{13}$ ($-0.4556076$), and $Q_{14}$ ($-0.4563807$).
3. **Stage 1 optimization:** Joint L-BFGS optimization of the `(C0)` $T_1(e)$ counterterm parameters on $Q_0, Q_9, \dots, Q_{14}$ targeting $-0.4525$ converged ($v = 0$ at iteration $19$). Checking all $37$ precomputed block files (`Q0.pkl` covering all $10$ orbits of $Q_0$, plus $36$ orbit files covering $Q_1, \dots, Q_{14}$, totaling $46$ orbits) in double precision left $17$ violating blocks, worst $-0.4534938$ ($Q_1$, `0000`, $S=0$, `--`, $n=20$).
4. **Stage 2 active-set optimization:** Warm-started active-set L-BFGS across $39$ blocks (reduced to $29$–$30$ active blocks after refreshes) targeting $-0.4525$ reached iteration $16$ with $v = 1.611 \times 10^{-20}$ and estimated minimum $-0.4525000001$.
5. **Double-precision sweep:** All $37$ block files covering all $15$ quotients $Q_0, \dots, Q_{14}$ (all $46$ orbits, all total spins $S$, all symmetry irreps, largest block $n = 9620$ in $Q_5$) passed `E >= -0.452500` in double precision with `0` violating blocks.
6. **Integer export:** The counterterm was exported to `certificate.npz` (`63` symmetric `int64` matrices, `8716` upper-triangular entries, `75551` bytes, `bits = 40`, max $|k| = 128136686757 < 2^{37}$) and `certificate.json` (`target = "-0.45251"`, providing a $+10^{-5}$ margin in energy per spin, i.e. $+9 \times 10^{-5}$ in $6 K_v$, over $23\times$ above `MAX_ERR_BUDGET` $= 2^{26} / 2^{44} \approx 3.8147 \times 10^{-6}$). Round-trip comparison of `load_and_verify_counterterm` against the floating-point $6(h + Y)$ (with $h = (h_v + h_w)/6$) yielded max entry difference $1.961 \times 10^{-11}$, $\max_k \|6 Z_k\|_2 = 2.289743$, $\max_k \|6 Z_k\|_\infty = 3.757463$, `sym_err_max = 3` LSB at $2^{-44}$, and `err_Z = 825` LSB (with `RBITS_H = 52`).

## 3. Artifact Digests and Sizes

| File | Bytes | SHA-256 |
|---|---:|---|
| `verify.py` | 104144 | `f03ed21a0b4cb8ace9816088cdeb5b8ceda1726d1a39446e1df1c7f9e6f58c3a` |
| `certificate.json` | 35 | `5db26b4b55c748a6733a2cca1ab0ba280475e5bca6dc71dab592c8fe9aca064a` |
| `certificate.npz` | 75551 | `da37e2112ddfe6b008ad2b074362eead8ba2b7396932cc457ad6fb451cf2479c` |
| `check_output.txt` | 2801 | `a6352d9858ac15844601adcebec84a322e61a75c3dbb37250ec01724abcd9c79` |

## 4. Verification Runs (UTC)

All runs below executed on the exact `verify.py` digest `f03ed21a0b4cb8ace9816088cdeb5b8ceda1726d1a39446e1df1c7f9e6f58c3a` under `env -i PATH=/usr/bin:/bin OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 /path/to/python3` with `-I -B -W error` (no `HOME`):

- **Full verifier (normal mode):** `nice -n 10 ... -I -B -W error verify.py`
  Started `2026-12-24T22:46:25Z`, finished `2026-12-25T00:24:16Z` (elapsed `5871` s, `97m51s`), exited `0`, `0` bytes stderr, stdout saved verbatim to `check_output.txt`. Verified:
  - $15$ non-isomorphic girth-$5$ quotients (exhaustive over $4096$ subsets, every $T_1(e_i)$ has $13$ distinct edges);
  - `(C0)` exact symmetry and $\Pi Y \Pi = -Y$ (`bits=40`, `sym_err=3` LSB at $2^{-44}$, `max_inv_nnz=2`, `max|Y|=0.131`, `err_Z=825` LSB, `RBITS_H=52`);
  - Concrete graph checks: Petersen ($15$ spins, $g=5$), Heawood ($21$ spins, $g=6$), Möbius–Kantor ($24$ spins, $g=6$), Dodecahedron ($30$ spins, $g=5$), plus combinatorial telescope on Petersen;
  - All $1030$ blocks across all $15$ quotients and $46$ orbits strictly positive (`max_dim=9620`, smallest integer margin `235866299` on $Q_4$ at `sh=28, VB=18`, peak `max_err=21980695/67108864`).
- **Negative controls (`--self-test`, normal and `-O`):**
  - Normal: `2026-12-24T22:40:38Z` to `2026-12-24T22:40:45Z`, exited `0`, `0` bytes stderr.
  - `-O`: `2026-12-24T22:40:45Z` to `2026-12-24T22:40:53Z`, exited `0`, `0` bytes stderr.
  - Rejected girth-$4$ cube, raised target ($-0.4400$, `NOT proved positive`), corrupted coefficient ($+2^{37}$, `NOT proved positive`), asymmetric stored matrix ($+1$), and $4$-cycle (`((0,2),(0,3))`).
- **Unknown CLI argument (`--extra`, normal and `-O`):**
  - Exited `2`, `0` bytes stdout, stderr `Usage: python3 verify.py [--self-test]` in both modes (re-checked immediately before the full run at `2026-12-24T22:46:25Z`).
- **Targeted `verify_quotient_orbit` runs:**
  - `Q14` (`-O`, 8 threads): `2026-12-24T22:40:55Z` to `2026-12-24T22:41:11Z`, exited `0`, `0` bytes stderr, `(29, 511, 67400462607, 28, 20, 523077)`, `err_Z=825`, budget `67108864`.
  - `Q8` (normal, 8 threads): `2026-12-24T22:41:11Z` to `2026-12-24T22:46:16Z`, exited `0`, `0` bytes stderr, `(28, 4425, 6551231053, 28, 18, 17097476)`, `err_Z=825`, budget `67108864`.
- **AST check and `-O` coverage:** `verify.py` contains `0` `ast.Assert` nodes and `0` `__debug__` references. Because of the `97m51s` runtime and zero `assert`/`__debug__` statements, `-O` was tested on `--self-test`, `--extra`, and `Q14` rather than duplicating the full run.
- **Earlier independent raw-spin operator identity check (Petersen, $2^{15} = 32768$ Hilbert space, `2026-12-24 UTC`):** Constructed $Y(e; v, w)$ directly from the same `certificate.npz` via standard Condon–Shortley Clebsch–Gordan tensors without importing `verify.py`. Reported antisymmetry error `0.000e+00` across all $16$ $(P_B, P_A)$ pair-spin blocks and `||sum_v K_v psi - H_G psi|| / ||H_G psi|| = 3.418e-16` on a single real normalized random vector in $(\mathbb{C}^2)^{\otimes 15}$, using identical neighbor orderings from both endpoints (it did not compare `K_v` eigenvalues against `verify.py`).
