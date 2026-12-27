# H16 / PC-90655: Volume-uniform charge gap and incompressibility of the half-filled square-lattice Hubbard model ($L \ge 4$, all $|q| \le L^2$)

## Result

This package contains a complete, self-contained, computer-assisted rigorous proof of Theorems 1–3 in `PROOF.md` for the half-filled Hubbard model on the periodic square lattice $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ ($V = L^2$) with uniform real nearest-neighbor hopping $t_{ij} = t > 0$, zero Zeeman field ($B = 0$), and chemical potential $\mu = U/2$,
$$
H_U = -t \sum_{\{i,j\} \in E(\Lambda_L)} \sum_{\sigma \in \{\uparrow, \downarrow\}} (c_{i\sigma}^\dagger c_{j\sigma} + c_{j\sigma}^\dagger c_{i\sigma}) + \frac{U}{2} \sum_{i \in \Lambda_L} (n_i - 1)^2,
$$
where $E_0^{(L)}(N)$ is the lowest eigenvalue of $H_U$ in the $N$-electron sector (over all $S^z$ sectors and all complex states), $\delta_\pm^{(L)}(U) = E_0^{(L)}(V \pm 1) - E_0^{(L)}(V)$, and $\Delta_c^{(L)}(U) = \delta_+^{(L)}(U) + \delta_-^{(L)}(U)$:

- **Theorem 1 (T1, `cert_t1.json`):** For every even integer $L \ge 4$, every integer $|q| \le L^2$, and every $U \ge 11.90\,t$,
  $$E_0^{(L)}(L^2 + q) - E_0^{(L)}(L^2) \ge |q|\,\bigl(0.25\,t + 0.463\,(U - 11.90\,t)\bigr).$$
- **Theorem 2 (T2, `cert_t2.json`, PC-90655 Milestone 2):** For every even integer $L \ge 4$, every integer $|q| \le L^2$, and every $U \ge 12\,t$,
  $$E_0^{(L)}(L^2 + q) - E_0^{(L)}(L^2) \ge |q|\,\bigl(0.51\,t + 0.460\,(U - 12\,t)\bigr),$$
  so $\delta_+^{(L)}(12\,t) = \delta_-^{(L)}(12\,t) \ge 0.51\,t$ and $\Delta_c^{(L)}(12\,t) \ge 1.02\,t$.
- **Theorem 3 (T3, `cert_t3.json`):** For every integer $L \ge 4$ (even or odd), every integer $|q| \le L^2$, and every $U \ge 12\,t$,
  $$E_0^{(L)}(L^2 + q) - E_0^{(L)}(L^2) \ge |q|\,\bigl(0.21\,t + 0.474\,(U - 12\,t)\bigr).$$

Relative to the unshifted Hamiltonian $H'_U = -t \sum_{\{i,j\}} T_{ij} + U \sum_i n_{i\uparrow} n_{i\downarrow}$, $E_0^{(L)}(V + q) - E_0^{(L)}(V) \ge D |q|$ is equivalent to $E'^{(L)}_0(V + q) - E'^{(L)}_0(V) - (U/2) q \ge D |q|$, so every ground state of $H'_U - \mu \sum_i n_i$ for $|\mu - U/2| < D$ lies strictly in the half-filled sector $N = V$.

Relative to PC-90655 (proposal #5003) and PC-4354 (H16, part 2), Theorem 2 achieves PC-90655 Milestone 2 ($\delta_\pm^{(L)} \ge 0.5\,t$ at $U = 12\,t$ for all even $L \ge L_0$, with $L_0 = 4$), Theorem 1 lowers the certified threshold below $12\,t$ for even $L \ge 4$, and Theorem 3 extends the $U \ge 12\,t$ threshold of accepted #6406 (even $L \ge 10000$, $q = \pm 1$, intercept $0.23\,t$) to all integers $L \ge 4$ (even and odd) and all $|q| \le L^2$ (with intercept $0.21\,t$; for even $L \ge 4$, Theorem 2 gives $0.51\,t$). Milestones 3–4 ($\delta_\pm^{(L)} \ge 0.1\,t$ at $U = 10\,t$ and $U = 8\,t$) remain open. Lattice sizes $L \le 3$, complex hopping phases (covered by accepted #5421 at $U \ge 15.2\,t$, #5804 at $U \ge 15\,t$, and #5875 at $U \ge 14.7\,t$), $B \ne 0$, finite temperature, and general $4$-regular graphs (covered by Grover, arXiv:2612.19847v1, at $U > 8(1 + \sqrt{2})\,t$) are outside Theorems 1–3.

## Method

We extend the $3 \times 3$ subpath double-matching IMS framework of accepted #6406 with four components, all proved from scratch in `PROOF.md`:

1. **Lifted-edge $\mathbb{Z}^2$ quotient and $L \ge 4$ vacancy bounds:** Expanding matching edges into $\mathbb{Z}^2$ displacements and quotienting $(\tilde\pi, \tilde o)$ by $L\mathbb{Z}^2$ removes the torus-periodization error identically, lowering $L_0$ to $4$ together with the $L \ge 4$ one-site constant $A_4(U) = U/2 + \sqrt{U^2/4 + 6}$ and dimer bound $v_0 = 146/1000$.
2. **All charge sectors $|q| \le L^2$ (including odd $L$):** Unordered families of $|q|$ vertex-disjoint alternating paths, a local bipartite particle–hole unitary $\mathcal{W}_{C_0 \setminus B}$ (handling $q < 0$ on odd $L$ without a global particle–hole map), and blocked-site checks on $(*, *)$ as well.
3. **Blocked-hop local-$U$ boost and exact CAR-bath $K_{1,4}(\lambda)$ vacancy bound (even $L \ge 4$):** Diagonal hopping terms blocked by background charges are retained as an inhomogeneous local-$U$ boost $H_R(\lambda^{\mathrm{raw}})$ and harvested on isolated vacancies by a spin-correlated $6$-parameter Kraus map on $K_{1,4}$, certified via an exact $16$-mode CAR-bath embedding (`verify_car.cpp`), $D_4^{\mathrm{cyc}}$-concavity, and a self-contained Lie–Trotter proof of same-sublattice spin positivity for arbitrary $U_j \ge 0$.
4. **Two-level $(\theta, \theta_0)$ gated subtraction and two-regime $U$-monotonicity:** A gated, symmetric, nonnegative subtraction on $3 \times 3$ boxes certified over all $512$ blocked-site masks $B \subseteq C_0$ via vertex-only $Q^{\mathrm{all}}$ breadth-first pruning (`verify_box.cpp`), coupled to a discrete Riccati inequality on $\mathbb{Z}^2$ and two-regime monotonicity on $[U_0, U_0 + \Delta_1]$ and $(U_0 + \Delta_1, \infty)$.

## Files

- `PROOF.md` — complete mathematical proof (Sections 1–9), including all channel tables and relation to earlier work.
- `verify.py` — standalone Python verifier using only exact integer arithmetic (`int`, `flint.fmpz_poly`) and certified ball arithmetic (`flint.arb`), with zero IEEE-754 floating-point operations, zero `assert` statements, and zero writes inside the package directory. Compiles the C++17 sources once into a temporary directory outside the package directory and checks all three certificates against hardcoded `EXPECTED_CLAIMS`.
- `verify_box.cpp`, `verify_car.cpp`, `iv.hpp`, `schur_cert.hpp` — certified C++17 `FE_UPWARD` directed-rounding interval-arithmetic translation units and headers (no `<cmath>`, no `strtod`, no FMA, no x87, exact dyadic literals only, MXCSR rounding and FTZ/DAZ checks).
- `gram_i64.cpp` — exact pure-integer 2-limb Karatsuba `__int128` Gram kernel (no floating-point operations).
- `hint_fast.cpp` — strictly untrusted batched Jacobi-PCG and approximate Cholesky witness generator (compiled separately with `-fno-lto` and without `-ffast-math`; every witness is independently certified in `FE_UPWARD`, and `check_fenv_clean()` runs after every hint call).
- `cert_t1.json`, `cert_t2.json`, `cert_t3.json` — canonical ASCII exact-integer (`int53`) certificates (schema `MOTT-v3`) for Theorems 1, 2, and 3.
- `check_output.txt` — recorded stdout of the full verification run, ending in `VERIFIED`.
- `log.md` — chronological UTC work log, including failed and abandoned attempts.
- `issue_draft.md` — draft submission metadata (placeholders left unfilled).

## Requirements and reproduction

- x86-64 Linux with `g++` supporting C++17, SSE2, and `__int128` (tested with GCC 15.2.0).
- Python 3 (tested with Python 3.13.18) with `python-flint` (tested with 0.9.0); no `numpy` or `scipy` is used.

Run from this directory (set `TMPDIR` to a writable directory outside the package directory if needed):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py --jobs 2
```

Optional flags:
- `--jobs N` (default `2`, integer in `1..64`): number of parallel C++ worker processes.
- `--prec BITS` (default `192`, integer in `128..1024`): `flint.arb` working precision in bits.
- `--selftest-only`: run Python and C++ selftests only (prints `SELFTEST ONLY PASSED`; does not certify any certificate).
- `--analytic-only`: run exact-integer and `arb` analytic checks only (prints `ANALYTIC ONLY PASSED`; does not run C++ box or CAR checks).
- `--allow-custom-claims`: skip exact-match check against the hardcoded release headline claims.
- `cert.json ...` (optional, up to `8` paths): defaults to `cert_t1.json cert_t2.json cert_t3.json`.

The script prints `VERIFIED` and exits `0` only if every check passes; on any failed check it prints `NOT VERIFIED` and exits `1`, and on invalid CLI arguments it prints `NOT VERIFIED` and exits `2`. Because `hint_fast.cpp` is compiled with `-march=native` and may emit FMA depending on the host ISA, witness-dependent diagnostics (`total_pcg_it`, `max_err`, `min_marg`) may vary slightly across CPU microarchitectures while every accepted witness is independently certified.

Recorded runtime and peak RSS: on x86-64 Linux with --jobs 2 (Python 3.13.18, python-flint 0.9.0, GCC 15.2.0), Run 1 (-I -B -W error) took 19117.25 s wall (5 h 18 m 37 s; 29849.81 s user, 650.26 s sys) with peak per-process RSS (ru_maxrss) 366,180 KiB (357.6 MiB), and Run 2 (-I -B -O -W error) took 16742.26 s wall (4 h 39 m 02 s; 27810.50 s user, 577.48 s sys) with peak per-process RSS (ru_maxrss) 366,064 KiB (357.5 MiB), producing byte-identical stdout (6,022 bytes) and empty stderr.

## Sources

- T. Grover, *"Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs"*, arXiv:2612.19847v1 (2026), https://arxiv.org/abs/2612.19847v1.
- `OpenRSI-Foundation/physics-commons` issue #5003 (PC-90655 problem proposal) and PC-4354 (H16, part 2); `OpenRSI-Foundation/hubbard-2d-lean` (`Hubbard.lean`, Hamiltonian convention check).
- Accepted #5421 (Grade B, 2026-12-23, commit `f72d3ec20b1bf0b321b42b3743d83406d168f73a`): $U \ge 15.2\,t$, all $L \ge 4$, complex $|t_{ij}| = t$.
- Accepted #5804 (Jiewen Wang, `wjw12`, Grade C, 2026-12-24, commit `73c10bfc3071`, `wjw12/hubbard-2d-certificates/tree/v2/H16-charge-gap`): $U \ge 15\,t$, all $L \ge 4$, all $|q| \le L^2$, complex $|t_{xy}| = t$ (`README.md` and `proof.md` inspected for comparison; independent from-scratch implementation relative to #5804, no code copied).
- Accepted #5875 (Jacob Damböck, `misterjac`, Grade B, 2026-12-24, commit `d1b2eda96c280640807e757ff547e9f38ccacd8a`): $U \ge 14.7\,t$, all $L \ge 4$, all $|q| \le L^2$, complex $|t_{ij}| = t$ (issue text and `proof.md` inspected; $A_4(U)$ and disjoint alternating-path families proved independently from scratch, no code copied).
- Accepted #6406 (Grade A, 2026-12-25): $\delta_\pm^{(L)}(U) \ge 0.23\,t + 0.474\,(U - 12\,t)$, $U \ge 12\,t$, even $L \ge 10000$, uniform real $t_{ij} = t$, $q = \pm 1$.
