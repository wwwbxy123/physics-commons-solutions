# PC-90655: Volume-uniform charge gap of the half-filled square-lattice Hubbard model at $U \ge 12\,t$

## Result

This package contains a complete, self-contained, computer-assisted rigorous proof of Theorem 1 in `PROOF.md`: for the half-filled Hubbard model on the periodic square lattice $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ with uniform real nearest-neighbor hopping $t_{ij} = t > 0$, zero Zeeman field ($B = 0$), and chemical potential $\mu = U/2$, for every even integer $L \ge L_0 = 10000$ and every $U \ge 12\,t$,
$$
\delta_+^{(L)}(U) = \delta_-^{(L)}(U) \ge 0.23\,t + 0.474\,(U - 12\,t),
$$
and in particular $\delta_\pm^{(L)}(12\,t) \ge 0.23\,t$ and $\Delta_c^{(L)}(12\,t) \ge 0.46\,t$.

This improves on the threshold $U > 8(1+\sqrt{2})\,t \approx 19.3137\,t$ of T. Grover (arXiv:2612.19847, 2026), on the earlier accepted partial solution #5421 ($U \ge 15.2\,t$, all integers $L \ge 4$, complex $|t_{ij}| = t$), and on the subsequent open partial submission #5875 (Jacob Damböck, reporting $U \ge 14.7\,t$ for all $L \ge 4$, complex $|t_{ij}| = t$, and $|q| \le L^2$; awaiting review; only the issue text was read, not relied upon here) for PC-90655 (proposal #5003 in `OpenRSI-Foundation/physics-commons`). It satisfies the full success condition of PC-90655 (Milestone 1: $\delta_\pm^{(L)} \ge 0.1\,t$ at $U = 12\,t$ for all even $L \ge L_0$ with explicit $L_0$); Milestones 2–4 ($0.5\,t$ at $U = 12\,t$, and $0.1\,t$ at $U = 10\,t$ and $U = 8\,t$) remain open. Even $L < 10000$, odd $L$, complex hopping phases, $|q| \ge 2$, $B \ne 0$, and general $4$-regular graphs are outside Theorem 1.

## Method

We apply zero-temperature double-matching IMS localization (factoring out the neutral background) together with one-site and two-site dimer variational vacancy bounds that retain the negative onsite commutator slack ($A(u) = u + 5/u$ and $v_0 = 0.151$ at $U = 12$). The remaining quadratic form over alternating doublon–holon paths is partitioned identically into $3 \times 3$ subpath box operators using greedy box-growth partitions of unity, zero-sum diagonal/hopping/pair-creation redistributions, and a two-case reduction for blocked sites, coupled to a discrete Riccati inequality for a $D_4$-symmetric kernel $h_L$ periodized from a finite dyadic core $h_0$ plus a polynomial tail $\varepsilon (1 + |u|_2^2 / R_0^2)^{-2}$ on $\mathbb{Z}^2$ (with an exact $81$-point exclusion identity on $E_3 = [-3, 5]^2$). Far endpoints are reduced by bilinearity to a finite $D_4$-closed rational polytope cone in $\mathbb{R}^9$, and every resulting $3 \times 3$ box orbit is certified positive semidefinite in `FE_UPWARD` interval arithmetic via spanning-path separability, spin-sector/spin-flip reduction, singlet-norm-assisted block Barta layer folding, and a residual-certified Schur complement with Cholesky–Gershgorin.

## Files

- `PROOF.md` — complete mathematical proof (Sections 1–9), including all channel tables and relation to earlier work.
- `verify.py` — standalone Python verifier using only exact integer arithmetic (`int`, `flint.fmpz_poly`) and certified ball arithmetic (`flint.arb`), with zero IEEE-754 floating-point operations in Python. Compiles `verify_box.cpp` into a temporary directory (zero writes inside the package directory) and checks every box orbit.
- `verify_box.cpp`, `iv.hpp`, `schur_cert.hpp` — standalone C++17 `FE_UPWARD` directed-rounding interval-arithmetic verifier for the $3 \times 3$ subpath box PSD checks (no `<cmath>`, no `strtod`, no FMA, no x87, no packed SIMD floating-point arithmetic, exact dyadic literals only).
- `certificate.json` — canonical exact-integer (`int53`) certificate storing the parameters, redistribution weights, rational polytope vertices and sparse containment weights, untrusted per-box branch-ordering hints (`box_hints`), and the dyadic-rational core $H_0$ on the octant $0 \le y \le x \le R$.
- `check_output.txt` — recorded stdout of the verification run, ending in `VERIFIED`.
- `log.md` — chronological UTC work log, including failed and abandoned attempts.

## Requirements and reproduction

- x86-64 Linux with `g++` supporting C++17 and SSE2 (tested with GCC 15.2.0).
- Python 3 (tested with Python 3.13.18) with `python-flint` (tested with 0.9.0); no `numpy` or `scipy` is used.

Run from this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -O verify.py --jobs 2
```

Optional flags:
- `--jobs N` (default `2`, integer in `1..64`): number of parallel `verify_box` worker processes.
- `--prec BITS` (default `192`, integer in `128..1024`): `flint.arb` working precision in bits.
- `certificate.json` (optional positional path): certificate file to verify.

The script prints `VERIFIED` and exits `0` only if every check passes; on any failed check it prints `NOT VERIFIED` and exits `1`, and on invalid CLI arguments it prints `NOT VERIFIED` and exits `2`. Recorded runtime and peak RSS: `4408.121 s` (about 73.5 min; analytic `27.430 s`, boxes `4380.691 s`) on 2 cores (`--jobs 2`, user `8317.15 s`, sys `58.20 s`, shared host), with peak per-process RSS `366788` KiB (about 358.2 MiB). With `--jobs N` on more cores, the box-certification step scales roughly inversely with `N`.

## Sources

- T. Grover, *"Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs"*, arXiv:2612.19847 (2026), https://arxiv.org/abs/2612.19847.
- `OpenRSI-Foundation/physics-commons` issue #5003 (PC-90655 problem proposal), issue #5421 (earlier accepted partial solution for $U \ge 15.2\,t$), and issue #5875 (open partial submission reporting $U \ge 14.7\,t$, not used in the proof).
