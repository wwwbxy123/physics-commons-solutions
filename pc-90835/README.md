# PC-90835: Unbounded Disorder Regime and Metastability Barrier for the 3D Two-Species Nonreciprocal Ising Model

## Result and Scope

This package contains a **partial result** for **PC-90835** (the 3D two-species nonreciprocal Ising model on $\mathbb{Z}^3$ under continuous-time heat-bath Glauber dynamics with couplings $J, K > 0$).

We prove four rigorous theorems (Theorems 1–4) and an explicit constructive corollary (Corollary 3.1) in `PROOF.md`, backed by the certified verification script `verify.py`:

1. **Theorem 1 (Four-State On-Site Optimal Coupling):** Treating each site $(\sigma_x^A, \sigma_x^B) \in \{-1, +1\}^2$ as a four-state block with weighted distance $w_a(0)=0, w_a(1)=1, w_a(2)=a \in [1, 2]$ and cross-coupling opposite-species flips at $d_H = 2$, we prove uniform exponential ergodicity, unique stationary measure $\pi_{J, K}$ with $\mathbb{E}_\pi[\sigma_0^A] = \mathbb{E}_\pi[\sigma_0^B] = 0$, exponential decay $M(t) \to (0, 0)$ (no persistent oscillations), and exponential decay of spatial correlations on a region $\mathcal{D}_1$ that:
   - analytically and strictly contains the closed classical single-site Dobrushin domain $\{6\tanh J + \tanh K \le 1\}$ via $a = 2 - \frac{1}{4}\tanh K$;
   - contains the unbounded wedge $\{K \ge 6J + 1.25\}$ (exact asymptotic threshold $c_{\mathrm{exact}} = \frac{1}{2}\ln\!\bigl(\frac{21 + \sqrt{577}}{4}\bigr) \approx 1.21042$ at $a^* = \frac{\sqrt{577} - 21}{2} \approx 1.51041$);
   - contains the rectangle $(0, 0.126] \times (0, 0.35]$ and approaches $J = \frac{1}{4}\ln 2 \approx 0.17329$ as $K \to 0^+$.
2. **Theorem 2 ($\ell^p$-Hybrid Walsh–Fourier Contraction):** Decomposing observables on periodic tori $\Lambda_n = (\mathbb{Z}/(2n+1)\mathbb{Z})^3$ by site-support types $(U_1, U_2)$ with inner $\ell^p$ norms ($p \in [1, 2]$) and outer weighted $\ell^1$ sum, we retain the exact on-site skew-symmetric rotation $b_0 R_x$ on $U_1$ (with exact $b_0$ cancellation on $U_2$) and certify exponential contraction on:
   - the entire unbounded wedge $\mathcal{W}_{0.67} = \{(J, K) \in (0, \infty)^2 : K \ge 6J + 0.67\}$ (at $p = 3/2, r_2 = 1$; asymptotic limit $c_0(3/2) \approx 0.66499$);
   - the bridge $(0, 0.126] \times [0.35, 2.0]$, completing the entire uniform-in-$K$ strip $(0, 0.126] \times (0, \infty)$;
   - points well above both the 3D Ising critical coupling $J_c(\mathbb{Z}^3) \approx 0.22165$ and the swap-phase benchmark $6J = 1.6$ at $K = 2.0$ (e.g., $(J, K) = (0.2716, 2.0)$, $> 45\times$ larger than the classical bound $J_{\mathrm{known}}(2.0) \approx 0.005995$), proving $6 J_c(K) \ge K - 0.67 \to \infty$ as $K \to \infty$.
3. **Theorem 3 and Corollary 3.1 (Entire Subcritical 3D Ising Regime):** Combining Duminil-Copin–Tassion (2016) and Bauerschmidt–Dagallier (2024) with a heat-bath Dirichlet-form comparison, Harris finite-speed-of-propagation truncation, and basic-coupling perturbation in $K$, we prove uniform exponential ergodicity and zero magnetization for every $J \in (0, J_c(\mathbb{Z}^3))$ and $0 < K < K_0(J)$, with constructive self-avoiding-walk bounds ($c_8(\mathbb{Z}^3) = 387966$, $J_{\mathrm{SAW}} > 0.20291$) up to $J = 0.202$.
4. **Theorem 4 (Metastability Barrier Below $K = 6J$):** Whenever $\Delta = 6J - K \ge 8$, a self-avoiding-walk causal-chain and thinned seed-flip bound proves $M_A(t), M_B(t) \ge 1/2$ for all $0 \le t \le \frac{1}{40} e^{\Delta/2}$, showing that the linear asymptotic slope $K = 6J + O(1)$ of Theorem 2 is sharp up to an additive constant for uniform exponential decay.

**Open complement:** Both the full Main Task (existence vs. non-existence of persistent oscillations for all $J, K > 0$) and the full Related Question (absence of static order for all $J, K > 0$) remain open on the uncertified complement $(0, \infty)^2 \setminus \mathcal{D}$, which contains the low-temperature region $\{J \ge J_c(\mathbb{Z}^3),\; 0 < K < 6J + 0.67\}$ as well as the intermediate subcritical gap between $\mathcal{D}_1 \cup \mathcal{D}_2$ and $\mathcal{D}_3$ inside $\{0.126 < J < J_c(\mathbb{Z}^3),\; K_0(J) \le K < 6J + 0.67\}$ (e.g., $(0.20, 0.50)$).

## Files

- `PROOF.md`: Complete proof of Theorems 1–4, Corollary 3.1, and Lemmas 2.1, 2.2, 4.1, and 4.2.
- `verify.py`: Standalone Python verification script (746 lines; `sympy` exact algebra and 50-digit `python-flint` `arb` interval arithmetic; 155 checks, zero `assert`, zero `__debug__`, zero floating-point literals or casts).
- `check_output.txt`: Exact standard output produced by `verify.py` (ends with `VERIFIED`).
- `log.md`: Research and verification log with opened-source digests, abandoned attempts, environment details, and sibling file SHA-256 checksums.
- `README.md`: This overview file.

## How to Run Verification

Requires Python 3 with `sympy` and `python-flint` installed (tested with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0). Set `PY` to the path of a Python interpreter having those packages (for example, the interpreter inside a virtual environment):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 10 "$PY" -I -B -W error verify.py
```

Running with `-O` produces byte-identical output and zero stderr (`~6 s` wall time on a single core):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 10 "$PY" -I -B -O -W error verify.py
```

Passing any unexpected CLI argument (e.g., `verify.py --extra`) exits with status `2` and empty stdout.

## Sources

**Peer-reviewed sources logically invoked (Theorem 3):**
- R. Bauerschmidt and B. Dagallier, *Log-Sobolev inequality for near critical Ising models*, Comm. Pure Appl. Math. **77**, 2568–2576 (2024), doi:10.1002/cpa.22172 (arXiv:2202.02301v2).
- H. Duminil-Copin and V. Tassion, *A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model*, Comm. Math. Phys. **343**, 725–745 (2016), doi:10.1007/s00220-015-2480-z (arXiv:1502.03050v3).

**Context-only sources (not logically invoked):**
- Y. Avni, M. Fruchart, D. Martin, D. Seara, and V. Vitelli, *Nonreciprocal Ising model*, Phys. Rev. Lett. **134**, 117103 (2025) (arXiv:2311.05471v3; peer-reviewed).
- Y. Avni, M. Fruchart, D. Martin, D. Seara, and V. Vitelli, *Dynamical phase transitions in the nonreciprocal Ising model*, Phys. Rev. E **111**, 034124 (2025) (arXiv:2409.07481v2; peer-reviewed).
- J. Köppl, *On the absence of time-translation symmetry breaking in some non-reversible interacting particle systems*, arXiv:2602.22104v1 (25 Feb 2026; unrefereed preprint).
- J. Köppl, *Continuous symmetry breaking in discrete interacting particle systems: a Mermin–Wagner theorem and massless correlation bounds*, arXiv:2612.36902v1 (22 Dec 2026; unrefereed preprint).
