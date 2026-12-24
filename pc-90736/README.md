# PC-90736: Partial Results on the 1D Bose–Hubbard Model at Unit Filling

**Problem:** PC-90736 (`OpenRSI-Foundation/physics-commons#5731`) — *The Mott transition of the one-dimensional Bose–Hubbard model at unit filling: prove the BKT exponent $\eta = 1/4$ (Luttinger parameter $K = 2$).*

**Status:** **Partial result.** Parts 1–3 of the Task and Milestones 1–4 remain **open** (neither $g_c < \infty$, nor asymptotic algebraic order $G_g^-(r) \ge c_g r^{-\eta_g}$, nor $\eta(g_c) = 1/4$ is proved or disproved).

## Summary of proved results

All results apply to the exact, untruncated one-dimensional Bose–Hubbard model ($n_j \in \mathbb{Z}_{\ge 0}$, $U = 1$, $g = t/U > 0$) with the exact definitions of $e(\rho, g)$, $\Delta_c(g)$, $g_c$, and $G_g^\pm(r)$ ($L \to \infty$ before $r \to \infty$). All proofs are logically self-contained. Theorems 1–4 are unconditional; Theorem 5 is conditional. Theorem 1(c) is the sole computer-assisted step.

1. **Theorem 1 (Strong-coupling Mott phase; unconditional):**
   - *(a)* Full Gutzwiller mean-field lobe: for all $g \in (0, g_{\mathrm{MF}})$ with $g_{\mathrm{MF}} = (3 - 2\sqrt{2})/2 \approx 0.085786$, $\Delta_c(g) \ge \sqrt{1 - 12g + 4g^2} > 0$ (with finite-volume open and ring bounds $E_{L, L+q} - E_{L,L} \ge \mu_+^{\mathrm{MF}}(g) q$ for $q \ge 1$ and $E_{L, L-q} - E_{L,L} \ge -\mu_-^{\mathrm{MF}}(g) q$ for $1 \le q \le L$), plus the RPA and exponential correlation upper bound $G_g^+(r) \le \frac{2}{\sqrt{1 - (g/g_{\mathrm{MF}})^2}} e^{-r \operatorname{arccosh}(g_{\mathrm{MF}}/g)}$.
   - *(b)* Purely analytic bound beyond mean field: $g_c \ge (351/449165)^{1/3} > 0.0921$, with $\Delta_c(g) \ge 0.03$ for all $g \in (0, 0.092]$.
   - *(c)* Computer-assisted bound (exact integer Collatz–Wielandt certificates, $K = 48$ bins, $9216$ states): $\Delta_c(g) \ge 0.02$ and $G_g^+(r) \le C(g)(9.387\, g)^r$ for all $g \in (0, 1000/9387)$, so $g_c \ge 1000/9387 > 0.1065$; and $\Delta_c(g) \ge 0.17$ for all $g \in (0, 100/986)$.
   - *(d)* Explicit strong-coupling asymptotics: $-4g^2 - 3456 g^4 \le e(1, g) \le -4g^2 + 129 g^4$ for $g \in (0, 1/24]$; $4g - 200 g^2 \le G_g^-(1) \le G_g^+(1) \le 4g + 6912 g^3$ and $1 - 6g - 20 g^2 \le \Delta_c(g) \le 1 - 6g + 662 g^2$ for $g \in (0, 1/50]$.
2. **Theorem 2 (Weak-coupling Bogoliubov law and mesoscopic coherence; unconditional):**
   - *(a)* Uniformly on $[\rho_{\min}, \rho_{\max}] \cap \mathbb{Q}$ for every compact interval $[\rho_{\min}, \rho_{\max}] \subset (0, \infty)$, $-C g^{-3/5} \le e(\rho, g) - \bigl(-2g\rho + \frac{1}{2}\rho^2 - \frac{\sqrt{2}}{3\pi}\rho^{3/2} g^{-1/2}\bigr) \le C (\ln g)^2 / g$ for large $g$.
   - *(b)* At $\rho = 1$, $1 - G_g^\pm(1) = \frac{1}{6\pi\sqrt{2}} g^{-3/2} + O(g^{-31/20})$, $\liminf/\limsup_{L\to\infty} \langle n_0(n_0 - 1) \rangle = 1 - \frac{\sqrt{2}}{\pi} g^{-1/2} + O(g^{-11/20})$, and $\partial_\rho^\pm e(1, g) \in \bigl[-2g + 1 - \frac{5}{3\pi\sqrt{2g}} - O(g^{-11/20}),\, -2g + 1\bigr]$.
   - *(c)* $G_g^-(r) \ge 1 - r^2(1 - G_g^-(1))$ for all $g > 0, r \ge 0$, and $G_g^-(r) \ge 1 - C \frac{(r^2 + g^{6/5})\ln g}{g^{8/5}}$ for large $g$, giving $G_g^-(r) \ge 3/4$ for $0 \le r \le c\, g^{4/5} (\ln g)^{-1/2}$.
3. **Theorem 3 (Coherence-to-gap bound and weak-coupling decay of $\Delta_c$; unconditional):**
   - *(a)* If $M_R^-(g) \ge \kappa R$ ($R \ge 16$, $\kappa \in (0, 1]$, $\kappa R \ge 16$), then $\Delta_c(g) \le \frac{2 \times 10^6}{\kappa^{7/2}} (R^{-1} + g R^{-3})$.
   - *(b)* For all $g \ge 2$, $\Delta_c(g) \le C\, g^{-4/5}\sqrt{\ln g}$ and $\limsup_{L\to\infty}(E_{L,L+1}(g) + E_{L,L-1}(g) - 2 E_{L,L}(g)) \le C\, g^{-4/5}\sqrt{\ln g}$.
4. **Theorem 4 (Structural reductions; unconditional):**
   - *(a)* $\Delta_c$ is upper semicontinuous on $(0, \infty)$ with $0 \le \Delta_c \le 1$, and $L e(1, g) - 2g \le E_{L,L}(g) \le L e(1, g) + 2g + 16g/\Delta_c(g)$ when $\Delta_c(g) > 0$ and $L \ge \max(3, 8g/\Delta_c(g))$.
   - *(b)* $\Delta_c(g) \limsup_{L\to\infty} \langle \Psi_L(g), |N_{[1,R]} - R| \Psi_L(g) \rangle \le 4g G_g^+(1) \le 4g$ for all $g > 0, R \ge 1$.
   - *(c)* If $\Delta_c(g) > 0$, then $\limsup_{L\to\infty} \sum_{r=0}^R G_L(r) \le C(g, \Delta_c(g)) \sqrt{R}$ (with explicit constants). Hence $G_g^-(r) \ge c r^{-\eta}$ for any $\eta < 1/2$ implies $\Delta_c(g) = 0$ (so the correlation bound of Milestone 2 implies Milestone 1, and if $g_c < \infty$ and $\eta(g_c) = 1/4$, then $\Delta_c(g_c) = 0$ and $\lim_{g \to g_c} \Delta_c(g) = 0$). Also $\sum_{r=1}^\infty G_g^-(r) = \infty$ implies $\limsup_{L\to\infty}(E_{L,L+1} + E_{L,L-1} - 2 E_{L,L}) \le 0$.
5. **Theorem 5 (Zero-temperature McBryan–Spencer bound; conditional):**
   - Assuming a uniform local quadratic static density-response lower bound with constant $\chi_* > 0$ on $\mathcal{H}_{L,L}$, $G_g^+(r) \le C\, r^{-1/(2\pi\sqrt{2g\chi_*})}$ for all $r \ge 1$.

## Methods

Theorem 1 uses a forward-gauge identity and a uniform excess-strand pairing in the continuous-time Dyson expansion to delete a single rooted space-time cycle from untruncated bosonic worldlines with weight ratio at most $1$, combined with a two-point chemical-potential shift, backtracking-triple exclusions (analytic for 1(b), binned Collatz–Wielandt transfer matrix for 1(c)), and a depth-2 unitary circuit trial state (1(d)). Theorem 2 pairs a coherent plus two-mode squeezed-vacuum upper bound with a canonical Neumann sub-box lower bound, coarse Neumann-cosine orthogonality, a per-mode Heisenberg/AM–GM inequality, and a weighted kinetic subtraction $\theta_r = 1/(2r)$. Theorem 3 applies disjoint-block smooth Susskind–Glogower CPTP channels separated by single gap sites, Theorem 4 combines block cutting with a localized Dirichlet-sine coherent displacement, and Theorem 5 applies a piecewise-$C^1$ imaginary-time gauge transformation with a Grönwall estimate on the finite-dimensional $N = L$ sector.

## Files

- `PROOF.md` — Complete, self-contained proofs of Theorems 1–5 and contextual references.
- `verify.py` — Verification script: untruncated exact-diagonalization convention checks, brute-force check of the excess-strand pairing bijection, symbolic and exact-rational checks for Theorems 1–5, and the exact integer Collatz–Wielandt certification for Theorem 1(c). Requires Python 3 with `numpy`, `scipy`, and `sympy` (tested with Python 3.13.18, `numpy` 2.5.5, `scipy` 1.18.1, `sympy` 1.14.0).
- `check_output.txt` — Exact stdout produced by `verify.py`.
- `log.md` — Research, literature provenance, and verification log.
- `README.md` — This overview.

## Running verification

From this directory, replacing `/path/to/python3` with a Python 3 interpreter that has `numpy`, `scipy`, and `sympy` installed:

```sh
env -i PATH=/usr/bin:/bin /path/to/python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin /path/to/python3 -I -B -O -W error verify.py
```

Both commands exit `0` with empty stderr, end with `VERIFIED`, and produce output matching `check_output.txt` byte-for-byte. Passing any extra command-line argument (for example `verify.py --extra`) exits `2` with `usage: verify.py` on stderr.

## Sources

Eleven arXiv papers are cited in `PROOF.md` strictly for context (no external theorem from them is invoked in the proofs); full bibliographic entries appear in the References section of `PROOF.md`, and exact URLs, fetch timestamps, byte sizes, SHA-256 digests, and inspected ranges are recorded in `log.md`.
