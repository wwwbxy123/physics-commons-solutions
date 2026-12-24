# Zero-Temperature 2D Katz–Lebowitz–Spohn Driven Lattice Gas (PC-90716)

## Result and Scope

This package contains a self-contained, rigorous **partial result** on the exact continuous-time two-dimensional Katz–Lebowitz–Spohn (KLS) driven lattice gas of PC-90716 (half filling, forward-only unit-rate jumps along $+x$, Metropolis transverse exchanges with $H = -4 \sum_{\langle i,j\rangle} n_i n_j$, no fast-rate approximation).

- **Theorem 1:** For every rectangular torus $\Lambda_{L_x, L_y}$ with integers $L_x \ge L_y \ge 4$ and $L_y$ even, $\mu_\infty := \lim_{\beta \to \infty} \mu_{\beta, L_x, L_y}$ exists and has exact support $\mathcal{T}_{L_x, L_y}$ (all row-constant longitudinal multi-strip configurations with every maximal cyclic run of full or empty rows of length $\ge 2$). The exact stochastic potential takes values $\Delta V(n) \in \{0, 3, 4\}$ when $L_y = 4$ and precisely the four values $\Delta V(n) \in \{0, 2, 3, 4\}$ when $L_y \ge 6$, with an explicit partition. For the finite-drive Metropolis chain $w(\beta(\Delta H + E\ell))$, the entire limiting measure $\mu_\infty$ and all leading prefactors $a_n$ are identically invariant for every $E > 12$; at $E = 12$ the support $\mathcal{T}$ and $\Delta V$ are unchanged; and for $E \in (0, 12)$ (with $L_x$ even) every vertical single strip becomes an isolated cost-$0$ sink of minimum exit cost $(12 - E)/4$.
- **Theorem 2:** On the square torus $\Lambda_L$ ($L \ge 4$ even), exact enumeration $|\mathcal{T}_L| = \sum_{k=1}^{\lfloor L/4\rfloor} \frac{L}{k} \binom{L/2 - k - 1}{k - 1}^2 \sim \frac{\sqrt{2\sqrt{5}/\pi}}{\phi} \frac{\phi^L}{\sqrt{L}}$ ($\phi = (1+\sqrt{5})/2$); proof that exponentially many non-ground-state configurations (energy excess up to $4(\lfloor L/4\rfloor - 1)L = L^2 - O(L)$) carry positive weight in $\mu_{\infty, L}$ for all even $L \ge 8$, with strict bounds $0 < m(\infty; L) < \frac{2}{L\sin(\pi/L)}$; exact non-thick mass decay $1 - \mu_{\beta, 4}(\mathcal{T}_4) = \Theta(e^{-12\beta})$ with $\lim_{\beta\to\infty} e^{12\beta}\mu_{\beta, 4}(B_1 \setminus \mathcal{T}_4) = 1696/13$, jumping to $1 - \mu_{\beta, L}(\mathcal{T}_L) = \Theta_L(e^{-8\beta})$ for all even $L \ge 6$; and $\mu_{\beta, L}(z_{\mathrm{vert}}) = \Theta_L(e^{-16\beta})$ for vertical single strips.
- **Theorem 3 and Corollaries 3.1–3.2:** Explicit non-asymptotic bound $\mu_{\beta, L_x, L_y}(\mathcal{T}_{L_x, L_y}^c) \le (2 L_x L_y)^{150 L_x^3 L_y^2} e^{-c(L_y)\beta}$ ($c(4) = 12$, $c(L_y) = 8$ for $L_y \ge 6$), yielding joint-limit longitudinal ordering on $\Lambda_L$ for $\beta(L) \ge 57 L^5 \ln L$ and full single-strip ordering on finite-width strips $L_y \in \{4, 6\}$ as $L_x \to \infty$ for $\beta(L_x) \ge 601 L_x^3 \ln L_x$ ($L_y = 4$) and $\beta(L_x) \ge 2026 L_x^3 \ln L_x$ ($L_y = 6$).
- **Open:** Milestone 1, the main Task ($\beta$ fixed, $L \to \infty$), and $\lim_{L\to\infty} m(\infty; L)$ remain open.

## Method

We project the microscopic chain onto row-count vectors (whose fibers are strongly connected by cost-$0$ 1D TASEP jumps of diameter $\le 2 L_x^2$), prove that a seed set of three adjacent partial rows reaches every row-count vector at cost $0$ via arc expansion and triple-peeling in at most $2 L_x L_y^2$ moves, classify all cost-$0$ sink strongly connected components (products of independent $2$- and $3$-state oscillators), analyze the adjacent one-defect basins $B_1^{\mathrm{adj}}(z)$ and level-1 traps, and combine a self-contained proof of the Markov Chain Tree Theorem (for Theorem 1) with stationary hitting-time, epoch-exit, and Dynkin occupation-time bounds (for Theorem 3).

## Files

- `PROOF.md` — Complete self-contained proof, scope statement, and relation to earlier work.
- `verify.py` — Pure standard-library Python 3 script (exact integer and rational arithmetic only; exits with status `2` on any command-line argument; ends with `VERIFIED`).
- `check_output.txt` — Exact stdout captured from running `verify.py`.
- `README.md` — This file.
- `log.md` — Dated UTC work log, source records (URLs and SHA-256 digests), and failed approaches.

## How to Run

```sh
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin python3 -I -B -O -W error verify.py
```

Both commands should exit with status `0`, emit empty stderr, match `check_output.txt` byte-for-byte, and finish with `VERIFIED`. Passing any extra argument (e.g. `--extra`) exits with status `2`.

## Sources

All logical steps in `PROOF.md` are self-contained. Contextual/model references (all opened in their arXiv versions; digests recorded in `log.md`):

1. B. Schmittmann and R. K. P. Zia, arXiv:cond-mat/9803392v1 (1998) [*Phys. Rep.* 301, 45–64 (1998)].
2. R. K. P. Zia, arXiv:0911.5421v1 (2009) [*J. Stat. Phys.* 138, 20–28 (2010)].
3. S. Caracciolo, A. Gambassi, M. Gubinelli, and A. Pelissetto, arXiv:cond-mat/0312175v1 (2003) [*J. Stat. Phys.* 115, 281–322 (2004)].
4. R. Lefevere and H. Tasaki, arXiv:cond-mat/0407552v1 (2004) [*Phys. Rev. Lett.* 94, 200601 (2005)].
5. H. Tasaki, arXiv:cond-mat/0407262v3 (2004; unrefereed preprint).
