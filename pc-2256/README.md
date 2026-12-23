# PC-2256: Absolute Continuity of the Complete Thermal FK–Ising Interface in the Dobrushin Square

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2256

## Result

The answer to PC-2256 is **affirmative** (`Claim: full solution`). Fix the open square $\Omega = (-1, 1)^2$, any two distinct boundary points $a, b \in \partial [-1, 1]^2$ (including corners and points on the same side), and any real $\lambda \neq 0$. Consider the planar $q = 2$ Fortuin–Kasteleyn (FK–Ising) random-cluster model on the square lattice of spacing $1/n$ in $[-1, 1]^2$ at inverse temperature $\beta_n = \beta_c + \lambda/n$ with Dobrushin boundary conditions (wired arc on the right, free arc on the left), and let $\nu$ be the law of critical chordal $\mathrm{SLE}_{16/3}$ in $(\Omega; a, b)$ on the space $(\mathcal{X}, d)$ of continuous oriented curves modulo increasing reparametrization.

- **Theorem 1.2 (Uniform KL bounds and mutual absolute continuity).** For every integer $K \ge 0$, real $\Lambda > 0$, integer $n_* \ge 4(K+1)$, every $K$-admissible Dobrushin approximation $(G_n, W_n, \gamma, \iota_n)_{n \ge n_*}$ of $(\Omega; a, b)$ (in particular, the canonical Dobrushin square $Q_n = \{-n, \dots, n\}^2$ with $K = 0$), and every sequence $(p_n)_{n \ge n_*} \subset (0, 1)$ satisfying $|p_n - p_c| \le \Lambda/n$, the discrete curve laws $\mu^n$ (at $p_n$) and $\mu_0^n$ (at $p_c$) satisfy
  $$\sup_{n \ge n_*} \mathrm{KL}(\mu^n \| \mu_0^n) < \infty \qquad \text{and} \qquad \sup_{n \ge n_*} \mathrm{KL}(\mu_0^n \| \mu^n) < \infty.$$
  Consequently, $\{\mu^n\}_{n \ge n_*}$ is tight in $(\mathcal{X}, d)$, and every subsequential weak limit $\mu$ is mutually absolutely continuous with respect to $\nu$, with $\mathrm{KL}(\mu \| \nu) < \infty$ and $\mathrm{KL}(\nu \| \mu) < \infty$. In particular, every Borel set of complete curves with $\nu$-probability zero has $\mu$-probability zero (and likewise for null sets in the $\nu$-completion).
- **Theorem 1.3 (All $L^r$ moments).** Under the same hypotheses, $\sup_{n \ge n_*} \mathbb{E}_{\mu_0^n}[(d\mu^n/d\mu_0^n)^r] < \infty$ for all $r \in (1, \infty)$ and $\sup_{n \ge n_*} \mathbb{E}_{\mu_0^n}[(d\mu^n/d\mu_0^n)^{-s}] < \infty$ for all $s \in (0, \infty)$. Hence every subsequential weak limit $\mu$ satisfies $d\mu/d\nu \in L^r(\nu)$ and $d\nu/d\mu \in L^r(\mu)$ for every $r \in [1, \infty)$.

The parameter hypothesis $|p_n - p_c| \le \Lambda/n$ covers both the Ising convention $p(\beta) = 1 - e^{-2\beta}$ ($\beta_c = \frac{1}{2}\log(1+\sqrt{2})$, $\Lambda = 2|\lambda|$) and the Potts convention $p(\beta) = 1 - e^{-\beta}$ ($\beta_c = \log(1+\sqrt{2})$, $\Lambda = |\lambda|$), taking $n_* \ge 4$ for the canonical square (or $n_* \ge 4(K+1)$ in general) with $n_* > |\lambda|/\beta_c$ (so $\beta_n > 0$ and $p_n \in (0, 1)$ when $\lambda < 0$) and, for the canonical square, large enough that $a_n \neq b_n$ and $F_n \neq \emptyset$ for all $n \ge n_*$. Both choices of which boundary arc is wired are covered by reflection (Remark 1.4(1)). This confirms Conjecture 2 of [GK25, §2.5] (for subsequential scaling limits of the interface) and rules out the mutual singularity noted as a possibility in [Par22, §1]. Uniqueness of the scaling limit $\mu_\lambda$ is not proved here; whenever full-sequence convergence holds (including in the disc-transferred topology of [OAI26, Theorem 2.1], see Remark 1.4(2)), the unique limit $\mu_\lambda$ is covered.

## Method

In the log-odds parameter $\theta = \log(p/(1-p))$, the $q = 2$ FK–Ising measure is an exponential family with sufficient statistic $o(\omega)$ (number of open edges). Adapting the KL/Rényi identity and edge-by-edge specific-heat cancellation of [Fen26] from spin Ising to FK–Ising, Taylor's formula cancels the first-order score (where the wired/free boundary energy asymmetry resides) and expresses both $\mathrm{KL}(P_{\theta_1} \| P_{\theta_0})$ and $\mathrm{KL}(P_{\theta_0} \| P_{\theta_1})$, as well as all Rényi moments, in terms of the variance decrease $\mathcal{V}_\theta(g) = \mathrm{Var}_\theta(o(\omega)) - \mathrm{Var}_\theta(o(\omega) \mid \gamma = g)$ (Proposition 3.1).

Comparing both variances against a common truncated infinite-volume reference $X_p = \sum_{e \in E_n} \chi_p(e; r_\Omega(e))$ cancels the $O(n^2 \log n)$ bulk specific heat and leaves $\mathcal{V}_\theta(g) \le C_{\mathcal{V}} n^2 \Pi_n(g)$, where $\Pi_n(g)$ is a logarithmic proximity functional of the inspected edges (Corollary 5.4). Unlike spin-Ising Dobrushin ($+/-$), the FK–Ising Dobrushin (wired/free) measure is an unconditioned FK–Ising measure whose boundary partition $[W_n]$ has at most one non-singleton block. A single monotone cut-vertex exploration coupling that stops before entering $W_n$ (Lemma 2.5) yields ratio mixing for arbitrary boundary conditions (Lemma 2.6), bulk covariance stability (Proposition 4.6), and boundary decoupling uniformly along the wired arc, along the free arc, across $a_n$ and $b_n$, and at corners (Lemma 5.2), with no boundary-disorder estimate and no direct use of a massive fermionic observable (the off-critical observable enters only inside the proof of the published RSW input [DCGP14, Theorem 1.3]). First-moment and exponential-moment bounds on $\Pi_n(\gamma)$ from near-critical RSW (Sections 6–7), together with lower semicontinuity of KL divergence and $L^r$ norms under weak convergence (Lemma 3.3), yield Theorems 1.2 and 1.3.

## Dependencies and Sources

Neither [Fen26] nor [OAI26] is invoked as a proof dependency; every intermediate lemma is proved from the published, peer-reviewed inputs listed below.

| Key | Role | Reference |
| --- | --- | --- |
| [CDCHKS14] | Proof input (published) | Chelkak, Duminil-Copin, Hongler, Kemppainen, Smirnov, *C. R. Math. Acad. Sci. Paris* 352(2), 157–161 (2014), https://arxiv.org/abs/1312.0533 (v2) |
| [KS17] | Proof input (published) | Kemppainen, Smirnov, *Ann. Probab.* 45(2), 698–779 (2017), https://arxiv.org/abs/1212.6215 (v3) |
| [DCGP14] | Proof input (published) | Duminil-Copin, Garban, Pete, *Comm. Math. Phys.* 326(1), 1–35 (2014), https://doi.org/10.1007/s00220-013-1857-0 ; https://arxiv.org/abs/1111.0144 (v4) |
| [DCM22] | Proof input (published) | Duminil-Copin, Manolescu, *Forum of Mathematics, Pi* 10, e23, 1–83 (2022), https://doi.org/10.1017/fmp.2022.16 ; https://arxiv.org/abs/2011.15090 |
| [CDCH16] | Optional cross-reference (published) | Chelkak, Duminil-Copin, Hongler, *Electron. J. Probab.* 21, Paper No. 5, 1–28 (2016), https://doi.org/10.1214/16-EJP3452 ; https://arxiv.org/abs/1312.7785 (v1) |
| [Fen26] | Method attribution only (unrefereed) | Feng, preprint, 23 Oct 2026, https://arxiv.org/abs/2610.32860 (v1) |
| [GK25] | Context only (published online 2026; arXiv v3 consulted) | Garban, Kupiainen, *Ann. Henri Poincaré* (2026), https://doi.org/10.1007/s00023-026-01740-w ; https://arxiv.org/abs/2502.02554 (v3, 24 Aug 2026) |
| [OAI26] | Context only (unrefereed) | OpenAI, preprint, 5 Oct 2026, https://aixiv.online/abs/2610.00976 (v1) |
| [Par22] | Context only (published) | Park, *Comm. Math. Phys.* 396(3), 1071–1133 (2022), https://doi.org/10.1007/s00220-022-04488-6 ; https://arxiv.org/abs/2103.04649 (v3) |

## Files

- `README.md` — this overview, dependency table, and reproduction instructions.
- `proof.md` — complete, self-contained analytical proof of Theorems 1.2 and 1.3.
- `verify.py` — standalone offline exact-arithmetic verifier (Python 3 standard library only: `collections`, `fractions`, `itertools`, `sys`; exact `int` and `Fraction` arithmetic, zero floats).
- `check_output.txt` — exact stdout of `verify.py` from a clean-directory replay (byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — chronological UTC-timestamped work log (prior-art searches, reference checks, exploratory numerical sanity check, proof development, and verification runs).
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders for submission-time metadata and unchecked consent boxes).

## Verification and Reproduction

PC-2256 has no official checking program (`verification: expert`). The proof in `proof.md` is purely analytical and does not rely on any computer-assisted calculation. The script `verify.py` is an independent, standalone exact-arithmetic consistency and inequality verifier covering the explicit arithmetic constants and floor/dyadic-count inequalities, the Lemma 1.1 exploration bijection and stopping-set property (exhaustive on $Q_1$, plus all 240 arcs on $Q_2$), the Proposition 3.1 KL/Rényi identities (exact Taylor series to order 6 and certified finite-$h$ rational-interval KL enclosures in both directions), conditional FKG, Lemma 4.2, the Lemma 2.5 cut-vertex factorization (with a two-block negative control), Lemma 5.2(2) quotient-graph invariants, Lemma 2.4(Rb) half-annulus geometry and BFS separation, the Lemma 7.1 functional-graph bound and kernel-sum endpoints, and the Lemma 4.3 dual-edge midpoint claim.

Run from a clean directory containing `verify.py` (Python 3.10+, no third-party packages, no network access):

```bash
python3 -I -B verify.py
python3 -I -B -O verify.py
```

Both commands should exit with status 0, emit nothing on stderr, and match `check_output.txt` byte for byte.
