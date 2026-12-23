# PC-6348: A Fixed Quantum Channel with No Finite Coherent-Information Saturation

- **Problem:** PC-6348 (`PC-006348`) — [A fixed quantum channel with no finite coherent-information saturation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6348)
- **Claim:** `full solution` (whole problem; `verification: expert`, no official checking program, no milestones)
- **Answer:** **Yes.** There exists a fixed finite-dimensional memoryless CPTP map $\Phi$ with $q_n(\Phi) < Q(\Phi)$ for every positive integer $n$.

## Result Summary

For each integer $d \ge 2$ and $\delta, r \in (0, 1)$, `proof.md` defines the CPTP map $\Phi_{d, \delta, r} : \mathcal{L}(\mathbb{C}^{d+1}) \to \mathcal{L}(\mathbb{C}^{2d+2})$ (environment dimension $d + 1$, Kraus rank $d + 1$) as a shared-environment direct sum of the $d$-dimensional quantum erasure channel of erasure probability $1 - \delta$ (on $\mathcal{H}_0 = \mathbb{C}^d$, output in $\mathcal{B}_0$) and a single orthogonal input state $|{*}\rangle$ mapped to a pure state on $\mathcal{B}_1 \otimes \mathcal{H}_E$ with full-rank environment marginal $\sigma_* = \operatorname{diag}(1 - r, r/d, \dots, r/d)$.

- **Theorem 1 (`proof.md`, Section 1.3):** Whenever $d \ge 5$ and $\delta, r \in (0, 1)$ satisfy
  $$\max(\delta, r) + 2\delta \log_2 d \le \frac{1}{10000}, \qquad \gamma := \frac{1 - \delta + \delta d^2}{d(1 - \delta)^2} \le \frac{10}{49},$$
  every global maximizer $\rho$ of $I_c(\Phi^{\otimes n}, \cdot)$ at any $n \ge 360$ is sector-diagonal and strictly positive definite, and there exists $m_0 \ge 2$ such that for all $m \ge m_0$, $\rho^{\otimes m}$ is not a local maximizer of $I_c(\Phi^{\otimes mn}, \cdot)$ (so $q_n(\Phi) < q_{mn}(\Phi)$). Consequently, for every integer $n \ge 1$ there exists $M \ge 2$ with $q_n(\Phi) < q_{Mn}(\Phi)$, hence $q_n(\Phi) < Q(\Phi)$ for every $n \ge 1$, and $1 - \max(\delta, r) \le q_1(\Phi) < Q(\Phi) \le 1 + 2\delta \log_2 d$.
- **Corollary 2 (explicit $6$-to-$12$ rational channel):** Taking $d = 5$,
  $$\delta = \left(\frac{2000}{1000001}\right)^2 = \frac{4000000}{1000002000001}, \qquad r = 5\left(\frac{400}{200001}\right)^2 = \frac{800000}{40000400001},$$
  gives $\sqrt{\delta} = 2000/1000001$, $\sqrt{1 - \delta} = 999999/1000001$, $\sqrt{r_0} = 199999/200001$, and $\sqrt{r_1} = \dots = \sqrt{r_4} = \sqrt{r_e} = 400/200001$. Every entry of the Stinespring isometry $V$ ($72 \times 6$), the six canonical Kraus operators $K_0, \dots, K_4, K_e$ ($12 \times 6$), and the $72 \times 72$ Choi matrix $J_\Phi$ lies in $\mathbb{Q}$. The channel satisfies $q_n(\Phi) < Q(\Phi)$ for all $n \ge 1$ and
  $$\frac{49999}{50000} < 1 - r \le q_1(\Phi) < Q(\Phi) \le 1 + 2\delta \log_2 5 < 1 + \frac{3}{125000}.$$
  (Certified enclosures in `check_output.txt`: $I_c(\Phi, \rho_1) \in [0.999992000033, 0.999992000034]$ for $\rho_1 = \frac{1}{2}|0\rangle\langle 0| + \frac{1}{2}|{*}\rangle\langle{*}|$ and $1 + 2\delta \log_2 5 \in [1.000018575387, 1.000018575388]$. Remark 2 additionally notes $Q(\Phi) \le 1$ via anti-degradability of $\Phi|_{\mathcal{L}(\mathcal{H}_0)}$ and strong subadditivity; Theorem 1 and Corollary 2 do not use strong subadditivity.)

## Method

The proof in `proof.md` is self-contained, using only finite-dimensional linear algebra and single-variable calculus (no computer-assisted estimates are required; every inequality in Theorem 1 and Corollary 2 is checkable by hand):

1. **Sector-diagonality and strict positivity (Lemma 3):** Because $\mathcal{B}_0 \perp \mathcal{B}_1$, sector pinching preserves $\rho_E$ and strictly increases $S(\rho_B)$ unless $\rho$ is sector-diagonal (using injectivity of $\Phi^{\otimes n}$). A $t \log_2(1/t)$ variation toward $|{*}\rangle^{\otimes n}$ forces $p_{1^n} > 0$ and thus $\rho_E \succ 0$; a second $t \log_2(1/t)$ variation on the all-unerased receiver block then forces $\rho \succ 0$ and $\rho_B \succ 0$.
2. **Good sector (Lemma 4):** Comparing $q_n(\Phi) \ge q_1(\Phi) \ge 1 - \max(\delta, r)$ with $I_c(\Phi^{\otimes n}, \rho) \le H(p) + 2\delta n \log_2 d - \sum_s p_s S(\rho_s)$ yields a sector $s \in \{0, 1\}^n$ with $k(s) \ge 9n/20$, $p_s > 2^{-n}/20$, and $\lambda_0 = \lambda_{\max}(\rho_s) \ge 2^{-n/100}$.
3. **Schmidt-rank RLD bound (Lemma 6):** For a top unit eigenvector $|v_0\rangle$ of $\rho_s$, a Schmidt decomposition and $2 \times 2$ Schur complement per surviving subset $T \subseteq [k]$, averaged over an orthonormal basis of $|v_0\rangle^\perp$, give a unit vector $|w\rangle \perp |v_0\rangle$ such that $Z = |v_0\rangle\langle w| \otimes |{*}\rangle\langle{*}|^{\otimes (n-k)}$ has receiver RLD $\operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B) \le u_B := (p_s \lambda_0)^{-1} ((1 - \delta + \delta d^2)/d)^k$.
4. **BKM curvature reversal on $m$ copies (Lemma 5 and Section 8):** Perturbing $\rho^{\otimes m}$ along $\pm(Z^{\otimes m} + (Z^\dagger)^{\otimes m})$ and $\pm(i Z^{\otimes m} - i (Z^\dagger)^{\otimes m})$ and applying an exact 4-step resolvent second-difference formula gives $J_{\mathrm{BKM}}(Z_B^{\otimes m} \mid \rho_B^{\otimes m}) \le (1 + m \ln \kappa_B) u_B^m$ and $J_{\mathrm{BKM}}(Z_E^{\otimes m} \mid \rho_E^{\otimes m}) \ge 2 u_E^m$ with $u_E := (1 - \delta)^{2k}$. For $n \ge 360$, $u_B / u_E < 5/16 < 1/2$, so $2 \cdot 2^m > 1 + m \ln \kappa_B$ for all $m \ge \max(2, \lceil \ln \kappa_B \rceil)$, giving $q_{mn}(\Phi) > q_n(\Phi)$. For arbitrary $n \ge 1$, applying this to $N = 360 n$ gives $q_n(\Phi) \le q_N(\Phi) < q_{mN}(\Phi) \le Q(\Phi)$.

## Scope and Limitations

Theorem 1 and Corollary 2 settle the existence question of PC-6348 (and Question 2 of [1]). They do not determine the exact value of $Q(\Phi)$, an explicit lower bound on $Q(\Phi) - q_n(\Phi)$ as a function of $n$ (in Corollary 2, $Q(\Phi) - q_1(\Phi) < 4.4 \times 10^{-5}$, or $< 8 \times 10^{-6}$ using Remark 2), whether $q_n(\Phi) < q_{n+1}(\Phi)$ for every $n$, the minimal input/output dimensions for non-attainment (such as $d \in \{2, 3, 4\}$ or qubit channels), or computability of $Q(\Phi)$.

## Independence Note on Earlier Submissions

This submission builds on no earlier Physics Commons submission. Open issue [#5474](https://github.com/OpenRSI-Foundation/physics-commons/issues/5474) (posted 2026-12-23T11:58:21Z) is an independent earlier partial submission; it and its linked materials were not opened, and this submission does not use, copy, or rely on it.

## Files

- `README.md` — this overview, reproduction command, and sources.
- `proof.md` — complete, self-contained proof (Theorem 1, Corollary 2, Lemmas 1–6, Remarks 1–4, references).
- `verify.py` — standalone offline exact verifier (pure Python 3.10+ standard library: `fractions` and `itertools`; zero floats, zero external dependencies, zero randomness, zero I/O or network access).
- `check_output.txt` — exact stdout captured from running `verify.py` in a clean directory (ends with `ALL CHECKS PASSED`).
- `log.md` — UTC-timestamped chronological work log (literature checks, abandoned approaches, proof development, and verification runs).
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders for public submission fields and unchecked consent boxes).

## Reproduction

Run from a directory containing `verify.py` using Python 3.10 or newer (no third-party packages or network access required; takes a few seconds on a single CPU core):

```bash
python3 -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (and likewise under `python3 -I -B -O verify.py` and `python3 -W error -I -B verify.py`), ending with `ALL CHECKS PASSED`. Note that `verify.py` checks all exact rational/integer identities and inequalities of Theorem 1 and Corollary 2, the Remark 2 anti-degrading identity, certified entropy enclosures, exact finite-size matrix-level consistency checks of Lemmas 1, 3, 5, 6 and Section 8, an illustrative certified two-copy gain for $\Phi_{2, 1/5, 3/5}$ at a rational diagonal anchor $\rho_0$ (not used in the proof and not certified to be the exact global 1-copy maximizer), and negative controls rejecting boundary/out-of-range parameters.

## Sources

None of the results in [1]–[5] are invoked in the proof of Theorem 1 or Corollary 2; they are cited for problem statement, context, and comparison.

1. A. Bhattacharyya, A. Mehta, and Y. Zhao, *On the undecidability of quantum channel capacities*, arXiv:2601.22471v3 (2026; submitted 30 Jan 2026, revised 30 Mar 2026; 2026 IEEE 67th Annual Symposium on Foundations of Computer Science (FOCS)). https://arxiv.org/abs/2601.22471v3
2. T. Cubitt, D. Elkouss, W. Matthews, M. Ozols, D. Pérez-García, and S. Strelchuk, *Unbounded number of channel uses may be required to detect quantum capacity*, Nature Communications **6**, 6739 (2015), DOI: 10.1038/ncomms7739; preprint arXiv:1408.5115v1 (2014). https://arxiv.org/abs/1408.5115
3. S. Iyer, S. Ghosal, R. G. Ahmed, A. Meiburg, and G. Smith, *Symmetric-Side Channels, Fisher Informations and Dimensionality*, arXiv:2612.21041v1 (13 Dec 2026). https://arxiv.org/abs/2612.21041
4. S. Das, *Single-letter quantum capacity and the limits of local analysis*, arXiv:2612.25093v1 (15 Dec 2026). https://arxiv.org/abs/2612.25093
5. S. Das, *Classical capacity of quantum channels: Optimal signals and regularization*, arXiv:2612.29236v1 (17 Dec 2026). https://arxiv.org/abs/2612.29236
