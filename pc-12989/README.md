# PC-12989: A Spin-2 Mass Gap in Asymptotically Minkowski String Vacua

- **Problem:** PC-12989 (`PC-012989`) -- https://openrsi.foundation/openrsi-physics/#commons/p/PC-12989
- **Milestone:** None (no milestones defined for this problem)
- **Claim:** `partial result`
- **Verification mode:** Expert review (`no checking program for this problem`); accompanied by the standalone offline symbolic and certified-ball verifier `verify.py`.

## Summary of Results

Complete, self-contained proofs are in `proof.md`. We prove four theorems (with sharp counterexamples separating every hypothesis) characterizing when warped Minkowski two-derivative supergravity backgrounds and factorized perturbative Type II worldsheet CFTs can support a positive four-dimensional spin-2 mass gap $m_g > 0$ or an isolated massive graviton $0 < m_0 \ll m_1$:

1. **Theorem 1 (Exterior-REC essential-spectrum no-go and linear-warp threshold, $d \ge 3$, $n \ge 1$).** On $\mathbb{R}^{1,d-1} \times_w X_n$ with infinite warped volume obeying the Reduced Energy Condition (shown in Lemma 1 to coincide at $\Lambda_d = 0$ with the transverse-null Null Energy Condition) outside an arbitrary compact core $K \subset X_n$ (which may contain orientifold planes, singularities, localized quantum corrections, and nonnegative compactly supported induced Einstein--Hilbert terms), if the exterior is complete in the Einstein-frame metric $\hat g$ and $\lambda_* := \max\{0, \limsup_{\hat r(y) \to \infty} e^{A(y)}/\hat r(y)\} < \infty$, then the exterior is automatically optically complete and every self-adjoint extension $T$ of the Bachas--Estes operator (not necessarily bounded below) satisfies $\sigma_{\mathrm{ess}}(T) \cap [0, C_{d,n}^2 \lambda_*^2] \neq \emptyset$ with $C_{d,n} = d + n - 2$ ($n \ge 2$) and $C_{d,1} = (d-1)/2$. In particular, $e^A = o(\hat r)$ forces $0 \in \sigma_{\mathrm{ess}}(T)$ (and $m_g = 0$ for every nonnegative extension), with no bound on $\lvert \nabla A \rvert$, no lower bound on $A$, and no global exclusion of O-planes. In 10D string frame with $A_s \le A_{s,\max}$ on a $\hat g_s$-complete exterior, $m_g > 0$ requires exponentially decaying string coupling $g_s$ in optical distance ($\sigma_{\mathrm{ess}}(T) \cap [0, 4 q_*^2] \neq \emptyset$). Lemma 2 also proves the companion finite-measure tail bound, rigorously confirming the IR continuum edges of near-horizon $\mathrm{D}p$-branes ($p \le 5$).
2. **Theorem 2 (No isolated massive graviton in cohomogeneity-1 / factorized-density warped Minkowski vacua, $d \ge 3$, $n \ge 1$).** Even when $m_g > 0$ (e.g. linear-dilaton or optically incomplete AdS-UV ends), for optical metric $g = \mathrm{d}t^2 + g_{ij}(t,\theta)\,\mathrm{d}\theta^i\mathrm{d}\theta^j$ on $(a, b) \times Y_{n-1}$ (or $(a, b)$ for $n=1$) with $A = A(t)$, factorized fiber density $\sqrt{\det g_{ij}} = v(t)\rho(\theta)$, directional REC $\tilde T_{tt} \ge 0$, and arbitrary locally finite interior smeared positive-tension $p$-branes ($p \ge d-1$), allowing arbitrary tension (even negative) or smooth shrinking-sphere caps at finite endpoints, the function $U = \mu^{-1/(d-1)}$ ($\mu = e^{(D-2)A} v$) is globally convex on $(a, b)$ and $m_k(\Delta_f) \le (k+1) m_0(\Delta_f)$ for all $k \ge 1$ whenever $m(X_n) = \infty$ (in particular $m_1 \le 2 m_0$). When $m(X_n) < \infty$, $m_0 = 0$ and the radial sector satisfies $m_k(L_0) \le k m_1(L_0)$ for all $k \ge 2$. Six analytic examples verify sharpness of every assumption, including exact equality for the $d=3$ $\mathrm{AdS}_4$ hard wall, an asymmetric two-brane $\mathrm{AdS}_5$ slice violating $m_1 \le 2 m_0$ via a single interior negative-tension brane, an artificial Dirichlet wall, a linear-dilaton + DGP bound state, $\mathrm{AdS}_4$ Karch--Randall slicing, and Witten's 11D $\mathrm{AdS}_7$ soliton $\times S^4$ with certified enclosure $4.2291 < m_0 < 4.7648$ and $m_1 < 9.5295$.
3. **Theorem 3 (Sharp non-symmetric Hersch--Yamabe bound on $\mathbb{R}^k$, $k \ge 3$).** For any nonempty open $D \subseteq \mathbb{R}^k$ ($k \ge 3$) and any nonzero nonnegative Radon measure $\nu$ on $D$ (covering Type II $\mathrm{D}3$--$\mathrm{D}6$, $\mathrm{NS}5$, 11D $\mathrm{M}5$, intersecting $1/4$-BPS $\mathrm{D}4$--$\mathrm{NS}5$, and localized DGP-type measures, with no symmetry, REC, or superharmonicity), if $m_0 > 0$ on $\dot H_0^1(D)$ (which automatically equals the maximal/Cheeger domain when $D = \mathbb{R}^k$ and $\nu(\mathbb{R}^k) = \infty$), then $m_1/m_0 \le \sqrt{(k+2)/(k-2)}$ ($\sqrt{2}$ at $k=6$), attained by $W_*(x) = 4(1 + \lvert x \rvert^2)^{-2}$ (globally superharmonic at $k=6$).
4. **Theorem 4 (Factorized perturbative Type II worldsheet CFT dichotomy and DS-LST cigar spectrum).** On $\mathbb{R}^{1,3} \times \mathcal{C}_{\mathrm{int}}$ ($c_{\mathrm{int}} = \bar c_{\mathrm{int}} = 9$), a normalizable GSO-even vacuum forces $m_g = 0$, while an NS gap $h_0, \bar h_0 > 0$ forces $M^2 \ge (4/\alpha') \min\{\max(h_0, \bar h_0), 1\}$ across all four sectors. On $\mathbb{R}^{1,3} \times T^2 \times (\mathrm{SL}(2,\mathbb{R})_k/\mathrm{U}(1) \times \mathrm{SU}(2)_k/\mathrm{U}(1))/\mathbb{Z}_k$ ($k \ge 2$), the exact spin-2 continuum starts at $m_g^2 = 1/(k\alpha') > 0$ with all discrete NS states obeying $h_{\mathrm{cigar}} \ge 1/(2k) > 1/(4k)$ (no isolated massive spin-2 mode below the continuum), matching the cigar supergravity operator, while $M_{\mathrm{Pl},4} = \infty$ and the bulk is asymptotically linear dilaton rather than asymptotically 10D Minkowski.

**Open scope.** Nonperturbative/strongly coupled vacua, non-compactly supported higher-derivative/$\alpha'$ corrections, generic non-symmetric non-conformally-flat optically incomplete $\mathbb{R}^{1,3} \times_w X_6$ backgrounds or non-compact O-planes, and non-factorized worldsheet CFTs remain open.

## Files

- `proof.md` -- Complete, self-contained mathematical proofs, counterexamples, comparison table, and verified references.
- `verify.py` -- Standalone offline verification script (Python stdlib, `sympy`, `python-flint`; 247 checks, 0 failures) with zero `assert` statements (uses `require()` checking `type(cond) is bool`), zero user-level float literals, and certified real-ball (`arb`) enclosures.
- `check_output.txt` -- Exact captured stdout of `verify.py` (byte-identical across strict isolated replays).
- `log.md` -- Sanitized UTC-timestamped work log recording searches, dead ends, exploratory tools, and verification steps.
- `issue_draft.md` -- Draft Physics Commons solution issue with explicit placeholders and unchecked consent boxes.
- `README.md` -- This overview.

## Offline Reproduction

Requires Python 3.10+ with `sympy` and `python-flint` installed (no network access; tested offline in a clean directory containing only `verify.py`). Note: while `verify.py` contains no user-level floating-point arithmetic and evaluates every proof-critical inequality in exact `fractions.Fraction` or certified `python-flint` `arb` arithmetic, SymPy may invoke internal floating-point heuristics inside symbolic simplification routines.

```sh
env -i PATH=/usr/bin:/bin \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONHASHSEED=11 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (also verified with `-W error -I -B -O` and `-W error -B -s -P -O` and `PYTHONHASHSEED=22`).

## Primary Sources Used

- Antoniadis, Minasian, Vanhove (2003): https://arxiv.org/abs/hep-th/0209030
- Bachas, Estes (2011): https://arxiv.org/abs/1103.2800
- Bachas, Lavdas (2018): https://arxiv.org/abs/1807.00591
- De Luca, De Ponti, Mondino, Tomasiello (2021): https://arxiv.org/abs/2109.11560
- De Luca, De Ponti, Mondino, Tomasiello (2023): https://arxiv.org/abs/2306.05456
- De Luca, De Ponti, Mondino, Tomasiello (2025): https://arxiv.org/abs/2507.23671
- De Luca, Tomasiello (2021): https://arxiv.org/abs/2104.12773
- Dvali, Gabadadze, Porrati (2000): https://arxiv.org/abs/hep-th/0005016
- Engelbrecht, Jones, Paranjape (2022): https://arxiv.org/abs/2205.12982 and https://scoap3-prod-backend.s3.cern.ch/media/files/73408/10.1007/JHEP10%282022%29130_a.pdf
- Giveon, Kutasov (1999): https://arxiv.org/abs/hep-th/9909110
- Gregory, Rubakov, Sibiryakov (2000): https://arxiv.org/abs/hep-th/0002072
- Israel, Kounnas, Pakman, Troost (2004): https://arxiv.org/abs/hep-th/0403237
- Klaewer, Lust, Palti (2019): https://arxiv.org/abs/1811.07908
- Maldacena, Nunez (2001): https://arxiv.org/abs/hep-th/0007018
- Witten (1998): https://arxiv.org/abs/hep-th/9803131
- Wylie, Yeroshkin (2016): https://arxiv.org/abs/1602.08000
