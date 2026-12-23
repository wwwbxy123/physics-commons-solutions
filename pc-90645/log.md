# Work Log — PC-90645: Threshold of the Sweep Decoder for the 3D toric code

All timestamps in UTC.

## 2026-12-23 06:47 UTC — Setup and literature check
- Read `problem.md` (PC-90645, proposal #5041). Target: prove $p_{\mathrm{th}} \ge 10^{-4}$ (milestones: $10^{-4}$, $10^{-3}$, $10^{-2}$, $5 \times 10^{-2}$) for the Sweep Decoder on the 3D toric code on the BCC lattice triangulation of the 3-torus of linear size $L$, vertex set $(2\mathbb{Z})^3 \cup (2\mathbb{Z}+1)^3$, sweep direction $(1,1,1)$, qubits on triangular faces, i.i.d. $Z$ errors with probability $p$, perfect syndrome $\sigma = \partial_2 \varepsilon$, using any member of the Sweep Rule family in Kubica & Preskill (arXiv:1809.10145, Appendix B) and any $T_{\max} = O(L)$.
- Downloaded and read the full LaTeX source of arXiv:1809.10145v1 (`Toom_prl6.tex`, 933 lines) and inspected `fig_Toom.pdf`. Verified metadata (Phys. Rev. Lett. 123, 020501 (2019), doi:10.1103/PhysRevLett.123.020501), Definition 1, Lemma 2, Theorem 3, Sweep Decoder Algorithm (including the `T <= T_max` termination condition), Appendices A, B, C, D, and Eq. (D13): $p^*_{\mathrm{th}} = (((2Q)^d c_B)^2 \max_v |\mathrm{St}_2(v)|)^{-1}$ with $Q = 6 c_D c_P = 36$, $d=3$, $c_B=24$, $c_D=2$, $c_P=3$, $|\mathrm{St}_2(v)|=36$, giving $1/2{,}888{,}816{,}545{,}234{,}944 \approx 3.461625 \times 10^{-16}$.
- Searched web for prior art on rigorous lower bounds for the Sweep Decoder threshold (including `lefttosolve.com`, `hexagonmath.org`, `aixiv.online`, `airr.science`, `zenodo.org`, and 2024–2026 arXiv). No superseding rigorous bound found for the 3D BCC Sweep Decoder. Found and read the abstract and "Outline of the Proof" section of arXiv:2610.38847v3 (D. Ponarovsky, "Local Quantum Fault Tolerance Without Expansion", 2026), which studies cubical $(d,d')$-toric codes ($d', d - d' \ge 2$) with $n^{d+1}$ noiseless sweep cycles and no explicit threshold constant; it does not treat the 3D BCC lattice, and uses an analogous simplex-size functional $\sum_{i=1}^d \max v_i + \max(-\sum v_i)$.

## 2026-12-23 06:48 UTC — BCC lattice isomorphism
- Identified the primitive-basis isomorphism $\Phi(a,b,c) = (-a+b+c, a-b+c, a+b-c)$ mapping $\mathbb{Z}^3 \xrightarrow{\sim} (2\mathbb{Z})^3 \cup (2\mathbb{Z}+1)^3$ ($\det \Phi = 4$), inverse $\Phi^{-1}(x,y,z) = ((y+z)/2, (x+z)/2, (x+y)/2)$.
- Verified that $\vec{t} \cdot \Phi(a,b,c) = a+b+c$, the 7 future-directed BCC edges map to $P = \{0,1\}^3 \setminus \{0\}$, the 6 Freudenthal–Kuhn tetrahedra per vertex map to tetragonal disphenoids (squared edge lengths $[3,3,3,3,4,4]$, strictly empty circumspheres of squared radius $5/4$), $|\mathrm{St}_1(v)| = 14$, $|\mathrm{St}_2(v)| = 36$ (12 face types: 6 with $r_0 = 2$, 6 with $r_0 = 3$, hence 18 each in $\mathrm{St}_2(v)$), $|\mathrm{St}_3(v)| = 24$, and $\preceq$ is the coordinatewise order on $\mathbb{Z}^3$.

## 2026-12-23 06:51 UTC — Attempt 1: Merge-tree with $\ell_\infty$ light-cone volume $V_t$
- Considered tracking evolving syndrome clusters via a merge-forest and the subadditive simplex size $r(W) = \sum_{i=1}^3 \max_W x_i - \min_W (x_1+x_2+x_3)$, which drops by at least $1$ per sweep step and obeys $r(W_1 \cup W_2) \le r(W_1) + r(W_2)$ when $W_1 \cap W_2 \neq \emptyset$.
- First counted collisions using the worst-case $\ell_\infty$ propagation neighborhood $V_t$ (exact max counts: $V_0 = 92$, $V_1 = 976$, $V_2 = 3252$, $V_3 = 7496$, $V_4 = 14284$; bounded by $12(2t+3)^3$ for $t \ge 5$).
- A single-$y$ fixed-point bound (dropping singletons at $t=1$) reached $p = 8 \times 10^{-5}$ (at $y = 1.7$) and failed at $p = 10^{-4}$. A truncated $(k, r)$ series check ($K = 20, R = 60, t = 9$) suggested $w[20]/w[19] \approx 0.363$ at $p = 10^{-4}$ and $0.726$ at $p = 2 \times 10^{-4}$.

## 2026-12-23 06:55 UTC — Attempt 2: Supremum-cone rule and vertex-count monotonicity
- Observed that for the strictly trailing-vertex supremum-cone rule $\varphi(v) = \{\{v, v+a, v+c_v\} : a \in A_v \setminus \{c_v\}\}$ with $c_v = \sup A_v$, every trailing vertex $v$ is removed from $V(\sigma)$ (and its future neighbors $v+a$ are not trailing) while at most one new vertex $v+c_v$ is added, so $V(S(\sigma)) \subseteq (V(\sigma) \setminus T) \cup \{c(v) : v \in T\}$ and hence $|V(S(\sigma))| \le |V(\sigma)|$ (as well as $|S(\sigma)| \le |\sigma|$).
- Because a fixed cluster's syndrome $S^t(\partial_2 M)$ is deterministic, counting collisions directly at shared vertices via translation invariance (orbit counting) and a bipartite spanning-tree encoding eliminates the $O(t^3)$ light-cone factor $V_t$ entirely.
- Exploratory floating-point optimization of the resulting fixed-point recursion:
  - Without dropping singletons at $t=1$: $\max p \approx 0.000562$ ($y = 1.40$, $h_0 = 0.118$).
  - Dropping singletons at $t=1$ (exact iterated tail): $\max p \approx 0.001177$ ($y = 1.185$, $h_0 = 0.121$).
  - Dropping singletons at $t=1$ (single geometric tail $h_t = h_1 \eta^{t-1}$): $\max p \approx 0.001161$ ($y = 1.19$, $h_0 = 0.119$).
  - With exact enumeration of all 552 $k=2$ pair orbits (strict rule: 216 have $\tau = 1$, 336 have $\tau = 2$, 0 survive to $t = 2$): $\max p \approx 0.001642$ ($y = 1.12$, $h_0 = 0.134$).
- Also ran 500 random-configuration checks (3,715 sweep steps, $p \in \{0.01, 0.03, 0.08, 0.15, 0.3, 0.5\}$) and 200 merge-forest equivalence checks (all passed), plus exploratory $L=5$ torus runs (100 trials each, $T_{\max}=15$: 0/100 failures at $p=0.005$ and $0.01$, 2/100 at $0.02$, 37/100 at $0.04$, 96/100 at $0.06$, 100/100 at $0.08$).

## 2026-12-23 07:03 UTC — Self-contained proof and exact rational verification
- Selected the simplest, purely analytical geometric-tail version for the first submission package, proving $p_{\mathrm{th}} \ge q = 29/25000 = 0.00116$ (clearing Milestones 1 and 2) with $T_{\max} = L$ and rational parameters $y = 119/100$, $h_0 = 119/1000$, $h_1 = 137/5000$, $\eta = 213/250$, $S_1 = 137/740$.
- Added a self-contained proof of $H_2(\tilde{\mathcal{L}}; \mathbb{F}_2) = 0$ via the $k = 3$ supremum-cone rule, and proved the universal-cover reduction for any full-rank 3-torus quotient $\Lambda_L$ with $\ell_L \ge c_0 L$ and $|\Delta_0(\mathcal{L}_L)| = \mathrm{poly}(L)$ using $K_L = \lfloor \min(\ell_L, L)/16 \rfloor$ and $K = 2 K_L - 2$.
- Wrote `proof.md`, `verify.py` (pure Python 3 stdlib, exact `int` and `fractions.Fraction`, zero floats, degree-10 Taylor bounds for $\exp$), `README.md`, and `issue_draft.md`.

## 2026-12-23 07:10 UTC — Clean-directory verification
- Ran `python3 -I verify.py` in a clean temporary directory under `PYTHONHASHSEED=1` and `PYTHONHASHSEED=2` (identical output, saved to `check_output.txt`).
- Exact rational results (Taylor order $N = 10$):
  - $e^{2 S_1} \in [1.448125947, 1.448125948]$, $e^{2(h_0 + S_1)} \in [1.837250701, 1.837250702]$, $e^{h_0} - 1 \in [0.126369918, 0.126369919]$, $e^{h_1} - 1 \in [0.027778832, 0.027778833]$.
  - (I1) LHS $\le 0.118969861 < 0.119$ (margin $\ge 0.000030139$).
  - (I2) LHS $\le 0.027392903 < 0.0274$ (margin $\ge 0.000007097$).
  - (I3) LHS $\le 0.027778833 < 0.027780312$ (margin $\ge 0.000001479$).
  - Prefactor $C \le 0.314074730 < 1/3$; ratio $q / p^*_{\mathrm{th}} = 10471959976476672/3125 \in (3.35 \times 10^{12}, 3.36 \times 10^{12})$.
- Replaced `random` with a deterministic 64-bit integer LCG in the supplementary sanity-check section of `verify.py`, re-ran in a clean directory, and confirmed all checks pass.
