# Work Log -- PC-90610 (UTC)

All work below was carried out by an AI agent on 2026-12-23. Timestamps are
approximate UTC.

## 2026-12-23

- **11:00--11:30 UTC -- Problem scoping and prior-art check.**
  Read the PC-90610 problem statement (proposal issue #4683), downloaded and
  read the TeX source of Huang and Stubbs (arXiv:2608.31147v1, [1]), and
  checked the Physics Commons issue tracker. Found one prior submission:
  issue #5245 by DTitovAI (Denis Titov, 2026-12-22, accepted 2026-12-23,
  commit `0abf911ff8dd5b3d150b431ea80c94749195635f`, [2]), proving
  $\mathcal{F}(\alpha_\star) = \{0\}$ for $0.583 \le |\alpha_\star| \le 0.589$
  via complexification and a fourth-order two-center Schur expansion at $k = K$.
  Web searches found no paper resolving the full conjecture for all simple real
  magic parameters.

- **11:30--12:30 UTC -- Initial (abandoned) approaches.**
  - *Finite-order moment sign check:* Tested extending the fourth-order Schur
    obstruction of [2] to higher magic angles. The lower moments $a_2, a_3$
    vanish identically, and at the second magic angle
    $\alpha_2 \approx 2.221182173820$ (at $k = K$) the fourth-order coefficient
    (affine in $\lambda^2/K^2$ after factoring out $\lambda^2$) acquires a
    positive root $\lambda^2/K^2 \approx 5.415993$. Thus a fourth-order sign
    check alone cannot rule out all $\lambda \neq 0$ at every magic angle.
  - *Reflection-positive Hermitian form for $S_{12}$:* Attempted to use $D_6$
    symmetries to express the off-diagonal Schur entry $S_{12}(G)$ as a
    sign-definite Hermitian quadratic form. Abandoned because an anti-linear
    map intertwining $A_0$ and $B_0$ acts as a $\mathbb{C}$-linear rotation
    (point inversion $-r - G$), which flips the transverse coordinate $q$ as
    well as $s$ and does not yield positivity.
  - *Purely longitudinal shift $q_0 = 0$ at $k = 0$:* At $k_1 = 0$,
    $k_2 = \overline{G}$ with $q_0 = 0$, we have $G' = -\omega \overline{G} = G$,
    so the reflection symmetry $S_{12}(G) = -S_{21}(G') = -S_{12}(G')$ forces
    $S_{12}(G) = 0$ identically. Resolved by allowing a fixed nonzero
    transverse shift $q_0 \in \mathbb{Z}$ with $M + q_0$ even.

- **12:30--13:30 UTC -- Upper bound, zigzag slicing, and 2D exploration.**
  - Formulated the two-center Grushin reduction at $(0, \overline{G})$ using
    the Moore--Penrose pseudoinverse $R_0$ and proved the symmetric $J$-step
    factorial-weight bound (Proposition 3.4): if all formal moments $a_m$
    vanish, then $|S_{11}(G)|, |S_{22}(G)|, |S_{12}(G)| \le \exp(-\frac{4}{\sqrt{3}}(1 - \varepsilon)|G|\ln|G|)$,
    giving $|\mathcal{W}_{s_\ast}(M, q_0)| \le \exp(-1.9 M \ln M)$ along
    $G(M, q_0)$.
  - Built an exploratory 300-bit `python-flint` block-tridiagonal 2D solver in
    zigzag coordinates $(s, q)$ and confirmed that $|S_{12}(G)|$ decays at the
    slower single-factorial rate $\exp(-M \ln M - O(M))$ across all three
    regimes of $\mu / \kappa$ (at both $\alpha_1 \approx 0.5856635584$ and
    $\alpha_2 \approx 2.2211821738$), and that dropping the backward coupling
    $M_-$ preserves the leading rate.
  - Derived the gauged three-term recurrence in $(s, \eta)$, reflection-duality
    for $F^{(2)}(G)$, the midpoint Wronskian, and the backward Riccati
    reduction.

- **13:30--14:05 UTC -- Asymptotics in all three regimes and tail nonvanishing.**
  - Proved existence, entireness, and nonvanishing of the chiral-mode tail
    $\Phi_0$ (Proposition 5.1) using a two-step recurrence and the
    exact-isometry weight $w_s(\xi) = \prod_{j=S_3}^s (1 + 3\xi^2/j^2)^{1/2}$.
  - Found the rational parametrization $z(t) = 2\mu t / (\kappa + R)$ and
    transport function $g_1(z, \eta)$ unifying the initial-zone WKB across all
    three regimes.
  - Observed numerically that for $\mu > \kappa$ the transverse-mode
    transfer-matrix spectral radius can exceed $1$ (with integrated log-ratio
    per $|\xi|$ bounded by $\arccos(\kappa/\mu)$), motivating the
    decreasing-weight scale $A(s)$ in Lemmas 6.3 and 9.3.
  - *Abandoned attempt in the Airy window:* Tried eliminating the transverse
    Fourier truncation $\Pi_{Q_M}$ inside the Airy window for $\mu > \kappa$
    using a decreasing weight $A(s)$ alone. Because the Airy propagator bound
    carries a prefactor $C_{\mathrm{Ai}} > 1$ rather than $1$, single-step
    multiplication cannot absorb $|\xi|$ directly inside Duhamel; retained
    truncation to $|\xi| \le Q_M = O(\ln M)$ backed by the a priori
    $\mathcal{Y}_{A_1}$ bound (Lemma 9.3).
  - Derived and checked the three-regime lower bounds: resonant $\tau$-flip for
    $0 < \mu < \kappa$; rank-one collapse, bilateral Gamma identity (keyhole
    contour and Fourier inversion), and Laplace evaluation at $\eta = \pi$ with
    $q_0 = 2$ for $\mu = \kappa$; and null-vector basis $J_0$, self-contained
    Airy connection, Mellin gluing of $g_1$, and $\partial_x \partial_y \ln |\cdot|$
    nonvanishing argument for $\mu > \kappa$. (Fixed an exploratory
    double-precision underflow at $\mu = \kappa$, $M = 1600$ by rescaling each
    step by $\Lambda_s / \Lambda_{s-1}$ instead of $\kappa / s$.)

- **14:05--15:10 UTC -- Drafting, audit, and verification.**
  - Wrote the full proof in `PROOF.md` (Sections 1--11 and References) and
    performed a line-by-line audit, fixing minor typos, notation clashes, and
    missing side-conditions (renaming the shearing matrix to $S_{\mathrm{sh}}$,
    correcting the Section 8 heading to Regime 2, adding the explicit
    $\lambda \neq 0$ hypothesis in Lemma 6.1(1), tightening the
    $\mathcal{Y}_{A_1 - 6, 3}$ embedding index and the six-case transition
    bound in Section 9, replacing the `|r' - G|` typo in Lemma 3.1(1),
    justifying $R_0^\ast f = \overline{R_0 \overline{f}}$ directly, and
    aligning Section 11 notation $\Sigma_V$ and the $V[f]$ remark with [1]).
  - Ran an independent exploratory numerical crosscheck at $k = 0$ (300-bit
    `python-flint` full 2D Grushin solver verifying Lemmas 3.1(3), 4.1, 4.2,
    and 4.3, plus rescaled forward recurrences checking the exact signs,
    phases, and prefactors of Propositions 6.5, 7.1, 8.3, and 9.4, including
    $M = 12800$ at $c = 0.8, q_0 = 2$ where the $O(1/s_1)$ alternating
    initial-corrector effect shrinks and $|W - \text{pred}| / (\|y\| \|y'\|)$
    drops from $2.55 \times 10^{-2}$ at $M = 800$ to $3.90 \times 10^{-4}$ at
    $M = 12800$, and 80-digit `mpmath` checks of Lemmas 8.1, 8.2, and 9.1).
  - Wrote and ran the standalone exact/interval script `verify.py` (305 checks
    passed, 0 failed, `VERIFIED` in 49.026 s at `--prec 200`; output saved in
    `check_output.txt`). Re-checked the issue tracker: only #5245 is listed.
