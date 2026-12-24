# PC-4733: Obstruction to Pure Local dlog Representations for All $L \ge 2$, $n \ge 8$

- **Problem:** PC-4733 (PC-004733) — *Range of the pure local dlog representation for full-color $\mathcal{N}=4$ super-Yang–Mills MHV amplitudes*
- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-4733
- **Claim:** `partial result`
- **Official checking program:** none (`verification: expert`)

## Summary of Results

In `proof.md`, we prove (Theorem 1) that for **every** $(L, n)$ with $L \ge 2$ and $n \ge 8$, the four-dimensional full-color $\mathcal{N}=4$ super-Yang–Mills MHV amplitude admits **no** local Feynman-propagator integrand representation whose loop factors are pure $\mathrm{d}\log$ $4L$-forms (with algebraic arguments) without termwise poles at infinite loop momentum. This settles the open quadrant $L \ge 3$, $n \ge 8$ in the negative and gives a rigorous proof for $L = 2$, $n \ge 8$ across the unrestricted local-diagram ansatz (all connected $L$-loop diagrams up to $3L - 3 + n$ propagators, including contact diagrams and tree subtrees, arbitrary polynomial numerators, arbitrary $\mathbb{Q}$-linear combinations of traces of $4L$-fold algebraic $\mathrm{d}\log$ wedges, and arbitrary complex color-and-Grassmann coefficients). It holds at every very general kinematic point in $\mathcal{M}_n(\mathbb{C})$ (including a full-measure subset of the real $(1, 3)$-signature $2 \to n - 2$ Lorentzian locus), in the formal $f^{abc}$ formulation (modulo Jacobi), for $\mathfrak{su}(N_c)$ with every $N_c \ge n$ when $L = 2$ and every $N_c \ge n$ except at most $\lfloor (L - 1)/2 \rfloor$ values when $L \ge 3$, and for $\mathfrak{su}(2)$ at $(L, n) = (2, 8)$.

Two sharpness results accompany Theorem 1:
- **Proposition 2 ($n = 8$):** On the compactified K3 tardigrade surface $\tilde S$ with the $11$-propagator $\Gamma[5,3,3]$ divisor $D_{00}$, the infinity-free single-wedge $2$-form $\mathrm{d}\log(u_{W,0}/w_{W,0}) \wedge \mathrm{d}\log g_{0W}$ has residues $(1, 0, 0, 0)$ at the four hexabox-B $8$-cut points $(P_1, P_2, P_3, P_4)$ and all node residues in $\{-1, 0, 1\}$, showing that the single-diagram hexabox-B $8$-cut alone does not obstruct an infinity-free $\mathrm{d}\log$ $2$-form on $\tilde S$. Conversely, allowing simple poles on the simultaneous-infinity curves $L_\pm$ breaks the certificate identities ($\mathrm{cert}_{00} = 1$, $\mathrm{cert}_{01} = 1$).
- **Proposition 3 ($n = 7$):** On the $9$-propagator $\Gamma[4,2,3]$ refinement of the $7$-point hexabox-B diagram, an explicit local $8$-form $dI_{423}$ factors into two one-loop embedding-space chiral pentagons, is a $\mathbb{Q}$-$\mathrm{d}\log$ $8$-form ($\frac{1}{4}$ times a signed sum of $36$ wedges), satisfies the three single-loop embedding-space box power-counting bounds, gives hexabox-B $8$-cut residues $(-1, 0, 0, 0)$, and has vanishing residue on the elliptic collinear $7$-cut $E_{\mathrm{coll}}$. (Absence of simultaneous-infinity poles and a full $(2, 7)$ amplitude are not claimed.)

**Remaining open cases:** $(2, 6)$ without termwise poles at infinity, $(2, 7)$ in the unrestricted local-diagram ansatz, and $L \ge 3$ with $4 \le n \le 7$ (except $(3, 4)$); $(1, n)$ is not treated here. Representations allowing termwise poles at infinity for $L \ge 2$, $n \ge 8$, and the finitely many excluded values of $N_c$ ($2 \le N_c < n$ except $(2, 8, 2)$, and at most $\lfloor (L - 1)/2 \rfloor$ values $N_c \ge n$ for $L \ge 3$), are also left open.

## Method

The proof is purely algebraic (no Hodge theory, no numerical/floating-point approximation):
1. **Spreading out and Galois trace** (Section 2) lift any $\mathbb{Q}$-$\mathrm{d}\log$ $2$-form on the compactified K3 tardigrade surface $\tilde S$ at a very general point to the generic kinematic field, preserving rational certificate residues and equalizing residues on Galois-conjugate nodes.
2. **Picard relations on $\tilde S$** (Section 3): a $12 \times 12$ intersection submatrix of determinant $-576$ and the classification of singular fibers ($12$ $I_1$ and $6$ $I_2$) determine all Picard relations on the six elliptic fibers $M_{iW}, M_{iB}$.
3. **Eight-term certificate identities at $n = 8$** (Section 4): $\mathrm{cert}_{01} = 0$ on $D_{0,Y}$ ($Y \in \{1, 2\}$) and $\mathrm{cert}_{10} = 0$ on $D_{X,0}$ ($X \in \{1, 2\}$) follow directly from skew-symmetry on $M_{0W} \cap M_{0B}$. On $D_{00}$, subtracting $13$ explicit infinity-free $\mathrm{d}\log$ $2$-forms reduces the $18$-dimensional Abel-compatible space to $6$ $M_0$-free directions with $\mathrm{cert}_{00} = -2(c_2 + c_3 + c_4 + c_5)$. Soft specializations $p_5 \to 0$ and $p_3 \to 0$ onto the $7$-point elliptic curve $E_0$, followed by an $s_B \to 0$ $I_2$ degeneration of $E_0$, force $c_3 + c_4 = 0$ and $c_2 + c_5 = 0$, hence $\mathrm{cert}_{00} = 0$.
4. **All $n \ge 8$ and all $L \ge 2$** (Section 5): a collinear specialization of the $C$-chain reduces each diagram at $n \ge 9$ to $n = 8$. Attaching $L - 2$ BCFW-bridge ladder rungs on $(p_2, p_3)$ lifts the obstruction to all $L \ge 3$. Summing over five non-composite cut graphs (eleven vanishing non-MHV branches and one MHV branch $P_1$) contradicts the nonvanishing of the color-dressed leading singularity $\mathrm{Cut}_{P_1}^{(L)}$, proved via a $\mathrm{U}(N_c)$ ribbon-graph double-trace expansion and matrix-unit separation.

## Files

- `proof.md` — complete self-contained proof and references.
- `verify.py` — standalone offline exact-rational verifier (Python standard library + `python-flint` exact integer/rational types only; no user-level floats, no randomness, no network access).
- `check_output.txt` — exact stdout of `verify.py` (our own standalone verifier, not an official checking program).
- `log.md` — UTC-timestamped work log, including prior-art and collision checks.
- `issue_draft.md` — draft submission issue matching the Physics Commons template.

## Reproduction

Requires Python 3.10+ (tested with Python 3.13.18) and `python-flint` (tested with `0.9.0`). Run offline from this directory:

```bash
python3 -W error -I -B verify.py
```

Compare stdout against `check_output.txt` (all 9 checks print `PASS` and end with `ALL 9 CHECKS PASSED`; runtime is about 5–15 seconds on a single CPU thread).

## Sources Used

- Bern, Herrmann, Litsey, Stankowicz, Trnka, *JHEP* **06** (2016) 098 — https://doi.org/10.1007/JHEP06(2016)098 — https://arxiv.org/abs/1512.08591
- Bourjaily, Herrmann, Langer, McLeod, Trnka, *JHEP* **12** (2019) 073 — https://doi.org/10.1007/JHEP12(2019)073 — https://arxiv.org/abs/1909.09131
- Bourjaily, Herrmann, Langer, McLeod, Trnka, *Phys. Rev. Lett.* **124**, 111603 (2020) — https://doi.org/10.1103/PhysRevLett.124.111603 — https://arxiv.org/abs/1911.09106
- Bern, Herrmann, Litsey, Stankowicz, Trnka, *JHEP* **06** (2015) 202 — https://doi.org/10.1007/JHEP06(2015)202 — https://arxiv.org/abs/1412.8584
- Bourjaily, McLeod, von Hippel, Wilhelm, *Phys. Rev. Lett.* **122**, 031601 (2019) — https://doi.org/10.1103/PhysRevLett.122.031601 — https://arxiv.org/abs/1810.07689
- Del Duca, Dixon, Maltoni, *Nucl. Phys. B* **571** (2000) 51–70 — https://doi.org/10.1016/S0550-3213(99)00809-3 — https://arxiv.org/abs/hep-ph/9910563
- Cao, Yang, Zhang, unrefereed preprint (2026) — https://arxiv.org/abs/2612.28027
