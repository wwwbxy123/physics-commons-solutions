# Certified bounds for the doped 6-by-6 Hubbard torus

For PC-90800, take $N=32$, $t=1$, $U=8$ with periodic boundary conditions and no total-spin restriction. All entries are per site. Decimal endpoints in this proof are exact rationals rounded outward.

| $t'$ | A: PQGT $[a,u]$ | $u-a$ | B: $E_0/36$ in $[a,b]$ | $b-a$ | C: $G$ |
|---|---|---|---|---|---|
| $0$ | [-0.790309637, -0.790303728] | 0.000005909 | [-0.790309637, -0.634938845] | 0.155370792 | [0.184638845, 0.184646929] |
| $-1/5$ | [-0.790897580, -0.790891789] | 0.000005791 | [-0.790897580, -0.624374183] | 0.166523397 | [0.168901921, 0.168909364] |

**A is solved for both hoppings.** Both widths are below $10^{-4}$. Each displayed interval contains both the result of the independent verifier and the outward-rounded result of the original checker.

**B remains undecided for both hoppings.** The stated physical intervals are narrower than those given in the question. The new upper ends are variational bounds on the actual ground energy, unlike $u$. Neither physical interval proves the requested $0.10$ upper bound on the relaxation error, and a larger interval does not prove that error exceeds $0.10$.

**C: $G(-1/5)<G(0)$.** Subtract the supplied PQG intervals [−0.974950657, −0.974948482] and [−0.959801153, −0.959799501], respectively, from the two PQGT intervals by taking opposite endpoints. The lower end of $G(0)$ exceeds the upper end of $G(-1/5)$ by 0.015729481.

## Independent checks of A

Work in the momentum basis, with $N=32$, $M=36$, $T=N(N-1)=992$. All energies in the results table are divided by $M$. Average over translations, square symmetries, spin rotations and conjugation in this basis. These operations preserve feasibility and energy. The spin-invariant functional is specified by

$$
 F(p,q;r,s)=\omega(a^\dagger_{p\uparrow}a^\dagger_{q\downarrow}a_{s\downarrow}a_{r\uparrow}),\qquad p+q=r+s.
$$

Other momentum totals vanish. Identify entries under bra-ket exchange, simultaneous swaps of both pairs, and square symmetries. There are 1840 orbits. In the order of creation spins $i,j$ and annihilation spins $l,k$ the general value is

$$
 \delta_{ik}\delta_{jl} F(p,q;r,s)-\delta_{il}\delta_{jk} F(p,q;s,r).
$$

Indeed, the two-spin commutant is spanned by the identity and swap (the singlet and triplet occur once), and antisymmetry fixes the second coefficient. Conversely these formulas define a Hermitian invariant functional on normally ordered monomials. Put

$$
 R_p F=\sum_q [2F(p,q;p,q)-F(p,q;q,p)],\qquad
 t=2\sum_p R_p,\qquad \rho_p=R_p F/(N-1).
$$

Thus $tF=T$ enforces the trace and the displayed contraction enforces the number equations. One-body values are diagonal with density $\rho_p$ for either spin. For integer coordinates $f$ in a certificate, set $D=tf>0$, $F=Tf/D$. The coordinates for all the Gram matrices, with denominator $D$, are $Tf$, $NR_p f$ for the ten momentum stars, and $D$ for the constant. The objective $cF$ comes from $2\sum_p\varepsilon_p\rho_p+(8/M)\sum_{pqr}F(p,q;r,p+q-r)$.

### Block coverage

The checker `model.py` constructs the blocks of the question using explicit contractions. Its row operators are adjoints of the annihilating combinations in the positivity conditions. Translations separate momentum, and a square symmetry transports each total to one of ten representatives. For a spin-invariant form it suffices to test one magnetic component in each irreducible spin sector, retaining the whole multiplicity space. More explicitly:

* P and Q use the symmetric spatial pair with antisymmetric spin and the antisymmetric spatial pair with two up spins. G uses the spin trace and the spin-raising component of the particle-hole operator.
* T1 uses the whole component with two up spins and one down spin, which meets every copy of spin $1/2$ and $3/2$.
* For T2′ the two up creations and a down annihilation span the highest components of spin $3/2$. For spin $1/2$ take $\sum_s a^\dagger_{p\uparrow}a^\dagger_{qs}a_{rs}$, together with the single up creation. The contracted pair is a spin scalar, and each triple has a distinct up-down-down term, proving independence. At fixed total momentum the magnetic $1/2$ triple dimension is $M^2+\binom M2$ and the magnetic $3/2$ dimension is $\binom M2$. Thus all $M^2$ spin-$1/2$ copies are covered. Only the forward product includes the single creation.

For example, write $\Gamma(ab;de)=\omega(a_a^\dagger a_b^\dagger a_e a_d)$, and $r_{fc}=\omega(a_f^\dagger a_c)$, using spin-orbital labels. For T2′ triples $(ab;c),(de;f)$ the entry is

$$
 \delta_{cf}\Gamma(ab;de)
 +(\delta_{ad}\delta_{be}-\delta_{ae}\delta_{bd})r_{fc}
 -\delta_{ad}\Gamma(fb;ce)+\delta_{bd}\Gamma(fa;ce)
 +\delta_{ae}\Gamma(fb;cd)-\delta_{be}\Gamma(fa;cd).
$$

This follows by moving annihilators through creators using the CAR. For T1 the same expansion yields the determinant of the $3\times3$ matrix of pairwise deltas, minus the sum of signed $2\times2$ minors times the remaining one-body entries, plus the signed single contractions times the remaining two-body entries. The three-body terms cancel. No subspace approximations used in searching are used to check feasibility.

### Primal arithmetic

Write a block as $X/D$ with $X$ integral. For $h=\lfloor D/2^{26}\rfloor$ propose an integer matrix $L$ from a rounded Cholesky factor of $X-hI$. Regardless of the proposal, compute in integers

$$
 R=2^{30}(X-hI)-LL^T,\qquad
 \lambda_{\min}(X/D)\ge \frac{2^{30}h-\max_i\sum_j|R_{ij}|}{2^{30}D}.
$$

This is the symmetric row-sum bound after discarding a positive semidefinite Gram matrix. `exact.py` verifies symmetry and strict positivity for every block. It uses two base-$2^{20}$ limbs for $L$, tests size bounds before fixed-width arithmetic, and checks triangularity before skipping zero products. The normalised value $cTf/D$ therefore upper-bounds the SDP optimum, not necessarily the physical energy.

### Dual arithmetic and compatibility

Let $A_jF$ denote block $j$ after substituting the number equations, including $tF/T$ for the constant. The compact certificate stores integer $y$ and rectangular integer factors $U_j$. Put $Y=2^{-40}y$ and $Z_j=2^{-64}U_jU_j^T\succeq0$. Form the exact residual

$$
 e=c-Yt-\sum_j A_j^*Z_j.
$$

P implies $|F_{pq;rs}|^2\le F_{pq;pq}F_{rs;rs}$ and $F_{pq;pq}\ge0$. For distinct spin orbitals $a,b$, G gives $\omega(n_a)-\omega(n_an_b)\ge0$ and Q gives $1-\omega(n_a)-\omega(n_b)+\omega(n_an_b)\ge0$. Hence $\omega(n_b)\le1$ and each $|F|\le1$. For all feasible $F$,

$$
 cF=YT+\sum_j\langle Z_j,A_jF\rangle+eF\ge YT-\|e\|_1.
$$

This proof uses no convergence or floating-point accuracy assumption. The adjoint is computed in integer limbs before normalising. The separate `materialize.py` rounds $2^{40} Z_j$ entrywise to integers, with ties toward positive infinity. This gives the format of the original checker. Its proof is separate: it explicitly repairs any negative eigenvalue bounds and transfers its own residual to the pair slacks. The table covers both checks.

## Physical trial states for B

Each JSON file stores two terms with integer weights $w_j$ and 36-by-16 integer orbital arrays for each spin. Their block diagonal concatenation $C_j$ defines a 32-particle determinant $|C_j\rangle$ (all up orbitals, then all down; no determinant normalisation). Use

$$
 |\psi\rangle=P_{K=0}P_{S=0}\sum_j w_j|C_j\rangle,
$$

with the translation average and the Haar spin average. These commuting orthogonal projections commute with $H$ and preserve particle number, so one projection in the ket suffices for both kernels. `upper.py` checks that the projected norm is positive.

For bra $C=C_i$ and a translated and rotated ket $C_j$ with transformed orbital matrix $B$, put $S=C^TB$, $d=\det S$ and $R=B\operatorname{adj}(S)C^T$. The overlap equals $d$; the unnormalised one-body matrix is $R$ and the double-occupation kernel at site $i$ is

$$
 \frac{R_{i\uparrow,i\uparrow}R_{i\downarrow,i\downarrow}-R_{i\uparrow,i\downarrow}R_{i\downarrow,i\uparrow}}{d}.
$$

These are the first and second minors obtained by expanding $\det(C^T(I+V)B)$ in the one-particle matrix $V$. The code checks $d\ne0$ at all nodes. The hopping matrix has $-1$ on nearest and $-t'$ on diagonal neighbours, both orientations, and the interaction coefficient is 8.

Since both bra and original ket have magnetic component zero, the two outer Euler rotations drop out. The remaining average is uniform in $u=\sin^2(\beta/2)$ on $[0,1]$. The rotation has diagonal entries $\sqrt{1-u}$ and off-diagonal entries $\pm\sqrt{u}$. In the determinant expansion of either kernel, every nonvanishing term flips equally many spins in each direction because $H$ conserves the two spin counts. The integrand is consequently a polynomial of degree at most 16 in $u$. At the 17 distinct rational nodes $p^2/(p^2+q^2)$ the rotation matrix can be replaced with $\left(\begin{smallmatrix}q&-p\\ p&q\end{smallmatrix}\right)$ and each kernel divided by $(p^2+q^2)^{16}$. Integrating the Lagrange basis in rational arithmetic evaluates both integrals exactly. The sum includes weights $w_iw_j$; by taking adjoints, terms $(i,j,r)$ and $(j,i,-r)$ for translation $r$ have identical real spin integrals. The common translation normalisation cancels in the quotient. There is no sampling error.
