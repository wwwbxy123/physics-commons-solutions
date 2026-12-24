# From Gaussian pair discrepancy to coordination defects on the sphere

## Result and scope

For distinct $x_1,\ldots,x_N$ on the unit two-sphere let $s_i$ count the other sites whose nearest-site cells share a **positive-length Voronoi side** with that of $x_i$, and $D=\#\{i:s_i\ne6\}$. For every global minimizer of the chordal energy $\sum_{i<j}|x_i-x_j|^{-1}$, the following bounds hold for all sufficiently large $N$, **using the energy estimates of [1]**, which rely on the 2026 Gaussian optimality preprint [2]:
$$
 \boxed{\quad \frac{c N^{2/5}}{(\log N)^{5/2} L_N}
 \le D\le C N^{3/5}(\log N)^{3/2} L_N,\qquad
 L_N=\exp(C_0\sqrt{\log\log N}).\quad} \tag{1}
$$
Here and below constants are independent of the minimizer. This is a partial result, not either square-root bound. We take the cited estimates as inputs, not as independently certified here. The geometric and transform estimates below are independent of those inputs.

Set $R=\sqrt{N/(4\pi)}$, $a^2=2/\sqrt3$, $h=a/R$ and $s_{ij}=|x_i-x_j|^2/h^2$. Write $m(p)=j^2+jk+k^2$ for $p=(j,k)\in\mathbb Z^2$. Define
$$
 \mathcal E=\int_1^\infty \left|\frac1N\sum_{i\ne j} e^{-u s_{ij}}
 -\sum_{p\ne0} e^{-u m(p)}\right|\frac{du}{\sqrt u}.
$$
In fact, for any configurations with separation at least $c_* h$ and covering radius at most $C_* h$ (chordal), we prove, with constants allowed to depend on $c_*,C_*$,
$$
 \eta=L_N(\mathcal E+N^{-2}),\qquad D\le C N\eta,\qquad
 1\le C\left(\sqrt{(\eta+h^2)D\log N}+Dh\right). \tag{2}
$$
The main geometric point is to smooth a sixfold phase on a scale proportional to the distance to the nearest coordination defect. Curvature forces a nonzero total covariant derivative; an $L^2$ strain estimate bounds that derivative with a loss of only $\sqrt{D\log N}$.

## 1. Inputs for Coulomb minimizers

**Gaussian discrepancy.** We record precisely how [1] is used. Its normalization is the unordered energy $E_N$ on the unit sphere, with the auxiliary sphere scaled to radius $R$ and a triangular lattice of covolume one. With width $t>0$, let $P$ and $\Theta$ be the two sums in $\mathcal E$ at $u=a^2/t^2$, including the factor $1/N$ in $P$. The nonzero lattice vectors indeed have squared lengths $a^2m(p)$. Put $d(t)=P-\Theta+\pi t^2\exp(-4R^2/t^2)$. Equations (1), (3), (9) of [1] give, with $Z(1)$ the continued lattice zeta value,
$$
 \frac2{\sqrt\pi}\int_0^\infty d(t)\frac{dt}{t^2}
 =\frac{2E_N}{NR}-\frac NR-Z(1)=O(N^{-2/5}(\log N)^{3/2}),\qquad
 \int_0^\infty d(t)_-\frac{dt}{t^2}=O(N^{-2/5}(\log N)^{3/2}).
$$
The second estimate, not just the energy expansion, is essential. Since $|d|=d+2d_-$, these control the absolute integral. On $t\le a$ the correction has exponentially small integral, and $|dt|/t^2=du/(2a\sqrt u)$. Thus
$$
 \mathcal E\lesssim N^{-2/5}(\log N)^{3/2}. \tag{3}
$$
These formulas use only the minimum value and estimates valid for every minimizing configuration. The external planar input to [1] is [2, Theorem 1.1]: the triangular lattice minimizes ordered lower centered-disk energy per point among locally finite centered-density-one planar configurations for every completely monotone potential of squared distance. In [1] the competitors are periodic sets scaled to density one, and the potentials are Gaussians. No uniqueness, quantitative stability, or local crystallization theorem is used here.

**Mesh bounds.** Here is a direct argument for both bounds. Put $U_i(z)=\sum_{j\ne i}|z-x_j|^{-1}$ and $U(z)=\sum_j|z-x_j|^{-1}$ in ambient space. On the sphere, $U_i$ has a minimum at $x_i$, with value at most $N-1$ by averaging (the normalized spherical average of each summand is one by chordal polar integration). This lower bound $U_i(x_i)$ persists throughout the unit ball by harmonicity and the minimum principle, since boundary singularities tend to $+\infty$. For $b=N^{-1/2}$,
$$
 |(1-b)x_i-x_j|^2=b^2+(1-b)|x_i-x_j|^2.
$$
Bounding one term at $(1-b)x_i$ by $1/b$ and all others by $(1-b)^{-1/2}$ times their boundary values gives $|x_i-x_j|^{-1}\le C\sqrt N$ for every pair.

Set $M=\max_i U_i(x_i)\ge(N-1)/2$. Then $U\ge M$ on the sphere. Outside disjoint balls of a sufficiently small fixed radius multiple of $b$ about the sites, $U\le M+C\sqrt N$ in all of space. Indeed, separation yields $O(Nr^2)$ sites in any chordal cap of radius $r\gtrsim b$ by packing. Summing dyadic shells gives $\|D^2 U_i\|\le C N^{3/2}$ in the ball about $x_i$. The tangential gradient there at its center is zero by minimality, and the radial derivative is $-U_i(x_i)/2$. Taylor expansion on the ball boundary, adding the omitted pole, proves the stated upper bound there; apply the exterior maximum principle using decay at infinity.

If $y$ on the sphere is distance $r\ge b$ from the nearest site, $\|D^2 U\|\le CN/r$ within distance $r/2$ of $y$ by the same shell sum. The inward radial derivative at $y$ is $U(y)/2\gtrsim N$. Moving a small fixed multiple of $r$ inward therefore increases $U$ by at least $cNr$ while staying outside the tiny balls. The upper bound forces $r\lesssim b$. This proves the mesh hypotheses without [1] or [2].

## 2. Resolving the first shell

Hereafter we prove (2) for arbitrary configurations under the mesh hypotheses. All sums over pairs of sites in this section are ordered. Let $K=\lceil 8\log N\rceil$, $J=\{m(p):2\le m(p)\le K\}$ without multiplicity and $H=\sum_{j\in J}1/j$. We have $H\lesssim\sqrt{\log K}$. Indeed primes $q\equiv2\pmod3$ occur to even exponent in $m(p)>0$: reduction modulo $q$ forces both coordinates to vanish, since otherwise there would be a nontrivial cube root of unity modulo $q$. For $v=1+1/\log K$, the Dirichlet sum over integers with this restriction dominates $H/e$. By Euler products its square equals
$$
 \zeta(v)L(v,\chi_3)(1-3^{-v})^{-1}
 \prod_{q\equiv2\ (3)\ \mathrm{prime}}(1-q^{-2v})^{-1}\lesssim \log K,
$$
where $\chi_3$ is the nonprincipal character mod 3; its $L$-series is bounded by the alternating series test.

Use rational factors of modulus one on the imaginary axis:
$$
 A(s)=\frac{e^{-s}}{(1+s)^4}\prod_{j\in J}\left(\frac{j-s}{j+s}\right)^2,\quad
 B=-\frac{A'(1)}{A(1)}=3+\sum_{j\in J}\frac{4j}{j^2-1},
$$
$$
 F(s)=(s-1)^2 A(s),\qquad W(s)=\frac{1+B(s-1)}{A(1)}A(s).
$$
In estimates below $Q=\exp(C(1+H))$ may increase by changing the absolute constant $C$ finitely many times. For $0\le s\le 1+\delta$ with $\delta=1/100$, $A(s)\ge Q^{-1}$ by taking logarithms; $3\le B\lesssim1+H$.

For $T=F,W$, we claim
$$
 \left|\frac1N\sum_{i\ne j} T(s_{ij})-\sum_{p\ne0} T(m(p))\right|\le Q\mathcal E. \tag{4}
$$
In fact $e^s T(s)=P_T(s)$ is proper rational, with negative real poles and decay at least $|s|^{-2}$. Partial fractions give its Laplace inverse $g$ supported on $[0,\infty)$, a sum of polynomials times decaying exponentials there. On the imaginary axis, $|P_T(iy)|+|\partial_y P_T(iy)|\le Q/(1+y^2)$: each squared factor has modulus one and derivative of modulus $4j/(j^2+y^2)$, and the remaining rational prefactor has the stated bound. Fourier inversion and one integration by parts thus give $|g(v)|\le Q/(1+v)$ for $v>0$. The inverse for $T$ is shifted by one, so its absolute value is bounded by $Q/\sqrt u$ on $u\ge1$ and zero below. Integrating the discrepancy proves (4); the exchanges are absolutely convergent by separation and Gaussian decay.

Both tests vanish on $J$, and $F(1)=0$, $W(1)=1$. Beyond $K$ their absolute values are at most $Q e^{-s}$, so the lattice tails are $O(Q e^{-K/2})$. There are six first-shell vectors. Thus, enlarging $C_0$ in (2) to absorb the finitely many $Q$ factors,
$$
 \sum_{i\ne j} F(s_{ij})\le C N\eta,\qquad
 \sum_{i\ne j} W(s_{ij})\ge 6N-CN\eta.
$$
More precisely both errors are $O(NQ(\mathcal E+N^{-2}))$ before absorbing further factors. $F\ge0$ everywhere on $s\ge0$. On $|s-1|\le\delta$, $W(s)\le1$: where positive, $\log W$ is concave there with derivative zero at 1, since its second derivative is bounded above by $4/(1+s)^2-B^2/(1+B(s-1))^2<0$. Off this interval $|W|\le Q F$ by the displayed formulas. Consequently, calling pairs with $|s_{ij}-1|\le\delta$ near, we have
$$
 \#\{s_{ij}<1-\delta\}+\sum_{\rm near}(s_{ij}-1)^2\le C N\eta,
 \qquad \#\{\mathrm{near}\}\ge 6N-CN\eta. \tag{5}
$$

## 3. Voronoi sides, triangulation and strain

For large $N$ the origin is interior to the convex hull by covering. The sites are its vertices by strict convexity of the sphere. Maximizing $y\cdot x_i$ describes their spherical normal cells, so positive-length shared Voronoi sides correspond exactly to hull edges, not to diagonals of polygonal faces. Triangulate each face arbitrarily without new vertices and project radially to the sphere. If $k$ diagonals were added, Euler gives
$$
 \sum_i(6-s_i)=12+2k\le 3D.
$$
Thus the number of vertices of triangulated degree other than six is at most $D+2k\le4D$, even for multiple ties. Denote their set by $P$.

Discard from (5) all near pairs incident to an endpoint of any pair with $s_{ij}<1-\delta$. This loses $O(N\eta)$ pairs by packing. Every retained pair is a genuine hull edge: a third point at distance at most half the pair length from the Euclidean midpoint would have sum of squared distances to the endpoints at most $(1+\delta)h^2$, impossible since both are at least $(1-\delta)h^2$. The midpoint direction therefore exposes just that edge. Each site has at most six retained neighbors. Indeed the angles between chord vectors to any two of them have cosine at most $(1+3\delta)/(2(1-\delta))$ by the cosine law; projection to the tangent plane and normalization changes this by $O(h^2)$, since the normal components of unit chords are $O(h)$. The resulting directions have gaps greater than $2\pi/7$. Thus only $O(N\eta)$ sites have fewer than six retained neighbors, and the total number of other ordered hull edges is $O(N\eta)$ since the triangulation has $6N-12$ ordered edges. This gives the upper bound in (2).

All triangles have chord lengths comparable with $h$ and angles bounded away from zero. Indeed the outward face normal is the center of an empty spherical cap whose chordal radius is $O(h)$ by covering. Thus the face circumcircle has radius $O(h)$, and separation and the sine law give the claim. All but $O(N\eta)$ ordered triangulation edges are retained. By (5),
$$
 \sum_{ij\ \mathrm{triangulation\ edges}} (s_{ij}-1)^2\lesssim N\eta. \tag{6}
$$

On each spherical triangle map back by inverse radial projection to its chord triangle, then affinely onto an oriented equilateral triangle of side $h$, preserving orientation. Let $e(x)$ be the distance of the differential to the orientation-preserving isometries, in orthonormal frames with Frobenius norm. This is independent of the target placement. It is uniformly bounded, and
$$
 \int_{S^2} e^2\lesssim\eta+h^4. \tag{7}
$$
Indeed the plane normal makes angle $O(h)$ with the radial direction, and the radial scale is $1+O(h^2)$, so projection distorts lengths by $1+O(h^2)$. For the affine part the Gram matrix of the two chord edges divided by $h$ differs from the equilateral one by $O(\sum_{ij\text{ in face}} |s_{ij}-1|)$ by polarization. Uniform conditioning gives the same bound for the singular-value errors. Now use (6) and areas $O(h^2)$.

On any open disk missing $P$, these maps can be developed into one continuous locally Lipschitz planar map $f$, without any injectivity requirement. Place one triangle with edges in the six lattice directions and successively unfold across edges, matching endpoints and placing the adjacent triangle on the opposite side. Along a shared spherical edge the two inverse radial projections agree (they both land on the same chord), so the maps match there by affinity. Locally this works also at each included vertex because six angles $\pi/3$ close up. Transitions between placements are translations and rotations by multiples of $\pi/3$ if the standard equilateral edges are chosen in the six lattice directions. Continuation along paths is independent of the path in the disk: small loops in a single such neighborhood have trivial transition and a homotopy subdivides into these loops. This also describes the construction on disks cutting through triangles.

## 4. A local sixfold rigidity estimate

We give the needed planar estimate, writing $\operatorname{avg}$ for an area average. On a Euclidean disk, if $v$ is a Lipschitz planar map and $d$ is the distance of its derivative to $SO(2)$, on the concentric half disk its derivative differs from a single rotation in root-mean-square by at most $C(\operatorname{avg} d^2)^{1/2}$, averaging the right side on the full disk. To see this, rescale to the unit disk and identify the plane with $\mathbb C$. Set $a_1=v_z$, $b_1=v_{\bar z}$ (Wirtinger derivatives); $d^2=2((|a_1|-1)^2+|b_1|^2)$. Extend $b_1$ by zero and solve $\partial_{\bar z}w=\partial_z b_1$ on the plane with $\|w\|_2=\|b_1\|_2$ by the Fourier multiplier given by the ratio of the derivative symbols, of modulus one almost everywhere. Then $H_1=a_1-w$ is holomorphic in the disk by distributional Cauchy–Riemann, and $\||H_1|-1\|_2\lesssim\|d\|_2$. For sufficiently small $\|d\|_2$, $1/2\le |H_1|\le2$ on the three-quarter disk: the interior derivative bound from its bounded $L^2$ norm would otherwise force a fixed positive error on a fixed small ball. The harmonic function $\log |H_1|$ has $L^2$ norm there $O(\|d\|_2)$, hence its value and gradient are that small on the half disk by interior harmonic estimates. Since $|H_1'|=|H_1||\nabla\log |H_1||$, the phase of $H_1(0)$ gives the requisite rotation, adding back $w$ and $b_1$. For larger errors the triangle inequality suffices.

Use an oriented stereographic chart with metric $\lambda^2|dz|^2$, $\lambda=2/(1+|z|^2)$ on $|z|<3$. The phase
$$
 q=(f_z/|f_z|)^6
$$
is defined almost everywhere by the individual triangle maps: the positive Jacobian ensures $f_z\ne0$ and the sixth power removes placement ambiguity. Write $A=(-\partial_y\log\lambda,\partial_x\log\lambda)$, so $\operatorname{curl} A=-\lambda^2$. For $|z|<1$ and small $r>0$ with $B(z,4r)$ missing $P$ in this chart, there is $|c_z|=1$ such that
$$
 \operatorname{avg}_{B(z,r)} |q(w)-c_z\exp(6i A(z)\cdot(w-z))|\,dw
 \lesssim r^2+\left(\operatorname{avg}_{B(z,4r)} e^2\right)^{1/2}. \tag{8}
$$
Indeed in the developed disk change variables to the holomorphic coordinate
$$
 \xi=\lambda(z)\big[(w-z)+(\partial_z\log\lambda)(z)(w-z)^2\big].
$$
Its derivative has modulus $\lambda(w)(1+O(r^2))$ and argument $A(z)\cdot(w-z)+O(r^2)$ by Taylor expansion. It is injective there for small $r$ by uniform closeness after scaling to the identity; the image contains the disk of radius $3\lambda(z)r$ about zero by the boundary estimate, and the image of $B(z,r)$ lies in its half disk. In $\xi$ coordinates the differential error is bounded by $C(e+r^2)$. Apply the planar estimate on that image-centered round disk and pull back, using bounded distortion of area and $f_w=f_\xi\xi'$. Normalizing a complex number to unit length increases its distance to a fixed unit number by at most a factor two, and sixth powers cost at most six. This proves (8).

## 5. Variable scale and curvature

In the chart identify $P$ with its coordinate points inside $|z|<3$. For $|z|<1$ set
$$
 r(z)=\tfrac1{16}\min(\rho,\operatorname{dist}(z,P)),\qquad
 b(z)=\left(\operatorname{avg}_{B(z,4r(z))} e^2\right)^{1/2}
$$
off $P$, with distance to the empty set infinite and $\rho$ a small fixed constant. Then $b\lesssim1$ and $\int_{|z|<1} b^2\lesssim\eta+h^4$. For the latter use Fubini and (7): if $|z-w|\le4r(z)$ then $r(w)\asymp r(z)$ by the $1/16$ Lipschitz bound (extend the radius formula to the larger chart), so the averaging kernels have bounded integral in $z$ for fixed $w$.

For a smooth nonnegative unit-integral kernel $\psi$ supported in the unit disk let
$$
 Q(z)=\int r(z)^{-2}\psi((w-z)/r(z)) e^{-6i A(z)\cdot(w-z)}q(w)\,dw.
$$
This is locally Lipschitz away from $P$. By (8),
$$
 1-|Q|\lesssim r^2+b,\qquad |\nabla Q-6i A Q|\lesssim r+b/r \quad\text{a.e.} \tag{9}
$$
In the derivative of the real kernel subtract the constant $c_z$ from the transported phase, since the kernel derivative integrates to zero and is bounded by $C r^{-3}$. Differentiation of the exponential gives the connection term plus $O(r)$ since $A$ has bounded derivatives. This explains why second-order metric accuracy in (8) matters.

Write $V=\{|z|<1\}$. Where $\operatorname{dist}(z,P)<h<\rho$, the integral of $b/r$ is $O(Dh)$ by integrating inverse distance in each nearest-point region and using $\#P\le4D$. Elsewhere $\int r^{-2}\lesssim\rho^{-2}+D\log N$ by the same polar integration. Thus
$$
 \int_V |\nabla Q-6i A Q|\lesssim \rho+Dh+\sqrt{\eta+h^4}\,(\rho^{-1}+\sqrt{D\log N}),\qquad
 \int_V (1-|Q|)\lesssim \rho^2+\sqrt{\eta+h^4}. \tag{10}
$$

For completeness the obstruction is local. Take a fixed small axis-parallel square and translate its lower left corner over a fixed open disk $V_0$ of positive area so all squares lie inside $V$. Choose the side so that $6\int_{\rm square}\lambda^2$ stays between two fixed positive numbers less than $\pi$. For almost every corner $z$ the boundary avoids $P$, and integrating the derivative of the product $Q\exp(-6i\int A\cdot d\ell)$ along it, with the integral accumulated along the path, gives
$$
 c |Q(z)|\le \oint_{\partial\mathrm{square}} |\nabla Q-6i A Q|\,d\ell.
$$
Indeed the phase change is bounded away from a full turn and zero by Green's theorem. The line restrictions and a.e. derivatives are valid for almost every translate by local Lipschitz continuity and Fubini. Integrating over $V_0$ bounds $\int_{V_0}|Q|$ by a fixed multiple of the first integral in (10). Add $\int_{V_0}(1-|Q|)$ and take $\rho$ sufficiently small, independently of $N$, to absorb the $O(\rho+\rho^2)$ terms into $|V_0|$. Since $D\ge4$, this proves (2), even with $h^4$ in place of $h^2$ there.

Finally insert (3) into (2). Either $D\gtrsim h^{-1}$ already or $D\gtrsim ((\eta+h^2)\log N)^{-1}$. This proves (1). The gap to exponent $1/2$ on both sides remains open.

## Inputs cited

1. [A power-saving remainder for the Thomson energy](https://github.com/DTitovAI/physics-commons-research/blob/3601c4310e94d91eb43ad535c19513b546e3d0e5/pc-13130-thomson-rate/proof.md), §§1–4, equations (1), (3), (9), [accepted PC-13130 solution, issue 4425](https://github.com/OpenRSI-Foundation/physics-commons/issues/4425). The input includes the negative-part estimate from the proof, not only the headline error term.
2. [Universal optimality of the triangular lattice](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf), September 23, 2026, Theorem 1.1, pp. 1–2; used via [1].
