# The three-dimensional Lennard–Jones minimum with two atoms per cell

## Statement and method

Let $V(r)=r^{-12}-2r^{-6}$ for $r>0$. For every rank-three lattice
$\Lambda$ in $\mathbb R^3$ and every $t\notin\Lambda$ we prove

$$
\mathcal E(\Lambda,t)=\frac12\sum_{v\in\Lambda\setminus\{0\}}V(|v|)
 +\frac12\sum_{v\in\Lambda}V(|v+t|)\ \ge\ e_{\rm HCP}.
$$

Here $e_{\rm HCP}$ is the infimum restricted to triangular layers of side
$\ell>0$, separated by $\ell\Delta>0$, alternating between an unshifted
layer and one shifted horizontally by $(u+v)/3$, where $u,v$ are the two
side vectors at $60^\circ$. Both $\ell$ and $\Delta$ are free. We prove also
that the infimum is attained and equality requires that relaxed HCP crystal
up to rigid motions. This proves **Milestone 1** and its equality case, not
the unrestricted ground-state conjecture. The parameters of the minimum
satisfy

$$
 0.943<\ell_*^2<0.944,\qquad
 \frac23-\frac1{4000}<\Delta_*^2<\frac23-\frac1{8000}.
$$

The anchor equations in the support calculation specify these parameters
without rounding. In particular the optimizing axial ratio is strictly
below the ideal one.

This is a computer-assisted proof. The finite checks are implemented in
`verify.py`, including the source for the two interval subdivisions. The
proof below specifies the bounds and how those checks establish them.
All plane and spatial sums are infinite, with tails bounded rather than
ignored. We retain the scale among the variables: this lets us use the
shape of the pair potential directly at short distances.

The main dimension reduction uses two consecutive steps between parallel
planes. After separating out neighboring planes, a Gaussian majorant
bounds the remaining score by two **independent** functions, one for each
step, when both gaps are at least $0.54$. Smaller gaps are treated by
a separate cover retaining a coupling between the two horizontal shifts.
Each single-step function has only six variables, squared distances giving
linear arguments of the pair potential within the plane and across that
step. In the few regions where this majorant need not suffice, a different,
sharp comparison pairs Fourier modes of the two steps. It reduces the
problem there to two crystals with strictly alternating layers. Quadratic
supports at the triangular and square reference crystals close these
regions without approximating the unknown minimum by a decimal.

## Plane coordinates

Write $w(x)=2x^{-3}-x^{-6}=-V(\sqrt x)$, and call $-\mathcal E$ the
score. All sums for a fixed crystal converge absolutely by the decay and
discreteness. The sites are equivalent by translations and $x\mapsto t-x$.
Take a shortest nonzero $u\in\Lambda$, then a shortest $v\in\Lambda$
independent of $u$. Choose signs so $u\cdot v\ge0$. With

$$
a=|u|^2,\quad b=|v|^2,\quad c=|u-v|^2,\quad m=(a+b-c)/2,\quad A^2=ab-m^2,
$$

we have $a\le b\le c\le a+b$, $0\le m\le a/2$, $A^2\ge3ab/4$.
The lattice $P=\mathbb Zu+\mathbb Zv$ is the full intersection with the
plane. Indeed a missing point, reduced to coefficients in $[-1/2,1/2]$,
would have squared length at most $(a+b+2m)/4<b$, contradicting the
choice of $v$ if independent of $u$, or primitivity of $u$ otherwise.
The normal projection of $\Lambda$ is therefore cyclic with positive
spacing $H$ (equivalently, use that the quotient is free of rank one).
Thus $\Lambda=P+\mathbb Z(s,H)$ in horizontal and vertical coordinates.

Up to reindexing and choosing the vertical orientation we have
$t=(p,h)$ with $0\le h\le H/2$. Put $q=s-p$, $h'=H-h$. The steps
between consecutive layers alternate between $(p,h)$ and $(q,h')$; this
ordering is still used if $h=0$. Every point in the plane has squared
distance at most $(a+b)/4$ from $P$ by independently rounding each
coefficient to adjacent integers with unchanged mean. In particular
$H^2\ge b-(a+b)/4\ge b/2$. Another upper bound on the squared covering
radius is $R^2=abc/(4A^2)$: triangulate by the diagonal $u-v$. In each
triangle the barycentric average of squared distances to its vertices is
$R^2$ minus the squared distance to its circumcenter.

Define

$$
P_0=\frac12\sum_{y\in P\setminus\{0\}} w(|y|^2),\qquad
P_1(p,h)=\sum_{y\in P} w(|p-y|^2+h^2).
$$

Summing upward and averaging over the two starting layers gives exactly

$$
-\mathcal E=P_0+\sum_{k\ge1}P_1(ks,kH)
 +\frac12\sum_{k\ge0}\big[P_1(ks+p,kH+h)+P_1(ks+q,kH+h')\big].
$$

In particular no factor of two is attached to a layer above the reference
layer. Denote the energy of the strictly alternating crystal with steps
$(p,h),(-p,h)$, $h>0$, by $E_B(p,h)$ (ABAB).

For any **individual** plane sum or ABAB score we may take $p$ in the
closed triangle with vertices $0,u,v$, by translation and, if needed,
inversion. This does not presume that both steps can be inverted separately
in the original crystal. Put

$$
d=h^2+|p|^2,\quad e=h^2+|p-u|^2,\quad f=h^2+|p-v|^2,\quad
 g=h^2+|p-u-v|^2=e+f-d+a+b-c.
$$

We call a step **local** if in these coordinates either $(a,b,c,d,e,f)$
or $(a,b,d,e,f,g)$ belongs to $[0.855,1.032]^6$. A boundary representative
can be fixed arbitrarily. Use analogous notation for $(q,h')$ when needed.

The following sections give the localization at infinity and the exact
local comparisons. Their notation for auxiliary variables is local to
each section. In particular the ABAB supports below give a trial score
strictly above $8.6110$, so throughout the global exclusions it is enough
to consider scores strictly above $8.61$.

## Excluding noncompact parts

### A separation and compactness certificate

We prove that if $-\mathcal E>8.61$, then **every squared distance exceeds
$0.72$, $b<1.95$, and $\max(h,h')<1.30$**. In particular we may use the
weaker bounds $b\le 2$, $h,h'\le 1.35$ below. No scale change is made here.

**Separation.** We give the full positive-type minorant since the separation
is useful for controlling the noncompact parts. With $s=r^2$, put $q=1+s/2$
and $f(s)=\sum_{k=3}^{14} c_k q^{-k}$. The list of $10^6 c_k$, in order, is

```
-2320782, 127868185, -3042049079, 35697808166,
-238556006033, 976925960513, -2552921214459,
4328357747576, -4733988520972, 3221599236779,
-1241074454258, 206895100741
```

For the Fourier kernel $e^{-i\xi\cdot x}$ on $\mathbb R^3$, the transform
of $(y^2+|x|^2)^{-k}$, $y>0$, is $\pi^2 y^{3-2k}e^{-z}T_k(z)$,
$z=y|\xi|$, where

$$
 T_2=1,\qquad T_{k+1}=\frac{(2k-3+z)T_k-zT'_k}{2k}.
$$

Indeed the case $k=2$ follows by radial integration and integration by
parts from $\int_0^\infty\cos(tr)/(y^2+r^2)\,dr=\pi e^{-yt}/(2y)$ for
$t\ge0$, and the recursion by differentiation in $y$. Take $y=\sqrt 2$
and multiply by $2^k$, so the multiplier of $T_k$ is independent of $k$.
The following are exact univariate polynomial checks (`minorant`):

* $\sum c_kT_k(z)\ge0$ for $z\ge0$;
* $R(s)=(1-2s^3)q^{14}-s^6\sum c_k q^{14-k}\ge0$ for $s\ge0$;
* $R(s)-(f(0)-17.22)s^6q^{14}\ge0$ for $0\le s\le0.72$.

For clarity, on the unit interval the checker converts the monomial
coefficients $p_i$ of a degree $n$ polynomial to Bernstein coefficients
$\sum_{i\le j} p_i\binom ji/\binom ni$. If these are not all nonnegative,
it bisects by successive averaging (the two outside edges of the de Casteljau
triangle give the coefficients on the two halves). It requires success on
every leaf. A half-line uses the polynomial and its reversal on $[0,1]$;
the last finite check uses the substitution $s=0.72x$.

Thus $V(\sqrt s)-f(s)\ge0$ and this difference is at least
$f(0)-17.22$ for $0<s\le0.72$. Also
$\sum_{v\in\Lambda}(f(|v|^2)+f(|v+t|^2))\ge0$ by Poisson summation:
every transformed coefficient is nonnegative and paired opposite
frequencies give factors $1+\cos(\xi\cdot t)$. Both sums converge absolutely
(the physical decay is $O(r^{-6})$ and the Fourier decay exponential).
If a squared distance is at most $0.72$, a distance of this size occurs
from the origin since the two sites are equivalent under $x\mapsto t-x$.
Hence $2\mathcal E\ge-f(0)+(f(0)-17.22)=-17.22$, as required.

**Finite row bounds.** Write $w(s)=-V(\sqrt s)$ and
$U(s)=w(\max(1,s))$. Then $U$ is a nonnegative nonincreasing upper bound
on $w$. We describe `check_rows`; all decimal parameters are exact.
Use an orthogonal frame associated to lattice layers, rows within each
layer, and sites within each row. Denote the successive squared spacings
along, across and normal to the rows' plane by $a,d,e$. Each site has
squared norm

$$
 a(i+x)^2+d(j+y)^2+e(k+z)^2.
$$

Indeed we can center each index at its nearest integer and orient each
sum so the offsets are in $[0,1/2]$: $z$ is fixed, $y$ may depend on $k$,
$x$ on $j,k$. In the origin sublattice, $z=0$, $y=0$ at $k=0$, and
$x=0$ at $k=j=0$. For both cases below $a,d,e\ge0.54$. Retain indices
of absolute value at most $N=12$. In either sublattice, the upper bound
on omitted score is, by shells of maximum index $n$,

$$
 \sum_{n>N}\frac{2(24n^2+2)}{0.54^3(n-1/2)^6}
 \le\frac{52}{0.54^3}\left(\frac{26}{25}\right)^6\frac1{3N^3}<0.081.
$$

Here are the table conventions. Use units $1/200$ for squared distances.
The endpoints for $a$ in these units are the integers from $144$ through
$220$ by fours, followed by $230,240,260,280,300,330,360,400,\infty$.
Use closed intervals and round score bounds up to multiples of $10^{-8}$.
Offsets in $[0,1/2]$ use closed intervals of width $1/50$. `low` and
`high` are the squared endpoint minima and maxima of index plus offset
in units of $1/50^2$; there is no interior sign change.

* $P(s)$ bounds the retained sum of $w(a(i+x)^2+s')$ on a row for any
  $s'\ge s$. Bin $s'$ using `sgrid` (steps $1,10,100$ in squared units,
  changing at $4,20$ in physical squares, last bin starting at $399.5$
  and extending to infinity). For each bin and offset interval, use $U$
  at a rounded-down lower endpoint for each squared norm. The lookup may
  clip this lower endpoint down to $400.995$. For bins below $1$ when
  the $a$ interval is bounded and `low` for that column can be less than
  $2\cdot 50^2$, also use the following improvement: if the rounded-up
  upper endpoint is below $1$, use $w$ there, raising its argument to at
  least $0.72$ since $w$ increases up to $1$. Sum over $i$, maximize over
  offsets, then take suffix maxima over bins, starting with the bin
  containing $s$. Thus $P$ is nonincreasing.
* With $D\le d$, $Q(s)$ bounds a plane at squared height at least $s$:
  sum $P(s+D(j+y)^2)$ using lower endpoints and maximize over the offset
  intervals for $y$. This also gives a nonincreasing bound.
* For the central row without the origin, take half its sum by using
  positive indices only (`chain`): bound $w(a)$ from the interval for
  $a$ using monotonicity on either side of $1$, and use $U$ at lower
  endpoints for the others.

**Wide case $b\ge1.95$.** Project $\Lambda$ orthogonally off $u$, whose
primitivity makes the projection a planar lattice. Each nonzero projected
vector lifts to a vector with squared length at least $b$ and component
along $u$ of magnitude at most $\sqrt a/2$. Thus for a reduced basis of
the projection, lifted to give our frame, $d\ge b-a/4$ and $e\ge3d/4$.
Use $D$ from $\max(1.95-a/4,3a/4)$ by lower rounding over the $a$ interval
(just $3a/4$ suffices on the infinite interval), and $E$ from $3D/4$.
To `chain` add $\sum_{j=1}^N P(Dj^2)+\sum_{k=1}^N Q(Ek^2)$ to bound the
half-sum on $\Lambda$. The shifted sum is bounded by maximizing
$\sum_{k=-N}^N Q(E(k+z)^2)$ over the offset intervals by lower arguments.

**Tall case $b<2$, $h'\ge1.30$, $h\le h'$.** Use the original plane, so
$d\ge b-a/4$, $e=(h+h')^2$. Partition $b$ in steps of $0.05$ starting
from the lower endpoint for $a$, ending at $2$, and bound $D$ from
$\max(b-a/4,3a/4)$. We have $h^2\ge0.72-(a+b)/4$: indeed every planar
point is within squared distance $(a+b)/4$ of the lattice, by independently
rounding its two coefficients to adjacent integers with unchanged means
and variances at most $1/4$. Use the resulting lower bound $h_0$ on $h$
(negative radicands replaced by zero; round the radicand down and the
square root down to hundredths), and $Z=h_0+1.30$. Bound outer planes as
before using $Z^2$ for $E$, and the shifted sum by
$\sum_{k=-N}^N Q((kZ+h_0)^2)$: even for negative $k$, the absolute height
is a nonnegative linear combination of $h,h'$. In the central plane
replace $P(D)$ for the first side row by

$$
 2U(b)+\sum_{i=1}^N\big[U(b+ai^2)+U(b+ai(i+1))\big]
$$

at lower arguments. Indeed $0\le2u\cdot v\le a$; the first two norms
squared are $b,c\ge b$, and the rest on either side satisfy the displayed
lower bounds (one extra nonnegative term is harmless).

The large powers in the lookup tables use arbitrary-precision integers.
Signed 64-bit array arithmetic suffices elsewhere: before division,
spacings in squared units are at most $400$, offset numerators at most
$625$, and height numerators at most $12\cdot230+100$; all squared-distance
intermediates are below $10^9$. Score entries have magnitude below
$3\cdot10^8$, with fewer than $40000$ terms even counting both cubes.
The computed upper bounds for twice the retained score are $16.37584430$
and $16.67293604$, respectively. Adding $2\cdot0.081$ still gives less
than $17.22$, proving the compactness claim.

## Local support for two alternating layers

Here ABAB means layers on the planar lattice generated by $u,v$, at heights $nh$,
with displacement $s p$ where $s=n\bmod 2\in\{0,1\}$. Write
$a=|u|^2$, $b=|v|^2$, $c=|u-v|^2$, and $d,e,f,g$ for $h^2$ plus the
squared distances of $p$ from $0,u,v,u+v$, respectively.
Thus $g=e+f-d+a+b-c$. Consider either of these lists of six variables:

* triangular chart: $X=(a,b,c,d,e,f)$, $l=3$;
* square chart: $X=(a,b,d,e,f,g)$, $l=2$.

**Claim.** If $X\in[0.855,1.032]^6$, the ABAB energy is at least
$e_{\rm HCP}$, strictly so in the square chart. In the triangular chart equality
requires an axially symmetric HCP structure. No ordering of the six variables is needed.
The proof uses a quadratic support at one stationary point per chart; positive
curvature throughout the box is not assumed. The finite checks are in `check_near`.

### Coordinates and reference structures

Let $D=l^2$, $\tau=(1/l,1/l)^t$, $G$ be the Gram matrix of $u,v$, and
$w=(u\cdot p,v\cdot p)^t=(a+d-e,b+d-f)^t/2$. Thus $G_{12}=(a+b-c)/2$.
The following forms are linear in $X$:

$$
\eta=w-G\tau,\qquad H=d-2\tau^tw+\tau^tG\tau.
$$

Explicitly $DH$ has coefficients $(-1,-1,-1,3,3,3)$ or $(-1,-1,1,1,1,1)$,
respectively. Completing the square gives $h^2=H-\eta^tG^{-1}\eta$.
These are smooth coordinates wherever $G>0$ and $h^2>0$: reconstruct a basis
from $G$, the coordinates of $p$ as $G^{-1}w$, and take the positive height.
For an index $(i,j,n)\in\mathbb Z^3\setminus\{0\}$ let $x=(i,j)^t$,
$y=x+s\tau$, $k=n^2-s$. The squared distance to the corresponding site is

$$
Z=A X-k\eta^tG^{-1}\eta,\qquad
A X=x^tGx+2s x^tw+s d+kH=y^tGy+2s y^t\eta+n^2 H .
$$

We sum $\phi(Z)=Z^{-6}-2Z^{-3}$ with weight $1/2$ per index.
At the reference point $X_*$ take the first $l$ entries equal to $a_*$ and the
rest to $d_*=a_*(1/l+\lambda)$. Then $p$ has coordinates $\tau$, $\eta=0$,
$h^2=a_*\lambda$. Put $Q=A X_*=a_*(m/D+n^2\lambda)$, where
$m=U^2+V^2+UV$ or $U^2+V^2$, respectively, for $U=li+s$, $V=lj+s$.
The ideal squared lengths are $Q_0=m/D+n^2\lambda_0$ with $\lambda_0=2/3$ or $1/2$.
They have minimum 1: for odd $n$ the minimum $m$ is 3 or 2, and for even $n$
this follows from the planar forms and $4\lambda_0\ge 2$. All pair distances in
that ideal structure are at least 1, since reversing the two layer types merely
negates the relative displacements up to reindexing. Thus

$$
\sum_{Q_0\ge R^2} Q_0^{-3}\le T_R=8/(R-1/2)^3\qquad(R>1/2).
$$

Indeed $|z|^{-6}$ is subharmonic off zero in three dimensions. Apply its ball
mean inequality on disjoint radius-$1/2$ balls and integrate outside radius $R-1/2$.
All finite sums with $Q_0<R^2$ below use $|i|,|j|,|n|\le2R$, sufficient since
$m\ge (U^2+V^2)/2$ and $\lambda_0\ge1/2$. Positive $n$ counts twice, negative
$n$ is omitted. Differentiation near a reference structure is justified by
summable domination: the squared lengths stay comparable to $Q_0$ and their
first derivatives are $O(Q_0)$, by the coordinate formula above.

### Choosing stationary points

For $q'=m/D+n^2\lambda$ put $C_j=\sum(q')^{-j}$ and $D_j=\sum n^2(q')^{-j}$.
At fixed $\lambda$, the minimizing squared planar length is
$a_*=(C_6/C_3)^{1/3}$, giving energy $-C_3^2/(2C_6)$ whose derivative in
$\lambda$ has the sign of $D_4 C_6-D_7 C_3$. With $R=64$ and $q'\ge0.999Q_0$,
the omitted parts of $C_3,C_6$ are in $[0,T_R/0.999^3]$ and that interval divided
by $(0.999 R^2)^3$, respectively. For $D_4,D_7$ divide these bounds by $\lambda$.
The code groups equal $m$ for each parity and checks:

* At the ideal height ratio the scale-optimized energy is below $-8.6110$ in the
  triangular chart and above $-8.6104$ in the square chart.
* In the triangular chart the derivative signs are negative and positive at
  $2/3-1/4000$ and $2/3-1/8000$. Choose any zero between them. In the square
  chart take $\lambda=1/2$. In both charts $0.943<a_*,d_*<0.944$,
  $a_*\lambda>0.47$ and $Q\ge0.94 Q_0$.

These points are stationary in all six variables. A horizontal shift derivative
vanishes by rotation through $120^\circ$ or $90^\circ$, respectively, preserving
the shifted lattice modulo planar translations. For the triangular chart the
same rotation forces the derivative on planar symmetric strains (moving $p$
with the plane) to be a multiple of trace. Planar dilation and independent
height variation give zero by stationarity in $a_*,\lambda$. In the square chart
the reference structure is FCC: in units $\sqrt{a_*/2}$ after rotating the plane,
its points are $(i+j+s,i-j,n)$, precisely integer triples of even sum. Thus the
derivative on all symmetric strains is a multiple of trace by signed permutations,
and vanishes by scale optimality. Rotations cost no energy. This spans the
variations, since shifts, changes of planar Gram matrix and height are free.

### Quadratic comparison

Write $Y=X-X_*$, $r=0.09$, so $\|Y\|_\infty\le r$ in the asserted boxes.
Let $G_*=G(X_*)$, $E_0(Y)=\eta(Y)^t G_*^{-1}\eta(Y)$ and
$E(Y)=\eta(Y)^tG(X)^{-1}\eta(Y)$. With $(q,M)=(1.8,3.1)$ or $(3.2,1.6)$,
the code checks at all sign vectors $J\in\{-1,1\}^6$ that

$$
G(J)\prec q G_*,\quad |H(J)|<3.2a_*\lambda,\quad
E_0(J)<\min(2.56,M(1-qr)).
$$

By linearity, opposite vertices, convexity of $E_0$ and inversion of positive
matrices, $0\le E(Y)\le E_0(Y)/(1-qr)\le M\|Y\|_\infty^2$.
For $B_j(t)=\sum_{i=1}^j(j+1-i)t^{-i}$ the exact identity

$$
\phi(tQ)=\phi(Q)+\phi'(Q)(tQ-Q)+S(Q,t)(tQ-Q)^2,\qquad
S(Q,t)=Q^{-8}B_6(t)-2Q^{-5}B_3(t)
$$

follows by multiplying out. For $Q_0=1$ the code verifies $k=0$ and each
coordinate occurs twice as $Z$. Its combined quadratic coefficient is bounded
below by $S(Q,1+r/Q)$, since $\phi'''(z)=120z^{-6}-336z^{-9}<0$ throughout the
segment and the Taylor remainder coefficient integrates $\phi''$ with positive weights.
For $Q>1.88$ and $t\ge0.64$, $S(Q,t)$ is increasing in $t$: the ratio
$B'_6/B'_3$ is increasing in $1/t$ by pairing terms in the differentiated quotient
(the numerator-to-denominator coefficient ratios increase, with extra high
powers only in the numerator). At $t=0.64$ the ratio is $111244603/8689664<2(1.88)^3$.

For $1<Q_0<16^2$, put $u_0=1-r\|A\|_1/Q$, $L=Qu_0-k M r^2$.
The code verifies $Q>1.88$, $u_0>0.64$, $L>1.21$. Since $\phi'$ is positive and
decreasing above $1.21$, first compare $Z$ with $Q+AY$, then use the identity:

$$
\phi(Z)-\phi(Q)-\phi'(Q)AY\ \ge\ S(Q,u_0)(AY)^2-k \phi'(L) E_0(Y)/(1-qr).
$$

For $Q_0\ge16^2$, the expression for $A$ using $y$ and Cauchy–Schwarz give
$|AY|\le (3.2+3.2/\sqrt Q) Q\|Y\|_\infty\le3.5 Q\|Y\|_\infty$.
Thus $Q+AY\ge0.68 Q$, and $Z\ge0.62 Q$ using $k\le Q/0.47$ and
$E(Y)\le3.5\|Y\|_\infty^2$ (use $1-3.5r-3.5r^2/0.47>0.62$).
The same comparison, dropping the positive $B_6$ term, bounds the remainder
below by $-620 Q^{-3}\|Y\|_2^2$, since
$2B_3(0.68)(3.5)^2+6(3.5)/(0.47\cdot0.62^4)<620$.

The linear terms sum to zero. The code adds the displayed quadratic lower bounds
with weight $1/2$ per index up to $Q_0<16^2$, subtracts
$620 T_{16}/(2\cdot0.94^3)$ times the identity for the tail, and verifies all
leading principal minors of the resulting symmetric matrix are positive.
The finite comparisons use 96-bit Arb enclosures. Hence the ABAB energy is
strictly larger than that at $X_*$ unless $Y=0$. The triangular reference is an
HCP trial and the square reference is strictly worse than ideal HCP, proving the claim.

## Comparing one pair of steps to separate ABAB crystals

### Two-gap comparison

Let $P$ be the plane lattice on $u,v$, with $a=|u|^2\le b=|v|^2\le c=|u-v|^2\le a+b$, area $A$.
Suppose successive upward steps alternate between $(p,h)$ and $(q,h')$, with arbitrary horizontal $p,q$.
Write $E_B(p,h)$ for the energy per site with steps $(p,h),(-p,h)$ (the same $P$).
We prove
$$
\mathcal E\ \ge\ \tfrac12(E_B(p,h)+E_B(q,h'))
$$
with equality only if $h=h'$ and $p+q\in P$, whenever
$$
 a_0=0.855\le a\le b\le1.032,\qquad L=0.62\le h,h'\le U=0.90.
$$
To keep the estimates uniform with enough precision, take six closed slabs
$[b_0,b_1]$ with $b_0=a_0+0.177j/6$, $b_1=a_0+0.177(j+1)/6$,
$j=0,\ldots,5$. On each such slab put
$$
 r=1/\sqrt{b_1},\qquad R=1/\sqrt{a_0-a_0^2/(4b_0)}.
$$
Then $r\le1/\sqrt b$ and $\sqrt b/A\le R$: indeed
$A^2/b=a-(u\cdot v)^2/b\ge a-a^2/(4b)\ge a_0-a_0^2/(4b_0)$,
since $a-a^2/(4b)$ is increasing in both variables for
$0<a\le b$. First decrease $a$ to $a_0$, then $b$ to $b_0$.
For this comparison only, set $H=(h+h')/2$, $D=(h'-h)/2$, $Z=2L$, $Y=2U$.
Thus $h=H-D$ and $h'=H+D$.
Use the plane sum with the sign of the potential, multiplied by $A$:
$$
F(s,z)=A\sum_{v_0\in P} V\left(\sqrt{|s+v_0|^2+z^2}\right)
=\sum_{k\in P^*} f_{|k|}(z)\cos(2\pi k\cdot s).
$$
Here the dual uses integral pairings. With $t=|k|>0$, $x=2\pi tz$,
$$
f_0(z)=\pi/(5z^{10})-\pi/z^4,\qquad
f_t(z)=2\pi\left[(\pi t/z)^5 K_5(x)/120-(\pi t/z)^2 K_2(x)\right].
$$
Indeed, apply Poisson summation to the Gaussian integral for $(|s|^2+z^2)^{-d-1}$:
the transform is $\pi\int_0^\infty y^{d-1}\exp(-z^2 y-\pi^2 t^2/y)\,dy/d!$.
Define
$$
P_d(x)=\sum_{j=0}^d \prod_{i=1}^j\frac{4d^2-(2i-1)^2}{8ix},\qquad
W(t,z)=\pi^3(t/z)^2(tz)^{-1/2}e^{-x}.
$$
Then $K_d(x)/[\sqrt{\pi/(2x)}e^{-x}]\le P_d(x)$, with a lower bound obtained by deleting the final term.
Indeed the standard integral for $K_d$ (DLMF 10.32.8, substituting $1+y/x$ for the integration variable)
expresses that ratio as the average of $(1+y/(2x))^{d-1/2}$ against $e^{-y}y^{d-1/2}\,dy/\Gamma(d+1/2)$.
Taylor's formula through degrees $d$ and $d-1$ gives the bounds, including the remainder signs for every $y\ge0$.
For $j=0,1,2$ put
$$
B_j(t,z)=W(t,z)(2\pi t)^j (\pi t/z)^3 P_{5+j}(x)/120,\qquad
M_j(t,z)=B_j(t,z)+W(t,z)(2\pi t)^j P_{2+j}(x).
$$
Thus $|f_t^{(j)}|\le M_j$ and $f_t^{(j)}\le B_j$ for $j=0,2$ (the absolute bound also holds for $j=1$).
In fact differentiating $z^{-d}K_d(2\pi tz)$ gives $-2\pi t z^{-d}K_{d+1}(x)$;
its second derivative is $(2\pi t)^2z^{-d}(K_{d+2}(x)-K_{d+1}(x)/x)$, positive by the recurrence.
All majorants decrease in $t,z$ for $x>7$: the largest power of $t$ is $13/2$.
These estimates justify absolute summation and differentiation on the ranges used below.

Write $k=i u^*+j v^*$ and $l=\max(|i|,|j|)$. Then $t\ge lr$ by pairing with $u,v$.
The two basis frequencies have lengths $t_1=\sqrt b/A$, $t_2=\sqrt a/A$; the other four in shell $l=1$ have $t\ge t_1$ by reduction.
Let $\alpha=2\pi k\cdot p$, $\beta=2\pi k\cdot q$, $\gamma=\alpha+\beta$, $S_k=1-\cos\gamma$; write $S_1,S_2$ for the basis values.
Set $S=W(t_1,2H)S_1+W(t_2,2H)S_2$, so $S\ge W(R,2H)(S_1+S_2)$.
For each shell,
$$
\sum S_k\le C_l(S_1+S_2),\qquad C_l=\sum i^2=(16l^3+2l)/3.
$$
This follows by pairing signs ($1-\cos x\cos y\le 1-\cos x+1-\cos y$) and $1-\cos(ix)\le i^2(1-\cos x)$.
For the four diagonals of the first shell alone the constant is $4$.
All frequencies include both signs. In particular the second shell costs
$C_2=44$: summing $i^2$ gives $2\cdot5\cdot4=40$ from $|i|=2$, and
$2\cdot2\cdot1=4$ from $|i|=1, |j|=2$. The checker also enumerates these
indices directly.

Compute $A$ times the energy difference by summing upward layer interactions averaged over the two starting sites.
The same-plane and first-layer terms cancel. For even $n=2m\ge2$ the difference is
$$
F(m(p+q),nH)-F(0,nH)+F(0,nH)-[F(0,nh)+F(0,nh')]/2.
$$
Put $K=\pi(20-22/Z^6)/Z^6-\sum_{l\ge1}8l B_2(lr,Z)>0$ (checked below).
For $z\ge Z$, $F_{zz}(0,z)\le -K(Z/z)^6$ by the formula for $f_0''$ and decrease of $z^6 B_2(t,z)$.
Thus all second differences contribute nonnegatively, and $n=2$ alone gives at least $2K(Z/Y)^6 D^2$.
The horizontal difference is $-\sum_{k\ne0}f_t(nH)(1-\cos(m\gamma))$.

For $n=2$ and $t\in[x_0,y_0]$, $z\in[Z,Y]$, we have $f_t(z)/W(t,z)\le e(x_0,y_0)$ where
$$
e(x_0,y_0)=(\pi y_0/Z)^3 P_5(2\pi x_0 Z)/120-1-15/(16\pi y_0 Y).
$$
On each indicated interval take 256 equal cells $[x_0,y_0]$.
Let $\mu$ be a lower bound for $\min(-e)$ on the cells of $[r,R]$, checked positive.
Let $w=W(R,Z)$, and $J(a_0,b_0)$ be the maximum of $W(x_0,Z)e(x_0,y_0)/w$ over cells of $[a_0,b_0]$.
Set $a_2=\max(J(2r,3r),B_0(3r,Z)/w)$ and $a_1=\max(J(R,2r),a_2)$.
These bound $\max(0,f_t(z))/W(R,z)$ respectively for $t\ge2r$ and $t\ge R$, since $W(x_0,z)/W(R,z)$ decreases in $z$ for $x_0\ge R$.
Larger arguments $t\ge3r$ use monotonicity of $B_0$ in $t$ and the same ratio estimate.
Hence the $n=2$ horizontal contribution is at least $T S$ with
$$
T=2\mu-4a_1-44a_2-\sum_{l\ge3} C_l B_0(lr,Z)/w.
$$
For even $n\ge4$ the horizontal loss is at most $S\sum_l C_l(n/2)^2 B_0(lr,nL)/w$,
since $n l r\ge 2R$ implies $B_0(lr,nH)/W(R,2H)$ is decreasing in $H$.

For odd $n=2m+1\ge3$, the two actual heights are $2mH+h=nH-D$
and $2mH+h'=nH+D$, in that order. In the comparison crystals the
heights are $nh=nH-nD$ and $nh'=nH+nD$. The frequency contribution is
$$
\tfrac12\left[f_t(nH-D)\cos(\alpha+m\gamma)+f_t(nH+D)\cos(\beta+m\gamma)
-f_t(nH-nD)\cos\alpha-f_t(nH+nD)\cos\beta\right].
$$
The zero mode is nonnegative by concavity. For $t>0$ expand in $D$ at zero.
With $y=\gamma/2$, $d=(\alpha-\beta)/2$, the value and derivative at zero are
$$
f_t(nH)\cos d\,[\cos(ny)-\cos y],\qquad
f_t'(nH)\sin d\,[\sin(ny)-n\sin y].
$$
The constant term has magnitude at most $m(m+1) S_k M_0(t,nH)$,
by $|\cos(ny)-\cos y|=2|\sin((m+1)y)\sin(my)|$.
The linear term has magnitude at most $4m|D\sin y|M_1(t,nH)$,
since $\sin(ny)-n\sin y=-4\sin y\sum_{j=1}^m\sin^2(jy)$.
With $s=1/40$, $4m|D\sin y|\le (n-1)(D^2/s+sS_k/2)$.
Taylor's remaining error is at most $(n^2+1)D^2 M_2(t,nL)/2$.
Thus the vertical loss coefficient for $D^2$ at this $n$ is at most
$$
\sum_{l\ge1}8l[(n^2+1)M_2(lr,nL)/2+(n-1)M_1(lr,nL)/s].
$$
The horizontal loss coefficient for $S$ is at most
$$
\sum_{l\ge1} C_l[(n^2-1)G_0/4+s(n-1)G_1/2].
$$
For $l\ge2$, $G_j=M_j(lr,nL)/w$ by the decreasing ratio as for even $n$.
For $l=1$ use
$$
G_j=(2/n)^{5/2}e^{-2\pi r(n-2)L}(2\pi R)^j
[P_{2+j}(2\pi rnL)+(\pi R/(nL))^3 P_{5+j}(2\pi rnL)/120].
$$
Indeed this bounds $M_j(t_i,nH)/W(t_i,2H)$ for either basis frequency, by cancellation.
The diagonal frequencies use $t\ge t_1$, hence the same estimate relative to $W(t_1,2H)$.
Together the basis pairs cost weight $2$ and diagonals $4$, exactly $C_1=6$.

Finally `verify_split()` bounds all positive cost sums by the following geometric rules.
For $l\ge3$ the shell summands have successive ratio at most $(4/3)^{10}e^{-2\pi rZ}<1/40$
(the growth powers are at most $3+13/2$); use the $l=3$ summand times $103/100$ for this entire tail.
For $n\ge3$ within one parity the ratio for step two is at most $4e^{-2\pi rZ}<1/210$ by the displayed powers and exponential factors.
Use just the $n=3,4$ costs each times $201/200$ for their respective parities.
Subtracting these costs from $T$ and $2K(Z/Y)^6$ gives lower bounds strictly above $4/100$ and $69/100$ respectively in all six slabs.
The area-scaled difference therefore dominates $(4S+69D^2)/100$, proving the comparison and the equality condition.

## Bounds for planes that are not adjacent

In this section and below, $H$ again denotes $h+h'$. Write

$$
D=ab-m^2=A^2,\qquad z=h^2,\qquad
S(L)=2\sum_{y\in P} (|y|^2+L^2)^{-3}.
$$

First record bounds valid at any positive height. By the same Gaussian
Poisson formula used in the two-gap comparison, the analogous sum with
any horizontal shift is at most $S(L)$, and

$$
 S(L)=\frac\pi{A L^4}\left(1+\sum_{k\in P^*\setminus\{0\}}
 f(2\pi L|k|)\right),\qquad f(x)=x^2K_2(x)/2.
$$

By the Taylor bound for $K_2$ proved there,

$$
 f(x)\le F(x)=\sqrt{\pi/8}\, e^{-x}x^{3/2}
 \left(1+\frac{15}{8x}+\frac{105}{128x^2}\right),
$$

where $F$ decreases for $x>3/2$. In dual shell $j$ of maximum absolute
index $j$, the $8j$ vectors have length at least $j/\sqrt b$. For
$x=2\pi L/\sqrt b\ge3$, the shell sum starting at $j_0\ge1$ is bounded by

$$
 \frac{8j_0 F(j_0 x)}{1-6e^{-x}},
$$

since successive majorants have ratio at most $2^{5/2}e^{-x}$.
These estimates are also useful when one of the gaps is small.

### A separable majorant

We now assume **both gaps are at least $0.54$**. Put $T=120^{1/3}$ and

$$
 w_+(x)=\int_0^T (t^2-t^5/120)e^{-xt}\,dt,\qquad
 S_+(L)=\sum_{y\in P}w_+(|y|^2+L^2).
$$

The integral extended to infinity equals $w(x)$; the part removed is
nonpositive. Thus $w_+\ge w$. As a positive Gaussian mixture it gives a
plane sum maximized at horizontal shift zero. The important extra fact is
that $S_+(L)$ and $S(L)$ are **convex for $L\ge1.08$**. Indeed by Gaussian
Poisson summation, writing $\Theta(t)=\sum_{k\in P^*}e^{-\pi^2|k|^2/t}$,

$$
 S_+''(L)=\frac{2\pi}A\int_0^T (2L^2t-1)(t^2-t^5/120)e^{-L^2t}\Theta(t)\,dt.
$$

The integrals and derivatives are justified by absolute convergence;
$\Theta(t)$ is bounded at zero and $O(1+t)$ at infinity. In this integral
one may bound $\Theta(t)$ from below in the signed product by replacing
it by $\Theta(1/(2L^2))$, by monotonicity and the single sign change.
Extending the resulting integral to infinity only decreases it. Without
the theta factor this extended integral is $10L^{-6}-11L^{-12}>0$.
For $S$ use just $t^2$ and integrate to infinity in the first place.

For a single step define

$$
 B(p,h)=P_0+P_1(p,h)+S_+(2h)+\sum_{n\ge3} S(nh).
$$

The score is at most $[B(p,h)+B(q,h')]/2$. In fact replace each more distant
plane by its majorant at its actual height, $S_+$ for step count two,
$S$ thereafter. A height for step count $n$ is a convex combination of
$nh$ and $nh'$ with weights the fractions of the two types of steps. The
weights interchange between the starting layers. Thus the claim follows
by convexity. In particular $-E_B(p,h)\le B(p,h)$.

### Evaluation of the more distant part

To keep a useful amount of the repulsion, write

$$
 R(x)=x^6(2x^{-3}-w_+(x))
 =1+e^{-Tx}\left(2x^3\sum_{j=0}^2\frac{(Tx)^j}{j!}
                  -\sum_{j=0}^5\frac{(Tx)^j}{j!}\right).
$$

It is nonnegative and increasing: the difference in parentheses in the
first expression is the Laplace integral of $\min(t^5/120,t^2)$, and after
scaling $t=y/x$ the integrand for $R$ is
$e^{-y}\min(y^5/120,x^3 y^2)$. The checker `verify_constants` verifies
lower bounds for $1000R(1+i/20)$, $0\le i\le20$, using Arb:

```
633 670 706 738 768 795 819 841 861 879 895
908 921 932 941 949 956 963 968 973 977
```

Use $R_0(x)$ for the corresponding step lower bound on $x\ge1$, keeping
the last bound beyond 2. Starting from $\sum_{n\ge2} S(nh)$ one may
subtract the corrections $R(x)x^{-6}$ at $x=4z,4z+a,4z+b$ with
multiplicities $1,2,2$, using only $0,\pm u,\pm v$ in the $n=2$ plane.
We shall minorize each such correction by the tangent to $C x^{-6}$
with $C=R_0(x_{\min})$ fixed using the lower endpoint for that box.

The positive part $\sum_{n\ge2}S(nh)$ is bounded above by
$E/(\sqrt D\,z^2)$. To specify $E$, put $p_0=4\pi\sqrt{z/D}$,
$x=4\pi\sqrt{z/b}$, and let $J$ be the list $(a,b,c,2a+2b-c)$.
An admissible expression is

$$
 E=\frac\pi{16}\left(1.317173+2\sum_{j\in J}F(p_0\sqrt j)
 +\frac{16F(2x)}{1-6e^{-x}}+0.3181\frac{8F(3x/2)}{1-6e^{-3x/2}}\right).
$$

Indeed $16\sum_{n\ge2} n^{-4}=16(\pi^4/90-1)<1.317172$. For $n=2$ the
first dual shell is included explicitly, by the inverse planar Gram
matrix. For $n\ge3$ the error relative to each zero frequency is at most
the shell estimate at $3x/2$. Here $x>4$. In a box the code uses lower
bounds for the arguments of all decreasing functions, including
$2a+2b-c\ge a+b$. This makes $E$ constant on the box.

## Six-coordinate interval cover

The following three score bounds are verified together by the program
`global_source` in the checker. They concern an individual step satisfying
$0.54\le h\le1.35$, $a\le b\le 2$ with the stated reduction, and the
separation condition on the plane and across this step:

1. $B(p,h)<8.65$ everywhere;
2. $B(p,h)<8.611$ unless the step is local;
3. $B(p,h)<8.571$ if $h\notin[0.62,0.90]$.

Recall that we may arrange $p=su+tv$, $s,t\ge0$, $s+t\le1$. Use
$X=(a,b,c,d,e,f)$. Each of $d,e,f$ is at most $1.35^2+c<6$ by convexity
on this triangle. The initial box has lower endpoints $0.71875$ and
upper endpoints $(2,2,4,6,6,6)$. The lower bound also applies to $g$.
Throughout, a subscript $-$ or $+$ denotes a lower or upper endpoint.
Boxes are closed. The program intersects coordinate ranges using
$a\le b\le c\le a+b$ and
$|d-e|\le a$, $|d-f|\le b$, $|e-f|\le c$ (evaluate the differences
at triangle vertices). Write

$$
 G=\begin{pmatrix}a&m\\m&b\end{pmatrix},\qquad
 (x_1,x_2)^t=((a+d-e)/2,(b+d-f)/2)^t=G(s,t)^t.
$$

Further empty-box tests are the necessary conditions $x_i\ge0$,
$bx_1\ge mx_2$, $ax_2\ge mx_1$, $(b-m)x_1+(a-m)x_2\le D$, and the bound
on $g$. We use $D_- = D(a_-,b_-,c_-)$, $D_+ = D(a_+,b_+,c_+)$.
In the reduced region this determinant is increasing in every coordinate
by its partial derivatives $b-m,a-m,m$. The upper triple is reduced.
If $c_->a_-+b_-$, first replacing $c_-$ by $a_-+b_-$ gives a reduced
lower triple and only increases this proposed lower bound. All used
endpoint determinants are checked positive.

**Height.** For $r=1-s-t$ set

$$
 L_{s,t}(X)=rd+se+tf-rs a-rt b-st c.
$$

The height squared $z$ is the minimum of this expression on the simplex:
indeed with variable barycentric weights the expression is $h^2$ plus
the squared distance from $p$ to the point with these weights. It is
nonincreasing in the first three entries and nondecreasing in the last
three. Thus use the two opposite corners for bounds. The function `zmin`
checks the unrestricted minimum $d-x^tG^{-1}x$ when its argument is inside,
and otherwise the minima on edges, one-variable quadratics. If membership
is uncertain it uses the unrestricted minimum below and the edge minimum
above. Also impose $z\ge0.54^2$ (relaxed down to $0.29159999$).

For a sharper **affine** lower bound let $X_0$ be the box center, $w_i$
its radii (named `w` in the code), and $\delta X=X-X_0$. Use a subscript
zero for evaluation there, taking $y=(s_0,t_0)^t=G_0^{-1}x_0$ even
outside the simplex. With $L=L_{s_0,t_0}$, $z_0=L(X_0)$, one has

$$
 z=L(X)-\eta^tG^{-1}\eta,\qquad \eta=\delta x-\delta G\,y.
$$

In particular $L$ is an affine upper bound. Bound $|\eta_1|$ by
$p_1=|1/2-s_0-t_0/2|w_1+|t_0|(w_2+w_3)/2+(w_4+w_5)/2$ and similarly
$p_2$ by exchanging $a,b$ and $e,f$ and $s_0,t_0$. Thus the correction
is at most $(b_+p_1^2+a_+p_2^2+2m_+p_1p_2)/D_-$. Likewise, with
$J=\nabla D(X_0)$,

$$
 D\ge D_0+J\cdot\delta X-w_1w_2-(w_1+w_2+w_3)^2/4.
$$

**More distant planes.** Use either the constant upper bound from $D_-,z_-$
or (when $z_0>0.15$) the following consequence of $2AB\le A^2+B^2$:

$$
 \frac{E}{\sqrt D z^2}\le
 \frac{E}{2\sqrt{D_0} z_0^2}\left[\frac{D_0}{D}+\left(\frac{z_0}{z}\right)^4\right].
$$

Use endpoint secants of both decreasing convex functions on the right,
then the affine lower bounds just proved for their arguments. In the
negative correction terms use the stated tangent bounds with contact
at the greater of the box lower bound and the upper endpoint of the
center evaluation. Since the *negative* tangents have positive slope,
use $L(X)$ for an upper bound on $z$. Together this yields an affine
majorant for the entire more distant part.

**Plane and first step.** For lattice indices $(i,j)$ the squared norms
are the following linear forms in $X$:

$$
 \begin{aligned}
 Q&=i(i+j)a+j(i+j)b-ijc,\\
 Q'&=Q-ia-jb+(1-i-j)d+ie+jf.
 \end{aligned}
$$

Use $Q$ for one of each opposite pair of nonzero indices and $Q'$ for
all indices. Keep the seven terms with arguments $a,b,c,d,e,f,g$
separate. On the remainder use maximum absolute index through $N$, where
$N$ is $3,5,7,9$ for root-based depths $0$–$23$, $24$–$32$, $33$–$41$,
$42$ and up. In shell $n$, $Q\ge(3a/4)n^2$ and
$Q'\ge z+(3a/4)(n-1)^2$ by projecting off one basis vector, using
$s,t\in[0,1]$. Consequently by $w(y)\le2y^{-3}$ and integral comparison
the omitted score is at most

$$
 (3a_-/4)^{-3}\left(\frac2{N^4}+\frac{4(1+1/N)}{(N-1)^4}\right).
$$

For each retained form other than the seven, we either use its interval
lower bound $y$ (allowing the shell bounds), scoring at most
$w(\max(1,y))$, or use the endpoint secant for its full linear range when
the left endpoint exceeds $1.21$. This works because $w$ is convex above
$(7/4)^{1/3}$. All terms except the seven are now majorized by
$V_0+q\cdot\delta X$.

**The seven short terms and termination.** Let $g=\gamma\cdot X$ and
$g_0=\gamma\cdot X_0$. For any trial scalar $p$ (unrelated to the planar
shift), the score bound can now be taken as

$$
 V_0+\max_{y\in[g_-,g_+]}\{w(y)-p(y-g_0)\}
 +\sum_{i=1}^6\max_{y\in[X_{i,-},X_{i,+}]}
 \{w(y)+(q_i+p\gamma_i)(y-X_{i,0})\}.
$$

Indeed the added linear terms cancel pointwise. One may intersect the
range of $g$ with $g\ge0.71875$. The univariate upper bounds in `mx` use
endpoint values for the convex part above $1.206$, a tangent on the
concave part up to $1.205$, and $w(1.205)$ on the intervening strip,
using the full range of the linear term on that strip. For the convex part
starting inside the box the left endpoint is covered by the strip.
Bisection merely suggests a tangent point; no sign from this suggestion
is relied on. The contact is on the concave part. All trial scalars are
allowed, so the approximate derivative in `trial` need not be enclosed.

The threshold is $8.64999$ for a box proved local and $8.61099$ otherwise;
replace either by $8.57099$ unless the entire height interval is proved
inside $[0.62,0.90]$. The tests for membership are tightened slightly
inward (by $10^{-6}$ in the squared quantities), so decimal rounding is
harmless. Only a strict upper bound below the selected threshold permits
a score exclusion. Otherwise bisect at the midpoint in a coordinate of
largest weighted radius, using divisors $(1,1,1.65,1.2,1.2,1.2)$.
Both children are visited. The program aborts if it cannot finish within
its explicit node, depth and grid limits. It completes with 835037 nodes,
374566 score exclusions and maximum depth 53. Every leaf not counted as
a score exclusion fails a necessary geometric condition.

### Arithmetic for this cover

Here is the arithmetic convention for `global_source`. Use IEEE binary64
basic operations including square root, round-to-nearest, gradual underflow,
no contraction or fast-math transformations. `up` takes one representable
step towards positive infinity (including from either zero); `dn` is its
negative reflection. The step routine rejects nonfinite inputs. Thus
after each rounded operation we have inclusive endpoint bounds. `I` implements outward interval arithmetic, multiplication
using all four products for general intervals. In `decay_bound` no library
exponential is used: the upper bound is $(1+x/65536)^{-65536}$ computed
with 16 upper-rounded squarings. Square roots are applied only to positive
bounds. Constants for $\pi$ and $16\sum_{n\ge2} n^{-4}$ include decimal
slack, verified with the other constants. The nearest binary64 values
of $1.317173$ and $0.3181$ are larger than $16\sum_{n\ge2} n^{-4}$
and $16\sum_{n\ge3} n^{-4}$ by more than $9\cdot10^{-7}$ and $0.0009$,
respectively. Thus the same estimate holds with the binary constants.

For clarity, some operations do not require interval types:

* Dyadic endpoints start on the grid of denominator 32. Intersections use
  integer linear forms. Before each subdivision the new endpoint is
  checked to be on the grid of denominator $2^{30}$. Centers and radii
  therefore have denominator at most $2^{31}$. Sums, differences and
  halves used for the linear constraints, centers and radii are exact,
  as are `dot` and `rad` with the integer forms, $v\pm r_0$ there and
  the endpoint-minus-center differences in `mx`. Even allowing denominator
  $2^{34}$, all such linear partial sums have magnitude below $2^{14}$
  (indices through nine, coefficients of magnitude at most 171, coordinates
  at most six). Thus all numerators fit the 53-bit precision.
* Pointwise lower or upper operations outside `I` on inexact products
  are explicitly stepped outwards (`up` or `dn`). The threshold and
  domain tests use slack as noted above. The concavity cuts and constant
  strip bound refer to the *same binary numbers* in all three cases;
  $(7/4)^{1/3}$ lies strictly between them. Branch ordering, choice between
  two valid majorants, and guesses for slopes or tangent points are not
  proof tests. Interval bounds are used at those chosen points.

The finite ranges also give wide margins to overflow. In particular a
positive endpoint determinant from integer-grid inputs has exact value
at least $2^{-64}$; the interval lower endpoint must pass a strict
positivity check. More directly the endpoint determinants are bounded
away from zero here: the upper triple is reduced, and the lower one has
$c_- - a_- - b_-\le 2-0.71875$ by tightening. Even the latter determinant
is thus greater than $0.1$ when $c_->a_-+b_-$. A center Gram matrix is
the average of two such positive matrices. The other denominators in
actual score calculations use $z_-$ above $0.29$, a checked center
cutoff, distances above $0.7$, positive secant widths at least $2^{-31}$,
or the explicit positive Fourier arguments and geometric denominators.

## Exclusion of the smaller gaps

Here we certify $-\mathcal E<8.611$ for $0\le h\le0.54$, $h\le h'\le1.30$,
$a\le b\le2$, using the established separation $r^2\ge0.72$. Denote the
plane by $P=\mathbb Zu+\mathbb Zv$, $m=u\cdot v\in[0,a/2]$,
$A_P=\sqrt{ab-m^2}$, $H=h+h'$. Write $p,q$ for the two successive
horizontal steps, so the period has horizontal step $p+q$. Define

$$
 C(z,L)=\sum_{y\in P} w(|y-z|^2+L^2),\qquad
 C_0=\sum_{0\ne y\in P}w(|y|^2),\qquad w(s)=2s^{-3}-s^{-6}.
$$

The first terms of $-2\mathcal E$ are
$C_0+C(p,h)+C(q,h')+2C(p+q,H)$. The remaining layers have heights
$nH+h,nH+h'$ for $n\ge1$, and $nH$ twice for $n\ge2$; the signs of the
horizontal steps do not matter. This counting also works at $h=0$.

**Geometry.** A covering radius bound for $P$ is $\sqrt\rho$, with

$$
 \rho=\frac{ab(a+b-2m)}{4(ab-m^2)}\le\frac{a+b}{4}\le\frac b2.
$$

Indeed split a fundamental parallelogram into triangles congruent to
$0,u,v$; their circumradius is $\sqrt\rho$. The mean squared distance to
the vertices, weighted by the barycentric coordinates, is $\rho$ minus
the squared distance to the circumcenter. The formula increases in $a,b$
and decreases in $m$ on the reduced domain: the $a$ derivative has the
sign of $(a-m)(b(a+m)-2m^2)$, and the $m$ derivative has the sign of
$-(a-m)(b-m)$. Thus $h^2+\rho\ge0.72$ and $H^2\ge b-\rho\ge b/2$, since
all representatives of $(p+q,H)$ have squared length at least $b$.

For each step separately take a representative $z=xu+yv$ with
$x,y\in[0,1]$, and put $s_z=|z-(u+v)/2|^2$. Inverting a representative
about the center does not change $C$ or $s_z$, so $x+y\le1$ suffices.
We need not optimize jointly over $p,q$: at least one of them must have

$$
 4s_z\ge D=\max(0,b-H^2).
$$

In fact, before either inversion, the sum of the two deviations from the
center represents $p+q$ modulo $P$. Its squared length is at least $D$.
This retains a constraint which would be lost by maximizing both layer
sums entirely independently.

**Interval algorithm (`verify_small`).** Use closed boxes in $(a,b,m,h,h')$
starting with $[0.72,2]^2\times[0,1]\times[0,0.54]\times[0,1.30]$, rounded
outwards to units of $1/U$, $U=4096$. In the embedded integer code the
endpoints are `a,A; b,B; m,t; h,j; k,l`. Intersect with the ordering and
reduction constraints as in `go`, and reject empty intervals and violations
of the two necessary height inequalities using an upper endpoint for $\rho$.
Use a lower endpoint for $H$ from these inequalities and $H=h+h'$, a lower
endpoint for $D$ using the upper bound on $h+h'$, and bound $A_P$ below
using $A_P^2\ge3ab/4$ and $ab-m^2$. Binary search takes integer square roots
rounded down. Scores are rounded **up** in units $2^{-22}$ using the exact
rational expression for $w$ (`WT`; negative integer division truncates
toward zero). For an interval of squares take its point nearest $1$;
clipping a lower endpoint down to $128$ if larger only raises the bound.

* `flat` sums over $[-5,5]^2$ except zero by opposite pairs, bounding
  $ai^2+bj^2+2mij$ by its linear extrema. `cross` uses $[-5,6]^2$.
  For either set the omitted score is at most $12/(a^3 5^4)$ (`rest`):
  expanding the index set one unit at a time, shell $n>5$ has at most
  $8n+4$ terms and each squared distance is at least $3an^2/4$. This
  follows by projecting off one basis vector, since at least one absolute
  coordinate difference is $\ge n$. Use $w(d)\le2d^{-3}$ and
  $\sum_{n>5}n^{-5}\le 1/(4\cdot5^4)$.
* In `cross` the squared distance to index $(i,j)$ is
  $L^2+aX^2+bY^2+2mXY$, $X=x-i,Y=y-j$. The sign of $XY$ is fixed on
  the unit square. For a lower bound take the lower $a,b$ and the appropriate
  endpoint $r$ of $m$, and bound the three squares in
  $(a-r)X^2+(b-r)Y^2+r(X+Y)^2$ separately below. This runs only when the
  upper $m$ is at most the lower $a$ and the latter is at most the
  lower $b$, so all coefficients are nonnegative.
  Also impose the lower bound `d`, namely $0.72$ for $p,q$ and $b$ for
  $p+q$, rounded down. For the four corners $i,j\in\{0,1\}$ take upper
  endpoints as well (termwise maxima, opposite choice of $r$); an upper
  endpoint below `d` rejects the shift box. Elsewhere use just the lower
  bound, thus bounding the score by $1$ if this bound is below $1$.
* For the four corners there is an additional upper bound from concavity
  of $w(\min(1,d))$ in $d>0$ (differentiate on $d<1$). The two opposite
  pairs have mean squared distances $L^2+(a+b)/4+s_z\pm m/2$. Bound
  each mean above and apply this concave nondecreasing cap twice per pair.
  This extra test is used for `d == M`. If the smaller mean's upper
  bound is below `M`, reject the shift square: both terms of that pair
  are required to have squared distance at least `M` in grid units.
  Here and in the test against $D$, $s_z$ is bounded above termwise using
  absolute coordinate differences from $1/2$ and upper Gram entries.
* `solve` quarters the shift square recursively, in units $1/256$. Children
  whose lower corner has coordinate sum $\ge1$ need not be included: the
  others cover the open half and their closures cover its boundary. At
  outer tree depth $j_0$ the shift depth is $r=\min(7,3+\lfloor j_0/10\rfloor)$
  for $p,q$ and $\max(2,\min(4,r-2))$ for $p+q$. The inner $[-2,3]^2$
  sum uses this subdivision; `outer` adds the other terms bounded over the
  full shift square. Keep maxima `base` both unrestricted and subject to
  $4s_z\ge D$ (use $D=0$ for the period). A square cannot increase either
  relevant maximum if its bound is no larger than both current values;
  this pruning can also use the $[-1,2]^2$ sum plus the remaining ring
  bounded over the full square (`far`). Sentinels $-100,-50,-30$ detect
  empty or uninitialized cases: the only potentially negative bounds come
  from four corners and each is $>-2$. Add the two adjacent bounds taking
  the larger of the two ways of requiring one step to pass the $D$ test.

**Other layers.** In `tail`, $R(L)$ bounds a layer by the planar Fourier
estimate for the attractive part. Specifically the prefactor multiplying
$1/(A_PL^4)$ is tabulated by Arb rounded up in units $10^{-5}$:

$$
 \pi\left(1+\frac{8 f(x)}{1-6e^{-x}}\right),\quad
 f(x)=e^{-x}\sqrt{\pi/8}\,x^{3/2}
 \left(1+\frac{15}{8x}+\frac{105}{128x^2}\right).
$$

Take $x=2\pi\sqrt{i/32}$ for the floor of $32L^2/b$ computed with lower
height and upper $b$, clamped to $16\le i\le256$. This rounds $x$ down
since $L\ge H\ge\sqrt{b/2}$, and the prefactor is decreasing there.
Include $nH+h,nH+h'$ up to $n=5$ and $nH$ twice through $n=6$. Add
$10R(6H)$: two remaining terms for $n=6$ cost at most $2R(6H)$ and
$4\sum_{n>6}(6/n)^4\le8$ by integration.

Reject if the total is strictly below $17.222$; otherwise bisect a widest
interval (double weights on the last three), using both closed halves.
Unresolved depth or failure to split is fatal. The checker uses signed
128-bit intermediates for score products (table cubes $\le2^{57}$,
squares of cubes $\le2^{114}$, scaled numerators $<2^{117}$; Fourier
fractions have numerator and denominator $<2^{106}$). The tail and total
accumulate in signed 64 bits. In 32-bit parts, height integers are at most
$6(2212+5325)=45222$, Gram entries $\le8192$, corner coordinate integers
$\le256$ in magnitude and their products with Gram entries are widened
before summing where necessary. Other coordinate squares in `sum` use
magnitudes $\le1536$ with 64-bit products. Each finite plane has at most
144 retained scores, each in $[-2,1]$, and `rest` below $1$; even two
such upper bounds added or a bound doubled fit a signed 32-bit integer
(only corner terms in shifted sums can have negative bounds).
The small-gap check finishes with 432229 outer nodes and 115422916
shift nodes. This includes the boundary $h=0$.

## Conclusion

Choose the triangular stationary point from the ABAB support proof and
write its energy as $E_*$. Consider any crystal with $\mathcal E<-8.6110$.
The separation, compactness and small-gap exclusions give the hypotheses
of the six-coordinate cover. Both single-step bounds apply.

If either height is outside $[0.62,0.90]$, the average of the two score
bounds is below $(8.571+8.65)/2=8.6105$, impossible. If neither step is
local the average is below $8.611$, also impossible. At least one step
is therefore local, and in particular $0.855\le a\le b\le1.032$ for the
common plane. We can use the **sharp** two-gap comparison now, obtaining

$$
 \mathcal E\ \ge\ \tfrac12(E_B(p,h)+E_B(q,h'))\ \ge\ \min(E_*,-8.6110).
$$

For the second inequality, each local step has the ABAB support, with
the square reference strictly above $-8.6110$. For any nonlocal step
use $-E_B\le B<8.611$. This argument does not require that both steps
are local before applying the two-gap comparison.

Applying this result to the ideal, scale-optimized HCP trial from the local
section shows that $E_*<-8.6110$ as well. Thus all two-site crystals have
energy at least $E_*$.

Equality forces $h=h'$ and $p+q\in P$, so the crystal itself is ABAB.
Its steps must attain the triangular support, whose equality conditions
fix the entire structure up to a rigid motion. In particular we have
proved the lower bound $E_*$ for the whole two-site class. As the chosen
reference belongs to the HCP family within that class, it follows that
$E_*=e_{\rm HCP}$. No restriction on the original scale, shift, cell
shape or axial ratio was imposed. The argument uses the two-site
hypothesis essentially and gives no lower bound of this strength for
arbitrary finite configurations.
