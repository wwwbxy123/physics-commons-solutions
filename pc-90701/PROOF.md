# Baxter–Kelland polarization: spectral-parameter independence and a low-temperature product theorem

**Partial solution to PC-90701** ([problem #5696](https://github.com/OpenRSI-Foundation/physics-commons/issues/5696)).

**Additional field results.** See `FIELD.md`, Theorems A and B. The staggered-field definition has both limits and is independent of $u$ throughout the principal regime. For every family meeting (1), the field definition gives (2) for **all** $u$ in that family. The unrestricted positivity and product claims remain open here. `PRESSURE.md` proves the needed zero-field pressure equality at one real parameter, adapting material from the companion PC-90717 solution.

## 1. Fixed-boundary result and idea

**Theorem.** Suppose $a,b,c,d>0$ and

$$
\frac{a+b+d}{c}<\frac1{48}.
\tag{1}
$$

In the fixed-boundary squares of PC-90701, the limit of the expected staggered arrow on the specified horizontal edge exists. With exactly the nomes of that problem, it is

$$
P_0=\prod_{m\ge1}\left(\frac{1+q^m}{1-q^m}\frac{1-x^{2m}}{1+x^{2m}}\right)^2
=\frac{k_1'I_1}{k'I}.
\tag{2}
$$

The same limit holds on any fixed vertical or horizontal edge. In particular it is strictly positive and, within (1), independent of the spectral parameter $u$ at fixed $k,\lambda$.

This is an open region of three independent normalized weights, **not** a proof throughout $c>a+b+d$. It includes weights off the decoupled Ising surface $ab=cd$; for example $a=b=d=c/200$. We do not claim the full milestones or the critical asymptotic.

The starting point is the dislocation method of Jimbo, Miwa and Nakayashiki [J]. We need only two open ends. We work with the **ratio** of the signed and unsigned partition functions on the same cut lattice. This avoids normalizing partition functions on different infinite graphs. A convergent expansion in relative spin patterns controls those ratios, including when remote extra tensors are present. The rotation of a ray is proved by a finite tensor identity in a region where **both** networks have small weights. Two such regions are connected by holomorphy in a chart with perpendicular rays. Reflections then determine the ratio, up to a constant fixed by sign parity. No assertion about a corner-transfer spectrum, a $Q$-operator or an infinite-dimensional trace is needed.

### 1.1. Staggering and the local tensor

At site $(i,j)$ the reference values in the order $(L,R,D,U)$ are $(-1)^{i+j}(+,-,-,+)$. Multiplying each edge by its reference value gives the spins $\varepsilon_e$ of the question, with all boundary spins $+$ and even parity still required. Put $A=a/c$, $B=b/c$, $D=d/c$. Dividing all vertex weights by $c$, their values at the four patterns up to simultaneous reversal are

$$
(+,+,+,+):1,\qquad (+,+,-,-):D,\qquad (+,-,-,+):A,\qquad (+,-,+,-):B.
\tag{3}
$$

All other patterns have weight zero. With inputs west and south, outputs east and north, in basis $(++,+-,-+,--)$ the tensor is

$$
R=\begin{pmatrix}1&0&0&B\\0&D&A&0\\0&A&D&0\\B&0&0&1\end{pmatrix}.
\tag{4}
$$

Thus no sublattice signs remain, even at the boundary. Interchanging the axes (interchanging both inputs and both outputs) leaves (4) unchanged. A physical quarter-turn exchanges $A,B$ and fixes $1,D$; the same exchange occurs on reversing just one line's input/output convention.

## 2. Analytic control of the networks

### 2.1. Geometry

Use a square grid with boundary half-edges (called stubs), fixed to $+$. We will also use the following grids with two open stubs at their center, not fixed to $+$. An ordinary grid vertex always has four ports, with (3), possibly varying from vertex to vertex.

* Start with four $L\times L$ quadrants: coordinates $(i,j)$ with $1\le |i|,|j|\le L$. Consecutive vertices on every row and column are joined, skipping the missing coordinate zero. Thus the central face is a square before insertions. Ports on the outside are boundary stubs.
* A north ray $N$ inserts a column in the gap between the two upper quadrants. Each of the $L$ horizontal bonds across that gap is subdivided by the column, whose successive vertices are joined vertically. Its top port is an outside stub, its bottom port is an open central stub. A second $N$ inserts a second such column alongside it. Other rays $W,S$ are defined by rotation. We use the three lists $NN$ (left to right), $WN$ (west, north), $SN$ (south, north). At a corner with perpendicular rays **there is no vertex at the center**. The two open stubs lie inside the central face and do not connect. In $SN$ one can glue them, making one ordinary vertical edge. Indeed their spins must coincide, as is seen by multiplying the vertex parities and using the outside spins.
* Two harmless variations will be used. (i) A connector can be attached across two consecutive stubs at the outer edge, allowing their joint value to be $++$ or $--$ with weights $1,w$. Model it as one more vertex with the other two ports fixed to $+$, with constant pattern weight $1$, and with just the one relevant nonconstant pattern of weight $w$, zero for the other two. (ii) At the northwest quadrant we may extend a bordering north ray around the top-left bend, along the **outer top** of this quadrant to the west, adding one vertex at each of its $L$ columns. Alternatively we may extend a bordering west ray up the **outer left** of the quadrant to the north, adding one vertex at each row. The turn between the last old and first new vertex is a single edge, not a vertex. All outward ports are still fixed to $+$. We also allow rotations of these constructions.

The signed partition function inserts the spin at a designated central stub (either one), or at a marked ordinary edge for the uncut grid. Write $H$ for signed divided by unsigned, so on a cut grid $H=(Z_{++}-Z_{--})/(Z_{++}+Z_{--})$ where $Z_{\sigma\sigma}$ fixes both open spins to $\sigma$. We use limits of these ratios, not of individual $Z$'s.

### 2.2. A local expansion

**Lemma 1.** On the ordinary square grid allow $|A|+|B|+|D|<1/48$ at every vertex. On all the auxiliary networks in Section 2.1 allow $|A|+|B|+|D|<1/384$ at every vertex (including $|w|<1/384$ at any connector). For a fixed central mark, the ratios $H$ have finite nonzero limits as the boundary tends to infinity and the local graph and weights stabilize. They are holomorphic in parameters on which the local weights depend holomorphically within these bounds. The limits depend only on the limiting marked network, in particular not on the indicated outer extensions or connectors. Local convergence of weights in place of eventual equality suffices. For real nonnegative weights the limits are positive.

*Proof.* Identify the far endpoints of all outside stubs with a single hub, keeping their cyclic order and prescribing spin $+$ there. The hub is not a grid site. The free central stubs end in leaves. For each site choose one of the four patterns (3) modulo reversal: this specifies all relative signs of incident edges. At the hub set all relative signs to $+$. Such a choice is realizable iff the product of the relative signs encountered around each face is $+1$, in which case its realization is unique. In detail, choose the representative incident signs at each site and multiply them all by one unknown spin at that site. Equality of the two values on each edge prescribes the product of its endpoint spins; set the hub spin to $+$. A spanning tree propagates the spins, and the remaining equations hold iff edge products multiply to $+1$ around every cycle. In a connected plane graph the face walks generate the cycle space over $\mathbb F_2$ (sum the faces inside a simple cycle, cancelling interior edges). This gives the stated test, also for parallel edges to the hub. The leaves impose no constraints. A central stub going out and back in a face walk contributes trivially.

Join sites in an auxiliary graph if they occur on a common face of this hub graph. Its maximum degree is bounded by $r=8$ for ordinary grids and by $r=64$ for the other grids. Here and below the outside of the drawing is viewed on the sphere, so the hub divides it into short wedges. For the ordinary grid the neighbors are among the eight side and corner neighbors: boundary wedges use only adjacent sites, or one corner site twice. For the auxiliary grids, ordinary faces are squares; the central boundary has four corner sites and the two ray sites, excluding leaf excursions. The outer strip adds squares and at its bend the face between the old last ray edge and the first strip edge has the last ray site, quadrant corner and first strip site. Consecutive outside stubs normally have incident sites one step apart or coincident; at a strip end the step can instead follow two sides around its end. A connector across two neighboring outside ports adds one site and subdivides the adjacent hub wedges. In particular each face contains at most 16 sites and each site sees at most four faces. These bounds also show that adjacency steps stay local: assign an extra column coordinate in $(-1,1)$ (distinct and ordered if two), and similarly for extra rows, with an outer extension one unit beyond the quadrant. Place a connector within one unit outward from the midpoint of its two neighboring sites. Each original edge other than a hub edge spans at most 3 in the maximum norm; a hub wedge has the short site-to-site walk just described, so an adjacency step spans at most 48. No adjacency through two distant parts of the hub is taken.

Call a site nonconstant if its chosen pattern is not the first one in (3). A polymer is a nonempty connected set of nonconstant sites in the auxiliary graph with specified patterns, passing the face tests when all other sites are constant. Since constant sites make no contribution to the tests, different components never appear in the same test. Thus realizations correspond bijectively to families of polymers with pairwise disjoint, nonadjacent supports. Their weights multiply. Moreover the spin at the mark is the product of its values $\chi(P)\in\{\pm1\}$ in each individual polymer $P$: relative signs multiply, and propagation from the hub is unique. Consequently the signed sum is a polymer partition function too, with a factor $\chi(P)$ in each activity.

Here are convergence details, included to give explicit constants and to handle complex parameters. Write $\eta=1/(2r)$, $\delta=1/(6r)$, and let $z$ multiply every nonconstant site weight. Each polymer activity may also have an independent multiplier of modulus at most one. For a set $X$ of allowed sites let $Z_X$ sum families supported in $X$. Uniformly for $|z|\le 33/32$,

$$
Z_X\ne0,\qquad \left|\frac{Z_X}{Z_{X\setminus\{v\}}}-1\right|\le\eta\quad(v\in X).
\tag{5}
$$

Induct on $|X|$, starting at $Z_\varnothing=1$. With $v$ occupied, specify its polymer $P$ and delete its closed neighborhood $N[P]$ from $X$. By the induction hypothesis,

$$
\left|\frac{Z_{X\setminus N[P]}}{Z_{X\setminus\{v\}}}\right|\le(1-\eta)^{-r|P|}.
$$

Indeed the union of the closed neighborhoods of a connected set of $m$ sites has at most $rm+1$ sites (add sites along a tree). Summing absolute pattern weights over a given support costs at most $(|z|\delta)^m$. The sum over connected supports containing $v$, with cost $p^m$ where $p=(33/32)\delta(1-\eta)^{-r}$, is at most $\eta$: encode a deterministic rooted spanning tree with one child slot per ordered neighbor, padding to $r$ slots. It decodes from the known root and graph, so the sum is bounded by the sum over rooted trees with these slots. The latter for height at most $j$ is $t_{j+1}=p(1+t_j)^r$, starting $t_0=0$, and

$$
p(1+\eta)^r/\eta=\frac{11}{32}\left(\frac{2r+1}{2r-1}\right)^r<1\qquad (r=8,64)
$$

by integer multiplication. This proves (5).

For a polymer giving $\chi(P)=-1$, every path from a marked edge to a fixed outside stub must meet its support, since otherwise the spin propagates unchanged along it. Use the two paths along a row through the first site of a vertical central stub, left and right (or rotate this prescription). For an ordinary marked edge use opposite continuations from its endpoints along its line. Each chosen path stays straight except possibly the last few boundary steps at an extension or connector. A connected support of size $m$ hitting both paths must therefore have a site among the first $200m$ sites on one of them, and be contained within maximum-norm distance $400m$ of the mark: its diameter is at most $48(m-1)$, and the two straight paths run in opposite directions with spacing one except for the at most two inserted sites and the end modifications. The sign of a fixed finite polymer is also determined locally by following one of these paths beyond the support, where the spin is $+$ in the single-polymer realization.

Interpolate each negative multiplier from $1$ to $-1$ linearly, keeping the others at $1$. The analytic logarithm of the ratio (chosen zero at $z=0$) is the integral of $Z_X'/Z_X$ along this interpolation, with $X$ all sites and prime the interpolation derivative. A term from a changed polymer of size $m$ is bounded in modulus by twice its absolute activity without multiplier times $(1-\eta)^{-rm-1}$, by (5) and the closed-neighborhood deletion formula. For $|z|\le 65/64$, the contribution of size $m$ is thus at most

$$
\frac{2}{1-\eta}\,(400m)\,\eta\,(65/66)^m,
$$

by the two-path bound and the rooted-tree estimate at radius $33/32$. The sum converges uniformly in $L$.

Finally the coefficient of $z^m$ in this logarithm is local. In the formal logarithm of $Z_X$, regarded first as a power series in separate activities, only monomials with connected incompatibility graph occur: if the distinct polymers split into two nonempty sublists with no cross incompatibility (regardless of internal incompatibilities), setting all other activities to zero makes the partition function factor, so its logarithm has no mixed term. In the log difference at least one polymer with $\chi=-1$ occurs. Total support size counting multiplicity is $m$, so by the diameter and two-path bounds the entire coefficient uses only a fixed neighborhood of radius at most $500m$ plus its incident faces. Thus each coefficient stabilizes, or converges under local convergence of weights. The uniform bound on $|z|\le65/64$ and Cauchy's estimate give a convergent limit at $z=1$, locally uniformly for holomorphic weight functions with fixed local data. Exponentiation proves the lemma, including positivity since the interpolation is real for real weights. $\square$

For the pure grids in the theorem the resulting function of $(A,B,D)$ is in particular holomorphic on $|A|+|B|+|D|<1/48$. The same proof allows the marked edge to move if the distance to every boundary tends to infinity; one simply centers the graph at the edge.

## 3. Elliptic coordinates and local identities

Let $I=K(k)$, $I'=K(\sqrt{1-k^2})$, and put

$$
P=\frac{\pi I'}{2I},\qquad \gamma=\frac{\pi\lambda}{2I},\qquad t=\frac{\pi u}{2I},\qquad q=e^{-2P},\qquad x=e^{-\gamma}.
$$

In this section $P$ denotes a half-period, not the polarization. Define

$$
E(z)=\sqrt{k}\,\mathrm{snh}(2Iz/\pi)=-i\frac{\theta_1(iz,q)}{\theta_4(iz,q)},\qquad
A(z)=\frac{E(\gamma-z)}{E(\gamma)},\quad B(z)=\frac{E(z)}{E(\gamma)},\quad D(z)=E(z)E(\gamma-z).
\tag{6}
$$

Use $R(z)$ for (4) with these entries. These are the normalized weights of the question at $z=t$. We use only standard Jacobi identities [D]. In particular,

$$
E(z)=q^{1/4}(e^z-e^{-z})\prod_{n\ge1}
\frac{(1-q^{2n}e^{2z})(1-q^{2n}e^{-2z})}{(1-q^{2n-1}e^{2z})(1-q^{2n-1}e^{-2z})}.
\tag{7}
$$

The product gives oddness, $E(z+i\pi)=-E(z)$, $E(z+P)=-1/E(z)$ (shift the factors by one power of $q$), and simple poles $P$ modulo $2P,i\pi$. Thus (6) is regular on $0<\Re z<\gamma<P$. Quarter-turn of the tensor gives $R(\gamma-z)$.

### 3.1. The real chart

For clarity the right side of (2) is real analytic on the entire positive principal simplex. To see the coordinates explicitly put $s(w)=\mathrm{snh}\,w$ for real $0\le w<I'$. It increases from $0$ to $+\infty$, by (7) and $s'(w)^2=(1+s(w)^2)(1+k^2s(w)^2)$ with $s'(0)=1$. Its inverse is the integral of $[(1+y^2)(1+k^2y^2)]^{-1/2}$ from $0$ to the argument. For weights given by (6) at $0<t<\gamma$, let $J=k s(\lambda)^2$, $C=s'(\lambda)$. The subtraction formula for $s(\lambda-u)$ gives

$$
A(1-J^2 B^2)+BC=s'(u),\qquad
(1-J^2B^2)A^2+2BCA+B^2-1=0.
\tag{8}
$$

Indeed square the first equation and cancel $1-J^2B^2$, extending by continuity across any zero. Since $D=JAB$ and $C^2=1+(k+k^{-1})J+J^2$, one has $C>1+J$. The weights satisfy $A+B+D<1$: equality would force $C=1+J$ by (8), while near $u=0$ the derivative of $A+B+D$ at zero is $(1+J-C)/s(\lambda)<0$.

Conversely given $A,B,D>0$ with $A+B+D<1$, set

$$
J=\frac{D}{AB},\qquad C=\frac{1+D^2-A^2-B^2}{2AB}>1+J,
\qquad k+k^{-1}=\frac{C^2-1-J^2}{J}>2.
\tag{9}
$$

Choose the unique root $0<k<1$, and invert $s(\lambda)=\sqrt{J/k}$ and $s(u)=B s(\lambda)$. The resulting $A$ agrees with the given one: both solve (8) in $(0,(1-B)/(1+JB))$, which contains exactly one root, since the quadratic is negative at zero and positive at the upper endpoint (there it vanishes for $C=1+J$). This also proves uniqueness. The functions involved are real analytic by the inverse integral, the defining integral for $K$, and local uniform convergence of the product (2) in $|q|,|x|<1$. The change of variables is therefore a real analytic homeomorphism of the open charts. The nome $e^{-\pi I'/I}$ ranges over $(0,1)$ strictly increasingly with $k$ by the positive-integrand formula for $K$ (with $K(0)=\pi/2$, $K(1^-)=\infty$).

### 3.2. Yang–Baxter identity

**Lemma 2.** As a meromorphic identity on three spin spaces,

$$
R_{12}(u)R_{13}(u+v)R_{23}(v)=R_{23}(v)R_{13}(u+v)R_{12}(u).
\tag{10}
$$

In (10) and hereafter the arguments of $R$ are scaled variables, not the unscaled $u$ in the problem.

*Proof.* First

$$
E(j+z)E(l+z)\big(1+E(j)E(l)E(z)E(j+l+z)\big)=E(j)E(l)+E(z)E(j+l+z).
\tag{11}
$$

For generic $j,l$, the difference is doubly periodic in $z$ with periods $2P,i\pi$. At the possible simple poles $P,P-j-l$ the coefficient $E(j+z)E(l+z)E(j)E(l)-1$ vanishes. At $P-j,P-l$ the parenthesis on the left vanishes. These assertions follow from $E(w+P)=-1/E(w)$ and oddness. Thus the difference is constant, zero at $z=0$, and continuation gives (11) in general.

Write $(a_1,b_1)=(A,B)(u)$, $(a_2,b_2)=(A,B)(u+v)$ and $(a_3,b_3)=(A,B)(v)$ temporarily. Set $J=E(\gamma)^2$, $h=1+J^2 b_1a_2b_3$. Applying (11) to the three choices of $z$ among $u,v,\gamma-u-v$, the other two being $j,l$, gives

$$
a_1 b_2 h=b_1a_2+b_3,\qquad b_2 a_3 h=b_1+a_2b_3,\qquad a_1a_3 h=b_1b_3+a_2.
\tag{12}
$$

Indeed every sum $j+l+z$ is $\gamma$, and one divides by $E(\gamma)^2$. For a direct matrix check abbreviate $(a_1,b_1,a_2,b_2,a_3,b_3)=(a,b,c,d,e,f)$ only in this paragraph. All factors preserve parity and commute with simultaneous reversal; they are symmetric, so the difference in (10) is skew. In the even basis $(+++, +--, -+-, --+)$ its six upper entries by rows from (4) are

$$
\begin{aligned}
&bc+f-adh,\quad -Jd\,[a(b+cf)-e(bc+f)],\quad deh-b-cf,\\
&Ja\,[e(bc+f)-d(bf+c)],\quad aeh-bf-c,\quad Je\,[a(b+cf)-d(bf+c)].
\end{aligned}
$$

Each vanishes by (12), proving (10). $\square$

### 3.3. A region for the deformations

Fix for now

$$
\gamma>100,\qquad P>\gamma+20,\qquad \mathcal S=\{z:20<\Re z<\gamma-20\}.
\tag{13}
$$

Throughout $\mathcal S$ we have $|A(z)|+|B(z)|+|D(z)|<1/384$. Here are loose bounds to verify this uniformly in imaginary parts. For $0\le\Re z\le\gamma$, the sum of the absolute deviations of all factors $1-q^j e^{\pm2z}$ ($j\ge1$) from $1$ is at most $2e^{-40}/(1-q)<1/4$. Since $|\log(1-w)|\le 2|w|$ for $|w|\le1/2$, the quotient of products in (7) has modulus between $1/2$ and $2$. Therefore $|E(z)|\le4q^{1/4}e^{\Re z}$ and $E(\gamma)\ge q^{1/4}e^\gamma/4$. Hence the three weights are bounded by $16e^{-\Re z}$, $16 e^{\Re z-\gamma}$ and $16 e^{\gamma-P}$, respectively, and $48e^{-20}<1/384$. For $|\Re z|\le1$ one also has $|B(z)|\le16 e^{1-\gamma}<1/384$ by oddness. This last estimate is for connectors; their other nonconstant patterns have zero weight.

## 4. Exchange and rotation without infinite normalization factors

Write $H_{NN}(u,v;t)$, $H_{WN}(w,v;t)$ and $H_{SN}(s,v;t)$ for the limits of Section 2, with all ordinary crossings at argument $t$ and each ray at the argument indicated, in list order. The arguments vary independently in $\mathcal S$. By Lemma 1 and (13), the functions are holomorphic and nonvanishing there. When all arguments are real the functions are positive. The following proofs only use finite identities and then the locality part of Lemma 1.

### 4.1. Two adjacent columns

Use $\Pi$ for permutation of two spins and $\check R(z)=\Pi R(z)$. Given adjacent vertical lines with parameters $p_1,p_2$ and a row with parameter $l$, assign $R(p_i-l)$ at each crossing. West-to-east row passage is $T(p_1,p_2;l)=R_{23}(p_2-l)R_{13}(p_1-l)$, with line spaces $1,2$ and row space $3$. Equation (10) gives

$$
T(p_1,p_2;l)\check R(p_1-p_2)=\check R(p_1-p_2)T(p_2,p_1;l).
\tag{14}
$$

The same identity holds across any consecutive stack of these rows: multiply (14) from bottom to top and then contract all untouched ports. The two columns must be whole across the stack, with no end in its interior. The analogous identity for adjacent rows follows by exchanging the axes, using that (4) commutes with $\Pi$ and viewing $p_i-l$ as $(-l)-(-p_i)$.

For two ordinary adjacent columns on the same side of the central gap, take the stack to be the entire height. Contract bottom and top with $++$. On each side exactly one end now has a connector: $\check R(z)|++\rangle=|++\rangle+B(z)|--\rangle$, with the same formula for the covector. For $|\Re z|<1$ the connector is allowed by Section 3.3. Leave the central spins open, or sum them with the mark. Thus the two finite partition functions with respective connectors are identical both signed and unsigned. Dividing and passing to the limit proves invariance under the adjacent interchange **without** connectors. This works for a nonconstant list of parameters provided the physical crossing arguments stay in $\mathcal S$. The same applies to two ordinary rows on the same side of the central gap.

For the two $N$ rays themselves the stack instead starts at the two central ends. Contracting the top with $++$, (14) acts on the central spin pair on the left side, while on the right side it makes the top connector of the interchanged network. On the span of $++$ and $--$, the matrix $\check R(z)$ has diagonal entries $1$ and off-diagonal entries $B(z)$. The unsigned sum is thus multiplied by $1+B(z)$ on the left and the signed sum by $1-B(z)$. There are no other central spins in this identity. Consequently

$$
H_{NN}(v,u;t)=\frac{1-B(u-v)}{1+B(u-v)}H_{NN}(u,v;t)\qquad (|\Re(u-v)|<1).
\tag{15}
$$

The restriction in (15) will suffice. The possibly large entries $A(u-v)$ and $D(u-v)$ never enter any external connector or the central two-spin block.

### 4.2. Only differences matter for parallel rays

In $NN$ and $SN$, assign all ordinary columns $p=t$, ordinary rows $l=0$, and vertical rays their listed arguments as column parameters. Two changes leave the limiting ratio invariant:

1. Move all ordinary column parameters from $t$ to $t+\epsilon$, leaving the ray parameters unchanged.
2. Move all row parameters from $0$ to $-\epsilon$, thus shifting all crossing arguments, including the ray arguments, by $\epsilon$.

Here $\epsilon$ is any sufficiently small complex increment so that all crossings remain in $\mathcal S$ and $|\Re\epsilon|<1$. For each change, first change finitely many parallel lines. On each side of the gap they may be moved arbitrarily far out by finitely many exchanges of changed and unchanged neighbors, each already proved for infinite-volume ratios. The moved configurations converge locally to the unmodified one. Lemma 1 therefore proves invariance under the finite change. Take increasing finite sets of changed lines to obtain the uniform change, again by locality. At no point do we exchange a whole line with a half line, nor do we cross the central gap. In particular the horizontal changes can be made separately in the upper and lower half-planes even when their row lengths differ.

It follows that for $d_0=\gamma-40$ there are nonvanishing holomorphic functions $F,G$ on $|\Re\delta|<d_0$ such that

$$
H_{NN}(u,v;t)=F(u-v),\qquad H_{SN}(s,v;t)=G(s-v).
\tag{16}
$$

Indeed the two changes give zero derivatives along the kernel of the difference map, and each fiber of that map in $\mathcal S^3$ is convex; holomorphy follows using local affine sections. A half-turn exchanges $S,N$ and preserves (3), so $G(-\delta)=G(\delta)$. Moreover,

$$
F(\delta+i\pi)=1/F(\delta).
\tag{17}
$$

In fact adding $i\pi$ to the first ray's argument negates $A,B$ and leaves $D$ unchanged. By (3) this inserts the product of the north and south spins at each vertex of that ray, telescoping to its open spin since the outer spin is $+$. It therefore interchanges the two partition sums defining the ratio, even in finite volume.

### 4.3. A corner move

For $t,u,u-t,v\in\mathcal S$ we claim

$$
H_{NN}(u,v;t)=H_{WN}(\gamma+t-u,v;t).
\tag{18}
$$

Here is a finite construction proving it. Use the entire northwest quadrant of $L$ rows (direction east, spaces $1$) and $L$ columns (direction north, spaces $3$). Give the extra strand (space $2$) direction north when vertical and west when horizontal. Its initial spin is an open central spin, and its final spin at the remote end is fixed to $+$. Use the two routes

* north up the **right** side of this quadrant, then west above its **top** side;
* west along its **bottom** side, then north outside its **left** side.

On the first route its inner vertical part is the leftmost north ray. On the second route its inner horizontal part is a west ray. The other north ray, with parameter $v$, borders the northeast quadrant and is untouched. On either route the outside part is exactly the extension described in Section 2.1. A vertical passage of strand 2 through a row has matrix $R_{12}(u)$, and a horizontal passage through a column has matrix $R_{32}(u-t)$ in the directed spaces. Since it goes west instead of east, this latter matrix, read as a physical vertex with inputs west and south, has argument $\gamma-(u-t)$. For example its all-equal entry stays $1$, straight mixed entry stays $D$, and the two turning entries exchange. The interior crossing is $R_{13}(t)$.

Pushing the strand over one crossing is exactly

$$
R_{32}(u-t)R_{12}(u)R_{13}(t)
=R_{13}(t)R_{12}(u)R_{32}(u-t),
\tag{19}
$$

which is (10) in order $3,1,2$, since $R_{31}=R_{13}$. On the left the extra spin crosses the row and then the column, and on the right it crosses the column and then the row. All six external ports are preserved. A route consists of $L$ north steps and $L$ west steps, and each adjacent north-then-west pair can be interchanged by (19), at the cell between the steps. Successively interchanging until all west steps come first proves equality of the two corner tensors, including the central input, with no scalar. This argument is an identity of contractions and requires no estimate on intermediate paths. After contracting the other three quadrants, the remaining ray and the outside stubs, the two extended networks have identical signed and unsigned sums. The initial and final routes have only small weights by (13). Lemma 1 removes their distant extensions in the limit, giving (18).

Apply the same northwest move after rotating a $WN$ lattice clockwise by $90^\circ$, so that the old west ray is north and the old north ray is east. The opposite ray is not needed in the local identity; the east ray is untouched. Now the base argument is $\gamma-t$, the north argument is $\gamma-w$, and the difference is $t-w$. Rotating back changes the new west ray into a south ray of argument $t-w$. Thus

$$
H_{WN}(w,v;t)=H_{SN}(t-w,v;t)\qquad (w,t,t-w,v\in\mathcal S).
\tag{20}
$$

### 4.4. Connecting the two domains

Write $K(w,v;t)=H_{WN}(w,v;t)$. On the nonempty open set $w-t\in\mathcal S$ of $\mathcal S^3$, (18) gives

$$
K(w,v;t)=F(\gamma+t-w-v).
$$

Both $\partial_w+\partial_t$ and $\partial_v+\partial_t$ annihilate $K$ there. By holomorphy and connectedness they annihilate it on all of $\mathcal S^3$. Since the fibers are convex, there is a holomorphic function $J_0$ of $\delta=\gamma+t-w-v$ representing $K$ on the whole image strip

$$
-\gamma+60<\Re\delta<2\gamma-60.
$$

On the nonempty open set $t-w\in\mathcal S$, (20) gives $K(w,v;t)=G(t-w-v)=G(\delta-\gamma)$. The two open sets used here exist because $\gamma>100$ (one can take the smaller of $w,t$ to be $\gamma/4$ and the larger $3\gamma/4$). They need not overlap. Their images are open, so the one-variable identity theorem on the connected intersections of the strips shows that

$$
F(\delta),\qquad J_0(\delta),\qquad G(\delta-\gamma)
$$

glue on the union of the three strips. The middle strip covers the entire overlap of the other two, since $40<\Re\delta<\gamma-40$ there. Denote the glued function by $H(\delta)$; it is nonzero and holomorphic for

$$
-d_0<\Re\delta<\gamma+d_0.
\tag{21}
$$

It is even about $\gamma$ wherever both arguments lie in (21), by evenness of $G$. Equation (17) and continuation give $H(\delta+i\pi)=1/H(\delta)$ throughout (21). By (15),

$$
H(-\delta)=\frac{E(\gamma)-E(\delta)}{E(\gamma)+E(\delta)} H(\delta)
\qquad (|\Re\delta|<1).
\tag{22}
$$

Note that $H(\gamma)=G(0)$ is the required vertical polarization: take $s=v=t$ in $SN$ and glue the two equal spins to recover the marked edge in an ordinary square grid (with $2L+1$ columns and $2L$ rows). Its limiting neighborhood is the prescribed one by Lemma 1. For a horizontal edge a quarter-turn gives argument $\gamma-t$ in the same chart. Thus the answer is the same in both directions.

## 5. Solution of the scalar equations

Write

$$
L_p(y)=\prod_{n\ge0}\frac{1+p^n y}{1-p^n y},\qquad
\Theta_p(y)=\prod_{n\ge0}(1-p^n y)(1-p^{n+1}/y).
$$

For $\zeta=e^\delta$ define

$$
H_*(\delta)=
\frac{L_q(qx\zeta)\,L_q(qx^{-1}\zeta^{-1})}
{L_{x^2}(x^3\zeta)\,L_{x^2}(x\zeta^{-1})}.
\tag{23}
$$

This is the ratio suggested by [J, Section 2, (15)]. Since $q<x^2$, all four arguments have modulus below one for $-\gamma<\Re\delta<3\gamma$, which contains (21). Thus (23) is holomorphic and nonvanishing on that larger strip, and positive for real $\delta$ there. It is invariant under $\delta\mapsto2\gamma-\delta$, since this interchanges the arguments in each pair. Replacing $\delta$ by $\delta+i\pi$ reciprocates it.

For the other reflection, using $L_p(y)/L_p(py)=(1+y)/(1-y)$ gives

$$
\frac{H_*(-\delta)}{H_*(\delta)}
=\frac{\Theta_q(-x/\zeta)\Theta_q(x\zeta)}{\Theta_q(x/\zeta)\Theta_q(-x\zeta)}
=\frac{E(\gamma)-E(\delta)}{E(\gamma)+E(\delta)}.
\tag{24}
$$

For the first equality the $x^2$-product factors contribute $(1+x/\zeta)(1-x\zeta)/[(1-x/\zeta)(1+x\zeta)]$, the missing initial factors of the $q$-products. To prove the second equality, both sides are elliptic with periods $2P,2\pi i$ (use $\Theta_q(qy)=-y^{-1}\Theta_q(y)$). The simple zeros of $\Theta_q$ on $\mathbb C^*$ are the integral powers of $q$. The middle expression therefore has zeros at $\gamma,-\gamma+i\pi$ and poles at $-\gamma,\gamma+i\pi$ modulo the periods; all four are distinct. The function $E$ has exactly two simple poles modulo these periods by (7). The argument principle on a translated fundamental parallelogram (opposite sides cancel) shows $E(\delta)-E(\gamma)$ and $E(\delta)+E(\gamma)$ each have two zeros counting multiplicity. Oddness and the shift by $i\pi$ give precisely the points just listed. Thus the quotient of the last two expressions has no poles and is constant, and the value at zero is one.

Put $U=H/H_*$. This nonzero holomorphic function on (21) is $2\pi i$-periodic. By (22), (24) and continuation, $U(-\delta)=U(\delta)$ throughout the intersection with the reflected strip. Also $U(2\gamma-\delta)=U(\delta)$ wherever both arguments are in (21). Restrict to $-1<\Re\delta<\gamma+1$. Since this contains the closed strip $0\le\Re\delta\le\gamma$, successive even reflections across its two boundary lines (of real part $0,\gamma$) define an entire function agreeing on the overlaps, with real period $2\gamma$. More explicitly the neighboring copies are $U(-\delta)$ on $-\gamma-1<\Re\delta<1$ and $U(2\gamma-\delta)$ on $\gamma-1<\Re\delta<2\gamma+1$, and these three formulas repeat by $2\gamma$. Its imaginary period persists. By boundedness on a compact period parallelogram and Liouville's theorem it is constant. The reciprocal identity on shifting by $i\pi$ makes the constant $\pm1$, and positivity at zero makes it $1$. This proves $H=H_*$.

Evaluating (23) at $\delta=\gamma$ gives the first product in (2). By the Jacobi product for $\theta_4$,

$$
\theta_4(0,p)=\prod_{m\ge1}(1-p^{2m})(1-p^{2m-1})^2
=\prod_{m\ge1}\frac{1-p^m}{1+p^m}.
$$

Since $k' I=(\pi/2)\theta_4(0,q)^2$ and the corresponding identity at nome $x^2$ gives $k_1'I_1$, the second expression in (2) follows. Each factor of (2) is positive and strictly less than one for $0<q<x^2<1$, and the logarithmic series converges absolutely.

So far (2) holds for the open set (13) with $t\in\mathcal S$ real. The bound in Section 3.3 puts it inside (1); its image is open and nonempty by Section 3.1. For either direction of the marked edge, the ordinary-grid expectation in the infinite-volume limit is real analytic on the whole connected simplex $A,B,D>0$, $A+B+D<1/48$ by Lemma 1. The asserted value is also real analytic there by Section 3.1. The real analytic identity theorem extends the equality to that simplex, proving the theorem. $\square$

## 6. Scope, checks and earlier work

The proof is analytic. `verify.py` is an auxiliary consistency check, not a hypothesis. It verifies the scalar reduction of the Yang–Baxter identity at explicit rational points, finite corner and exchange identities on small networks by summing all spins, as described in the accompanying README.

The question and the explicit square and boundary convention are those of [P]. The conjectured product is due to Baxter and Kelland (1974), as attributed in [P] and [J]. At $q=0$ the product reduces to $\prod_{m\ge1}[(1-x^{2m})/(1+x^{2m})]^2$; at $q=x^4$ cancellation leaves only the factors with odd $m$ from this latter product; as $q\uparrow x^2$ at fixed $x$, the product tends to $1$ by locally uniform convergence. These are algebraic consistency statements, not assertions of additional infinite-volume results outside (1). The problem statement reports the isotropic six-vertex boundary and the decoupled Ising surface as known, and ordinary low-temperature existence and positivity without evaluation of the polarization.

The idea of moving dislocations by Yang–Baxter and crossing and the functional-equation solution are from [J, Sections 1–2]. In particular [J] notes the difficulty of normalizing the general correlators and labels the lattice arguments heuristic. We use no normalization hypothesis from there. The argument here is for two ends only: we obtain the signed/unsigned ratio by an absolutely controlled local expansion, remove the remote modifications after finite tensor identities, and prove the needed holomorphy and uniqueness by passing through the perpendicular-ray chart. The simple elliptic identity (11) and its pole-cancellation proof were shared in the parallel analysis of the eight-vertex free energy (PC-90717); the full proof needed here is included above. We do not use a free-energy formula. Extending the control of these two-end ratios beyond the low-temperature region is unresolved in this argument. The field results in `FIELD.md` use a separate analytic argument.

### Sources directly consulted

* [P] Y. Ma, [The Baxter–Kelland conjecture: the spontaneous staggered polarization of the eight-vertex model](https://github.com/OpenRSI-Foundation/physics-commons/issues/5696), Physics Commons, PC-90701.
* [J] M. Jimbo, T. Miwa and A. Nakayashiki, [Difference equations for the correlation functions of the eight-vertex model](https://arxiv.org/abs/hep-th/9211066), arXiv:hep-th/9211066v3, especially Sections 1.2–1.3 and 2.
* [D] NIST Digital Library of Mathematical Functions, [§20.5 (1)–(4)](https://dlmf.nist.gov/20.5), [§22.2 (1)–(4)](https://dlmf.nist.gov/22.2), [§22.6 (1)](https://dlmf.nist.gov/22.6), [§22.8 (1)](https://dlmf.nist.gov/22.8), [§22.13 (1)](https://dlmf.nist.gov/22.13), for standard elliptic function identities.

The original 1974 paper, Baxter's book and the other references described in [P] were not consulted directly for this proof.
