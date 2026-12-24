# No third family for the periodic Maxwell Bloch variety

**Claim (the milestone of PC-90816).** Let $\varepsilon$ be any positive, smooth, real, nonconstant scalar function on $\mathbb R^3/\mathbb Z^3$. With $D=\nabla+ik$, consider the analytic set of $(k,\lambda)\in\mathbb C^3\times\mathbb C^*$ for which

$$
 D\times(\varepsilon^{-1}D\times H)=\lambda H
$$

has a nonzero periodic $H^2$ solution. Its irreducible components have at most two orbits under translations of $k$ by $\mathcal L=2\pi\mathbb Z^3$.

This includes all non-layered media in the question. It is not an assertion that the two orbits, if both encountered, must coincide. The nonconstant layered case is deliberately included.

## 1. Strategy and analytic conventions

Products $q\cdot p$ are bilinear, $q^2=q\cdot q$, and $|q|^2=q\cdot\bar q$. Write $d_m(k)=(k+m)^2$ for $m\in\mathcal L$. For most of the proof $\lambda\ne0$ is fixed.

We work with an arbitrary nonempty, closed, periodic analytic **hypersurface** $X$ contained in the Maxwell set at that $\lambda$. We will show it hits a particular bounded normal disk to the free null cone at large momentum. The disk can be chosen in common for any finite list of such problems. The key distinction is between locating the *support* of $X$ and counting its roots. We use equations necessary for a Maxwell solution to locate the support; we count roots only for the original operator with an elliptic gauge.

Here is the route to the common disk.

1. At a momentum with no small nearby Fourier shifts in resonance, the two curl equations reduce the possible location of a dominant Fourier coefficient to two scalar equations, to arbitrary inverse powers of the momentum. These equations only need to be smooth approximations.
2. On the null cone, paths can avoid the bad locations of **other** Fourier modes. For a mode which itself has a small resonant shift we avoid a fixed-width interval in its squared momentum. For the others we can work with very thin tubes around the two scalar equations. We give separate estimates for these two steps.
3. If the common disk misses $X$, continuity then excludes isolated tubes at high imaginary momenta near each signed coordinate axis. A hypersurface cannot live just in the resulting thin double intersections.
4. This forces finite fibers in every multiplier coordinate. The resulting Laurent polynomial is incompatible with even the coarse Fourier bound for the Maxwell set.

We use the following elementary continuation rule several times. For continuously varying affine complex disks (or holomorphic disks continuous up to their boundaries), if their boundaries avoid a closed analytic hypersurface, then the property of meeting the hypersurface is both open and closed in the parameter. Closedness follows by compactness, and openness by restricting a local equation at a hit to a smaller circle and using the argument principle. The restricted equation has isolated zeros because a whole disk in the hypersurface is excluded by the boundary. The same rule applies in the joint space with $\lambda$ varying.

## 2. Coarse and fine support bounds

Put $h=\sqrt\varepsilon$, $g=\nabla\log h$, $\omega^2=\lambda$, and $U=i(\omega h)^{-1}D\times H$. Then

$$
 D\times U=g\times U+i\omega hH,\qquad D\times H=-i\omega hU,
 \qquad D\cdot U=-g\cdot U,\qquad D\cdot H=0.
$$

For $V=(U,H)$ these imply

$$
 -D^2 V+M V=0,\qquad
 M=-\lambda h^2 I_6+
 \begin{pmatrix}
 (\operatorname{div}g+|g|^2)I_3-2\nabla g & -2i\omega[\nabla h]_\times\\
 2i\omega[\nabla h]_\times & 0
 \end{pmatrix},
 \tag{1}
$$

where $[a]_\times b=a\times b$. Indeed, use $-D^2 U=D\times D\times U-D(D\cdot U)$ and expand. In $D\times(g\times U)+D(g\cdot U)$ the terms with covariant derivatives of $U$ combine to $g(D\cdot U)+g\times(D\times U)$; on substituting the first-order equations the two $g(g\cdot U)$ terms cancel, giving the displayed expression. The second equation follows by taking the curl of the equation for $H$. This use of a six-component Schrödinger equation is in the spirit of Filonov and Prokhorov, *The Maxwell operator with periodic coefficients in a cylinder*, arXiv:1801.10440, introduction; no converse to (1) is used.

The mean of $M$ is $\operatorname{diag}(c_1 I_3,c_2 I_3)$ where

$$
 c_2=-\lambda\langle\varepsilon\rangle,\qquad c_1=c_2+\sigma,\qquad
 \sigma=\langle |g|^2\rangle>0.
$$

All matrix multipliers here and in the two curl equations have rapidly decreasing Fourier coefficients. By (1) and regularity, normalize the solution by $\sup_m|V_m|=1$ and choose a mode attaining this maximum. For that mode

$$
 |d_m(k)|\le M_0,\qquad M_0\ge 1+\sum_{r\in\mathcal L}\|\widehat M_r\|.
 \tag{2}
$$

In particular the full fixed-energy set is proper: at $k=(\pi+it)e_j$ every squared momentum has imaginary part of modulus at least $2\pi t$. More generally no complex coordinate line with the other coordinates fixed lies in this set. To see this last statement without a nonresonance assumption on the fixed coordinates, vary $k_j$ in $[0,2\pi]+i[T,T+1]$. For a possible mode, (2) implies $|\operatorname{Re}k_j+m_j|=O(1)$ by the imaginary part and $|\operatorname{Re}k+m|=T+O(1)$ by the real part. There are $O(T)$ choices of the two remaining lattice coordinates in an annulus of bounded width, and $O(1)$ choices of $m_j$. Each mode occupies area $O(T^{-2})$ by the derivative of the quadratic in $k_j$. The union does not cover the rectangle.

### Local scalar centers

Use the exponents

$$
 \gamma=1/200,\qquad \delta=1/10,\qquad \beta=1/50.
$$

For $x=k+m$ write $R=|\operatorname{Im}x|$. A momentum of size comparable to $R$ will be called regular for the construction below when

$$
 |x\cdot p|>R^\delta\quad(0<|p|\le 3R^\gamma,\ p\in\mathcal L).
 \tag{3}
$$

We always work well inside these inequalities when differentiating or moving the momentum; fixed larger margins are specified below. For large $R$ there are smooth scalar functions $\eta_a(x)$, $a=1,2$, with

$$
 \eta_a=-c_a+O(R^{-\delta}),\qquad \|d\eta_a\|=O(R^{-\delta}),\qquad F_a(x)=x^2-\eta_a(x),
 \tag{4}
$$

such that **if $m$ is a maximizing mode and (3) holds**, then

$$
 |F_a(k+m)|\le C_N R^{-N}\quad\text{for some }a\in\{1,2\},\text{ for each fixed }N.
 \tag{5}
$$

Here and below the $d$ in derivative estimates is the real differential. The functions in (4) need not be holomorphic. They are defined also off the shell $|x^2|\le M_0$, for $|x|$ comparable to $R$ and (3).

**Construction and error.** Relabel the maximizing mode as zero, so the Fourier equations have diagonals $x^2+2x\cdot r+|r|^2$. Replace $x^2$ by an independent complex parameter $z$ in a fixed large disk containing $|z|\le M_0$ and fixed neighborhoods of $-c_1,-c_2$. In the nonzero modes use the diagonal operator

$$
 B_r=\frac{\chi(|r|/R^\gamma)}{z+2x\cdot r+|r|^2},\qquad r\ne0,
$$

with a smooth cutoff equal to one up to 1 and zero from 2 on, defining the entry as zero outside the support. Its norm on bounded sequences is $O(R^{-\delta})$ by (3) and $2\gamma<\delta$. This also bounds its first $x,z$ derivatives, since differentiating a denominator costs at most $O(R^\gamma)$ and adds one more inverse. Writing $P$ for removal of the zero mode, solve for the sequence $W$ with $W_0=y\in\mathbb C^6$ and $PW=-BP(MW)$ by the Neumann series. Thus $PW=O(R^{-\delta})|y|$ with the same derivative bounds, holomorphically in $z$.

For $z=x^2$ and $y=V_0$, the difference of the actual and constructed sequences has zero mode zero. Its nonzero modes solve the same linear equation with forcing $(1-\chi)V_r$, which has norm at most one and support beyond $R^\gamma$. Applying the zeroth Fourier row of any fixed smooth multiplier to the difference gives $O_N(R^{-N})$. Indeed, truncate the inverse Neumann series after $J$ terms, $J\delta>N+1$. The tail is $O(R^{-J\delta})$; in the other terms one of the at most $J+1$ convolution jumps must have length at least $R^\gamma/(J+1)$, and its Fourier $\ell^1$ tail is smaller than any prescribed inverse power. This argument also works for the multipliers on the right of each curl equation.

Consequently the true zero-mode equations imply, up to those errors,

$$
 (zI+\widehat M_0+E(z,x))y=0,\qquad x\times y_a=S_a(z,x)y\quad(a=1,2),
$$

where $y_a$ denotes a three-vector block. Here $E$ and its first derivatives are $O(R^{-\delta})$, and $S_a$ and their first derivatives are bounded: they are obtained from the multiplier rows acting on $W$, dividing the curl equations by $i$. Since $|y|=1$, $z$ is within $O(R^{-\delta})$ of a unique $-c_a$. In a disk about this value of radius $\sigma/4$ put $b=3-a$, $v=x/|x|$, and $A=\bar v\cdot y_a$. Solve the following exact six linear equations with given $A$:

$$
 y_a=v A-|x|^{-2}\bar x\times(S_a y),\qquad
 y_b=-(z+c_b)^{-1}(Ey)_b.
$$

The first follows for the actual solution up to small error by the vector triple product. The right side has linear part of norm $o(1)$; the solution is $Y(z,x)A$, with $Y$ and first derivatives bounded and $\bar v\cdot Y_a=1$. For the true solution $y=Y A+O_N(R^{-N})$, so $|A|$ is bounded below. Projecting the active block equation on $\bar v$ gives

$$
 z+c_a+\bar v\cdot(EY)_a=O_N(R^{-N}).
$$

The left side has a unique zero $z=\eta_a(x)$ in this disk by contraction, with the estimates (4), and bounds the distance to its zero from below by half that distance. This proves (5). The use of a separate $z$ makes the derivative estimate in (4) valid in ambient coordinates, not only on the shell.

## 3. Normal disks and paths on the null cone

Write $Q=\{q:q^2=0,\ q\ne0\}$ and use the real parametrization

$$
 q=R(u+iv),\qquad |u|=|v|=1,\quad u\cdot v=0.
$$

Define

$$
 n(q)=\frac{\bar q}{2|q|^2},\qquad K(q,s)=q+s n(q),\quad K(q,s)^2=s.
$$

On a fixed bounded $s$ disk, $n=O(R^{-1})$, $dn=O(R^{-2})$. Any $x$ with $|x^2|$ bounded and large $|\operatorname{Im}x|$ has this form with $q=x+O(R^{-1})$: solve $q=x-x^2 n(q)$ by contraction near $x$ (same formula for $n$ off the cone); the equation implies $q^2=0$ since $q\cdot n(q)=1/2$ and $n(q)^2=\bar q^2/(4|q|^4)$.

Fix a compact set of nonzero energies containing the finite paths required in Section 7. Take $M_0$ in (2) uniformly, also for the homotopy of dielectrics from 1 to $\varepsilon$ by linear interpolation. Choose $D_0$ larger than $10(1+M_0+\sup |c_a|+\sup|\lambda|)$, and $\alpha>0$ so small that $|\lambda/\alpha|>2D_0$ throughout. Choose a fixed $B$ sufficiently large that

$$
 |d_m(K(q,s))|\le 2D_0+\sup|\lambda/\alpha|,\quad |s|\le D_0+1
 \quad\Longrightarrow\quad |m|\le C_* R,\quad |d_m(q)|<B/10.
 \tag{6}
$$

This follows by taking real parts first, then using $d_m(K)=d_m(q)+s+2s m\cdot n(q)$. A cone point is **isolated** if $|d_m(q)|>B$ for every $m\ne0$. Its large disk is $K(q,|s|\le D_0)$. Its boundary misses the Maxwell set by (2), and its interior has no gauge roots $\alpha d_m=\lambda$.

When $q$ has the margins in (3), solve $s=\eta_a(K(q,s))$ by contraction to obtain $s_a(q)$ near $-c_a$. Put $P_a(q)=K(q,s_a(q))$. We have $P_a=q+O(R^{-1})$ with $d(P_a-q)=O(R^{-1-\delta}+R^{-2})$. The two centers in $s$ stay separated by at least $\sigma/2$. A competitor at $P_a$ has value

$$
 G_{m,b}(q)=F_b(P_a(q)+m)
 =\eta_a(P_a(q))+2P_a(q)\cdot m+|m|^2-\eta_b(P_a(q)+m),\qquad m\ne0.
 \tag{7}
$$

Only competitors with $|d_m(q)|<B/10$ matter for (5), by (6). On the cone, on regular patches with $|m|\le C R$, the derivative in (7) differs from $2m\cdot dq$ by $o(|m|)$, uniformly. This map has two real singular values bounded below by $c|m|$ on the tangent space: the complex-linear functional $m\cdot dq$ on $q^\perp$ has norm at least $|m|/\sqrt2$ because the squared Hermitian projection of a real $m$ onto the normal complex line is $((m\cdot u)^2+(m\cdot v)^2)/2$.

### Transport lemma

Work at scale $T$, with $T/2\le R\le 5T$. Fix large absolute constants in the following conditions, for instance $C_1=100$, $C_2=100$. Consider piecewise smooth paths of length $O(T)$ in $Q$ such that

$$
 |(q+m)\cdot p|>C_1 T^\delta\qquad
 (0<|p|\le C_2 T^\gamma,\quad m=0\text{ or }|d_m(q)|\le 2B).
 \tag{8}
$$

Fix $a$. At each endpoint suppose all the competitors (7) with $|d_m(q)|\le B$ obey $|G_{m,b}(q)|>T^{-40}$. This holds in particular at isolated endpoints. Then the presence of $X$ in the small disk

$$
 K(q,|s-s_a(q)|\le T^{-150})
 \tag{9}
$$

is the same at the two endpoints.

**Proof.** We may perturb the path to miss $|G_{m,b}|\le T^{-120}$ for all $|d_m(q)|\le B/4$, retaining the endpoints. Here are details to control the number and thickness of the exclusions. Take a random translation $h$ uniformly in the real six-ball of radius $r=T^{-43}$, followed by smooth nearest-point retraction to $Q$. On the annulus of the path this retraction exists in a neighborhood of size $cT$, by scaling the smooth compact annular part of $Q$; at $q$ its derivative is orthogonal tangent projection and changes by $O(r/T)$ on that ball. The displacement $O(r)$ preserves (8) with half the margin for all $|d_m|\le B$, since relevant $|m|=O(T)$ and $Tr=o(1)$. The same is true on the short connections using $th$, $0\le t\le1$, at the two endpoints. The endpoint margins there decrease by at most $O(Tr)$.

At a fixed original point and for one relevant $m,b$, the probability after displacement of $|G_{m,b}|\le 2\xi$, $\xi=T^{-120}$, is $O((\xi/(r|m|))^2)$. In fact take the two real directions on which the leading functional composed with tangent projection has lower singular value $c|m|$. On every parallel two-dimensional slice of the ball the differential differs from this fixed linear map by $o(|m|)$ by (7) and the retraction estimate. Thus on that convex slice distances are expanded by at least $c'|m|$, proving the bound by integration. Only indices with $|d_m|\le B/2$ at the original point need be tested for possible hits with $|d_m|\le B/4$. Sample the path at arc length spacing $c\xi/T$. Derivatives of the retracted path functions in (7) are bounded by $CT$, and the $d_m$ have the same bound. By a union bound over $O(T^2/\xi)$ samples and $O(T^3)$ labels the failure probability is $O(T^5\xi/r^2)=o(1)$. The endpoint connections are safe directly by the margin estimate. This proves the perturbation claim.

On the resulting path no $X$ point lies on the boundary of (9). Indeed (5) applies to the maximizing mode by (6), (8). A different mode would give $|G_{m,b}|\le C T^{-150}+O(T^{-200})$ since the displacement in momentum is $O(T^{-151})$. Mode zero with the other center is separated, and with center $a$ the boundary has $|F_a|\ge T^{-150}/2$ by contraction. This proves the lemma by the continuation rule. At an isolated endpoint satisfying (8), all hits on the large disk are in the two small disks by (2), (5). In applying the lemma at different comparable scales the precise small radius is immaterial at an isolated endpoint: every hit in a fixed small neighborhood of its center is within $O(T^{-200})$ of that center.

## 4. Connecting the six axial regions

We prove that the required paths with (8) exist. This step handles modes *other than* the mode being transported, including ones having a small resonant Fourier shift. For a signed axis $e=\pm e_j$, choose in its perpendicular coordinate plane a unit vector $w_e$ proportional to $(1,\sqrt2)$ in those two coordinates. Then

$$
 |w_e\cdot p|\ge c/|p|\quad(0\ne p\in\mathcal L\cap e^\perp)
$$

by multiplying the corresponding integer expression by its algebraic conjugate. Consider at scale $T$ the corridor with

$$
 T/2\le R\le 5T,\qquad
 \operatorname{Im}q=\sqrt{R^2-l^2}\,e+l w,\quad
 \tfrac14 T^{1/3}\le l\le 10 T^{1-\beta},\quad
 \angle(w,w_e)\le 10 T^{-\beta},
 \tag{10}
$$

where $w$ is a unit vector perpendicular to $e$ and the real unit vector $u$ may be any unit vector perpendicular to $v=\operatorname{Im}q/R$. The imaginary part alone gives (8) for **every** $m$ when $T$ is large. For $p\perp e$, $|w\cdot p|\ge c'/|p|$ because $\beta>2\gamma$; for the other $p$ the axial term dominates since $\beta>\gamma$. Any two points in this corridor can be joined inside it by a path of length $O(T)$. Interpolate the size, transverse length and angle, transporting $u$ by a smooth orthogonal frame near $e$, and use a circular arc to adjust its angle.

We need isolated points in these corridors and connections between them. Choose a random $q=Tt(u+iv)$ with $t$ uniform in $[1,2]$ and the orthonormal frame $(u,v,u\times v)$ uniform on $SO(3)$, independently. An endpoint in the cap

$$
 T^{1-\beta}\le l\le 2T^{1-\beta},\qquad
 \angle(w,w_e)\le T^{-\beta},\qquad v\cdot e>0
 \tag{11}
$$

has probability at least $cT^{-3\beta}$ by spherical area. We give the unconditional estimates used with this fact; they also hold for $t$ of uniformly bounded density on $[1,2]$.

For a fixed $m\ne0$, put $L=|m|$. Only $L\le C T$ is relevant. Conditional on $w_0=u\times v$, the angle of $(u,v)$ is uniform. The bound $|d_m(q)|\le C_0$ for any fixed constant $C_0$ implies

$$
 |2Tt\,\operatorname{proj}_{w_0^\perp}m|\le L^2+C_0.
$$

Its conditional probability in $t$ and angle is $O(L^{-4})$: for $L^2>2C_0$ the radial length must be within $C_0$ of $L^2$, restricting $t$ to length $O(L^{-2})$ and angle to length $O(L^{-2})$. The remaining bounded $L$ are absorbed in the constant. The area fraction of possible $w_0$ is $O((L/T)^2)$ by the displayed projection bound and the positive minimum lattice spacing. Thus

$$
 \Pr(|d_m(q)|\le C_0)\le C/(T^2 L^2).
 \tag{12}
$$

Summing yields $O(T^{-1})$ probability of not being isolated. In particular isolated points in (11) exist at every sufficiently large scale.

Now take two independent random endpoints and interpolate their frames on a shortest rotation path, with linear interpolation of $t$, parameter $s\in[0,1]$. The rotation is obtained by multiplying the initial frame by the fraction $s$ of the relative rotation, unique except on a null set. At each fixed $s$ the frame remains uniform by left invariance and independent of $t$, whose density is bounded by 2. The path has speed $O(T)$.

For $m=0$ in (8) and one $p$, the probability at a fixed parameter of $|q\cdot p|\le 2C_1 T^\delta$ is $O(T^{-2+2\delta}/|p|^2)$, since $w_0$ has to lie in two caps about $\pm p/|p|$. A mesh of spacing $cT^{\delta-1}/|p|$ suffices to detect any failure with the doubled threshold, by the speed bound. The summed failure probability for mode zero is $O(T^{-1+\delta+3\gamma})$.

For $m\ne0$ the joint event to test at a mesh point is

$$
 |d_m(q)|\le 3B,\qquad |(q+m)\cdot p|\le 2C_1 T^\delta.
$$

Let $J_m$ be reflection orthogonal to $m$. The exact identity $q+m=J_m q+d_m(q)m/L^2$ shows that $w_0$ must now lie in two caps about $\pm J_m p/|p|$ of angular radius $O(T^{-1+\delta})$. Conditional on $w_0$, the $O(L^{-4})$ estimate above still applies to the first inequality. The joint probability is therefore $O(T^{-2+2\delta} L^{-4})$. A mesh of spacing $c/(T L)$ suffices since $d_m(q)=2q\cdot m+L^2$ and $|p|=O(T^\gamma)$ with $\gamma<\delta$. For a dyadic bin $L\asymp L_0$, there are $O(L_0^3)$ modes and $O(TL_0)$ mesh samples. Summing over bins and $p$, the failure probability is

$$
 O(T^{-1+2\delta+3\gamma}\log T).
$$

Together with (12) and the mode zero estimate this is $o(T^{-6\beta})$, whereas the probability of the endpoints being in any prescribed pair of caps (11) is at least $cT^{-6\beta}$. Thus for every pair there exists a path satisfying (8) between isolated points in their caps.

Choose one sufficiently large starting scale $T_0$, and isolated points in (11) for every signed axis at every dyadic scale $T=2^jT_0$, $j\ge0$. Consecutive such points on the same axis both lie in (10) at the smaller scale. At $T_0$ the paths just constructed, joined to the chosen points within (10), connect all six. We apply the transport lemma **one path at a time**, always joining at isolated points. Consequently if $X$ misses the large disk at one chosen starting point, it misses both small disks at every corridor endpoint satisfying the competitor margins of Section 3. This conclusion uses periodicity when a mode is relabeled, and does not require any globally holomorphic parametrization of the approximate centers.

## 5. No hypersurface left in double tubes

Assume henceforth that $X$ missed that starting disk. Fix a signed axis $e$, let $s$ be sufficiently large and set

$$
 y(s)=s e+s^{1/3}w_e.
$$

We claim that $X$ has no point with imaginary part $y(s)$. Suppose $k_0$ were one. Use a scale $T$ in the dyadic list with $T\le s<2T$. Throughout the ball $|k-k_0|\le 3$ the imaginary part ensures regularity for all modes with (2), and in fact for all with $|k+m|\asymp T$ subject to those imaginary parts. For a hit with maximizing mode $m$, write $x=k+m=K(q,z)$ by Section 3. Then $q$ is in (10): the bounded displacement changes the transverse angle by $O(T^{-1/3})$. By (5), $|z-s_a(q)|=O(T^{-200})$. If all the competitor margins exceeded $T^{-40}$, the conclusion of Section 4 would be contradicted by this hit of $X$ (translated by $m$). Thus every hit in this ball satisfies

$$
 |F_a(k+m)|\le 2T^{-40},\qquad |F_b(k+n)|\le 2T^{-40}
 \quad\text{for some }m\ne n.
 \tag{13}
$$

Indeed (7) at $P_a(q)$ transfers to $x$ by the derivative bound. Both $|k_0+m|$ and $|k_0+n|$ are bounded by $C T$, so only $O(T^6)$ pairs are relevant.

Here is a quantitative argument that an analytic hypersurface cannot satisfy (13). In the ball consider any relevant pair and the real four-output map $(F_a(k+m),F_b(k+n)-F_a(k+m))$. For the second output the leading derivative is $2(n-m)\cdot dk$; for the first it is $2(k+m)\cdot dk$. At any simultaneous small value ($|F_a|,|F_b|\le1$) the complex vector $k+m$ has real and imaginary parts of size $\asymp T$, with bounded squared-length difference and bounded inner product. Thus its Hermitian projection perpendicular to the real vector $n-m$ has size at least $cT$. The leading two complex rows have least singular value at least $c'|n-m|$ by the area of their parallelogram and the bound $|n-m|\le CT$. Errors in the derivative are $o(1)$ by (4).

It follows that in a ball of radius $r\le 1$ inside the indicated region, the volume fraction with both moduli at most $\rho\ll1$ is at most $C(\rho/r)^4$. To see this, subdivide into a bounded number of convex pieces of diameter at most a sufficiently small constant, proportional to $r$ if smaller. In a piece with a hit, take the real four-plane of the leading nonzero singular directions there. The leading derivative changes by at most twice the diameter, and the errors are uniformly $o(1)$. Integration over parallel slices gives the estimate exactly as for the two-dimensional estimate in Section 3. Constants for fixed bounded radii follow by a finite cover.

Choose a random vector $v$ uniformly in the unit ball in $\mathbb C^3$. On the boundary of $k_0+zv$, $|z|=1$, the probability of any pair with both moduli $\le\rho_0=T^{-8}$ is bounded by

$$
 C T^6 (T/\rho_0)\rho_0^4=o(1)
$$

by a boundary mesh of spacing $c\rho_0/T$ and the volume estimate at twice the threshold (the derivative bound is $O(T)$). Fix a nonzero $v$ avoiding this event. The boundary remains free of $X$ under every translation by a vector of length $\le r=T^{-10}$. Hence all such translated disks must meet $X$ by the continuation rule, since the original disk contains $k_0$. But with translation uniform in that ball, a two-real-dimensional mesh of spacing $c\rho/T$ on the disk, $\rho=2T^{-40}$, gives probability at most

$$
 C T^6 (T/\rho)^2 (\rho/r)^4=o(1)
$$

of even one simultaneous pair as in (13). This contradiction proves the claim.

## 6. Why missing the six tails is impossible

We give details because excluding high momenta in just a collection of open cones would not by itself prove a component bound.

### From curves to vertical tails

The set of imaginary parts missed by $X$ is open by periodicity and compactness in real parts. Each connected component of this open set is convex. Indeed fix $y_0$ in it and move $y_1$ along a path starting at $y_0$. The property that the segment $[y_0,y_1]$ meets the imaginary projection of $X$ is closed by compactness modulo periods. It is open along the path as well: a hit is at an interior point of a complex line $x+i y_0+z(y_1-y_0)$ in the strip $0<\operatorname{Im} z<1$, with $x$ real. The two boundary lines miss $X$, so the hit is isolated on this line and persists by the argument principle, allowing the real part to vary freely. Thus no hit occurs.

For each $e$ the curve $y(s)$ for large $s$ lies in one such convex component. Take a ball in that component about one point on the curve. Convex combinations of this ball with $y(s)$ using weight $t/s$ at the latter, then $s\to\infty$, show that the ball of half the radius translated by $te$ lies in the component for every $t\ge0$ (its points are inside the approximating balls for all sufficiently large $s$). Thus there is an open set of transverse momenta over which an entire high vertical tail is absent, for each of the two signs of each axis. These open sets need not be the same.

### Propagation in the base

In multiplier coordinates $z_j=\exp(ik_j)$ the quotient $Z$ of $X$ is a closed analytic hypersurface of $(\mathbb C^*)^3$ by local covering charts. Its fibers along any one coordinate are discrete by Section 2. We prove the following propagation statement. If the roots in a coordinate $z$ avoid $0<|z|<r$ uniformly over a nonempty open base set, then at each base point the number of roots in a sufficiently small punctured disk, counted with orders, is locally bounded. The radius and bound may initially depend on the neighborhood. Uniform absence itself need not propagate: individual roots could escape through zero.

Indeed, at any base point choose a circle $|z|=r_0$ missing the fiber and then a small base polydisk $U$ over which it misses the hypersurface. On $U\times\mathbb C^*$ there is a single holomorphic defining function $f$ for the reduced hypersurface. Here we use the standard second Cousin theorem on a Stein domain with $H^2(\cdot,\mathbb Z)=0$: this product is Stein and retracts onto a circle (equivalently the exponential sequence and Cartan theorem B trivialize the divisor line bundle). The negative Laurent coefficients $a_{-n}$ of $1/f$ around the circle are holomorphic on $U$ and are bounded on each compact subset by $C r_0^n$. Suppose $U$ contains a nonempty open subset on which a sufficiently small punctured disk is uniformly free of roots. It is important to allow finitely many roots between the empty tail and $r_0$.

For each base point put $g(\zeta)=\sum_{n\ge1}a_{-n}\zeta^n$. This germ continues meromorphically to the plane: for $|z|<r_0$, $g(1/z)$ equals $1/f$ minus the nonnegative Laurent part, which is holomorphic throughout the disk. Its poles are precisely the roots inside the punctured disk with their orders. On a nonempty open subpolydisk where the tail is uniformly absent there is a uniform bound $N$ on the number of these poles counted with orders, by compactness and local one-variable root counts. Equivalently there is a nonzero polynomial of degree $\le N$ multiplying $g$ to an entire function at each point there.

We spell out propagation of this last property. Set $b_n=a_{-n}$ for $n>0$, $b_n=0$ otherwise. Form row vectors $v_n=(b_n,b_{n-1},\ldots,b_{n-N})$. At each point of a smaller open subpolydisk with compact closure in the region of uniform absence, take a polynomial of degree at most $N$ canceling all the poles of $g$, with coefficient vector $c$ of norm one. At each sufficiently large fixed radius $A$ in $\zeta$ the products are uniformly bounded on $|\zeta|=A$ over that subpolydisk, directly from the Laurent formula, compactness and absence of roots at $|z|=1/A$. Hence $|v_n c|\le C_A A^{-n}$ for arbitrarily large $A$, uniformly on the subpolydisk. The vector $c$ may depend on the base point, not on $n$.

Suppose at some point of $U$ there are at least $N+1$ poles counting orders. Choose a radius $A_0>1$ containing at least $N+1$ poles with none on the circle. For any unit vector $c$ the Taylor series of the polynomial multiple, with coefficients $v_n c$, has radius at most $A_0$. More quantitatively, take the poles within $A_0$ and subtract all their principal parts. The coefficients of the remainder are $O(A_1^{-n})$ uniformly over unit $c$ for some $A_1>A_0$, taking $A_1$ below the next pole. The principal parts give finite linear combinations of $n^k\zeta_i^{-n}$ with fixed distinct nonzero $\zeta_i$ and $0\le k<$ pole order. Their coefficient vector has norm bounded below uniformly in $c$: it depends linearly and injectively on $c$ since no polynomial of degree $\le N$ cancels all poles. If the number of these basis sequences is $L$, the norm of the vector of $L$ consecutive values starting at $n=j$ is at least $c_0 A_0^{-j}(1+j)^{-L}$ for a fixed $c_0>0$. Indeed translation by $j$ on each polynomial block multiplies by $\zeta_i^{-j}$ and changes the polynomial basis by a triangular translation with inverse of polynomial growth at most $O((1+j)^L)$. Evaluation at $0,\ldots,L-1$ is invertible by the confluent Vandermonde identity, or by the order-$L$ recurrence and linear independence of the sequences (their generating functions have different principal parts). So the matrix with rows $v_j,\ldots,v_{j+L-1}$ has least singular value bounded below exponentially for large $j$ at that point.

This is impossible. All its $(N+1)$-row maximal minors are holomorphic on $U$, locally at most exponentially growing in $j$, and on the smaller open subpolydisk decay faster than any exponential by the unit-vector bound and the other columns' exponential bounds. Such decay propagates throughout $U$ by the three-circle theorem: on concentric balls interpolate the small bound on an inner ball and the exponential bound on an outer ball to every intermediate radius, using complex lines through the center, then use a chain of overlapping balls. There are only finitely many minors for fixed $L$. Their squared moduli sum to the product of the squared singular values, a contradiction. Thus throughout $U$ there are at most $N$ roots below the circle, with orders.

To include roots escaping to zero in the count, note that on $U$ the unordered list of the at most $N$ roots inside the circle, padded with zeros, has holomorphic elementary symmetric functions. For example the power sums are continuous across losses at zero by the bound and the argument principle on compact annuli; they are holomorphic wherever the number of nonzero roots is locally constant. More directly, the top elementary function is zero where fewer than $N$ roots occur and holomorphic where it is nonzero by the argument principle. It is holomorphic everywhere by Radó's theorem. If it is identically zero, reduce $N$ and repeat; otherwise the other continuous elementary functions extend holomorphically across its analytic zero set by removability. In particular fiber counts below a fixed free circle are locally bounded throughout the connected base: the open locus of this weaker property is closed by the argument just given (if only bounded counts on an open set are known, take a smaller open set at a point of maximal count, where a uniform tail is empty). This is the conclusion we shall use; uniform tail absence itself can fail at isolated escapes.

### Algebraicity from bounded counts

Apply the preceding argument also to $1/z$, in each coordinate. The total number of roots in each fiber, counted by restriction of local reduced equations, is locally bounded on the base. In fact the maximum attained on an open set propagates as the generic count: locally, choose free inner and outer circles and use the just-proved symmetric functions for the two tails (inverted for the outer one), plus the argument principle for the middle annulus. In homogeneous coordinates on $\mathbb P^1$ this gives a polynomial with holomorphic coefficients and no common zero, whose projective roots include the escaped roots at 0 and infinity. Remove any persistent factors at 0 or infinity. Away from a proper analytic set the resulting degree is the actual count. Overlapping charts agree generically and hence everywhere as projective coefficient vectors, by the identity theorem. Thus the degree is constant on the connected base. In particular, for each of the three projections there is a uniform finite upper bound on the total fiber count.

We include a direct way to finish the algebraicity step which allows escapes along divisors. Take the projection forgetting $z_3$, with generic degree $d>0$ and projective coefficient vector as above. In each affine coefficient chart the ratios are meromorphic on $(\mathbb C^*)^2$. For a generic fixed $z_2$, these ratios as functions of $z_1$ are rational with bounded degree, by the following argument. Choose $d+1$ distinct nonzero constants $t_i$ and use evaluations at them as projective coordinates (invertible Vandermonde change). On the slice, each hyperplane of evaluation at **any** $t\in\mathbb C^*$ is met at most $N_1$ times counting multiplicity, where $N_1$ is the bound for the projection forgetting $z_1$. Indeed a local defining equation for $Z$ on the punctured fibers is exactly the projective polynomial up to a unit, by the construction with multiplicities and Weierstrass preparation. No horizontal line is contained in $Z$.

Here is a direct proof of rationality on the slice. Write $w=z_1$, and normalize the projective polynomial $A_w(t)$ by $A_w(1)=1$, so its coefficients are meromorphic with only finitely many poles in $\mathbb C^*$, of total order at most $N_1$ for a common denominator. For $w$ not a pole put

$$
 u(w)=\frac{1}{2\pi}\int_0^{2\pi}\log|A_w(e^{i\theta})|\,d\theta.
$$

The difference between $u$ and the logarithm of the maximum modulus of the coefficients is bounded by a constant depending only on $d$. Indeed, the upper bound follows by summing the coefficients. The lower one follows by factoring the polynomial: each factor $t-a$ contributes $\log\max(1,|a|)$ by Jensen's formula, and expansion bounds each coefficient by $2^d\exp u$. Thus $u$ is bounded below by a constant since $A_w(1)=1$.

The circular mean $M(s)$ of $u$ on $|w|=e^s$ has distributional second derivative a signed measure of total variation at most $2N_1$. Indeed for fixed $t$ on the unit circle the circular mean of $\log|A_w(t)|$ has second derivative the sum of unit masses at the log radii of its zeros minus those for its poles, with multiplicities, by the annular Jensen formula. There are at most $N_1$ of each. Average in $t$; the interchange is justified by local integrability, since the positive logarithms are dominated on compact annuli by the log-positive coefficient bound plus a constant, and the negative parts then have integrable averages by the lower bound for $u$. Hence $M(s)=O(1+|s|)$: a function with finite total variation of its first derivative has bounded slopes after fixing one finite slope. The estimate holds almost everywhere, sufficient here.

Multiply all the coefficients by a polynomial canceling their finitely many poles in $\mathbb C^*$. For each resulting holomorphic function the circular means of its positive log are $O(1+|s|)$ by the comparison with $u$ and its lower bound. Subharmonicity on the disk of radius $|w|/2$ centered at $w$ gives the same pointwise estimate by integrating over the surrounding annulus. These functions have at most polynomial growth at both ends, hence are Laurent polynomials. Thus the projective curve extends rationally.

The extended projective curve on the sphere is given by relatively prime homogeneous polynomials of one degree (take rational coordinate ratios and clear factors). Its degree is at most $N_1$: choose a generic evaluation value avoiding the two endpoint polynomials' roots and use the bound on the number of its zeros. Interchanging the roles of $z_1,z_2$ gives the same conclusion in the other variable with bound $N_2$.

It follows that each meromorphic coefficient ratio is rational jointly. Indeed, sample it at $2N_1+1$ generic fixed first coordinates, giving rational functions of the second. A numerator and denominator in the first variable of degrees at most $N_1$ are determined as a ratio by these samples: the homogeneous linear interpolation equations have a nonzero solution over $\mathbb C(z_2)$, by their dimensions; its denominator cannot vanish identically, and cross multiplication with the true ratio at generic second coordinate gives a polynomial of degree $\le 2N_1$ with all the sample points as zeros. Thus the ratios agree meromorphically. Clear denominators and divide out common polynomial factors in the coefficient vector. The resulting Laurent polynomial $P(z_1,z_2,z_3)$ defines $Z$ on the torus: the vector cannot vanish simultaneously even at a base point, because it is locally a holomorphic scalar times the nonvanishing holomorphic projective representative and a zero of that scalar would give a common divisorial factor (coprime polynomials have common zero set of codimension at least two). The polynomial has at least two terms since $Z$ is nonempty.

### The Laurent obstruction

Choose an edge of the convex hull of the exponent support of $P$, a primitive integer direction $p$ along it and a nonzero integer $b\perp p$ exposing it as the minimum face of $b\cdot m$. For a one-dimensional hull use the whole segment. Such a $b$ exists by rational polyhedral geometry. On

$$
 k=x+it b+z p,\qquad x\in p^\perp\cap\mathbb R^3,\quad t\to+\infty,
$$

after division by one edge monomial the leading expression is a nonconstant polynomial in $\exp(i|p|^2z)$ with nonzero constant term, independent of $x$. All other terms are exponentially small for bounded $z$, uniformly in real $x$. Pick a zero $z_0$ of that expression. Rouché's theorem on shrinking circles, using its finite order, gives a zero within $O(e^{-ct})$ of $z_0$ for each $x$ (exactly $z_0$ if there are no other terms). By (2), for **every** $x$ some $n\in\mathcal L$ then has

$$
 |(x+it b+z_0p+n)^2|\le M_0+1
 \tag{14}
$$

for large $t$; the change in the square is exponentially small times $O(t)$ by the real part bound at the actual root.

This is impossible. Sum the areas allowed by (14) over $n$ for $x$ in a fundamental parallelogram of $\mathcal L\cap p^\perp$. Grouping $n$ by its projection on $p$, the translates tile the perpendicular plane in each group. In orthonormal coordinates along $p,b$ and a third axis, the first coordinate is $a+iA$, with $a$ ranging over a fixed shifted arithmetic progression of positive spacing and $A$ fixed. The other two are $y+iS,w$ with $S=t|b|$ and $y,w$ real. The imaginary part in (14) restricts $y$ to length $O(S^{-1})$ about $-aA/S$; the real part requires $|a|\le S+O(1/S)$, so $y$ is bounded, and $w^2=S^2-a^2+O(1)$. There are $O(1)$ endpoint values with $||a|-S|\le1$ contributing $O(1/S)$ in all. For the others the allowed length of $w$ is $O((S^2-a^2)^{-1/2})$, summing to $O(1)$ by comparison to the integral or summing $(S j)^{-1/2}$ in unit bins of distance $j$ from the endpoints. Total area is $O(1/S)$, contradicting coverage of the parallelogram. This completes the fixed-energy argument.

## 7. Counting orbits on one disk

Suppose there were three different component orbits in the joint Bloch variety. For each let $Y_i$ be the union of its translates. These are closed analytic hypersurfaces: distinct irreducible components of an analytic set form a locally finite family. Choose one point of each with energy $\lambda_i$ and join those energies to a common $\lambda_*$ by compact paths in $\mathbb C^*$. For each $i$ the slice $X_i=(Y_i)_{\lambda_i}$ is a nonempty periodic hypersurface, since it is locally given by restricting one equation and cannot be the entire slice by (2). Make the choices in Sections 3–4 at a common sufficiently large scale for these finitely many slices, using uniform coarse bounds on the energy paths and the dielectric homotopy. By Sections 4–6 each $X_i$ hits the same isolated starting disk. The disk boundary is free throughout each energy path, so each $Y_i$ hits it at $\lambda_*$. Here and below a hit of the disk means a point in its interior, not on its boundary.

On this disk count zeros of the elliptic pencil

$$
 D\times(\varepsilon_t^{-1} D\times\cdot)-\alpha D(D\cdot\cdot)-\lambda_* I,
 \qquad \varepsilon_t=1+t(\varepsilon-1),\quad 0\le t\le1.
$$

This is a holomorphic family in $k$, continuous in $t$, from periodic $H^2$ to $L^2$, Fredholm of index zero by ellipticity and deformation to constant coefficients. Its divergence equation and (6) exclude nonzero divergence on a neighborhood of the disk. Thus its noninvertibility set is precisely the physical one there. No boundary roots occur by (2). The zero count with analytic determinant multiplicities is constant under the homotopy. Explicitly, one can eliminate a common complement of finitely many Fourier modes: the high-to-high compression is invertible by coercivity of its form, uniformly on this compact parameter set. The principal form controls $\|\nabla H\|_2^2$ by the curl and divergence identity with positive coefficients; lower order terms cost at most half this bound plus $C\|H\|_2^2$, absorbed by choosing the cutoff sufficiently high. Form inversion and elliptic regularity give the claimed inverse on $L^2$ to $H^2$ (the omitted low output is smooth). The remaining finite determinant is continuous in $t$ and holomorphic on a neighborhood of the disk in the joint variables, so the ordinary argument principle applies.

At $t=0$ each Fourier block has determinant $(d_m-\lambda_*)^2(\alpha d_m-\lambda_*)$, by the rank-one determinant formula, valid also at null vectors by polynomial identity. Only mode zero contributes, with count two since $d_0(K(q,s))=s$. Hence the count at $t=1$ is two. Each distinct $Y_i$ hitting the disk contributes at least one, even at a shared point: different global components cannot share a local hypersurface germ, each local irreducible equation divides the determinant, and none vanishes identically on the disk. Three orbits would therefore require count at least three. This contradiction proves the stated milestone.

The argument does not provide monodromy interchanging the two polarizations. It uses nonconstancy only for $\sigma>0$; thus it cannot distinguish a genuinely non-layered medium from the layered exceptions to the stronger question.
