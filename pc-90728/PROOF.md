# A logarithmic upper bound for the random honeycomb operator

**Partial result, not a solution of a full milestone.** Let $\nu$ be the infinite-volume density-of-states measure per site from PC-90728, for independent uniform $[0,1]$ bonds. There are constants $C,T_0<\infty$ such that

$$
\nu([-e^{-T},e^{-T}])\le C T^{-5/3}(\log T)^{1/3}\qquad(T\ge T_0).
$$

In particular $\nu(\{0\})=0$, $D(E)=\nu([-E,E])/2$, and the limit in Milestone 3 holds for $0<\alpha<5/3$. This estimate does not imply the statement for all $\alpha>0$.

The proof compares the logarithmic determinant of a large triangle with a product of partition functions of microscopic triangles. The signs agree for the determinant at zero; at positive imaginary energy a one-sided bound by a monomer-dimer partition function suffices. Adding rows to each side of a triangle reduces the number of boundary configurations needed in the comparison. The resulting loss for side length $L$ is $O(L^{4/3}(\log L)^{1/3})$ in expectation. The cost of moving an interior monomer to the boundary is $O(L)$ in the logarithm, outside an exponentially unlikely event.

## 1. Geometry

Use axial coordinates on an equilateral triangular lattice. The elementary faces, regarded as honeycomb vertices, are

$$
A_{ij}=\{(i,j),(i+1,j),(i,j+1)\},\quad
B_{ij}=\{(i+1,j+1),(i+1,j),(i,j+1)\}.
$$

Adjacency means sharing a side, so $A_{ij}$ has neighbors $B_{ij}, B_{i-1,j}, B_{i,j-1}$. Sending the faces to $(i-j,i+j)$ and $(i-j,i+j+1)$, respectively, identifies this lattice with the given brickwall, including its bipartition and translations.

Let $\Delta_L$ be the triangle $i,j\ge0$, $i+j\le L$ in the underlying triangular lattice, and take all elementary faces inside it. Its $A$ faces have $i+j\le L-1$ and its $B$ faces $i+j\le L-2$. There are $L^2$ faces in total, with $L$ more $A$ than $B$. The only faces incident to crossing edges are the $A$ faces with $i=0$, $j=0$ or $i+j=L-1$. Write $\partial_L$ for that set. A corner face can have more than one crossing edge.

For $U\subset\partial_L$ let $Z_L(U)$ be the sum of weights of perfect matchings after omitting $U$; the weight is the product of the corresponding bond variables. Call $U$ feasible if some such matching exists, equivalently $Z_L(U)>0$ almost surely. Every feasible $U$ has size $L$. One example omits all $A_{ij}$ with $i+j=L-1$ and matches all remaining $A_{ij}$ with $B_{ij}$.

On the graph with any feasible $U$ omitted, the square hopping block $K$ from $B$ to $A$ satisfies $|\det K|=Z_L(U)$. Indeed the symmetric difference of two perfect matchings consists of alternating cycles. A cycle of length $2m$ in the honeycomb encloses an even number $v$ of vertices: no omitted boundary face can be strictly inside, and the interior vertices are matched among themselves. If it encloses $f$ hexagons and the disk bounded by the cycle has $e$ edges including the boundary, then $6f=2e-2m$ and $v+2m-e+f=1$. Hence $v=2f-m+1$, so $m$ is odd and the relative permutation sign is $+1$ on that cycle. This argument does not apply to arbitrary interior deletions, and no sign equality for such deletions is needed.

## 2. Free boundary on one triangle

For $0<\eta\le 1$ let $W_L(\eta)$ be the sum over all matchings $M$ inside $\Delta_L$ of

$$
 w(M)\eta^{k(M)},\qquad k(M)=\#\{\text{unmatched vertices outside }\partial_L\}.
$$

At $\eta=0$ use only $k=0$, so $W_L(0)=\sum_{U\text{ feasible}}Z_L(U)$. Set $h=\lceil (L\log L)^{1/3}\rceil$ and $R=L+3h$. We prove, for some fixed $a$ and all $L\ge2$,

$$
\mathbb E\log W_R(e^{-aR})\le \max_{U\text{ feasible}}\mathbb E\log Z_R(U)+C L^{4/3}(\log L)^{1/3}. \tag{1}
$$

First bound the effect of interior monomers. From any unmatched $B_{ij}$ insert the diagonal edge to $A_{ij}$. If this displaces an existing match, its other endpoint is $B_{i-1,j}$ or $B_{i,j-1}$. Continue from that unmatched $B$. The sum $i+j$ strictly decreases at each displacement, so this procedure ends at an unmatched $A$. Repeat until all $B$ are matched. Now from any unmatched $A_{ij}$ outside $\partial_L$ insert the edge to $B_{ij}$. Its displaced match is an $A$ with index sum larger by one. Continue until the displaced $A$ is in $\partial_L$, and leave it unmatched. Each of these two procedures uses at most $L$ new diagonal edges and decreases $k$ by at least one. Iteration gives a matching contributing to $W_L(0)$ in at most $k(M)$ paths. A fixed ordering can be used throughout to make the map deterministic.

The number of possible paths of one procedure, including its direction and its stopping point, is at most $e^{c_0 L}$ for a numerical $c_0$: there are at most $2 L^2$ starts, at most two choices per displacement, and at most $L$ insertions. Record the whole alternating path, including its last displaced edge when there is one. The operation is symmetric difference along that path, so the final matching and the list of paths recover the original. For given $k\ge1$, there are at most $e^{c_1 L k}$ possible lists, including their lengths.

Put $X_e=-\log t_e$, independent exponentials of rate one. The newly inserted bonds along a single path are distinct. On each fixed possible path the sum of their $X_e$ exceeds $bL$ with probability at most $2^L e^{-bL/2}$ by the exponential moment at $1/2$. For large fixed $b$, a union bound gives an event of probability $1-O(e^{-cL})$ on which every path has cost at most $bL$. On this event one path lowers the matching weight by a factor at most $e^{bL}$, since all removed bonds have weight at most one. Thus

$$
 W_L(e^{-aL})\le W_L(0)\left(1+\sum_{k\ge1}e^{-(a-b-c_1)Lk}\right).
$$

Choose $a>b+c_1+1$. On the exceptional event, the log ratio is bounded by $C L^2+\sum X_e$ over diagonal bonds, by counting all edge subsets and using the diagonal matching. This upper bound has second moment $O(L^4)$. Cauchy-Schwarz proves that the mean log ratio is bounded uniformly in $L$.

The uniform bound just proved also applies with $L$ replaced by $R$. To compare $W_R(0)$ with a deterministic boundary condition we first reduce the number of possibilities by adding rows.

### Rounding the boundary by adding rows

Grow $\Delta_L$ by $h$ rows on each of its three sides, one side at a time. Pushing one side outward by one elementary row, keeping the other two supporting lines fixed, increases the side length by one. The result is a translate of $\Delta_R$. Each unmatched boundary face of a matching counted by $W_L(0)$ is assigned to one incident side by a deterministic rule. Call such unmatched faces holes. We will extend this matching without removing any of its edges.

Suppose the current side length is $n$ and the next side to move is the diagonal $i+j=n$, after orienting and translating coordinates. The new row consists of $B_{j,n-1-j}$ for $0\le j<n$ and $A_{j,n-j}$ for $0\le j\le n$. The former are adjacent to the old boundary faces $A_{j,n-1-j}$, respectively. Match all holes assigned to this side to their new $B$ neighbors. Each remaining new $B$ at index $j$ can be matched to the new $A$ at index $j$ or $j+1$. Any unused new $A$ is a hole assigned to this same moving side. Holes assigned to other sides, including old corner holes, remain on those other sides and need no change. The description applies on any side by rotating the triangle through a multiple of $120$ degrees.

For the first row of this side let $b_0<\cdots<b_{p-1}$ be the indices of the new $B$ faces not matched to old holes. After one row the indices matched on the new $A$ row are precisely the indices to be routed in this manner at the next step. The number $p$ is unchanged. Set

$$
 c_i=i+h\left\lceil\frac{b_i-i}{h}\right\rceil,\qquad
 b_i(r)=\min\{b_i+r,c_i\},\qquad 0\le r\le h.
$$

Both $b_i+r$ and $c_i$ are strictly increasing in $i$, so $b_i(r)$ is strictly increasing. Each index increases by zero or one per step and stays in the allowed row. Thus these indices prescribe disjoint edges throughout the $h$ rows. At their end the nonhole indices are $c_i$ and all remaining indices on this side are holes. The sequence $(c_i-i)/h$ is nondecreasing with values in $\{0,\dots,\lceil n/h\rceil\}$. These assertions also cover $p=0$ with the empty list.

There are at most $(n+1)(n+1)^{1+\lceil n/h\rceil}$ possibilities for the rounded data on one side, by recording $p$ and the multiplicity of each value. Later rotations and side expansions do not move holes already assigned to a completed side. Their coordinates relative to the final triangle are determined by those rounded data and the fixed order of expansion. Hence all resulting omission sets on $\Delta_R$ form a deterministic family $\mathcal U$ satisfying

$$
 \log |\mathcal U|\le C(L/h)\log L.
$$

The map on matchings is injective since it preserves the restriction to $\Delta_L$. Let $J$ consist of all bonds inside $\Delta_R$ with at least one endpoint in the added rows; $|J|=O(Lh)$. The weight of each extended matching is at least the old weight times $\exp(-\sum_{e\in J}X_e)$. Conversely, restricting any matching counted by $W_R(0)$ to $\Delta_L$ gives one counted by $W_L(0)$ and at most $2^{|J|}$ extensions, all of no greater weight. Thus

$$
 W_R(0)\le 2^{|J|} W_L(0)\le 2^{|J|} e^{\sum_{e\in J}X_e}\sum_{U\in\mathcal U} Z_R(U).
$$

### Concentration over the rounded data

For feasible $U$, the function $f_U=\log Z_R(U)$ is 1-Lipschitz in each individual $X_e$, since each matching uses that bond at most once. In its martingale of successive exposures of the $X_e$, each difference has conditional law $g(X)-\mathbb E g(X)$ for a 1-Lipschitz $g$ and a rate-one exponential $X$. For an independent copy $X'$ and $|\lambda|<1$,

$$
\mathbb E e^{\lambda(g(X)-\mathbb E g(X))}
\le\mathbb E\cosh\!\left(\lambda(g(X)-g(X'))\right)
\le\mathbb E\cosh\!\left(\lambda(X-X')\right)=(1-\lambda^2)^{-1}.
$$

Here Jensen's inequality and exchangeability give the first bound. Iterating over at most $2R^2$ edges gives $\log \mathbb E e^{\lambda(f_U-\mathbb E f_U)}\le C L^2\lambda^2$ for $|\lambda|\le1/2$. Applying this to their maximum at $\lambda=\sqrt{(L/h)\log L}/(2L)$ yields

$$
 \mathbb E\max_{U\in\mathcal U}(f_U-\mathbb E f_U)\le C L\sqrt{(L/h)\log L}.
$$

Together with the log of the preceding comparison, the error is at most $C(Lh+L\sqrt{(L/h)\log L})$, which gives (1).

## 3. Reflection and comparison of determinants

In the rest of the proof rename the enlarged side $R$ as $L$; we use only side lengths obtained in this way. The bound (1) holds with $CL^{4/3}(\log L)^{1/3}$ after this change. Fix such an $L$ and choose a deterministic $U_*$ attaining the maximum on the right of (1). For each omitted face select one of its crossing edges, choosing just one also at corners. Tile $\Delta_{nL}$ by $n^2$ congruent triangles of side $L$. Orient copies of the chosen boundary pattern by coloring the coarse vertices $(Li,Lj)$ by $i+2j\pmod3$ and mapping the three vertices of the template to the corresponding colors in each tile. Adjacent copies are reflections across their common side because the isometries agree on both endpoints. Hence selected crossing bonds agree from both sides, including the choice at a corner. If a selected crossing bond leaves $\Delta_{nL}$ omit its interior endpoint. Call the resulting set of omissions $V$. They are all boundary faces of the large triangle.

The matching in every tile, together with all selected internal seam bonds, is a perfect matching of $\Delta_{nL}\setminus V$. The determinant sign argument in Section 1 applies on that large triangle. For its square block $K$ of size $m$ and singular values $s_1,\ldots,s_m>0$,

$$
\mathbb E\log |\det K|\ge n^2\mathbb E\log Z_L(U_*)-n^2 L. \tag{2}
$$

This follows by restriction to the indicated configurations, with at most $n^2 L$ seam bonds, each having expected log weight $-1$. Reflection preserves the law of the interior weights. The pattern is deterministic and unrelated to the actual values of the seam bonds.

For any $\eta>0$, Cauchy-Binet expands $\det(K^*K+\eta^2 I)$ as a sum of squares of $\eta^{m-j}\det K_{I,J}$ over all $j\times j$ minors. A matching of size $j$ has $2(m-j)$ unmatched vertices, so the monomer fugacity is $\sqrt\eta$. Taking the square root, bounding the Euclidean norm by the sum of absolute values and the minors by their permanents gives

$$
 \tfrac12\log\det(K^*K+\eta^2 I)\le \log\!\left(\sum_M w(M)(\sqrt\eta)^{2m-2|M|}\right).
$$

For $\eta\le1$ dropping the seam edges and restoring $V$ as unmatched boundary sites bounds the last partition function by $2^{3n^2L}\prod_{Q} W_Q(\sqrt\eta)$. Indeed, once the subset of seam edges is recorded, the restrictions to tiles determine the matching. All endpoints of removed edges and all restored faces are free in their tile; other boundary monomers can only increase their weight on removal of the fugacity. Each $W_Q$ has the law of $W_L$.

With $\eta=e^{-2aL}$, subtract (2) and apply (1) to obtain

$$
 \tfrac12\mathbb E\sum_{j=1}^{m}\log(1+\eta^2/s_j^2)\le C n^2 L^{4/3}(\log L)^{1/3}. \tag{3}
$$

## 4. Infinite volume

The empirical eigenvalue measure on $\Delta_{nL}\setminus V$ gives weight $1/(2m)$ to each $\pm s_j$. Its expectation converges weakly to $\nu$ for fixed $L$ as $n\to\infty$. For a fixed power of the operator, diagonal entries agree with the infinite-volume ones outside a boundary layer of bounded thickness. This layer contains $O(nL)$ faces for each fixed power, whereas $2m=(nL)^2-O(nL)$. There are equally many sites on the two sublattices, the law is translation invariant within each, and all operators have norm at most three. Convergence for continuous functions now follows by polynomial approximation.

Divide (3) by $m$ and account for its factor $1/2$. Pass to the limit with the continuous truncations $\min\{R,\log(1+\eta^2/x^2)\}$, using value $R$ at zero, and then let $R$ tend to infinity. This gives

$$
 \int \log(1+e^{-4aL}/x^2)\,\nu(dx)\le C L^{-2/3}(\log L)^{1/3}.
$$

In particular there is no atom at zero. For $T$ large take the enlarged length corresponding to the original length $\lfloor T/(8a)\rfloor$, so $L\asymp T$ and $L\le T/(4a)$. The integrand on $[-e^{-T},e^{-T}]$ is at least $2T-4aL\ge T$. The stated bound follows. Symmetry under the sublattice sign change gives the formula for $D$.

For comparison, the elementary one-site lower bound has explicit constant $D(E)\ge\pi E^3/30$ for $0<E\le1$. Indeed the spectral mass of $[-E,E]$ at a site $u$ is at least $(1-\|H\delta_u\|^2/E^2)_+$ by the spectral theorem. The three incident weights are independent uniforms, so integrating in the positive octant of the ball of radius $E$ and dividing by two gives $\frac{\pi}{4}\int_0^E (1-r^2/E^2)r^2\,dr=\pi E^3/30$.

## 5. A separate spectral averaging estimate away from zero

A radial variable removes the need for monotonicity in an individual bond. For every $0<u<v$,

$$
 \nu([u,v])\le \tfrac32\log(v/u).
$$

Use the same finite graph as in Section 4. In each row $a$ of $K$ let $r_a$ be the maximum of the $d_a$ bond weights present, where $1\le d_a\le3$. Conditional on the row divided by $r_a$ and on all other rows, $r_a$ has density $d_a r^{d_a-1}$ on $(0,1)$: split the cube by the unique maximizing coordinate and use the ratios to that coordinate. Distinct rows use disjoint variables.

Let $f$ be a smooth nondecreasing function from zero to one with derivative compactly supported in $(0,\infty)$ and put $F=\sum_j f(s_j)$. Simultaneously scaling all the rows gives

$$
 \sum_j s_j f'(s_j)=\sum_a r_a\partial_{r_a} F.
$$

For justification even at multiple eigenvalues, $F=\operatorname{Tr} g(K^*K)$ with $g(x)=f(\sqrt x)$ smooth at zero. Approximation of $g$ and its first derivative on a compact interval by polynomials and their derivatives gives the trace differentiation rule by the product rule and cyclicity. For a fixed row direction, increasing $r_a$ adds a positive rank-one matrix to $K^*K$. By eigenvalue interlacing $F$ is nondecreasing and $F(1)-F(0)\le1$ in this row variable. Therefore the conditional expectation of $r_a\partial_{r_a}F$ is at most $d_a\int_0^1 F'(r)\,dr\le3$. Dividing by $2m$ and passing to infinite volume with the continuous test function $x f'(x)$ extended by zero for $x\le0$ gives $\int_{(0,\infty)} x f'(x)\,\nu(dx)\le3/2$. By taking $f'$ proportional to an arbitrary nonnegative smooth compactly supported function there, we get $x\nu(dx)\le(3/2)\,dx$ on $(0,\infty)$. This proves the estimate. In particular the measure is absolutely continuous off zero, and Section 4 rules out the remaining possible atom.

## Limitation

The deterministic augmentation estimate restricts $L$ to order $T$. Even replacing $L^{4/3}(\log L)^{1/3}$ in (1) by a surface-order error $O(L)$ would only produce a bound of order $T^{-2}$ by this argument. A sufficient new input for Milestone 3 would be that for each $\varepsilon>0$, the expected free-boundary log excess $\mathbb E\log[W_L(e^{-L^\varepsilon})/W_L(0)]$ is $O_\varepsilon(L^{3/2})$. The other steps would then allow $L$ of arbitrarily large polynomial order in $T$.
