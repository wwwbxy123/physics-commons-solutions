# Positive-temperature checkerboard order in the strong-coupling Holstein model

## 1. Statement

Let $\Lambda=(\mathbb Z/L\mathbb Z)^2$, $L\ge4$ even, with each unordered nearest-neighbor bond counted once. Use the full grand-canonical Fock spaces of PC-90726 [1], with two fermion modes and one harmonic oscillator at each site. Put $q_i=n_{i\uparrow}+n_{i\downarrow}-1$ and $\eta_i=(-1)^{i_1+i_2}$. We consider

$$
 H=-t\sum_{\{i,j\},\sigma}(c_{i\sigma}^\dagger c_{j\sigma}+c_{j\sigma}^\dagger c_{i\sigma})
 +g\sum_i q_i(b_i+b_i^\dagger)+\omega_0\sum_i b_i^\dagger b_i,
 \qquad Q=|\Lambda|^{-1}\sum_i \eta_i q_i .
$$

**Theorem 1 (Milestone 1).** There are absolute constants $S_0<\infty$, $\tau_0>0$, $A<\infty$ such that, writing

$$
 E_p=g^2/\omega_0,\quad S=g^2/\omega_0^2,\quad \tau=t/E_p,\quad b_*=\max(S,\tau^{-2}),
$$

whenever $S\ge S_0$, $0<\tau\le\tau_0$ and $\beta E_p\ge 10 A b_*$,

$$
 \liminf_{L\to\infty,\ L\ \mathrm{even}}\frac{\operatorname{Tr}(Q^2 e^{-\beta H})}{\operatorname{Tr}(e^{-\beta H})}\ \ge\ \frac12 .
$$

In particular this holds for every sufficiently large finite inverse temperature at each such triple. The phonons are dispersionless, the hopping has zero flux, and no density interaction has been added. This is a partial answer: the small-hopping assertion for *every* displacement and the full question in [1] remain open here.

### Strategy

An expansion only within the oscillator vacuum manifold need not be uniform in $S$: in units of $E_p$ the oscillator gap is $1/S$ while the ordering energy is of order $\tau^2$. We first obtain a common normal form by two different local unitary transformations, with a common estimate at their meeting point.

* If $\tau^2 S\le\sqrt\tau$, remove the hopping between low energy pairs and two singly occupied sites to first order. On the vacuum sector the diagonal part at second order is the ordering interaction. The pair exchange is small for large $S$; the other terms are estimated as quadratic forms.
* If $\tau^2 S\ge\sqrt\tau$, rotate the electronic bands at fixed phonon position, with a smooth local extension outside the separated-band region. Recenter the wells at the stationary field of the *entire* ordered electronic energy. This last step avoids a linear force whose accumulated cost need not be small on a time interval of length $S$.

In either case the remainder is small in a local relative form norm with scalar error $o(1)/b_*$ per site. We use time slabs of length comparable to $A b_*$ in scaled units. An analytic inclusion-exclusion bound on each active kernel gives a dilute gas of defects. A signed contour argument on the space-time torus takes care of both fermionic signs and winding. A finite oscillator compression is used only *after* the transformations, with estimates independent of its dimension; we prove convergence back to the full trace.

All subset signs in sums allow equality. Constants denoted by $C$ may change from one inequality to the next. They are independent of the torus, $S\ge1$, and sufficiently small $\tau>0$. A subscript $R$ allows dependence on the specified fixed weight $R$. All arguments are analytic; the supplemental checks are not assumptions of the proof.

## 2. Coordinates and the required normal form

Represent the oscillator by $\phi_i=-(b_i+b_i^\dagger)/(2\sqrt S)$ in the Schrödinger representation. Adding $|\Lambda|$ to $H/E_p$ gives

$$
 H^{\rm in}=H_0(1)+\tau\sum_e V_e,\quad
 V_{ij}=-\sum_\sigma(c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma}),
$$
$$
 H_0(m)=\sum_i h_i(m),\quad h_i(m)= -\frac{\partial_i^2}{4S^2}+(\phi_i-m q_i)^2-\frac1{2S}+P_i^{\rm s},\qquad P_i^{\rm s}=1-q_i^2.
 \tag{1}
$$

Here $\partial_i=\partial/\partial\phi_i$. A *pair state* means either electronic occupation 0 or 2, with charge $-1$ or $+1$. A single has energy penalty one. In each electronic sector the displaced oscillator has spectrum $l/S$, $l=0,1,\dots$, before the penalty. Define the diagonal projection $D_{ij}$ onto $q_i=q_j=1$ or $q_i=q_j=-1$. Under staggering, this penalizes an Ising disagreement between pair states. Write $H_{0,Y}=\sum_{i\in Y} h_i(m)$ and $D_Y=\sum_{e\subset Y} D_e$.

Our symmetry $\mathcal C$ is the unitary sending $\phi_i\mapsto-\phi_i$, $c_{i\sigma}\mapsto i_{\rm c}\eta_i c^\dagger_{i\sigma}$, where $i_{\rm c}=\sqrt{-1}$. This is particle-hole symmetry composed with a constant gauge change. It is a product of parity-even site maps: in the on-site order $|0\rangle,|\uparrow\rangle,|\downarrow\rangle,|2\rangle=c_\uparrow^\dagger c_\downarrow^\dagger|0\rangle$, take the phases so $|0\rangle\leftrightarrow |2\rangle$ with phase one, $|\uparrow\rangle\mapsto-i_{\rm c}\eta_i |\downarrow\rangle$, $|\downarrow\rangle\mapsto i_{\rm c}\eta_i |\uparrow\rangle$. In the translated Hermite basis the oscillator reflection sends level $l$ to level $l$ at the opposite center with factor $(-1)^l$. In particular the two pair vacua have identical phases. Each $V_e$ is invariant since $\eta_i\eta_j=-1$ on a bond. Locality below means locality in the even CAR algebra with the indicated oscillators. Operators on disjoint supports of this kind commute.

**Lemma 2 (weighted normal form).** Fix $R>1$ and $\epsilon>0$. For $S$ sufficiently large and $\tau$ sufficiently small, uniformly for every even torus, there is a unitary $U$ such that up to a scalar

$$
 U^* H^{\rm in} U=H_0(m)+J D_\Lambda+\sum_X\Phi_X=:H^{\rm nf},
 \qquad \tfrac12<m<\tfrac32,\qquad \tau^2/3\le J\le 2\tau^2 . \tag{2}
$$

Here $X$ ranges over nonempty spatially connected sets. The $\Phi_X$ are Hermitian forms on $X$, even, invariant under $\mathcal C$ on $X$. For all $Y\subset\Lambda$ and all form vectors on $Y$,

$$
 \sum_{X\subset Y}R^{|X|}\big|\langle\psi,\Phi_X\psi\rangle\big|
 \le \epsilon\left\langle\psi,\left(H_{0,Y}+J D_Y+|Y|/b_*\right)\psi\right\rangle . \tag{3}
$$

The form domain is that of $H_0(m)$, and $\|U^*Q U-Q\|\le C\tau$. The notation $h_i(m)$ in (1) includes the single penalty; $H_{0,Y}$ in (3) uses the same $m$ as in (2), including when $m$ depends on the ambient torus.

The two constructions proving the lemma are in Sections 3–4. The freedom to take $R$ large before choosing model parameters is important.

## 3. When $\tau^2 S\le\sqrt\tau$

Here $m=1$, $b_*=\tau^{-2}$ and we suppress $m$. On a bond $e$ write $h_e=h_i+h_j$ and let $P_e$ be the spectral projection of $h_e$ onto $[0,1/2)$. Its vectors have pair occupations at both sites, and $V_e P_e$ takes values in the sector with two singles, of energy at least 2. Set

$$
 C_e=\int_0^\infty e^{-v h_e} V_e P_e e^{v h_e}\,dv,\quad
 K_e=C_e-C_e^*,\quad V_e^{\rm od}=V_e P_e+P_e V_e .
$$

The integrand has norm at most $\|V_e\|e^{-3v/2}$, and $[h_e,C_e]=V_e P_e$, by integration on spectral matrix elements. More explicitly $P_e$ has finite rank and each eigenvector of energy $E<1/2$ is sent by $C_e$ to $(h_e-E)^{-1}V_e$ applied to it, on the two-single sector. Thus $K_e$ preserves the domain and $[h_e,K_e]=V_e^{\rm od}$ is bounded. These are even local constructions respecting $\mathcal C$.

Let $K=\sum K_e$, $V=\sum V_e$, $V^{\rm od}=\sum V_e^{\rm od}$. Use $U=e^{-\tau K}$. The expansion of $U^* H^{\rm in}U$ is

$$
 H_0+\tau\sum_e(1-P_e)V_e(1-P_e)
 +\tau^2\sum_{e,f}[K_e,V_f-V_f^{\rm od}/2]+\mathcal R_{\ge3}. \tag{4}
$$

The first-order terms have weighted absolute form sum at most $C_R\tau H_{0,Y}$ on any $Y$, since $1-P_e\le 2h_e$. The higher remainder admits a connected decomposition with $\sum_{X\ni i}R^{|X|}\|\mathcal R_{\ge3,X}\|\le C_R\tau^3$. Indeed the expansion of $H_0$ starts with the bounded commutator $-V^{\rm od}$; at order $l$ both expansions have $l$ bond labels and coefficients bounded by $1/(l-1)!$. A nonzero nested commutator requires each additional bond to meet the preceding union. The number of ordered bond sequences containing a fixed site is at most $C^l(l-1)!$: the starting bond is within distance $l$ of the site, giving at most $C(l+1)^2$ choices, and after $j$ bonds at most $4(j+1)$ choices remain for the next. Each norm is at most $C^l$, support size at most $l+1$. This proves convergence for small $\tau$, as well as the restricted bound for every $Y$. The expansion itself follows by differentiating the bounded-unitary conjugation, using the bounded first commutator with $H_0$.

### The second-order splitting

For each overlapping pair $e,f$ put $X=e\cup f$, and write $P$ for the vacuum-pair projection on all of $X$ (zero energy). Matrix elements of the second-order term between $P$ vectors are zero if $e\ne f$: one hop toggles the two endpoint parities, and $K_e$ and $V_e^{\rm od}$ have the same parity toggles as $V_e$. For $e=f$, $K_e P=h_e^{-1} V_e P$ on the two-single sector, and $P K_e=-(K_e P)^*$. Since $(V_e-V_e^{\rm od}/2)P=V_eP/2$, the compressed coefficient is

$$
 -P V_e h_e^{-1} V_e P.
$$

It is zero on equal pair charges. On opposite charges its diagonal entries are $-j$ and the off-diagonal entries have modulus at most $j_\perp$, where

$$
 j=2\int_0^\infty e^{-2v-2S(1-e^{-v/S})}\,dv,
 \quad j_\perp=2\int_0^\infty e^{-2v-2S(1+e^{-v/S})}\,dv.
 \tag{5}
$$

In fact either spin can hop from the doubly occupied to the empty site, giving two orthogonal spin intermediates. Between the hops the oscillator centers are zero. A site vacuum centered at $q=\pm1$ is the coherent state of real amplitude $-\sqrt S q$ for the unshifted oscillator. Expanding it in number states, the matrix element of $e^{-v b^\dagger b/S}$ between centers $q,q'$ is $\exp[-S(1-qq'e^{-v/S})]$. Multiplying over the two sites and integrating with the two-single penalty proves (5), independently of the exchange sign. In particular $1/2\le j\le1$ by $1-e^{-v/S}\le v/S$, and $j_\perp\le e^{-2S}$.

Set $J=\tau^2 j$. Extract $J(D_e-1)$ from the terms $e=f$, keeping the scalar separately. Each residual second-order term is $\tau^2 B_X$ with $\|B_X\|\le C$ and $\|P B_X P\|\le C e^{-2S}$. As $1-P\le S H_{0,X}$ for $S\ge1$, for unit vectors

$$
 |\tau^2\langle B_X\rangle|\le C\tau^2 e^{-2S}+C\tau^2\sqrt{S\langle H_{0,X}\rangle}
 \le C\bigl(e^{-2S}+\sqrt{\tau^2 S}\bigr)(\tau^2+\langle H_{0,X}\rangle).
$$

There are boundedly many such terms per site, each on at most three sites. Equations (4)–(5) therefore imply (3) with a factor bounded by $C_R(\tau+\tau^{1/4}+e^{-2S})$. Finally $\|[K,q_i]\|\le C$ because only incident bonds contribute; integrating the derivative of the unitary conjugation gives the observable estimate. This proves Lemma 2 in the first range.

## 4. When $\tau^2 S\ge\sqrt\tau$

In this range even low phonon levels need not be separated on the scale of the electronic ordering interaction. We work in position coordinates and use an electronic unitary depending on the coordinates. No semiclassical replacement of an oscillator is made.

### 4.1. A smooth local electronic rotation

Use $\mathrm d\Gamma$ for second quantization of a one-particle matrix summed over both spins, and $\Gamma$ for the corresponding unitary action on Fock space. Write $F=\operatorname{diag}(-2\phi_i)$ and let $T$ be minus the nearest-neighbor adjacency matrix. The multiplication part of $H^{\rm in}$ is, apart from the zero-point constant,

$$
 \sum_i (1+\phi_i^2+2\phi_i)+\mathrm d\Gamma(F+\tau T).
$$

We construct a real orthogonal $O(\phi)$ acting on sites, the same for both spins. The construction applies also to every induced subgraph. Call a coordinate good if $\big||\phi_i|-1\big|\le1/8$, and use the larger open condition $\big||\phi_i|-1\big|<1/4$ for the construction near the wells.

First, when every coordinate is in the larger set, let $P_0$ be the projection on $\{i:\phi_i>0\}$, and let $P(\tau)$ be the projection onto the negative band of $F+\tau T$. It is the contour integral of the resolvent on $|\zeta+2|=1$, with the usual factor $1/(2\pi i_{\rm c})$. The distance to the unperturbed spectrum is at least $1/2$ there and $\|T\|\le4$, so the Neumann series is uniform at small $\tau$. Define

$$
 W=P P_0+(1-P)(1-P_0),\qquad
 O_{\rm loc}=W\big(1-(P-P_0)^2\big)^{-1/2}.
$$

For real small $\tau$, $W^* W=1-(P-P_0)^2$ commutes with $P_0$, and $P W=W P_0$, so $O_{\rm loc}$ is real orthogonal and sends $P_0$ onto $P$. Its logarithm near the identity is real skew-symmetric. Thus $O_{\rm loc}^T(F+\tau T)O_{\rm loc}$ has no matrix entries between sites of opposite field signs.

For the extension, expand $\log O_{\rm loc}$ in $\tau$ and group each coefficient by the set $X$ of vertices visited by its walks. Multiply each group by $\prod_{i\in X}\chi(\phi_i)$, where $\chi$ is a fixed real even smooth cutoff equal to one on the good set, supported strictly inside the larger set. Extend by zero and exponentiate the resulting skew matrix $K(\phi)$ to get $O=e^K$. Thus $O$ is defined on all configurations, irrespective of small fields or eigenvalue crossings outside the separated bands. We use $U=\Gamma(O)$ acting pointwise.

We record the details ensuring locality, symmetry and uniformity of these operations. Write

$$
 O^T(F+\tau T)O= F+\sum_{l\ge1}\tau^l\sum_X B_{l,X},\qquad
 O^T\partial_i O=\sum_{l\ge1}\tau^l\sum_{X\ni i} G_{i,l,X}, \tag{6}
$$

where $\partial_i O$ differentiates only the matrix. The sets in each sum are connected with $|X|\le l+1$. Each matrix is supported on its indicated sites, depends only on their coordinates, and is obtained by the same rule in any induced graph containing them. The following uniform majorant holds for some $C<\infty$:

$$
 \sup_a\sum_{X\ni a}\left(\|B_{l,X}\|_{(2)}+\sum_{i\in X}\|G_{i,l,X}\|_{(0)}\right)\le C^l . \tag{7}
$$

Here the norm sums entrywise suprema over all coordinate values, and for subscript 2 includes the same sums for all first and second partial derivatives.

To see this, on the larger set, the $l$th resolvent coefficient is $(\zeta-F)^{-1}[T(\zeta-F)^{-1}]^l$. Each matrix entry is a sum over walks of length $l$ linking its indices, with each visit supplying a diagonal factor bounded by 2. Its first two derivatives cost at most $C(l+1)^2$ extra per walk after summing over differentiated coordinates. The same bounds apply after the contour integral. Zeroth-order factors $P_0,1-P_0$ are diagonal and constant within each sign region. Matrix products concatenate walks. In the formula for $W-I=(P-P_0)(2P_0-1)$, and the series for the inverse square root, logarithm and exponential, positive-order factors have at least one step. In any product at total order $l$, the ordered decompositions into positive orders number at most $2^{l-1}$, with scalar coefficients bounded exponentially in the number of factors. Applying this bound successively to the fixed number of series operations keeps a bound $C^l$ per walk. The cutoff and up to two differentiations cost at most additional polynomial factors in $l+1$, absorbed in $C^l$. A coefficient of positive order involving the unbounded $F$ has at least one nonempty rotation walk meeting its diagonal factor, hence the coordinate multiplied there is bounded on that term's support. The derivative in $G$ requires that the walk visit $i$. Finally there are at most $(l+1)4^l$ walks through any specified site. This proves (7), including absolute convergence in the norms used here. These estimates also give $\|O-I\|\le C\tau$ in operator norm, using the row and column sums.

Grouping by exact visited set preserves identities that hold in every induced graph: restrict first to the induced graph on $X$ and subtract the terms of proper subsets (embed their matrices by zero). Equivalently this is finite inclusion-exclusion. In particular the groups of the logarithm before the cutoff are skew-symmetric, and those of $B_{l,X}$ are symmetric and traceless because conjugation preserves trace and $T$ has zero trace on every induced subgraph. If all fields of $X$ are good, $B_{l,X}$ preserves the two sign blocks, by the same restriction argument before and after the cutoff. The $G_{i,l,X}$ are real skew-symmetric.

Write $D_\eta=\operatorname{diag}(\eta_i)$. Since $F(-\phi)+\tau T=-D_\eta(F(\phi)+\tau T)D_\eta$, reversal of the fields sends the band projection to $D_\eta(1-P)D_\eta$ and likewise for $P_0$. Hence $O(-\phi)=D_\eta O(\phi)D_\eta$, also after extension, and $B_{l,X}(-\phi)=-D_\eta B_{l,X}(\phi)D_\eta$. A one-particle matrix $B$ transforms under electronic particle-hole conjugation by

$$
 \mathrm d\Gamma(B)\longmapsto 2\operatorname{tr}B-\mathrm d\Gamma(D_\eta B^T D_\eta).
$$

This follows directly from the CAR. Applied to $K$ and $B_{l,X}$, it proves invariance of $U=e^{\mathrm d\Gamma(K)}$ and of each electronic multiplication term under $\mathcal C$. The whole construction is translation covariant.

### 4.2. The kinetic terms from the rotation

Define $A_i=\mathrm d\Gamma(O^T\partial_i O)$. The transformed oscillator kinetic form replaces $\partial_i$ by $\partial_i+A_i$, by differentiating the exterior powers. The added terms are the two cross terms and $\|A_i\psi\|^2$, all with prefactor $1/(4S^2)$. These are local forms on the walk supports in (6) or on unions of two such supports through $i$. They are even and invariant termwise: under $\mathcal C$, $\partial_i$ changes sign and so does each summand of $A_i$ (differentiate the transformation for $O$). Group conjugate terms to make the forms Hermitian. For any $m\in[15/16,17/16]$ and any $Y$ the weighted sum of their absolute forms is at most

$$
 C_R\tau\big\langle H_{0,Y}+|Y|/S\big\rangle . \tag{8}
$$

Here and below $\langle\cdot\rangle$ in form bounds denotes evaluation in a unit vector on $Y$. Indeed $\|\mathrm d\Gamma(B)\|\le2\sum_{ij}|B_{ij}|$, and (7) bounds the sum of the weighted coefficient norms at $i$ by $C_R\tau$; the product terms use $R^{|X\cup X'|}\le R^{|X|+|X'|}$. Use $2ab\le a^2+b^2$ with $a=\|\partial_i\psi\|/(2S)$, $b=1/(2S)$ and note $a^2\le\langle h_i(m)\rangle+1/(2S)$. The bounds on $O$ and its derivatives also show for each finite volume that $U,U^*$ preserve the form domain. The displacement from the unrotated observable is small: $U^*c_{i\sigma}U$ is a linear combination with coefficient vector at distance $O(\tau)$ from the corresponding unit vector uniformly in $\phi$. By the CAR this bounds the operator norm difference too, giving $\|U^* Q U-Q\|\le C\tau$.

### 4.3. Stationary recentering and the ordering term

For a sign assignment $s_i=\pm1$ on $X$, define the electronic energy coefficient in its pair configuration by

$$
 f_{l,X}(s;\phi)=\sum_{i\in X}(1+s_i)(B_{l,X}(\phi))_{ii}.
$$

When every site is good and $s_i=\operatorname{sign}\phi_i$, this pair configuration is an eigenvector of $\mathrm d\Gamma(B_{l,X})$ with that eigenvalue: the entire positive-field block is filled for both spins and the other block empty. Also $f_{l,X}(-s;-\phi)=f_{l,X}(s;\phi)$ by tracelessness and the symmetry of (6).

For good fields the first-order coefficient on the matching configuration is zero: the diagonal of $T$ is zero and the commutator with the diagonal $F$ has zero diagonal. At order two, for a field $\phi=ms$ with $m\in[15/16,17/16]$ one has

$$
 f_{2,X}(s;ms)=\begin{cases}
 -1/(2m),&X=\{i,j\}\text{ a bond with }s_i\ne s_j,\\
 0,&\text{otherwise}.
 \end{cases} \tag{9}
$$

Indeed diagonal terms require a closed two-step walk, hence one bond. On two equal-sign sites the occupied trace is empty or the entire trace, giving zero. On opposite sites the occupied energy including both spins is $-2\sqrt{4m^2+\tau^2}$; its second-order coefficient gives (9).

For the ordered reference, set

$$
 f^0_{l,X}=f_{l,X}(\eta;m\eta),\qquad
 g_{l,X,i}=\eta_i\,\partial_{\phi_i} f_{l,X}(\eta;m\eta),\qquad
 g(m)=\sum_{l\ge1}\tau^l\sum_{X\ni i}g_{l,X,i}.
$$

The last sum is independent of $i$ since translating the lattice changes the checkerboard by at most a global sign. From (7) and the first-order vanishing in a neighborhood of the reference, $|g(m)|+|g'(m)|\le C\tau^2$. There is therefore a unique choice in the indicated interval solving

$$
 2(m-1)+g(m)=0.
$$

This $m=1+O(\tau^2)$ may depend on the torus; the bounds do not. With $r_i=\phi_i-mq_i$ the change from $h_i(1)$ to $h_i(m)$ leaves $2(m-1)q_i r_i+(m-1)^2 q_i^2$. The linear term cancels the sum of the ordered tangents. The last term is a scalar minus $(m-1)^2 P_i^{\rm s}$, a negligible one-site form after removing the scalar.

Set $J=\tau^2/(2m)$. In addition to the kinetic terms and the one-site remainder, the residual forms in (2) are the following multiplication operators, with the constants $\tau^l f^0_{l,X}$ removed:

$$
 R_{l,X}=\tau^l\left(\mathrm d\Gamma(B_{l,X})-f^0_{l,X}-\sum_{i\in X}g_{l,X,i}\,q_i r_i\right)
 -\mathbf1_{\{l=2,\ X=e\text{ a bond}\}} J D_e . \tag{10}
$$

They are symmetric under $\mathcal C$; in particular $q_ir_i$ is unchanged. We give the relative bound in detail to account for fields far from either well and possible local excitations.

At fixed $\phi$ put $L_X=\sum_{i\in X}(P_i^{\rm s}+r_i^2)$. When all fields in $X$ are good, split the electronic space into the matching pair configuration and its orthogonal complement. This reduces (10) by block preservation in (6). On the complement, $L_X\ge c_0>0$ for an absolute constant: there is a single or a mismatched sign. If some field in $X$ is not good then $L_X\ge c_0$ on the entire space, using $|m-1|\le 1/16$. On either of these high-energy spaces the constant and bounded matrix terms are controlled by a constant times $L_X$, as are the linear terms by $|r_i|\le 1+r_i^2$. Including the coefficients, each such bound has a prefactor at most $\tau^l$ times the norms in (7) and a polynomial in $l+1$, plus $C\tau^2$ on the designated bonds at order two.

On the matching configuration with good fields, Taylor expand $f_{l,X}(s;\phi)$ about $ms$. The line segment is inside the good box, and the quadratic remainder is bounded by the derivative majorants in (7) times $\sum_{i\in X}r_i^2$. If $s=\pm\eta$ throughout $X$, the constant and linear terms cancel exactly by the definition of $f^0,g_{l,X,i}$ and the sign symmetry. Otherwise $D_X\ge1$ by connectedness. At order one the whole expression on this configuration is zero. At order two the constant still cancels by (9) and the subtraction of $J D_e$. A linear mismatch at that order is bounded using

$$
 \tau^2 |r_i|\mathbf1_{\{D_X\ge1\}}\le \tfrac12\tau(r_i^2+\tau^2 D_X).
$$

At orders $l\ge3$ the constant and linear mismatches together are bounded by $\tau^l D_X$ times the same majorants up to polynomial factors, since $|r_i|$ is bounded on this configuration. Summing the two-space form bounds with $R^{|X|}$ is legitimate by (7); to sum $D_X$, charge each bond to one of its sites, using $\tau^l/J\le 3\tau^{l-2}$ for $l\ge3$. Thus the absolute weighted sum of (10) on $Y$ is bounded by

$$
 C_R\tau\big\langle H_{0,Y}+J D_Y+|Y|/S\big\rangle,
$$

using $L_Y\le H_{0,Y}+|Y|/(2S)$ as forms. This also bounds the one-site remainder. Finally in the present range $\tau/S\le\sqrt\tau/b_*$: if $b_*=S$ it follows from $\tau\le1$, and otherwise from $\tau^2 S\ge\sqrt\tau$. Combining with (8) proves (3), completing Lemma 2. $\square$

## 5. The slab expansion

Fix a large absolute $A\ge 4$, to be chosen below. Use (3) with $\epsilon\le 1/(4A)$ and a large $R$ also to be chosen below. Take $\beta'=\beta E_p\ge10A b_*$ and $M=\lfloor\beta'/(A b_*)\rfloor$. Thus $M\ge10$ and the slab duration $b=\beta'/M$ satisfies $A b_*\le b\le2A b_*$. The number $M$ is fixed as $L\to\infty$ at each fixed inverse temperature.

### 5.1. Compression and convergence

At each site and in each electronic sector retain the oscillator levels $0,\ldots,K$ of (1) with the chosen $m$. This is a sitewise, parity-preserving, $\mathcal C$-invariant projection. Compress the **forms** of (2) to the tensor product of these spaces. Neither construction of the normal form was made with a cutoff. All local estimates in (3) hold upon this compression. Denote by $H_K$ the resulting finite matrix.

For fixed finite volume the Gibbs expectations of $Q^2$ for $H_K$ converge to those of $H^{\rm nf}$ as $K\to\infty$. Here are details. The finite spans used are nested and their union is a form core for $H_0(m)$ by its product spectral basis. Since (3) has relative bound less than one and $D_\Lambda$ is bounded, the form norms are equivalent after a scalar shift. Both forms have compact resolvent, by compactness of the form-domain embedding for $H_0(m)$ and the norm equivalence. By the min-max principle the ordered compression eigenvalues decrease to the full eigenvalues (approximate any finite-dimensional spectral subspace in the form norm). The traces converge by monotone convergence, with missing compressed eigenvalues assigned $+\infty$; finiteness follows from (3) and the oscillator traces. Also the compressed resolvents at a sufficiently negative real number converge strongly when extended by zero: their action is the orthogonal projection of the full solution in the shifted form inner product onto the compressed subspace. Uniform polynomial approximation on the common bounded resolvent interval, with the approximating polynomials zero at the origin, implies strong convergence of the heat operators. Strong convergence of positive operators together with trace convergence here gives trace-norm convergence: compress to a finite-rank projection capturing all but a small tail of the limiting trace; the two diagonal corners converge in finite dimension or have small trace, and each off-diagonal trace norm is at most the geometric mean of the two corner traces by factoring the square root. This justifies the assertion for every bounded observable, in particular $Q^2$.

### 5.2. An estimate that pays for active sites

Let $C$ now denote a connected spatial set. Fix arbitrary electronic labels $\alpha$ on its exterior neighbors. In the diagonal energy on $C$ include the crossing $D_e$ terms, with the exterior endpoint charges fixed at those labels. Write

$$
 H_C^0(\alpha)= H_{0,C}+J D_C+J\sum_{e\text{ crossing }C}D_e(\alpha).
$$

All these matrices and the $\Phi_X$ below are compressed. Define an active kernel on $C$ by

$$
 K_C(\alpha;z)=\sum_{B\subset C}(-1)^{|C|-|B|}
 \exp\left[-b\left(H_C^0(\alpha)+\sum_{X\subset B} z^{|X|}\Phi_X\right)\right]. \tag{11}
$$

Only nonempty interaction sets are used. The kernel is an even operator, covariant under simultaneous particle-hole transformation of $C$ and its exterior labels. We claim

$$
 \|K_C(\alpha;1)\|_1\le (C_0/R)^{|C|} \tag{12}
$$

for an absolute constant $C_0$, uniformly in the compression, boundary labels and slab size. Here and below $\|\cdot\|_1$ is the Schatten trace norm.

For $|z|\le R$ the Hermitian part of every matrix inside the large parentheses in (11) is bounded below by $H_{0,C}/2-\epsilon |C|/b_*$ by (3) and nonnegativity of the boundary energy. For any finite matrix $H'=P+i_{\rm c}B'$ with $P,B'$ Hermitian,

$$
 \|e^{-b H'}\|_1\le\operatorname{Tr}e^{-bP}.
$$

Indeed in the Lie product formula each factor $e^{-bP/n}e^{-i_{\rm c} bB'/n}$ has Schatten $n$-norm $(\operatorname{Tr}e^{-bP})^{1/n}$, and one applies Hölder to the $n$ factors. By eigenvalue comparison and the on-site spectrum, the right side in the application is bounded by

$$
 e^{2A\epsilon |C|}\left(\frac{2+2e^{-b/2}}{1-e^{-b/(2S)}}\right)^{|C|}.
$$

This is at most an absolute constant to the power $|C|$. The sum (11) contributes another $2^{|C|}$; one may take $C_0=16$ since $e^{2A\epsilon}<2$ and $e^{-b/2},e^{-b/(2S)}\le1/4$. In its Taylor series in $z$, a word in the selected interactions cancels unless their union is $C$; this is the alternating sum over $B$ containing that union. Consequently its degree is at least $|C|$. Apply the maximum principle to $K_C(\alpha;z)/z^{|C|}$ using duality for the trace norm. This proves (12).

### 5.3. Exact expansion of a time slab

In each of the $M$ slots write the exponential $e^{-bH_K}$ by inclusion-exclusion on active sites. Explicitly, summing

$$
 \sum_{B\subset A'}(-1)^{|A'|-|B|}
 \exp\left[-b\left(H_{0,\Lambda}+J D_\Lambda+\sum_{X\subset B}\Phi_X\right)\right]
$$

over all $A'\subset\Lambda$ gives exactly $e^{-bH_K}$. Sites of $A'$ in that slot are called active. Take the nearest-neighbor connected components $C$ of $A'$. On the remaining passive sites the electronic states are fixed through the slot, and after these labels are specified the summand factors as follows:

* one kernel $K_C(\alpha;1)$ on each component;
* the diagonal factors $e^{-b h_i(m)}$ on the passive sites;
* $e^{-bJ D_e}$ on bonds with both endpoints passive.

Indeed no selected $X$ meets two components, no crossing bond joins two components, and fixing the passive labels makes the crossing energies terms on the corresponding single components. The alternating sum then factors over the components. In the fermionic space these are products of disjoint even operators; their signs in a fixed occupation ordering are treated explicitly in Section 6.

In each passive electronic sector split the oscillator propagation into a vacuum projector and a propagation on the positive levels,

$$
 e^{-b h_i(m)}=e^{-bP_i^{\rm s}}\left(P_{i,0}+\sum_{l=1}^K e^{-b l/S} P_{i,l}\right).
$$

The second oscillator term has trace norm at most $e^{-A}/(1-e^{-A})$. The single penalty is at most $e^{-A}$ on a single. A passive bond with $D_e=1$ costs $e^{-bJ}\le e^{-A/3}$.

## 6. A signed contour representation with two background states

Here we spell out the representation because discarding fermion signs in the numerator and denominator separately would not give a Peierls estimate. Work on the periodic grid

$$
 \mathcal V=\Lambda\times(\mathbb Z/M\mathbb Z)
$$

with the product periodic max distance. A cell $(i,j)$ has electronic input label $a_{i,j}$ from $\{0,2,\uparrow,\downarrow\}$ at the start of slot $j$ and output $a_{i,j+1}$. Insert all these electronic resolutions in the trace, leaving oscillator legs contracted. Write a label as a bit $p_{i,j}$ (one for singles, zero for pairs) and a sign $s_{i,j}$: for a pair $s_{i,j}=\eta_i q_i$, and for a single $s_{i,j}=\eta_i(n_{i\uparrow}-n_{i\downarrow})$. The two data specify the label; $\mathcal C$ negates $s$ and preserves $p$.

Mark exactly these cells:

1. active cells;
2. passive cells with a single or a positive-level oscillator term;
3. both endpoints of each penalized passive bond ($D_e=1$).

Every unmarked cell has a pair input, unchanged through the slot, and carries a vacuum projector. Let $\xi_{uv}=s_us_v$ on each nearest-neighbor grid edge, including vertical (time) edges. Every edge with $\xi=-1$ is incident to a mark: on passive pair neighbors a disagreement is penalized, and passive labels do not change vertically. On every elementary square the product of the edge signs is one.

A contour support $C$ is a connected component of the marks under adjacency at max distance at most four. Distinct supports are at distance greater than four. The two-neighborhood $C^+$ is connected in nearest-neighbor edges (the radius-two boxes about adjacent marks intersect) and the different $C^+$ are disjoint. All needed boundary labels for the active kernels and outputs are inside $C^+$. The following construction also applies when a component winds on the torus.

### 6.1. Decorations, consistency and holonomy

Give each support its active flags, single bits, passive oscillator choices, and the signs $\xi$ on edges incident to it. For this single contour set all other edges to $+1$, calling the resulting edge array $\xi_C$. Use only decorations with elementary-square products one and for which $\xi_C$ restricted to the internal edges of $C^+$ is realized by vertex signs there. These signs are unique up to a simultaneous reversal. Outside $C$ in $C^+$ take single bits zero and the passive vacuum choice. Use the local labels to impose the passive input-output equalities, the mark rule and the even total parity transition for each active spatial component. It suffices to check these rules for the cells of $C$, their touching bonds, and the passive vertical edges incident to $C$: elsewhere ordinary pairs with $\xi=1$ on each relevant edge obey the default rules. In particular a penalized passive bond must have **both** ends in $C$. No checks depend on the choice between the two local sign assignments. One can equivalently define the decorations by these local requirements, giving zero weight to any violating them.

In any actual history each $\xi_C$ has square products one: an elementary square cannot contain edges with negative signs from two supports, since their marks would be within distance one of each other. Define $h(C)\in\{\pm1\}^3$ by the three cycle products of $\xi_C$ around the coordinate directions. They do not depend on the choice of parallel cycles by the square rule. A compatible family of decorations gives a global assignment of signs precisely when

$$
 \prod_C h(C)=(1,1,1). \tag{13}
$$

Indeed the edge array $\prod_C\xi_C$ has trivial square products; on the lifted grid its path products are independent of path by elementary square interchanges and cancellations. Trivial periods are exactly the condition for descent. There are two global assignments, differing by global reversal. Their restrictions on each $C^+$ agree up to reversal with the locally chosen signs, since no edge internal to $C^+$ is incident to another support. Conversely the full local mark and transition requirements now hold everywhere. Thus (13) is the only additional constraint.

### 6.2. Factorization of weights and signs

Fix the electronic words. The oscillator legs in a slot are the matrix elements of its active kernels between the chosen input and output words, the passive positive-level terms if selected, and vacuum projectors otherwise. Each active matrix element between words, as an oscillator operator, has trace norm at most (12), by left and right compression with norm-one maps. Use the translated Hermite basis of the corresponding word on each time cut. An oscillator vacuum projector fixes its two legs to index zero. Consequently all nontrivial contractions are within individual contours: two consecutive non-vacuum factors on a site are at adjacent marked cells. An open leg at an otherwise vacuum cut is contracted with its unit level-zero vector. A wholly vacuum loop contributes one. The absolute value of a contour's oscillator contraction is at most the product of the participating trace norms. For instance take the tensor product of the operators with their inputs and outputs ordered by legs, then contract by a permutation of the matched legs and unit-vector caps on open legs. This is a trace against a map of norm at most one, and the trace norm is multiplicative on tensor products. The statement includes contractions closing around the time circle.

For the fermions use any fixed ordering of sites and the two modes at each site in the indicated order. Extracting local matrices for a slot by reordering sites incurs a sign for each interchange of two odd site labels, at input and at output. We justify that the product of these signs over the trace factors by contours, even for components with overlapping spatial projections.

* At a time cut an odd label is a single and hence belongs to a marked cell. The preceding slot on that site is either active or a passive single, and thus belongs to the same contour. Give each spatial site a formal copy for every contour using it, initially consecutive in site order. At each time cut put its parity on the copy of the responsible contour, and zero on the other copies. If the label is even put zero on all copies. These parity words are periodic on the time circle.
* In a slot put each active component on the corresponding copies, leaving the other copies passive. At each active site any nonzero input or output parity belongs to that copy. Every inactive copy has unchanged parity across the slot. Therefore the reordering signs needed to bring the active groups together (preserving their internal site order) are exactly those of the original site system: deleting copies of zero parity at each cut does not change that cut's signs. One may, for example, extract the active groups to the front in a fixed order and leave the passive copies in relative order.
* Changing the fixed ordering of all copies changes the slot signs only by the change-of-order sign at its input and output, provided that the internal order in each active group is preserved. For the passive copies any change of relative order contributes twice the same sign since their parities do not change. Thus the change telescopes around the time circle. Now order copies by contour, preserving spatial order inside each. Extract each active group **within** its contour. Moving a whole active group past copies in other contours would contribute sign one over the two cuts for unchanged passive parities or when interchanging two active groups, because every such group preserves total parity. Equivalently one can compute the slot as a product of even matrices acting within consecutive contour blocks, so no cross-block signs arise. The result is exactly the product of the within-contour signs.

This argument uses copies only for sign bookkeeping, not to impose extra equality conditions on the even labels in idle intervals. In particular even occupations on opposite sides of an active region need not agree.

Under reversal on $C^+$ the local kernel covariance from (11) changes its electronic matrix elements by the on-site input and output phases and conjugates their oscillator legs by $(-1)^l$. All oscillator phases cancel on matched legs and are one on vacuum caps. Electronic phases at single labels cancel because the two adjacent factors on that site belong to the same contour; phases at pair labels are one. The ordering signs just proved to factor depend only on the unchanged parity words. Hence the full weight of each contour is independent of the choice of local reversal. These observations define the contour weight also for decorations with nontrivial $h(C)$: do the same local contractions and use the within-contour parity signs with zero idle parity. No global assignment is needed for that definition.

### 6.3. Activity bound and the observable

Denote a decorated contour by $\Gamma$, with support $C(\Gamma)$, and weight $w(\Gamma)$ just obtained. Apart from the overall factor two the trace of $e^{-\beta' H_K}$ is the sum of products of these weights over compatible families satisfying (13). For a fixed support of size $s$ the number of decorations is at most $C_1^s$ with $C_1$ absolute: there are at most three binary flags per cell (active, single, positive-level) and at most six incident edges per mark; thus $C_1=2^9$ suffices. No oscillator indices are counted because the contraction has already summed them. If $a$ is the number of active sites over slots, $d$ the number of passive cells in rule 2, and $e$ the number of penalized passive bonds, then $s\le a+d+2e$. Equations (11)–(12) and the passive bounds give

$$
 |w(\Gamma)|\le(C_0/R)^a(2e^{-A})^d e^{-Ae/3}\le \vartheta^s,
 \qquad \vartheta=\max\{C_0/R,2e^{-A},e^{-A/6}\}<1 . \tag{14}
$$

We may make $\vartheta$ arbitrarily small by choosing first $A$ and $R$, then invoking Lemma 2 with those constants. In particular $C_0$ in (12) does not grow with $A$ when $\epsilon\le1/(4A)$.

For two sites $i,k$ at cut zero write $u=(i,0),v=(k,0)$ and choose any spatial grid path $\pi$ at that cut joining them. Inserting $\eta_i q_i\eta_k q_k$ multiplies every allowed history by the product of the following factors over its contours:

$$
 f_\Gamma=\mathbf1_{\{\text{neither endpoint is a single of }\Gamma\}}\prod_{e\in\pi}\xi_{C(\Gamma)}(e). \tag{15}
$$

This follows from the labels at the cut and the edge product along the path. It works also for $i=k$. In particular the numerator is a gas with modified activities, not an absolute-value estimate on a signed sum.

## 7. Signed-gas bounds and the thermodynamic limit

Choose the constants in (14) so that, for an arbitrarily small absolute $r>0$,

$$
 \sup_{v\in\mathcal V}\ \sum_{\Gamma:\,v\in C(\Gamma),\ |C(\Gamma)|=s}
 e^{729s}|w(\Gamma)|\le r^s \qquad(s\ge1). \tag{16}
$$

This is possible since every size-$s$ support containing $v$ is visited by the tour of a spanning tree with $2(s-1)$ steps and at most $9^3=729$ choices at each step. Thus it suffices to take $C_1\,729^2 e^{729}\vartheta\le r$. The order of choices is $r$, then $A,R$, then $\epsilon$, then $S_0,\tau_0$. We can and do decrease $\tau_0$ so $2\|U^* Q U-Q\|\le 1/4$ by Lemma 2.

Let $Z_D(w)$ be the unrestricted hard-core partition sum (no condition (13)) with supports contained in $D\subset\mathcal V$. Compatibility means distance greater than four. The following estimates hold for *any* complex activities $w'$ with $|w'|\le |w|$. All $Z_D(w')$ are nonzero, and

$$
 |Z_{D\setminus B}(w')/Z_D(w')|\le e^{|B|}.
$$

Indeed induct on $|D|$, starting with $Z_\varnothing=1$. For $v\in D$ separate the contributions not covering $v$ and those with a specified contour covering $v$. The latter have the partition sum of $D$ minus the four-neighborhood of their support, which removes at most $729s$ vertices. After division by $Z_{D\setminus\{v\}}$ the sum of absolute values of the latter ratios, including activities, is bounded by $\sum_s r^s<1-e^{-1}$ by induction and (16). This gives the one-site deletion bound, and iteration proves the displayed bound. The induction is simultaneous for all the indicated activities.

With $Z=Z_{\mathcal V}$, changing the activities by factors $|g_\Gamma|\le1$ now gives

$$
 \left|\frac{Z(gw)}{Z(w)}-1\right|
 \le \exp\left(\sum_\Gamma |g_\Gamma-1|\, |w(\Gamma)|e^{729|C(\Gamma)|}\right)-1 . \tag{17}
$$

To prove this interpolate linearly in the activities. The derivative with respect to one activity removes its exclusion neighborhood, so the derivative of the logarithm along the interpolation is bounded by the indicated sum. Integrate and exponentiate, using the nonvanishing just proved.

We apply this simultaneously to the eight characters $\chi$ of $\{\pm1\}^3$, taking either $g_\Gamma=\chi(h(\Gamma))$ or $g_\Gamma=\chi(h(\Gamma)) f_\Gamma$. Averaging over the characters implements (13). We estimate the exponent in (17) uniformly in $u,v$.

* All supports of size $s\ge L/20$ contribute at most $2 L^2 M\sum_{s\ge L/20}r^s$, tending to zero at fixed $M$ as $L\to\infty$.
* For $s<L/20$ and $L$ sufficiently large, the spatial projection of the support is contained in a periodic square of max radius $4s$ around any one of its sites by connectedness. The square enlarged to radius $4s+1$ has side strictly less than $L-1$. There are representatives of all three coordinate cycles avoiding the square, so $h(\Gamma)$ is trivial, even if the support wraps in time. If $f_\Gamma\ne1$, there must be a marked vertex on cut zero: either an endpoint is a single or some spatial edge of the path has negative sign and is incident to a mark. Center the enlarged square at such a mark. If both endpoints were outside it, they could be joined on the cut by a path avoiding it, since the complement of a proper coordinate square is connected. That path has edge product one for this contour. Flatness and trivial periods give the same product along $\pi$, a contradiction. Hence this mark lies within radius $4s+1$ of an endpoint on the cut. Counting these possible roots, (16) bounds the contribution by $4\sum_{s\ge1}(8s+3)^2r^s$.

Choose $r$ so the latter bound is less than $1/100$. For example $r=10^{-8}$ suffices by summing the differentiated geometric series, and $A=12000$, $R=16\cdot 2^{2000}$ suffice in (14) and (16) using $2<e<3$ (these are not optimized). For all sufficiently large $L$ the former is less than $1/100$ too. By (17) both character averages divided by $Z(w)$ are within $e^{1/50}-1<1/20$ of one. Thus their ratio is within $2/19$ of one. The ratio is the real expectation of $\eta_i q_i\eta_k q_k$ in the compressed normal form, which in particular is at least $3/4$. This is uniform in $K$ and in both sites. Averaging over $i,k$ and using Section 5.1 shows $\langle Q^2\rangle_{H^{\rm nf},\beta'}\ge 3/4$ for all such volumes. The scalar shifts cancel in the normalized trace, and

$$
 \|U^*Q^2 U-Q^2\|\le2\|U^* Q U-Q\|\le1/4.
$$

This proves Theorem 1. The only large-volume step used $M$ fixed, exactly as required by the order of limits. $\square$

## 8. Relation to earlier work and scope

The precise problem, the two dimensionless parameters, the strong-coupling region and the second-order XXZ motivation are from [1]. Formula (5) is that virtual-hop calculation in units of $E_p$: substituting $u=e^{-v/S}$ in the ratio gives the stated ratio of Franck–Condon integrals. We do not infer order from a finite-order effective Hamiltonian alone.

Macris and Piguet [2] study a modified spinless quantum model using infrared bounds. Miyao [3] treats other electron–phonon systems using quantum Pirogov–Sinai ideas; in particular the narrowed two-checkerboard region of [3, (1.11), Theorem 1.1 and §2.6] uses a strictly positive nearest-neighbor repulsion. Section 3.3 of [3] concerns factorization of quantum contour activities. We use the general strategy of space-time contours but not a phase theorem from that work. Here there is no bare ordering energy and the zero-hopping degeneracy is extensive. The two local normal forms, stationary recentering in the slow-oscillator range, and weighted analytic bound (12) produce an ordering regime uniform even when the oscillator gap in polaron units is arbitrarily small. Sections 6–7 give the sign and torus arguments for the stated grand-canonical observable. Our temporary Galerkin compression is a convergence argument at each fixed volume with cutoff-independent bounds; we do not replace the model by one with a large but fixed bare oscillator cutoff, a distinction also relevant to [4].

The related issue descriptions [5,6], consulted after deriving the argument here, concern the one-dimensional Holstein chain. In particular [5] also describes a virtual-hopping Ising interaction and time slabs, and [6] discusses the adiabatic regime. We do not use their proofs or assume that a one-dimensional ground-state result implies a two-dimensional positive-temperature one.

For small $S$ the exchange in (5) is not small compared with $j$. The present contour bound then gives no conclusion even at very small hopping. In particular neither Milestone 2 for all $S>0$ nor the all-coupling conjecture or its negation follows from this result.

### References

1. Yue Ma, Physics Commons PC-90726, [Charge-density-wave order at positive temperature in the half-filled two-dimensional Holstein model](https://github.com/OpenRSI-Foundation/physics-commons/issues/5727), problem statement and prior-work discussion.
2. N. Macris and C.-A. Piguet, [Charge density wave and quantum fluctuations in a molecular crystal](https://arxiv.org/abs/cond-mat/9906008v1), abstract and introduction.
3. T. Miyao, [Stability of charge density waves in electron-phonon systems](https://arxiv.org/abs/2303.05667v4), especially Sections 1, 2.6 and 3.3.
4. D. Rens, [Bare Oscillator Cutoffs, Clustering and Thermodynamic Limits in the Holstein Model](https://arxiv.org/abs/2612.03342v1), abstract.
5. F.-Y. Kuang, [Staggered charge order and both gaps on a finite-parameter Holstein region](https://github.com/OpenRSI-Foundation/physics-commons/issues/5603), PC-90679, issue description only.
6. J. Damböck, [Adiabatic charge order at every fixed coupling in the half-filled Holstein chain](https://github.com/OpenRSI-Foundation/physics-commons/issues/5996), PC-90679, issue description only.
