# An exact cylinder construction for the time-reversal LSM obstruction

## Result and scope

**Theorem (PC-90729, Milestone 1).** Put spin $S$ at each site of
$\mathbb Z^2$, with $2S$ odd. No pure state invariant under both unit
translations and on-site time reversal can be a finite-depth local
unitary circuit image of a product state. Neither the gates nor the
product state have to respect any symmetry.

We also obtain a finite-size circuit bound: on an $L_1\times L_2$ torus
with $L_2$ odd, any translation- and time-reversal-invariant pure state
prepared from a product by depth $D$ with gate diameter at most $r$
obeys $L_1<32\max(1,Dr)+2$ for integer $r$. In fact the diameter bound
here need only apply in the first coordinate. The same bound holds
for pure circuit preparations within trace distance $1/512$ of the
invariant state. This is not a spectral gap bound; the uniform gap
question in Milestone 2 is left open.

The central point is how to compactify **a state**, not its given circuit.
Simply restricting to a strip can leave a mixed state. Simply repeating
gates can spoil the symmetry. Instead we repeat a piece of the inverse
circuit to create wide product regions, take one period of the resulting
factorized state, and undo the operation. We prove uniqueness from narrow
strip marginals, so symmetry is restored even for observables winding
around the new cylinder.

## 1. Conventions and elementary facts

Write $\mathcal A_X$ for the quasi-local spin algebra on a set $X$:
the norm closure of the union of the matrix algebras of finite subsets.
For disjoint sets the corresponding tensor factors commute. Equalities
of states can be checked on local observables, and a state factors across
a partition if its expectations of finite products of observables on
distinct parts factor. Local tensor products linearly span local algebras.

Time reversal on observables is the conjugate-linear $*$-automorphism
$\theta$ obtained on each finite region by conjugation by the tensor
product of the local antiunitaries $t=e^{-i\pi S^{(2)}}K$. Thus
$\theta^2=1$ on observables even though $t^2=(-1)^{2S}I$ on vectors.
Invariance of a state means $\omega(\theta(A))=\overline{\omega(A)}$.
There is no partial antiunitary acting trivially on a complex tensor
factor in this argument.

We use the following facts about purity.

* A pure marginal on one part forces factorization from its complement.
  In fact if $0\le B\le 1$ belongs to the complement, the positive
  functional $A\mapsto\omega(AB)$ on the part is dominated by the pure
  marginal. It is therefore its scalar multiple, by extremality applied
  to this functional and the difference. The scalar is $\omega(B)$.
  Linearity gives factorization for every $B$.
* If a pure state factors across a partition, each factor is pure:
  a nontrivial convex decomposition of a factor would extend to the
  whole state. Conversely a product of pure states is pure: a convex
  decomposition would give the same pure marginals in each component,
  and the preceding fact determines all finite products uniquely.
  These statements also apply to infinitely many parts, by testing
  finitely supported observables.

Write $\omega=\omega_0\circ\alpha$, where $\alpha$ is a circuit
acting on observables. Purity implies that $\omega_0$ is pure since
$\alpha$ is an automorphism, so all its one-site factors are pure.
Use the maximum metric and an integer gate diameter bound $r$. Set

$$
R=\max(1,Dr).
$$

Both the circuit and its inverse enlarge supports by at most $R$.
Indeed, a layer of disjoint gates enlarges them by at most $r$.
Truncating a circuit to a region means retaining only gates wholly
contained in it, in the original layers. The result agrees with the
circuit on observables whose $R$-neighborhood is contained in the
region: in each layer all gates that can affect the running support
are retained. All these statements apply to infinite regions because
a local observable encounters only finitely many gates at finite depth.
In particular a circuit of spread bound $s$ applied to a product state
gives **exact factorization** between any two sets at distance $>2s$:
the preimages used to evaluate their observables have disjoint supports.

## 2. Opening two product bands

We first work on the plane. Let $y$ denote the coordinate to be made
periodic, $x$ the other one. All intervals below specify rows and
include all $x$. Use half-open intervals of integer row indices. Put

$$
N=16R+1,\qquad C_j=[jN,jN+12R),\qquad
F_j=[jN-R,jN+13R),\qquad E_j=[jN+12R,(j+1)N).
$$

The $C_j$ are cores, $F_j$ are their $R$-neighborhoods and $E_j$ are
gaps of $4R+1$ rows. We need just $j=0,1$ for the cores and bands.
The bands $F_0,F_1$ are disjoint. Truncate $\alpha^{-1}$ to $F_0$;
call this circuit $b_0$. Let $b_1$ be its translate by $N$ rows,
**not** the truncation of the original inverse at $F_1$. Put

$$
b=b_0 b_1,\qquad \eta=\omega\circ b.
$$

The two circuits act in parallel on disjoint bands, so $b$ and its
inverse have spread at most $R$. On $C_0$, $b$ agrees with
$\alpha^{-1}$, hence $\eta|_{C_0}=\omega_0|_{C_0}$ is a pure product.
On $C_1$ it is the translated copy of that product by translation
invariance of $\omega$. This does not use translation invariance of
$\omega_0$ or $\alpha$.

The pure state $\eta=\omega_0\circ\alpha\circ b$ factors at distances
$>4R$. In particular $E_0$ is independent of the entire exterior of
$C_0\cup E_0\cup C_1$, since the intervening cores have width $12R$.
The two pure cores separately factor from everything else. Consequently

$$
\eta = p_0\otimes q\otimes p_1\otimes e,
\qquad p_j=\eta|_{C_j},\qquad q=\eta|_{E_0},
$$

where $e$ is the exterior marginal and **$q$ is pure**. In particular
we have proved purity on a finite-width strip only *after* changing the
state in the two surrounding bands.

## 3. Closing the cylinder and proving uniqueness

Identify $[0,N)$ with the rows of the cylinder
$\mathbb Z\times(\mathbb Z/N\mathbb Z)$ by reducing $y$ modulo $N$.
Use a bar to denote objects on this cylinder. Take

$$
\bar\eta=p_0\otimes q,\qquad
\bar\omega=\bar\eta\circ\bar b^{-1},
$$

where $\bar b$ is the circuit $b_0$ projected modulo $N$. This is a
circuit: the projection is injective on the **whole band** $F_0$ of
width $14R<N$, so no new gate overlaps occur. Its support spread and
that of its inverse are at most $R$ in the cylinder metric. The state
$\bar\omega$ is pure, since $p_0,q$ are pure and $\bar b$ is an
automorphism.

**Local agreement.** For any local cylinder observable $A$ supported
in a cyclic interval of at most $8R$ rows, let $A^\uparrow$ denote its
lift using that interval as consecutive rows on the plane. Then

$$
\bar\omega(A)=\omega(A^\uparrow). \tag{1}
$$

There is **no bound on the horizontal extent** of $A$. To prove (1),
choose the start $a$ of the lifted interval $I=[a,a+m)$ in
$[R,R+N)$; different lifts of the interval differ by translations by
multiples of $N$, immaterial to $\omega$. The enlarged interval

$$
I^+=[a-R,a+m+R)\subset [0,N+12R)=C_0\cup E_0\cup C_1
$$

has length at most $10R<N$. In particular it projects injectively.
The lift of $\bar b^{-1}(A)$ in $I^+$ equals $b^{-1}(A^\uparrow)$.
Indeed, the repeated copies of $b_0^{-1}$ every $N$ rows implement the
lift layer by layer: each gate meeting the current support lifts to the
copy meeting its lift, and the whole encountered gate stays inside
$I^+$ by the light-cone bound. Only the copies at $F_0,F_1$ can be
encountered there. Injectivity on $I^+$ ensures consistency if a gate
touches the support at several sites.

On $I^+$ the lifted marginal of $\bar\eta$ coincides with $\eta$.
The rows in $E_0$ have their marginal from $q$; any rows from $C_0$
and $C_1$ come from disjoint subsets of the same $p_0$ after reduction
modulo $N$. They are independent because $p_0$ is a product over sites,
and both are independent of $q$. Hence

$$
\bar\eta(\bar b^{-1}(A))
=\eta(b^{-1}(A^\uparrow))=\omega(A^\uparrow),
$$

including when the original interval crosses the seam.

**Uniqueness.** Any cylinder state $\rho$ satisfying (1) has
$\rho\circ\bar b=\bar\eta$. Indeed, for any local observable supported
in $E_0$, its image under $\bar b$ is contained in a cyclic interval
of at most $4R+1+2R\le 8R$ rows. Thus $\rho\circ\bar b$ and
$\bar\omega\circ\bar b=\bar\eta$ agree on $E_0$ by (1) and density.
The same test on individual sites of $C_0$ uses at most $1+2R$ rows.
All these marginals are pure, so by Section 1 they determine the full
state. Inverting $\bar b$ gives $\rho=\bar\omega$.

The horizontal translate of $\bar\omega$ also satisfies (1), as does
$A\mapsto\overline{\bar\omega(\bar\theta(A))}$: both transformations
preserve the class of tests, commute with lifting, and fix the plane
state in the corresponding sense. Uniqueness therefore gives both
symmetries on the **entire** cylinder algebra. No symmetry of $b_0$ was
assumed. Likewise unit translation in the periodic direction preserves
$\bar\omega$ by translating the lift and using plane invariance.

Finally $\bar\eta$ factors exactly between sets separated by more than
$4R$ in $x$: it is the restriction of $\eta$ to $[0,N)$ under the row
identification, which does not change $x$. Applying $\bar b^{-1}$ shows
that $\bar\omega$ factors between any sets separated by more than $6R$
in $x$, even for observables using all rows.

## 4. One-dimensional obstruction

Group the cylinder into columns at fixed $x$. This is the chain
viewpoint of [2, §5.3]. Each column has dimension $(2S+1)^N$ and carries
an antiunitary $v=t^{\otimes N}$ with

$$
v^2=(-1)^{2SN}I=-I. \tag{2}
$$

We give the needed special case of the half-chain argument of
Ogata, Tachikawa and Tasaki [1]. For clarity we first justify the
operator-algebra input directly from exact factorization, with no
area-law or Hamiltonian hypothesis.

**Half-chain lemma.** Let a pure state on a finite-dimensional site
chain factor exactly between sets at distance greater than $s<\infty$.
In its full GNS representation $(\pi,\mathcal H,\Omega)$ every right
half-chain von Neumann algebra $M_j=\pi(\mathcal A_{[j,\infty)})''$
is a type I factor (abstractly the bounded operators on a Hilbert space).

*Proof.* Take the right half $B=[j,\infty)$ and a left half $A$,
leaving a finite interval $J$ between them with $d(A,B)>s$. Set
$\mathcal D=\mathcal A_{A\cup B}$. Purity makes $\pi$ irreducible:
for a projection in its commutant, the vector functional with this
projection inserted is dominated by the pure state, hence proportional
to it. Taking matrix elements between cyclic vectors $\pi(X)\Omega$
and $\pi(Y)\Omega$ then makes the projection scalar. Since
$\mathcal A_J$ is a full matrix algebra, in the decomposition
$\mathcal H=\mathcal H_J\otimes\mathcal K$ given by its matrix units,
$\pi(\mathcal A_J)=B(\mathcal H_J)\otimes 1$ and
$\pi(\mathcal D)=1\otimes\pi_*(\mathcal D)$ with $\pi_*$ irreducible:
a nonscalar operator commuting with $\pi_*$ would give a nonscalar
operator in the full commutant. Thus
$\pi(\mathcal D)'=B(\mathcal H_J)\otimes 1$ is a finite matrix factor.

Now restrict to the closed cyclic subspace generated by
$\pi(\mathcal D)\Omega$. Its projection lies in $\pi(\mathcal D)'$, so
this subspace is $\mathcal H_J^0\otimes\mathcal K$ for a nonzero subspace
$\mathcal H_J^0\subset\mathcal H_J$. The restricted representation of
$\mathcal D$ still has a finite matrix factor as commutant. This is the
GNS representation of the marginal on $A\cup B$. Since this marginal is
exactly the product of those on $A,B$, its GNS representation can also
be written as $\pi_A\otimes\pi_B$, the tensor product of their respective
GNS representations. Indeed the tensor product of their cyclic vectors
is cyclic and gives the prescribed expectations.

In this latter picture $1\otimes\pi_B(\mathcal A_B)'$ is contained in
the finite-dimensional commutant. Its center is scalar: a central
element also belongs to $1\otimes\pi_B(\mathcal A_B)''$, hence to the
double commutant of the product representation, so is central in that
representation's commutant, a factor. Thus $\pi_B(\mathcal A_B)'$ is a
finite matrix factor. By matrix units its commutant is a type I factor.
This proves the assertion on the cyclic subspace. It also proves it on
$\mathcal H$: in the first picture the two representations of
$\mathcal A_B$ differ only by the nonzero multiplicity spaces
$\mathcal H_J^0$ and $\mathcal H_J$ tensoring the same representation
$\pi_*|_{\mathcal A_B}$; their double commutants are both copies of
$\pi_*(\mathcal A_B)''$. $\square$

**The cut sign.** Apply the lemma to the column chain with $s=6R$.
Time reversal and translation act in its full GNS space by an
antiunitary and a unitary fixing $\Omega$, respectively. On the dense
vectors $\pi(A)\Omega$ their actions are $\pi(\bar\theta(A))\Omega$ and
$\pi(\tau(A))\Omega$, where $\tau$ shifts one column to the right.
The invariances ensure these maps preserve the inner product up to the
appropriate complex conjugation, and their inverses are given by the
inverse symmetries. The maps commute there, hence everywhere.

Consequently time reversal induces a normal conjugate-linear involutive
$*$-automorphism of each $M_j$. Identify $M_j$ with $B(\mathcal K_j)$.
The automorphism there is implemented by an antiunitary $T_j$, unique
up to a phase. Indeed, composing with conjugation in a basis reduces
this assertion to spatiality of a normal linear isomorphism of full
operator algebras: matrix units go to matrix units with rank-one
diagonal projections summing strongly to the identity, giving the
implementing change of basis. Uniqueness follows from the scalar
commutant of a full operator algebra.

Since $T_j^2$ commutes with every operator, $T_j^2=\epsilon_j I$;
commuting this scalar with $T_j$ shows it is real, so
$\epsilon_j\in\{+1,-1\}$. An antiunitary's phase cancels in its square.
A different identification of $M_j$ just conjugates by a unitary, so
the sign is intrinsic. Translation identifies $M_j$ with $M_{j+1}$ and
intertwines time reversal. It follows that

$$
\epsilon_j=\epsilon_{j+1}. \tag{3}
$$

But adjoining column $j$ to the next half-chain gives

$$
M_j\simeq B(\mathcal H_{\mathrm{col}})\,\bar\otimes\,M_{j+1}.
$$

Indeed the finite column matrix units give a tensor decomposition of
the full representation, with $M_{j+1}$ acting on the multiplicity
space. These two commuting algebras generate $M_j$. On this tensor
product the implementing antiunitary can be taken to be
$v\otimes T_{j+1}$, the conjugate-linear extension of their action on
simple tensors. It implements the correct actions on the two generating
algebras. By (2),

$$
\epsilon_j=-\epsilon_{j+1},
$$

contradicting (3). This proves Milestone 1.

## 5. A finite-size consequence, not a gap estimate

Suppose a circuit on the torus as in the introductory bound prepares
a pure invariant state and $L_1\ge 32R+2=2N$. Use the **first**
coordinate now as the coordinate $y$ to be shortened; the other is
already cyclic of length $L_2$. Work with distances in the first
coordinate only. Sections 1–3 up to and including uniqueness apply
unchanged, with the following geometry checks:

* The interval $[-R,N+13R)$ containing both bands has length
  $N+14R<2N\le L_1$, so the bands have unambiguous disjoint lifts.
  The lifted width of $F_0$ is less than $L_1/2$; distances of rows
  within it agree with the ordinary interval distances. The projected
  copy of the truncated circuit therefore still has spread at most $R$.
* The complement of $C_0\cup E_0\cup C_1$ on the original circle is
  separated from $E_0$ by the two cores in the two directions. The
  factorization proving purity of $q$ is therefore valid. The interval
  $I^+$ used in (1) stays inside the same embedded row interval as
  before. Different lifts of the test interval into the original circle
  are related by translations, as required.

This gives a pure time-reversal-invariant state on an $N\times L_2$
torus. Since both lengths are odd, the total antiunitary squares to
$-I$, and cannot preserve a ray: applying it twice to an eigenvector
up to phase would give that vector back. This proves the finite-size
bound. In particular it applies to any nondegenerate ground state in
the question, since the symmetries preserve its ray. A spectral gap
alone has not been shown to imply shallow exact circuit preparation.
The factorization in Section 2 is exact and is not a consequence of
ordinary exponential decay of correlations.

## 6. Stability of the finite-size bound under preparation error

This section is optional for Milestone 1. On the original finite torus
of Section 5, suppose the pure circuit output $\psi=\omega_0\circ\alpha$
is within trace distance $\delta\le 1/512$ of an invariant pure state
$\omega$. Here trace distance means half the trace norm of the density
matrix difference; it bounds the discrepancy of every effect and is
contractive on restriction. For pure states it is the square root of
one minus the squared overlap. These facts follow by taking positive and
negative spectral parts of the difference and, for pure states, by
diagonalizing on the at most two-dimensional span of the two vectors.

Assume again $L_1\ge 2N$. Apply the same two bands, now to $\psi$, and
write $\eta'=\psi\circ b$. Its marginal on $C_0$ is still the exact
pure product $p_0$. Let $p_1$ be the translate of $p_0$, whether or not
it equals the $C_1$ marginal. The rank-one projection onto $p_1$ has
probability at least $1-2\delta$ under $\eta'$: indeed $\psi$ is within
$2\delta$ of its translate by $N$ by the triangle inequality, and the
two band operations are translates.

The joint marginal on the gap $E_0$ and the exterior is still exactly
$q'\otimes e'$ by distance. Its largest eigenvalue is at least
$1-2\delta$: by the Schmidt decomposition of the pure state $\eta'$ it
is the largest eigenvalue on $C_0\cup C_1$, which is at least the
probability of $p_0\otimes p_1$. Thus the largest eigenvalues of $q'$
and $e'$ are each at least $1-2\delta$. Choose corresponding pure
eigenstates $q_*,e_*$. The product

$$
\sigma=p_0\otimes q_*\otimes p_1\otimes e_*
$$

has squared overlap at least $1-6\delta$ with $\eta'$ by the union bound
for the four commuting factor projections. Thus their trace distance
is at most $\sqrt{6\delta}$.

On the shortened torus take the pure state
$\xi=(p_0\otimes q_*)\circ\bar b^{-1}$. The lift calculation of
Section 3 works exactly with $\sigma$ in place of $\eta$, so each
marginal of $\xi$ on at most $8R$ consecutive rows agrees with the
corresponding lifted marginal of $\sigma\circ b^{-1}$, for the lift
chosen there. It is therefore within
$u=\sqrt{6\delta}+\delta$ of the corresponding marginal of $\omega$.
Since $\omega$ is invariant under time reversal and time reversal
preserves trace distance, the time reverse $\xi^T$ and $\xi$ are
within $2u$ on every such interval.

Partition the shortened torus into the two $6R$-row halves of $C_0$
and the gap $E_0$. On each piece the marginal of $\xi\circ\bar b$ is
pure. Each of the three corresponding projections, when acted on by
$\bar b$, fits in at most $8R$ consecutive rows. Hence each projection
has probability at least $1-2u$ under $\xi^T\circ\bar b$. The union
bound gives squared overlap at least $1-6u>0$ between $\xi$ and $\xi^T$,
since the circuit preserves overlaps and $\sqrt{6/512}<1/8$. This is
impossible: for an antiunitary $T$ with $T^2=-I$, every vector is
orthogonal to its image, as follows by applying antiunitarity to the
pair $v,Tv$. This proves the asserted robust bound.

## References

1. Y. Ogata, Y. Tachikawa, H. Tasaki, “General Lieb–Schultz–Mattis type
   theorems for quantum spin chains,” *Commun. Math. Phys.* **385**,
   79–99 (2021), [arXiv:2004.06458](https://arxiv.org/abs/2004.06458),
   §§3–5 (translation obstruction and the half-chain indices).
2. H. Tasaki, “The Lieb–Schultz–Mattis theorem: a topological point of
   view,” in *The Physics and Mathematics of Elliott Lieb*, Vol. 2,
   pp. 405–446 (2022), [arXiv:2202.06243](https://arxiv.org/abs/2202.06243),
   §5.3 (chain viewpoint for systems already on cylinders).
