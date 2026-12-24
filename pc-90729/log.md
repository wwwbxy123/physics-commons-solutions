# Construction and checks

## Scope of the argument

A raw strip restriction is not a valid reduction. Cutting even a single
singlet leaves a mixed spin. Also, the symmetry of a circuit's output does
not imply the symmetry of its truncated output. Sections 2 and 3 of the
proof use a different procedure: cut *after* emptying two cores, use
exact factorization to obtain a pure gap marginal, then prove uniqueness
from narrow-strip tests **after** restoring the gates. Those tests allow
arbitrarily long finite support along the strip.

For the infinite cylinder, the finite matrix algebra of the interval
between two tails bounds the commutant of their joint representation.
The two tails factor in the marginal, so the individual tail has a type I
von Neumann algebra. This supplies the hypothesis needed for the cut sign.
On finite tori the same construction instead shortens one circle to odd
length, so the final step is just Kramers degeneracy. For approximate
pure circuit outputs, only three projections are needed on the shortened
torus; splitting the product core into two halves keeps each test within
the permitted lift width. No trace estimate depends on the cross-section.

## Finite checks

The script uses exact integer arithmetic and signed permutations; the
small complex entries in the basis checks have exactly representable
integer real and imaginary parts. It uses explicit failures, not Python
assertions disabled by optimization.

* For radii 1 through 12, test every starting residue and permitted length
  in the interval lift, band injectivity, and separation around the shortest
  allowed source circle. Check the sign on spin and column basis vectors.
* For spin one-half, use the Bell gate taking the all-zero pair to a
  singlet. A translation by an odd offset places the inverse on two spins
  taken from different dimers. Their joint marginal stays maximally mixed,
  whereas the correctly placed inverse restores a pure pair. Tensoring the
  chains gives a two-dimensional example. This negative control lacks one
  unit translation, and tests precisely where that symmetry is needed.
* For spin one, choose a basis fixed by time reversal. From an equal
  superposition product, apply edge signs and row-dependent imaginary
  one-site phases incorporated into oriented edge gates. The extra phases
  cancel on the original periodic lattice but not on naive wrapping.
  With the prescribed two-band construction the intermediate gap still
  breaks time reversal and the restored state has all the desired edge
  signs and no other phases. The checks use polynomials modulo four in
  indicator variables, comparing coefficients for the full wavefunction
  on both the chain and the square-lattice example, not selected amplitudes.

These checks illustrate the construction and detect specific failed
alternatives. They do not verify the infinite-volume theorem by sampling.
