# Verification notes

The objective uses each unordered pair once, and all distances are in
units in which the pair minimum is at one. A reduction to a planar lattice
is also used for Bravais lattices by Luo and Wei (arXiv:2611.19696); no
result of that paper or unverified numerical lattice value is assumed.

Exploratory comparisons indicated separate triangular and square
regions. A numerical minimum at either one would not exclude any
competitor. The final checks instead cover all gaps, using independent
single-step bounds for larger gaps and a coupled constraint on horizontal
shifts for small gaps. The square support is compared strictly against a
triangular trial. Only the triangular support can attain equality.

Exploration also included finite index sums for simple hexagonal, diamond
and body-centered cubic starting configurations. Coordination counts alone
were not used as a bound: independent counts for the shells can overestimate
the attraction. There is no claim classifying all local minima or ranking
the second one.

Verification order:

1. Certify a positive-type minorant and exclude noncompact ranges by
   integer row sums.
2. Certify interior triangular stationarity, the trial comparison, and
   two quadratic supports by Arb matrix checks with explicit tails.
3. Verify the two-gap Fourier comparison and the majorant constants.
4. Recompute both complete box covers from their initial domains. No
   exploratory optimization, candidate coordinates or precomputed
   exclusion tree is read.

Correction: the second reciprocal shell has total weight 44 for each
coordinate, including both signs. An earlier calculation counted half
that weight in the second-plane loss. The checker now enumerates the
whole shell and uses six intervals for the longer squared planar basis
length, with tighter reciprocal bounds on each. The two-gap estimate
covers the entire range needed in the conclusion. The small-gap checker
also rejects a shift box directly when an upper bound on one opposite-
corner mean lies below the separation cutoff.

The large-gap computation processed 835037 nodes, including 374566 score
exclusions, and reached depth 53. The small-gap computation processed
432229 outer nodes and 115422916 shift nodes. Independent checks of the
shell weights through index 63 and a higher-precision recalculation of
the six Fourier intervals confirmed the revised estimates.

The integrated verifier was run in a clean environment with PATH set to
the system compiler directories and Python flags `-I -B -W error`. The
normal run and a second run with `-O` exited zero, had empty stderr and
produced byte-identical output matching `check_output.txt`. The two runs
in parallel took 2 minutes 48 seconds on the test host. Passing `--extra`
exited with status 2, empty stdout and a usage message on stderr.
