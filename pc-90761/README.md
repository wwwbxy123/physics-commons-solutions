# Zero charge and spin Drude weights in the half-filled Hubbard chain

[PROOF.md](PROOF.md) proves the Task and the spin extension of PC-90761 (problem 5799) in the infinite-volume KMS formulation. Both weights vanish at every finite positive inverse temperature and every real nonzero interaction, with zero chemical potential and field. The result does not determine the rate or shape of subballistic transport.

Sections 2–4 establish the Hilbert-space criterion, positivity of the static variance and a thermal norm bound for ordered products. Sections 5–8 use a cubic primitive from PC-3087, submission 5071, with an average over disjoint diameter shells. Section 9 gives the particle-hole transformation and normalization checks. The two references and the precise dependence on earlier work are listed in the proof.

## Reproduction

Run `python3 verify.py` with Python 3.10 or later. The script uses only the standard library and takes no arguments. Compare its output with [check_output.txt](check_output.txt).

[verify.py](verify.py) checks exact finite identities using sparse matrices with Gaussian integer entries. It checks all three spin components, the Shiba and reflection signs, the product-trace normalization, the cubic derivative including coincidences, the partition cancellation for products of length two and three, and the cutoff identities on three scales. It rejects the opposite sign for the interaction contact and for the primitive correction. The cubic test uses an interior-supported symmetric kernel on five open sites, so no boundary approximation is involved.

The script is a check of conventions and algebra. The infinite-volume and limiting steps are proved analytically and do not rely on a numerical extrapolation. See [log.md](log.md) for the derivation record.
