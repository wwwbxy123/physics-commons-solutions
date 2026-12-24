# PC-90729: Time reversal and a Kramers doublet per cell

**Scope: Milestone 1, not Milestone 2.** `PROOF.md` proves the obstruction
on the infinite square lattice for every half-odd-integer spin, with no
symmetry or periodicity condition on the preparing gates. It also gives a
linear lower bound on the range-depth product for pure circuit preparation
on finite tori with odd cross-section, independent of the cross-section
size. Section 6 allows global trace distance up to 1/512 from the target.
No conclusion about the asymptotic spectral gap is claimed.

The main construction copies a truncated inverse circuit to two disjoint
bands of the plane. Their interiors become pure product regions, so the
strip between them is a pure factor. Closing this state into a cylinder
and restoring the removed gates preserves the plane's narrow-strip
marginals. Those marginals fix the full state, including its symmetries.
The proof concludes with the one-dimensional half-chain sign argument
of Ogata, Tachikawa and Tasaki.

## Checks

The proof is analytic. The optional `verify.py` checks selected geometry,
spin matrices, and finite circuits using only Python 3.10+ and its standard
library. From this directory run:

```sh
python3 verify.py
python3 -O verify.py
```

Both outputs should match `check_output.txt`. Unknown arguments such as
`--extra` give exit status 2. `log.md` records the checks and what they
are intended to catch.
