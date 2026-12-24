# PC-90726: positive-temperature charge order at strong coupling

This is a partial answer to [Physics Commons #5727](https://github.com/OpenRSI-Foundation/physics-commons/issues/5727). It addresses **Milestone 1** for the original half-filled, spinful, zero-flux two-dimensional Holstein model with untruncated phonons.

Put $E_p=g^2/\omega_0$, $S=g^2/\omega_0^2$ and $\tau=t/E_p$. For absolute constants $S_0,\tau_0,A$ the proof gives

$$
 \liminf_{L\to\infty,\ L\ \mathrm{even}}m_L^2\ge 1/2
 \quad\text{if}\quad S\ge S_0,\quad 0<\tau\le\tau_0,\quad
 \beta E_p\ge 10 A\max(S,\tau^{-2}).
$$

The result does not prove small-hopping order for arbitrary positive $S$, or determine the full phase diagram. The constants are not intended as physical estimates of the transition temperature.

## Argument and files

- `PROOF.md` gives the analytic proof and references. It constructs two complementary normal forms, one using a local commutator to isolate virtual hopping and one using a smooth electronic rotation followed by stationary recentering of the oscillator wells. A common trace-norm estimate on time slabs makes the signs and winding sectors accessible to a direct dilute-contour argument. A temporary Galerkin compression is removed at fixed finite volume with estimates uniform in the compression.
- `verify.py` gives supplemental exact checks, not a formal verification of the proof. It checks particle-hole phases and two-hop factors, fermionic reordering in closed histories, support inclusion-exclusion, the winding projection, and example numerical choices for the final elementary contour inequalities. It does not compute a range of admissible microscopic $S_0,\tau_0$.
- `check_output.txt` is the standard output of those checks; `log.md` records the approach and limitations.

Run from this directory with Python 3.10 or later (standard library only):

```sh
python3 -I -B -O -W error verify.py
```

The script exits with code zero and prints `VERIFIED` on success. The proof does not require the script. Sources are listed in Section 8 of `PROOF.md`, with the distinction between the modified models of earlier work and the Hamiltonian here.
