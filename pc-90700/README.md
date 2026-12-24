# PC-90700: Dilute steps of the cubic Ising interface

This is an analytic solution of parts (a) and (b) of [Physics Commons issue #5690](https://github.com/OpenRSI-Foundation/physics-commons/issues/5690), in the normalization of that question. For all sufficiently large fixed inverse temperatures, writing $s=\sigma_\beta(0)$ and $\tilde s=\sigma_\beta(0)+\sigma_\beta''(0)$,

$$
f_\beta(m)=f_\beta(0)+s|m|+\frac{\pi^2}{6\beta^2\tilde s}|m|^3+o(|m|^3),\qquad 0<\tilde s<\infty.
$$

The axial edge exponent is $3/2$. The result does not assert the extension to arbitrary azimuths or all temperatures with a facet. No explicit low-temperature threshold is claimed.

## Argument

The full nearest-neighbour transfer matrix in a plane transverse to an axial step admits a local change of basis. It isolates the flat and single-step sectors without requiring a gap above the whole band of monotone states. The remaining interactions require defects or nearby pairs. A diagonal-chain encoding, an inverse expansion, and a fermionic quadratic-form bound reduce the dilute pressure to the quadratic part of the one-step dispersion. A separate infinite-band calculation of the projected single-step cost identifies the stiffness. It uses the known geometric equality of the directional derivative with the step free energy per unit length as stated in the question; Section 7.1 spells out the axis and length conventions. Part (a) does not use this isolated-step result.

## Contents and reproduction

- `PROOF.md` contains the proof, with the relation to earlier work and references in Section 8.
- `verify.py` is a supplementary exact finite check, not a premise of the proof. It checks the transfer normalization in a $2\times2\times2$ box, the local rotation equations to fourth order in the temporal activity on small patches, diagonal-chain encoding and corner moves on every $3\times4$ and $4\times3$ slice with ordered side heights in the slice range, operator-gas inversion on four sites, and time stabilization of a single-step series on a finite strip through fourth order in $q$. All arithmetic is integer or rational. The control value $q=1/5$ is only a test of the algebra at finite order, not a temperature for which the theorem is asserted.
- `check_output.txt` is the saved output of the optimized Python run.
- `log.md` records work and unsuccessful routes in UTC.

Use Python 3.10 or later (standard library only, tested on 3.13.18):

```bash
python3 -W error -I -B -O verify.py
```

The run took about 14 seconds on a shared Linux machine, exited zero with empty stderr and ended with `VERIFIED`. Dropping `-O` gave identical output. These checks are finite consistency tests; the estimates uniform in the strip width, number of steps and small slope are arguments in the proof, not numerical extrapolations.
