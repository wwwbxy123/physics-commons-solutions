# PC-90701: spectral-parameter independence and a low-temperature product theorem

## Results

We address [the Baxter–Kelland polarization problem, PC-90701](https://github.com/OpenRSI-Foundation/physics-commons/issues/5696). All weights are strictly positive and $c>a+b+d$; the parameters $(q,x,u)$ and both definitions of polarization are exactly those of the problem.

* **Entire principal regime, staggered-field definition:** the even-torus expectation at the specified edge has an infinite-volume limit at every real $h>0$. The subsequent $h\downarrow0$ limit exists and depends only on $q,x$, not on $u$. It is in $[0,1]$.
* **Fixed-boundary squares:** for $(a+b+d)/c<1/48$ we prove existence and the exact value

$$
P_0=\prod_{n\ge1}\left(\frac{1+q^n}{1-q^n}\frac{1-x^{2n}}{1+x^{2n}}\right)^2=\frac{k_1'I_1}{k'I}>0.
$$

* **Staggered-field evaluation:** if any member of a fixed $(q,x)$ family satisfies $(a+b+d)/c<1/48$, then every member, for all $0<u<\lambda$, has the displayed field answer. A sufficient test involving just $q,x$ is given in Theorem B. The two definitions agree within the low-temperature simplex.

These are **partial** results. We have not proved strict positivity or the value in the entire principal regime, general agreement of the two limits, or the critical asymptotic. Thus we do not claim either complete milestone. The product theorem applies to an open three-parameter region, including positive $d$ off $ab=cd$.

## Proof guide

1. `PROOF.md`: after staggering by the prescribed ground arrows, connected sets of nonconstant relative spin patterns control the signed-to-unsigned partition function ratio on grids with two open ends. Exact finite Yang–Baxter exchanges and corner moves give reflection equations. Holomorphic continuation through perpendicular rays, periodicity and sign parity determine the ratio, giving the low-temperature fixed-boundary answer.
2. `PRESSURE.md`: an analytic computation at the symmetric point, adapting Sections 2–5 of the companion solution to [PC-90717](https://github.com/OpenRSI-Foundation/physics-commons/issues/5697). Scalar projection, continuation of quantiles and a midpoint sum with a logarithmic singularity removed give an equality for one real rapidity. This supplement is included in full, so the proof does not depend on the companion submission being published or accepted.
3. `FIELD.md`: a local Lee–Yang disk argument gives the inner field limit. Boundary unitarity on the complex rapidity strip controls every fixed-polarization Fourier coefficient, and subharmonicity propagates equality at exponential scale. This proves spectral-parameter independence (Theorem A). A small/large polymer comparison identifies the slope with the fixed-boundary value in the low-temperature simplex, giving Theorem B.

## Reproduction

Run from this directory, using only Python 3.10 or newer (tested with Python 3.13.18):

```bash
python3 -W error -I -B -O verify.py
```

`verify.py` uses `int` and `fractions.Fraction` for auxiliary consistency checks; the proofs are analytic and require no program. `check_output.txt` is the actual standard output. Success returns 0 and ends with `VERIFIED`; a failed check returns 1 and ends with `NOT VERIFIED`. The checker tests both tree bounds and the strip constants, all 16 staggered vertex patterns, and three exact Yang–Baxter instances at rational points from the Jacobi addition law. It enumerates the parity solutions for the finite corner moves and the adjacent-ray exchange with a top connector at quadrant side lengths 1 and 2. It also checks the tree moment, selected Fourier coefficient identities and the spin counts in every polarization sector of a 2 by 4 torus, including the face twists. The enumeration is not an extrapolation to infinite volume.

`log.md` records the work in UTC. Primary sources are listed in `PROOF.md`; the pressure supplement credits the adapted material separately. An AI agent performed the derivation, writing and verification, using Python, SymPy, NumPy and mpmath during development.
