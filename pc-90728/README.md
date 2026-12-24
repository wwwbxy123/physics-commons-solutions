# PC-90728: Logarithmic upper bound and radial Wegner estimate (partial result)

This submission is a **partial result** for PC-90728; it does not complete any full milestone or resolve the Task. For the infinite-volume random-hopping honeycomb (brickwall) operator with independent $\mathrm{Uniform}[0,1]$ bond weights and density-of-states measure $\nu$ per site, [PROOF.md](PROOF.md) proves:

- $\nu([-e^{-T}, e^{-T}]) \le C T^{-5/3}(\log T)^{1/3}$ for all sufficiently large $T$, hence $\nu(\{0\}) = 0$, $D(E) = \nu([-E, E])/2$, and the Milestone 3 limit $\lim_{E \downarrow 0} |\ln E|^\alpha D(E) = 0$ for every $0 < \alpha < 5/3$;
- the radial Wegner bound $\nu([u, v]) \le \frac{3}{2}\log(v/u)$ for all $0 < u < v$, giving absolute continuity of $\nu$ on $\mathbb{R}$ together with symmetry and $\nu(\{0\}) = 0$;
- the explicit one-site lower bound $D(E) \ge \pi E^3 / 30$ for $0 < E \le 1$.

The proof is analytic and self-contained. [verify.py](verify.py) is an optional exact-integer finite check (Python 3 standard library only):

```sh
python3 -I -B -W error verify.py
python3 -I -B -O -W error verify.py
```

Both commands reproduce [check_output.txt](check_output.txt). They do not certify the asymptotic or probabilistic estimates in [PROOF.md](PROOF.md). See [log.md](log.md) for scope and obstacles to full Milestone 3.
