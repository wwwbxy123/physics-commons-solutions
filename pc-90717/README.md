# PC-90717: Baxter's eight-vertex pressure

`PROOF.md` gives an analytic proof of the formula and the independent joint limit on even tori in the whole principal regime $c>a+b+d$, $a,b,d>0$. It also gives the iterated limits, a transformation and continuous-extension prescription for every positive quadruple, and the one-sided critical expansion at fixed $\mu$ and regular anisotropy. The exponent is $\pi/\mu$, with a logarithm for even integral exponents and cancellation for odd integral exponents.

One scalar product against a left Perron vector gives an entire function satisfying the functional equation. At the endpoint $x\to0$ with $q/x^2$ fixed, that scalar product has an explicit nonzero limit. We solve the finite logarithmic equations near continuum quantiles along this path and identify the zeros by analytic continuation. The shifted logarithms are compared on both sides of their real quasi-period; an injection adding columns then removes the parity and width restrictions.

## Files and reproduction

- `PROOF.md`: full analytic argument and references.
- `verify.py`: supplementary exact checks. No step of the proof depends on running it.
- `check_output.txt`: standard output of the check script.
- `log.md`: dated research and verification notes, including rejected approaches.
- `README.md`: this guide.

Using Python 3 with SymPy (tested with Python 3.13 and SymPy 1.14), run from this directory:

```sh
python3 -I -B -O -W error verify.py
```

The script checks algebraic reductions, enumerates all edge assignments of the $2\times4$ torus, and checks the three pressure examples in the statement using exact rationals and a geometric tail bound. For the last check, the $m$th correction to $\log c$ is between $0$ and $2x^{2m}/(m(1-q^2))$, since $x^m+x^{-m}-z^m-z^{-m}$ lies in $[0,2x^{-m}]$ and $0\le q^m<x^{2m}$. The tail after $L$ terms is at most $2x^{2L+2}/((L+1)(1-q^2)(1-x^2))$. Success is indicated by `VERIFIED` and exit status zero. This is a consistency check, not a formal proof checker.

## Sources

The problem, formula and historical context are from [Physics Commons #5697](https://github.com/OpenRSI-Foundation/physics-commons/issues/5697). The proof lists the theta and Jacobi identities used from NIST DLMF and credits Baxter's functional-equation work, the rigorous six-vertex root analysis of Duminil-Copin et al., and related finite transfer-matrix work.
