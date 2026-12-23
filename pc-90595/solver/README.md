# Solver (not part of the proof)

These programs produced the certificate. The proof does not depend on them: `verify.py` accepts or rejects a certificate no matter how it was found.

* `op.cpp` — first solver: iterates g ← fit(1 − 2j + f(x′) − α), f ← fit(E[g | x]) with f(x) = A_2(x_2)⋯A_n(x_n) and g(z) = B_0(z_0)⋯B_n(z_n) at a fixed matrix size D. Weighted least-squares fits, weight = product measure. α converges to the speed of the edge.
* `op3.cpp` — the same iteration with a hidden Markov weight: the sites are drawn with one of two densities (here 0.5 and 0.05) that alternate along the word (probability 0.05 per site to change). The normal equations at each site are solved by conjugate gradients. With the environment variable `GONLY` set, f is kept fixed and only g is fitted;
  g can then have larger matrices than f.
* `make_certificate.py` — brings f and g to canonical form with respect to this weight, truncates the matrices and rounds them to integers.
* `opres.cpp` — floating-point search for the largest values of the two inequalities (random words of several densities, then greedy single-site changes).
* `small_windows.py` — exact tables for windows of up to about 12 sites (values of p where the drift vanishes).

Commands that led to `cert120.json.gz` (window of 120 sites, p = 0.643). Not listed: runs that were not used further.

    for s in op op3 opres; do g++ -O3 -march=native -ffast-math -fopenmp -o $s $s.cpp; done
    ./op   60 0.643 24 1320 v60.bin    -          0.35 0.35 20 1e-3
    ./op  120 0.643 24 1800 c24.bin    v60.bin    0.35 0.2  20 1e-6 0
    ./op3 120 0.643 24  480 g24.bin    c24.bin    0.5 0.05 0.05 0.05 1e-8  -0.00664
    ./op3 120 0.643 48   30 g48.bin    g24.bin    0.5 0.05 0.05 0.05 1e-9  -0.00658
    ./op3 120 0.643 48  120 h48.bin    g48.bin    0.5 0.05 0.05 0.05 1e-10 -0.00658
    ./op3 120 0.643 72   72 h72.bin    h48.bin    0.5 0.05 0.05 0.05 1e-10 -0.0065746
    python3 make_certificate.py truncate h72.bin f48.bin 0 0 48 72 0.5 0.05 0.05 0.05
    GONLY=1 ./op3 120 0.643 96 14 fg.bin f48.bin  0.5 0.05 0.05 0.05 1e-11 -0.0065737
    python3 make_certificate.py fg.bin cert120.json.gz 643 1000 38 -0.00336 0.5 0.05 0.05 0.05 1e-8 1e-8 check.bin 48 96
    ./opres check.bin 0.643 300 6

The fourth run was started with 180 steps and stopped by hand after about 30. The programs were changed in small ways between the runs (timing output, a parallel version of the local solver), so a repetition gives a certificate of the same quality, not a bit-identical one. `cert12.json` (12 sites, p = 0.63) was made in the same way with `op.cpp`.
