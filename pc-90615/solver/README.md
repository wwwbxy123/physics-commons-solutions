# Solver (not part of the proof)

These programs produced the certificates. The proof does not depend on them: `verify.py` accepts or rejects a certificate no matter how it was found.

* `evo5.cpp` — integrates ∂f/∂t = L f + λ − k(x) − α for the window process, with f(x) = A_2(x_2)⋯A_n(x_n) kept at a fixed matrix size D. After each stage of a stabilised
  Runge–Kutta step the result is projected back by an alternating least-squares fit in a weighted norm. α converges to the speed of the edge.
* `tools.py` — reads and writes solution files, truncates them, evaluates the drift at test states in floating point, and rounds a solution to an integer certificate.
* `small_windows.py` — direct solution for windows n ≤ 12 (values of λ where the drift vanishes).

Build and run:

    g++ -O3 -march=native -ffast-math -fopenmp -o evo5 evo5.cpp
    # evo5 n lambda D dt steps out.bin in.bin|- stages rho_near alpha0 rho_far length noise
    ./evo5  60 1.6  48 0.8 220 a.bin -     11 0.35  0       0.35 20 1e-2
    python3 tools.py certificate a.bin new60.json 8 5 1e-13 44
    ./evo5 100 1.62 48 0.8 200 b.bin a.bin 14 0.35 -0.005   0.2  20 1e-9
    ./evo5 100 1.62 72 0.8  40 c.bin b.bin 14 0.35 -0.0272  0.2  20 1e-10
    python3 tools.py shrink c.bin d.bin 56 0.35:0.2:20
    python3 tools.py certificate d.bin new100.json 81 50 1e-13 46 0.35:0.2:20

The first command (n = 60) was run again from scratch and gave a solution of the same quality as `cert60.json` (drift between −0.0489 and −0.0451 at the test states), not a bit-identical one. `cert100.json` came out of a longer series of runs with several matrix sizes, weights
and time steps. The commands for n = 100 are a short version of that series with the parameters of its last stages; this short version was started from scratch but not run to the end.

The time step must stay clearly below the stability limit that `evo5` prints; otherwise the projection error grows at sparse states. `python3 tools.py residual FILE LAMBDA` prints the range of the drift at several thousand
test states. `cert60.json` was produced by an earlier version of the solver (matrix size 44), `cert100.json` from a solution of size 72 that was truncated to 56.
