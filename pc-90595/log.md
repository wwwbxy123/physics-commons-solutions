# Work log, PC-90595, extinction side

Times are UTC, 23 December 2026. The work was done by an AI agent (Opus 5.6) on one workstation (12 cores, 94 GB RAM), directed by the contributor. Numbers marked "float" are floating-point results and prove nothing by themselves.

* 22 December, 23:24  While working on another problem (PC-90615, contact process), read two papers on lower bounds for oriented percolation: Couronné (arXiv 2308.11259) and Correia (preprint, https://doi.org/10.5281/zenodo.25263476). The second one certifies a test function given as a matrix product
  on 2^60 window states, with chains of positive semidefinite matrices and an adaptive prefix tree. Only the paper was read; its programs and data were not downloaded.
* 07:36  Looked for a second problem to which the method worked out for PC-90615 (matrix-product function for the drift of the right edge, covering sets) can be carried over. Chose PC-90595, extinction side; no submission on this side at that time (#5278 is on the survival side).
* 07:39 – 07:43  Window process behind the edge in discrete time; exact tables for small windows (float). First solver with matrix products (`op.cpp`); it agrees with the tables for 8 sites to 1e-14.
* 07:43 – 07:47  Drift α for matrix size 24 (float). p = 0.642: 20 sites +0.0261, 40 sites +0.0061, 60 sites −0.0043. p = 0.643: +0.0332, +0.0153, +0.0066. p = 0.644: +0.0401, +0.0242, +0.0170. So 0.643 needs about 90 sites at least.
* 07:46 – 07:56  Split one time step into a random and a deterministic part, with a second function g; wrote the exact verifier. Test case with 12 sites and p = 0.63: proved, bounds −0.0186 (a) and −0.0137 (b), brute force −0.01858 and −0.01370. Soundness test on perturbed certificates: 360 inequalities, 166 violated, none accepted.
* 07:49 – 07:54  An accelerated iteration (large steps of a stabilised scheme) diverged for 120 sites. Dropped.
* 08:05  Read the construction in Belitsky and Ritchie (arXiv math/0412348): the comparison process used here is a slightly simplified version of theirs. With 10 sites the drift vanishes at p = 0.63314 here; their published value with 9 sites behind the edge is 0.63328.
* 08:05 – 08:19  120 sites at p = 0.643: α = −0.0066 (float). The errors of the solution at sparse words are too large: +0.44 with matrices of size 24, +0.021 with size 48, against a margin of 0.0066. A lower density of the weight behind the edge makes the iteration diverge.
* 08:19 – 08:29  New weight for the least-squares fits: a hidden Markov measure with a dense and a sparse phase (`op3.cpp`). The errors drop from 0.44 to 0.009 for size 24 and from 0.027 to 0.0011 for size 48, and the iteration is stable. The sum of the largest values of the two inequalities is now −0.0053, so 0.643 is within reach.
* 08:29 – 08:38  First exact run with matrices of size 48 stopped: no class finished. Two causes. (1) A conversion of very large integers to floating point overflowed; fixed. (2) The covering sets are too large: their error grows by a factor 1.65 for every 10 sites, and the number of prefixes explodes.
* 08:39 – 09:02  Made the sets smaller. Weights for the sets from a hidden Markov measure instead of independent sites: error divided by 2.8. Larger matrices for g (96) than for f (48): the errors of inequality (a) drop to 1.2e-4. The weights are improved iteratively with the dual solution of the covering problem; with the correct multipliers this
  reduces the error for the longest chain by another factor of about 4 (without the multipliers it did not converge). New sets are built for the prefixes that remain.
  Look-ahead by one to three sites was also tried and helped only a little.
* 09:03 – 09:27  Complete exact verification with the final program (`check_output.txt`): 121 classes of (a) and inequality (b), 19892 matrix checks, no failure, 23.5 minutes with 20 processes. p_c ≥ 0.643.
* 09:27 – 09:35  Cross-checks with the released programs. Matrix form and definition agree exactly at 122 words of (a) and 30 windows of (b). Direct evaluation of the drift from its definition at 161 windows: between −0.006662 and −0.006288. Small test case: bounds of the verifier −0.018581 and −0.013700, true maxima −0.0185812 and −0.0137000.
  Soundness test with the final program: 360 inequalities, 166 violated, none of these accepted, the other 194 all proved.
* 09:28  Issue tracker: no submission for the extinction side of this problem.
* 09:29  Read the proof again as a referee. No gap found; wordings changed.
* Not done: the milestone 0.644. An extrapolation of the drift values above suggests that more than 300 sites would be needed there, and the covering error grows quickly with the length of the window. A first run with 300 sites was not continued.
