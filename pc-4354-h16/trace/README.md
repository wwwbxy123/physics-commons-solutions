# Working record for PC-4354-h16 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 21:24 | 2026-12-27 04:17 | 1571 | found the proof, wrote the programs and the text |
| reviewer (v1) | Gemini | 2026-12-27 04:23 | 2026-12-27 10:02 | 130 | separate session, took no part in the solution; audited version 1 and re-ran checks |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (74): the step the session was working on, as it described it
- `note` (1): text the session wrote about its work
- `command` (213): shell command, with a short title
- `output` (212): printed result of the command before it
- `output of background command` (128): printed result of a command that ran longer
- `write file` (53): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (197): a change of a file
- `read file` (823): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 667 of the 2535 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 21:24 | solver | Reading H16 rules, prior proofs, and references |
| 12-25 21:25 | solver | Diagnosing exact U_c gap budget and prior experiments |
| 12-25 21:51 | solver | Running Q_c gap-budget diagnostics and fixing marginal SDP |
| 12-25 22:19 | solver | Writing review stage 1 APPROACH.md and posting for review |
| 12-25 22:21 | solver | Prototyping Stage-2 4x4 open and co-moving RDM bounds |
| 12-25 22:41 | solver | Auditing 1x2 dimer and 2x2 BDL SW before double-matching IMS |
| 12-25 22:53 | solver | Running strict SW go/no-go audit and Route B check |
| 12-25 23:31 | solver | Evaluating #5804 L_+ and #6406 10.92-to-11.93 gap |
| 12-25 23:39 | solver | Testing marked-line L_+ and inspecting LP ablations |
| 12-26 00:03 | solver | Verifying 1-hole SU(2) SOS and testing C1 L_0 rerouting |
| 12-26 00:59 | solver | Testing exact release_v1 3x4 Stage-2 recipe and gap budget |
| 12-26 01:14 | solver | Checking remote wave1 results and running H16 diagnostics |
| 12-26 02:05 | solver | Writing CPTP v3 and 3x4/4x4 diagnostics |
| 12-26 02:11 | solver | Running CPTP/3x4 diagnostics and wiring fast verifier |
| 12-26 02:36 | solver | Running Riccati sensitivity, v1 benchmark, and mott_002 smoke tests |
| 12-26 02:44 | solver | Checking smoke logs, Wave 1 results, and Riccati sensitivity |
| 12-26 03:07 | solver | Verifying mott_002 hygiene and testing blocked-hop lambda vacancy |
| 12-26 03:28 | solver | Running exact zero-loss CAR-bath K14 lambda diagnostic |
| 12-26 03:36 | solver | Running fast K14 CAR-bath and CPTP O_x / SW diagnostics |
| 12-26 03:47 | solver | Scanning Q1 boxes for H_R(lambda) and staging mott_003 |
| 12-26 03:59 | solver | Checking verify_car, mott_003 smokes, and Q1 exact-B scan |
| 12-26 05:18 | solver | Adding theta_0 (S_pe2) to verify_box.cpp and verify.py |
| 12-26 05:32 | solver | Testing verify_box theta_0 and preparing T3/CAR tiers |
| 12-26 06:02 | solver | Drafting release_v1 PROOF.md while CAR tiers and tests run |
| 12-26 06:20 | solver | Implementing Option A gated cv_w and fixing polytope prep |
| 12-26 06:50 | solver | Shrinking T1/T2 polytopes and auditing C++ warnings |
| 12-26 06:57 | solver | Running T2 poly, Option A analytic check, and T3 freeze |
| 12-26 07:02 | solver | Verifying T1/T2 analytic, exporting CAR, and launching T2 freeze |
| 12-26 07:29 | solver | Rebuilding verifier, verifying fast dump_d, and restarting T2 freeze |
| 12-26 07:44 | solver | Running T3 (U_s=11.994) and T2 freezes after Wave 5 46/46 CAR pass |
| 12-26 09:06 | solver | Dispatching mott_005b screen and launching T1 freeze |
| 12-26 09:35 | solver | Checking T1/T2 freeze progress and preparing polish |
| 12-26 09:38 | solver | Polishing T3 and T2 certificates on CPU 9 |
| 12-26 10:38 | solver | Diagnosing T1/T2 s_ric and re-solving h0 |
| 12-26 10:48 | solver | Diagnosing T1/T2 s_ric duals and FFT U_c |
| 12-26 10:59 | solver | Re-solving h_0 and freezing T2 (t2b) and T3 (t3b) |
| 12-26 12:04 | solver | Inspecting T2b and T3b freeze results and s_ric |
| 12-26 13:20 | solver | Preparing T2c from converged T2b r2 and checking T3c2 |
| 12-26 13:57 | solver | Checking T2c slack, T1b progress, and wave5/d results |
| 12-26 14:06 | solver | Verifying T3 final cert and spot-checking T2cb on wave5d fails |
| 12-26 14:17 | solver | Launching T2c2 full-2799 polish and requesting mott-005e |
| 12-26 14:23 | solver | Diagnosing T1 threshold across t1/t1b/t2b/t3b cut pools |
| 12-26 14:45 | solver | Validating T1c (U=11.85, theta=theta0=9/20) and launching freeze |
| 12-26 15:09 | solver | Bumping and exporting T2c2 for mott-005f and checking T1c |
| 12-26 15:11 | solver | Dispatching mott-005f and running C++ spotchecks tail |
| 12-26 15:30 | solver | Launching T2c3 surgical polish on 26 remaining fails |
| 12-26 15:44 | solver | Backing up T1c it=16, running FFT and U=11.90 CAR tiers |
| 12-26 15:52 | solver | Certifying U=11.90 CAR tiers locally and prepping T1d |
| 12-26 16:04 | solver | Exporting T2c3, spot-checking 26 fails, staging mott-005g |
| 12-26 16:11 | solver | Dispatching mott-005g and stopping T2c3 to launch T1d |
| 12-26 16:12 | solver | Launching T1d freeze at U=11.90 (119/10) on CPU 14 |
| 12-26 16:17 | solver | Dry-running release_v1 drafts and smoke-testing release_v2 scripts |
| 12-26 16:30 | solver | Inspecting 3 remaining T2c3b fails (553, 2175, 488) |
| 12-26 16:33 | solver | Testing convex mix and monotone bump on 3 T2c3b fails |
| 12-26 17:01 | solver | Dispatching mott-005h (T2c4) and staging mott_006 |
| 12-26 17:12 | solver | Exporting/staging T1db (U=11.90) and checking wave5/h |
| 12-26 17:15 | solver | Dispatching mott-005i (T1db) and running pre-freeze audit |
| 12-26 17:30 | solver | Verifying T2c4 parity and fetching mott_w5i (T1db) |
| 12-26 17:34 | solver | Applying targeted p_nn bump to 8 T1db Q0 nn fails |
| 12-26 19:14 | solver | Analyzing mott_006 wave 6 results for M3/M4 |
| 12-26 20:22 | solver | Writing batch_stage 2-layer SW audit scripts |
| 12-26 20:37 | solver | Verifying batch_stage scripts and preparing request |
| 12-26 21:09 | solver | Analyzing mott_007 2-layer SW results |
| 12-26 22:15 | solver | Auditing completed mott_006 and mott_007 results |
| 12-27 04:23 | reviewer (v1) | Checking freeze manifest, host status, and package files |
| 12-27 04:24 | reviewer (v1) | Launching clean-env replay and running static/hygiene checks |
| 12-27 04:26 | reviewer (v1) | Writing independent math, binary, and tamper-test scripts |
| 12-27 04:42 | reviewer (v1) | Running independent math, C++ POU, and tamper suites |
| 12-27 05:01 | reviewer (v1) | Checking C++ harness, tamper tests, and replay progress |
| 12-27 05:02 | reviewer (v1) | Investigating S_pe1 D_sub failure in C++ harness |
| 12-27 05:07 | reviewer (v1) | Running fixed C++ POU harness and collecting metadata |
| 12-27 05:15 | reviewer (v1) | Running tamper suite part 2, O0 diff, and ASan+UBSan |
| 12-27 06:04 | reviewer (v1) | Cleaning scratch builds and drafting REPORT.md |
| 12-27 10:02 | reviewer (v1) | Finalizing REPORT.md and cleaning temporary files |
