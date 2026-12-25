# Working record for PC-90655 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 08:37 | 2026-12-24 05:51 | 1457 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 10:11 | 2026-12-23 10:35 | 39 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 06:44 | 2026-12-24 08:29 | 114 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (65): the step the session was working on, as it described it
- `command` (328): shell command, with a short title
- `output` (326): printed result of the command before it
- `output of background command` (129): printed result of a command that ran longer
- `write file` (145): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (170): a change of a file
- `read file` (436): a file that was read (name only)
- `web search` (11): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 123 of the 1736 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 08:38 | solver | Reading Grover arXiv:2612.19847 completely |
| 12-23 08:45 | solver | Exploring benchmark models and candidate proof strategies |
| 12-23 09:44 | solver | Testing rigorous 2-sided star monogamy and dist-2 blocking |
| 12-23 09:51 | solver | Generating and certifying release_v1 at U >= 15.2t |
| 12-23 10:05 | solver | Auditing and verifying release_v1 proof and certificate |
| 12-23 10:11 | reviewer | Reading pc90655 problem statement and main source |
| 12-23 10:15 | solver | Testing fermionic cluster bounds to reach U = 12t |
| 12-23 10:17 | reviewer | Inspecting frozen pc90655/release_v1 package |
| 12-23 10:19 | reviewer | Auditing PC-090655 proof and verifier |
| 12-23 10:35 | reviewer | Writing PC-090655 worker report |
| 12-23 11:41 | solver | Testing R-step Schur, Nagaoka SDP, and SW thresholds |
| 12-23 12:08 | solver | Dissecting Q_c gap on T10 and 4x4 torus |
| 12-23 12:22 | solver | Testing optimized 3x3 and 3x4 sub-path Q_c at U=12 |
| 12-23 12:45 | solver | Testing rigorous vacancy bounds and beta_grow on 3x3 |
| 12-23 12:58 | solver | Verifying negative s2 h-sharpening and fixing M_C^dyn 3x3 test |
| 12-23 13:48 | solver | Checking dw_alpha LP run and verifying exact identity |
| 12-23 13:56 | solver | Testing collinear P3 fix and building fast C++ helper |
| 12-23 14:10 | solver | Compiling and running zero-sum K-lending LP at U=12 |
| 12-23 14:18 | solver | Running exact-adjoint K-lending LP (len1 and mode 1) |
| 12-23 14:35 | solver | Inspecting v4 sweep logs and preparing tb_col test |
| 12-23 14:45 | solver | Building fast_build_v5 and running tb_col sweep |
| 12-23 14:53 | solver | Building fast_build_v6 and running exact-pq0 tb_col sweep |
| 12-23 15:10 | solver | Building fast_build_v7 and testing m4_100 and c1/c2 split |
| 12-23 15:31 | solver | Running fast lam/mu sweep and inspecting Barta/polytope |
| 12-23 16:25 | solver | Checking v8 clean runs and SW audit |
| 12-23 16:45 | solver | Running P_sing and 0.85t gap diagnostics |
| 12-23 16:55 | solver | Running v9 88-channel 3x3 sweep |
| 12-23 17:02 | solver | Verifying and launching v10 joint SDP |
| 12-23 17:13 | solver | Checking v10 alpha-SDP progress and dimer bound |
| 12-23 17:18 | solver | Running v10 alpha-SDP and verifying dimer v2 |
| 12-23 17:39 | solver | Checking pre-restart v10 results and testing v11 |
| 12-23 18:02 | solver | Verifying 20x20 E2E identity and running full-coverage LP |
| 12-23 18:20 | solver | Compiling verify_box.cpp and diagnosing fast_ipm |
| 12-23 18:27 | solver | Testing verify_box and dimer_v3 while CL1b runs |
| 12-23 18:37 | solver | Optimizing verify_box and schur_cert for fast certification |
| 12-23 18:52 | solver | Diagnosing U=12.11->11.95 levers and launching CL2b |
| 12-23 19:01 | solver | Running CL2b/CL2c and writing build_cert_v2.py |
| 12-23 19:22 | solver | Hardening verifier code and checking dimer proof |
| 12-23 19:26 | solver | Drafting proof and v2 verification test suite |
| 12-23 19:40 | solver | Stopping CL2c and testing compiled v2 verifier |
| 12-23 20:01 | solver | Launching CL3a SDP and speeding up verify_box |
| 12-23 20:05 | solver | Checking runs and updating verifier for E3 and hints |
| 12-23 20:16 | solver | Compiling, auditing, and benchmarking updated verifier |
| 12-23 20:35 | solver | Running exact-h E3 freeze LP (FRZ1) at U = 12t |
| 12-23 20:45 | solver | Profiling verifier and monitoring FRZ1 freeze SDP |
| 12-23 20:50 | solver | Optimizing certified Schur verifier and checking FRZ1 |
| 12-23 21:11 | solver | Launching pinned-core FRZ2 and preparing FRZ3 |
| 12-23 21:51 | solver | Launching tight-margin FRZ4 (dl=0.45, R=280) and checking FRZ3 |
| 12-24 01:27 | solver | Checking FRZ6a_str and FRZ6b_str strict polish runs |
| 12-24 01:54 | solver | Diagnosing FRZ6b_str it=6 and refreshing pinned-core h0 |
| 12-24 02:07 | solver | Building cert_frz6b_dm1.json and pre-screening all 2799 boxes |
| 12-24 02:23 | solver | Running fast_patch strict polish on FRZ6b with exact drops |
| 12-24 02:46 | solver | Running full 2799-box check and 130-box verify_box smoke test |
| 12-24 03:09 | solver | Assembling release_v2 and running static audit before official verify |
| 12-24 03:09 | solver | Running official release_v2 verify.py --jobs 2 certification |
| 12-24 03:15 | solver | Monitoring release_v2 verification and reviewing fill_docs.py |
| 12-24 03:58 | solver | Inspecting BOX 1371 failure while shards finish |
| 12-24 04:23 | solver | Applying monotone pq[47] fix and launching official verify.py |
| 12-24 05:37 | solver | Running post-verification audits and final tracker check |
| 12-24 05:47 | solver | Generating final docs, running full audit, and hashing release_v2 |
| 12-24 05:51 | solver | Freezing release_v2 and reporting completion to lead agent |
| 12-24 06:46 | second reviewer | Auditing PC-90655 v2 (2D Hubbard Mott gap) |
| 12-24 08:18 | second reviewer | Running PC-90655 Part 1 checks and inspecting asm/citations |
| 12-24 08:26 | second reviewer | Finishing optional ASan check and preparing PC-90655 report |
| 12-24 08:28 | second reviewer | Writing PC-90655 v2 worker report |
