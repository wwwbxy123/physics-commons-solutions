# Working record for PC-4354-h19 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 21:24 | 2026-12-26 11:26 | 623 | found the proof, wrote the programs and the text |
| reviewer (v1) | Gemini | 2026-12-26 11:32 | 2026-12-26 12:30 | 105 | separate session, took no part in the solution; audited version 1 and re-ran checks |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (32): the step the session was working on, as it described it
- `command` (89): shell command, with a short title
- `output` (89): printed result of the command before it
- `output of background command` (29): printed result of a command that ran longer
- `write file` (55): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (129): a change of a file
- `read file` (305): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 159 of the 899 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 21:24 | solver | Reading H19 rules, specs, and reference proofs |
| 12-25 21:30 | solver | Building momentum-space bootstrap prototype for H19 |
| 12-25 22:01 | solver | Writing review stage 1 APPROACH.md and testing all-q routes |
| 12-25 22:13 | solver | Writing arrow_h19.cpp and running exactness checks |
| 12-25 22:31 | solver | Running exactness checks and arrow-diagram benchmarks |
| 12-25 22:55 | solver | Verifying fast kernels, gamma shift, and SD-GS certifier |
| 12-25 22:58 | solver | Running all-q head-to-head and fast periodic sweeps |
| 12-25 23:00 | solver | Writing exact Gram kernel and designing FE_UPWARD verifier |
| 12-25 23:25 | solver | Compiling FE_UPWARD verifiers and checking flq_gs |
| 12-25 23:44 | solver | Recompiling verifiers and launching v3 local probes |
| 12-25 23:46 | solver | Running loc_ti, q2, and j34 probes; writing cert builder |
| 12-26 00:10 | solver | Running tamper tests and v4 PW_LOC combo probes |
| 12-26 00:36 | solver | Starting H19P J=3,4 and tail production certificates |
| 12-26 01:59 | solver | Checking H19 cert progress and adding checkpointing |
| 12-26 02:07 | solver | Running H19P and H19L production certificate queues |
| 12-26 06:54 | solver | Packing H19L certs and parallelizing remaining H19P certs |
| 12-26 06:58 | solver | Checking edits and preparing Slot A2 queue |
| 12-26 07:01 | solver | Running Slot A2 calibration, ASan, and H19P queue |
| 12-26 10:18 | solver | Stopping optional j8_10 and packing release_v1 |
| 12-26 10:41 | solver | Staging H19 release_v1 files and checking docs |
| 12-26 10:42 | solver | Running clean-env verify.py replay and tamper suite |
| 12-26 11:23 | solver | Recomputing q->0 ceiling and cleaning work scratch |
| 12-26 11:24 | solver | Finalizing logs, shared notes, and post-freeze checks |
| 12-26 11:32 | reviewer (v1) | Checking release integrity and reading core files |
| 12-26 11:32 | reviewer (v1) | Reading remaining source files and PROOF.md |
| 12-26 11:33 | reviewer (v1) | Launching clean-env replays and checking external refs |
| 12-26 11:35 | reviewer (v1) | Writing independent cert, math, and ED audit scripts |
| 12-26 11:46 | reviewer (v1) | Running math/ED checks and inspecting hygiene/objdump details |
| 12-26 11:47 | reviewer (v1) | Running ASan/UBSan, O0-vs-O2 parity, and writing tamper suite |
| 12-26 12:19 | reviewer (v1) | Checking background task and verifying exact citations |
| 12-26 12:23 | reviewer (v1) | Checking all 19 cert margins and post-audit integrity |
| 12-26 12:24 | reviewer (v1) | Writing review stage 2 audit report |
