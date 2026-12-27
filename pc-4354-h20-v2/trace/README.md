# Working record for PC-4354-h20-v3 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 21:24 | 2026-12-27 21:44 | 1392 | found the proof, wrote the programs and the text |
| reviewer (v1) | Gemini | 2026-12-26 06:20 | 2026-12-26 08:00 | 91 | separate session, took no part in the solution; audited version 1 and re-ran checks |
| reviewer (v2) | Gemini | 2026-12-27 19:05 | 2026-12-27 21:28 | 98 | separate session, took no part in the solution; audited version 2 and re-ran checks |
| reviewer (v3, diff check) | Gemini | 2026-12-27 21:55 | 2026-12-27 21:55 | 2 | separate session, took no part in the solution; audited the version 2 to version 3 documentation-only diff and re-ran integrity checks |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (112): the step the session was working on, as it described it
- `note` (7): text the session wrote about its work
- `command` (180): shell command, with a short title
- `output` (177): printed result of the command before it
- `output of background command` (85): printed result of a command that ran longer
- `write file` (65): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (184): a change of a file
- `read file` (770): a file that was read (name only)
- `web search` (3): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 1812 of the 3591 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 21:24 | solver | Reading H20 problem files and existing references |
| 12-25 21:25 | solver | Testing 2-field momentum SDP and inspecting H20 operator set |
| 12-25 21:30 | solver | Auditing Carmelo 2026 and prior art for H20 |
| 12-25 21:33 | solver | Building exact-CAR plane-wave stability SDP and inspecting WLAp |
| 12-25 22:04 | solver | Checking progress and building arrow-diagram H20 SDP |
| 12-25 22:32 | solver | Testing multi-block Option 2b stability SDP |
| 12-25 23:32 | solver | Writing standalone FE_UPWARD verifier verify_ps.cpp and checking scans |
| 12-26 00:14 | solver | Recompiling verifier and running E2E and dm checks |
| 12-26 00:27 | solver | Running HPS1 E2E suite and midpoint-centered U_0 probe |
| 12-26 01:03 | solver | Preparing strong-upper certs and weak-coupling probes |
| 12-26 01:16 | solver | Syncing batch_stage fixes and restarting H20 runs |
| 12-26 01:44 | solver | Designing Wave-2 presets and syncing wave1 results |
| 12-26 01:58 | solver | Hardening verify.py and auditing PROOF_draft.md |
| 12-26 02:09 | solver | Designing and staging Wave 2b SDP presets |
| 12-26 02:26 | solver | Profiling verifier and preparing HPS1 E2 extension |
| 12-26 02:39 | solver | Measuring C-only residuals and checking interval duals |
| 12-26 02:50 | solver | Finalizing request 004 and checking hygiene |
| 12-26 02:54 | solver | Testing long-range rho_D scaling and multi-block support |
| 12-26 03:14 | solver | Auditing frozen-Q E2 code and checking remote results |
| 12-26 03:19 | solver | Sizing Wave-3 long-range rho_D and F4 presets |
| 12-26 03:46 | solver | Posting request 005 and preparing verifier tamper suite |
| 12-26 04:38 | solver | Finalizing verifier guards and assembling release_v1 |
| 12-26 04:50 | solver | Running release_v1 clean-env replay and fixing tamper test |
| 12-26 05:32 | solver | Staging Wave-4 presets and remote request 006 |
| 12-26 05:40 | solver | Building sharded v3 verifier and checking Replay 1 |
| 12-26 06:10 | solver | Filling release_v1 runtime records and checking remote runs |
| 12-26 06:11 | solver | Scanning, freezing, and mirroring release_v1 |
| 12-26 06:16 | solver | Posting release_v1 ready and updating logs |
| 12-26 06:20 | reviewer (v1) | Checking release_v1 integrity and reading core files |
| 12-26 06:22 | reviewer (v1) | Reading PROOF.md, verify_ps.cpp, and Lean definitions |
| 12-26 06:22 | reviewer (v1) | Compiling verifier, inspecting binary, and checking citations |
| 12-26 06:32 | reviewer (v1) | Running binary/static checks and writing ED/adversarial suites |
| 12-26 06:40 | reviewer (v1) | Running static, ED, and adversarial verification suites |
| 12-26 06:47 | solver | Staging Request 007 Wave 4 GPU burst |
| 12-26 06:59 | reviewer (v1) | Running ED/math suite and targeted follow-up probes |
| 12-26 07:04 | reviewer (v1) | Launching dual clean-env replay and finishing section 6 check |
| 12-26 07:05 | reviewer (v1) | Drafting audit report while dual replay runs |
| 12-26 07:43 | solver | Staging request 008 (M_C=M_fine certs and Wave 5 catalog) |
| 12-26 07:57 | reviewer (v1) | Verifying draft details and finalizing H20 audit report |
| 12-26 08:00 | solver | Independently checking weak_scalar.py candidate and Lean exists_stable |
| 12-26 08:33 | solver | Staging Request 009 (verifier v4 and Wave 6 MED/d2) |
| 12-26 08:44 | solver | Writing Request 009 and verifying remote status |
| 12-26 09:05 | solver | Checking Stage-2 certs, Request 009, and valley scans |
| 12-26 09:21 | solver | Reading [note] and checking certs, snap 76, and scans |
| 12-26 09:22 | solver | Auditing verifier v4 and checking new scan JSONs |
| 12-26 09:41 | solver | Posting Request 010 and checking v4 shard parity |
| 12-26 09:54 | solver | Checking cp6MED p0, [13/10,8/5] cert, and Wave 6 status |
| 12-26 10:03 | solver | Staging Request 011 for parallel MED certs and scans |
| 12-26 10:20 | solver | Checking snap-77 launches, cp4MED_ds6, and Wave 6 status |
| 12-26 10:32 | solver | Staging and validating Request 012 JSONs |
| 12-26 11:21 | solver | Staging Wave 7 catalog and Request 013 cert wave |
| 12-26 11:37 | solver | Inspecting [1, 13/10] cert and tracking Stage 2 |
| 12-26 11:56 | solver | Checking [4.6, 4.9] cert, [1, 1.3] verify, and Request 013 |
| 12-26 12:02 | solver | Auditing [1, 13/10] verification and wave 6/7 progress |
| 12-26 12:19 | solver | Auditing [23/5, 49/10] verification and staging Request 014 |
| 12-26 12:36 | solver | Staging Request 014 and running GCC shard parity |
| 12-26 13:57 | solver | Checking 13:57Z scan p0s, repack sizes, and cert progress |
| 12-26 14:20 | solver | Running 13/10-8/5 GCC parity and monitoring 4 Stage-2 certs |
| 12-26 16:38 | solver | Running 21o5_22o5 parity and diagnosing A100 HBM fix |
| 12-26 16:52 | solver | Auditing 19th/30 cert [8/5, 19/10] and Req 017 parity |
| 12-26 17:16 | solver | Checking H20 experiments, diagnostics, and repack results |
| 12-26 17:22 | solver | Logging progress and checking Req 018 A100 slot-sharding |
| 12-26 18:11 | solver | Posting Req 018 and updating H20 logs |
| 12-26 18:31 | solver | Running 18:30Z check and refining v4 tamper suite |
| 12-26 19:19 | solver | Updating verify.py for unsplit-or-split XZ manifest |
| 12-26 19:47 | solver | Auditing H20 [19/5, 4] closure and checking remote fleet |
| 12-26 20:07 | solver | Running local GCC parity on 5 repacked certs |
| 12-26 20:13 | solver | Auditing [19/5, 4] verify_v4 and checking 4_21o5 m17 b6 |
| 12-26 20:29 | solver | Auditing 4_21o5 m17 verify_v4 and checking valley a2 slopes |
| 12-26 21:37 | solver | Finalizing Request 019 and updating H20 logs |
| 12-27 04:27 | solver | Checking parity, ELF diff, and audit results |
| 12-27 04:33 | solver | Drafting release_v2 log and checking [19/10, 11/5] |
| 12-27 04:36 | solver | Auditing [19/10, 11/5] cert and preparing stop/verify |
| 12-27 05:02 | solver | Checking [19/10, 11/5] verify and [11/5, 12/5] b6 |
| 12-27 05:03 | solver | Auditing [19/10, 11/5] verify and [11/5, 12/5] primary cert |
| 12-27 05:40 | solver | Checking final 30/30 verify and 19o10_11o5 repack |
| 12-27 05:58 | solver | Checking 3_16o5 and 18o5_19o5 repacks and new XIDs |
| 12-27 06:16 | solver | Checking 19o10_11o5 verify and final 11o5_12o5 repack |
| 12-27 06:23 | solver | Checking repack audits and requesting final verify |
| 12-27 06:33 | solver | Compressing final repack and checking verify jobs |
| 12-27 06:52 | solver | Auditing and staging 17o5_18o5 repack verify |
| 12-27 07:01 | solver | Auditing and staging 14o5_3 repack verify |
| 12-27 07:02 | solver | Auditing and staging 14o5_3 and 11o5_12o5 repacks |
| 12-27 07:13 | solver | Auditing and staging 3_16o5 repack verify |
| 12-27 07:26 | solver | Auditing and staging 16o5_17o5 repack verify |
| 12-27 07:47 | solver | Auditing final 30th repack verify (18o5_19o5) |
| 12-27 07:52 | solver | Checking 30th cert audit and preparing release_v2 |
| 12-27 07:53 | solver | Building 30-cert manifest and assembling release_v2 |
| 12-27 07:57 | solver | Running dual 11-cert replay and tamper suite on core 22 |
| 12-27 08:41 | solver | Running Core 19 GCC parity queue and core 22 replay |
| 12-27 09:03 | solver | Checking Core 19 parity and timing single-interval examples |
| 12-27 09:05 | solver | Drafting release_v2 docs with verified 30-cert data |
| 12-27 09:40 | solver | Checking Core 19 parity and timing single-cert examples |
| 12-27 10:03 | solver | Resuming Core 19 parity queue and timing single-cert examples |
| 12-27 10:57 | solver | Updating parity guard and resuming Core 19 queue |
| 12-27 10:59 | solver | Running Core 19 GCC parity queue (25/30 done) |
| 12-27 11:58 | solver | Running Core 19 GCC parity queue (26/30 done) |
| 12-27 13:51 | solver | Running Core 19 GCC parity queue (27/30 done) |
| 12-27 16:53 | solver | Launching final rp_18o5_19o5 parity and verifying scanner |
| 12-27 18:19 | solver | Yielding Core 19 and building final release_v2 tables |
| 12-27 18:23 | solver | Filling release_v2 docs and running all 4 pre-freeze scans |
| 12-27 18:53 | solver | Updating H20 logs and verifying final digests |
| 12-27 19:05 | reviewer (v2) | Checking package integrity and reading problem definitions |
| 12-27 19:38 | reviewer (v2) | Running 30-cert manifest, disassembly, sanitizer, and tamper checks |
| 12-27 19:45 | reviewer (v2) | Running disassembly, sanitizer, tamper, and perturbation checks |
| 12-27 19:52 | reviewer (v2) | Replaying 2 quick certs (-O) and 11 smaller certs on Core 14 |
| 12-27 20:34 | reviewer (v2) | Running spooled boundary-shard spot-checks on 3 large certs |
| 12-27 20:40 | reviewer (v2) | Reviewing saved audit logs while shard spot-checks run |
| 12-27 21:17 | reviewer (v2) | Running post-audit integrity and snapshot invariance checks |
| 12-27 21:19 | reviewer (v2) | Writing full review stage 2 audit report and verifying digests |
| 12-27 21:30 | solver | Reading review stage 2 audit report and locating M2/M4 records |
| 12-27 21:36 | solver | Building release_v3 doc-only fixes and running scans |
