# Working record for PC-90832 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 00:45 | 2026-12-25 10:25 | 264 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 10:29 | 2026-12-25 13:54 | 134 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-25 10:29 | 2026-12-25 13:59 | 182 | separate session, took no part in the solution; second check of the finished version |
| solver | GPT-6.3 Astra | 2026-12-25 11:20 | 2026-12-25 13:40 | 193 | found the proof, wrote the programs and the text |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (38): the step the session was working on, as it described it
- `note` (23): text the session wrote about its work
- `command` (212): shell command, with a short title
- `output` (212): printed result of the command before it
- `output of background command` (55): printed result of a command that ran longer
- `write file` (56): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (35): a change of a file
- `read file` (131): a file that was read (name only)
- `web search` (11): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 43 of the 506 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 00:45 | solver | Reading PC-90832 rules, problem, and baseline repo |
| 12-25 00:46 | solver | Checking symmetries, sector sizes, and core spectrum |
| 12-25 01:06 | solver | Writing C++17 symmetry-adapted ED solver |
| 12-25 01:48 | solver | Running Test 2 (T=0 ground state) and N=20 scan |
| 12-25 02:04 | solver | Validating LTLM on Test 1, T=0 GF, and core-bath bounds |
| 12-25 02:22 | solver | Launching full p=0.15 ED + FTLM production pipeline |
| 12-25 10:29 | reviewer | Verifying manifest and reading candidate files |
| 12-25 10:29 | second reviewer | Inspecting PC-90832 problem, manifest, and package_v1 contents |
| 12-25 10:29 | reviewer | Reading ed_solver.cpp and baseline_repo files |
| 12-25 10:29 | second reviewer | Running independent L=8 Test 1 and compiling C++ binaries |
| 12-25 10:30 | reviewer | Running verify.py live and auditing data and error budgets |
| 12-25 10:33 | second reviewer | Writing independent Check 2B raw-data recomputation script |
| 12-25 10:39 | second reviewer | Running live selftest, realspace_check, and Test 2 GS reruns |
| 12-25 10:40 | reviewer | Running independent FTLM and EOM spot-checks on unselected and LTLM sectors |
| 12-25 10:45 | second reviewer | Running live fresh-seed LTLM, EOM, and parameter sensitivity reruns (Batch 3B) |
| 12-25 11:01 | reviewer | Checking exact buffer-state counts and writing review_v1.md |
| 12-25 11:04 | second reviewer | Running Batch 3C high-R fresh-seed FTLM on unselected tail sectors |
| 12-25 11:14 | second reviewer | Analyzing Batch 3C unselected-tail FTLM results and global impacts |
| 12-25 11:15 | second reviewer | Writing final hostile worker report review_v1.md and computing checksums |
| 12-25 11:20 | solver | Reviewing audits and planning independent reruns |
| 12-25 11:21 | solver | Launching independent tail and buffer calculations |
| 12-25 11:23 | solver | Correcting algebra and reproduction settings |
| 12-25 11:26 | solver | Testing trace estimators against stored chains |
| 12-25 11:27 | solver | Documenting independent sampling and error propagation |
| 12-25 11:57 | solver | Validating promoted states and tightening dominant sectors |
| 12-25 12:21 | solver | Checking independent sample coverage and quadrature |
| 12-25 12:43 | solver | Validating paired LTLM precision and sample sizes |
| 12-25 13:05 | solver | Calculating independent omitted-weight confidence limits |
| 12-25 13:09 | solver | Finalizing paired accuracy and variance checks |
| 12-25 13:29 | solver | Replaying revised solution in isolated Python |
| 12-25 13:34 | solver | Checking numerical tables and reporting tolerances |
| 12-25 13:35 | solver | Checking package integrity and publication formatting |
| 12-25 13:40 | solver | Freezing and verifying the corrected release |
| 12-25 13:42 | second reviewer | Inspecting package_v2 manifest, PROOF.md, check_output.txt, and data layout |
| 12-25 13:43 | reviewer | Verifying package_v2 manifest and reading updated docs and code |
| 12-25 13:43 | second reviewer | Verifying package_v2 buffers, 212 fresh sectors, seeds, and Lemma 9 |
| 12-25 13:45 | reviewer | Auditing package_v2 math, Lemma 9, uncertainty, and compliance |
| 12-25 13:53 | reviewer | Writing review_v2.md and finalizing checksums |
