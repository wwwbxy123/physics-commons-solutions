# Working record for PC-90640 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 08:37 | 2026-12-23 18:04 | 462 | found the proof, wrote the programs and the text |
| second check | Opus 5.6 | 2026-12-23 10:04 | 2026-12-23 10:13 | 12 | read the proof and made own computations before the submission |
| reviewer | Gemini | 2026-12-23 10:15 | 2026-12-23 20:13 | 135 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check of version 2 | Opus 5.6 | 2026-12-23 19:24 | 2026-12-23 20:13 | 8 | read the proof of version 2 and repeated the run before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (24): the step the session was working on, as it described it
- `command` (144): shell command, with a short title
- `output` (144): printed result of the command before it
- `output of background command` (46): printed result of a command that ran longer
- `write file` (29): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (63): a change of a file
- `read file` (151): a file that was read (name only)
- `web search` (16): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 67 of the 510 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 08:44 | solver | Computing cyclic blocking and Aizenman-Grimmett estimates |
| 12-23 09:30 | solver | Testing Stage 1 proof bounds and verifying exact psi bounds |
| 12-23 09:38 | solver | Writing and running release_v1 interval-arithmetic verifier |
| 12-23 10:33 | solver | Announcing release_v1 freeze and testing Stage 2 levers |
| 12-23 10:39 | reviewer | Auditing PC-90640 proof and verifier |
| 12-23 10:55 | reviewer | Writing PC-90640 worker report |
| 12-23 12:16 | solver | Running and auditing stage2_exact_lp2.py for PC-90640 |
| 12-23 13:40 | solver | Locking in minimal v2 blueprint and writing lemma tests |
| 12-23 13:53 | solver | Writing release_v2/verify.py and certificate generator |
| 12-23 14:18 | solver | Testing verify.py selftest and tightest leaf certificate |
| 12-23 14:43 | solver | Optimizing and tightening verify.py and gen_cert.py |
| 12-23 14:49 | solver | Testing verify.py and syncing gen_cert.py |
| 12-23 14:54 | solver | Running tight-leaf test and auditing PROOF.md |
| 12-23 15:16 | solver | Benchmarking fmpz_mat verifier on tightest leaf |
| 12-23 15:22 | solver | Generating full 27-leaf certificate.json |
| 12-23 15:45 | solver | Running official verify.py on full certificate |
| 12-23 16:03 | solver | Running independent mpmath.iv audit and mutations |
| 12-23 16:05 | solver | Fixing and running independent verifier checks |
| 12-23 16:40 | solver | Running independent, 256-bit, and parity checks |
| 12-23 17:40 | solver | Re-running verify.py without -O after restart |
| 12-23 18:03 | solver | Finalizing log, hygiene checks, and freezing release_v2 |
| 12-23 18:18 | reviewer | Auditing pc90640/release_v2 PROOF.md and verify.py |
| 12-23 18:40 | reviewer | Running independent audit script on pc90640/release_v2 |
| 12-23 19:56 | reviewer | Writing worker report worker/pc90640_v2.md |
