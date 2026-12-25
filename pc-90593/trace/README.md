# Working record for PC-90593 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 08:37 | 2026-12-23 16:04 | 406 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 11:04 | 2026-12-23 17:01 | 158 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 11:04 | 2026-12-23 19:08 | 18 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (18): the step the session was working on, as it described it
- `command` (133): shell command, with a short title
- `output` (133): printed result of the command before it
- `output of background command` (36): printed result of a command that ran longer
- `write file` (40): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (74): a change of a file
- `read file` (137): a file that was read (name only)
- `web search` (11): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 38 of the 449 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 08:37 | solver | Reading rules, problem statement, and environment |
| 12-23 08:56 | solver | Building rigorous C++ interval arithmetic and Taylor-Lohner ODE solver |
| 12-23 09:34 | solver | Implementing analytic saddle tower and running full verifier |
| 12-23 10:14 | solver | Running release_v1 verifier and writing PROOF.md |
| 12-23 10:24 | solver | Checking release_v1 verification and finishing audit |
| 12-23 11:04 | solver | Announcing release_v1 and piloting release_v2 full enclosure |
| 12-23 11:04 | reviewer | Auditing PC-90593 proof and C++ verifier |
| 12-23 11:06 | reviewer | Auditing PC-90593 verifier, crosscheck, and sources |
| 12-23 14:33 | solver | Running validated 6D verifier and scanning enclosure width |
| 12-23 14:46 | solver | Running V4 verifier and inspecting release_v1 templates |
| 12-23 14:55 | solver | Running V4 verifier (MVT + capped split) and drafting release_v2 |
| 12-23 15:06 | solver | Testing Milestone 2 bounds and completing PROOF.md draft |
| 12-23 15:16 | solver | Setting final targets and running unit and binary audits |
| 12-23 15:19 | solver | Running official release_v2/verify.py verification |
| 12-23 15:37 | solver | Diagnosing arb row diff and running independent audits |
| 12-23 15:40 | solver | Inspecting release_v2 docs and arb row diff |
| 12-23 15:46 | solver | Running independent 6400-row audit and full negative test |
| 12-23 16:04 | solver | Finalizing log.md and freezing release_v2 |
