# Working record for PC-90620 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 19:18 | 2026-12-24 21:09 | 130 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 21:13 | 2026-12-24 21:26 | 31 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 21:13 | 2026-12-24 21:22 | 97 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (18): the step the session was working on, as it described it
- `command` (54): shell command, with a short title
- `output` (54): printed result of the command before it
- `output of background command` (9): printed result of a command that ran longer
- `write file` (9): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (13): a change of a file
- `read file` (80): a file that was read (name only)
- `web search` (21): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 25 of the 205 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 19:18 | solver | Reading rules, problem statement, and checking prior art |
| 12-24 19:19 | solver | Fetching OpenAI preprint 146 and reading arXiv:2611.09361 |
| 12-24 19:20 | solver | Reading Sections 4-6 of 2611.09361 and fetching OpenAI paper |
| 12-24 19:22 | solver | Computing exact constants for the simplified proof architecture |
| 12-24 20:01 | solver | Writing exact interval-arithmetic verification script verify.py |
| 12-24 20:33 | solver | Verifying script and writing PROOF.md Sections 1–3 |
| 12-24 20:39 | solver | Writing PROOF.md Sections 4 and 5.1–5.8 |
| 12-24 20:45 | solver | Writing PROOF.md Section 5.3–5.4, README, and stress tests |
| 12-24 20:52 | solver | Writing PROOF.md Sections 6–7 and running stress tests |
| 12-24 21:01 | solver | Writing log.md and running verification and stress tests |
| 12-24 21:05 | solver | Running comprehensive audit on draft package |
| 12-24 21:08 | solver | Freezing and verifying work/release_v1 |
| 12-24 21:13 | second reviewer | Verifying release_v1 hashes and inspecting workspace files |
| 12-24 21:14 | second reviewer | Replaying verify.py and auditing provenance, DOIs, and hygiene |
| 12-24 21:14 | second reviewer | Checking text overlap, Pesin citations, and [2]/[3] comparison |
| 12-24 21:14 | second reviewer | Writing independent mpmath.iv/sympy verification of all 25 checks |
| 12-24 21:16 | second reviewer | Running adversarial stress tests on §§2–6 and standard-map orbits |
| 12-24 21:21 | second reviewer | Finalizing independent verification logs and writing REPORT_v1.md |
