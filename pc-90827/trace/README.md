# Working record for PC-90827 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 00:45 | 2026-12-25 04:12 | 195 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 04:04 | 2026-12-25 04:15 | 51 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (21): the step the session was working on, as it described it
- `note` (1): text the session wrote about its work
- `command` (56): shell command, with a short title
- `output` (56): printed result of the command before it
- `output of background command` (11): printed result of a command that ran longer
- `write file` (13): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (7): a change of a file
- `read file` (64): a file that was read (name only)
- `web search` (17): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 14 of the 185 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 00:45 | solver | Reading PC-90827 problem statement and rules |
| 12-25 00:45 | solver | Checking literature and existing submissions for PC-90827 |
| 12-25 00:49 | solver | Testing bilayer Lee-Yang stability, effective XXZ, and exact algebra |
| 12-25 01:44 | solver | Checking bilayer ED, uniqueness, and XXZ Delta=3/4 KLS margin |
| 12-25 01:52 | solver | Testing certified variational bound and small SDP for XXZ Delta=3/4 |
| 12-25 02:08 | solver | Checking XXZ SDP run and spectral gap proof |
| 12-25 02:08 | solver | Tightening XXZ variational bound and bootstrap SDP |
| 12-25 03:07 | solver | Saving STATUS.md and testing cluster bound on G(B) |
| 12-25 03:17 | solver | Writing Theorem 2 proof and generating variational certificate |
| 12-25 03:26 | solver | Writing Theorem 3 proof and running certificate generator |
| 12-25 03:36 | solver | Writing Theorem 4 proof and exact verify.py |
| 12-25 03:43 | solver | Polishing PROOF.md, writing README/log, and running verify.py |
| 12-25 03:56 | solver | Verifying, auditing hygiene, and freezing release_v1 |
| 12-25 04:04 | reviewer | Verifying release checksums and reading rules |
| 12-25 04:04 | reviewer | Reading PROOF.md, verify.py, and var_cert.json |
| 12-25 04:04 | reviewer | Replaying verify.py and checking source hashes |
| 12-25 04:04 | reviewer | Running independent AST, hygiene, overlap, and math checks |
| 12-25 04:05 | reviewer | Auditing Theorems 1-4 line by line |
| 12-25 04:05 | reviewer | Verifying line numbers and final checksums |
| 12-25 04:09 | reviewer | Writing REPORT_v1.md and running final integrity check |
| 12-25 04:15 | reviewer | Running delta-audit of PC-90827 release_v2 |
