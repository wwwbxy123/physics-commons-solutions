# Working record for PC-90748 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 17:15 | 2026-12-24 18:49 | 76 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 18:51 | 2026-12-24 19:11 | 77 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 18:51 | 2026-12-24 18:55 | 47 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (20): the step the session was working on, as it described it
- `command` (39): shell command, with a short title
- `output` (39): printed result of the command before it
- `output of background command` (4): printed result of a command that ran longer
- `write file` (8): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (24): a change of a file
- `read file` (56): a file that was read (name only)
- `web search` (10): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 16 of the 154 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 17:15 | solver | Reading problem statement and checking workspace |
| 12-24 17:15 | solver | Searching literature on inelastic collapse and Lanford theorem |
| 12-24 17:36 | solver | Verifying exponents and checking MMR uniqueness proof |
| 12-24 18:04 | solver | Writing PROOF.md (Sections 1 to 5) |
| 12-24 18:10 | solver | Writing PROOF.md (Sections 6 to 8) |
| 12-24 18:19 | solver | Auditing PROOF.md against problem statement |
| 12-24 18:32 | solver | Applying PROOF.md fixes and writing release files |
| 12-24 18:43 | solver | Running verification, hygiene, and sanity checks |
| 12-24 18:47 | solver | Freezing release_v1 and verifying checksums |
| 12-24 18:51 | reviewer | Reading release_v1 files and mapping PROOF.md chunks |
| 12-24 18:51 | second reviewer | Reading PROOF.md and verify.py in full |
| 12-24 18:51 | reviewer | Reading PROOF.md lines 1-505 and replaying verify.py |
| 12-24 18:52 | second reviewer | Running independent math, Jacobian, and hygiene audits |
| 12-24 18:52 | reviewer | Reading PROOF.md lines 506-861 |
| 12-24 18:52 | reviewer | Checking verify.py replay, hygiene, and MMR reference text |
| 12-24 18:53 | reviewer | Checking MMR [1] hypotheses and probing PROOF.md for bugs |
| 12-24 18:54 | reviewer | Running independent adversarial numerical and symbolic checks |
| 12-24 18:54 | second reviewer | Running high-precision Jacobians and 2-particle forest check |
| 12-24 18:55 | second reviewer | Posting [ACCEPT] worker verdict for PC-90748 release_v1 |
| 12-24 19:11 | reviewer | Writing detailed audit report and verifying checksums |
