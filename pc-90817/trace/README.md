# Working record for PC-90817 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 00:45 | 2026-12-25 03:02 | 109 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 03:08 | 2026-12-25 03:28 | 43 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (13): the step the session was working on, as it described it
- `note` (2): text the session wrote about its work
- `command` (34): shell command, with a short title
- `output` (34): printed result of the command before it
- `output of background command` (8): printed result of a command that ran longer
- `write file` (4): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (7): a change of a file
- `read file` (16): a file that was read (name only)
- `web search` (34): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 15 of the 111 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 00:45 | solver | Reading PC-90817 problem statement and rules |
| 12-25 01:44 | solver | Optimizing and checking exact constants for Theorems 1-4 |
| 12-25 02:05 | solver | Computing exact certified constants in arb |
| 12-25 02:35 | solver | Writing verify.py and PROOF.md (Sections 1-3) |
| 12-25 02:46 | solver | Running verify.py and writing PROOF.md (Sections 4-7) |
| 12-25 02:54 | solver | Polishing PROOF.md and writing README.md |
| 12-25 02:59 | solver | Running verify.py and checking PROOF.md headings |
| 12-25 03:02 | solver | Updating log.md and freezing release_v1 |
| 12-25 03:08 | reviewer | Verifying checksums and reading rules, problem, and package files |
| 12-25 03:08 | reviewer | Reading PROOF.md lines 1-457 completely |
| 12-25 03:08 | reviewer | Reading PROOF.md lines 458-859 completely |
| 12-25 03:08 | reviewer | Auditing verify.py, arXiv sources, hygiene, and overlap |
| 12-25 03:12 | reviewer | Running independent mpmath, Fock-space, and matrix audit tests |
