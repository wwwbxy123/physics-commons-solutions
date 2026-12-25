# Working record for PC-90759 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 17:13 | 2026-12-24 18:57 | 133 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 19:04 | 2026-12-24 19:18 | 67 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (12): the step the session was working on, as it described it
- `command` (46): shell command, with a short title
- `output` (46): printed result of the command before it
- `output of background command` (5): printed result of a command that ran longer
- `write file` (4): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (8): a change of a file
- `read file` (48): a file that was read (name only)
- `web search` (31): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 15 of the 161 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 17:13 | solver | Reading PC-90759 problem statement and workspace |
| 12-24 17:14 | solver | Fetching key papers and searching recent literature |
| 12-24 17:18 | solver | Analyzing CCL 2612.34990, BBM 1710.02671, and related papers |
| 12-24 17:44 | solver | Checking prior art on 2D flow mixing and NSV Conjecture C |
| 12-24 18:31 | solver | Writing complete rigorous PROOF.md |
| 12-24 18:46 | solver | Fixing verify.py and checking exact citation page numbers |
| 12-24 18:54 | solver | Polishing final edits and running full replay and hygiene scan |
| 12-24 19:04 | reviewer | Loading PC-90759 files and verifying checksums |
| 12-24 19:04 | reviewer | Inspecting primary references and checking novelty |
| 12-24 19:06 | reviewer | Running deep mathematical audit and arXiv checks |
| 12-24 19:13 | reviewer | Running independent stress tests and final arXiv checks |
| 12-24 19:17 | reviewer | Writing audit report and verifying final checksums |
