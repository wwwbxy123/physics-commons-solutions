# Working record for PC-90812 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 17:16 | 2026-12-24 19:11 | 188 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 18:28 | 2026-12-24 19:16 | 84 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (13): the step the session was working on, as it described it
- `command` (61): shell command, with a short title
- `output` (61): printed result of the command before it
- `output of background command` (8): printed result of a command that ran longer
- `write file` (6): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (25): a change of a file
- `read file` (73): a file that was read (name only)
- `web search` (25): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 28 of the 224 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 17:16 | solver | Reading problem statement and inspecting workspace |
| 12-24 17:17 | solver | Downloading key constructive Fermi-liquid references |
| 12-24 17:42 | solver | Downloading Salmhofer-Wieczerkowski 2000 and checking Crossref |
| 12-24 17:46 | solver | Checking algebraic identities and small-system tests |
| 12-24 18:28 | reviewer | Inspecting release_v1 files and verifying checksums |
| 12-24 18:29 | reviewer | Verifying cited papers, hygiene, and novelty |
| 12-24 18:32 | reviewer | Running independent numerical checks and reference checks |
| 12-24 19:06 | solver | Reading release_v2 files and audit instructions |
| 12-24 19:07 | solver | Updating verify.py with exact certified checks |
| 12-24 19:09 | solver | Running hygiene, AST, and scan_release checks |
| 12-24 19:10 | solver | Running isolated verify.py normal, -O, and --extra |
| 12-24 19:11 | solver | Finalizing release_v2 checksums and verifying all 5 files |
| 12-24 19:12 | reviewer | Auditing release_v2 checksums, diffs, and replay |
