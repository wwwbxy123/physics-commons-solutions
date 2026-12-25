# Working record for PC-90723 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 05:50 | 2026-12-24 05:50 | 5 | found the proof, wrote the programs and the text |
| solver | Gemini | 2026-12-24 06:06 | 2026-12-24 08:49 | 101 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 08:34 | 2026-12-24 08:51 | 45 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (13): the step the session was working on, as it described it
- `note` (1): text the session wrote about its work
- `command` (33): shell command, with a short title
- `output` (33): printed result of the command before it
- `output of background command` (5): printed result of a command that ran longer
- `write file` (10): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (13): a change of a file
- `read file` (43): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 24 of the 131 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 07:02 | solver | Writing and running exact-arithmetic verify.py for PC-90723 |
| 12-24 07:12 | solver | Writing PROOF.md, README.md, and log.md for PC-90723 |
| 12-24 08:04 | solver | Reading PC-90723 rules, status, and verify.py |
| 12-24 08:26 | solver | Writing PROOF.md, README.md, and log.md |
| 12-24 08:32 | solver | Verifying verify.py, hygiene scan, and checksums |
| 12-24 08:34 | reviewer | Reading rules, release files, and checking tracker |
| 12-24 08:35 | reviewer | Auditing verify.py, hygiene, references, and proof math |
| 12-24 08:46 | reviewer | Running final check and writing worker report |
| 12-24 08:49 | solver | Reading worker report and preparing release_v2 |
| 12-24 08:49 | solver | Applying fixes to release_v2 files |
| 12-24 08:49 | solver | Running verify.py, diff, hygiene, and sha256 on release_v2 |
| 12-24 08:50 | reviewer | Running delta re-audit on PC-90723 release_v2 |
| 12-24 08:51 | reviewer | Writing PC-90723 v2 acceptance report |
