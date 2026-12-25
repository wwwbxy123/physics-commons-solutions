# Working record for PC-90806 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 18:45 | 2026-12-24 20:43 | 200 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 19:47 | 2026-12-24 21:00 | 94 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (11): the step the session was working on, as it described it
- `note` (1): text the session wrote about its work
- `command` (84): shell command, with a short title
- `output` (84): printed result of the command before it
- `output of background command` (12): printed result of a command that ran longer
- `write file` (7): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (16): a change of a file
- `read file` (63): a file that was read (name only)
- `web search` (16): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 20 of the 212 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 18:45 | solver | Reading PC-90806 problem, rules, and prior art |
| 12-24 18:45 | solver | Fetching key refs and exploring H=-n_4 and v4=0 |
| 12-24 18:55 | solver | Computing exact contour bounds and transfer-matrix bounds |
| 12-24 19:15 | solver | Verifying final numerical bounds and exact details |
| 12-24 19:20 | solver | Writing and running certified verify.py prototype |
| 12-24 19:47 | reviewer | Reading rules, problem, and release_v1 inventory |
| 12-24 19:48 | reviewer | Replaying verify.py and checking provenance and hygiene |
| 12-24 19:55 | reviewer | Writing and running independent mathematical checks |
| 12-24 20:18 | reviewer | Writing worker report and running final checksums |
| 12-24 20:51 | reviewer | Completing release_v2 replay and final verification checks |
| 12-24 20:57 | reviewer | Writing release_v2 delta audit report |
