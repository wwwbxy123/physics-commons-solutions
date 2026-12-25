# Working record for PC-90736 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 17:53 | 2026-12-24 20:02 | 122 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 20:04 | 2026-12-24 20:17 | 33 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (9): the step the session was working on, as it described it
- `command` (42): shell command, with a short title
- `output` (42): printed result of the command before it
- `output of background command` (4): printed result of a command that ran longer
- `write file` (6): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (9): a change of a file
- `read file` (20): a file that was read (name only)
- `web search` (23): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 19 of the 120 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 17:53 | solver | Reading PC-90736 problem statement and workspace |
| 12-24 18:05 | solver | Downloading and inspecting key reference papers |
| 12-24 18:31 | solver | Checking novelty and optimizing strong- and weak-coupling bounds |
| 12-24 19:07 | solver | Writing and running verification script verify.py |
| 12-24 19:22 | solver | Running verify.py and checking problem and references |
| 12-24 19:37 | solver | Writing PROOF.md (Sections 1-3) and testing verify.py -O |
| 12-24 19:47 | solver | Writing PROOF.md (Sections 4-7) and README.md |
| 12-24 19:54 | solver | Polishing PROOF.md, writing log.md, and running hygiene checks |
| 12-24 20:00 | solver | Running final verification, hygiene audit, and freezing release_v1 |
