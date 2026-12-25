# Working record for PC-90700 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 05:16 | 2026-12-24 05:47 | 84 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 05:48 | 2026-12-24 06:39 | 37 | separate session, took no part in the solution; checked the finished version and ran the program again |
| solver | Gemini | 2026-12-24 06:13 | 2026-12-24 07:29 | 8 | found the proof, wrote the programs and the text |
| second reviewer | Gemini | 2026-12-24 07:07 | 2026-12-24 07:33 | 68 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (7): the step the session was working on, as it described it
- `command` (47): shell command, with a short title
- `output` (47): printed result of the command before it
- `output of background command` (7): printed result of a command that ran longer
- `write file` (7): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (7): a change of a file
- `read file` (75): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 20 of the 156 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 05:16 | solver | Checking PC-90700 milestones and literature |
| 12-24 05:47 | solver | Freezing PC-90700 for independent review |
| 12-24 05:48 | reviewer | Inspecting PC-90700 release files and issue #5690 |
| 12-24 06:39 | reviewer | Running verify.py, hygiene checks, and reading literature |
| 12-24 07:18 | second reviewer | Auditing pc90700 proof details and sources |
| 12-24 07:28 | second reviewer | Running independent adversarial checks for pc90700 |
| 12-24 07:32 | second reviewer | Writing and verifying pc90700_v1 worker report |
