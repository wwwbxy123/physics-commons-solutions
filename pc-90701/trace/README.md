# Working record for PC-90701 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 05:16 | 2026-12-24 05:50 | 135 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 06:04 | 2026-12-24 06:13 | 13 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 06:39 | 2026-12-24 07:21 | 54 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (12): the step the session was working on, as it described it
- `note` (3): text the session wrote about its work
- `command` (53): shell command, with a short title
- `output` (53): printed result of the command before it
- `output of background command` (12): printed result of a command that ran longer
- `write file` (4): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (10): a change of a file
- `read file` (24): a file that was read (name only)
- `web search` (31): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 24 of the 148 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 05:16 | solver | Checking Baxter–Kelland statement and prior work |
| 12-24 05:17 | solver | Deriving dislocation identities and convergence bounds |
| 12-24 05:20 | solver | Writing the low-temperature product proof |
| 12-24 05:26 | solver | Verifying the low-temperature release package |
| 12-24 05:30 | solver | Investigating spectral-gap continuation beyond low temperature |
| 12-24 05:42 | solver | Proving field-limit independence and low-temperature identification |
| 12-24 05:50 | solver | Checking Anderson tower assumptions and prior results |
| 12-24 06:13 | reviewer | Auditing PC-90701 v2 (Baxter-Kelland polarization) |
| 12-24 06:39 | second reviewer | Running integrity, hygiene, and verify.py checks |
| 12-24 06:40 | second reviewer | Auditing PRESSURE.md and verifying citations |
| 12-24 06:51 | second reviewer | Running AST audit, mutation tests, and writing adversarial checks |
| 12-24 07:14 | second reviewer | Writing worker report to worker/pc90701_v2.md |
