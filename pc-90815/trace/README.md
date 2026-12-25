# Working record for PC-90815 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 16:16 | 2026-12-24 16:22 | 23 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 16:27 | 2026-12-24 16:35 | 28 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (10): the step the session was working on, as it described it
- `note` (5): text the session wrote about its work
- `command` (8): shell command, with a short title
- `output` (8): printed result of the command before it
- `output of background command` (2): printed result of a command that ran longer
- `write file` (6): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (3): a change of a file
- `read file` (9): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 4 of the 35 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 16:16 | solver | Checking anyon and gap definitions |
| 12-24 16:16 | solver | Testing weak local agreement constructions |
| 12-24 16:18 | solver | Validating symmetry and tail lemmas |
| 12-24 16:19 | solver | Writing the counterexample and checks |
| 12-24 16:21 | solver | Auditing the proof and replaying checks |
| 12-24 16:22 | solver | Freezing and verifying release checksums |
| 12-24 16:27 | reviewer | Auditing PC-90815 release_v1 files and manifest |
| 12-24 16:27 | reviewer | Running hygiene checks and independent audits |
| 12-24 16:27 | reviewer | Running independent algebraic and numerical audits |
| 12-24 16:35 | reviewer | Posting ACCEPT verdict for PC-90815 |
