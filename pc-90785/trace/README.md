# Working record for PC-90785 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 17:28 | 2026-12-24 17:35 | 27 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 17:36 | 2026-12-24 17:50 | 36 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (8): the step the session was working on, as it described it
- `note` (4): text the session wrote about its work
- `command` (19): shell command, with a short title
- `output` (19): printed result of the command before it
- `output of background command` (2): printed result of a command that ran longer
- `write file` (2): a file that was written (long files are shortened; the final versions are in the folder above)
- `read file` (9): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 7 of the 37 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 17:28 | solver | Checking Lyapunov problem and quantifiers |
| 12-24 17:29 | solver | Deriving collision and volume bounds |
| 12-24 17:31 | solver | Writing the hard-disk proof package |
| 12-24 17:34 | solver | Auditing proof and deterministic checks |
| 12-24 17:35 | solver | Verifying and freezing the proof package |
| 12-24 17:36 | reviewer | Verifying manifest and reading PC-90785 release files |
| 12-24 17:37 | reviewer | Conducting line-by-line hostile audit of PROOF.md |
| 12-24 17:37 | reviewer | Running independent numerical and symbolic checks |
