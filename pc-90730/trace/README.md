# Working record for PC-90730 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 16:25 | 2026-12-24 16:31 | 64 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 16:37 | 2026-12-24 16:42 | 44 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (15): the step the session was working on, as it described it
- `note` (5): text the session wrote about its work
- `command` (30): shell command, with a short title
- `output` (30): printed result of the command before it
- `output of background command` (10): printed result of a command that ran longer
- `write file` (3): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (4): a change of a file
- `read file` (11): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 2 of the 53 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 16:25 | solver | Checking the ODE proof requirements |
| 12-24 16:25 | solver | Deriving a certified matching strategy |
| 12-24 16:25 | solver | Testing the two-sided matching equations |
| 12-24 16:26 | solver | Building analytic endpoint enclosures |
| 12-24 16:27 | solver | Verifying interval Taylor flow propagation |
| 12-24 16:27 | solver | Closing the Brouwer matching box |
| 12-24 16:27 | solver | Auditing the proof and verifier |
| 12-24 16:28 | solver | Writing the standalone interval certificate |
| 12-24 16:29 | solver | Documenting the existence and enclosure proof |
| 12-24 16:30 | solver | Checking reproducibility and proof consistency |
| 12-24 16:31 | solver | Freezing the verified release and checksums |
| 12-24 16:37 | reviewer | Auditing PC-90730 release files and checksums |
| 12-24 16:37 | reviewer | Running verify.py under clean isolated environments |
| 12-24 16:39 | reviewer | Running SymPy, Flint semantics, and mpmath cross-checks |
| 12-24 16:42 | reviewer | Posting PC-90730 audit ACCEPT verdict |
