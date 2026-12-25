# Working record for PC-90831 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 00:45 | 2026-12-25 02:44 | 94 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 02:47 | 2026-12-25 03:05 | 71 | separate session, took no part in the solution; checked the finished version and ran independent and targeted checks (full isolated replays ran separately) |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (11): the step the session was working on, as it described it
- `note` (6): text the session wrote about its work
- `command` (38): shell command, with a short title
- `output` (38): printed result of the command before it
- `output of background command` (9): printed result of a command that ran longer
- `write file` (9): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (15): a change of a file
- `read file` (39): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 17 of the 125 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 00:45 | solver | Reading PC-90831 rules, problem, and cloning repo |
| 12-25 00:46 | solver | Analyzing P3 mapped Padé behavior and conditioning |
| 12-25 01:51 | solver | Generating full 66-type P3 certificate and writing verify.py |
| 12-25 02:21 | solver | Assembling and verifying 66-type P3 certificate |
| 12-25 02:47 | reviewer | Verifying digests and reading target documents |
| 12-25 02:47 | reviewer | Testing python-flint semantics and auditing metadata |
| 12-25 02:47 | reviewer | Checking certificate BSP trees and PROOF tables |
| 12-25 02:48 | reviewer | Running independent mpmath and mpmath.iv checks |
| 12-25 02:52 | reviewer | Re-running targeted adversarial rejection tests |
| 12-25 03:02 | reviewer | Running optimized fast mpmath and mpmath.iv audit |
| 12-25 03:05 | reviewer | Verifying final digests and writing REPORT_v1.md |
