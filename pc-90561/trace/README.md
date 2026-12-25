# Working record for PC-90561 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 22:22 | 2026-12-23 23:43 | 143 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 05:29 | 2026-12-24 06:43 | 66 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 07:07 | 2026-12-24 07:30 | 75 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (16): the step the session was working on, as it described it
- `command` (70): shell command, with a short title
- `output` (70): printed result of the command before it
- `output of background command` (20): printed result of a command that ran longer
- `write file` (13): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (25): a change of a file
- `read file` (66): a file that was read (name only)
- `web search` (4): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 37 of the 259 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 22:22 | solver | Claiming PC-90561 and checking Lin-Wang Conjecture 8.3 |
| 12-23 22:30 | solver | Checking PC-90561 grid results and source numbering |
| 12-23 22:31 | solver | Benchmarking Phase 2 conditioning and arb speed |
| 12-23 22:38 | solver | Writing and benchmarking rigorous arb prototype |
| 12-23 22:50 | solver | Writing C++ directed-rounding interval ODE verifier |
| 12-23 23:14 | solver | Running full PC-90561 verification and drafting PROOF.md |
| 12-23 23:22 | solver | Running crosschecks, -O0/-O3/UBSan, and finalizing PROOF.md |
| 12-23 23:39 | solver | Checking PC-90561 rerun and release sanity |
| 12-23 23:42 | solver | Finalizing and freezing PC-90561 release_v1 |
| 12-24 06:38 | reviewer | Reading rules, PC-90561 files, and live issue #4122 |
| 12-24 06:40 | reviewer | Running official verify.py and verifying sources and hygiene |
| 12-24 07:07 | second reviewer | Reading rules, files, and GitHub issue #4122 |
| 12-24 07:08 | second reviewer | Running verify.py and auditing arXiv/math details |
| 12-24 07:15 | second reviewer | Running adversarial checks and checking verify.py output |
| 12-24 07:20 | second reviewer | Running verify.py without -O and final checks |
| 12-24 07:28 | second reviewer | Running final checks and writing worker report |
