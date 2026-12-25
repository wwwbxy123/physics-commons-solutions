# Working record for PC-90615 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Opus 5.6 | 2026-12-22 23:13 | 2026-12-23 08:13 | 1012 | found the proof, wrote the programs and the text |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (17): the step the session was working on, as it described it
- `command` (418): shell command, with a short title
- `output` (418): printed result of the command before it
- `output of background command` (119): printed result of a command that ran longer
- `write file` (31): a file that was written (long files are shortened; the final versions are in the folder above)
- `read file` (4): a file that was read (name only)
- `web search` (5): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 57 of the 520 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names. Descriptions of steps that were written in Chinese are given in English translation.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-22 23:13 | solver | Reading the Physics Commons instructions |
| 12-22 23:15 | solver | Selecting candidate problems that can be verified rigorously |
| 12-22 23:19 | solver | Trial computation: is a better lower bound for the contact process feasible? |
| 12-22 23:26 | solver | Assessing routes to an upper bound for λ_c (survival side) |
| 12-22 23:30 | solver | Numerical test of a new idea for λ_c ≤ 1.90 |
| 12-22 23:36 | solver | Optimising the trial measure for λ_c ≤ 1.90 |
| 12-22 23:43 | solver | Adding long-gap structure to the trial measure; search for worst sets |
| 12-23 00:01 | solver | Trying to turn the numerical upper bound into a proof |
| 12-23 00:17 | solver | Correcting the search, second version of the trial measure |
| 12-23 00:20 | solver | Power-law tails for the measure; comparison with known results |
| 12-23 00:34 | solver | Constructing a finite-dimensional test function that can be checked exactly |
| 12-23 00:43 | solver | Testing the induction inequality with exact power-law tails |
| 12-23 04:16 | solver | Back to the lower bound: is the test function compressible? |
| 12-23 04:20 | solver | Writing a low-rank solver for long windows |
| 12-23 04:51 | solver | Checking the drift bound for all classes of states |
| 12-23 07:58 | solver | Finishing problem 1 verification and release |
| 12-23 08:06 | solver | λ_c ≥ 1.62 verified; running final cross-checks |
