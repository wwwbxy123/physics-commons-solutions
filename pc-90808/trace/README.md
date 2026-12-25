# Working record for PC-90808 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 11:45 | 2026-12-25 00:35 | 423 | found the proof, wrote the programs and the text |
| reviewer (targeted checks) | Gemini | 2026-12-24 20:27 | 2026-12-25 00:31 | 125 | separate session, took no part in the solution; ran targeted checks on the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (19): the step the session was working on, as it described it
- `note` (47): text the session wrote about its work
- `command` (142): shell command, with a short title
- `output` (141): printed result of the command before it
- `output of background command` (51): printed result of a command that ran longer
- `write file` (10): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (36): a change of a file
- `read file` (100): a file that was read (name only)
- `web search` (2): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 21 of the 318 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 11:45 | solver | Inspecting PC-90808 baseline repo and problem statement |
| 12-24 11:46 | solver | Analyzing baseline limits and testing stronger relaxations |
| 12-24 11:46 | solver | Testing S_2(v) girth-5 quotients, S_3(v) sizes, and Front 2 graphs |
| 12-24 11:54 | solver | Compiling Linux BLAS kernel and probing T_2(e) mixed d=2 bounds |
| 12-24 13:00 | solver | Building SU(2)xAut(Q) sizing and optimizer for g=5 quotients |
| 12-24 14:27 | solver | Jointly optimizing Y across Q0 and Q9..Q14 with kernel.so |
| 12-24 15:52 | solver | Restarting fast g=5 optimization (target -0.4525) and building Q1..Q8 |
| 12-24 16:34 | solver | Checking g5_s1_m4525.pkl against Q1..Q8 and preparing full Q0..Q14 solve |
| 12-24 17:10 | solver | Running Stage 2 active-set g=5 optimization across all Q0..Q14 |
| 12-24 17:21 | solver | Writing self-contained exact integer verifier release_v1/verify.py |
| 12-24 18:05 | solver | Speeding up verify.py 100x and saving/checking g5_s2 iter 8 solution |
| 12-24 20:27 | reviewer (targeted checks) | Reading PC-90808 release_v1 files and checking manifest |
| 12-24 20:27 | reviewer (targeted checks) | Comparing against baseline repo and running CLI self-tests |
| 12-24 20:33 | reviewer (targeted checks) | Running hygiene scan and writing independent audit scripts |
| 12-24 20:39 | reviewer (targeted checks) | Running raw-spin checks on Q14, Q13, Q11, Q8 and upstream check21 on Q0 |
| 12-24 21:07 | reviewer (targeted checks) | Writing audit_a/REPORT_v1.md and finalizing checks |
| 12-24 22:48 | reviewer (targeted checks) | Auditing PC-90808 release_v2 verify.py, PROOF.md, and README.md |
| 12-24 22:58 | reviewer (targeted checks) | Writing audit_a/REPORT_v2_pre.md and verifying pinned SHAs |
| 12-25 00:27 | reviewer (targeted checks) | Auditing frozen PC-90808 release_v2 |
