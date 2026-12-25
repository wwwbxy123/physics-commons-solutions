# Working record for PC-90833 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 04:43 | 2026-12-25 05:49 | 140 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 05:52 | 2026-12-25 06:08 | 41 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (18): the step the session was working on, as it described it
- `command` (45): shell command, with a short title
- `output` (45): printed result of the command before it
- `output of background command` (5): printed result of a command that ran longer
- `write file` (15): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (11): a change of a file
- `read file` (35): a file that was read (name only)
- `web search` (7): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 10 of the 125 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 04:43 | solver | Reading rules and PC-90833 problem statement |
| 12-25 04:54 | solver | Testing exact operator identities on finite Hubbard Fock space |
| 12-25 05:00 | solver | Checking bibliographic details for literature comparison |
| 12-25 05:02 | solver | Verifying M_{k1} M_{k1}* and V_diag operator inequalities on finite Fock space |
| 12-25 05:07 | solver | Computing certified constants for all lemmas in python-flint arb |
| 12-25 05:09 | solver | Optimizing geometric shell parameters and computing all certified constants |
| 12-25 05:12 | solver | Building and benchmarking certified verification script |
| 12-25 05:17 | solver | Writing final certified verify.py in release_v1 |
| 12-25 05:20 | solver | Testing release_v1/verify.py under isolated normal, -O, and --extra modes |
| 12-25 05:21 | solver | Writing complete self-contained proof in release_v1/PROOF.md |
| 12-25 05:25 | solver | Auditing PROOF.md formatting, overlap, and verify.py 0B stderr |
| 12-25 05:26 | solver | Running clean linter on PROOF.md and README.md and computing sibling hashes |
| 12-25 05:52 | reviewer | Verifying manifest checksums and reading target files |
| 12-25 05:52 | reviewer | Reading rest of PROOF.md, verify.py, and running static/replay checks |
| 12-25 05:55 | reviewer | Writing independent audit scripts for Lemmas 1–8 and constants |
| 12-25 06:03 | reviewer | Running independent numerical, Fock-space, and constant checks |
| 12-25 06:04 | reviewer | Running adversarial Fock-space and E_I=0/Gronwall checks |
| 12-25 06:06 | reviewer | Writing hostile worker audit report REPORT_v1.md |
