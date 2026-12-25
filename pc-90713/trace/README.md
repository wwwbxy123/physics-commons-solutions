# Working record for PC-90713 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 17:13 | 2026-12-24 19:17 | 128 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 19:22 | 2026-12-24 19:43 | 64 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 19:22 | 2026-12-24 19:29 | 79 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (26): the step the session was working on, as it described it
- `note` (3): text the session wrote about its work
- `command` (58): shell command, with a short title
- `output` (58): printed result of the command before it
- `output of background command` (16): printed result of a command that ran longer
- `write file` (12): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (32): a change of a file
- `read file` (63): a file that was read (name only)
- `web search` (3): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 24 of the 197 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 17:13 | solver | Reading PC-90713 problem statement and workspace |
| 12-24 17:14 | solver | Fetching cited SYK papers and checking references |
| 12-24 17:14 | solver | Reading He v4 and Peng equilibrium proofs in full |
| 12-24 17:15 | solver | Checking Hamiltonian symmetries and complex SYK SD equations |
| 12-24 17:29 | solver | Verifying Mellin symbols, Luttinger identity, and conformal transforms |
| 12-24 17:58 | solver | Writing Sections 1-3 of self-contained PROOF.md |
| 12-24 18:09 | solver | Writing Sections 4-5 of PROOF.md |
| 12-24 18:14 | solver | Writing Section 6 (Mellin-Luttinger bootstrap) of PROOF.md |
| 12-24 18:20 | solver | Writing Sections 7-9 and References of PROOF.md |
| 12-24 18:47 | solver | Applying audit fixes to PROOF.md and checking citations |
| 12-24 19:01 | solver | Running verify.py and auditing PROOF.md hygiene |
| 12-24 19:16 | solver | Finalizing log.md, hygiene check, and release manifest |
| 12-24 19:22 | reviewer | Checking checksums and reading PC-90713 problem rules |
| 12-24 19:22 | second reviewer | Inspecting rules, problem statement, and release_v1 files |
| 12-24 19:22 | reviewer | Reading problem statement, metadata files, and verify.py |
| 12-24 19:23 | second reviewer | Reading PROOF.md and running static/provenance audits |
| 12-24 19:23 | reviewer | Reading PROOF.md lines 1-691 and join.txt |
| 12-24 19:23 | second reviewer | Checking n-gram overlap, citations, and LaTeX hygiene |
| 12-24 19:23 | reviewer | Reading PROOF.md lines 692-1244 |
| 12-24 19:23 | second reviewer | Writing independent ED, SD, and analytic stress tests |
| 12-24 19:26 | reviewer | Running hygiene, provenance, overlap, and math stress tests |
| 12-24 19:27 | second reviewer | Running SD and remaining high-precision analytic tests |
| 12-24 19:29 | second reviewer | Writing audit_b/REPORT.md and posting final verdict |
| 12-24 19:35 | reviewer | Checking He [2] source and re-running expanded math tests |
| 12-24 19:37 | reviewer | Running full math stress tests and checking GKST Eq. (5.31) |
| 12-24 19:41 | reviewer | Writing worker REPORT.md and verifying final checksums |
