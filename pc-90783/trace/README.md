# Working record for PC-90783 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 10:05 | 2026-12-24 11:19 | 245 | found the proof, wrote the programs and the text |
| reviewer | Opus 4.6 | 2026-12-24 11:09 | 2026-12-24 11:09 | 3 | separate session, took no part in the solution; checked the finished version and ran the program again |
| reviewer | Gemini | 2026-12-24 11:09 | 2026-12-24 11:20 | 104 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (24): the step the session was working on, as it described it
- `note` (19): text the session wrote about its work
- `command` (107): shell command, with a short title
- `output` (107): printed result of the command before it
- `output of background command` (3): printed result of a command that ran longer
- `write file` (11): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (15): a change of a file
- `read file` (61): a file that was read (name only)
- `web search` (5): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 18 of the 221 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 10:05 | solver | Reading PC-90783 problem statement and workspace |
| 12-24 10:05 | solver | Checking literature access and deliverable conventions |
| 12-24 10:05 | solver | Downloading primary arXiv sources for literature review |
| 12-24 10:05 | solver | Reading Boursier–Leblé and Lachièze-Rey arXiv sources |
| 12-24 10:05 | solver | Reading Lachièze-Rey transfer principle and Boursier–Leblé details |
| 12-24 10:06 | solver | Inspecting Lachièze-Rey and Leblé boundary-fluctuation methods |
| 12-24 10:07 | solver | Checking Leblé energy-transport variation formula for lower bounds |
| 12-24 10:09 | solver | Reading Boursier–Leblé pointwise correlation decay proof |
| 12-24 10:12 | solver | Checking Serfaty / Leblé smooth radial fluctuation bounds at general beta |
| 12-24 10:16 | solver | Reading Serfaty 2020 smooth fluctuation MGF bounds and Leblé proofCLT |
| 12-24 10:16 | solver | Checking Serfaty 2020 anisotropy cancellation and Armstrong–Serfaty annulus energy bounds |
| 12-24 10:17 | solver | Checking Thoma 2024 k-point correlation and separation bounds |
| 12-24 10:20 | solver | Verifying antisymmetric collision vanishing in Boursier–Leblé appendix |
| 12-24 10:26 | solver | Testing sub-Poissonian variance and kernel positivity numerically at N=2 and N=3 |
| 12-24 10:28 | solver | Testing sub-Poissonian variance theorem for arbitrary radial potentials at N=2,3,4 |
| 12-24 10:30 | solver | Testing universality of Lorentzian / log-concavity property across dimensions and N=3,4,5 |
| 12-24 10:31 | solver | Testing adversarial real stability at N=4,5 and searching strong Rayleigh Coulomb literature |
| 12-24 10:32 | solver | Downloading Brändén–Huh 2020 (arXiv:1902.03719) to verify Lorentzian theorem hypotheses |
| 12-24 10:34 | solver | Verifying Lorentzian theorem and primary paper citations |
| 12-24 10:55 | solver | Writing and certifying release_v1/verify.py in 80-digit ball arithmetic |
| 12-24 10:59 | solver | Writing release_v1/PROOF.md incrementally in verified sections |
| 12-24 11:06 | solver | Writing README.md, log.md, and running complete release audit |
| 12-24 11:09 | reviewer | Starting hostile worker audit of PC-90783 v1 |
| 12-24 11:14 | solver | Reading pc90783_v1 worker report and preparing release_v2 fixes |
