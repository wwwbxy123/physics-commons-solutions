# Before the catastrophe for the focusing saturable equation

This submission addresses **Milestone 1 of PC-90798**. It proves (H) and the pre-catastrophe density and current limit on the whole line for every sufficiently small fixed member of an explicit family. It does not prove or disprove the proposed Painlevé-I limit.

The proof is in [PROOF.md](PROOF.md). Sections 2–3 construct the analytic dispersionless solution in a characteristic strip. Section 4 bounds the growth rate on the strip edges. Section 5 verifies the potential and the common radius in (H). Section 6 gives the uniform semiclassical estimate up to any strictly earlier time.

[verify.py](verify.py) is an optional exact symbolic check of selected identities. Run it using Python 3 with SymPy (tested with 1.14.0):

```sh
python -I -B -W error verify.py
python -I -B -O -W error verify.py
```

Both runs should give [check_output.txt](check_output.txt). No input data or network connection is required. The script is not a verification of the analytic estimates: those arguments are mathematical and independent of the script. See [log.md](log.md) for the scope of the checks.
