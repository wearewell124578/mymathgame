# How to run the checks

Use Python 3.10 or later with assertions enabled. Commands below start at the repository root. The Python scripts run with the standard library. The three historical JavaScript files use Node.js with BigInt support.

## Drafts 59R, 60R and 61R

The [review directory](../checks/review59/) contains all twelve scripts and the [six integer witnesses](../checks/review59/witness59.json). The [English appendix](../research/Erdos757_59R-61R_checks.md) gives the source and selected output for comparison. Run these commands from the repository root without Python optimization.

```bash
python -B checks/replay.py --verify-only
cd checks/review59
python -B verify59.py --brute
python -B audit757.py
python -B small757.py
python -B verify757_v60.py
python -B verify757_v61.py
cd ../..
```

| Command | Expected result and limits |
|---|---|
| `verify59.py --brute` | Checks the templates, colour cases, exchanges, rational calculations and six constructions. The distance test visits 49,505,015 four-point subsets. |
| `audit757.py` | Rebuilds the colour search in a different order, checks 24 deletions and rechecks the six examples. |
| `small757.py` | Additional search through nine edges. It counts 1,125 connected critical linear subcubic systems up to isomorphism. |
| `verify757_v60.py` | Checks the rational arithmetic for the restricted coefficient $7922/14403$. |
| `verify757_v61.py` | Checks the finite steps of the reduction. Problem R remains open. |

The first two scripts in the review directory cover the computations for 59R. The remaining three are separate checks. The supplied JSON is sufficient. To regenerate it from the formulas in Section 19, run `python -B witness59.py --write` in a scratch copy of the review directory. None of these programs checks the general induction.

## Short note

```bash
python -B checks/chain.py
```

Expected output includes 78,732 local tests, the two table rows from Section 2, all integer witnesses through size 101, and 53 matching sizes ending in 82, 84, 93. To print the integer coordinates of one witness, run the following in the checks directory.

```bash
cd checks
python -B -c "from chain import witness; print(witness(93))"
```

Return to the repository root for the commands below. The proof of the infinite statement is in [CHAIN.md](../CHAIN.md). The third-party lower bound enters only through the rounding function.

## Draft 44

```bash
python -B checks/replay.py --verify-only
python -B checks/replay.py --new-only
python -B checks/replay.py --verify
```

The first command checks [the manifest](../SHA256SUMS) with CRLF normalized to LF. The second runs the 11 additions to draft 44. The third checks the manifest and runs all 83 entries in [the batch](../checks/draft44.txt), including those 11. Each script runs in a separate process in the checks directory. A nonzero exit stops the batch. Do not use Python optimization or set PYTHONOPTIMIZE.

[The 82-point data](../checks/Erdos757_82.json) and [93-point data](../checks/Erdos757_93.json) are the integer examples from draft 44. [Their verifier](../checks/check757_v44_bound.py) checks four-point distances, a maximum Sidon selection and the covering number. Different seeds can give different witnesses of the same cardinality.

## Earlier work

```bash
cd checks
python -B check757_gluing.py
python -B check757_v20.py
python -B crosscheck757_v20.py
node check757_v24.js
node check757_v25.js
node audit757_v25.js
```

The checks directory keeps earlier companions side by side for sibling imports. Some are auxiliaries or generators. In particular, search757_v22.py requires a fresh output directory. No generation step is needed to check the short note or the draft 44 batch. Historical packaging instructions and versioned runner names in the manuscripts have been superseded by the commands above.

For a suspected gap, report the file, section, precise assumption and a minimal counterexample if available.
