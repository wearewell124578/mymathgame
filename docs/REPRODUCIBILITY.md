# How to run the checks

Use Python 3.10 or later with assertions enabled. Commands below start at the repository root. The Python scripts run with the standard library. The three historical JavaScript files use Node.js with BigInt support.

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
