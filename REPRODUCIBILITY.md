# Reproducibility

Use Python **3.10 or newer**, without `-O` (assertions must remain enabled). No third-party dependencies are declared by the bundled Python sources.

```bash
cd research
python check757_v20.py
python crosscheck757_v20.py
python check757_v19.py
python crosscheck757_v19.py
python check757_v18.py
python finite757_v18.py --show
python check757_gluing.py
python crosscheck757_gluing.py
python states757_gluing.py
```

The older v13–v17 and equality scripts remain in `research/` with names matching the source manuscripts. Some checks may take time or use substantial CPU. **No assertion of success is made unless the corresponding script has actually run in that environment.**

The computational checks do not verify global graph-theoretic arguments, completeness of mathematically defined search spaces, correctness of all reductions, or accuracy of citations. Read the final `复核说明`/`验证范围` sections of each manuscript before interpreting the outputs.

Recommended independent verification:

1. Validate every generation/completeness argument independently of the generator code.
2. Implement the key finite searches in another language or with a separate algorithm.
3. Translate proof dependencies into a graph and identify the earliest unverified lemma.
4. Produce machine-checkable small counterexamples and report all experimental configurations.
