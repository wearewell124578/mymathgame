# Research status and claims

**Status date:** 2026-12-13 (archive assembled from source package dated 2026-12-12).

| Claim or component | Current standing in this archive | What remains to check |
| --- | --- | --- |
| Published baseline lower bound `8/15` and construction upper bound `5/9` | Cited in the research manuscripts as prior work | Verify cited sources independently |
| v18: proposed unconditional `c_* ≥ 13/24` | **Candidate only; not certified** | All structural lemmas, equality cases, global proof, and all finite-check assumptions |
| v19: decomposition / bounded-piece results | Conditional candidate results | The decomposition theorem, induction and inputs from v18 |
| v20: 3-connected-part density thresholds | Conditional candidate results | Cut/separator arguments, exceptional states, prism construction and dependencies on v18/v19 |
| Two-point gluing constraints | Candidate structural results | Full correctness of enumeration completeness and gluing induction |
| Python scripts | Reproducible computations, not proof checkers | Independent implementation and validation of modeling assumptions |

**No claim here is represented as externally peer-reviewed.** Prior cross-model review is useful, but multiple LLMs may share failure modes. A script that reproduces reported counts only verifies that code implements some computation, not that the mathematical reduction is valid.

## Scope

- The v20 file itself says: *“本稿不宣称它们对所有 `(4,5)` 集成立。一般下界仍沿用第十八稿的 `13/24`。”*
- Manuscripts are included historically, not all as simultaneously valid assertions.
- Keep later corrections and retractions alongside earlier versions. When superseding a flawed result, document the exact flaw and corrected statement.

## Responsible public claims

Suggested announcement: “We are sharing AI-assisted working drafts and reproducibility scripts for Erdős #757, with candidate improvements subject to independent mathematical review.”

Avoid: “Erdős #757 solved”, “verified theorem”, or “fully peer-reviewed” without corresponding evidence.
