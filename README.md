# Erdős Problem #757 — AI-Assisted Research Notes

[中文说明](#中文说明) · [Research status](docs/RESEARCH_STATUS.md) · [How to verify](docs/REPRODUCIBILITY.md)

> **Working research archive, not a peer-reviewed result.**  The material contains **candidate theorems and computer-assisted arguments** that need independent mathematical verification. Passing a supplied script does not establish correctness of the full proof.

This repository preserves research drafts and their computational companions on **Erdős Problem #757**, concerning the minimum size of a largest Sidon subset of a finite real `(4,5)`-set (a set where every four distinct points determine at least five positive distances).

It is published to enable open examination, reproducibility, and time-stamped iteration rather than to claim a completed solution to the problem.

## Contents

- `research/Erdos757_v18.md` — the newest bundled **unconditional candidate lower bound** `c_* ≥ 13/24`; not independently verified as a theorem.
- `research/Erdos757_v19.md` — conditional/decomposition-oriented bounds and construction analysis; **not** a blanket improvement to `c_*`.
- `research/Erdos757_v20.md` — conditional density bounds involving 3-connected parts; **not** a blanket improvement to `c_*`.
- `research/Erdos757_gluing.md` — analysis of two-point block gluings and their limitations.
- `research/Erdos757_v5_foundations.md`, `research/Erdos757_v6_equality.md` — earlier foundation and equality-case arguments used by later drafts.
- `research/Erdos757_v13.md` ... `research/Erdos757_v17.md` — historical candidate proofs and scripts; retained for traceability, **not** separate certified results.
- `research/*.py` — source scripts for finite enumerations and internal numerical checks. Some import other scripts from the same directory.

The full chain of mathematical lemmas, completeness of enumerations, and use of external results all require separate review. See [status and known limitations](docs/RESEARCH_STATUS.md).

## Reproduce finite checks

Python 3.10+ is required; scripts use the standard library. Running tests does **not** certify the handwritten arguments.

```bash
cd research
python check757_v20.py
python crosscheck757_v20.py
# Further scripts are listed in docs/REPRODUCIBILITY.md
```

## AI and human contributions

This is an **AI-assisted mathematical research experiment** initiated and coordinated by a human. Most drafts, proposed proofs, and scripts were generated through OpenAI GPT-6.3 Astra; other AI systems were used for cross-examination and critique. Human expert verification has not been established. Any formal author/submitter must describe contributions accurately and assume responsibility for claims they endorse. Nothing here implies that the AI systems are legal authors or that independent peer review has occurred.

## Feedback

If you spot a gap, please open an issue with the **file, section, exact claim**, and a proposed counterexample or missing argument. Especially valuable: independent proof of structural lemmas, independent reimplementation of enumerations, and real-coordinate feasibility checks.

## License

**No open-source license has been selected for the manuscripts or code yet.** The absence of a license does not make the repository private; it does mean reuse rights are not automatically granted. The owner should choose appropriate licensing after checking rights and attribution before public release.

---

## 中文说明

这是 **Erdős #757 的 AI 辅助数学研究公开草稿仓库**，目的是公开记录、保存版本和邀请独立核查，**不是宣布问题已经解决，也不是经过同行评审的数学定理**。

- v18 的候选无条件下界为 `13/24`，需要审查完整证明；
- v19 与 v20 研究有额外条件的结构、拼接或密度界，不能误写成新的无条件全局下界；
- 每份程序的 `PASS` 仅表示相应有限计算通过，不代表理论推导、枚举完备性都已证实；
- 研究主要由 AI 产生数学思路及草稿，人工组织研究并邀请多个模型交叉审查；尚需领域内数学家独立验证。

本仓库公开记录 AI 辅助研究 Erdős #757 的探索过程，包括候选证明、验证程序和历次修订。部分结论尚待独立数学审查，欢迎读者复现计算、检查证明并指出错误。欢迎通过 GitHub Issues 指出具体证明缺口。
