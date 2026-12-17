# What is established and what needs checking

[Home](../README.md) · [中文目录](../research/README.md) · [Short proof](../CHAIN.md)

## Drafts under review · 17 December 2026

[59R](../research/Erdos757_v59R.md) gives a proposed proof of a general $11/20$ lower bound. Sections 1–14 suffice to review that coefficient. In the progression hypergraph, let $c$ count components with an edge and $i$ isolated vertices. The draft first argues for $20h\ge 11N+4c+9i$. Sections 15–18 strengthen $4c$ to $5c$. The required subcubic estimate is derived within the draft using standard matching results. The theorem in *Forty two*, its small-slack classification, earlier drafts and Lean files are not premises.

The [six examples](../checks/review59/witness59.json) in Section 19 can be checked independently. The table gives **upper bounds** on $f(N)$. Equality would follow from the strengthened lower bound in 59R.

| $N$ | 56 | 76 | 96 | 116 | 136 | 156 |
|---|---:|---:|---:|---:|---:|---:|
| $h$ of the example | 32 | 43 | 54 | 65 | 76 | 87 |

[60R](../research/Erdos757_v60R_subcubic.md) reworks the weights for maximum progression degree three. Its proposed coefficient $7922/14403$ applies only under that hypothesis.

[61R](../research/Erdos757_v61R_reduction.md) assumes the two arguments above. It reduces a strict improvement for a larger combinatorial class to the absence of obstruction R. The linear case retains 204 possible orders from 37 to 4097 in steps of 20. The draft rules out exactly one repeated pair and leaves 19 of those orders through 397 for two repeated pairs. These counts refer to orders, not individual systems. A combinatorial obstruction need not be realizable over the reals.

The [finite checks](REPRODUCIBILITY.md) were rerun against the review files. Independent review of the proofs is pending. The Lean work on earlier arguments does not certify these drafts.

## External inputs as of 14 December 2026

- The [problem statement](https://www.erdosproblems.com/757) asks for the optimal uniform constant. The [5b catalogue](https://teorth.github.io/optimizationproblems/constants/5b.html) records additional work on this question.
- The [anonymous reader](https://www.erdosproblemaday.com/submission/7bkzb8) supplied the eleven-point chain. [Erdős Problem a Day's review](https://www.erdosproblemaday.com/day/757-reader-five-ninths-refereed) checks full chains with $11+9K$ points and Sidon number $7+5K$. This yields $c_*\le5/9$.
- [Ada Folio and Andre N., Pan Arabica Systems](https://www.erdosproblemaday.com/submission/zhd7uf) supply $h(A)\ge\lceil(6|A|+4)/11\rceil$ for nonempty admissible sets. The site reports a fresh Lean kernel check on 13 December. We use this as an external result. We did not rebuild their proof.
- Other authors report additional bounds with different review status. For example [this project](https://itsdavis.com/solved-conjectures/results/erdos-757-sidon-subsets/) lists a written $95/174$ bound. The comparison here uses the specific reviewed inputs above and does not rank all claims.

## The chain and the earlier archive · 14 December 2026

[CHAIN.md](../CHAIN.md) treats arbitrary subsets of the infinite chain, including subsets that skip layers. Sections 1–4 use just the displayed coordinates and finite tables. Section 5 uses the external lower bound for the unrestricted finite values. The table of coincidences makes no priority claim. For earlier computations see [Salavatov](https://hexagonmath.org/pdf/2612.01492v1) and the references there.

[Draft 44](../research/Erdos757_v44.md) proposes the separate estimate

$$
h(A)\ge \left\lceil\frac{67n+45+\mathbf{1}_{n\ne3}}{123}\right\rceil .
$$

Its slope is below $6/11$ by $1/1353$. It remains useful as a record of a different induction. The candidate general proof and specialized exclusion arguments have not received independent human review. At 47 points [the separate exclusion](../research/Erdos757_v43_47b.md) proposes $f(47)=27$ where the two rounded bounds alone leave 26–27. At 56 points the bounds leave 31–32. [Part I](../research/Erdos757_v44_56.md) and [Part II](../research/Erdos757_v44_56b.md) derive necessary conditions in the latter case. They leave branches open.

## 勘误与引用范围

- [第 37 稿信号篇](../research/Erdos757_v37_signal.md)第 3 节的双删推理已撤回。请用[第 38 稿的替代论证](../research/Erdos757_v38_signal.md)。
- 第 42、43 稿第 4.3.1 节的三角形压缩需要核查紧边族。补论证见[第 44 稿第 4.3.1 节](../research/Erdos757_v44.md)。
- 第 19 至 34 稿包含条件结论、反例、等价改写和构造限制。使用时应逐一保留原假设，特别是稀疏性、线性、禁形与实数可实现性。
- [第 1 至 25 稿索引](../research/Erdos757_roadmap_v1-v25.md)提到第 12 稿的旧日志。本次没有找到可供核对的独立正文，因此不从该条记录推断定理。
- 旧稿中的“最新”“已知”和下一步计划反映各自写作时的状态。通用入口以本页和[复核说明](REPRODUCIBILITY.md)为准。
