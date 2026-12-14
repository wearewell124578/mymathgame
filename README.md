# Erdős #757 · Sidon subsets of real (4,5)-sets

[Short proof](CHAIN.md) · [Check the computation](checks/chain.py) · [中文研究目录](research/README.md) · [Status](docs/RESEARCH_STATUS.md) · [Reproduction](docs/REPRODUCIBILITY.md)

For a set of $n$ reals in which every four points determine at least five distinct distances, how large a Sidon subset is guaranteed? Write $h(A)$ for the largest such size in $A$, counting double sums, and $f(n)$ for the least possible $h(A)$ over these sets. See [Erdős #757](https://www.erdosproblems.com/757).

## A result to check

The [anonymous eleven-point construction](https://www.erdosproblemaday.com/submission/7bkzb8) gives an infinite chain $S_\infty$. The original computation concerned complete initial chains. What happens if we keep any $n$ of its points, with arbitrary gaps?

[The short note](CHAIN.md) gives a proof and matching examples for every $n\ge1$.

$$
\min_{\substack{T\subset S_\infty\\ |T|=n}} h(T)
=\left\lceil\frac{5n+3}{9}\right\rceil .
$$

The key is to track whether one of the two points shared with the next copy is in every maximum Sidon subset. That extra information pays for the only two-point choice that could lose a unit in the induction.

The examples give upper bounds for **all** $f(n)$. Combined with the [external lower bound](https://www.erdosproblemaday.com/submission/zhd7uf) $\lceil(6n+4)/11\rceil$, they give [53 matching rounded bounds](CHAIN.md), including $f(82)=46$, $f(84)=47$ and $f(93)=52$. Several entries were known. We make no claim of priority for the list or the underlying construction.

```bash
python -B checks/chain.py
```

This standalone check uses only Python 3.10+ and its standard library. It rebuilds the local tables from pair sums and independently computes the optima of the proposed witnesses for sizes 1 through 101. Review the [all-depth argument](CHAIN.md) separately.

## Research archive · 中文说明

这里整理了第 1 至 44 稿中能找到的正文、补篇和程序。建议先读[无限链短证明](CHAIN.md)，再按目标查[中文目录](research/README.md)。第 12 稿缺独立正文。已合并的 30 份分稿见[对照表](docs/CONCORDANCE.md)。

| 想看什么 | 从这里开始 |
|---|---|
| 原题怎样变成三元超图的横截问题 | [基础补篇](research/Erdos757_v5_foundations.md)和[早期路线图](research/Erdos757_roadmap_v1-v25.md) |
| 全局下界的独立尝试 | [第 44 稿](research/Erdos757_v44.md)提出 $67/123$，低于外部已复核的 $6/11$。一般归纳仍待独立核查 |
| 为什么单独研究 47 和 56 点 | [47 点排除](research/Erdos757_v43_47b.md)与[56 点剩余情形](research/Erdos757_v44_56b.md) |
| 怎样尝试改进上界 | [两点拼接](research/Erdos757_gluing.md)、[混合模板](research/Erdos757_v42_construction.md)和[多层构造](research/Erdos757_v44_construction.md) |
| 怎样复算 | [复核说明](docs/REPRODUCIBILITY.md)、[83 项脚本清单](checks/draft44.txt)和[文件校验值](SHA256SUMS) |

无限链上的最小值不能充当原题的全局下界。例如当 $n=14$ 时，链上至少能选 9 点，Ma 和 Tang 的另一种构造只能选 8 点。原问题的精确常数仍有待确定。

This is an AI-assisted working archive. [Contributions](docs/AI_DISCLOSURE.md) and [corrections](docs/RESEARCH_STATUS.md) are documented. Please report an error with the file name, section and the first inference that fails. No license has been selected.
