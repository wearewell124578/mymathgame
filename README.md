# Erdős #757 · Sidon subsets of real (4,5)-sets

[Draft 59R](research/Erdos757_v59R.md) · [Finite checks](docs/REPRODUCIBILITY.md) · [Chain proof](CHAIN.md) · [中文研究目录](research/README.md) · [Review status](docs/RESEARCH_STATUS.md)

For a set of $n$ reals in which every four points determine at least five distinct distances, how large a Sidon subset is guaranteed? Write $h(A)$ for the largest such size in $A$, counting double sums, and $f(n)$ for the least possible $h(A)$ over these sets. See [Erdős #757](https://www.erdosproblems.com/757).

## Open for review · 17 December 2026

[Draft 59R](research/Erdos757_v59R.md) proposes the following general lower bound for $n\ge 1$.

$$
f(n)\ge\left\lceil\frac{11n+5}{20}\right\rceil+\mathbf{1}_{n=5}.
$$

**The coefficient $11/20$ can be reviewed separately.** Sections 1–14 give the argument with $4$ in place of $5$ inside the ceiling. They derive the required subcubic estimate within the paper. Neither the theorem in *Forty two* nor its small-slack classification is assumed. Sections 15–18 strengthen the additive term. Section 19 gives six independently checkable upper-bound examples.

| Manuscript | Scope | What remains to check |
|---|---|---|
| [59R](research/Erdos757_v59R.md) | All admissible real sets | The two charges on six-edge configurations and the induction for arbitrary degrees |
| [60R](research/Erdos757_v60R_subcubic.md) | Each point lies in at most three nontrivial three-term progressions | The revised weights giving $7922/14403$ under this restriction |
| [61R](research/Erdos757_v61R_reduction.md) | A larger class of triple systems, assuming 59R and 60R | Obstruction R remains open at 204 possible orders. No strict improvement over $11/20$ for general real sets is claimed. |

These AI-assisted arguments await independent review. The [English appendix](research/Erdos757_59R-61R_checks.md) explains the computations. [Run the Python checks](docs/REPRODUCIBILITY.md) or [report a proof gap](https://github.com/wearewell124578/mymathgame/issues/new?template=proof-gap.md). The checks cover finite steps. The full arguments have yet to be formalized in Lean.

## A separate result on the eleven-point chain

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

本次公开的是[第 59R 稿](research/Erdos757_v59R.md)和两篇后续研究。只审一般下界 $11/20$ 时，读 59R 第 1 至 14 节即可。第 60R 稿有次数限制，第 61R 稿仍有未排除的障碍。三篇均待独立审查。

[中文目录](research/README.md)另收录第 1 至 44 稿的历史材料。第 12 稿缺独立正文。第 45 至 58 稿的中间版本未收入本次更新。已合并的 30 份分稿见[对照表](docs/CONCORDANCE.md)。

| 想看什么 | 从这里开始 |
|---|---|
| 原题怎样变成三元超图的横截问题 | [基础补篇](research/Erdos757_v5_foundations.md)和[早期路线图](research/Erdos757_roadmap_v1-v25.md) |
| 一般下界如何达到候选系数 $11/20$ | [第 59R 稿](research/Erdos757_v59R.md)重证所需的次三度估计。[第 44 稿](research/Erdos757_v44.md)保留早期思路 |
| 为什么单独研究 47 和 56 点 | [47 点排除](research/Erdos757_v43_47b.md)与[56 点剩余情形](research/Erdos757_v44_56b.md) |
| 怎样尝试改进上界 | [两点拼接](research/Erdos757_gluing.md)、[混合模板](research/Erdos757_v42_construction.md)和[多层构造](research/Erdos757_v44_construction.md) |
| 怎样复算 | [复核说明](docs/REPRODUCIBILITY.md)、[修订稿程序与坐标](checks/review59/)和[文件校验值](SHA256SUMS) |

无限链上的最小值不能充当原题的全局下界。例如当 $n=14$ 时，链上至少能选 9 点，Ma 和 Tang 的另一种构造只能选 8 点。原问题的精确常数仍有待确定。

This is an AI-assisted working archive. [Contributions](docs/AI_DISCLOSURE.md) and [corrections](docs/RESEARCH_STATUS.md) are documented. Please report an error with the file name, section and the first inference that fails. No license has been selected.
