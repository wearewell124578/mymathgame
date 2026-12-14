# Sidon subsets of the eleven-point chain in Erdős #757

[Repository](README.md) · [Finite checker](checks/chain.py) · [Research history](research/README.md)

**Scope.** This note studies the chain from the [anonymous reader's construction](https://www.erdosproblemaday.com/submission/7bkzb8). The [original review](https://www.erdosproblemaday.com/day/757-reader-five-ninths-refereed) determines the answer on full initial chains. Here the points may be deleted arbitrarily, even leaving whole layers empty. The argument is independent of the lower-bound drafts in this repository. It is submitted for checking, with no claim of priority.

A set of reals is **admissible** if every four of its points determine at least five distinct positive distances. Write $h(T)$ for the maximum size of a Sidon subset, where all unordered sums, including doubles, must be distinct. Let $f(n)$ be the minimum of $h$ over all admissible $n$-point sets. Index the following list from **0** to **10**.

$$
O=(0,49,75,83,98,101,117,119,121,159,269),\qquad
\phi(x)=101+18x/269,\qquad S_\infty=\bigcup_{j\ge0}\phi^j(O).
$$

**Claim.** Every finite subset of $S_\infty$ is admissible. For every $n\ge1$,

$$
\min_{\substack{T\subset S_\infty\\ |T|=n}} h(T)
= U(n):=\left\lceil\frac{5n+3}{9}\right\rceil .
$$

The lower bound here is restricted to this chain. The witnesses give a global **upper** bound $f(n)\le U(n)$. For example, at $n=14$ the chain minimum is 9, while [Ma and Tang](https://arxiv.org/abs/2602.23282) give an admissible set with Sidon number 8.

## 1. Every collision belongs to one copy

Start with the two roots $0,269$. At step $j\ge0$ add the nine points $\phi^j(O_i)$ with $i\in I=\{1,\ldots,9\}$. In copy $j$ the input indices are $0,10$. Its output indices $5,7$ give exactly the inputs of copy $j+1$.

Multiply coordinates through step $j$ by $269^j$. All old points are integers divisible by 269. The new points have residues $18^j O_i$ modulo 269, since the scaled translation is divisible by 269. These are distinct and nonzero. Also no two entries of the interior list, even equal entries, sum to 269. Since $18$ is a unit modulo 269, no two new residues sum to zero.

Consider a nontrivial equality of two unordered pair sums, counting multiplicities. The initial roots alone have none. Take the last step $j$ represented in the equality.

- One new term is impossible by the nonzero residue.
- Two new terms on one side are impossible by the sum test. On opposite sides their residues force the points to be equal, giving only a trivial equality.
- With three new terms the old point is $\phi^j(a+b-c)$ for interior entries $a,b,c$ of $O$. The residue test gives $269\mid a+b-c$. Since $-269<a+b-c<538$, this point is one of the two inputs.
- Four new terms are already in the same copy.

Comparing the 66 unordered sums of $O$ including doubles gives just the following nontrivial equalities, each a three-term progression. Each triple lists indices in increasing order.

```text
(0,1,4)  (1,2,5)  (1,3,6)  (1,9,10)  (2,4,8)
(2,6,9)  (3,5,7)  (3,8,9)  (6,7,8)
```

Within a copy any two triples share at most one point. Across copies the same holds because the newer copy has only its two inputs in the past and no triple contains both inputs. Two equal distances on disjoint pairs would give an equality with four distinct terms. Equal distances on pairs sharing a point give a progression, and a four-set contains at most one progression by the intersection property. Thus every four-set has at least five distances. A selection is Sidon precisely when it contains no whole triple.

## 2. The local calculation

For fixed selected inputs $r\subseteq\{0,10\}$ and available interior indices $B\subseteq I$, let $g_r(B)$ be the maximum number of indices of $B$ that can be added while keeping the selected points Sidon. For $b=|B|$ the minima over all $B$ are as follows.

| Selected inputs | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Neither | 0 | 1 | 2 | 2 | 3 | 4 | 4 | 5 | 5 | 6 |
| Both | 0 | 1 | 1 | 2 | 3 | 3 | 4 | 4 | 5 | 5 |

The second row is a lower bound for every choice of inputs by monotonicity. Three further facts will be used.

1. At $b=2$, only the pair $\{1,4\}$ with input 0 selected or the pair $\{1,9\}$ with input 10 selected can be blocked.
2. On all nine points $g_r(I)$ is 6 for empty $r$ and 5 otherwise. If both outputs are forbidden the corresponding values are 5 and 4.
3. The five-sets $\{2,3,4,5,6\}$ and $\{1,2,3,7,8\}$ work even with both inputs selected. Each output is avoided by one of these sets.

Here is a full enumeration rule for the table and the seed data below. For each of four choices of $r$ and each $B\subseteq I$, start a counter at zero. For each $A\subseteq B$, form the list of sums $O_i+O_j$ for $i,j\in r\cup A$, $i\le j$. If the list has no duplicate, raise the counter to the larger of its current value and $|A|$. The final counter is $g_r(B)$. There are $4\cdot3^9=78\,732$ tests. The [checker](checks/chain.py) uses exactly this rule.

## 3. A one-unit reserve for forced outputs

Fix a nonempty finite $T$ in the chain. Read its intersection with the initial roots, then its intersection with each new layer through the last occupied one, including empty layers. For the prefix $X$ so far, call a point **forced** if it lies in every maximum Sidon subset of $X$. The current outputs are the two points serving as the next inputs, whether present in $X$ or absent. Initially use the two roots.

For every nonempty prefix we maintain

$$
D(X)=9h(X)-5|X|\ge3,\qquad
D(X)\ge4\ \text{if either current output is forced}.
$$

For the roots this follows from $D(X)=4|X|$. If the first occupied layer comes after an empty prefix, use the first row of the table. The only way to get $D=3$ is a three-point progression, where every two-set is optimal and no point is forced.

Now suppose that the old prefix is nonempty. A maximum selection in it can be extended according to its selected inputs by Section 1. With $b$ points available, the second row gives a gain of at least one in $D$ except in the following cases.

- **Zero points.** The reserve is unchanged and neither new output is present.
- **Two points.** Unless a blocking input from fact 1 is forced, choose an old maximum omitting that input, if relevant, and add both points. If the blocking input is forced, the old reserve is at least 4. Adding one point costs at most one unit of reserve, and neither member of the blocked pair is an output.
- **Nine points.** Adding five points preserves the reserve. If the optimum grows by exactly five, fact 3 gives two optimal extensions that avoid the two outputs separately. Thus neither is forced. If the optimum grows by more, the reserve increases.

This proves the invariant and hence $h(T)\ge U(|T|)$. The argument never requires one optimum to omit both unforced points simultaneously.

## 4. Attaining the bound for every size

Write $n=9k+s$ with $1\le s\le9$. Take only the indicated interior indices in copy 0, with no initial roots. A string lists individual indices, so 357 means $\{3,5,7\}$.

| $s$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Seed | 5 | 15 | 357 | 1356 | 12356 | 123567 | 1234567 | 12345678 | 123456789 |
| Maximum | 1 | 2 | 2 | 3 | 4 | 4 | 5 | 5 | 6 |
| Maximum avoiding both outputs | 0 | 1 | 1 | 2 | 3 | 3 | 4 | 4 | 5 |

Now add the nine interiors of each copy $1,\ldots,k$. Never insert missing inputs. Suppose the old optimum is $H$ and every old optimum uses at least one output. Using an input permits at most five new points. Using neither permits six but costs at least one old point. Thus the new optimum is at most $H+5$, and fact 3 attains it. If the two new outputs are forbidden, fact 2 reduces both upper estimates by one. The hypothesis therefore persists. The table starts the induction at $H=U(s)$, giving exactly $U(s)+5k=U(n)$.

Scaling by $269^k$ makes every coordinate integral. The function `witness(n)` in [checks/chain.py](checks/chain.py) returns such a set.

## 5. Where rounding determines the unrestricted answer

Use the external lower bound $L(n)=\lceil(6n+4)/11\rceil$ of [Ada Folio and Andre N., Pan Arabica Systems](https://www.erdosproblemaday.com/submission/zhd7uf), as checked by Erdős Problem a Day. Together with **Section 4 alone** for the upper bound, this gives $L(n)\le f(n)\le U(n)$. The unrounded expressions differ by $(n-3)/99$, at least one for $n\ge102$. Comparing the two ceilings through 101 gives exactly these 53 coincidences.

```text
1–13, 15–22, 24, 26–31, 33, 35, 37–40, 42, 44, 46, 48, 49,
51, 53, 55, 57, 60, 62, 64, 66, 71, 73, 75, 82, 84, 93
```

For instance $f(82)=46$, $f(84)=47$ and $f(93)=52$. This list only records what the two displayed bounds settle together. Many small values have prior proofs. See the [5b catalogue](https://teorth.github.io/optimizationproblems/constants/5b.html) and [Salavatov's account of earlier work](https://hexagonmath.org/pdf/2612.01492v1). No claim of novelty for individual entries is made.

Run `python -B checks/chain.py` from the repository root. It also recomputes the witnesses through 101 by keeping the best cardinality for each of the four exact output choices. The all-depth argument is in Sections 1–4. The external lower bound is an input to Section 5.

[AI contributions and review status](docs/AI_DISCLOSURE.md)

