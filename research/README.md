# Erdős #757 研究目录

[返回首页](../README.md) · [英文短证明](../CHAIN.md) · [勘误与引用范围](../docs/RESEARCH_STATUS.md) · [分稿对照](../docs/CONCORDANCE.md) · [复算方法](../docs/REPRODUCIBILITY.md)

## 2026 年 12 月 17 日修订稿 · 待独立审查

想核对一般下界时，可以只读第一篇。三份修订稿均为 AI 辅助的自然语言论证。第 45 至 58 稿的中间版本未收入本次更新。

- [59R · 一般下界](Erdos757_v59R.md)　第 1 至 14 节给出 $20h\ge 11N+4c+9i$ 的候选证明，其中 $c$ 是含边分量数，$i$ 是孤点数。所用次三度估计在文中重证。第 15 至 18 节把 $4c$ 加强到 $5c$。第 19 节的六组构造可单独核验。
- [60R · 次三度下界](Erdos757_v60R_subcubic.md)　每点至多属于三个非平凡三项等差数列时，候选系数提高到 $7922/14403$。请与 59R 对读。
- [61R · 有限障碍](Erdos757_v61R_reduction.md)　以前两篇为前提，讨论更大的组合类。问题 R 仍开放。线性分支剩 204 个可能的阶数，两对重复分支剩其中 19 个阶数。
- [英文复核附录](Erdos757_59R-61R_checks.md)　包含代码、选取的运行结果和检查范围。可直接运行[独立目录中的程序](../checks/review59/)，无需从正文复制。

## 历史档案 · 第 1 至 44 稿

以下 92 份历史文稿按主题和稿号排列。稿号相同的主文与补篇可能各有独立的假设。下列全局下界均为本项目的历史候选结果，外部已复核的 $6/11$ 见[站方记录](https://www.erdosproblemaday.com/submission/zhd7uf)。

配套 Python、JavaScript 及坐标文件集中在 [checks](../checks/) 下。正文保留原始文件名，旧版运行脚本统一替换为 [replay.py](../checks/replay.py)。

## 从等差三元组到横截数

先看第 5 稿的基础补篇和第 6 稿的取等补篇。第 12 稿缺独立正文，旧索引仅记录了核验次数。

- [roadmap · v1-v25](Erdos757_roadmap_v1-v25.md)　旧稿索引与次线性误差
- [v1](Erdos757_v1.md)　一个严格下界改进尝试
- [v2](Erdos757_v2.md)　一个候选下界 $\boldsymbol{10001/18750}$
- [v3](Erdos757_v3.md)　一个候选下界 $\boldsymbol{463/868}$
- [v4](Erdos757_v4.md)　一个候选下界 $\boldsymbol{295/553}$
- [v5](Erdos757_v5.md)　一个候选下界 $\boldsymbol{127/238}$
- [v5 · foundations](Erdos757_v5_foundations.md)　第五稿的两个外部前提
- [v6](Erdos757_v6.md)　候选下界 $\boldsymbol{1177/2205}$
- [v6 · equality](Erdos757_v6_equality.md)　横截数取等时的结构与规模
- [v7](Erdos757_v7.md)　候选下界 $\boldsymbol{23/43}$
- [v8](Erdos757_v8.md)　候选下界 $\boldsymbol{157/293}$
- [v9](Erdos757_v9.md)　候选下界 $\boldsymbol{95/177}$
- [v10](Erdos757_v10.md)　候选下界 $\boldsymbol{29/54}$
- [v11](Erdos757_v11.md)　候选下界 $\boldsymbol{166/309}$
- [v11b](Erdos757_v11b.md)　候选下界 $\boldsymbol{1075/2001}$

## 整数势、取等分类与拼接

第 14 至 17 稿逐步处理等号结构，第 18 稿得到候选下界 $13/24$。两点拼接札记从构造方向讨论同一问题。

- [v13](Erdos757_v13.md)　候选下界 $\boldsymbol{7/13}$
- [v14](Erdos757_v14.md)　把两种势的取等问题归约到 127 点以内
- [v15](Erdos757_v15.md)　两种势的取等关系与四个有限极值
- [v16](Erdos757_v16.md)　从取等分类到 $27/50$
- [v17](Erdos757_v17.md)　紧边族的合并与 $20/37$
- [gluing](Erdos757_gluing.md)　两点拼接能把 $5/9$ 压低吗？
- [v18](Erdos757_v18.md)　好点与二度点之间的环

## 二点接口和随机横截集

第 19、20 稿带有分解或密度假设。第 21 至 25 稿处理九边块、模三分层、延拓及总亏损。

- [v19](Erdos757_v19.md)　沿二点接口消去整棵树
- [v20](Erdos757_v20.md)　三连通部分的密度与 Sidon 子集
- [v21](Erdos757_v21.md)　极密的四连通例族与十一点块的稳定性
- [v22](Erdos757_v22.md)　模三分解与随机横截集
- [v23](Erdos757_v23.md)　保留旧分布时，等差关系能延拓多远
- [v23 · addendum](Erdos757_v23_addendum.md)　第二十三稿补记　五点层的平均代价与整数取整
- [v24](Erdos757_v24.md)　五点层的精确延拓与最小反例的连通性
- [v25](Erdos757_v25.md)　总亏损、短圈与横截集的精确分解

## 最小反例与联合撤回

沿第 26 至 30 稿看余边覆盖、放大与根点相容性，再看第 31 至 34 稿的结构和局部操作。

- [v26](Erdos757_v26.md)　消去九边块后怎样覆盖余边
- [v27](Erdos757_v27.md)　把一般反例接成最密图
- [v28](Erdos757_v28.md)　三根点反例的六份放大与规模限制
- [cycle](Erdos757_cycle.md)　两个不相容点的五环拼接
- [v29](Erdos757_v29.md)　不可用点与三根点的相容性
- [v30](Erdos757_v30.md)　六次换点与十一点块的压缩
- [v31](Erdos757_v31.md)　61 点候选的两点分离
- [endpoint](Erdos757_endpoint.md)　端点图的随机二染色与两侧同时扩张
- [v32](Erdos757_v32.md)　匹配之后撤回三度点
- [v33](Erdos757_v33.md)　重复接触的代价与中心撤回
- [v34](Erdos757_v34.md)　重复接触的统一界与细分图上的成对撤回

## 全局归纳的重启

第 35 稿的独立补篇引入局部修正。第 36、37 稿候选斜率分别为 $418/771$、$83/153$。第 37 稿信号篇第 3 节已撤回。

- [v35](Erdos757_v35.md)　同时撤回中心的代价
- [v35 · global](Erdos757_v35_global.md)　第三十五稿独立补篇　给二度点加一项局部修正
- [bridged · core](bridged_core.md)　含桥普通图的中心撤回
- [clover](clover.md)　三个五点挂件的联合撤回
- [v36](Erdos757_v36.md)　相距至少三的二度点与全局下界
- [v36 · local](Erdos757_v36_local.md)　第三十六稿附篇　细分核上的联合撤回
- [v37](Erdos757_v37.md)　整数势的同步归纳与六十二点极值
- [v37 · ports](Erdos757_v37_ports.md)　把根点的权重移到中项
- [v37 · signal](Erdos757_v37_signal.md)　两个根和一个任意点的规模限制
- [v37 · stars](Erdos757_v37_stars.md)　星形支撑的联合撤回

## 标记、点权与 43 点分支

第 38 至 40 稿的候选斜率依次为 $70/129$、$197/363$、$158/291$。第 38 稿信号篇替代了早期的双删论证。第 39 稿另给出任意点权下的反例。

- [v38](Erdos757_v38.md)　整数势、低势缺口与三十八点极值
- [v38 · endpoint](Erdos757_v38_endpoint.md)　第三十八稿补篇　沿端点图抽样的加权下界
- [v38 · j6](Erdos757_v38_j6.md)　三标记均二度且两两不邻的局部限制
- [v38 · mixed](Erdos757_v38_mixed.md)　一般支撑和星形支撑的联合撤回
- [v38 · ports](Erdos757_v38_ports.md)　两根同时接到两个中项
- [v38 · prices](Erdos757_v38_prices.md)　第三十八稿补篇　跨副本配价与一个通用函数
- [v38 · signal](Erdos757_v38_signal.md)　修正双删论证与五叶排除
- [v38 · unmatched](Erdos757_v38_unmatched.md)　不要求坏星配对饱和的联合撤回
- [v39](Erdos757_v39.md)　整数势的改进与七十三点极值
- [v39 · four](Erdos757_v39_four.md)　四个不可用点、紧边族与三点信号
- [v39 · joint](Erdos757_v39_joint.md)　第三十九稿补篇　坏星与强制尾边的联合撤回
- [v39 · layered](Erdos757_v39_layered.md)　任意点权的反例和一类递归图的精确常数
- [v39 · leaves](Erdos757_v39_leaves.md)　第三十九稿补篇　三叶的势下界与两枚二度标记
- [v39 · leaves40](Erdos757_v39_leaves40.md)　第三十九稿附注　三叶的下一档势与四度点
- [v39 · prices](Erdos757_v39_prices.md)　第三十九稿补篇　通用函数在零价处的必要斜率
- [v39 · signal](Erdos757_v39_signal.md)　第三十九稿补篇　四十三点的配价排除与无根限制的剩余情形
- [v39 · weighted](Erdos757_v39_weighted.md)　第三十九稿补篇　任意点权的反例与根点的一阶边界
- [n43 · three · leaves](n43_three_leaves.md)　43 点紧图的三叶分支
- [v40](Erdos757_v40.md)　下界 $158/291$ 与标记的保留
- [v40 · ball](Erdos757_v40_ball.md)　第四十稿补篇　最小覆盖的条件分布与两个独立圈
- [v40 · four · prices](Erdos757_v40_four_prices.md)　第四十稿补篇　四人两两不相容和两根配价的规模门槛
- [v40 · layered](Erdos757_v40_layered.md)　第四十稿补篇　多层递归类的等权界与跨图配价
- [v40 · signal](Erdos757_v40_signal.md)　第四十稿合订补篇　排除四十三点三点信号

## 47 点分支与递归构造

候选斜率依次为 $44/81$、$31/57$、$80/147$。第 43 稿的 47 点篇给出独立于该稿通式的排除论证。第 42 和 43 稿的三角形压缩须结合第 44 稿第 4.3.1 节。

- [v41](Erdos757_v41.md)　全局下界 $44/81$ 与取等条件
- [v41 · 47](Erdos757_v41_47.md)　四十七点篇　四度点与 $W=1$ 分量的分类
- [v41 · construction](Erdos757_v41_construction.md)　构造篇　递归拼接的最佳等权比例
- [v41 · local](Erdos757_v41_local.md)　局部方法篇　交换、随机贪心和两色选点
- [v42](Erdos757_v42.md)　全局候选下界 $31/57$ 与两个有限精确值
- [v42 · 47](Erdos757_v42_47.md)　四十七点篇（上）　排除全部四度点
- [v42 · 47b](Erdos757_v42_47b.md)　四十七点篇（下）　六个强标记与二十四种双删
- [v42 · construction](Erdos757_v42_construction.md)　第四十二稿构造篇　任意交织的十一点块、十四点块与渐近取等
- [v42 · local](Erdos757_v42_local.md)　第四十二稿补篇　短圈相交时的半径五球
- [v43](Erdos757_v43.md)　全局候选下界 $80/147$
- [v43 · 47](Erdos757_v43_47.md)　四十七点篇（上）　四十一点连通块与四十四点分裂
- [v43 · 47b](Erdos757_v43_47b.md)　四十七点篇（下）　排除四十七点反例
- [v43 · bonus](Erdos757_v43_bonus.md)　第四十三稿补篇　截距五十五的双中心删除
- [v43 · colors](Erdos757_v43_colors.md)　第四十三稿构造篇　三份覆盖的同步与无叶八点紧块

## 全局候选界、56 点与多层构造

主稿提出 $67/123$。56 点篇研究 $h=31$ 的必要条件，包含四度点至多 17 个的候选结论。能否排除全部情形仍待解决。构造篇讨论无三圈端点图。

- [v44](Erdos757_v44.md)　全局候选下界 $67/123$
- [v44 · 56](Erdos757_v44_56.md)　五十六点篇（上）　余块与九个中心
- [v44 · 56b](Erdos757_v44_56b.md)　五十六点篇（下）　叶边、好点与四度点
- [v44 · construction](Erdos757_v44_construction.md)　第四十四稿构造篇　任意端点图的最后一层与多层接续
