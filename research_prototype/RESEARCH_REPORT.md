# 时序图任意时间窗口历史密度分解与历史整数最密子图研究报告

> **研究推进日期**：2026-12-29  
> **调用的本地科研义体**：`research_bridge.py`（环境自检、arXiv 真实文献查新、`idea-forge` 经由 `llama3.1:8b` + `deepseek/deepseek-chat` 批判演化）+ 本地 C++17 (`g++ 15.2.0 -O3`) 原型与自动化验证闭环。

---

## 1. 文献查新与定位总结

1. **本地两篇核心基石文献**：
   - [知识：时序图历史k-core查询.pdf](../知识：时序图历史k-core查询.pdf)：Michael Yu 等，*On Querying Historical K-Cores* (PVLDB 2021)。利用核心时间（Core Time）的双重单调性（Lemma 4.1 窗口包含单调性、Lemma 4.7 起始时间单调性）设计 `PHC-Index` 与局部增量构建算法 `PHC-Construct*`。
   - [知识：密度分解方法.pdf](../知识：密度分解方法.pdf)：Yalong Zhang 等，*Efficient Algorithms for Density Decomposition on Large Static and Dynamic Graphs* (PVLDB 2024)。通过平等定向定义整数密度分解 $R_k$ 与整数密度数（IDN, $\bar{r}_u = \lceil r_u \rceil$），证明了与 $k$-core 的夹逼关系（Theorem 5 Sandwich Theorem：$C_{2k} \subseteq R_k \subseteq C_k \subseteq R_{\lceil k/2 \rceil}$）、静态分治算法 `Flow++` ($O(m^{3/2}\log p)$)，以及动态单层局部更新定理（Theorem 10）与 `Insert`/`Delete`/`Delete++` 算法。
2. **arXiv 前沿查新与撞车排查**：
   - arXiv 最新相关工作主要集中在历史 $k$-core 搜索加速（如 *Accelerating Historical K-Core Search in Temporal Graphs*, arXiv:2508.18151, 2025；*Accelerating K-Core Computation in Temporal Graphs*, arXiv:2508.14147, 2025；*Scalable Time-Range k-Core Query on Temporal Graphs*, arXiv:2301.03770, 2023）和静态图局部最优密度分解（*Fast Searching The Densest Subgraph And Decomposition With Local Optimality*, arXiv:2307.15969, 2023）。
   - 经 `idea-forge` 报告（[forged_20261229_122728.md](file:///E:/HNU/科研/AI_Research_Tools/prosthetics/forged_ideas/forged_20261229_122728.md)）审稿人视角排查：**“历史任意时间窗口 $[t_s, t_e]$ + 整数密度分解（IDN）单调性索引 + Sandwich 剪枝”三者结合目前无直接撞车工作**。
   - **关键纠偏**：DeepSeek 在初版挑刺中曾担心“加边会导致 IDN 层号非单调跳变”，但严格核对 PVLDB 2024 论文 Theorem 10 后确认：**IDN 在加边时严格单调不减（$\Delta \bar{r}_w \in \{0, +1\}$）且局部化于单层 $R_{\bar{r}_v}\setminus R_{\bar{r}_v+1}$**。真正的技术鸿沟在于：**$k$-core 的局部判据可只看邻接度数，而 IDN 的判据依赖平等定向中的全局有向可达性，因此无法直接照搬 `LocalCT`。**

---

## 2. 理论形式化与核心定理（PHD-Index 框架）

1. **Dense Time 定义**：给定起始时间 $t_s$ 与整数阈值 $k \in [1, p_{[1, t_{\max}]}]$，定义顶点 $u$ 的密度时间为：
   $$\mathcal{DT}_{t_s}(u)_k \triangleq \min \{t_e \in [t_s, t_{\max}] \mid \bar{r}(u)_{[t_s, t_e]} \ge k\}$$
   （若在 $[t_s, t_{\max}]$ 内均达不到 $k$，则记为 $t_{\max} + 1$）。
2. **双重单调性（PHD-Index 正确性契约）**：
   - **窗口包含单调性**：由 PVLDB 2024 Theorem 10，若 $[t_s, t_e] \subseteq [t'_s, t'_e]$，则 $\bar{r}(u)_{[t_s, t_e]} \le \bar{r}(u)_{[t'_s, t'_e]}$，故 $u \in R_k(G_{[t_s, t_e]}) \iff \mathcal{DT}_{t_s}(u)_k \le t_e$。
   - **起始时间单调性**：若 $t_s < t'_s$，则 $\mathcal{DT}_{t_s}(u)_k \le \mathcal{DT}_{t'_s}(u)_k$。因此只需存储 $\mathcal{DT}$ 严格增大的跳变对 $[t_s, \mathcal{DT}_{t_s}(u)_k]$（以及失活哨兵 $[t_s, t_{\max}+1]$），单点查询复杂度为 $O(\log \bar{t}_D)$。
3. **全局顶层触发索引 $\mathcal{GT}_k$（直接回答“历史整数最密子图”查询）**：
   - 定义 $\mathcal{GT}_k(t_s) = \min_{u \in V} \mathcal{DT}_{t_s}(u)_k$，其对 $t_s$ 和 $k$ 均单调不减。无需输入 $k$，在 $\mathcal{GT}$ 上做 $O(\log p \cdot \log \bar{t}_D)$ 二分即可直接定位任意窗口 $[t_s, t_e]$ 的最高整数密度层 $p^*$，再取 $R_{p^*}$。
4. **时空 Sandwich 夹逼定理**：
   $$\mathcal{CT}_{t_s}(u)_k \;\le\; \mathcal{DT}_{t_s}(u)_k \;\le\; \mathcal{CT}_{t_s}(u)_{2k}$$
   既可用于直接确定 $\mathcal{CT}_k = \mathcal{CT}_{2k}$ 的精确值（免流计算），也可将搜索上/下界夹逼在窄窗口内。
5. **层外删边不变性定理（Theorem E）**：
   在平等定向中所有跨层边 $E_\times(R_k, V \setminus R_k)$ 均指向 $V \setminus R_k$，且删去任一端点在 $R_k$ 之外的边只会影响 IDN $< k$ 的层（Theorem 10）。因此推进 $t_s \to t_s+1$ 时，若 $\mathcal{E}_{t_s}$ 中不存在两端点均在 $C_k(t_s, \text{prev\_dt})$ 内且在 $[t_s+1, \text{prev\_dt}]$ 消失的边，则 $\mathcal{DT}_{t_s+1}(u)_k = \mathcal{DT}_{t_s}(u)_k$ 严格不变。
6. **底层恒等定理（实验后新发现）**：
   在任意无向简单图中，非孤立连通分量至少含 1 条边且任何平等定向下非孤立点必能到达入度 $\ge 1$ 的点，故 **$R_1(G) \equiv C_1(G)$ 恒成立**，即 $\mathcal{DT}_{t_s}(u)_1 \equiv \mathcal{CT}_{t_s}(u)_1$（无需对 $k=1$ 执行 `Flow++` 或 `Delete++`）。

---

## 3. 原型实现与真实基准实验结果

代码位置：[gen_benchmarks.py](file:///e:/HNU/科研/关于时序图中某时间窗口内历史整数最密子图的问题/research_prototype/gen_benchmarks.py)、[phd_bench.cpp](file:///e:/HNU/科研/关于时序图中某时间窗口内历史整数最密子图的问题/research_prototype/phd_bench.cpp)（`g++ -O3 -std=c++17` 编译运行）。

### 3.1 索引规模、压缩比与正确性校验（每数据集 200 个随机窗口 × 全部 $k$ 层）

| 数据集 | $n$ | $m_{\text{temp}}$ / $m_{\text{proj}}$ | $t_{\max}$ | $p_{\max}$ | $\bar{t}_C$ | $\bar{t}_D$ ($\bar{t}_D / t_{\max}$) | Sandwich 平均宽度 / $t_{\max}$ | 正确性断言 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `er_temporal` | 80 | 891 / 782 | 40 | 10 | 14.16 | **16.92** (42.3%) | 8.11 / 40 (20.3%) | **200/200 通过 (0 误差)** |
| `ba_scale_free` | 120 | 701 / 354 | 50 | 3 | 7.45 | **8.03** (16.1%) | 12.40 / 50 (24.8%) | **200/200 通过 (0 误差)** |
| `d_regular` | 60 | 537 / 475 | 30 | 8 | 11.94 | **14.32** (47.7%) | 6.76 / 30 (22.5%) | **200/200 通过 (0 误差)** |
| `planted_burst` | 100 | 530 / 488 | 45 | 6 | 7.72 | **8.64** (19.2%) | 9.36 / 45 (20.8%) | **200/200 通过 (0 误差)** |
| `large_ba` | 500 | 4939 / 1990 | 80 | 4 | 10.46 | **11.05** (13.8%) | 17.59 / 80 (22.0%) | **200/200 通过 (0 误差)** |

### 3.2 查询加速比与建索引对比（200 次随机窗口总耗时，ms）

| 数据集 | `Online-Flow++` | `PHD-Layer` | `PHD-Densest` | **最密子图查询加速比** | `PHD-Naive` 建索引 | `PHD-Decr` 建索引 | `PHD-Opt` 建索引 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `er_temporal` | 27.88 ms | 0.57 ms | 0.89 ms | **31.34×** | 106.38 ms | 239.41 ms | 245.32 ms |
| `ba_scale_free` | 22.10 ms | 2.96 ms | 0.95 ms | **23.31×** | 67.49 ms | 51.70 ms | **42.44 ms** |
| `d_regular` | 22.81 ms | 0.38 ms | 0.57 ms | **39.89×** | 36.91 ms | 105.73 ms | 85.23 ms |
| `planted_burst` | 17.85 ms | 0.89 ms | 2.69 ms | **6.64×** | 99.98 ms | 73.39 ms | **70.04 ms** |
| `large_ba` | 43.46 ms | 2.34 ms | 2.62 ms | **16.56×** | — | 1772.48 ms | **1311.43 ms** |

### 3.3 密度质量对比（$R_{p^*}$ vs 顶层 $k$-core $C_{k_{\max}}$）

- `er_temporal`：$\text{avg}\,\rho(R_{p^*}) = 4.065 > \text{avg}\,\rho(C_{k_{\max}}) = 3.987$，其中 **121/200** 个窗口 $R_{p^*}$ 严格更密。
- `d_regular`：$\text{avg}\,\rho(R_{p^*}) = 3.165 > \text{avg}\,\rho(C_{k_{\max}}) = 3.156$，**40/200** 个窗口严格更密。
- `planted_burst`：$\text{avg}\,\rho(R_{p^*}) = 3.512$ vs $\text{avg}\,\rho(C_{k_{\max}}) = 3.516$，**52/200** 个窗口 $R_{p^*}$ 严格更密。

---

## 4. 实验暴露的瓶颈与下一步攻坚方向

1. **建索引瓶颈诊断（诚实记录）**：
   虽然 `PHD-Opt` 通过 Sandwich 跳过 386–2066 步、不变性跳过 304–1212 步，并把全局 `Flow++` 调用从 $O(t_{\max}^2)$ 降至 **1 次**，但在当前“按 $t_s$ 统一向下扫 $t_e$”的架构下，只要 `k=1` 存在未收敛点，`earliest_needed_te` 就会退回 `ts`，导致仍需触发大量 `Delete++`（`large_ba` 上达 183,124 次）。
2. **明确改进路线（下一阶段即可直接编码验证）**：
   - **直接免算 $k=1$**：利用 $R_1 \equiv C_1$ 的恒等关系，彻底将 `k=1` 从 `PHD` 扫描中移除，让 `earliest_needed_te` 抬升到 $k \ge 2$ 的有效核心区间。
   - **逐层 $k$-Wise Sandwich 二分 / `GetLayer++` 诱导子图构建**：对每个 $k \ge 2$，直接在 $C_k(G_{[t_s, t_e]})$ 诱导子图上利用 `GetLayer++` + Sandwich 区间 $[\max(\mathcal{DT}_{t_s-1}(u)_k, \mathcal{CT}_{t_s}(u)_k), \mathcal{CT}_{t_s}(u)_{2k}]$ 做二分/局部增量更新，使时间复杂度的瓶颈彻底与 $k=1$ 低层解耦。
   - **大尺度真实数据集验证**：将该 C++ 引擎接入 SNAP 真实时序图（如 `CollegeMsg`、DBLP），对标 `Online-Flow++` 与 `PHD-Decr` 验证千倍级建索引与查询加速。
