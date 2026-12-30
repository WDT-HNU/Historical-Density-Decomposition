# On Querying Historical Density Decompositions in Temporal Graphs

Research artifact, C++17 implementation, experimental logs, publication figures, and LaTeX manuscript for **Historical Density Decomposition** and parameter-free **Historical Integral Densest Subgraph** queries over arbitrary time windows $[t_s, t_e]$ in temporal graphs.

## Repository Layout

```text
.
├── paper/
│   ├── main.pdf                  # Compiled two-column English manuscript
│   ├── main.tex                  # LaTeX master document
│   ├── references.bib            # Verified bibliography (29 entries)
│   ├── sections/                 # Modular LaTeX sections (Intro -> Conclusion)
│   └── figures/                  # Vector PDF & PNG publication figures
├── research_prototype/
│   ├── phd_core.hpp              # TemporalGraph loader, k-core & single-layer max-flow
│   ├── phd_flowpp.hpp            # Exact static Flow++ density decomposition solver
│   ├── phd_arena.hpp             # Zero-allocation flat CSR arena for flow computation
│   ├── phd_phc.hpp               # Exact PHC-Construct* historical k-core index
│   ├── phd_tracker.hpp           # Dynamic Top-Window Tracker (Insert + Delete++)
│   ├── phd_insert_star.hpp       # PHD-Construct* (Theorem E skip + Horizon + Insert)
│   ├── phd_star.hpp              # Layer-wise Witness-Jump variant (comparison)
│   ├── run_all_experiments.cpp   # Full benchmark, ablation, quality & scalability runner
│   ├── test_star.cpp             # Randomized exactness verifier against Flow++
│   ├── phd_bench.cpp             # Initial synthetic benchmark & Delete++ prototype
│   ├── gen_benchmarks.py         # Synthetic temporal graph generator
│   ├── plot_paper_figures.py     # Generates paper/figures/ directly from results/*.json
│   ├── data/                     # 6 real SNAP temporal graphs + 5 synthetic graphs
│   ├── results/                  # Raw JSON experimental logs for all 6 SNAP datasets
│   └── RESEARCH_REPORT.md        # Chinese technical report summarizing findings
└── .github/workflows/ci.yml      # Automated build & exactness verification on push
```

## Key Contributions

1. **Dual Monotonicity & `PHD-Index`**: Proves window-inclusion and start-time monotonicity for integral dense numbers (IDNs) $\bar{r}_u$, compressing $O(n \cdot t_{\max}^2)$ historical states into $O(m^* \cdot \bar{t}_D)$ space alongside a monotone Global Top-Layer Trigger Index ($\mathcal{GT}_k$) for parameter-free densest layer lookup ($R_{p^*}$).
2. **Three Exact Structural Pruning Theorems**:
   - **Base-Layer Identity**: $R_1(G) \equiv C_1(G)$ identically ($\mathcal{DT}_{t_s}(u)_1 = \mathcal{CT}_{t_s}(u)_1$), eliminating flow maintenance for $k = 1$ and restricting higher-layer sweeps to $C_2$.
   - **Temporal Sandwich Bounds**: $\mathcal{CT}_{t_s}(u)_k \le \mathcal{DT}_{t_s}(u)_k \le \mathcal{CT}_{t_s}(u)_{2k}$.
   - **External-Edge Start-Time Invariance & Reappearance Horizon Truncation**: Skips $51.3\%\text{--}66.9\%$ of start timestamps in $O(1)$ time and truncates active forward sweeps at edge reappearance horizons.
3. **`PHD-Construct*`**: Combines first-occurrence edge projection ($m \to m^*$), `Delete++` top-window tracking (at most $m^*$ expirations across all $t_s$), and zero-allocation incremental `Insert` sweeps.

## Summary of Real-World Results (SNAP Temporal Graphs)

| Dataset | $n$ | $m$ | $t_{\max}$ | `PHD*` Build | Skip (%) | `PHD` Size (vs Naive) | Query Speedup (`PHD-Densest` vs `Online-Flow++`) | $R_{p^*} > C_{k_{\max}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Email-Dept3` | 89 | 12,051 | 8,911 | 0.16 s | 53.5% | 1.81 MB | **51.1×** | 182/200 (91.0%) |
| `Email-Dept4` | 142 | 47,524 | 26,496 | 0.12 s | 63.3% | 1.53 MB | **111.3×** | 185/200 (92.5%) |
| `Email-Dept2` | 162 | 46,009 | 32,340 | 0.23 s | 58.1% | 2.34 MB | **92.4×** | 194/200 (97.0%) |
| `Email-Dept1` | 309 | 60,149 | 35,097 | 0.50 s | 63.8% | 2.55 MB | **176.0×** | 190/200 (95.0%) |
| `CollegeMsg` | 1,899 | 59,795 | 58,911 | 76.93 s | 66.9% | 40.42 MB (vs 12.0 TB) | **21.3×** | 144/200 (72.0%) |
| `Email-Eu-Core` | 986 | 327,333 | 207,880 | 147.96 s | 51.3% | 90.92 MB (vs 77.5 TB) | **62.3×** | 194/200 (97.0%) |

## Reproducing Experiments & Paper

### 1. Compile & Verify Exactness
```bash
cd research_prototype
g++ -O3 -std=c++17 test_star.cpp -o test_star
./test_star data/email_dept3.txt
```

### 2. Run Full Benchmark Suite
```bash
g++ -O3 -std=c++17 run_all_experiments.cpp -o run_all_experiments
./run_all_experiments Email-Dept3 data/email_dept3.txt results/email_dept3.json 1 1
./run_all_experiments Email-Dept4 data/email_dept4.txt results/email_dept4.json 1 1
./run_all_experiments Email-Dept2 data/email_dept2.txt results/email_dept2.json 1 1
./run_all_experiments Email-Dept1 data/email_dept1.txt results/email_dept1.json 1 1
./run_all_experiments CollegeMsg data/college_msg.txt results/college_msg.json 0 1
./run_all_experiments Email-Eu-Core data/email_eu_core.txt results/email_eu_core.json 0 1
```

### 3. Regenerate Figures & Compile Manuscript
```bash
python research_prototype/plot_paper_figures.py
cd paper
tectonic main.tex
```

## Primary References

- M. Yu, D. Wen, L. Qin, Y. Zhang, W. Zhang, and X. Lin, *On Querying Historical K-Cores*, PVLDB 14(11): 2033–2045, 2021.
- Y. Zhang, R.-H. Li, Q. Zhang, H. Qin, and G. Wang, *Efficient Algorithms for Density Decomposition on Large Static and Dynamic Graphs*, PVLDB 17(11): 2933–2945, 2024.
- Datasets sourced from the [Stanford Large Network Dataset Collection (SNAP)](https://snap.stanford.edu/data/).
