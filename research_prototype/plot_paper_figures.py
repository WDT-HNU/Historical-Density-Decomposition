import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})

RES_DIR = r"e:\HNU\科研\关于时序图中某时间窗口内历史整数最密子图的问题\research_prototype\results"
OUT_DIR = r"e:\HNU\科研\关于时序图中某时间窗口内历史整数最密子图的问题\paper\figures"
os.makedirs(OUT_DIR, exist_ok=True)

ORDER = [
    ("email_dept3.json", "Dept3"),
    ("email_dept4.json", "Dept4"),
    ("email_dept2.json", "Dept2"),
    ("email_dept1.json", "Dept1"),
    ("college_msg.json", "CollegeMsg"),
    ("email_eu_core.json", "Email-Eu"),
]

data = []
labels = []
for fn, short_name in ORDER:
    p = os.path.join(RES_DIR, fn)
    if os.path.exists(p):
        with open(p, "r", encoding="utf-8") as f:
            d = json.load(f)
            data.append(d)
            labels.append(short_name)

print(f"Loaded {len(data)} dataset results: {labels}")

# Colors (colorblind-safe academic palette)
C_FLOW = "#4C72B0"
C_CFLOW = "#55A868"
C_PHDL = "#DD8452"
C_PHDD = "#C44E52"
C_GRAY = "#8C8C8C"

# -------------------------------------------------------------------------
# Fig 1: Overall Query Latency across all datasets (log scale, us)
# -------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.0, 3.0))
x = np.arange(len(data))
w = 0.20
v_flow = [d["query_default_us"]["online_flowpp"] for d in data]
v_cflow = [d["query_default_us"]["online_core_flowpp"] for d in data]
v_phdl = [d["query_default_us"]["phd_layer"] for d in data]
v_phdd = [d["query_default_us"]["phd_densest"] for d in data]

ax.bar(x - 1.5 * w, v_flow, w, label="Online-Flow++", color=C_FLOW, edgecolor="black", linewidth=0.5)
ax.bar(x - 0.5 * w, v_cflow, w, label="Online-CoreFlow++", color=C_CFLOW, edgecolor="black", linewidth=0.5)
ax.bar(x + 0.5 * w, v_phdl, w, label="PHD-Layer ($R_k$)", color=C_PHDL, edgecolor="black", linewidth=0.5)
ax.bar(x + 1.5 * w, v_phdd, w, label="PHD-Densest ($R_{p^*}$)", color=C_PHDD, edgecolor="black", linewidth=0.5)

ax.set_yscale("log")
ax.set_ylabel("Query Latency ($\\mu$s, log scale)")
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.legend(ncol=4, loc="upper left", frameon=True)
ax.set_ylim(bottom=0.8, top=max(v_flow) * 5.5)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig1_overall_query.pdf"))
fig.savefig(os.path.join(OUT_DIR, "fig1_overall_query.png"), dpi=300)
plt.close(fig)

# -------------------------------------------------------------------------
# Fig 2: Varying Window Size & Varying k on two largest datasets
# -------------------------------------------------------------------------
rep_indices = [len(data) - 2, len(data) - 1] if len(data) >= 2 else [0]
fig, axes = plt.subplots(1, 4, figsize=(11.5, 2.7))
win_x = ["5%", "10%", "20%", "40%", "60%", "80%"]
k_x = ["20%", "40%", "60%", "80%"]

for idx_pos, di in enumerate(rep_indices):
    d = data[di]
    nm = labels[di]
    wc = np.array(d["win_curves_us"])
    axw = axes[idx_pos * 2]
    axw.plot(win_x, wc[:, 0], "o-", color=C_FLOW, label="Online-Flow++", markersize=4.5)
    axw.plot(win_x, wc[:, 1], "s--", color=C_CFLOW, label="Online-CoreFlow++", markersize=4.5)
    axw.plot(win_x, wc[:, 2], "^-", color=C_PHDL, label="PHD-Layer", markersize=4.8)
    axw.plot(win_x, wc[:, 3], "D-", color=C_PHDD, label="PHD-Densest", markersize=4.5)
    axw.set_yscale("log")
    axw.set_title(f"({chr(97 + idx_pos*2)}) {nm}: Window Size")
    axw.set_xlabel("Window Span (% of $t_{\\max}$)")
    if idx_pos == 0:
        axw.set_ylabel("Query Time ($\\mu$s)")

    kc = np.array(d["k_curves_us"])
    axk = axes[idx_pos * 2 + 1]
    axk.plot(k_x, kc[:, 0], "o-", color=C_FLOW, label="Online-Flow++", markersize=4.5)
    axk.plot(k_x, kc[:, 1], "s--", color=C_CFLOW, label="Online-CoreFlow++", markersize=4.5)
    axk.plot(k_x, kc[:, 2], "^-", color=C_PHDL, label="PHD-Layer", markersize=4.8)
    axk.plot(k_x, kc[:, 3], "D-", color=C_PHDD, label="PHD-Densest", markersize=4.5)
    axk.set_yscale("log")
    axk.set_title(f"({chr(97 + idx_pos*2 + 1)}) {nm}: Threshold $k$")
    axk.set_xlabel("$k$ (% of $p_{\\max}$)")

handles, leg_labels = axes[0].get_legend_handles_labels()
fig.legend(handles, leg_labels, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.04), frameon=True)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(OUT_DIR, "fig2_varying_params.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT_DIR, "fig2_varying_params.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# -------------------------------------------------------------------------
# Fig 3: Ablation Study (Email-Dept1..4) & Index Construction Comparison
# -------------------------------------------------------------------------
abl_data = [d for d in data if d["ablation_ms"]["no_ts_skip"] > 0]
abl_labels = [labels[i] for i, d in enumerate(data) if d["ablation_ms"]["no_ts_skip"] > 0]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 2.9))
if abl_data:
    xa = np.arange(len(abl_data))
    wa = 0.25
    v_full = [d["ablation_ms"]["full"] for d in abl_data]
    v_noskip = [d["ablation_ms"]["no_ts_skip"] for d in abl_data]
    v_nobase = [d["ablation_ms"]["no_base_c2"] for d in abl_data]
    ax1.bar(xa - wa, v_noskip, wa, label="w/o TS-Skip & Horizon", color=C_FLOW, edgecolor="black", linewidth=0.5)
    ax1.bar(xa, v_nobase, wa, label="w/o $R_1\\equiv C_1$ & $C_2$-Prune", color=C_PHDL, edgecolor="black", linewidth=0.5)
    ax1.bar(xa + wa, v_full, wa, label="PHD-Construct* (Full)", color=C_PHDD, edgecolor="black", linewidth=0.5)
    ax1.set_yscale("log")
    ax1.set_xticks(xa)
    ax1.set_xticklabels(abl_labels)
    ax1.set_ylabel("Indexing Time (ms, log scale)")
    ax1.set_title("(a) Ablation of Pruning Mechanisms")
    ax1.legend(loc="upper left", frameon=True)

# Scalability on two largest datasets
ratios_pct = ["20%", "40%", "60%", "80%", "100%"]
markers = ["o-", "s-", "^-", "D-"]
cols = [C_PHDD, C_FLOW, C_CFLOW, C_PHDL]
for idx_pos, di in enumerate(rep_indices):
    d = data[di]
    if d["scalability"]:
        ys = [pt["phd_ms"] / 1000.0 for pt in d["scalability"]]
        ax2.plot(ratios_pct, ys, markers[idx_pos], color=cols[idx_pos], label=f"{labels[di]} (PHD*)", markersize=5)
        ys_c = [pt["phc_ms"] / 1000.0 for pt in d["scalability"]]
        ax2.plot(ratios_pct, ys_c, markers[idx_pos].replace("-", "--"), color=cols[idx_pos], alpha=0.65, label=f"{labels[di]} (PHC*)", markersize=4)
ax2.set_yscale("log")
ax2.set_xlabel("Temporal Edge Prefix Ratio")
ax2.set_ylabel("Indexing Time (s, log scale)")
ax2.set_title("(b) Indexing Scalability")
ax2.legend(loc="upper left", frameon=True, fontsize=8)

fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig3_ablation_scalability.pdf"))
fig.savefig(os.path.join(OUT_DIR, "fig3_ablation_scalability.png"), dpi=300)
plt.close(fig)

# -------------------------------------------------------------------------
# Fig 4: Space Overhead & Cohesive Subgraph Quality (R_p* vs C_kmax)
# -------------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 2.9))
x = np.arange(len(data))
ws = 0.25
ax1.bar(x - ws, [d["graph_mb"] for d in data], ws, label="Temporal Graph", color=C_GRAY, edgecolor="black", linewidth=0.5)
ax1.bar(x, [d["phc_mb"] for d in data], ws, label="PHC-Index ($k$-core)", color=C_CFLOW, edgecolor="black", linewidth=0.5)
ax1.bar(x + ws, [d["phd_mb"] for d in data], ws, label="PHD-Index (Ours)", color=C_PHDD, edgecolor="black", linewidth=0.5)
ax1.set_yscale("log")
ax1.set_xticks(x)
ax1.set_xticklabels(labels, rotation=15)
ax1.set_ylabel("Memory Footprint (MB, log scale)")
ax1.set_title("(a) Index Size vs. Graph Size")
ax1.legend(loc="upper left", frameon=True)

wq = 0.32
rho_rp = [d["quality"]["avg_rho_rp"] for d in data]
rho_ck = [d["quality"]["avg_rho_ckmax"] for d in data]
ax2.bar(x - wq / 2, rho_ck, wq, label="Top Historical $k$-Core ($C_{k_{\\max}}$)", color=C_FLOW, edgecolor="black", linewidth=0.5)
ax2.bar(x + wq / 2, rho_rp, wq, label="Historical Densest Layer ($R_{p^*}$)", color=C_PHDD, edgecolor="black", linewidth=0.5)
ax2.set_xticks(x)
ax2.set_xticklabels(labels, rotation=15)
ax2.set_ylabel("Average Subgraph Density $\\rho(S) = |E(S)|/|S|$")
ax2.set_title("(b) Cohesive Quality Across Historical Windows")
ax2.legend(loc="upper right", frameon=True, fontsize=8)

fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig4_space_quality.pdf"))
fig.savefig(os.path.join(OUT_DIR, "fig4_space_quality.png"), dpi=300)
plt.close(fig)

print("Generated all 4 multi-panel publication figures in:", OUT_DIR)
