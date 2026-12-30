#include "phd_arena.hpp"
#include "phd_insert_star.hpp"
#include <iomanip>
#include <random>

struct OnlineEval {
    static vector<int> get_snapshot_eids(const TemporalGraph &tg, int ts, int te) {
        vector<int> eids;
        for (int eid = 0; eid < tg.m_proj; eid++) {
            if (tg.edge_in_window(eid, ts, te)) eids.push_back(eid);
        }
        return eids;
    }

    // Extract snapshot edges directly by scanning temporal range [ts, te] (as in PVLDB 2021 Online-Query)
    static void extract_snapshot_fast(const TemporalGraph &tg, int ts, int te,
                                      vector<char> &seen, vector<int> &touched_eids,
                                      vector<pair<int, int>> &snap_edges) {
        snap_edges.clear();
        touched_eids.clear();
        for (int t = ts; t <= te; t++) {
            for (int eid : tg.t_edge_ids[t]) {
                if (!seen[eid]) {
                    seen[eid] = 1;
                    touched_eids.push_back(eid);
                    snap_edges.push_back(tg.proj_edges[eid]);
                }
            }
        }
        for (int eid : touched_eids) seen[eid] = 0;
    }

    // Strong baseline: peel k-core C_k first, then run single-layer max-flow GetLayer(k) only on C_k!
    static vector<int> online_core_flow_layer(int n, const vector<pair<int, int>> &snap_edges, int k, FlatFlowArena &arena, vector<int> &sub_id) {
        vector<int> cores = compute_core_numbers(n, snap_edges);
        arena.K_verts.clear();
        arena.sub_u.clear();
        arena.sub_v.clear();
        for (int u = 0; u < n; u++) {
            if (cores[u] >= k) {
                sub_id[u] = (int)arena.K_verts.size();
                arena.K_verts.push_back(u);
            }
        }
        int sub_n = (int)arena.K_verts.size();
        vector<int> res;
        if (sub_n == 0) return res;
        for (auto &[u, v] : snap_edges) {
            if (sub_id[u] != -1 && sub_id[v] != -1) {
                arena.sub_u.push_back(sub_id[u]);
                arena.sub_v.push_back(sub_id[v]);
            }
        }
        arena.solve_rk(sub_n, (int)arena.sub_u.size(), k);
        for (int i = 0; i < sub_n; i++) {
            if (arena.in_rk[i]) res.push_back(arena.K_verts[i]);
        }
        for (int u : arena.K_verts) sub_id[u] = -1;
        return res;
    }
};

double compute_induced_density(int n, const vector<pair<int, int>> &snap_edges, const vector<int> &verts, vector<char> &mark) {
    if (verts.empty()) return 0.0;
    for (int u : verts) mark[u] = 1;
    long long ec = 0;
    for (auto &[u, v] : snap_edges) {
        if (mark[u] && mark[v]) ec++;
    }
    for (int u : verts) mark[u] = 0;
    return (double)ec / (double)verts.size();
}

int main(int argc, char **argv) {
    if (argc < 4) {
        cerr << "Usage: run_all_experiments <name> <graph_path> <out_json> [do_ablation=0] [do_scale=0]\n";
        return 1;
    }
    string name = argv[1];
    string path = argv[2];
    string out_json = argv[3];
    bool do_ablation = (argc >= 5) ? (stoi(argv[4]) != 0) : false;
    bool do_scale = (argc >= 6) ? (stoi(argv[5]) != 0) : false;

    TemporalGraph tg;
    tg.load(path);

    auto t0 = chrono::high_resolution_clock::now();
    PHCIndexStar phc;
    phc.build(tg);
    auto t1 = chrono::high_resolution_clock::now();
    double phc_ms = chrono::duration<double, milli>(t1 - t0).count();

    t0 = chrono::high_resolution_clock::now();
    PHDInsertStar phd;
    phd.build(tg, phc);
    t1 = chrono::high_resolution_clock::now();
    double phd_ms = chrono::duration<double, milli>(t1 - t0).count();

    // Average t_bar_C and t_bar_D (for k >= 2, matching PVLDB 2021 Definition 4.8)
    long long sum_c = 0, cnt_c = 0, sum_d = 0, cnt_d = 0, gt_entries = 0;
    for (int u = 0; u < tg.n; u++) {
        for (size_t k = 2; k < phc.ct[u].size(); k++) { sum_c += (long long)phc.ct[u][k].size(); cnt_c++; }
        for (size_t k = 2; k < phd.dt[u].size(); k++) { sum_d += (long long)phd.dt[u][k].size(); cnt_d++; }
    }
    for (int k = 1; k <= phd.p_max; k++) gt_entries += (long long)phd.gt[k].size();
    double t_bar_c = cnt_c ? (double)sum_c / cnt_c : 0.0;
    double t_bar_d = cnt_d ? (double)sum_d / cnt_d : 0.0;

    double graph_mb = (double)tg.m_temp * 12.0 / (1024.0 * 1024.0);
    double phc_mb = (double)phc.index_entries * 8.0 / (1024.0 * 1024.0);
    double phd_mb = (double)(phd.index_entries + gt_entries) * 8.0 / (1024.0 * 1024.0);
    double hd_naive_mb = (double)tg.n * (double)tg.t_max * (double)(tg.t_max + 1) * 2.0 / (1024.0 * 1024.0); // 4 bytes * n * t_max*(t_max+1)/2

    // Query Evaluation
    mt19937 rng(2026);
    vector<char> seen_e(tg.m_proj, 0), mark_v(tg.n, 0);
    vector<int> touched_e, sub_id(tg.n, -1);
    vector<pair<int, int>> snap_edges;
    FlatFlowArena arena;
    arena.init(tg.n, tg.m_proj);

    auto eval_queries = [&](double win_ratio, double k_ratio, int num_q) {
        int wlen = max(1, (int)(tg.t_max * win_ratio));
        int qk = max(2, min(phd.p_max, (int)round(phd.p_max * k_ratio)));
        double t_flow = 0, t_cflow = 0, t_phd_l = 0, t_phd_d = 0;
        for (int i = 0; i < num_q; i++) {
            int max_ts = max(1, tg.t_max - wlen + 1);
            int ts = (rng() % max_ts) + 1;
            int te = min(tg.t_max, ts + wlen - 1);

            auto a0 = chrono::high_resolution_clock::now();
            OnlineEval::extract_snapshot_fast(tg, ts, te, seen_e, touched_e, snap_edges);
            auto idns = solve_flowpp_all(tg.n, snap_edges);
            auto a1 = chrono::high_resolution_clock::now();
            t_flow += chrono::duration<double, micro>(a1 - a0).count();

            a0 = chrono::high_resolution_clock::now();
            OnlineEval::extract_snapshot_fast(tg, ts, te, seen_e, touched_e, snap_edges);
            auto cf_res = OnlineEval::online_core_flow_layer(tg.n, snap_edges, qk, arena, sub_id);
            a1 = chrono::high_resolution_clock::now();
            t_cflow += chrono::duration<double, micro>(a1 - a0).count();

            a0 = chrono::high_resolution_clock::now();
            auto pl_res = phd.query_layer(ts, te, qk);
            a1 = chrono::high_resolution_clock::now();
            t_phd_l += chrono::duration<double, micro>(a1 - a0).count();

            a0 = chrono::high_resolution_clock::now();
            auto pd_res = phd.query_densest(ts, te);
            a1 = chrono::high_resolution_clock::now();
            t_phd_d += chrono::duration<double, micro>(a1 - a0).count();

            // Spot-verify exactness on first 25 queries
            if (i < 25) {
                assert(cf_res == pl_res);
                int mr = 0; for (int r : idns) mr = max(mr, r);
                assert(pd_res.first == mr);
            }
        }
        return tuple<double, double, double, double>(t_flow / num_q, t_cflow / num_q, t_phd_l / num_q, t_phd_d / num_q);
    };

    auto [def_flow_us, def_cflow_us, def_phdl_us, def_phdd_us] = eval_queries(0.60, 0.60, 300);

    // Varying Window Size (5%, 10%, 20%, 40%, 60%, 80%)
    vector<double> win_ratios = {0.05, 0.10, 0.20, 0.40, 0.60, 0.80};
    vector<tuple<double, double, double, double>> win_curves;
    for (double wr : win_ratios) win_curves.push_back(eval_queries(wr, 0.60, 150));

    // Varying k (20%, 40%, 60%, 80%)
    vector<double> k_ratios = {0.20, 0.40, 0.60, 0.80};
    vector<tuple<double, double, double, double>> k_curves;
    for (double kr : k_ratios) k_curves.push_back(eval_queries(0.60, kr, 150));

    // Cohesive Subgraph Quality Evaluation across 200 random windows
    double sum_rho_rp = 0, sum_rho_ckmax = 0, sum_rho_rk = 0, sum_rho_ck = 0;
    int cnt_nonempty = 0, cnt_rp_denser = 0, cnt_matched = 0, cnt_rk_denser_eq = 0, cnt_rk_strict = 0;
    int mid_k = max(2, phd.p_max / 2);
    for (int i = 0; i < 200; i++) {
        int a = (rng() % tg.t_max) + 1, b = (rng() % tg.t_max) + 1;
        int ts = min(a, b), te = max(a, b);
        OnlineEval::extract_snapshot_fast(tg, ts, te, seen_e, touched_e, snap_edges);
        auto [p_star, rp_verts] = phd.query_densest(ts, te);
        if (p_star > 0) {
            vector<int> cores = compute_core_numbers(tg.n, snap_edges);
            int ck_top = 0; for (int c : cores) ck_top = max(ck_top, c);
            vector<int> ck_verts;
            for (int u = 0; u < tg.n; u++) if (cores[u] == ck_top) ck_verts.push_back(u);
            double d_rp = compute_induced_density(tg.n, snap_edges, rp_verts, mark_v);
            double d_ck = compute_induced_density(tg.n, snap_edges, ck_verts, mark_v);
            sum_rho_rp += d_rp; sum_rho_ckmax += d_ck;
            if (d_rp > d_ck + 1e-9) cnt_rp_denser++;
            cnt_nonempty++;

            auto rk_v = phd.query_layer(ts, te, mid_k);
            if (!rk_v.empty()) {
                vector<int> c_mid;
                for (int u = 0; u < tg.n; u++) if (cores[u] >= mid_k) c_mid.push_back(u);
                double drk = compute_induced_density(tg.n, snap_edges, rk_v, mark_v);
                double dcm = compute_induced_density(tg.n, snap_edges, c_mid, mark_v);
                sum_rho_rk += drk; sum_rho_ck += dcm;
                if (drk >= dcm - 1e-9) cnt_rk_denser_eq++;
                if (drk > dcm + 1e-9) cnt_rk_strict++;
                cnt_matched++;
            }
        }
    }

    // Optional Ablation
    double abl_no_skip_ms = -1, abl_no_early_ms = -1, abl_no_base_ms = -1;
    if (do_ablation) {
        { PHDInsertConfig c; c.use_ts_skip = false; PHDInsertStar p; auto s0 = chrono::high_resolution_clock::now(); p.build(tg, phc, c); auto s1 = chrono::high_resolution_clock::now(); abl_no_skip_ms = chrono::duration<double, milli>(s1 - s0).count(); assert(p.index_entries == phd.index_entries); }
        { PHDInsertConfig c; c.use_early_stop = false; PHDInsertStar p; auto s0 = chrono::high_resolution_clock::now(); p.build(tg, phc, c); auto s1 = chrono::high_resolution_clock::now(); abl_no_early_ms = chrono::duration<double, milli>(s1 - s0).count(); assert(p.index_entries == phd.index_entries); }
        { PHDInsertConfig c; c.use_base_identity = false; PHDInsertStar p; auto s0 = chrono::high_resolution_clock::now(); p.build(tg, phc, c); auto s1 = chrono::high_resolution_clock::now(); abl_no_base_ms = chrono::duration<double, milli>(s1 - s0).count(); }
    }

    // Optional Scalability (20%, 40%, 60%, 80%, 100%)
    vector<double> scale_ratios = {0.20, 0.40, 0.60, 0.80, 1.00};
    vector<tuple<double, double, double>> scale_pts; // (phc_ms, phd_ms, phd_mb)
    if (do_scale) {
        for (double sr : scale_ratios) {
            if (sr > 0.999) {
                scale_pts.push_back({phc_ms, phd_ms, phd_mb});
            } else {
                TemporalGraph stg; stg.load(path, sr);
                auto s0 = chrono::high_resolution_clock::now();
                PHCIndexStar sphc; sphc.build(stg);
                auto s1 = chrono::high_resolution_clock::now();
                PHDInsertStar sphd; sphd.build(stg, sphc);
                auto s2 = chrono::high_resolution_clock::now();
                long long sgt = 0; for (int k = 1; k <= sphd.p_max; k++) sgt += (long long)sphd.gt[k].size();
                scale_pts.push_back({
                    chrono::duration<double, milli>(s1 - s0).count(),
                    chrono::duration<double, milli>(s2 - s1).count(),
                    (double)(sphd.index_entries + sgt) * 8.0 / (1024.0 * 1024.0)
                });
            }
        }
    }

    // Write JSON
    ofstream ofs(out_json);
    ofs << fixed << setprecision(4);
    ofs << "{\n";
    ofs << "  \"dataset\": \"" << name << "\",\n";
    ofs << "  \"n\": " << tg.n << ", \"m_temp\": " << tg.m_temp << ", \"m_proj\": " << tg.m_proj << ", \"t_max\": " << tg.t_max << ",\n";
    ofs << "  \"k_max\": " << phc.k_max << ", \"p_max\": " << phd.p_max << ",\n";
    ofs << "  \"t_bar_c\": " << t_bar_c << ", \"t_bar_d\": " << t_bar_d << ",\n";
    ofs << "  \"graph_mb\": " << graph_mb << ", \"phc_mb\": " << phc_mb << ", \"phd_mb\": " << phd_mb << ", \"hd_naive_mb\": " << hd_naive_mb << ",\n";
    ofs << "  \"phc_entries\": " << phc.index_entries << ", \"phd_entries\": " << phd.index_entries << ", \"gt_entries\": " << gt_entries << ",\n";
    ofs << "  \"phc_build_ms\": " << phc_ms << ", \"phd_build_ms\": " << phd_ms << ",\n";
    ofs << "  \"active_sweeps\": " << phd.active_sweeps << ", \"skip_ts\": " << phd.skipped_ts_invariance
        << ", \"skip_pct\": " << (tg.t_max > 1 ? 100.0 * phd.skipped_ts_invariance / (tg.t_max - 1) : 0.0)
        << ", \"insert_calls\": " << phd.insert_calls << ",\n";
    ofs << "  \"query_default_us\": {\"online_flowpp\": " << def_flow_us << ", \"online_core_flowpp\": " << def_cflow_us
        << ", \"phd_layer\": " << def_phdl_us << ", \"phd_densest\": " << def_phdd_us << "},\n";
    ofs << "  \"win_curves_us\": [";
    for (size_t i = 0; i < win_curves.size(); i++) {
        auto [a, b, c, d] = win_curves[i];
        ofs << (i ? ", " : "") << "[" << a << ", " << b << ", " << c << ", " << d << "]";
    }
    ofs << "],\n";
    ofs << "  \"k_curves_us\": [";
    for (size_t i = 0; i < k_curves.size(); i++) {
        auto [a, b, c, d] = k_curves[i];
        ofs << (i ? ", " : "") << "[" << a << ", " << b << ", " << c << ", " << d << "]";
    }
    ofs << "],\n";
    ofs << "  \"quality\": {\"avg_rho_rp\": " << (cnt_nonempty ? sum_rho_rp / cnt_nonempty : 0.0)
        << ", \"avg_rho_ckmax\": " << (cnt_nonempty ? sum_rho_ckmax / cnt_nonempty : 0.0)
        << ", \"rp_denser_win\": " << cnt_rp_denser << ", \"total_win\": " << cnt_nonempty
        << ", \"matched_k\": " << mid_k
        << ", \"avg_rho_rk\": " << (cnt_matched ? sum_rho_rk / cnt_matched : 0.0)
        << ", \"avg_rho_ck\": " << (cnt_matched ? sum_rho_ck / cnt_matched : 0.0)
        << ", \"rk_strict_win\": " << cnt_rk_strict << ", \"matched_win\": " << cnt_matched << "},\n";
    ofs << "  \"ablation_ms\": {\"full\": " << phd_ms << ", \"no_ts_skip\": " << abl_no_skip_ms
        << ", \"no_early_stop\": " << abl_no_early_ms << ", \"no_base_c2\": " << abl_no_base_ms << "},\n";
    ofs << "  \"scalability\": [";
    for (size_t i = 0; i < scale_pts.size(); i++) {
        auto [pm, dm, mb] = scale_pts[i];
        ofs << (i ? ", " : "") << "{\"ratio\": " << scale_ratios[i] << ", \"phc_ms\": " << pm << ", \"phd_ms\": " << dm << ", \"phd_mb\": " << mb << "}";
    }
    ofs << "]\n}\n";
    ofs.close();
    cout << "DONE " << name << ": phc=" << phc_ms << "ms, phd=" << phd_ms << "ms, skip="
         << (tg.t_max > 1 ? 100.0 * phd.skipped_ts_invariance / (tg.t_max - 1) : 0.0)
         << "%, speedup_densest=" << (def_flow_us / max(1e-6, def_phdd_us)) << "x -> " << out_json << "\n";
    return 0;
}
