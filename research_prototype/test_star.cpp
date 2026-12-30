#include "phd_insert_star.hpp"
#include <random>

int main(int argc, char **argv) {
    string path = (argc >= 2) ? argv[1] : "data/email_dept3.txt";
    TemporalGraph tg;
    tg.load(path);
    cout << "Loaded " << path << ": n=" << tg.n << ", m=" << tg.m_temp
         << ", m*=" << tg.m_proj << ", t_max=" << tg.t_max << "\n";

    auto t0 = chrono::high_resolution_clock::now();
    PHCIndexStar phc;
    phc.build(tg);
    auto t1 = chrono::high_resolution_clock::now();
    double phc_ms = chrono::duration<double, milli>(t1 - t0).count();
    cout << "[PHC*] k_max=" << phc.k_max << ", entries=" << phc.index_entries
         << ", time=" << phc_ms << " ms\n";

    t0 = chrono::high_resolution_clock::now();
    PHDInsertStar phd;
    phd.build(tg, phc);
    t1 = chrono::high_resolution_clock::now();
    double phd_ms = chrono::duration<double, milli>(t1 - t0).count();
    cout << "[PHD-Insert*] p_max=" << phd.p_max << ", entries=" << phd.index_entries
         << ", sweeps=" << phd.active_sweeps
         << ", skip_ts=" << phd.skipped_ts_invariance
         << ", inserts=" << phd.insert_calls
         << ", time=" << phd_ms << " ms\n";

    mt19937 rng(123);
    for (int q = 0; q < 100; q++) {
        int a = rng() % tg.t_max + 1, b = rng() % tg.t_max + 1;
        int ts = min(a, b), te = max(a, b);
        vector<pair<int, int>> snap;
        for (int eid = 0; eid < tg.m_proj; eid++) {
            if (tg.edge_in_window(eid, ts, te)) snap.push_back(tg.proj_edges[eid]);
        }
        vector<int> idns = solve_flowpp_all(tg.n, snap);
        int max_r = 0;
        for (int r : idns) max_r = max(max_r, r);
        for (int k = 1; k <= phd.p_max; k++) {
            vector<int> exp_r;
            for (int u = 0; u < tg.n; u++) if (idns[u] >= k) exp_r.push_back(u);
            auto got_r = phd.query_layer(ts, te, k);
            if (exp_r != got_r) {
                cerr << "PHD MISMATCH k=" << k << " [" << ts << "," << te << "] exp=" << exp_r.size() << " got=" << got_r.size() << "\n";
                return 3;
            }
        }
        auto [p_star, r_star] = phd.query_densest(ts, te);
        assert(p_star == max_r);
    }
    cout << "ALL 100 RANDOM WINDOWS VERIFIED 100% EXACT!\n\n";
    return 0;
}
