#pragma once
#include "phd_flowpp.hpp"

// Fast Exact PHC-Construct* (PVLDB 2021 Alg. 5 & 6 + O(m) k=1)
struct PHCIndexStar {
    int n = 0, t_max = 0, k_max = 0;
    vector<int> global_core;
    vector<vector<vector<pair<int, int>>>> ct; // ct[u][k] = sorted (ts, te)
    long long index_entries = 0;

    void build(const TemporalGraph &tg) {
        n = tg.n; t_max = tg.t_max;
        global_core = compute_core_numbers(n, tg.proj_edges);
        k_max = 0;
        for (int c : global_core) k_max = max(k_max, c);
        ct.assign(n, {});
        for (int u = 0; u < n; u++) ct[u].resize(global_core[u] + 1);

        // 1. Exact k = 1 in O(m_temp)
        for (int u = 0; u < n; u++) {
            if (global_core[u] < 1 || tg.nbr[u].empty()) continue;
            int prev_t = 0;
            for (auto &[v, t] : tg.nbr[u]) {
                if (t > prev_t) {
                    ct[u][1].push_back({prev_t + 1, t});
                    index_entries++;
                    prev_t = t;
                }
            }
            if (prev_t < t_max) {
                ct[u][1].push_back({prev_t + 1, t_max + 1});
                index_entries++;
            }
        }
        if (k_max < 2) return;

        // 2. Init CT_1(u)_k at ts = 1 via decremental sweep te = t_max .. 2
        vector<int> core = global_core;
        vector<unordered_map<int, int>> cd(n);
        for (int u = 0; u < n; u++) {
            for (auto &[v, t] : tg.nbr[u]) {
                if (core[v] >= core[u]) cd[u][v]++;
            }
        }
        queue<int> q;
        vector<char> in_q(n, 0), vis(n, 0);
        vector<int> cnt(k_max + 1, 0);
        vector<vector<int>> init_ct(n);
        for (int u = 0; u < n; u++) init_ct[u].assign(global_core[u] + 1, 1);

        for (int te = t_max; te >= 2; te--) {
            for (int eid : tg.t_edge_ids[te]) {
                int u = tg.proj_edges[eid].first, v = tg.proj_edges[eid].second;
                if (core[u] <= core[v]) {
                    auto it = cd[u].find(v);
                    if (it != cd[u].end() && --(it->second) == 0) {
                        cd[u].erase(it);
                        if ((int)cd[u].size() < core[u] && !in_q[u]) { q.push(u); in_q[u] = 1; }
                    }
                }
                if (core[v] <= core[u]) {
                    auto it = cd[v].find(u);
                    if (it != cd[v].end() && --(it->second) == 0) {
                        cd[v].erase(it);
                        if ((int)cd[v].size() < core[v] && !in_q[v]) { q.push(v); in_q[v] = 1; }
                    }
                }
            }
            while (!q.empty()) {
                int u = q.front(); q.pop(); in_q[u] = 0;
                int oc = core[u];
                fill(cnt.begin(), cnt.begin() + oc + 1, 0);
                vector<int> touched;
                for (auto &[v, t] : tg.nbr[u]) {
                    if (t >= te) break;
                    if (!vis[v]) { vis[v] = 1; touched.push_back(v); cnt[min(oc, core[v])]++; }
                }
                for (int v : touched) vis[v] = 0;
                int csum = 0, nc = 0;
                for (int k = oc; k >= 1; k--) {
                    csum += cnt[k];
                    if (csum >= k) { nc = k; break; }
                }
                core[u] = nc;
                cd[u].clear();
                for (auto &[v, t] : tg.nbr[u]) {
                    if (t >= te) break;
                    if (core[v] >= nc) cd[u][v]++;
                }
                touched.clear();
                for (auto &[v, t] : tg.nbr[u]) {
                    if (t >= te) break;
                    if (nc < core[v] && core[v] <= oc && !vis[v]) {
                        vis[v] = 1; touched.push_back(v);
                        cd[v].erase(u);
                        if (!in_q[v] && (int)cd[v].size() < core[v]) { q.push(v); in_q[v] = 1; }
                    }
                }
                for (int v : touched) vis[v] = 0;
                for (int k = oc; k > nc; k--) {
                    if (k >= 2) init_ct[u][k] = te;
                }
            }
        }
        for (int u = 0; u < n; u++) {
            for (int k = 2; k <= global_core[u]; k++) {
                ct[u][k].push_back({1, init_ct[u][k]});
                index_entries++;
            }
        }

        // 3. PHC-Construct* incremental LocalCT maintenance per k = 2 .. k_max
        vector<int> cur_ct(n), t_off(n);
        vector<unordered_map<int, int>> ctn(n);
        for (int k = 2; k <= k_max; k++) {
            for (int u = 0; u < n; u++) {
                t_off[u] = 0;
                ctn[u].clear();
                cur_ct[u] = (global_core[u] >= k) ? ct[u][k][0].second : (t_max + 1);
            }
            for (int u = 0; u < n; u++) {
                if (cur_ct[u] > t_max) continue;
                for (auto &[v, t] : tg.nbr[u]) {
                    if (t > cur_ct[u]) break;
                    if (cur_ct[v] <= cur_ct[u]) ctn[u][v]++;
                }
            }
            for (int ts = 2; ts <= t_max; ts++) {
                int t_del = ts - 1;
                for (int eid : tg.t_edge_ids[t_del]) {
                    int u = tg.proj_edges[eid].first, v = tg.proj_edges[eid].second;
                    if (cur_ct[u] <= t_max && cur_ct[v] <= cur_ct[u] && !in_q[u]) {
                        auto it = ctn[u].find(v);
                        if (it != ctn[u].end() && --(it->second) == 0) ctn[u].erase(it);
                        if ((int)ctn[u].size() < k) { q.push(u); in_q[u] = 1; }
                    }
                    if (cur_ct[v] <= t_max && cur_ct[u] <= cur_ct[v] && !in_q[v]) {
                        auto it = ctn[v].find(u);
                        if (it != ctn[v].end() && --(it->second) == 0) ctn[v].erase(it);
                        if ((int)ctn[v].size() < k) { q.push(v); in_q[v] = 1; }
                    }
                }
                while (!q.empty()) {
                    int u = q.front(); q.pop(); in_q[u] = 0;
                    int old_t = cur_ct[u];
                    ctn[u].clear();
                    vector<int> nbr_t, touched;
                    int ub = 0;
                    for (int i = t_off[u]; i < (int)tg.nbr[u].size(); i++) {
                        int t = tg.nbr[u][i].second;
                        if (t < ts) { t_off[u] = i + 1; continue; }
                        if ((int)nbr_t.size() >= k && t >= ub) break;
                        int v = tg.nbr[u][i].first;
                        if (cur_ct[v] > t_max || vis[v]) continue;
                        vis[v] = 1; touched.push_back(v);
                        int cand = max(t, cur_ct[v]);
                        nbr_t.push_back(cand);
                        if ((int)nbr_t.size() <= k) ub = max(ub, cand);
                    }
                    for (int v : touched) vis[v] = 0;
                    int new_t = t_max + 1;
                    if ((int)nbr_t.size() >= k) {
                        nth_element(nbr_t.begin(), nbr_t.begin() + k - 1, nbr_t.end());
                        new_t = nbr_t[k - 1];
                    }
                    cur_ct[u] = new_t;
                    if (ct[u][k].back().first == ts) {
                        ct[u][k].back().second = new_t;
                    } else {
                        ct[u][k].push_back({ts, new_t});
                        index_entries++;
                    }
                    for (int i = t_off[u]; i < (int)tg.nbr[u].size(); i++) {
                        int t = tg.nbr[u][i].second;
                        if (t > new_t) break;
                        int v = tg.nbr[u][i].first;
                        if (new_t <= t_max && cur_ct[v] <= new_t) ctn[u][v]++;
                        if (!in_q[v] && cur_ct[v] <= t_max && old_t <= cur_ct[v] && cur_ct[v] < new_t) {
                            ctn[v].erase(u);
                            if ((int)ctn[v].size() < k) { q.push(v); in_q[v] = 1; }
                        }
                    }
                }
            }
        }
    }

    inline int query_ct(int u, int k, int ts) const {
        if (k <= 0) return ts;
        if (k >= (int)ct[u].size() || ct[u][k].empty()) return t_max + 1;
        const auto &vec = ct[u][k];
        auto it = upper_bound(vec.begin(), vec.end(), make_pair(ts, t_max + 10));
        if (it == vec.begin()) return t_max + 1;
        return (--it)->second;
    }

    inline int next_jump_ts(int u, int k, int ts) const {
        if (k >= (int)ct[u].size() || ct[u][k].empty()) return t_max + 1;
        const auto &vec = ct[u][k];
        auto it = upper_bound(vec.begin(), vec.end(), make_pair(ts, t_max + 10));
        if (it == vec.end()) return t_max + 1;
        return it->first;
    }
};
