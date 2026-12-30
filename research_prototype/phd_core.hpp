#pragma once
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

struct RawTempEdge { int u, v; long long t; };

struct TemporalGraph {
    int n = 0, m_temp = 0, m_proj = 0, t_max = 0;
    vector<vector<int>> t_edge_ids;          // 1..t_max -> proj_edge_ids
    vector<pair<int, int>> proj_edges;       // eid -> (u, v)
    vector<vector<int>> edge_times;          // eid -> sorted timestamps
    vector<vector<pair<int, int>>> nbr;      // u -> chronological (v, t)
    vector<vector<pair<int, int>>> proj_adj; // u -> (v, eid)

    void load(const string &path, double edge_ratio = 1.0) {
        ifstream ifs(path);
        if (!ifs) { cerr << "Cannot open " << path << "\n"; exit(1); }
        vector<RawTempEdge> raw;
        long long t; int u, v;
        while (ifs >> u >> v >> t) {
            if (u == v) continue;
            if (u > v) swap(u, v);
            raw.push_back({u, v, t});
        }
        stable_sort(raw.begin(), raw.end(), [](const RawTempEdge &a, const RawTempEdge &b) {
            return a.t < b.t;
        });
        if (edge_ratio < 0.9999) {
            size_t keep = max<size_t>(1, (size_t)(raw.size() * edge_ratio));
            raw.resize(min(keep, raw.size()));
        }
        unordered_map<int, int> vmap;
        for (auto &e : raw) {
            if (!vmap.count(e.u)) { int id = (int)vmap.size(); vmap[e.u] = id; }
            if (!vmap.count(e.v)) { int id = (int)vmap.size(); vmap[e.v] = id; }
            e.u = vmap[e.u]; e.v = vmap[e.v];
            if (e.u > e.v) swap(e.u, e.v);
        }
        n = (int)vmap.size();
        t_max = 0;
        long long last_t = -1;
        bool first = true;
        vector<tuple<int, int, int>> comp;
        comp.reserve(raw.size());
        for (auto &e : raw) {
            if (first || e.t != last_t) { ++t_max; last_t = e.t; first = false; }
            comp.emplace_back(e.u, e.v, t_max);
        }
        t_edge_ids.assign(t_max + 1, {});
        nbr.assign(n, {});
        proj_adj.assign(n, {});
        map<pair<int, int>, int> e2id;
        int prev_t = -1;
        set<pair<int, int>> seen_at_t;
        for (auto &[eu, ev, ct] : comp) {
            if (ct != prev_t) { seen_at_t.clear(); prev_t = ct; }
            if (!seen_at_t.insert({eu, ev}).second) continue;
            m_temp++;
            int eid;
            auto it = e2id.find({eu, ev});
            if (it == e2id.end()) {
                eid = (int)proj_edges.size();
                e2id[{eu, ev}] = eid;
                proj_edges.push_back({eu, ev});
                edge_times.emplace_back();
                proj_adj[eu].push_back({ev, eid});
                proj_adj[ev].push_back({eu, eid});
            } else eid = it->second;
            edge_times[eid].push_back(ct);
            t_edge_ids[ct].push_back(eid);
            nbr[eu].push_back({ev, ct});
            nbr[ev].push_back({eu, ct});
        }
        m_proj = (int)proj_edges.size();
    }

    inline bool edge_in_window(int eid, int ts, int te) const {
        if (ts > te) return false;
        const auto &v = edge_times[eid];
        auto it = lower_bound(v.begin(), v.end(), ts);
        return it != v.end() && *it <= te;
    }

    inline int last_occurrence_le(int eid, int te) const {
        const auto &v = edge_times[eid];
        auto it = upper_bound(v.begin(), v.end(), te);
        if (it == v.begin()) return -1;
        return *(--it);
    }
};

inline vector<int> compute_core_numbers(int n, const vector<pair<int, int>> &edges) {
    vector<vector<int>> adj(n);
    vector<int> deg(n, 0);
    int max_d = 0;
    for (auto &[u, v] : edges) {
        adj[u].push_back(v); adj[v].push_back(u);
        max_d = max({max_d, ++deg[u], ++deg[v]});
    }
    vector<vector<int>> bins(max_d + 1);
    for (int i = 0; i < n; i++) bins[deg[i]].push_back(i);
    vector<size_t> head(max_d + 1, 0);
    vector<int> core(n, 0);
    vector<char> rem(n, 0);
    int d = 0, cur_k = 0;
    while (d <= max_d) {
        if (head[d] >= bins[d].size()) { d++; continue; }
        int u = bins[d][head[d]++];
        if (rem[u] || deg[u] != d) continue;
        rem[u] = 1;
        cur_k = max(cur_k, d);
        core[u] = cur_k;
        int rew = d;
        for (int v : adj[u]) {
            if (!rem[v]) {
                deg[v]--;
                bins[deg[v]].push_back(v);
                rew = min(rew, deg[v]);
            }
        }
        d = rew;
    }
    return core;
}

// Single-layer GetLayer(k) solver on a localized induced subgraph (0..sub_n-1)
inline vector<char> solve_layer_rk(int sub_n, const vector<pair<int, int>> &sub_edges, int k) {
    int m = (int)sub_edges.size();
    vector<char> in_rk(sub_n, 0);
    if (sub_n == 0 || m == 0) return in_rk;
    vector<vector<int>> adj(sub_n);
    vector<int> deg(sub_n, 0);
    int max_d = 0;
    for (int i = 0; i < m; i++) {
        int u = sub_edges[i].first, v = sub_edges[i].second;
        adj[u].push_back(i); adj[v].push_back(i);
        max_d = max({max_d, ++deg[u], ++deg[v]});
    }
    // 2-approx degeneracy warm-start orientation
    vector<int> to(m, 0), indeg(sub_n, 0);
    vector<vector<int>> bins(max_d + 1);
    for (int i = 0; i < sub_n; i++) bins[deg[i]].push_back(i);
    vector<size_t> head(max_d + 1, 0);
    vector<char> peeled(sub_n, 0);
    int d = 0;
    while (d <= max_d) {
        if (head[d] >= bins[d].size()) { d++; continue; }
        int u = bins[d][head[d]++];
        if (peeled[u] || deg[u] != d) continue;
        peeled[u] = 1;
        int rew = d;
        for (int eid : adj[u]) {
            int v = (sub_edges[eid].first == u) ? sub_edges[eid].second : sub_edges[eid].first;
            if (!peeled[v]) {
                to[eid] = u;
                deg[v]--;
                bins[deg[v]].push_back(v);
                rew = min(rew, deg[v]);
            }
        }
        d = rew;
    }
    for (int i = 0; i < m; i++) indeg[to[i]]++;

    int target_d = k - 1;
    vector<int> dist(sub_n, -1), cur(sub_n, 0);
    while (true) {
        fill(dist.begin(), dist.end(), -1);
        queue<int> q;
        vector<int> high;
        bool found_L = false;
        for (int u = 0; u < sub_n; u++) {
            if (indeg[u] > target_d) { dist[u] = 0; q.push(u); high.push_back(u); }
        }
        while (!q.empty()) {
            int x = q.front(); q.pop();
            for (int eid : adj[x]) {
                if (to[eid] != x) continue;
                int frm = (sub_edges[eid].first == x) ? sub_edges[eid].second : sub_edges[eid].first;
                if (dist[frm] != -1) continue;
                dist[frm] = dist[x] + 1;
                if (indeg[frm] < target_d) found_L = true;
                q.push(frm);
            }
        }
        if (!found_L) break;
        fill(cur.begin(), cur.end(), 0);
        auto dfs = [&](auto &self, int x, int peid) -> bool {
            if (peid != -1 && indeg[x] < target_d) {
                indeg[to[peid]]--; indeg[x]++; to[peid] = x;
                return true;
            }
            for (int &ci = cur[x]; ci < (int)adj[x].size(); ci++) {
                int eid = adj[x][ci];
                if (to[eid] != x) continue;
                int frm = (sub_edges[eid].first == x) ? sub_edges[eid].second : sub_edges[eid].first;
                if (dist[frm] != dist[x] + 1) continue;
                if (self(self, frm, eid)) {
                    if (peid == -1) {
                        if (indeg[x] == target_d) return true;
                        continue;
                    }
                    indeg[to[peid]]--; indeg[x]++; to[peid] = x;
                    return true;
                }
            }
            return false;
        };
        for (int h : high) if (indeg[h] > target_d) dfs(dfs, h, -1);
    }
    queue<int> q;
    for (int u = 0; u < sub_n; u++) {
        if (indeg[u] > target_d) { in_rk[u] = 1; q.push(u); }
    }
    while (!q.empty()) {
        int x = q.front(); q.pop();
        for (int eid : adj[x]) {
            if (to[eid] != x) continue;
            int frm = (sub_edges[eid].first == x) ? sub_edges[eid].second : sub_edges[eid].first;
            if (!in_rk[frm]) { in_rk[frm] = 1; q.push(frm); }
        }
    }
    return in_rk;
}
