#pragma once
#include "phd_core.hpp"

// Full Flow++ solver returning IDN r_bar[u] for all vertices 0..n-1
inline vector<int> solve_flowpp_all(int n, const vector<pair<int, int>> &edges) {
    int m = (int)edges.size();
    vector<int> idn(n, 0);
    if (n == 0 || m == 0) return idn;
    vector<vector<int>> adj(n);
    vector<int> deg(n, 0);
    int max_d = 0;
    for (int i = 0; i < m; i++) {
        adj[edges[i].first].push_back(i);
        adj[edges[i].second].push_back(i);
        max_d = max({max_d, ++deg[edges[i].first], ++deg[edges[i].second]});
    }
    vector<int> to(m, 0), indeg(n, 0);
    vector<vector<int>> bins(max_d + 1);
    for (int i = 0; i < n; i++) bins[deg[i]].push_back(i);
    vector<size_t> head(max_d + 1, 0);
    vector<char> peeled(n, 0);
    int d = 0;
    while (d <= max_d) {
        if (head[d] >= bins[d].size()) { d++; continue; }
        int u = bins[d][head[d]++];
        if (peeled[u] || deg[u] != d) continue;
        peeled[u] = 1;
        int rew = d;
        for (int eid : adj[u]) {
            int v = (edges[eid].first == u) ? edges[eid].second : edges[eid].first;
            if (!peeled[v]) {
                to[eid] = u;
                deg[v]--;
                bins[deg[v]].push_back(v);
                rew = min(rew, deg[v]);
            }
        }
        d = rew;
    }
    int p_bar = 0;
    for (int i = 0; i < m; i++) p_bar = max(p_bar, ++indeg[to[i]]);

    vector<vector<int>> R(p_bar + 2);
    vector<char> found(p_bar + 2, 0);
    vector<int> ecnt(p_bar + 2, 0);
    vector<vector<char>> in_R(p_bar + 2, vector<char>(n, 0));
    R[0].resize(n); iota(R[0].begin(), R[0].end(), 0);
    fill(in_R[0].begin(), in_R[0].end(), 1);
    ecnt[0] = m; found[0] = 1; found[p_bar + 1] = 1;

    vector<int> dist(n, -1), cur(n, 0);
    auto get_layer = [&](int z) {
        if (found[z]) return;
        int xr = z + 1; while (!found[xr]) xr++;
        int yr = z - 1; while (!found[yr]) yr--;
        int td = z - 1;
        const auto &Y = R[yr];
        const auto &inX = in_R[xr], &inY = in_R[yr];
        while (true) {
            for (int u : Y) dist[u] = -1;
            queue<int> q; vector<int> high; bool fL = false;
            for (int u : Y) if (!inX[u] && indeg[u] > td) { dist[u] = 0; q.push(u); high.push_back(u); }
            while (!q.empty()) {
                int x = q.front(); q.pop();
                for (int eid : adj[x]) {
                    if (to[eid] != x) continue;
                    int frm = (edges[eid].first == x) ? edges[eid].second : edges[eid].first;
                    if (!inY[frm] || inX[frm] || dist[frm] != -1) continue;
                    dist[frm] = dist[x] + 1;
                    if (indeg[frm] < td) fL = true;
                    q.push(frm);
                }
            }
            if (!fL) break;
            for (int u : Y) cur[u] = 0;
            auto dfs = [&](auto &self, int x, int peid) -> bool {
                if (peid != -1 && indeg[x] < td) { indeg[to[peid]]--; indeg[x]++; to[peid] = x; return true; }
                for (int &ci = cur[x]; ci < (int)adj[x].size(); ci++) {
                    int eid = adj[x][ci];
                    if (to[eid] != x) continue;
                    int frm = (edges[eid].first == x) ? edges[eid].second : edges[eid].first;
                    if (!inY[frm] || inX[frm] || dist[frm] != dist[x] + 1) continue;
                    if (self(self, frm, eid)) {
                        if (peid == -1) { if (indeg[x] == td) return true; continue; }
                        indeg[to[peid]]--; indeg[x]++; to[peid] = x;
                        return true;
                    }
                }
                return false;
            };
            for (int h : high) if (indeg[h] > td) dfs(dfs, h, -1);
        }
        queue<int> q;
        for (int u : Y) if (!inX[u] && indeg[u] > td) { in_R[z][u] = 1; q.push(u); }
        while (!q.empty()) {
            int x = q.front(); q.pop();
            R[z].push_back(x); idn[x] = max(idn[x], z);
            for (int eid : adj[x]) {
                if (to[eid] != x) continue;
                int frm = (edges[eid].first == x) ? edges[eid].second : edges[eid].first;
                if (!inY[frm] || inX[frm] || in_R[z][frm]) continue;
                in_R[z][frm] = 1; q.push(frm);
            }
        }
        for (int u : R[xr]) { R[z].push_back(u); in_R[z][u] = 1; idn[u] = max(idn[u], z); }
        int ec = 0; for (int u : R[z]) ec += indeg[u];
        ecnt[z] = ec; found[z] = 1;
    };
    auto divide = [&](auto &self, int xr, int yr) -> void {
        if (xr - yr <= 1 || R[xr].size() == R[yr].size()) return;
        int xye = ecnt[yr] - ecnt[xr], l = yr, r = xr;
        while (r > l) {
            int mid = (l + r + 1) / 2;
            get_layer(mid);
            if (ecnt[yr] - ecnt[mid] < xye / 2) l = mid; else r = mid - 1;
        }
        if (l - yr >= 2 && R[yr].size() != R[l].size()) self(self, l, yr);
        if (l + 1 < xr) {
            get_layer(l + 1);
            if (xr - (l + 1) >= 2 && R[xr].size() != R[l + 1].size()) self(self, xr, l + 1);
        }
    };
    divide(divide, p_bar + 1, 0);
    for (int k = 1; k <= p_bar; k++) if (!found[k]) get_layer(k);
    return idn;
}
