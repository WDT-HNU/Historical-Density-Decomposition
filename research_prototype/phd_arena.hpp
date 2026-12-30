#pragma once
#include "phd_core.hpp"

// Zero-allocation scratch arena for single-layer GetLayer(k) & Minimal Egalitarian Certificate
struct FlatFlowArena {
    int max_n = 0, max_m = 0;
    vector<int> K_verts, sub_u, sub_v, sub_orig_eid, to, indeg, deg;
    vector<int> adj_head, adj_to_eid, adj_nxt;
    vector<int> bin_head, bin_nxt, bin_prv, pos_in_bin;
    vector<char> peeled, in_rk, vis;
    vector<int> dist, cur, q_buf, high;

    void init(int n_cap, int m_cap) {
        max_n = n_cap; max_m = max(1, m_cap);
        K_verts.reserve(max_n);
        sub_u.reserve(max_m); sub_v.reserve(max_m); sub_orig_eid.reserve(max_m);
        to.resize(max_m);
        indeg.resize(max_n); deg.resize(max_n);
        adj_head.assign(max_n, -1);
        adj_to_eid.resize(2 * max_m); adj_nxt.resize(2 * max_m);
        bin_head.assign(max_n + 2, -1);
        bin_nxt.resize(max_n); bin_prv.resize(max_n);
        peeled.assign(max_n, 0); in_rk.assign(max_n, 0); vis.assign(max_n, 0);
        dist.resize(max_n); cur.resize(max_n);
        q_buf.resize(max_n); high.reserve(max_n);
    }

    // Solve R_k on sub_n vertices (0..sub_n-1) and m edges in sub_u/sub_v[0..m-1]
    void solve_rk(int sub_n, int m, int k) {
        if (2 * m > (int)adj_to_eid.size()) {
            adj_to_eid.resize(2 * m); adj_nxt.resize(2 * m); to.resize(m);
        }
        for (int i = 0; i < sub_n; i++) {
            adj_head[i] = -1; deg[i] = 0; indeg[i] = 0; peeled[i] = 0; in_rk[i] = 0;
        }
        int ptr = 0, max_d = 0;
        for (int e = 0; e < m; e++) {
            int u = sub_u[e], v = sub_v[e];
            adj_to_eid[ptr] = e; adj_nxt[ptr] = adj_head[u]; adj_head[u] = ptr++;
            adj_to_eid[ptr] = e; adj_nxt[ptr] = adj_head[v]; adj_head[v] = ptr++;
            max_d = max({max_d, ++deg[u], ++deg[v]});
        }
        if (sub_n == 0 || m == 0) return;

        // O(sub_n + m) doubly-linked bucket list for 2-approx orientation
        for (int d = 0; d <= max_d; d++) bin_head[d] = -1;
        auto bin_push = [&](int d, int u) {
            bin_prv[u] = -1;
            bin_nxt[u] = bin_head[d];
            if (bin_head[d] != -1) bin_prv[bin_head[d]] = u;
            bin_head[d] = u;
        };
        auto bin_rem = [&](int d, int u) {
            int p = bin_prv[u], nx = bin_nxt[u];
            if (p != -1) bin_nxt[p] = nx; else bin_head[d] = nx;
            if (nx != -1) bin_prv[nx] = p;
        };
        for (int i = 0; i < sub_n; i++) bin_push(deg[i], i);
        int d = 0;
        while (d <= max_d) {
            int u = bin_head[d];
            if (u == -1) { d++; continue; }
            bin_rem(d, u);
            peeled[u] = 1;
            int rew = d;
            for (int it = adj_head[u]; it != -1; it = adj_nxt[it]) {
                int e = adj_to_eid[it];
                int v = (sub_u[e] == u) ? sub_v[e] : sub_u[e];
                if (!peeled[v]) {
                    to[e] = u;
                    bin_rem(deg[v], v);
                    deg[v]--;
                    bin_push(deg[v], v);
                    if (deg[v] < rew) rew = deg[v];
                }
            }
            d = rew;
        }
        for (int e = 0; e < m; e++) indeg[to[e]]++;

        int td = k - 1;
        while (true) {
            high.clear();
            int qh = 0, qt = 0;
            bool fL = false;
            for (int i = 0; i < sub_n; i++) {
                if (indeg[i] > td) { dist[i] = 0; q_buf[qt++] = i; high.push_back(i); }
                else dist[i] = -1;
            }
            while (qh < qt) {
                int x = q_buf[qh++];
                for (int it = adj_head[x]; it != -1; it = adj_nxt[it]) {
                    int e = adj_to_eid[it];
                    if (to[e] != x) continue;
                    int frm = (sub_u[e] == x) ? sub_v[e] : sub_u[e];
                    if (dist[frm] != -1) continue;
                    dist[frm] = dist[x] + 1;
                    if (indeg[frm] < td) fL = true;
                    q_buf[qt++] = frm;
                }
            }
            if (!fL) break;
            for (int i = 0; i < sub_n; i++) cur[i] = adj_head[i];
            auto dfs = [&](auto &self, int x, int pe) -> bool {
                if (pe != -1 && indeg[x] < td) {
                    indeg[to[pe]]--; indeg[x]++; to[pe] = x;
                    return true;
                }
                for (int &it = cur[x]; it != -1; it = adj_nxt[it]) {
                    int e = adj_to_eid[it];
                    if (to[e] != x) continue;
                    int frm = (sub_u[e] == x) ? sub_v[e] : sub_u[e];
                    if (dist[frm] != dist[x] + 1) continue;
                    if (self(self, frm, e)) {
                        if (pe == -1) {
                            if (indeg[x] == td) return true;
                            continue;
                        }
                        indeg[to[pe]]--; indeg[x]++; to[pe] = x;
                        return true;
                    }
                }
                return false;
            };
            for (int h : high) if (indeg[h] > td) dfs(dfs, h, -1);
        }

        int qh = 0, qt = 0;
        for (int i = 0; i < sub_n; i++) {
            if (indeg[i] > td) { in_rk[i] = 1; q_buf[qt++] = i; }
        }
        while (qh < qt) {
            int x = q_buf[qh++];
            for (int it = adj_head[x]; it != -1; it = adj_nxt[it]) {
                int e = adj_to_eid[it];
                if (to[e] != x) continue;
                int frm = (sub_u[e] == x) ? sub_v[e] : sub_u[e];
                if (!in_rk[frm]) { in_rk[frm] = 1; q_buf[qt++] = frm; }
            }
        }
    }
};
