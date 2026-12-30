#pragma once
#include "phd_phc.hpp"

struct PHDInsertConfig {
    bool use_base_identity = true;   // R_1 == C_1 (skip k=1 & prune V \ C_2)
    bool use_first_occ = true;       // compress m_temp -> m* first occurrences
    bool use_ts_skip = true;         // Theorem E start-time invariance skip
    bool use_early_stop = true;      // Delete++-maintained top_idn early termination
};

// Dynamic decremental top-window [ts, t_max] state (called at most m* times total across all ts!)
struct TopWindowTracker {
    int n = 0, m_proj = 0;
    const vector<pair<int, int>> *proj_edges = nullptr;
    vector<int> mult, to, indeg, idn;
    vector<vector<int>> adj;
    vector<int> parent_eid, parent_node, status, dfn, low, st, active_nodes, q_buf;
    vector<char> vis_buf, in_P, on_st;

    void init(const TemporalGraph &tg) {
        n = tg.n; m_proj = tg.m_proj;
        proj_edges = &tg.proj_edges;
        mult.assign(m_proj, 0);
        for (int eid = 0; eid < m_proj; eid++) mult[eid] = (int)tg.edge_times[eid].size();

        // Solve initial [1, t_max] orientation + IDNs via incremental Insert!
        to.assign(m_proj, -1);
        indeg.assign(n, 0);
        idn.assign(n, 0);
        adj.assign(n, {});
        parent_eid.assign(n, -1); parent_node.assign(n, -1);
        status.assign(n, -1); dfn.assign(n, 0); low.assign(n, 0);
        vis_buf.assign(n, 0); in_P.assign(n, 0); on_st.assign(n, 0);
        q_buf.resize(n); st.reserve(n); active_nodes.reserve(n);

        for (int eid = 0; eid < m_proj; eid++) {
            if (mult[eid] > 0) insert_simple_edge(eid);
        }
    }

    void insert_simple_edge(int eid) {
        int u = (*proj_edges)[eid].first, v = (*proj_edges)[eid].second;
        if (idn[v] > idn[u]) swap(u, v);
        int r0 = idn[v];
        to[eid] = v;
        indeg[v]++;
        adj[u].push_back(eid);
        adj[v].push_back(eid);
        if (indeg[v] == r0) return;

        int qh = 0, qt = 0;
        vis_buf[v] = 1;
        q_buf[qt++] = v;
        int found_s = -1;
        while (qh < qt && found_s == -1) {
            int x = q_buf[qh++];
            for (int ae : adj[x]) {
                if (to[ae] != x) continue;
                int frm = ((*proj_edges)[ae].first == x) ? (*proj_edges)[ae].second : (*proj_edges)[ae].first;
                if (vis_buf[frm] || idn[frm] != r0) continue;
                vis_buf[frm] = 1;
                parent_eid[frm] = ae;
                parent_node[frm] = x;
                q_buf[qt++] = frm;
                if (indeg[frm] == r0 - 1) { found_s = frm; break; }
            }
        }
        if (found_s != -1) {
            int cur = found_s;
            while (cur != v) {
                int pe = parent_eid[cur], nxt = parent_node[cur];
                indeg[nxt]--;
                to[pe] = cur;
                indeg[cur]++;
                cur = nxt;
            }
            for (int i = 0; i < qt; i++) vis_buf[q_buf[i]] = 0;
        } else {
            for (int i = 0; i < qt; i++) {
                int w = q_buf[i];
                vis_buf[w] = 0;
                idn[w] = r0 + 1;
            }
        }
    }

    // Remove 1 temporal occurrence at ts-1; runs Delete++ ONLY when mult[eid] hits 0 (<= m* times total!)
    void expire_edge(int eid) {
        if (--mult[eid] > 0) return;
        int u = (*proj_edges)[eid].first, v = (*proj_edges)[eid].second;
        if (to[eid] == u) swap(u, v);
        int r0 = idn[v];

        if (indeg[v] == r0 - 1) {
            int qh = 0, qt = 0;
            vis_buf[v] = 1;
            q_buf[qt++] = v;
            int target = -1;
            while (qh < qt && target == -1) {
                int x = q_buf[qh++];
                for (int ae : adj[x]) {
                    if (to[ae] == -1 || to[ae] == x) continue;
                    int nxt = to[ae];
                    if (vis_buf[nxt]) continue;
                    vis_buf[nxt] = 1;
                    parent_eid[nxt] = ae;
                    parent_node[nxt] = x;
                    q_buf[qt++] = nxt;
                    if (indeg[nxt] == r0) { target = nxt; break; }
                }
            }
            assert(target != -1);
            int cur = target;
            while (cur != v) {
                int pe = parent_eid[cur], prv = parent_node[cur];
                indeg[to[pe]]--;
                to[pe] = prv;
                indeg[prv]++;
                cur = prv;
            }
            for (int i = 0; i < qt; i++) vis_buf[q_buf[i]] = 0;
        }

        vector<int> P;
        {
            int qh = 0, qt = 0;
            in_P[v] = 1; q_buf[qt++] = v;
            while (qh < qt) {
                int x = q_buf[qh++];
                P.push_back(x);
                for (int ae : adj[x]) {
                    if (to[ae] != x) continue;
                    int frm = ((*proj_edges)[ae].first == x) ? (*proj_edges)[ae].second : (*proj_edges)[ae].first;
                    if (idn[frm] == r0 && !in_P[frm]) { in_P[frm] = 1; q_buf[qt++] = frm; }
                }
            }
        }
        to[eid] = -1;
        indeg[v]--;

        vector<int> st_touch;
        for (int w : P) if (indeg[w] == r0) { status[w] = 1; st_touch.push_back(w); }
        int timer = 0;
        auto tarjan = [&](auto &self, int x) -> void {
            dfn[x] = low[x] = ++timer;
            st.push_back(x); on_st[x] = 1; active_nodes.push_back(x);
            for (int ae : adj[x]) {
                if (to[ae] == -1 || to[ae] == x) continue;
                int y = to[ae];
                if (idn[y] != r0 || status[y] != -1) continue;
                if (!dfn[y]) { self(self, y); low[x] = min(low[x], low[y]); }
                else if (on_st[y]) low[x] = min(low[x], dfn[y]);
            }
            if (low[x] == dfn[x]) {
                vector<int> scc;
                while (true) {
                    int y = st.back(); st.pop_back(); on_st[y] = 0; scc.push_back(y);
                    if (y == x) break;
                }
                bool ok = false;
                for (int nd : scc) {
                    if (indeg[nd] == r0) { ok = true; break; }
                    for (int ae : adj[nd]) {
                        if (to[ae] != -1 && to[ae] != nd && idn[to[ae]] == r0 && status[to[ae]] == 1) { ok = true; break; }
                    }
                    if (ok) break;
                }
                int res = ok ? 1 : 0;
                for (int nd : scc) { status[nd] = res; st_touch.push_back(nd); }
            }
        };
        for (int s : P) {
            if (indeg[s] == r0 - 1 && status[s] == -1) {
                active_nodes.clear();
                tarjan(tarjan, s);
                for (int nd : active_nodes) dfn[nd] = low[nd] = 0;
                timer = 0;
            }
        }
        for (int s : P) { if (status[s] == 0) idn[s] = r0 - 1; in_P[s] = 0; }
        for (int w : st_touch) status[w] = -1;
    }
};
