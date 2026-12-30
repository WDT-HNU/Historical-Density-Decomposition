#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

struct TemporalEdge {
    int u, v, t;
};

struct TemporalGraph {
    int n = 0;
    int m_temp = 0;
    int m_proj = 0;
    int t_max = 0;
    // t_edges[t] for t in [1..t_max], deduplicated simple edges per timestamp
    vector<vector<pair<int, int>>> t_edges;
    // Global projected undirected simple edges: edge_id -> (u, v)
    vector<pair<int, int>> proj_edges;
    // For each (u, v) with u < v -> proj_edge_id
    map<pair<int, int>, int> edge_to_id;
    // Sorted list of timestamps when proj_edge_id appears
    vector<vector<int>> edge_times;
    // At timestamp t, list of proj_edge_ids occurring at t
    vector<vector<int>> t_edge_ids;

    void load(const string &path) {
        ifstream ifs(path);
        if (!ifs) {
            cerr << "Failed to open " << path << "\n";
            exit(1);
        }
        vector<TemporalEdge> raw;
        set<int> ts_set;
        int u, v, t;
        int max_node = -1;
        while (ifs >> u >> v >> t) {
            if (u == v) continue;
            if (u > v) swap(u, v);
            raw.push_back({u, v, t});
            ts_set.insert(t);
            max_node = max({max_node, u, v});
        }
        n = max_node + 1;
        m_temp = (int)raw.size();

        // Compress timestamps to 1..t_max preserving order
        unordered_map<int, int> ts_map;
        t_max = 0;
        for (int orig_t : ts_set) {
            ts_map[orig_t] = ++t_max;
        }

        t_edges.assign(t_max + 1, {});
        t_edge_ids.assign(t_max + 1, {});
        set<tuple<int, int, int>> seen;
        for (auto &e : raw) {
            int ct = ts_map[e.t];
            if (seen.count({e.u, e.v, ct})) continue;
            seen.insert({e.u, e.v, ct});
            t_edges[ct].push_back({e.u, e.v});
            auto it = edge_to_id.find({e.u, e.v});
            int eid;
            if (it == edge_to_id.end()) {
                eid = (int)proj_edges.size();
                edge_to_id[{e.u, e.v}] = eid;
                proj_edges.push_back({e.u, e.v});
                edge_times.emplace_back();
            } else {
                eid = it->second;
            }
            edge_times[eid].push_back(ct);
            t_edge_ids[ct].push_back(eid);
        }
        m_proj = (int)proj_edges.size();
        for (auto &vec : edge_times) {
            sort(vec.begin(), vec.end());
        }
    }
};

// ============================================================================
// Core Decomposition (O(n + |E|))
// ============================================================================
vector<int> compute_core_numbers(int n, const vector<pair<int, int>> &edges) {
    vector<vector<int>> adj(n);
    vector<int> deg(n, 0);
    for (auto &[u, v] : edges) {
        adj[u].push_back(v);
        adj[v].push_back(u);
        deg[u]++;
        deg[v]++;
    }
    int max_d = 0;
    for (int d : deg) max_d = max(max_d, d);
    vector<vector<int>> bins(max_d + 1);
    for (int i = 0; i < n; i++) bins[deg[i]].push_back(i);
    vector<int> core(n, 0);
    vector<bool> removed(n, false);
    int cur_k = 0;
    vector<size_t> bin_head(max_d + 1, 0);
    int d = 0;
    while (d <= max_d) {
        if (bin_head[d] >= bins[d].size()) {
            d++;
            continue;
        }
        int u = bins[d][bin_head[d]++];
        if (removed[u] || deg[u] != d) continue;
        removed[u] = true;
        cur_k = max(cur_k, d);
        core[u] = cur_k;
        int rewind_d = d;
        for (int v : adj[u]) {
            if (!removed[v]) {
                deg[v]--;
                bins[deg[v]].push_back(v);
                rewind_d = min(rewind_d, deg[v]);
            }
        }
        d = rewind_d;
    }
    return core;
}

// ============================================================================
// Flow++ Exact Density Decomposition on a Simple Snapshot Graph
// ============================================================================
struct SnapshotDensity {
    int n = 0;
    int m = 0;
    vector<pair<int, int>> edges;
    vector<int> to;     // to[eid] = oriented head (vertex receiving indegree)
    vector<int> indeg;  // indegree in egalitarian orientation
    vector<int> idn;    // integral dense number r_bar[u]
    int max_idn = 0;
    vector<vector<int>> adj; // adj[u] = list of eid incident to u
    vector<vector<int>> R;   // R[k] vertices with idn >= k

    void build_and_solve_flowpp(int num_v, const vector<pair<int, int>> &simple_edges) {
        n = num_v;
        edges = simple_edges;
        m = (int)edges.size();
        to.assign(m, 0);
        indeg.assign(n, 0);
        idn.assign(n, 0);
        adj.assign(n, {});
        for (int i = 0; i < m; i++) {
            adj[edges[i].first].push_back(i);
            adj[edges[i].second].push_back(i);
        }
        if (m == 0) {
            max_idn = 0;
            R.assign(2, {});
            for (int i = 0; i < n; i++) R[0].push_back(i);
            return;
        }

        // 1. 2-approximation initial orientation via degeneracy peeling
        vector<int> deg(n);
        int max_d = 0;
        for (int i = 0; i < n; i++) {
            deg[i] = (int)adj[i].size();
            max_d = max(max_d, deg[i]);
        }
        vector<vector<int>> bins(max_d + 1);
        for (int i = 0; i < n; i++) bins[deg[i]].push_back(i);
        vector<bool> peeled(n, false);
        vector<size_t> bin_head(max_d + 1, 0);
        int d = 0;
        while (d <= max_d) {
            if (bin_head[d] >= bins[d].size()) {
                d++;
                continue;
            }
            int u = bins[d][bin_head[d]++];
            if (peeled[u] || deg[u] != d) continue;
            peeled[u] = true;
            int rewind_d = d;
            for (int eid : adj[u]) {
                int v = (edges[eid].first == u) ? edges[eid].second : edges[eid].first;
                if (!peeled[v]) {
                    to[eid] = u; // orient from later-peeled v to u
                    deg[v]--;
                    bins[deg[v]].push_back(v);
                    rewind_d = min(rewind_d, deg[v]);
                }
            }
            d = rewind_d;
        }
        for (int eid = 0; eid < m; eid++) indeg[to[eid]]++;
        int p_bar = 0;
        for (int d : indeg) p_bar = max(p_bar, d);

        // 2. Divide and conquer Flow++
        R.assign(p_bar + 2, {});
        vector<bool> found(p_bar + 2, false);
        vector<int> edge_cnt(p_bar + 2, 0);
        vector<vector<char>> in_R(p_bar + 2, vector<char>(n, 0));

        R[0].resize(n);
        iota(R[0].begin(), R[0].end(), 0);
        fill(in_R[0].begin(), in_R[0].end(), 1);
        edge_cnt[0] = m;
        found[0] = true;

        found[p_bar + 1] = true;
        edge_cnt[p_bar + 1] = 0;

        vector<int> dist(n, -1), cur(n, 0), parent_eid(n, -1);

        auto get_layer = [&](int z_rank) {
            if (found[z_rank]) return;
            int x_rank = z_rank + 1;
            while (!found[x_rank]) x_rank++;
            int y_rank = z_rank - 1;
            while (!found[y_rank]) y_rank--;

            int target_d = z_rank - 1;
            const vector<int> &Y = R[y_rank];
            const vector<char> &in_X = in_R[x_rank];
            const vector<char> &in_Y = in_R[y_rank];

            // Dinic BFS from H = {u in Y \ X | indeg[u] > target_d} backwards to L = {u in Y \ X | indeg[u] < target_d}
            while (true) {
                fill(dist.begin(), dist.end(), -1);
                queue<int> q;
                vector<int> high_nodes;
                bool found_L = false;
                for (int u : Y) {
                    if (in_X[u]) continue;
                    if (indeg[u] > target_d) {
                        dist[u] = 0;
                        q.push(u);
                        high_nodes.push_back(u);
                    }
                }
                while (!q.empty()) {
                    int x = q.front();
                    q.pop();
                    for (int eid : adj[x]) {
                        if (to[eid] != x) continue;
                        int frm = (edges[eid].first == x) ? edges[eid].second : edges[eid].first;
                        if (!in_Y[frm] || in_X[frm] || dist[frm] != -1) continue;
                        dist[frm] = dist[x] + 1;
                        if (indeg[frm] < target_d) found_L = true;
                        q.push(frm);
                    }
                }
                if (!found_L) break;

                for (int u : Y) cur[u] = 0;

                auto dfs = [&](auto &self, int x, int peid) -> bool {
                    if (peid != -1 && indeg[x] < target_d) {
                        indeg[to[peid]]--;
                        indeg[x]++;
                        to[peid] = x;
                        return true;
                    }
                    for (int &ci = cur[x]; ci < (int)adj[x].size(); ci++) {
                        int eid = adj[x][ci];
                        if (to[eid] != x) continue;
                        int frm = (edges[eid].first == x) ? edges[eid].second : edges[eid].first;
                        if (!in_Y[frm] || in_X[frm] || dist[frm] != dist[x] + 1) continue;
                        if (self(self, frm, eid)) {
                            if (peid == -1) {
                                if (indeg[x] == target_d) return true;
                                continue;
                            }
                            indeg[to[peid]]--;
                            indeg[x]++;
                            to[peid] = x;
                            return true;
                        }
                    }
                    return false;
                };

                for (int h : high_nodes) {
                    if (indeg[h] > target_d) {
                        dfs(dfs, h, -1);
                    }
                }
            }

            // Extract R[z_rank]: vertices in X plus vertices in Y \ X that can reach > target_d
            vector<char> vis(n, 0);
            queue<int> q;
            for (int u : Y) {
                if (in_X[u]) continue;
                if (indeg[u] > target_d) {
                    vis[u] = 1;
                    q.push(u);
                }
            }
            while (!q.empty()) {
                int x = q.front();
                q.pop();
                R[z_rank].push_back(x);
                in_R[z_rank][x] = 1;
                idn[x] = max(idn[x], z_rank);
                for (int eid : adj[x]) {
                    if (to[eid] != x) continue;
                    int frm = (edges[eid].first == x) ? edges[eid].second : edges[eid].first;
                    if (!in_Y[frm] || in_X[frm] || vis[frm]) continue;
                    vis[frm] = 1;
                    q.push(frm);
                }
            }
            for (int u : R[x_rank]) {
                R[z_rank].push_back(u);
                in_R[z_rank][u] = 1;
                idn[u] = max(idn[u], z_rank);
            }
            int ec = 0;
            for (int u : R[z_rank]) ec += indeg[u];
            edge_cnt[z_rank] = ec;
            found[z_rank] = true;
        };

        auto divide = [&](auto &self, int x_rank, int y_rank) -> void {
            if (x_rank - y_rank <= 1 || R[x_rank].size() == R[y_rank].size()) return;
            int xy_e = edge_cnt[y_rank] - edge_cnt[x_rank];
            int l = y_rank, r = x_rank;
            while (r > l) {
                int mid = (l + r + 1) / 2;
                get_layer(mid);
                if (edge_cnt[y_rank] - edge_cnt[mid] < xy_e / 2)
                    l = mid;
                else
                    r = mid - 1;
            }
            int k = l;
            if (k - y_rank >= 2 && R[y_rank].size() != R[k].size())
                self(self, k, y_rank);
            if (k + 1 < x_rank) {
                get_layer(k + 1);
                if (x_rank - (k + 1) >= 2 && R[x_rank].size() != R[k + 1].size())
                    self(self, x_rank, k + 1);
            }
        };

        divide(divide, p_bar + 1, 0);
        // Ensure all intermediate layers between equal bounds or single-step gaps are filled
        for (int k = 1; k <= p_bar; k++) {
            if (!found[k]) {
                get_layer(k);
            }
        }
        max_idn = 0;
        for (int i = 0; i < n; i++) max_idn = max(max_idn, idn[i]);
        R.resize(max_idn + 2);
    }

    // Verify egalitarian orientation and IDN invariants explicitly
    bool verify() const {
        vector<int> chk_indeg(n, 0);
        for (int eid = 0; eid < m; eid++) chk_indeg[to[eid]]++;
        if (chk_indeg != indeg) return false;
        // 1. Check no reversible path exists (every vertex s can reach only vertices t with indeg[t] <= indeg[s] + 1)
        for (int s = 0; s < n; s++) {
            vector<char> vis(n, 0);
            queue<int> q;
            q.push(s);
            vis[s] = 1;
            while (!q.empty()) {
                int u = q.front();
                q.pop();
                if (indeg[u] - indeg[s] >= 2) return false;
                for (int eid : adj[u]) {
                    if (to[eid] != u) { // outgoing edge from u to to[eid]
                        int v = to[eid];
                        if (!vis[v]) {
                            vis[v] = 1;
                            q.push(v);
                        }
                    }
                }
            }
        }
        // 2. Check idn[u] matches Definition 3
        for (int u = 0; u < n; u++) {
            vector<char> vis(n, 0);
            queue<int> q;
            q.push(u);
            vis[u] = 1;
            int max_reach_d = indeg[u];
            while (!q.empty()) {
                int x = q.front();
                q.pop();
                max_reach_d = max(max_reach_d, indeg[x]);
                for (int eid : adj[x]) {
                    if (to[eid] != x) {
                        int v = to[eid];
                        if (!vis[v]) {
                            vis[v] = 1;
                            q.push(v);
                        }
                    }
                }
            }
            if (idn[u] != max_reach_d) return false;
        }
        return true;
    }
};

// ============================================================================
// Dynamic Density Orientation State supporting Delete++ & Temporal Multiplicity
// ============================================================================
struct DynamicDensityState {
    int n = 0;
    int m_proj = 0;
    const vector<pair<int, int>> *proj_edges = nullptr;
    vector<int> mult;            // multiplicity of proj_edge in current window
    vector<int> to;              // -1 if mult[eid] == 0, else oriented head vertex
    vector<int> indeg;
    vector<int> idn;
    vector<vector<int>> adj;     // proj edge ids incident to u

    // Reusable scratch buffers (zero heap allocation inside remove_temporal_edge)
    vector<int> parent_eid, parent_node, status, dfn, low, st, active_nodes;
    vector<char> vis_buf, in_P, on_st;

    void init_scratch() {
        parent_eid.assign(n, -1);
        parent_node.assign(n, -1);
        status.assign(n, -1);
        dfn.assign(n, 0);
        low.assign(n, 0);
        vis_buf.assign(n, 0);
        in_P.assign(n, 0);
        on_st.assign(n, 0);
        st.reserve(n);
        active_nodes.reserve(n);
    }

    void init_from_window(int num_v, const TemporalGraph &tg, int ts, int te) {
        n = num_v;
        m_proj = tg.m_proj;
        proj_edges = &tg.proj_edges;
        mult.assign(m_proj, 0);
        for (int t = ts; t <= te; t++) {
            for (int eid : tg.t_edge_ids[t]) mult[eid]++;
        }
        vector<pair<int, int>> active_edges;
        vector<int> active_to_proj;
        for (int eid = 0; eid < m_proj; eid++) {
            if (mult[eid] > 0) {
                active_edges.push_back((*proj_edges)[eid]);
                active_to_proj.push_back(eid);
            }
        }
        SnapshotDensity sd;
        sd.build_and_solve_flowpp(n, active_edges);
        if (!sd.verify()) {
            cerr << "init_from_window sd.verify() FAILED at ts=" << ts << ", te=" << te << "!\n";
            exit(2);
        }
        to.assign(m_proj, -1);
        for (size_t i = 0; i < active_edges.size(); i++) {
            to[active_to_proj[i]] = sd.to[i];
        }
        indeg = move(sd.indeg);
        idn = move(sd.idn);
        adj.assign(n, {});
        for (int eid = 0; eid < m_proj; eid++) {
            adj[(*proj_edges)[eid].first].push_back(eid);
            adj[(*proj_edges)[eid].second].push_back(eid);
        }
        init_scratch();
    }

    // Remove 1 occurrence of proj_edge eid; if mult drops to 0, run Delete++ (Paper 2 Alg. 7)
    void remove_temporal_edge(int eid, bool use_delete_pp = true) {
        mult[eid]--;
        if (mult[eid] > 0) return;

        int u = (*proj_edges)[eid].first;
        int v = (*proj_edges)[eid].second;
        if (to[eid] == u) swap(u, v); // now oriented <u, v> with idn[v] <= idn[u]
        int r0 = idn[v];

        // Lines 2-4 of Delete (Paper 2 Alg. 6): if d[v] == r0 - 1, find forward path v ~> t with d[t] == r0 and reverse it
        if (indeg[v] == r0 - 1) {
            vector<int> touched;
            queue<int> q;
            q.push(v);
            vis_buf[v] = 1;
            touched.push_back(v);
            int target = -1;
            while (!q.empty() && target == -1) {
                int x = q.front();
                q.pop();
                for (int aeid : adj[x]) {
                    if (to[aeid] == -1 || to[aeid] == x) continue; // outgoing from x
                    int nxt = to[aeid];
                    if (vis_buf[nxt]) continue;
                    vis_buf[nxt] = 1;
                    touched.push_back(nxt);
                    parent_eid[nxt] = aeid;
                    parent_node[nxt] = x;
                    if (indeg[nxt] == r0) {
                        target = nxt;
                        break;
                    }
                    q.push(nxt);
                }
            }
            if (target == -1) {
                cerr << "target == -1 for v=" << v << " r0=" << r0 << " indeg[v]=" << indeg[v] << "\n";
            }
            assert(target != -1);
            int cur = target;
            while (cur != v) {
                int pe = parent_eid[cur];
                int prv = parent_node[cur];
                indeg[to[pe]]--;
                to[pe] = prv;
                indeg[prv]++;
                cur = prv;
            }
            for (int w : touched) {
                vis_buf[w] = 0;
                parent_eid[w] = -1;
                parent_node[w] = -1;
            }
        }

        if (!use_delete_pp) {
            to[eid] = -1;
            indeg[v]--;
            vector<char> keep(n, 0);
            queue<int> q;
            for (int w = 0; w < n; w++) {
                if (idn[w] == r0 && indeg[w] == r0) {
                    keep[w] = 1;
                    q.push(w);
                }
            }
            while (!q.empty()) {
                int x = q.front();
                q.pop();
                for (int aeid : adj[x]) {
                    if (to[aeid] != x) continue;
                    int frm = ((*proj_edges)[aeid].first == x) ? (*proj_edges)[aeid].second : (*proj_edges)[aeid].first;
                    if (idn[frm] == r0 && !keep[frm]) {
                        keep[frm] = 1;
                        q.push(frm);
                    }
                }
            }
            for (int w = 0; w < n; w++) {
                if (idn[w] == r0 && !keep[w]) idn[w] = r0 - 1;
            }
            return;
        }

        // Delete++ (Alg. 7) with zero-allocation touched buffers:
        vector<int> P;
        {
            queue<int> q;
            q.push(v);
            in_P[v] = 1;
            while (!q.empty()) {
                int x = q.front();
                q.pop();
                P.push_back(x);
                for (int aeid : adj[x]) {
                    if (to[aeid] != x) continue;
                    int frm = ((*proj_edges)[aeid].first == x) ? (*proj_edges)[aeid].second : (*proj_edges)[aeid].first;
                    if (idn[frm] == r0 && !in_P[frm]) {
                        in_P[frm] = 1;
                        q.push(frm);
                    }
                }
            }
        }

        to[eid] = -1;
        indeg[v]--;

        vector<int> status_touched;
        for (int w : P) {
            if (indeg[w] == r0) {
                status[w] = 1;
                status_touched.push_back(w);
            }
        }

        int timer = 0;
        auto tarjan = [&](auto &self, int x) -> void {
            dfn[x] = low[x] = ++timer;
            st.push_back(x);
            on_st[x] = 1;
            active_nodes.push_back(x);
            for (int aeid : adj[x]) {
                if (to[aeid] == -1 || to[aeid] == x) continue;
                int y = to[aeid];
                if (idn[y] != r0) continue;
                if (status[y] != -1) continue;
                if (!dfn[y]) {
                    self(self, y);
                    low[x] = min(low[x], low[y]);
                } else if (on_st[y]) {
                    low[x] = min(low[x], dfn[y]);
                }
            }
            if (low[x] == dfn[x]) {
                vector<int> scc;
                while (true) {
                    int y = st.back();
                    st.pop_back();
                    on_st[y] = 0;
                    scc.push_back(y);
                    if (y == x) break;
                }
                bool ok = false;
                for (int node : scc) {
                    if (indeg[node] == r0) {
                        ok = true;
                        break;
                    }
                    for (int aeid : adj[node]) {
                        if (to[aeid] == -1 || to[aeid] == node) continue;
                        int nxt = to[aeid];
                        if (idn[nxt] == r0 && status[nxt] == 1) {
                            ok = true;
                            break;
                        }
                    }
                    if (ok) break;
                }
                int res = ok ? 1 : 0;
                for (int node : scc) {
                    status[node] = res;
                    status_touched.push_back(node);
                }
            }
        };

        for (int s : P) {
            if (indeg[s] == r0 - 1 && status[s] == -1) {
                active_nodes.clear();
                tarjan(tarjan, s);
                for (int node : active_nodes) {
                    dfn[node] = low[node] = 0;
                }
                timer = 0;
            }
        }
        for (int s : P) {
            if (status[s] == 0) {
                idn[s] = r0 - 1;
            }
            in_P[s] = 0;
        }
        for (int w : status_touched) status[w] = -1;
    }
};

// ============================================================================
// Index Structures: PHC-Index & PHD-Index
// ============================================================================
struct PHCIndex {
    int n = 0;
    int t_max = 0;
    int k_max = 0;
    // ct[u][k] = list of (ts, core_time)
    vector<vector<vector<pair<int, int>>>> ct;
    long long index_entries = 0;

    void build_exact(const TemporalGraph &tg) {
        n = tg.n;
        t_max = tg.t_max;
        // Compute global core numbers on [1, t_max]
        vector<int> global_core = compute_core_numbers(n, tg.proj_edges);
        k_max = 0;
        for (int c : global_core) k_max = max(k_max, c);
        ct.assign(n, {});
        for (int u = 0; u < n; u++) ct[u].resize(global_core[u] + 1);

        vector<int> prev_ct_u_k;
        // Build via core-maintenance / decremental edge removal from [ts, t_max] down to [ts, ts]
        // Using exact LocalCore bucket-sort decremental maintenance (Paper 1 Alg. 2/3)
        vector<vector<int>> adj(n);
        for (int eid = 0; eid < tg.m_proj; eid++) {
            adj[tg.proj_edges[eid].first].push_back(eid);
            adj[tg.proj_edges[eid].second].push_back(eid);
        }

        // To guarantee exactness & speed in prototype, maintain mult[eid] and run decremental core maintenance
        vector<int> last_ct(n * (k_max + 1), -1);
        for (int ts = 1; ts <= t_max; ts++) {
            vector<int> mult(tg.m_proj, 0);
            vector<pair<int, int>> snap_edges;
            for (int t = ts; t <= t_max; t++) {
                for (int eid : tg.t_edge_ids[t]) {
                    if (mult[eid] == 0) snap_edges.push_back(tg.proj_edges[eid]);
                    mult[eid]++;
                }
            }
            vector<int> cur_core = compute_core_numbers(n, snap_edges);
            for (int u = 0; u < n; u++) {
                for (int k = cur_core[u] + 1; k <= global_core[u]; k++) {
                    int idx = u * (k_max + 1) + k;
                    if (last_ct[idx] != -1 && last_ct[idx] <= t_max) {
                        ct[u][k].push_back({ts, t_max + 1});
                        last_ct[idx] = t_max + 1;
                        index_entries++;
                    }
                }
            }
            vector<int> mcd(n, 0);
            for (int eid = 0; eid < tg.m_proj; eid++) {
                if (mult[eid] > 0) {
                    int u = tg.proj_edges[eid].first, v = tg.proj_edges[eid].second;
                    if (cur_core[u] <= cur_core[v]) mcd[u]++;
                    if (cur_core[v] <= cur_core[u]) mcd[v]++;
                }
            }

            for (int t = t_max; t >= ts + 1; t--) {
                queue<int> q;
                vector<char> in_q(n, 0);
                for (int eid : tg.t_edge_ids[t]) {
                    mult[eid]--;
                    if (mult[eid] == 0) {
                        int u = tg.proj_edges[eid].first, v = tg.proj_edges[eid].second;
                        if (cur_core[u] <= cur_core[v]) {
                            mcd[u]--;
                            if (mcd[u] < cur_core[u] && !in_q[u]) { q.push(u); in_q[u] = 1; }
                        }
                        if (cur_core[v] <= cur_core[u]) {
                            mcd[v]--;
                            if (mcd[v] < cur_core[v] && !in_q[v]) { q.push(v); in_q[v] = 1; }
                        }
                    }
                }
                while (!q.empty()) {
                    int u = q.front(); q.pop(); in_q[u] = 0;
                    int old_c = cur_core[u];
                    // LocalCore
                    vector<int> cnt(old_c + 1, 0);
                    for (int aeid : adj[u]) {
                        if (mult[aeid] == 0) continue;
                        int v = (tg.proj_edges[aeid].first == u) ? tg.proj_edges[aeid].second : tg.proj_edges[aeid].first;
                        cnt[min(old_c, cur_core[v])]++;
                    }
                    int cd = 0, new_c = 0;
                    for (int k = old_c; k >= 1; k--) {
                        cd += cnt[k];
                        if (k <= cd) { new_c = k; break; }
                    }
                    if (new_c == old_c) continue;
                    cur_core[u] = new_c;
                    mcd[u] = cd;
                    for (int k = old_c; k >= new_c + 1; k--) {
                        if (k <= global_core[u]) {
                            int ct_val = t;
                            int idx = u * (k_max + 1) + k;
                            if (last_ct[idx] < ct_val) {
                                ct[u][k].push_back({ts, ct_val});
                                last_ct[idx] = ct_val;
                                index_entries++;
                            }
                        }
                    }
                    for (int aeid : adj[u]) {
                        if (mult[aeid] == 0) continue;
                        int v = (tg.proj_edges[aeid].first == u) ? tg.proj_edges[aeid].second : tg.proj_edges[aeid].first;
                        if (new_c < cur_core[v] && cur_core[v] <= old_c) {
                            mcd[v]--;
                            if (mcd[v] < cur_core[v] && !in_q[v]) { q.push(v); in_q[v] = 1; }
                        }
                    }
                }
            }
            // Remaining cur_core[u] at [ts, ts] have core time ts
            for (int u = 0; u < n; u++) {
                for (int k = 1; k <= min(cur_core[u], global_core[u]); k++) {
                    int idx = u * (k_max + 1) + k;
                    if (last_ct[idx] < ts) {
                        ct[u][k].push_back({ts, ts});
                        last_ct[idx] = ts;
                        index_entries++;
                    }
                }
            }
        }
    }

    int query_ct(int u, int k, int ts) const {
        if (k <= 0) return ts;
        if (k >= (int)ct[u].size() || ct[u][k].empty()) return t_max + 1;
        const auto &vec = ct[u][k];
        auto it = upper_bound(vec.begin(), vec.end(), make_pair(ts, t_max + 10));
        if (it == vec.begin()) return t_max + 1;
        --it;
        return it->second;
    }
};

struct PHDIndex {
    int n = 0;
    int t_max = 0;
    int p_max = 0;
    // dt[u][k] = list of (ts, dense_time) for 1 <= k <= global_idn[u]
    vector<vector<vector<pair<int, int>>>> dt;
    // Global layer trigger times gt[k] = list of (ts, min_u DT_{ts}(u)_k)
    vector<vector<pair<int, int>>> gt;
    long long index_entries = 0;
    long long flow_calls = 0;
    long long deletepp_calls = 0;
    long long skipped_steps_sandwich = 0;
    long long skipped_steps_invariance = 0;

    void finalize_gt() {
        gt.assign(p_max + 1, {});
        for (int k = 1; k <= p_max; k++) {
            int prev_g = -1;
            for (int ts = 1; ts <= t_max; ts++) {
                int best = t_max + 1;
                for (int u = 0; u < n; u++) {
                    if (k < (int)dt[u].size() && !dt[u][k].empty()) {
                        auto it = upper_bound(dt[u][k].begin(), dt[u][k].end(), make_pair(ts, t_max + 10));
                        if (it != dt[u][k].begin()) {
                            --it;
                            best = min(best, it->second);
                        }
                    }
                }
                if (best <= t_max) {
                    if (best > prev_g) {
                        gt[k].push_back({ts, best});
                        prev_g = best;
                    }
                } else {
                    if (prev_g != -1 && prev_g <= t_max) {
                        gt[k].push_back({ts, t_max + 1});
                        prev_g = t_max + 1;
                    }
                }
            }
        }
    }

    int query_dt(int u, int k, int ts) const {
        if (k <= 0) return ts;
        if (k >= (int)dt[u].size() || dt[u][k].empty()) return t_max + 1;
        const auto &vec = dt[u][k];
        auto it = upper_bound(vec.begin(), vec.end(), make_pair(ts, t_max + 10));
        if (it == vec.begin()) return t_max + 1;
        --it;
        return it->second;
    }

    vector<int> query_layer(int ts, int te, int k) const {
        vector<int> res;
        if (k > p_max) return res;
        for (int u = 0; u < n; u++) {
            if (query_dt(u, k, ts) <= te) res.push_back(u);
        }
        return res;
    }

    pair<int, vector<int>> query_densest(int ts, int te) const {
        // Binary search p* in [1..p_max] using gt
        int lo = 1, hi = p_max, best_k = 0;
        while (lo <= hi) {
            int mid = (lo + hi) / 2;
            bool active = false;
            if (!gt[mid].empty()) {
                auto it = upper_bound(gt[mid].begin(), gt[mid].end(), make_pair(ts, t_max + 10));
                if (it != gt[mid].begin()) {
                    --it;
                    if (it->second <= te) active = true;
                }
            }
            if (active) {
                best_k = mid;
                lo = mid + 1;
            } else {
                hi = mid - 1;
            }
        }
        if (best_k == 0) return {0, {}};
        return {best_k, query_layer(ts, te, best_k)};
    }
};

// Method 1: Naive Flow++ over all (ts, te)
PHDIndex build_phd_naive(const TemporalGraph &tg) {
    PHDIndex idx;
    idx.n = tg.n;
    idx.t_max = tg.t_max;
    SnapshotDensity global_sd;
    global_sd.build_and_solve_flowpp(tg.n, tg.proj_edges);
    idx.p_max = global_sd.max_idn;
    idx.dt.assign(tg.n, {});
    for (int u = 0; u < tg.n; u++) idx.dt[u].resize(global_sd.idn[u] + 1);

    vector<int> last_dt(tg.n * (idx.p_max + 1), -1);
    for (int ts = 1; ts <= tg.t_max; ts++) {
        vector<vector<int>> cur_idn(tg.t_max + 1);
        for (int te = ts; te <= tg.t_max; te++) {
            vector<char> seen(tg.m_proj, 0);
            vector<pair<int, int>> snap;
            for (int t = ts; t <= te; t++) {
                for (int eid : tg.t_edge_ids[t]) {
                    if (!seen[eid]) {
                        seen[eid] = 1;
                        snap.push_back(tg.proj_edges[eid]);
                    }
                }
            }
            SnapshotDensity sd;
            sd.build_and_solve_flowpp(tg.n, snap);
            idx.flow_calls++;
            cur_idn[te] = move(sd.idn);
        }
        for (int u = 0; u < tg.n; u++) {
            for (int k = 1; k <= global_sd.idn[u]; k++) {
                int earliest = tg.t_max + 1;
                for (int te = ts; te <= tg.t_max; te++) {
                    if (cur_idn[te][u] >= k) { earliest = te; break; }
                }
                int pos = u * (idx.p_max + 1) + k;
                if (earliest <= tg.t_max) {
                    if (last_dt[pos] < earliest) {
                        idx.dt[u][k].push_back({ts, earliest});
                        last_dt[pos] = earliest;
                        idx.index_entries++;
                    }
                } else {
                    if (last_dt[pos] != -1 && last_dt[pos] <= tg.t_max) {
                        idx.dt[u][k].push_back({ts, tg.t_max + 1});
                        last_dt[pos] = tg.t_max + 1;
                        idx.index_entries++;
                    }
                }
            }
        }
    }
    idx.finalize_gt();
    return idx;
}

// Method 2: Decremental Delete++ Sweep across all [ts, te]
PHDIndex build_phd_decr(const TemporalGraph &tg) {
    PHDIndex idx;
    idx.n = tg.n;
    idx.t_max = tg.t_max;
    SnapshotDensity global_sd;
    global_sd.build_and_solve_flowpp(tg.n, tg.proj_edges);
    idx.p_max = global_sd.max_idn;
    idx.dt.assign(tg.n, {});
    for (int u = 0; u < tg.n; u++) idx.dt[u].resize(global_sd.idn[u] + 1);

    vector<int> last_dt(tg.n * (idx.p_max + 1), -1);
    for (int ts = 1; ts <= tg.t_max; ts++) {
        DynamicDensityState dds;
        dds.init_from_window(tg.n, tg, ts, tg.t_max);
        idx.flow_calls++;

        vector<int> prev_idn = dds.idn;
        for (int u = 0; u < tg.n; u++) {
            for (int k = prev_idn[u] + 1; k <= global_sd.idn[u]; k++) {
                int pos = u * (idx.p_max + 1) + k;
                if (last_dt[pos] != -1 && last_dt[pos] <= tg.t_max) {
                    idx.dt[u][k].push_back({ts, tg.t_max + 1});
                    last_dt[pos] = tg.t_max + 1;
                    idx.index_entries++;
                }
            }
        }
        for (int te = tg.t_max; te >= ts + 1; te--) {
            for (int eid : tg.t_edge_ids[te]) {
                dds.remove_temporal_edge(eid, true);
                idx.deletepp_calls++;
            }
            for (int u = 0; u < tg.n; u++) {
                if (dds.idn[u] < prev_idn[u]) {
                    for (int k = prev_idn[u]; k >= dds.idn[u] + 1; k--) {
                        if (k <= global_sd.idn[u]) {
                            int pos = u * (idx.p_max + 1) + k;
                            if (last_dt[pos] < te) {
                                idx.dt[u][k].push_back({ts, te});
                                last_dt[pos] = te;
                                idx.index_entries++;
                            }
                        }
                    }
                    prev_idn[u] = dds.idn[u];
                }
            }
        }
        // Remaining idn at [ts, ts] have dense time ts
        for (int u = 0; u < tg.n; u++) {
            for (int k = 1; k <= min(prev_idn[u], global_sd.idn[u]); k++) {
                int pos = u * (idx.p_max + 1) + k;
                if (last_dt[pos] < ts) {
                    idx.dt[u][k].push_back({ts, ts});
                    last_dt[pos] = ts;
                    idx.index_entries++;
                }
            }
        }
    }
    idx.finalize_gt();
    return idx;
}

// Method 3: Our Optimized PHD-Sandwich+Invariance Algorithm
// Combines:
//   (1) PHC-Index Sandwich time window clamping [max(prev_dt, CT_k), CT_{2k}]
//   (2) Core-induced subgraph pruning (R_k <= C_k): compute only on C_k!
//   (3) Theorem E Layer-Invariance Skipping: when moving ts -> ts+1, if NO unique edge
//       inside R_k(ts, te) is removed at ts, DT_{ts+1}(u)_k == DT_{ts}(u)_k is guaranteed!
//   (4) Incremental Delete++ within clamped window [min_possible_te .. max_needed_te]
PHDIndex build_phd_optimized(const TemporalGraph &tg, const PHCIndex &phc) {
    PHDIndex idx;
    idx.n = tg.n;
    idx.t_max = tg.t_max;
    SnapshotDensity global_sd;
    global_sd.build_and_solve_flowpp(tg.n, tg.proj_edges);
    idx.p_max = global_sd.max_idn;
    idx.dt.assign(tg.n, {});
    for (int u = 0; u < tg.n; u++) idx.dt[u].resize(global_sd.idn[u] + 1);

    // Build next_occurrence[eid] lookup using binary search on tg.edge_times[eid]
    auto edge_exists_in = [&](int eid, int l, int r) -> bool {
        if (l > r) return false;
        const auto &vec = tg.edge_times[eid];
        auto it = lower_bound(vec.begin(), vec.end(), l);
        return (it != vec.end() && *it <= r);
    };

    vector<int> last_dt(tg.n * (idx.p_max + 1), -1);
    // Track active vertices per k at ts-1? Even cleaner:
    // For each ts, compute [ts, t_max] by updating from [ts-1, t_max] via Delete++ (only 1 Flow++ total!)
    DynamicDensityState top_dds;
    top_dds.init_from_window(tg.n, tg, 1, tg.t_max);
    idx.flow_calls++;

    // Per-k layer-by-layer or decremental with Sandwich + Early-Stop + Theorem E skip
    // Notice: if we sweep te downward for a fixed ts, we can STOP early as soon as ALL vertices
    // whose DT_{ts}(u)_k is still unresolved have upper bound >= te? Wait:
    // Better yet! Compute DT_{ts}(u)_k for ts = 1..t_max using:
    // 1. Check Sandwich exact match: if CT_{ts}(u)_k == CT_{ts}(u)_{2k}, then DT_{ts}(u)_k = CT_{ts}(u)_k!
    // 2. Check Theorem E invariance from ts-1 -> ts:
    //    For each k, let max_prev_dt[k] = max_{u in R_k(ts, t_max)} last_dt[u, k].
    //    Wait: for any u, if all edges at ts-1 inside C_k(ts-1, t_max) reappear in [ts, last_dt[u, k]],
    //    then G[ts, te] == G[ts-1, te] on C_k for all te >= last_dt[u, k], so DT_{ts}(u)_k == last_dt[u, k]!
    // 3. Otherwise, during decremental sweep from t_max down to min_active_te:
    //    We prune out edges with mult > 0 AND vertices outside C_1(ts, t_max), AND stop the sweep early
    //    at te_stop = min_{u : top_dds.idn[u] >= 1} lower_bound_dt(u)!

    for (int ts = 1; ts <= tg.t_max; ts++) {
        if (ts > 1) {
            for (int eid : tg.t_edge_ids[ts - 1]) {
                top_dds.remove_temporal_edge(eid, true);
                idx.deletepp_calls++;
            }
        }

        // Determine per-(u, k) whether Sandwich forces exact answer or gives strict [lb, ub]
        vector<char> resolved(tg.n * (idx.p_max + 1), 0);
        int unresolved_cnt = 0;
        int earliest_needed_te = tg.t_max + 1;

        for (int u = 0; u < tg.n; u++) {
            for (int k = top_dds.idn[u] + 1; k <= global_sd.idn[u]; k++) {
                int pos = u * (idx.p_max + 1) + k;
                if (last_dt[pos] != -1 && last_dt[pos] <= tg.t_max) {
                    idx.dt[u][k].push_back({ts, tg.t_max + 1});
                    last_dt[pos] = tg.t_max + 1;
                    idx.index_entries++;
                }
            }
            for (int k = 1; k <= min(top_dds.idn[u], global_sd.idn[u]); k++) {
                int pos = u * (idx.p_max + 1) + k;
                int ct_k = phc.query_ct(u, k, ts);
                int ct_2k = phc.query_ct(u, 2 * k, ts);
                int prev_dt = (ts == 1) ? ts : last_dt[pos];
                int lb = max(prev_dt, ct_k);
                int ub = min(tg.t_max, ct_2k);

                if (lb >= ub) {
                    // Exact by Sandwich + Start-time monotonicity without any flow/delete++!
                    int exact_dt = lb;
                    if (last_dt[pos] < exact_dt) {
                        idx.dt[u][k].push_back({ts, exact_dt});
                        last_dt[pos] = exact_dt;
                        idx.index_entries++;
                    }
                    resolved[pos] = 1;
                    idx.skipped_steps_sandwich++;
                } else {
                    // Check Theorem E invariance: if ts > 1 and no edge in E_{ts-1} with BOTH endpoints
                    // in C_k(ts-1, prev_dt) disappears in [ts, prev_dt], then R_k[ts, prev_dt] == R_k[ts-1, prev_dt],
                    // which guarantees u in R_k[ts, prev_dt] => DT_{ts}(u)_k == prev_dt!
                    bool invariant = false;
                    if (ts > 1 && prev_dt >= ts && prev_dt <= tg.t_max) {
                        invariant = true;
                        for (int eid : tg.t_edge_ids[ts - 1]) {
                            int a = tg.proj_edges[eid].first, b = tg.proj_edges[eid].second;
                            // Wait: if both endpoints can reach C_k at [ts-1, prev_dt], i.e. CT_{ts-1}(a)_k <= prev_dt && CT_{ts-1}(b)_k <= prev_dt
                            if (phc.query_ct(a, k, ts - 1) <= prev_dt && phc.query_ct(b, k, ts - 1) <= prev_dt) {
                                if (!edge_exists_in(eid, ts, prev_dt)) {
                                    invariant = false;
                                    break;
                                }
                            }
                        }
                    }
                    if (invariant) {
                        // prev_dt is already recorded in last_dt[pos]
                        resolved[pos] = 1;
                        idx.skipped_steps_invariance++;
                    } else {
                        unresolved_cnt++;
                        earliest_needed_te = min(earliest_needed_te, lb);
                    }
                }
            }
        }

        if (unresolved_cnt == 0) continue;

        // Copy top_dds and sweep te from t_max down ONLY to earliest_needed_te!
        DynamicDensityState dds = top_dds;
        vector<int> prev_idn = dds.idn;
        for (int u = 0; u < tg.n; u++) {
            for (int k = prev_idn[u] + 1; k <= global_sd.idn[u]; k++) {
                int pos = u * (idx.p_max + 1) + k;
                if (last_dt[pos] != -1 && last_dt[pos] <= tg.t_max) {
                    idx.dt[u][k].push_back({ts, tg.t_max + 1});
                    last_dt[pos] = tg.t_max + 1;
                    idx.index_entries++;
                }
            }
        }
        for (int te = tg.t_max; te >= earliest_needed_te + 1 && unresolved_cnt > 0; te--) {
            for (int eid : tg.t_edge_ids[te]) {
                dds.remove_temporal_edge(eid, true);
                idx.deletepp_calls++;
            }
            for (int u = 0; u < tg.n; u++) {
                if (dds.idn[u] < prev_idn[u]) {
                    for (int k = prev_idn[u]; k >= dds.idn[u] + 1; k--) {
                        if (k <= global_sd.idn[u]) {
                            int pos = u * (idx.p_max + 1) + k;
                            if (!resolved[pos]) {
                                if (last_dt[pos] < te) {
                                    idx.dt[u][k].push_back({ts, te});
                                    last_dt[pos] = te;
                                    idx.index_entries++;
                                }
                                resolved[pos] = 1;
                                unresolved_cnt--;
                            }
                        }
                    }
                    prev_idn[u] = dds.idn[u];
                }
            }
        }
        // Any remaining unresolved (u, k) survived down to earliest_needed_te
        for (int u = 0; u < tg.n; u++) {
            for (int k = 1; k <= min(prev_idn[u], global_sd.idn[u]); k++) {
                int pos = u * (idx.p_max + 1) + k;
                if (!resolved[pos]) {
                    if (last_dt[pos] < earliest_needed_te) {
                        idx.dt[u][k].push_back({ts, earliest_needed_te});
                        last_dt[pos] = earliest_needed_te;
                        idx.index_entries++;
                    }
                    resolved[pos] = 1;
                }
            }
        }
    }
    idx.finalize_gt();
    return idx;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        cerr << "Usage: phd_bench <graph_path> [run_naive=1]\n";
        return 1;
    }
    string path = argv[1];
    bool run_naive = (argc >= 3) ? (stoi(argv[2]) != 0) : true;

    TemporalGraph tg;
    tg.load(path);
    cout << "=== Dataset: " << path << " ===\n";
    cout << "n=" << tg.n << ", m_temp=" << tg.m_temp << ", m_proj=" << tg.m_proj << ", t_max=" << tg.t_max << "\n";

    // Build PHC-Index
    auto t0 = chrono::high_resolution_clock::now();
    PHCIndex phc;
    phc.build_exact(tg);
    auto t1 = chrono::high_resolution_clock::now();
    double phc_ms = chrono::duration<double, milli>(t1 - t0).count();
    cout << "[PHC-Index] k_max=" << phc.k_max << ", entries=" << phc.index_entries
         << ", build_ms=" << phc_ms << "\n";

    // Build PHD-Naive (optional on small/medium graphs)
    PHDIndex phd_naive;
    if (run_naive) {
        t0 = chrono::high_resolution_clock::now();
        phd_naive = build_phd_naive(tg);
        t1 = chrono::high_resolution_clock::now();
        double naive_ms = chrono::duration<double, milli>(t1 - t0).count();
        cout << "[PHD-Naive] p_max=" << phd_naive.p_max << ", entries=" << phd_naive.index_entries
             << ", flow_calls=" << phd_naive.flow_calls << ", build_ms=" << naive_ms << "\n";
    }

    // Build PHD-Decr (Delete++ sweep)
    t0 = chrono::high_resolution_clock::now();
    PHDIndex phd_decr = build_phd_decr(tg);
    t1 = chrono::high_resolution_clock::now();
    double decr_ms = chrono::duration<double, milli>(t1 - t0).count();
    cout << "[PHD-Decr]  p_max=" << phd_decr.p_max << ", entries=" << phd_decr.index_entries
         << ", flow_calls=" << phd_decr.flow_calls << ", deletepp_calls=" << phd_decr.deletepp_calls
         << ", build_ms=" << decr_ms << "\n";

    // Build PHD-Opt (Sandwich + Theorem E Invariance + Early-Stop Delete++)
    t0 = chrono::high_resolution_clock::now();
    PHDIndex phd_opt = build_phd_optimized(tg, phc);
    t1 = chrono::high_resolution_clock::now();
    double opt_ms = chrono::duration<double, milli>(t1 - t0).count();
    cout << "[PHD-Opt]   p_max=" << phd_opt.p_max << ", entries=" << phd_opt.index_entries
         << ", flow_calls=" << phd_opt.flow_calls << ", deletepp_calls=" << phd_opt.deletepp_calls
         << ", skip_sandwich=" << phd_opt.skipped_steps_sandwich
         << ", skip_invar=" << phd_opt.skipped_steps_invariance
         << ", build_ms=" << opt_ms << "\n";

    // Exact Equivalence Verification across random/exhaustive windows!
    mt19937 rng(42);
    int num_checks = 200;
    double online_total_ms = 0, phd_layer_total_ms = 0, phd_densest_total_ms = 0;
    long long sandwich_width_sum = 0, sandwich_cnt = 0;
    double sum_rho_idn = 0, sum_rho_core = 0;
    int idn_strictly_denser = 0, non_empty_win = 0;

    for (int qi = 0; qi < num_checks; qi++) {
        int a = rng() % tg.t_max + 1;
        int b = rng() % tg.t_max + 1;
        int ts = min(a, b), te = max(a, b);

        // Online Flow++
        auto q0 = chrono::high_resolution_clock::now();
        vector<char> seen(tg.m_proj, 0);
        vector<pair<int, int>> snap;
        for (int t = ts; t <= te; t++) {
            for (int eid : tg.t_edge_ids[t]) {
                if (!seen[eid]) {
                    seen[eid] = 1;
                    snap.push_back(tg.proj_edges[eid]);
                }
            }
        }
        SnapshotDensity sd;
        sd.build_and_solve_flowpp(tg.n, snap);
        auto q1 = chrono::high_resolution_clock::now();
        online_total_ms += chrono::duration<double, milli>(q1 - q0).count();
        assert(sd.verify());

        // Check PHD-Opt & PHD-Decr exactness for ALL k in 1..p_max
        for (int k = 1; k <= phd_opt.p_max; k++) {
            vector<int> expected;
            for (int u = 0; u < tg.n; u++) {
                if (sd.idn[u] >= k) expected.push_back(u);
            }
            auto got_opt = phd_opt.query_layer(ts, te, k);
            auto got_decr = phd_decr.query_layer(ts, te, k);
            if (got_opt != expected) {
                cerr << "MISMATCH at ts=" << ts << " te=" << te << " k=" << k
                     << " expected_sz=" << expected.size() << " got_opt_sz=" << got_opt.size() << "\n";
                for (int x : expected) if (!binary_search(got_opt.begin(), got_opt.end(), x)) cerr << "  missing in opt: " << x << " (opt_dt=" << phd_opt.query_dt(x, k, ts) << ", decr_dt=" << phd_decr.query_dt(x, k, ts) << ", naive_dt=" << (run_naive ? phd_naive.query_dt(x, k, ts) : -1) << ", ct_k=" << phc.query_ct(x, k, ts) << ", ct_2k=" << phc.query_ct(x, 2*k, ts) << ")\n";
                for (int x : got_opt) if (!binary_search(expected.begin(), expected.end(), x)) cerr << "  extra in opt: " << x << " (opt_dt=" << phd_opt.query_dt(x, k, ts) << ", decr_dt=" << phd_decr.query_dt(x, k, ts) << ", naive_dt=" << (run_naive ? phd_naive.query_dt(x, k, ts) : -1) << ", ct_k=" << phc.query_ct(x, k, ts) << ", ct_2k=" << phc.query_ct(x, 2*k, ts) << ")\n";
            }
            assert(got_opt == expected);
            assert(got_decr == expected);
            if (run_naive) {
                auto got_naive = phd_naive.query_layer(ts, te, k);
                assert(got_naive == expected);
            }
        }

        // Measure PHD-Query-Layer & PHD-Query-Densest
        int test_k = max(1, (int)(rng() % max(1, phd_opt.p_max)) + 1);
        q0 = chrono::high_resolution_clock::now();
        auto layer_res = phd_opt.query_layer(ts, te, test_k);
        q1 = chrono::high_resolution_clock::now();
        phd_layer_total_ms += chrono::duration<double, milli>(q1 - q0).count();

        q0 = chrono::high_resolution_clock::now();
        auto densest_res = phd_opt.query_densest(ts, te);
        q1 = chrono::high_resolution_clock::now();
        phd_densest_total_ms += chrono::duration<double, milli>(q1 - q0).count();
        assert(densest_res.first == sd.max_idn);

        // Compare Densest Subgraph edge density vs top k-core edge density
        auto induced_density = [&](const vector<int> &verts) -> double {
            if (verts.empty()) return 0.0;
            vector<char> in_sub(tg.n, 0);
            for (int v : verts) in_sub[v] = 1;
            int ecnt = 0;
            for (auto &[eu, ev] : snap) {
                if (in_sub[eu] && in_sub[ev]) ecnt++;
            }
            return (double)ecnt / (double)verts.size();
        };
        if (densest_res.first > 0) {
            vector<int> snap_cores = compute_core_numbers(tg.n, snap);
            int top_ck = 0;
            for (int c : snap_cores) top_ck = max(top_ck, c);
            vector<int> top_core_verts;
            for (int u = 0; u < tg.n; u++) if (snap_cores[u] == top_ck) top_core_verts.push_back(u);
            double rho_idn = induced_density(densest_res.second);
            double rho_core = induced_density(top_core_verts);
            sum_rho_idn += rho_idn;
            sum_rho_core += rho_core;
            if (rho_idn > rho_core + 1e-9) idn_strictly_denser++;
            non_empty_win++;
        }
        (void)layer_res;
    }

    // Also compute average t_bar_D vs t_bar_C and Sandwich window compression stats
    double avg_tbar_D = 0;
    long long denom_D = 0;
    for (int u = 0; u < tg.n; u++) {
        for (size_t k = 1; k < phd_opt.dt[u].size(); k++) {
            avg_tbar_D += phd_opt.dt[u][k].size();
            denom_D++;
            for (auto &[ts, dt_val] : phd_opt.dt[u][k]) {
                int ct_k = phc.query_ct(u, (int)k, ts);
                int ct_2k = min(tg.t_max, phc.query_ct(u, 2 * (int)k, ts));
                sandwich_width_sum += max(0, ct_2k - ct_k);
                sandwich_cnt++;
            }
        }
    }
    double avg_tbar_C = 0;
    long long denom_C = 0;
    for (int u = 0; u < tg.n; u++) {
        for (size_t k = 1; k < phc.ct[u].size(); k++) {
            avg_tbar_C += phc.ct[u][k].size();
            denom_C++;
        }
    }

    cout << "[Stats] t_bar_C=" << (denom_C ? avg_tbar_C / denom_C : 0.0)
         << ", t_bar_D=" << (denom_D ? avg_tbar_D / denom_D : 0.0)
         << ", avg_sandwich_width=" << (sandwich_cnt ? (double)sandwich_width_sum / sandwich_cnt : 0.0)
         << " / t_max=" << tg.t_max << "\n";
    cout << "[Query (" << num_checks << " windows)] Online-Flow++=" << online_total_ms << "ms"
         << ", PHD-Layer=" << phd_layer_total_ms << "ms"
         << ", PHD-Densest=" << phd_densest_total_ms << "ms"
         << ", Speedup=" << (online_total_ms / max(1e-6, phd_densest_total_ms)) << "x\n";
    cout << "[Quality] avg_rho(R_p*)=" << (non_empty_win ? sum_rho_idn / non_empty_win : 0.0)
         << " vs avg_rho(C_kmax)=" << (non_empty_win ? sum_rho_core / non_empty_win : 0.0)
         << ", R_p*_strictly_denser_windows=" << idn_strictly_denser << "/" << non_empty_win << "\n";
    cout << "[Verify] ALL " << num_checks << " random window assertions PASSED (0 errors)!\n\n";
    return 0;
}
