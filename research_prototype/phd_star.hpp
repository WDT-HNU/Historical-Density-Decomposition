#pragma once
#include "phd_arena.hpp"
#include "phd_phc.hpp"

struct PHDConfig {
    bool use_sandwich = true;
    bool use_core_local = true;
    bool use_witness_jump = true;
    bool use_batch_share = true;
    bool use_min_cert = true;
};

struct PHDIndexStar {
    int n = 0, t_max = 0, p_max = 0;
    vector<int> global_idn;
    vector<vector<vector<pair<int, int>>>> dt;
    vector<vector<pair<int, int>>> gt;
    long long index_entries = 0;
    long long local_flow_calls = 0;
    long long skip_sandwich = 0;
    long long skip_witness_share = 0;
    long long total_sub_edges_flow = 0;

    void finalize_gt() {
        gt.assign(p_max + 1, {});
        struct Ev { int ts, old_v, new_v; bool operator<(const Ev &o) const { return ts < o.ts; } };
        for (int k = 1; k <= p_max; k++) {
            multiset<int> active;
            vector<Ev> evs;
            for (int u = 0; u < n; u++) {
                if (k >= (int)dt[u].size() || dt[u][k].empty()) continue;
                const auto &vec = dt[u][k];
                int cur = (vec[0].first == 1) ? vec[0].second : (t_max + 1);
                active.insert(cur);
                size_t start_idx = (vec[0].first == 1) ? 1 : 0;
                for (size_t i = start_idx; i < vec.size(); i++) {
                    evs.push_back({vec[i].first, cur, vec[i].second});
                    cur = vec[i].second;
                }
            }
            if (active.empty()) continue;
            sort(evs.begin(), evs.end());
            int prev_g = -1;
            int m1 = *active.begin();
            if (m1 <= t_max) { gt[k].push_back({1, m1}); prev_g = m1; }
            size_t idx = 0;
            while (idx < evs.size()) {
                int cur_ts = evs[idx].ts;
                while (idx < evs.size() && evs[idx].ts == cur_ts) {
                    auto it = active.find(evs[idx].old_v);
                    if (it != active.end()) active.erase(it);
                    active.insert(evs[idx].new_v);
                    idx++;
                }
                int best = *active.begin();
                if (best <= t_max) {
                    if (best > prev_g) { gt[k].push_back({cur_ts, best}); prev_g = best; }
                } else if (prev_g != -1 && prev_g <= t_max) {
                    gt[k].push_back({cur_ts, t_max + 1});
                    prev_g = t_max + 1;
                }
            }
        }
    }

    void build(const TemporalGraph &tg, const PHCIndexStar &phc, const PHDConfig &cfg = {}) {
        n = tg.n; t_max = tg.t_max;
        global_idn = solve_flowpp_all(n, tg.proj_edges);
        p_max = 0;
        for (int r : global_idn) p_max = max(p_max, r);
        dt.assign(n, {});
        for (int u = 0; u < n; u++) dt[u].resize(global_idn[u] + 1);

        // Theorem 2 (Base-Layer Identity): R_1(G) == C_1(G)
        for (int u = 0; u < n; u++) {
            if (global_idn[u] >= 1 && 1 < (int)phc.ct[u].size()) {
                dt[u][1] = phc.ct[u][1];
                index_entries += (long long)dt[u][1].size();
            }
        }
        if (p_max < 2) { finalize_gt(); return; }

        FlatFlowArena arena;
        arena.init(n, tg.m_proj);

        vector<int> sub_id(n, -1);
        vector<int> cur_dt(n), wit_te(n), wit_tau(n);
        vector<int> cache_ts_tag(n, 0), lb_cache(n, 0), ub_cache(n, t_max + 1);
        vector<int> e_ptr(tg.m_proj, 0), first_occ(tg.m_proj, t_max + 2);
        vector<int> ptr_ct_k(n, 0), ptr_ct_2k(n, 0);
        vector<vector<int>> events(t_max + 2);
        vector<int> last_H, h_nodes, cand_occ;
        last_H.reserve(n); h_nodes.reserve(n); cand_occ.reserve(n);
        vector<vector<pair<int, int>>> act_adj(n);

        for (int k = 2; k <= p_max; k++) {
            for (int t = 1; t <= t_max + 1; t++) events[t].clear();
            for (int eid = 0; eid < tg.m_proj; eid++) {
                e_ptr[eid] = 0;
                first_occ[eid] = tg.edge_times[eid].empty() ? (t_max + 2) : tg.edge_times[eid][0];
            }
            for (int u = 0; u < n; u++) {
                cur_dt[u] = 0;
                wit_te[u] = t_max + 2;
                wit_tau[u] = 0;
                cache_ts_tag[u] = 0;
                ptr_ct_k[u] = 0;
                ptr_ct_2k[u] = 0;
                act_adj[u] = tg.proj_adj[u];
                if (global_idn[u] >= k) events[1].push_back(u);
            }

            int cur_ts = 1;
            auto get_ct_k = [&](int v) -> int {
                if (k >= (int)phc.ct[v].size() || phc.ct[v][k].empty()) return t_max + 1;
                const auto &vec = phc.ct[v][k];
                int &p = ptr_ct_k[v];
                while (p + 1 < (int)vec.size() && vec[p + 1].first <= cur_ts) p++;
                return (vec[p].first <= cur_ts) ? vec[p].second : (t_max + 1);
            };
            auto get_ct_2k = [&](int v) -> int {
                if (2 * k >= (int)phc.ct[v].size() || phc.ct[v][2 * k].empty()) return t_max + 1;
                const auto &vec = phc.ct[v][2 * k];
                int &p = ptr_ct_2k[v];
                while (p + 1 < (int)vec.size() && vec[p + 1].first <= cur_ts) p++;
                return (vec[p].first <= cur_ts) ? vec[p].second : (t_max + 1);
            };
            auto next_ts_2k = [&](int v) -> int {
                if (2 * k >= (int)phc.ct[v].size() || phc.ct[v][2 * k].empty()) return t_max + 1;
                const auto &vec = phc.ct[v][2 * k];
                int &p = ptr_ct_2k[v];
                while (p + 1 < (int)vec.size() && vec[p + 1].first <= cur_ts) p++;
                return (p + 1 < (int)vec.size()) ? vec[p + 1].first : (t_max + 1);
            };

            int last_tau = 0;
            auto test_at = [&](int u_seed, int ts, int te_cand, bool need_witness) -> bool {
                if (te_cand > t_max || get_ct_k(u_seed) > te_cand) return false;

                arena.K_verts.clear();
                arena.sub_u.clear();
                arena.sub_v.clear();
                arena.sub_orig_eid.clear();

                if (cfg.use_core_local) {
                    int qh = 0, qt = 0;
                    sub_id[u_seed] = 0;
                    arena.K_verts.push_back(u_seed);
                    arena.q_buf[qt++] = u_seed;
                    while (qh < qt) {
                        int x = arena.q_buf[qh++];
                        int sx = sub_id[x];
                        auto &alist = act_adj[x];
                        for (size_t ai = 0; ai < alist.size(); ) {
                            int y = alist[ai].first, eid = alist[ai].second;
                            int fo = first_occ[eid];
                            if (fo > t_max) {
                                alist[ai] = alist.back();
                                alist.pop_back();
                                continue;
                            }
                            ai++;
                            if (fo > te_cand || get_ct_k(y) > te_cand) continue;
                            int sy = sub_id[y];
                            if (sy == -1) {
                                sy = (int)arena.K_verts.size();
                                sub_id[y] = sy;
                                arena.K_verts.push_back(y);
                                arena.q_buf[qt++] = y;
                            }
                            if (sx < sy) {
                                arena.sub_u.push_back(sx);
                                arena.sub_v.push_back(sy);
                                arena.sub_orig_eid.push_back(eid);
                            }
                        }
                    }
                } else {
                    arena.K_verts.resize(n);
                    for (int i = 0; i < n; i++) { arena.K_verts[i] = i; sub_id[i] = i; }
                    for (int eid = 0; eid < tg.m_proj; eid++) {
                        if (first_occ[eid] <= te_cand) {
                            arena.sub_u.push_back(tg.proj_edges[eid].first);
                            arena.sub_v.push_back(tg.proj_edges[eid].second);
                            arena.sub_orig_eid.push_back(eid);
                        }
                    }
                }

                int sub_n = (int)arena.K_verts.size();
                int sub_m = (int)arena.sub_u.size();
                local_flow_calls++;
                total_sub_edges_flow += sub_m;
                arena.solve_rk(sub_n, sub_m, k);

                if (cfg.use_batch_share && cfg.use_core_local) {
                    for (int i = 0; i < sub_n; i++) {
                        int w = arena.K_verts[i];
                        if (cache_ts_tag[w] != ts) {
                            cache_ts_tag[w] = ts;
                            lb_cache[w] = ts;
                            ub_cache[w] = t_max + 1;
                        }
                        if (arena.in_rk[i]) ub_cache[w] = min(ub_cache[w], te_cand);
                        else lb_cache[w] = max(lb_cache[w], te_cand + 1);
                    }
                }

                int su = sub_id[u_seed];
                bool ok = (su >= 0 && arena.in_rk[su]);

                if (ok && need_witness) {
                    last_H.clear();
                    int tau = te_cand;
                    int qh = 0, qt = 0;
                    arena.vis[su] = 1;
                    arena.q_buf[qt++] = su;
                    while (qh < qt) {
                        int x = arena.q_buf[qh++];
                        last_H.push_back(arena.K_verts[x]);
                        for (int it = arena.adj_head[x]; it != -1; it = arena.adj_nxt[it]) {
                            int e = arena.adj_to_eid[it];
                            int y = (arena.sub_u[e] == x) ? arena.sub_v[e] : arena.sub_u[e];
                            if (!arena.in_rk[y]) continue;
                            if (!cfg.use_min_cert && x < y) {
                                int lo_t = tg.last_occurrence_le(arena.sub_orig_eid[e], te_cand);
                                if (lo_t < tau) tau = lo_t;
                            }
                            if (!arena.vis[y]) {
                                arena.vis[y] = 1;
                                arena.q_buf[qt++] = y;
                            }
                        }
                    }
                    if (cfg.use_min_cert) {
                        h_nodes.assign(arena.q_buf.begin(), arena.q_buf.begin() + qt);
                        priority_queue<pair<int, int>> pq;
                        for (int x : h_nodes) {
                            arena.deg[x] = 0; // reuse deg[x] as kept_indeg[x]
                            arena.cur[x] = -1; // reuse cur[x] as parent_edge[x]
                            if (arena.indeg[x] >= k) {
                                arena.dist[x] = te_cand;
                                pq.push({te_cand, x});
                            } else {
                                arena.dist[x] = -1;
                            }
                        }
                        while (!pq.empty()) {
                            auto [bt, x] = pq.top(); pq.pop();
                            if (bt < arena.dist[x]) continue;
                            for (int it = arena.adj_head[x]; it != -1; it = arena.adj_nxt[it]) {
                                int e = arena.adj_to_eid[it];
                                if (arena.to[e] != x) continue; // incoming to x from frm
                                int frm = (arena.sub_u[e] == x) ? arena.sub_v[e] : arena.sub_u[e];
                                if (!arena.vis[frm]) continue;
                                int nb = min(bt, tg.last_occurrence_le(arena.sub_orig_eid[e], te_cand));
                                if (nb > arena.dist[frm]) {
                                    arena.dist[frm] = nb;
                                    arena.cur[frm] = e;
                                    pq.push({nb, frm});
                                }
                            }
                        }
                        for (int x : h_nodes) {
                            int pe = arena.cur[x];
                            if (pe != -1) {
                                int head_v = arena.to[pe];
                                arena.deg[head_v]++;
                                int lo_t = tg.last_occurrence_le(arena.sub_orig_eid[pe], te_cand);
                                if (lo_t < tau) tau = lo_t;
                            }
                        }
                        // 2) For each x in H, pick newest remaining incoming edges to reach target (k if hub else k-1)
                        for (int x : h_nodes) {
                            int target_in = (arena.indeg[x] >= k) ? k : (k - 1);
                            int need = target_in - arena.deg[x];
                            if (need <= 0) continue;
                            cand_occ.clear();
                            for (int it = arena.adj_head[x]; it != -1; it = arena.adj_nxt[it]) {
                                int e = arena.adj_to_eid[it];
                                if (arena.to[e] != x) continue;
                                int frm = (arena.sub_u[e] == x) ? arena.sub_v[e] : arena.sub_u[e];
                                if (!arena.vis[frm] || arena.cur[frm] == e) continue;
                                cand_occ.push_back(tg.last_occurrence_le(arena.sub_orig_eid[e], te_cand));
                            }
                            assert((int)cand_occ.size() >= need);
                            nth_element(cand_occ.begin(), cand_occ.begin() + need - 1, cand_occ.end(), greater<int>());
                            if (cand_occ[need - 1] < tau) tau = cand_occ[need - 1];
                        }
                    }
                    for (int i = 0; i < qt; i++) arena.vis[arena.q_buf[i]] = 0;
                    last_tau = max(ts, tau);
                }

                for (int v : arena.K_verts) sub_id[v] = -1;
                return ok;
            };

            for (int ts = 1; ts <= t_max; ts++) {
                cur_ts = ts;
                if (ts > 1) {
                    for (int eid : tg.t_edge_ids[ts - 1]) {
                        int &p = e_ptr[eid];
                        const auto &et = tg.edge_times[eid];
                        while (p < (int)et.size() && et[p] < ts) p++;
                        first_occ[eid] = (p < (int)et.size()) ? et[p] : (t_max + 2);
                    }
                }
                if (events[ts].empty()) continue;

                for (size_t ei = 0; ei < events[ts].size(); ei++) {
                    int u = events[ts][ei];
                    if (cur_dt[u] > t_max) continue;

                    int ct_k = get_ct_k(u);
                    if (ct_k > t_max) {
                        if (cur_dt[u] != 0) {
                            dt[u][k].push_back({ts, t_max + 1});
                            index_entries++;
                        }
                        cur_dt[u] = t_max + 1;
                        continue;
                    }

                    int lb = max({ts, cur_dt[u], ct_k});
                    int ub = t_max + 1;
                    if (cfg.use_sandwich) ub = min(ub, get_ct_2k(u));
                    if (cfg.use_batch_share) {
                        if (ts <= wit_tau[u]) ub = min(ub, wit_te[u]);
                        if (cache_ts_tag[u] == ts) {
                            lb = max(lb, lb_cache[u]);
                            ub = min(ub, ub_cache[u]);
                        }
                    }

                    // Check 1: Cached Witness or Same-ts Component Bounds Collapse
                    if (cfg.use_batch_share && ((ts <= wit_tau[u] && lb >= wit_te[u]) || (cache_ts_tag[u] == ts && lb >= ub && ub <= t_max))) {
                        int exact_t = (ts <= wit_tau[u] && lb >= wit_te[u]) ? wit_te[u] : ub;
                        if (cur_dt[u] < exact_t) {
                            dt[u][k].push_back({ts, exact_t});
                            cur_dt[u] = exact_t;
                            index_entries++;
                        }
                        int nxt = ts + 1;
                        if (cfg.use_witness_jump && ts <= wit_tau[u] && wit_te[u] == exact_t)
                            nxt = max(nxt, wit_tau[u] + 1);
                        if (cfg.use_sandwich && cfg.use_witness_jump && get_ct_2k(u) == exact_t)
                            nxt = max(nxt, next_ts_2k(u));
                        if (nxt <= t_max) events[nxt].push_back(u);
                        skip_witness_share++;
                        continue;
                    }

                    // Check 2: Sandwich Exact Collapse
                    if (cfg.use_sandwich && lb >= ub && ub <= t_max) {
                        if (cur_dt[u] < lb) {
                            dt[u][k].push_back({ts, lb});
                            cur_dt[u] = lb;
                            index_entries++;
                        }
                        int nxt = cfg.use_witness_jump ? next_ts_2k(u) : (ts + 1);
                        if (nxt <= t_max) events[nxt].push_back(u);
                        skip_sandwich++;
                        continue;
                    }

                    if (lb > t_max) {
                        if (cur_dt[u] != 0) {
                            dt[u][k].push_back({ts, t_max + 1});
                            index_entries++;
                        }
                        cur_dt[u] = t_max + 1;
                        continue;
                    }

                    // Step 3: Probe lb first, else Galloping (Exponential) Search from lb + 1!
                    int new_dt = ub;
                    bool got_witness = false;
                    if (test_at(u, ts, lb, true)) {
                        new_dt = lb;
                        got_witness = true;
                    } else {
                        int lo = lb + 1, hi = min(t_max, ub - 1);
                        int step = 1;
                        while (lo <= hi) {
                            int probe = min(hi, lo + step - 1);
                            if (test_at(u, ts, probe, false)) {
                                new_dt = probe;
                                hi = probe - 1;
                                break;
                            } else {
                                lo = probe + 1;
                                step <<= 1;
                            }
                        }
                        while (lo <= hi) {
                            int mid = lo + (hi - lo) / 2;
                            if (test_at(u, ts, mid, false)) {
                                new_dt = mid;
                                hi = mid - 1;
                            } else {
                                lo = mid + 1;
                            }
                        }
                        if (new_dt > t_max) {
                            if (cur_dt[u] != 0) {
                                dt[u][k].push_back({ts, t_max + 1});
                                index_entries++;
                            }
                            cur_dt[u] = t_max + 1;
                            continue;
                        }
                        bool ok_w = test_at(u, ts, new_dt, true);
                        assert(ok_w);
                        got_witness = true;
                    }

                    // Step 4: Record jump, share witness across H, schedule jump to tau + 1
                    if (cur_dt[u] < new_dt) {
                        dt[u][k].push_back({ts, new_dt});
                        cur_dt[u] = new_dt;
                        index_entries++;
                    }
                    int nxt = ts + 1;
                    if (got_witness) {
                        if (cfg.use_batch_share) {
                            for (int w : last_H) {
                                if (ts > wit_tau[w] || new_dt < wit_te[w] || (new_dt == wit_te[w] && last_tau > wit_tau[w])) {
                                    wit_te[w] = new_dt;
                                    wit_tau[w] = last_tau;
                                }
                            }
                        }
                        if (cfg.use_witness_jump) nxt = last_tau + 1;
                    }
                    if (cfg.use_sandwich && cfg.use_witness_jump && get_ct_2k(u) == new_dt) {
                        nxt = max(nxt, next_ts_2k(u));
                    }
                    if (nxt <= t_max) events[nxt].push_back(u);
                }
                events[ts].clear();
            }
        }
        finalize_gt();
    }

    inline int query_dt(int u, int k, int ts) const {
        if (k <= 0) return ts;
        if (k >= (int)dt[u].size() || dt[u][k].empty()) return t_max + 1;
        const auto &vec = dt[u][k];
        auto it = upper_bound(vec.begin(), vec.end(), make_pair(ts, t_max + 10));
        if (it == vec.begin()) return t_max + 1;
        return (--it)->second;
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
        int lo = 1, hi = p_max, best_k = 0;
        while (lo <= hi) {
            int mid = (lo + hi) / 2;
            bool active = false;
            if (!gt[mid].empty()) {
                auto it = upper_bound(gt[mid].begin(), gt[mid].end(), make_pair(ts, t_max + 10));
                if (it != gt[mid].begin() && (--it)->second <= te) active = true;
            }
            if (active) { best_k = mid; lo = mid + 1; }
            else hi = mid - 1;
        }
        if (best_k == 0) return {0, {}};
        return {best_k, query_layer(ts, te, best_k)};
    }
};
