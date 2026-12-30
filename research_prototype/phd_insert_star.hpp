#pragma once
#include "phd_tracker.hpp"
#include <cstdint>
#include <cstring>

struct PHDInsertStar {
    int n = 0, t_max = 0, p_max = 0;
    vector<int> global_idn;
    vector<vector<vector<pair<int, int>>>> dt;
    vector<vector<pair<int, int>>> gt;
    long long index_entries = 0;
    long long active_sweeps = 0;
    long long skipped_ts_invariance = 0;
    long long insert_calls = 0;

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

    void build(const TemporalGraph &tg, const PHCIndexStar &phc, const PHDInsertConfig &cfg = {}) {
        n = tg.n; t_max = tg.t_max;
        TopWindowTracker top;
        top.init(tg);
        global_idn = top.idn;
        p_max = 0;
        for (int r : global_idn) p_max = max(p_max, r);
        dt.assign(n, {});
        for (int u = 0; u < n; u++) dt[u].resize(global_idn[u] + 1);

        int min_k = cfg.use_base_identity ? 2 : 1;
        if (cfg.use_base_identity) {
            for (int u = 0; u < n; u++) {
                if (global_idn[u] >= 1 && 1 < (int)phc.ct[u].size()) {
                    dt[u][1] = phc.ct[u][1];
                    index_entries += (long long)dt[u][1].size();
                }
            }
        }
        if (p_max < min_k) { finalize_gt(); return; }

        // last_dt[u * (p_max + 1) + k]
        int stride = p_max + 1;
        vector<int> last_dt(n * stride, -1);

        // Packed sorted first-occurrence array: (uint64_t(first_occ) << 32) | eid
        vector<int> e_ptr(tg.m_proj, 0);
        vector<uint64_t> sorted_occ;
        sorted_occ.reserve(tg.m_proj);
        for (int eid = 0; eid < tg.m_proj; eid++) {
            if (!tg.edge_times[eid].empty()) {
                sorted_occ.push_back((uint64_t(tg.edge_times[eid][0]) << 32) | uint32_t(eid));
            }
        }
        sort(sorted_occ.begin(), sorted_occ.end());
        size_t occ_head = 0;

        // Zero-allocation flat CSR arena for forward Insert sweep
        int max_m = tg.m_proj;
        vector<int> to(max_m, -1), indeg(n, 0), idn(n, 0);
        vector<int> adj_head(n, -1), adj_eid(2 * max_m + 2), adj_nxt(2 * max_m + 2);
        vector<int> parent_e(n, -1), parent_nd(n, -1), q_buf(n), touched_verts;
        vector<char> vis(n, 0), vert_active(n, 0);
        touched_verts.reserve(n);

        // Monotone CT_{min_k} pointers for O(1) C_2 subgraph pruning
        vector<int> ptr_ct_min(n, 0);
        auto get_ct_min = [&](int v, int ts) -> int {
            if (min_k >= (int)phc.ct[v].size() || phc.ct[v][min_k].empty()) return t_max + 1;
            const auto &vec = phc.ct[v][min_k];
            int &p = ptr_ct_min[v];
            while (p + 1 < (int)vec.size() && vec[p + 1].first <= ts) p++;
            return (vec[p].first <= ts) ? vec[p].second : (t_max + 1);
        };

        for (int ts = 1; ts <= t_max; ts++) {
            bool invariant_skip = false;
            int horizon_t = t_max;
            if (ts > 1) {
                // Check Theorem E start-time invariance & Reappearance Horizon M BEFORE updating top & last_dt
                invariant_skip = cfg.use_ts_skip && (min_k == 2);
                int max_reappear = ts;
                for (int eid : tg.t_edge_ids[ts - 1]) {
                    int a = tg.proj_edges[eid].first, b = tg.proj_edges[eid].second;
                    int &p = e_ptr[eid];
                    const auto &et = tg.edge_times[eid];
                    while (p < (int)et.size() && et[p] < ts) p++;
                    int next_t = (p < (int)et.size()) ? et[p] : (t_max + 2);

                    int dta = (min_k == 2 && global_idn[a] >= 2) ? last_dt[a * stride + 2] : ts;
                    int dtb = (min_k == 2 && global_idn[b] >= 2) ? last_dt[b * stride + 2] : ts;
                    if (dta == -1) dta = t_max + 1;
                    if (dtb == -1) dtb = t_max + 1;

                    if (dta <= t_max && dtb <= t_max) {
                        max_reappear = max(max_reappear, next_t);
                        if (invariant_skip) {
                            int req_te = max({ts, dta, dtb});
                            if (max(dta, dtb) < ts || next_t > req_te) {
                                invariant_skip = false;
                            }
                        }
                    }
                    top.expire_edge(eid);
                }
                if (cfg.use_ts_skip && min_k == 2) {
                    horizon_t = min(t_max, max_reappear);
                }

                // Update sorted_occ front elements (which had first_occ == ts - 1)
                while (occ_head < sorted_occ.size() && int(sorted_occ[occ_head] >> 32) < ts) {
                    int eid = int(sorted_occ[occ_head] & 0xFFFFFFFFu);
                    occ_head++;
                    int p = e_ptr[eid];
                    if (p < (int)tg.edge_times[eid].size()) {
                        uint64_t key = (uint64_t(tg.edge_times[eid][p]) << 32) | uint32_t(eid);
                        auto it = lower_bound(sorted_occ.begin() + occ_head, sorted_occ.end(), key);
                        size_t pos = (size_t)(it - sorted_occ.begin());
                        // Shift [occ_head .. pos-1] left by 1 into occ_head - 1
                        size_t cnt = pos - occ_head;
                        if (cnt > 0) {
                            memmove(&sorted_occ[occ_head - 1], &sorted_occ[occ_head], cnt * sizeof(uint64_t));
                        }
                        sorted_occ[pos - 1] = key;
                        occ_head--;
                    }
                }

                // Record any (ts, t_max + 1) expirations where top.idn[u] dropped!
                for (int u = 0; u < n; u++) {
                    for (int k = max(min_k, top.idn[u] + 1); k <= global_idn[u]; k++) {
                        int pos = u * stride + k;
                        if (last_dt[pos] != -1 && last_dt[pos] <= t_max) {
                            dt[u][k].push_back({ts, t_max + 1});
                            last_dt[pos] = t_max + 1;
                            index_entries++;
                        }
                    }
                }
            }

            if (invariant_skip) {
                skipped_ts_invariance++;
                continue;
            }

            // Count required level-ups >= min_k for early termination
            long long needed_ups = 0;
            for (int u = 0; u < n; u++) {
                if (top.idn[u] >= min_k) {
                    needed_ups += (top.idn[u] - min_k + 1);
                }
            }
            if (needed_ups == 0) break; // No vertex can reach min_k for any future ts >= current ts!

            active_sweeps++;
            int adj_ptr = 0;
            touched_verts.clear();
            long long got_ups = 0;

            auto add_edge_insert = [&](int eid, int cur_t) {
                int u = tg.proj_edges[eid].first, v = tg.proj_edges[eid].second;
                if (cfg.use_base_identity) {
                    // C_2 / Top-IDN vertex pruning: if either endpoint never reaches C_2 in [ts, t_max], skip!
                    if (get_ct_min(u, ts) > t_max || get_ct_min(v, ts) > t_max) return;
                }
                if (!vert_active[u]) { vert_active[u] = 1; touched_verts.push_back(u); }
                if (!vert_active[v]) { vert_active[v] = 1; touched_verts.push_back(v); }
                insert_calls++;

                if (idn[v] > idn[u]) swap(u, v);
                int r0 = idn[v];
                to[eid] = v;
                indeg[v]++;
                adj_eid[adj_ptr] = eid; adj_nxt[adj_ptr] = adj_head[u]; adj_head[u] = adj_ptr++;
                adj_eid[adj_ptr] = eid; adj_nxt[adj_ptr] = adj_head[v]; adj_head[v] = adj_ptr++;

                if (indeg[v] == r0) return;

                int qh = 0, qt = 0;
                vis[v] = 1;
                q_buf[qt++] = v;
                int found_s = -1;
                while (qh < qt && found_s == -1) {
                    int x = q_buf[qh++];
                    for (int it = adj_head[x]; it != -1; it = adj_nxt[it]) {
                        int ae = adj_eid[it];
                        if (to[ae] != x) continue;
                        int frm = (tg.proj_edges[ae].first == x) ? tg.proj_edges[ae].second : tg.proj_edges[ae].first;
                        if (vis[frm] || idn[frm] != r0) continue;
                        vis[frm] = 1;
                        parent_e[frm] = ae;
                        parent_nd[frm] = x;
                        q_buf[qt++] = frm;
                        if (indeg[frm] == r0 - 1) { found_s = frm; break; }
                    }
                }
                if (found_s != -1) {
                    int cur = found_s;
                    while (cur != v) {
                        int pe = parent_e[cur], nxt = parent_nd[cur];
                        indeg[nxt]--;
                        to[pe] = cur;
                        indeg[cur]++;
                        cur = nxt;
                    }
                    for (int i = 0; i < qt; i++) vis[q_buf[i]] = 0;
                } else {
                    int nk = r0 + 1;
                    for (int i = 0; i < qt; i++) {
                        int w = q_buf[i];
                        vis[w] = 0;
                        idn[w] = nk;
                        if (nk >= min_k && nk <= global_idn[w]) {
                            if (nk <= top.idn[w]) got_ups++;
                            int pos = w * stride + nk;
                            if (last_dt[pos] < cur_t) {
                                dt[w][nk].push_back({ts, cur_t});
                                last_dt[pos] = cur_t;
                                index_entries++;
                            }
                        }
                    }
                }
            };

            if (cfg.use_first_occ) {
                for (size_t idx = occ_head; idx < sorted_occ.size(); idx++) {
                    int cur_t = int(sorted_occ[idx] >> 32);
                    if (cur_t > horizon_t) break;
                    int eid = int(sorted_occ[idx] & 0xFFFFFFFFu);
                    add_edge_insert(eid, cur_t);
                    if (cfg.use_early_stop && got_ups >= needed_ups) break;
                }
            } else {
                vector<char> seen_e(tg.m_proj, 0);
                vector<int> seen_list;
                for (int t = ts; t <= t_max; t++) {
                    for (int eid : tg.t_edge_ids[t]) {
                        if (!seen_e[eid]) {
                            seen_e[eid] = 1;
                            seen_list.push_back(eid);
                            add_edge_insert(eid, t);
                        }
                    }
                    if (cfg.use_early_stop && got_ups >= needed_ups) break;
                }
            }

            // Clean only touched vertices in O(|touched|)
            for (int w : touched_verts) {
                adj_head[w] = -1;
                indeg[w] = 0;
                idn[w] = 0;
                vert_active[w] = 0;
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
