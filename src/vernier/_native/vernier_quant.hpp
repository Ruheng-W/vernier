#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace vernier {

struct MolRec {
    uint32_t cb_id;
    uint32_t umi_id;
    uint32_t g_eq_id;
    uint32_t t_eq_id; // UINT32_MAX if none
    uint8_t status;   // 0=spliced, 1=unspliced, 2=ambiguous
    float pep;
};

struct VecU32Hash {
    size_t operator()(const std::vector<uint32_t>& v) const noexcept {
        uint64_t h = 0xcbf29ce484222325ULL;
        for (uint32_t x : v) { h ^= x; h *= 0x100000001b3ULL; }
        return static_cast<size_t>(h);
    }
};

struct MolAccumulator {
    std::vector<std::string> cb_pool;
    std::unordered_map<std::string, uint32_t> cb_map;
    std::unordered_map<uint64_t, uint32_t> cb_u64_map;

    std::vector<std::string> umi_pool;
    std::unordered_map<std::string, uint32_t> umi_map;
    std::unordered_map<uint64_t, uint32_t> umi_u64_map; // fast 2-bit packed key for <= 28 bp ACGT UMIs!
    std::vector<uint64_t> umi_global_counts;

    static inline bool pack_dna_u64(const std::string& s, uint64_t& out) {
        if (s.size() > 28) return false;
        uint64_t v = uint64_t(s.size()) << 58;
        for (size_t i = 0; i < s.size(); ++i) {
            uint64_t b = 4;
            switch (s[i]) { case 'A': b = 0; break; case 'C': b = 1; break; case 'G': b = 2; break; case 'T': b = 3; break; default: return false; }
            v |= (b << (2 * i));
        }
        out = v;
        return true;
    }

    std::vector<std::vector<uint32_t>> gene_eq_pool;
    std::unordered_map<std::vector<uint32_t>, uint32_t, VecU32Hash> gene_eq_map;
    std::vector<uint32_t> single_gene_eq_id; // O(1) direct table for singleton gene hits (95% of reads!)

    std::vector<std::vector<uint32_t>> tx_eq_pool;
    std::unordered_map<std::vector<uint32_t>, uint32_t, VecU32Hash> tx_eq_map;
    std::vector<uint32_t> single_tx_eq_id;

    std::vector<MolRec> recs;

    uint32_t intern_cb(const std::string& s) {
        uint64_t pk = 0;
        if (pack_dna_u64(s, pk)) {
            auto [it, ins] = cb_u64_map.emplace(pk, static_cast<uint32_t>(cb_pool.size()));
            if (ins) cb_pool.push_back(s);
            return it->second;
        }
        auto [it, ins] = cb_map.emplace(s, static_cast<uint32_t>(cb_pool.size()));
        if (ins) cb_pool.push_back(s);
        return it->second;
    }
    uint32_t intern_umi(const std::string& s) {
        uint64_t pk = 0;
        if (pack_dna_u64(s, pk)) {
            auto [it, ins] = umi_u64_map.emplace(pk, static_cast<uint32_t>(umi_pool.size()));
            if (ins) { umi_pool.push_back(s); umi_global_counts.push_back(0); }
            umi_global_counts[it->second]++;
            return it->second;
        }
        auto [it, ins] = umi_map.emplace(s, static_cast<uint32_t>(umi_pool.size()));
        if (ins) { umi_pool.push_back(s); umi_global_counts.push_back(0); }
        umi_global_counts[it->second]++;
        return it->second;
    }
    uint32_t intern_gene_eq(const std::vector<uint32_t>& v) {
        if (v.size() == 1) {
            uint32_t g = v[0];
            if (g >= single_gene_eq_id.size()) single_gene_eq_id.resize(g + 1024, UINT32_MAX);
            uint32_t& id = single_gene_eq_id[g];
            if (id == UINT32_MAX) { id = static_cast<uint32_t>(gene_eq_pool.size()); gene_eq_pool.push_back(v); }
            return id;
        }
        auto [it, ins] = gene_eq_map.emplace(v, static_cast<uint32_t>(gene_eq_pool.size()));
        if (ins) gene_eq_pool.push_back(v);
        return it->second;
    }
    uint32_t intern_tx_eq(const std::vector<uint32_t>& v) {
        if (v.empty()) return UINT32_MAX;
        if (v.size() == 1) {
            uint32_t t = v[0];
            if (t >= single_tx_eq_id.size()) single_tx_eq_id.resize(t + 4096, UINT32_MAX);
            uint32_t& id = single_tx_eq_id[t];
            if (id == UINT32_MAX) { id = static_cast<uint32_t>(tx_eq_pool.size()); tx_eq_pool.push_back(v); }
            return id;
        }
        auto [it, ins] = tx_eq_map.emplace(v, static_cast<uint32_t>(tx_eq_pool.size()));
        if (ins) tx_eq_pool.push_back(v);
        return it->second;
    }
    void add(const std::string& cb, const std::string& umi,
             const std::vector<uint32_t>& genes, const std::vector<uint32_t>& txs,
             uint8_t status, float pep) {
        if (genes.empty()) return;
        uint32_t cid = intern_cb(cb);
        uint32_t uid = intern_umi(umi);
        uint32_t gid = intern_gene_eq(genes);
        uint32_t tid = intern_tx_eq(txs);
        recs.push_back({cid, uid, gid, tid, status, pep});
    }
};

struct CSRMatrix {
    uint32_t n_rows = 0;
    uint32_t n_cols = 0;
    std::vector<int64_t> indptr;
    std::vector<int32_t> indices;
    std::vector<float> data;
};

struct QuantResult {
    std::vector<std::string> obs_names;
    std::vector<int64_t> obs_reads;
    std::vector<float> obs_umis;
    std::vector<int64_t> obs_genes;
    std::vector<float> obs_pep;
    std::vector<float> obs_p_cell;
    CSRMatrix X_tot, X_spl, X_uns, X_amb, X_iso;
    double umi_m_eff = 0.0;
    double quant_sec = 0.0;
};

static inline int edit_dist_le1(const std::string& a, const std::string& b, bool allow_indel) {
    int la = static_cast<int>(a.size()), lb = static_cast<int>(b.size());
    if (std::abs(la - lb) > (allow_indel ? 1 : 0)) return 2;
    if (la == lb) {
        int d = 0;
        for (int i = 0; i < la; ++i) {
            if (a[i] != b[i] && ++d > 1) return 2;
        }
        return d;
    }
    const std::string& s1 = (la < lb) ? a : b;
    const std::string& s2 = (la < lb) ? b : a;
    int i = 0, j = 0, diff = 0;
    int l1 = static_cast<int>(s1.size()), l2 = static_cast<int>(s2.size());
    while (i < l1 && j < l2) {
        if (s1[i] == s2[j]) { ++i; ++j; }
        else { if (++diff > 1) return 2; ++j; }
    }
    return 1;
}

// Monotone-verified SQUAREM per-cell EM over compact sorted equivalence classes
struct EqItem {
    std::vector<uint32_t> genes;
    double count = 0.0;
};

static inline void squarem_per_cell_em(
    const std::vector<EqItem>& items_in,
    std::vector<std::pair<uint32_t, double>>& out_counts,
    std::unordered_map<uint32_t, double>& out_theta,
    double tol = 1e-3,
    int max_iter = 200
) {
    out_counts.clear(); out_theta.clear();
    if (items_in.empty()) return;

    bool all_single = true;
    double tot = 0.0;
    for (const auto& it : items_in) {
        tot += it.count;
        if (it.genes.size() != 1) all_single = false;
    }
    if (tot <= 0.0) return;

    if (all_single) {
        out_counts.reserve(items_in.size());
        for (const auto& it : items_in) {
            out_counts.push_back({it.genes[0], it.count});
            out_theta[it.genes[0]] = it.count / tot;
        }
        std::sort(out_counts.begin(), out_counts.end());
        return;
    }

    std::vector<uint32_t> genes_set;
    for (const auto& it : items_in) genes_set.insert(genes_set.end(), it.genes.begin(), it.genes.end());
    std::sort(genes_set.begin(), genes_set.end());
    genes_set.erase(std::unique(genes_set.begin(), genes_set.end()), genes_set.end());
    const size_t G = genes_set.size();

    std::unordered_map<uint32_t, uint32_t> g2i;
    g2i.reserve(G * 2);
    for (size_t i = 0; i < G; ++i) g2i[genes_set[i]] = static_cast<uint32_t>(i);

    std::vector<std::pair<std::vector<uint32_t>, double>> items;
    items.reserve(items_in.size());
    for (const auto& it : items_in) {
        std::vector<uint32_t> idxs; idxs.reserve(it.genes.size());
        for (uint32_t g : it.genes) idxs.push_back(g2i[g]);
        items.push_back({std::move(idxs), it.count});
    }

    std::vector<double> theta(G, 1.0 / double(G));
    std::vector<double> t1(G), t2(G), t_prop(G), t_cand(G);

    auto loglik = [&](const std::vector<double>& th) -> double {
        double ll = 0.0;
        for (const auto& [idxs, c] : items) {
            double s = 0.0;
            for (uint32_t k : idxs) s += th[k];
            ll += c * std::log(std::max(1e-300, s));
        }
        return ll;
    };

    auto em_step = [&](const std::vector<double>& th, std::vector<double>& dst) {
        dst.assign(G, 0.0);
        for (const auto& [idxs, c] : items) {
            if (idxs.size() == 1) dst[idxs[0]] += c;
            else {
                double s = 0.0;
                for (uint32_t k : idxs) s += th[k];
                if (s > 1e-30) {
                    double inv = c / s;
                    for (uint32_t k : idxs) dst[k] += th[k] * inv;
                } else {
                    double w = c / double(idxs.size());
                    for (uint32_t k : idxs) dst[k] += w;
                }
            }
        }
        double sum = 0.0;
        for (double x : dst) sum += x;
        double inv_s = 1.0 / std::max(1e-30, sum);
        for (double& x : dst) x *= inv_s;
    };

    auto max_diff_mol = [&](const std::vector<double>& a, const std::vector<double>& b) -> double {
        double md = 0.0;
        for (size_t i = 0; i < G; ++i) md = std::max(md, std::abs(a[i] - b[i]));
        return md * tot;
    };

    for (int it = 0; it < max_iter; ++it) {
        em_step(theta, t1);
        if (max_diff_mol(t1, theta) < tol) { theta = t1; break; }
        em_step(t1, t2);
        if (max_diff_mol(t2, t1) < tol) { theta = t2; break; }

        double rr = 0.0, vv = 0.0;
        for (size_t i = 0; i < G; ++i) {
            double r = t1[i] - theta[i];
            double v = (t2[i] - t1[i]) - r;
            rr += r * r; vv += v * v;
        }
        std::vector<double>* next_p = &t2;
        if (vv > 1e-24) {
            double alpha = std::clamp(-std::sqrt(rr / vv), -10.0, -1.0);
            double s_prop = 0.0;
            for (size_t i = 0; i < G; ++i) {
                double r = t1[i] - theta[i];
                double v = (t2[i] - t1[i]) - r;
                double val = std::max(0.0, theta[i] - 2.0 * alpha * r + alpha * alpha * v);
                t_prop[i] = val; s_prop += val;
            }
            if (s_prop > 0.0) {
                double inv_s = 1.0 / s_prop;
                for (double& x : t_prop) x *= inv_s;
                em_step(t_prop, t_cand);
                if (loglik(t_cand) >= loglik(t2) - 1e-12) next_p = &t_cand;
            }
        }
        if (max_diff_mol(*next_p, theta) < tol) { theta = *next_p; break; }
        theta = *next_p;
    }

    out_counts.reserve(G);
    out_theta.reserve(G * 2);
    for (size_t i = 0; i < G; ++i) {
        out_theta[genes_set[i]] = theta[i];
        double val = theta[i] * tot;
        if (val > 1e-9) out_counts.push_back({genes_set[i], val});
    }
}

static inline QuantResult run_native_quantification(
    const MolAccumulator& acc,
    uint32_t n_genes,
    uint32_t n_txs,
    bool allow_indel_umi,
    const std::unordered_set<std::string>* whitelist,
    bool apply_renyi2,
    int nt
) {
    (void)nt;
    double t0 = omp_get_wtime();
    QuantResult qr;
    qr.X_tot.n_cols = qr.X_spl.n_cols = qr.X_uns.n_cols = qr.X_amb.n_cols = n_genes;
    qr.X_iso.n_cols = n_txs;
    if (acc.recs.empty()) {
        qr.X_tot.indptr = qr.X_spl.indptr = qr.X_uns.indptr = qr.X_amb.indptr = qr.X_iso.indptr = {0};
        return qr;
    }

    const size_t n_raw_cb = acc.cb_pool.size();
    std::vector<std::vector<uint32_t>> raw_cb_rec_idx(n_raw_cb);
    for (size_t i = 0; i < acc.recs.size(); ++i) raw_cb_rec_idx[acc.recs[i].cb_id].push_back(static_cast<uint32_t>(i));

    // Order-independent Renyi-2 effective UMI cardinality M_eff using modal UMI length
    bool has_umi = false;
    std::unordered_map<size_t, uint64_t> len_cnts;
    double base_cnts[4] = {0, 0, 0, 0};
    for (size_t ui = 0; ui < acc.umi_pool.size(); ++ui) {
        const std::string& u = acc.umi_pool[ui];
        if (u.empty()) continue;
        has_umi = true;
        uint64_t c = acc.umi_global_counts[ui];
        len_cnts[u.size()] += c;
        for (char ch : u) {
            if (ch == 'A') base_cnts[0] += c;
            else if (ch == 'C') base_cnts[1] += c;
            else if (ch == 'G') base_cnts[2] += c;
            else if (ch == 'T') base_cnts[3] += c;
        }
    }
    double m_eff = 0.0;
    size_t modal_umi_len = 10;
    if (has_umi && !len_cnts.empty()) {
        uint64_t best_c = 0;
        for (const auto& [L, c] : len_cnts) {
            if (c > best_c || (c == best_c && L > modal_umi_len)) { best_c = c; modal_umi_len = L; }
        }
        double tot_b = base_cnts[0] + base_cnts[1] + base_cnts[2] + base_cnts[3];
        if (tot_b > 0) {
            double p2 = 0.0;
            for (int b = 0; b < 4; ++b) { double pb = base_cnts[b] / tot_b; p2 += pb * pb; }
            m_eff = std::pow(1.0 / std::max(0.25, p2), double(modal_umi_len));
        } else m_eff = std::pow(4.0, double(modal_umi_len));
    }
    qr.umi_m_eff = m_eff;

    // 1. Barcode Deconvolution (whitelist or whitelist-free shared-(gene,UMI) + edit-1 sub/indel)
    // Canonical order of raw CBs: (-read_count, cb_string)
    std::vector<uint32_t> cb_order(n_raw_cb);
    std::iota(cb_order.begin(), cb_order.end(), 0);
    std::sort(cb_order.begin(), cb_order.end(), [&](uint32_t a, uint32_t b) {
        size_t ca = raw_cb_rec_idx[a].size(), cb_ = raw_cb_rec_idx[b].size();
        return (ca != cb_) ? (ca > cb_) : (acc.cb_pool[a] < acc.cb_pool[b]);
    });

    std::vector<uint32_t> cb_target(n_raw_cb);
    std::iota(cb_target.begin(), cb_target.end(), 0);
    std::vector<std::string> cb_override_str(n_raw_cb);

    if (whitelist != nullptr && !whitelist->empty()) {
        #pragma omp parallel for num_threads(nt) schedule(dynamic, 64)
        for (size_t i = 0; i < n_raw_cb; ++i) {
            const std::string& cb = acc.cb_pool[i];
            if (whitelist->count(cb)) continue;
            std::string cand = cb;
            bool found = false;
            for (size_t p = 0; p < cb.size() && !found; ++p) {
                char orig = cb[p];
                for (char b : {'A', 'C', 'G', 'T'}) {
                    if (b == orig) continue;
                    cand[p] = b;
                    if (whitelist->count(cand)) { cb_override_str[i] = cand; found = true; break; }
                }
                cand[p] = orig;
            }
        }
    } else if (n_raw_cb > 1) {
        // Identify candidate parent CBs (>= 10 reads)
        std::vector<uint32_t> parents;
        for (uint32_t cid : cb_order) if (raw_cb_rec_idx[cid].size() >= 10) parents.push_back(cid);

        if (!parents.empty()) {
            std::unordered_map<std::string, uint32_t> parent_exact;
            parent_exact.reserve(parents.size() * 2);
            std::unordered_map<std::string, std::vector<uint32_t>> sub_idx, del_idx;
            sub_idx.reserve(parents.size() * 16);
            if (allow_indel_umi) del_idx.reserve(parents.size() * 16);

            // Build parent molecule sets ((first_gene << 32) | umi_id) for O(1) shared-molecule overlap!
            std::vector<std::unordered_set<uint64_t>> parent_mols(parents.size());
            std::unordered_map<uint32_t, uint32_t> cid_to_pidx;
            cid_to_pidx.reserve(parents.size() * 2);
            for (uint32_t pi = 0; pi < parents.size(); ++pi) {
                uint32_t cid = parents[pi];
                cid_to_pidx[cid] = pi;
                const std::string& s = acc.cb_pool[cid];
                parent_exact[s] = cid;
                for (size_t p = 0; p < s.size(); ++p) {
                    std::string m = s; m[p] = '*';
                    sub_idx[m].push_back(cid);
                    if (allow_indel_umi) {
                        std::string d = s.substr(0, p) + s.substr(p + 1);
                        del_idx[d].push_back(cid);
                    }
                }
            }

            if (has_umi) {
                #pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
                for (size_t pi = 0; pi < parents.size(); ++pi) {
                    uint32_t cid = parents[pi];
                    auto& pm = parent_mols[pi];
                    pm.reserve(raw_cb_rec_idx[cid].size());
                    for (uint32_t ri : raw_cb_rec_idx[cid]) {
                        const auto& rec = acc.recs[ri];
                        if (!acc.umi_pool[rec.umi_id].empty()) {
                            uint64_t mk = (uint64_t(acc.gene_eq_pool[rec.g_eq_id][0]) << 32) | uint64_t(rec.umi_id);
                            pm.insert(mk);
                        }
                    }
                }
            }

            std::unordered_set<uint32_t> est_genes;
            for (size_t pi = 0; pi < std::min<size_t>(parents.size(), 500); ++pi) {
                for (uint32_t ri : raw_cb_rec_idx[parents[pi]])
                    est_genes.insert(acc.gene_eq_pool[acc.recs[ri].g_eq_id][0]);
            }
            double n_genes_est = std::max(100.0, double(est_genes.size()));
            double p_mol_bg = 1.0 / std::max(1e4, n_genes_est * std::pow(4.0, double(std::max<size_t>(6, modal_umi_len))));

            // Parallel candidate scoring (deterministic canonical tie-break!)
            std::vector<uint32_t> direct_parent(n_raw_cb);
            std::iota(direct_parent.begin(), direct_parent.end(), 0);

            #pragma omp parallel for num_threads(nt) schedule(dynamic, 64)
            for (size_t oi = 0; oi < n_raw_cb; ++oi) {
                uint32_t cid = cb_order[oi];
                size_t n_c = raw_cb_rec_idx[cid].size();
                const std::string& cb = acc.cb_pool[cid];
                std::vector<uint32_t> cands;
                std::string tmp = cb;
                for (size_t p = 0; p < cb.size(); ++p) {
                    char orig = tmp[p]; tmp[p] = '*';
                    auto it = sub_idx.find(tmp);
                    if (it != sub_idx.end()) {
                        for (uint32_t pc : it->second) if (raw_cb_rec_idx[pc].size() > n_c) cands.push_back(pc);
                    }
                    tmp[p] = orig;
                }
                if (allow_indel_umi) {
                    auto itd = del_idx.find(cb);
                    if (itd != del_idx.end()) {
                        for (uint32_t pc : itd->second) if (raw_cb_rec_idx[pc].size() > n_c) cands.push_back(pc);
                    }
                    for (size_t p = 0; p < cb.size(); ++p) {
                        std::string del1 = cb.substr(0, p) + cb.substr(p + 1);
                        auto ite = parent_exact.find(del1);
                        if (ite != parent_exact.end() && raw_cb_rec_idx[ite->second].size() > n_c) cands.push_back(ite->second);
                    }
                }
                if (cands.empty()) continue;
                std::sort(cands.begin(), cands.end(), [&](uint32_t a, uint32_t b) { return acc.cb_pool[a] < acc.cb_pool[b]; });
                cands.erase(std::unique(cands.begin(), cands.end()), cands.end());

                if (!has_umi) {
                    if (n_c == 1) {
                        size_t best_n = 0; uint32_t best_p = cid;
                        for (uint32_t pc : cands) {
                            size_t np = raw_cb_rec_idx[pc].size();
                            if (np >= 500 && np > best_n) { best_n = np; best_p = pc; }
                        }
                        direct_parent[cid] = best_p;
                    }
                    continue;
                }

                std::unordered_set<uint64_t> child_mols;
                child_mols.reserve(n_c);
                for (uint32_t ri : raw_cb_rec_idx[cid]) {
                    const auto& rec = acc.recs[ri];
                    if (!acc.umi_pool[rec.umi_id].empty()) {
                        child_mols.insert((uint64_t(acc.gene_eq_pool[rec.g_eq_id][0]) << 32) | uint64_t(rec.umi_id));
                    }
                }
                uint32_t best_p = cid;
                double best_lbf = 0.0;
                for (uint32_t pc : cands) {
                    size_t n_p = raw_cb_rec_idx[pc].size();
                    const auto& pm = parent_mols[cid_to_pidx[pc]];
                    size_t ov = 0;
                    for (uint64_t mk : child_mols) if (pm.count(mk)) ov++;
                    double lbf_mol = (ov > 0)
                        ? (double(ov) * std::log(1.0 / std::max(1e-12, p_mol_bg * std::max<size_t>(1, pm.size()))) - double(child_mols.size() - ov) * 1.5)
                        : ((n_c == 1) ? -4.0 : -15.0);
                    double lbf_prior = std::log(std::max(1e-6, double(n_p) / std::max(1.0, 20.0 * double(n_c))));
                    double lbf = lbf_prior + lbf_mol;
                    if (lbf > best_lbf) { best_lbf = lbf; best_p = pc; }
                }
                direct_parent[cid] = best_p;
            }
            // Path-compress deterministically in descending count order
            for (uint32_t cid : cb_order) {
                uint32_t p = direct_parent[cid];
                cb_target[cid] = (p == cid) ? cid : cb_target[p];
            }
        }
    }

    // 2. Regroup all molecule records by final corrected CB string (canonical sorted order!)
    std::unordered_map<std::string, std::vector<uint32_t>> final_groups;
    final_groups.reserve(n_raw_cb);
    for (size_t cid = 0; cid < n_raw_cb; ++cid) {
        const std::string& key = !cb_override_str[cid].empty() ? cb_override_str[cid] : acc.cb_pool[cb_target[cid]];
        auto& dst = final_groups[key];
        const auto& src = raw_cb_rec_idx[cid];
        dst.insert(dst.end(), src.begin(), src.end());
    }
    qr.obs_names.reserve(final_groups.size());
    for (const auto& kv : final_groups) qr.obs_names.push_back(kv.first);
    std::sort(qr.obs_names.begin(), qr.obs_names.end());

    const size_t n_cells = qr.obs_names.size();
    std::vector<std::vector<uint32_t>> cell_rec_lists(n_cells);
    for (size_t ci = 0; ci < n_cells; ++ci) cell_rec_lists[ci] = std::move(final_groups[qr.obs_names[ci]]);
    final_groups.clear();

    // 3. Parallel Per-Cell Gene-Overlap Connected-Component Directional UMI Dedup + Monotone SQUAREM EM!
    qr.obs_reads.assign(n_cells, 0);
    qr.obs_umis.assign(n_cells, 0.0f);
    qr.obs_genes.assign(n_cells, 0);
    qr.obs_pep.assign(n_cells, 0.0f);

    struct CellOut {
        std::vector<std::pair<uint32_t, float>> tot, spl, uns, amb, iso;
    };
    std::vector<CellOut> cell_outs(n_cells);

    #pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
    for (size_t ci = 0; ci < n_cells; ++ci) {
        const auto& ridxs = cell_rec_lists[ci];
        qr.obs_reads[ci] = static_cast<int64_t>(ridxs.size());
        double pep_sum = 0.0;
        for (uint32_t ri : ridxs) pep_sum += acc.recs[ri].pep;
        qr.obs_pep[ci] = static_cast<float>(pep_sum / std::max<size_t>(1, ridxs.size()));

        std::unordered_map<std::vector<uint32_t>, double, VecU32Hash> eq_tot, eq_s, eq_u, eq_a, eq_tx;

        if (!has_umi) {
            for (uint32_t ri : ridxs) {
                const auto& r = acc.recs[ri];
                const auto& gv = acc.gene_eq_pool[r.g_eq_id];
                eq_tot[gv] += 1.0;
                if (r.status == 0) eq_s[gv] += 1.0;
                else if (r.status == 1) eq_u[gv] += 1.0;
                else eq_a[gv] += 1.0;
                if (r.t_eq_id != UINT32_MAX) eq_tx[acc.tx_eq_pool[r.t_eq_id]] += 1.0;
            }
        } else {
            // Group reads by umi_id first
            std::unordered_map<uint32_t, std::vector<uint32_t>> by_umi;
            by_umi.reserve(ridxs.size());
            for (uint32_t ri : ridxs) by_umi[acc.recs[ri].umi_id].push_back(ri);

            struct PreMol {
                uint32_t umi_id;
                uint32_t orig_cnt;
                std::vector<uint32_t> g_union;
                std::vector<uint32_t> rec_ids;
            };
            std::vector<PreMol> pre_mols;
            pre_mols.reserve(by_umi.size());

            // Partition each UMI into connected components of OVERLAPPING gene equivalence classes!
            for (auto& [uid, u_recs] : by_umi) {
                if (u_recs.size() == 1) {
                    pre_mols.push_back({uid, 1, acc.gene_eq_pool[acc.recs[u_recs[0]].g_eq_id], std::move(u_recs)});
                    continue;
                }
                // Deterministic canonical sort of reads inside UMI by (gene_eq, tx_eq, status)
                std::sort(u_recs.begin(), u_recs.end(), [&](uint32_t a, uint32_t b) {
                    const auto& ra = acc.recs[a]; const auto& rb = acc.recs[b];
                    if (acc.gene_eq_pool[ra.g_eq_id] != acc.gene_eq_pool[rb.g_eq_id])
                        return acc.gene_eq_pool[ra.g_eq_id] < acc.gene_eq_pool[rb.g_eq_id];
                    return ra.status < rb.status;
                });
                std::vector<std::pair<std::vector<uint32_t>, std::vector<uint32_t>>> comps;
                for (uint32_t ri : u_recs) {
                    const auto& gv = acc.gene_eq_pool[acc.recs[ri].g_eq_id];
                    std::vector<size_t> hit_idx;
                    for (size_t k = 0; k < comps.size(); ++k) {
                        // Sorted vector intersection check
                        const auto& cg = comps[k].first;
                        size_t a = 0, b = 0; bool ov = false;
                        while (a < cg.size() && b < gv.size()) {
                            if (cg[a] == gv[b]) { ov = true; break; }
                            if (cg[a] < gv[b]) ++a; else ++b;
                        }
                        if (ov) hit_idx.push_back(k);
                    }
                    if (hit_idx.empty()) {
                        comps.push_back({gv, {ri}});
                    } else {
                        auto& bg = comps[hit_idx[0]].first;
                        auto& br = comps[hit_idx[0]].second;
                        bg.insert(bg.end(), gv.begin(), gv.end());
                        br.push_back(ri);
                        for (size_t hi = hit_idx.size(); hi-- > 1; ) {
                            size_t ei = hit_idx[hi];
                            bg.insert(bg.end(), comps[ei].first.begin(), comps[ei].first.end());
                            br.insert(br.end(), comps[ei].second.begin(), comps[ei].second.end());
                            comps.erase(comps.begin() + ei);
                        }
                        std::sort(bg.begin(), bg.end());
                        bg.erase(std::unique(bg.begin(), bg.end()), bg.end());
                    }
                }
                for (auto& [cg, cr] : comps) {
                    pre_mols.push_back({uid, static_cast<uint32_t>(cr.size()), std::move(cg), std::move(cr)});
                }
            }

            // Canonical sort by (-orig_cnt, umi_string, g_union)
            std::sort(pre_mols.begin(), pre_mols.end(), [&](const PreMol& a, const PreMol& b) {
                if (a.orig_cnt != b.orig_cnt) return a.orig_cnt > b.orig_cnt;
                if (a.umi_id != b.umi_id) return acc.umi_pool[a.umi_id] < acc.umi_pool[b.umi_id];
                return a.g_union < b.g_union;
            });

            // O(U * L_umi) 1-edit wildcard directional adjacency UMI clustering (merges ONLY overlapping gene sets!)
            struct MolCluster {
                uint32_t rep_umi;
                uint32_t orig_cnt; // frozen!
                std::vector<uint32_t> g_union;
                std::vector<uint32_t> rec_ids;
            };
            std::vector<MolCluster> mols;
            mols.reserve(pre_mols.size());
            std::unordered_map<std::string, std::vector<uint32_t>> sub_idx, del_idx, exact_idx;
            sub_idx.reserve(pre_mols.size() * 4 + 16);
            if (allow_indel_umi) {
                del_idx.reserve(pre_mols.size() * 4 + 16);
                exact_idx.reserve(pre_mols.size() + 16);
            }
            auto shares_gene = [](const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) -> bool {
                size_t i = 0, j = 0;
                while (i < a.size() && j < b.size()) {
                    if (a[i] == b[j]) return true;
                    if (a[i] < b[j]) ++i; else ++j;
                }
                return false;
            };
            std::vector<uint32_t> cand_mids;

            for (auto& pm : pre_mols) {
                cand_mids.clear();
                const std::string& u_str = acc.umi_pool[pm.umi_id];
                if (!u_str.empty()) {
                    std::string key = u_str;
                    for (size_t i = 0; i < u_str.size(); ++i) {
                        char orig = key[i];
                        key[i] = '*';
                        auto it = sub_idx.find(key);
                        if (it != sub_idx.end()) cand_mids.insert(cand_mids.end(), it->second.begin(), it->second.end());
                        key[i] = orig;
                    }
                    if (allow_indel_umi) {
                        auto itd = del_idx.find(u_str);
                        if (itd != del_idx.end()) cand_mids.insert(cand_mids.end(), itd->second.begin(), itd->second.end());
                        for (size_t i = 0; i < u_str.size(); ++i) {
                            auto ite = exact_idx.find(u_str.substr(0, i) + u_str.substr(i + 1));
                            if (ite != exact_idx.end()) cand_mids.insert(cand_mids.end(), ite->second.begin(), ite->second.end());
                        }
                    }
                }
                int32_t merged_mid = -1;
                uint32_t best_cnt = 0;
                uint32_t req_parent = std::max<uint32_t>(2, 2 * pm.orig_cnt - 1);
                if (!cand_mids.empty()) {
                    if (cand_mids.size() > 1) {
                        std::sort(cand_mids.begin(), cand_mids.end());
                        cand_mids.erase(std::unique(cand_mids.begin(), cand_mids.end()), cand_mids.end());
                    }
                    for (uint32_t mid : cand_mids) {
                        const auto& m = mols[mid];
                        if (m.orig_cnt >= req_parent && m.orig_cnt > best_cnt && shares_gene(pm.g_union, m.g_union)) {
                            best_cnt = m.orig_cnt;
                            merged_mid = static_cast<int32_t>(mid);
                        }
                    }
                }
                if (merged_mid >= 0) {
                    auto& dst = mols[merged_mid].rec_ids;
                    dst.insert(dst.end(), pm.rec_ids.begin(), pm.rec_ids.end());
                } else {
                    uint32_t mid = static_cast<uint32_t>(mols.size());
                    mols.push_back({pm.umi_id, pm.orig_cnt, std::move(pm.g_union), std::move(pm.rec_ids)});
                    if (!u_str.empty()) {
                        std::string key = u_str;
                        for (size_t i = 0; i < u_str.size(); ++i) {
                            char orig = key[i];
                            key[i] = '*';
                            sub_idx[key].push_back(mid);
                            key[i] = orig;
                        }
                        if (allow_indel_umi) {
                            exact_idx[u_str].push_back(mid);
                            for (size_t i = 0; i < u_str.size(); ++i) {
                                del_idx[u_str.substr(0, i) + u_str.substr(i + 1)].push_back(mid);
                            }
                        }
                    }
                }
            }

            // Build molecule equivalence classes (exact order-independent intersection or sorted-union fallback!)
            for (const auto& m : mols) {
                std::vector<uint32_t> inter = acc.gene_eq_pool[acc.recs[m.rec_ids[0]].g_eq_id];
                std::vector<uint32_t> tmp;
                uint32_t sv[3] = {0, 0, 0};
                std::vector<uint32_t> t_inter;
                bool has_tx = false;
                for (uint32_t ri : m.rec_ids) {
                    const auto& r = acc.recs[ri];
                    sv[r.status]++;
                    const auto& gv = acc.gene_eq_pool[r.g_eq_id];
                    tmp.clear();
                    std::set_intersection(inter.begin(), inter.end(), gv.begin(), gv.end(), std::back_inserter(tmp));
                    inter.swap(tmp);
                    if (r.t_eq_id != UINT32_MAX) {
                        const auto& tv = acc.tx_eq_pool[r.t_eq_id];
                        if (!has_tx) { t_inter = tv; has_tx = true; }
                        else {
                            tmp.clear();
                            std::set_intersection(t_inter.begin(), t_inter.end(), tv.begin(), tv.end(), std::back_inserter(tmp));
                            t_inter.swap(tmp);
                        }
                    }
                }
                if (inter.empty()) {
                    for (uint32_t ri : m.rec_ids) {
                        const auto& gv = acc.gene_eq_pool[acc.recs[ri].g_eq_id];
                        inter.insert(inter.end(), gv.begin(), gv.end());
                    }
                    std::sort(inter.begin(), inter.end());
                    inter.erase(std::unique(inter.begin(), inter.end()), inter.end());
                }
                eq_tot[inter] += 1.0;
                if (sv[0] > 0) eq_s[inter] += 1.0;
                else if (sv[1] > 0) eq_u[inter] += 1.0;
                else eq_a[inter] += 1.0;
                if (has_tx) {
                    if (t_inter.empty()) {
                        for (uint32_t ri : m.rec_ids) {
                            if (acc.recs[ri].t_eq_id != UINT32_MAX) {
                                const auto& tv = acc.tx_eq_pool[acc.recs[ri].t_eq_id];
                                t_inter.insert(t_inter.end(), tv.begin(), tv.end());
                            }
                        }
                        std::sort(t_inter.begin(), t_inter.end());
                        t_inter.erase(std::unique(t_inter.begin(), t_inter.end()), t_inter.end());
                    }
                    if (!t_inter.empty()) eq_tx[t_inter] += 1.0;
                }
            }
        }

        // Convert to sorted EqItem vectors for deterministic EM
        auto map_to_items = [](const std::unordered_map<std::vector<uint32_t>, double, VecU32Hash>& mp) {
            std::vector<EqItem> out; out.reserve(mp.size());
            for (const auto& [gv, c] : mp) out.push_back({gv, c});
            std::sort(out.begin(), out.end(), [](const EqItem& a, const EqItem& b) { return a.genes < b.genes; });
            return out;
        };

        std::vector<std::pair<uint32_t, double>> g_tot, t_tot;
        std::unordered_map<uint32_t, double> theta_g, theta_t;
        squarem_per_cell_em(map_to_items(eq_tot), g_tot, theta_g);
        squarem_per_cell_em(map_to_items(eq_tx), t_tot, theta_t);

        auto project_layer = [&](const std::unordered_map<std::vector<uint32_t>, double, VecU32Hash>& sub) {
            std::unordered_map<uint32_t, double> acc_m;
            for (const auto& [eq, c] : sub) {
                if (eq.size() == 1) acc_m[eq[0]] += c;
                else {
                    double s = 0.0;
                    for (uint32_t g : eq) { auto it = theta_g.find(g); if (it != theta_g.end()) s += it->second; }
                    if (s > 1e-30) {
                        double inv = c / s;
                        for (uint32_t g : eq) {
                            auto it = theta_g.find(g);
                            if (it != theta_g.end() && it->second * inv > 1e-12) acc_m[g] += it->second * inv;
                        }
                    } else {
                        double w = c / double(eq.size());
                        for (uint32_t g : eq) acc_m[g] += w;
                    }
                }
            }
            return acc_m;
        };

        auto g_spl = project_layer(eq_s);
        auto g_uns = project_layer(eq_u);
        auto g_amb = project_layer(eq_a);
        // Compute g_tot via exact same converged E-step projection as S/U/A -> exact conservation S+U+A == X to ~1e-7!
        auto g_tot_map = project_layer(eq_tot);
        g_tot.clear(); g_tot.reserve(g_tot_map.size());
        for (const auto& [g, v] : g_tot_map) if (v > 1e-12) g_tot.push_back({g, v});
        std::sort(g_tot.begin(), g_tot.end());

        // Renyi-2 saturation inversion when triggered
        if (apply_renyi2 && has_umi && m_eff > 100.0) {
            for (auto& [g, u_obs] : g_tot) {
                if (u_obs > 0.01 * m_eff) {
                    double u_corr = -m_eff * std::log(std::max(1e-6, 1.0 - std::min(0.999, u_obs / m_eff)));
                    double ratio = u_corr / std::max(1e-9, u_obs);
                    u_obs = u_corr;
                    if (auto it = g_spl.find(g); it != g_spl.end()) it->second *= ratio;
                    if (auto it = g_uns.find(g); it != g_uns.end()) it->second *= ratio;
                    if (auto it = g_amb.find(g); it != g_amb.end()) it->second *= ratio;
                }
            }
        }

        auto& co = cell_outs[ci];
        double tot_u = 0.0;
        co.tot.reserve(g_tot.size());
        for (const auto& [g, v] : g_tot) { tot_u += v; co.tot.push_back({g, static_cast<float>(v)}); }
        qr.obs_umis[ci] = static_cast<float>(tot_u);
        qr.obs_genes[ci] = static_cast<int64_t>(g_tot.size());

        auto sort_map = [](const std::unordered_map<uint32_t, double>& mp, std::vector<std::pair<uint32_t, float>>& dst) {
            dst.reserve(mp.size());
            for (const auto& [g, v] : mp) if (v > 1e-9) dst.push_back({g, static_cast<float>(v)});
            std::sort(dst.begin(), dst.end());
        };
        sort_map(g_spl, co.spl);
        sort_map(g_uns, co.uns);
        sort_map(g_amb, co.amb);
        co.iso.reserve(t_tot.size());
        for (const auto& [t, v] : t_tot) co.iso.push_back({t, static_cast<float>(v)});
    }

    // 4. Assemble exact CSR matrices (X_tot, X_spl, X_uns, X_amb, X_iso)
    auto build_csr = [&](CSRMatrix& M, auto getter) {
        M.n_rows = static_cast<uint32_t>(n_cells);
        M.indptr.assign(n_cells + 1, 0);
        size_t nnz = 0;
        for (size_t ci = 0; ci < n_cells; ++ci) { nnz += getter(cell_outs[ci]).size(); M.indptr[ci + 1] = static_cast<int64_t>(nnz); }
        M.indices.resize(nnz); M.data.resize(nnz);
        for (size_t ci = 0; ci < n_cells; ++ci) {
            int64_t off = M.indptr[ci];
            const auto& v = getter(cell_outs[ci]);
            for (size_t j = 0; j < v.size(); ++j) { M.indices[off + j] = static_cast<int32_t>(v[j].first); M.data[off + j] = v[j].second; }
        }
    };
    build_csr(qr.X_tot, [](const CellOut& c) -> const auto& { return c.tot; });
    build_csr(qr.X_spl, [](const CellOut& c) -> const auto& { return c.spl; });
    build_csr(qr.X_uns, [](const CellOut& c) -> const auto& { return c.uns; });
    build_csr(qr.X_amb, [](const CellOut& c) -> const auto& { return c.amb; });
    build_csr(qr.X_iso, [](const CellOut& c) -> const auto& { return c.iso; });

    // 5. Calibrated 2-component GMM soft cell posterior p_cell (complete mu, sd, pi swap!)
    qr.obs_p_cell.assign(n_cells, 1.0f);
    if (n_cells >= 20) {
        std::vector<double> log_u(n_cells);
        double lmin = 1e9, lmax = -1e9, sum_l = 0.0;
        for (size_t i = 0; i < n_cells; ++i) {
            log_u[i] = std::log10(std::max<double>(qr.obs_umis[i], 1.0));
            lmin = std::min(lmin, log_u[i]); lmax = std::max(lmax, log_u[i]); sum_l += log_u[i];
        }
        if (lmax - lmin > 0.5) {
            std::vector<double> sorted_l = log_u;
            std::sort(sorted_l.begin(), sorted_l.end());
            double mu_lo = sorted_l[static_cast<size_t>(0.20 * (n_cells - 1))];
            double mu_hi = sorted_l[static_cast<size_t>(0.98 * (n_cells - 1))];
            double mean_l = sum_l / double(n_cells), var_l = 0.0;
            for (double x : log_u) var_l += (x - mean_l) * (x - mean_l);
            double sd_lo = std::max(0.25, std::sqrt(var_l / double(n_cells)) * 0.5), sd_hi = sd_lo;
            double pi_hi = 0.05;
            std::vector<double> pc(n_cells, 0.0);
            for (int it = 0; it < 30; ++it) {
                double w_hi = 1e-6, w_lo = 1e-6, s_hi = 0.0, s_lo = 0.0;
                for (size_t i = 0; i < n_cells; ++i) {
                    double ll_hi = std::log(std::max(1e-6, pi_hi)) - 0.5 * std::pow((log_u[i] - mu_hi) / sd_hi, 2) - std::log(sd_hi);
                    double ll_lo = std::log(std::max(1e-6, 1.0 - pi_hi)) - 0.5 * std::pow((log_u[i] - mu_lo) / sd_lo, 2) - std::log(sd_lo);
                    double m = std::max(ll_hi, ll_lo);
                    double p = std::exp(ll_hi - m) / (std::exp(ll_hi - m) + std::exp(ll_lo - m));
                    pc[i] = p;
                    w_hi += p; w_lo += (1.0 - p);
                    s_hi += p * log_u[i]; s_lo += (1.0 - p) * log_u[i];
                }
                mu_hi = s_hi / w_hi; mu_lo = s_lo / w_lo;
                double v_hi = 0.0, v_lo = 0.0;
                for (size_t i = 0; i < n_cells; ++i) {
                    v_hi += pc[i] * std::pow(log_u[i] - mu_hi, 2);
                    v_lo += (1.0 - pc[i]) * std::pow(log_u[i] - mu_lo, 2);
                }
                sd_hi = std::max(0.15, std::sqrt(v_hi / w_hi));
                sd_lo = std::max(0.15, std::sqrt(v_lo / w_lo));
                pi_hi = std::clamp(w_hi / double(n_cells), 1e-4, 0.99);
                if (mu_hi < mu_lo) {
                    std::swap(mu_hi, mu_lo); std::swap(sd_hi, sd_lo); pi_hi = 1.0 - pi_hi;
                    for (double& p : pc) p = 1.0 - p;
                }
            }
            for (size_t i = 0; i < n_cells; ++i) qr.obs_p_cell[i] = static_cast<float>(pc[i]);
        }
    }
    qr.quant_sec = omp_get_wtime() - t0;
    return qr;
}

} // namespace vernier

