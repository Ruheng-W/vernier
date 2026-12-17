#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#include <chrono>
#ifndef VERNIER_OMP_SHIM_DEFINED
#define VERNIER_OMP_SHIM_DEFINED
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
static inline double omp_get_wtime() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
#endif
#endif

namespace vernier {

static inline uint64_t q_mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t q_fnv1a(const std::string& s) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (unsigned char c : s) { h ^= c; h *= 0x100000001b3ULL; }
    return h;
}

// Pack ACGT strings up to 28 bp into a single uint64_t:
//   bit 63 == 0 -> inline 2-bit packed: bits [58..62] = length (0..28), bits [0..2L-1] = 2-bit bases
//   bit 63 == 1 -> fallback string-pool index in bits [0..62] (for >28 bp or strings containing 'N'/non-ACGT)
static inline bool pack_dna_inline(const std::string& s, uint64_t& out) {
    if (s.size() > 28) return false;
    uint64_t v = uint64_t(s.size()) << 58;
    for (size_t i = 0; i < s.size(); ++i) {
        uint64_t b = 4;
        switch (s[i]) {
            case 'A': case 'a': b = 0; break;
            case 'C': case 'c': b = 1; break;
            case 'G': case 'g': b = 2; break;
            case 'T': case 't': b = 3; break;
            default: return false;
        }
        v |= (b << (2 * i));
    }
    out = v;
    return true;
}

static inline std::string unpack_dna_inline(uint64_t pk) {
    static constexpr char T[4] = {'A', 'C', 'G', 'T'};
    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
    std::string out(L, 'A');
    for (size_t i = 0; i < L; ++i) out[i] = T[(pk >> (2 * i)) & 3ULL];
    return out;
}

static inline size_t packed_dna_len(uint64_t pk, const std::vector<std::string>& fallback_pool) {
    if ((pk >> 63) == 0) return static_cast<size_t>((pk >> 58) & 31ULL);
    return fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)].size();
}

static inline std::string packed_dna_str(uint64_t pk, const std::vector<std::string>& fallback_pool) {
    if ((pk >> 63) == 0) return unpack_dna_inline(pk);
    return fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)];
}

// Fixed-size 32-byte disk-spillable molecule record (zero heap allocations per read!)
struct PackedRec {
    uint64_t cb_pk;   // inline 2-bit DNA or fallback pool key (bit 63 == 1)
    uint64_t umi_pk;  // inline 2-bit DNA or fallback pool key (bit 63 == 1)
    uint32_t g_eq_id;
    uint32_t t_eq_id; // UINT32_MAX if none
    uint32_t status;  // 0=spliced, 1=unspliced, 2=ambiguous
    float pep;
};
static_assert(sizeof(PackedRec) == 32, "PackedRec must be exactly 32 bytes");

struct VecU32Hash {
    size_t operator()(const std::vector<uint32_t>& v) const noexcept {
        uint64_t h = 0xcbf29ce484222325ULL;
        for (uint32_t x : v) { h ^= x; h *= 0x100000001b3ULL; }
        return static_cast<size_t>(h);
    }
};

// Bounded-RAM Barcode-Hash Sharded Accumulator:
//   - Keeps records in RAM for small runs (<= spill_threshold, default 4M mapped reads = 128 MB -> zero disk overhead!)
//   - Automatically spills to 32 RAII barcode-hash binary shard files in $TMPDIR for 50M-2B read datasets (bounded spill memory)
struct MolAccumulator {
    static constexpr uint32_t N_SHARDS = 32;

    std::vector<std::string> cb_fallback_pool;
    std::unordered_map<std::string, uint64_t> cb_fallback_map;
    std::vector<std::string> umi_fallback_pool;
    std::unordered_map<std::string, uint64_t> umi_fallback_map;

    // Compact global barcode counts (~24 B per distinct CB) + 64-byte exact UMI base composition for Rényi-2 M_eff
    std::unordered_map<uint64_t, uint64_t> cb_counts;
    uint64_t umi_base_cnt[4] = {0, 0, 0, 0};
    uint64_t umi_len_sum = 0;
    uint64_t umi_n_obs = 0;
    size_t min_umi_len = SIZE_MAX;
    size_t max_umi_len = 0;

    std::vector<std::vector<uint32_t>> gene_eq_pool;
    std::unordered_map<std::vector<uint32_t>, uint32_t, VecU32Hash> gene_eq_map;
    std::vector<uint32_t> single_gene_eq_id;

    std::vector<std::vector<uint32_t>> tx_eq_pool;
    std::unordered_map<std::vector<uint32_t>, uint32_t, VecU32Hash> tx_eq_map;
    std::vector<uint32_t> single_tx_eq_id;

    std::vector<PackedRec> shard_bufs[N_SHARDS];
    std::string shard_paths[N_SHARDS];
    FILE* shard_fps[N_SHARDS] = {nullptr};
    uint64_t shard_disk_recs[N_SHARDS] = {0};
    bool spilled = false;
    uint64_t total_recs = 0;
    uint64_t spill_threshold = 4000000ULL; // 4M records (~128 MB); overridable via VERNIER_SPILL_RECORDS
    std::string spill_prefix;

    MolAccumulator() {
        if (const char* env = std::getenv("VERNIER_SPILL_RECORDS")) {
            long long v = std::atoll(env);
            if (v > 0) spill_threshold = static_cast<uint64_t>(v);
        }
        const char* tmpd = std::getenv("VERNIER_TMPDIR");
        if (!tmpd || !tmpd[0]) tmpd = std::getenv("TMPDIR");
        if (!tmpd || !tmpd[0]) tmpd = "/tmp";
        spill_prefix = std::string(tmpd) + "/vernier_qspill_" + std::to_string(getpid()) + "_" +
                       std::to_string(reinterpret_cast<uintptr_t>(this));
    }

    ~MolAccumulator() { cleanup_spill(); }
    MolAccumulator(const MolAccumulator&) = delete;
    MolAccumulator& operator=(const MolAccumulator&) = delete;

    void cleanup_spill() {
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            if (shard_fps[sh]) { std::fclose(shard_fps[sh]); shard_fps[sh] = nullptr; }
            if (!shard_paths[sh].empty()) { std::remove(shard_paths[sh].c_str()); shard_paths[sh].clear(); }
        }
    }

    uint64_t encode_cb(const std::string& s) {
        uint64_t pk = 0;
        if (pack_dna_inline(s, pk)) return pk;
        auto [it, ins] = cb_fallback_map.emplace(s, (1ULL << 63) | static_cast<uint64_t>(cb_fallback_pool.size()));
        if (ins) cb_fallback_pool.push_back(s);
        return it->second;
    }

    uint64_t encode_umi(const std::string& s) {
        uint64_t pk = 0;
        if (pack_dna_inline(s, pk)) return pk;
        auto [it, ins] = umi_fallback_map.emplace(s, (1ULL << 63) | static_cast<uint64_t>(umi_fallback_pool.size()));
        if (ins) umi_fallback_pool.push_back(s);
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

    inline uint32_t shard_for(uint64_t cb_pk) const {
        uint64_t h = ((cb_pk >> 63) == 0) ? q_mix64(cb_pk) : q_fnv1a(cb_fallback_pool[static_cast<size_t>(cb_pk & 0x7FFFFFFFFFFFFFFFULL)]);
        return static_cast<uint32_t>(h) & (N_SHARDS - 1);
    }

    void flush_shard_to_disk(uint32_t sh) {
        if (!shard_fps[sh]) {
            shard_paths[sh] = spill_prefix + "_s" + std::to_string(sh) + ".bin";
            shard_fps[sh] = std::fopen(shard_paths[sh].c_str(), "wb");
            if (!shard_fps[sh]) throw std::runtime_error("Cannot open quantification spill shard: " + shard_paths[sh]);
        }
        if (!shard_bufs[sh].empty()) {
            size_t n = shard_bufs[sh].size();
            if (std::fwrite(shard_bufs[sh].data(), sizeof(PackedRec), n, shard_fps[sh]) != n)
                throw std::runtime_error("Disk write error on quantification spill shard (check TMPDIR space)");
            shard_disk_recs[sh] += n;
            shard_bufs[sh].clear();
        }
    }

    void trigger_spill() {
        if (spilled) return;
        spilled = true;
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            flush_shard_to_disk(sh);
            shard_bufs[sh].shrink_to_fit();
            shard_bufs[sh].reserve(4096);
        }
    }

    void finalize_writes() {
        if (!spilled) return;
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            flush_shard_to_disk(sh);
            if (shard_fps[sh]) {
                if (std::fclose(shard_fps[sh]) != 0) throw std::runtime_error("Failed closing quantification spill shard");
                shard_fps[sh] = nullptr;
            }
            shard_bufs[sh].clear();
            shard_bufs[sh].shrink_to_fit();
        }
    }

    void add(const std::string& cb, const std::string& umi,
             const std::vector<uint32_t>& genes, const std::vector<uint32_t>& txs,
             uint8_t status, float pep) {
        if (genes.empty()) return;
        uint64_t cb_pk = encode_cb(cb);
        uint64_t umi_pk = encode_umi(umi);
        uint32_t gid = intern_gene_eq(genes);
        uint32_t tid = intern_tx_eq(txs);
        cb_counts[cb_pk]++;
        if (!umi.empty()) {
            umi_n_obs++;
            umi_len_sum += umi.size();
            if (umi.size() < min_umi_len) min_umi_len = umi.size();
            if (umi.size() > max_umi_len) max_umi_len = umi.size();
            for (char c : umi) {
                switch (c) {
                    case 'A': case 'a': umi_base_cnt[0]++; break;
                    case 'C': case 'c': umi_base_cnt[1]++; break;
                    case 'G': case 'g': umi_base_cnt[2]++; break;
                    case 'T': case 't': umi_base_cnt[3]++; break;
                    default: break;
                }
            }
        }
        uint32_t sh = shard_for(cb_pk);
        shard_bufs[sh].push_back({cb_pk, umi_pk, gid, tid, uint32_t(status), pep});
        total_recs++;
        if (!spilled && total_recs >= spill_threshold) trigger_spill();
        else if (spilled && shard_bufs[sh].size() >= 8192) flush_shard_to_disk(sh);
    }

    // Load all records of raw shard `sh` into `out` (zero-copy move if in-memory, fread if spilled)
    void read_raw_shard(uint32_t sh, std::vector<PackedRec>& out) const {
        if (!spilled) {
            out = shard_bufs[sh];
            return;
        }
        out.clear();
        if (shard_paths[sh].empty()) return;
        if (shard_disk_recs[sh] == 0) return;
        FILE* f = std::fopen(shard_paths[sh].c_str(), "rb");
        if (!f) throw std::runtime_error("Cannot open VERNIER raw spill shard for read: " + shard_paths[sh]);
        std::fseek(f, 0, SEEK_END);
        long sz = std::ftell(f);
        std::fseek(f, 0, SEEK_SET);
        size_t n = (sz > 0) ? (static_cast<size_t>(sz) / sizeof(PackedRec)) : 0;
        out.resize(n);
        if (n && std::fread(out.data(), sizeof(PackedRec), n, f) != n) {
            std::fclose(f);
            throw std::runtime_error("Truncated quantification spill shard read");
        }
        std::fclose(f);
    }
};

struct CSRMatrix {
    uint32_t n_rows = 0;
    uint32_t n_cols = 0;
    std::vector<int64_t> indptr;
    std::vector<int32_t> indices;
    std::vector<float> data;
    void clear_and_free() {
        std::vector<int64_t>().swap(indptr);
        std::vector<int32_t>().swap(indices);
        std::vector<float>().swap(data);
        n_rows = n_cols = 0;
    }
};

struct QuantResult {
    std::vector<std::string> obs_names;
    std::vector<int64_t> obs_reads;
    std::vector<float> obs_umis;
    std::vector<int64_t> obs_genes;
    std::vector<float> obs_pep;
    std::vector<float> obs_p_cell;
    std::vector<uint8_t> obs_is_cell;

    CSRMatrix X_tot, X_spl, X_uns, X_amb, X_iso;
    double quant_sec = 0.0;
    double umi_m_eff = 0.0;
    int64_t n_cells_called = 0;
    int64_t n_bc_merged = 0;
    bool used_disk_spill = false;
};

struct EqItem {
    std::vector<uint32_t> genes;
    double count;
};

// Monotone SQUAREM Pure Per-Cell EM Solver (unchanged math)
static inline void solve_cell_em_squarem(
    const std::vector<EqItem>& items_in,
    std::vector<std::pair<uint32_t, double>>& out_counts,
    std::unordered_map<uint32_t, double>& out_theta,
    double tol = 1e-3,
    int max_iter = 200
) {
    out_counts.clear();
    out_theta.clear();
    if (items_in.empty()) return;

    bool all_unique = true;
    for (const auto& it : items_in) {
        if (it.genes.size() > 1) { all_unique = false; break; }
    }
    if (all_unique) {
        double tot = 0.0;
        for (const auto& it : items_in) tot += it.count;
        out_counts.reserve(items_in.size());
        for (const auto& it : items_in) {
            out_counts.push_back({it.genes[0], it.count});
            out_theta[it.genes[0]] = (tot > 0.0) ? (it.count / tot) : 0.0;
        }
        return;
    }

    std::vector<uint32_t> genes_set;
    genes_set.reserve(items_in.size() * 2);
    for (const auto& it : items_in) for (uint32_t g : it.genes) genes_set.push_back(g);
    std::sort(genes_set.begin(), genes_set.end());
    genes_set.erase(std::unique(genes_set.begin(), genes_set.end()), genes_set.end());
    const size_t G = genes_set.size();
    std::unordered_map<uint32_t, uint32_t> g2i;
    g2i.reserve(G * 2);
    for (size_t i = 0; i < G; ++i) g2i[genes_set[i]] = static_cast<uint32_t>(i);

    struct LocalEq { std::vector<uint32_t> idxs; double c; };
    std::vector<LocalEq> items;
    items.reserve(items_in.size());
    double tot = 0.0;
    for (const auto& it : items_in) {
        std::vector<uint32_t> idxs; idxs.reserve(it.genes.size());
        for (uint32_t g : it.genes) idxs.push_back(g2i[g]);
        items.push_back({std::move(idxs), it.count});
        tot += it.count;
    }
    if (tot <= 0.0) return;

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
            if (idxs.size() == 1) { dst[idxs[0]] += c; continue; }
            double s = 0.0;
            for (uint32_t k : idxs) s += th[k];
            if (s > 1e-300) {
                double inv = c / s;
                for (uint32_t k : idxs) dst[k] += th[k] * inv;
            } else {
                double w = c / double(idxs.size());
                for (uint32_t k : idxs) dst[k] += w;
            }
        }
        double inv_tot = 1.0 / tot;
        for (size_t i = 0; i < G; ++i) dst[i] *= inv_tot;
    };

    auto max_diff_mol = [&](const std::vector<double>& a, const std::vector<double>& b) -> double {
        double m = 0.0;
        for (size_t i = 0; i < G; ++i) m = std::max(m, std::abs(a[i] - b[i]) * tot);
        return m;
    };

    std::vector<double> theta(G, 1.0 / double(G)), t1(G), t2(G), tq(G), tq_em(G);
    for (int it = 0; it < max_iter; ++it) {
        em_step(theta, t1);
        if (max_diff_mol(t1, theta) < tol) { theta = t1; break; }
        em_step(t1, t2);
        if (max_diff_mol(t2, t1) < tol) { theta = t2; break; }
        double r2 = 0.0, v2 = 0.0;
        for (size_t i = 0; i < G; ++i) {
            double r = t1[i] - theta[i];
            double v = (t2[i] - t1[i]) - r;
            r2 += r * r; v2 += v * v;
        }
        const std::vector<double>* next_p = &t2;
        if (v2 > 1e-30) {
            double alpha = -std::sqrt(r2 / v2);
            if (alpha < -1.0) {
                alpha = std::max(alpha, -50.0);
                double sum_q = 0.0;
                for (size_t i = 0; i < G; ++i) {
                    double r = t1[i] - theta[i];
                    double v = (t2[i] - t1[i]) - r;
                    double q = std::max(0.0, theta[i] - 2.0 * alpha * r + alpha * alpha * v);
                    tq[i] = q; sum_q += q;
                }
                if (sum_q > 1e-12) {
                    double inv_q = 1.0 / sum_q;
                    for (size_t i = 0; i < G; ++i) tq[i] *= inv_q;
                    em_step(tq, tq_em);
                    if (loglik(tq_em) >= loglik(t2) - 1e-9) next_p = &tq_em;
                }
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

// Helper: probe all 1-edit substitution neighbours of an inline 2-bit packed DNA key (3*L probes, ZERO heap alloc!)
template <typename Callback>
static inline void for_each_sub1_u64(uint64_t pk, Callback&& fn) {
    if ((pk >> 63) != 0) return;
    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
    for (size_t i = 0; i < L; ++i) {
        uint64_t sh = 2ULL * i;
        fn(pk ^ (1ULL << sh));
        fn(pk ^ (2ULL << sh));
        fn(pk ^ (3ULL << sh));
    }
}

// Helper: delete 1 base at position `pos` of an inline 2-bit packed DNA key (for variable-length long-read indel matching!)
static inline uint64_t del1_u64(uint64_t pk, size_t pos, size_t L) {
    uint64_t low_mask = (pos == 0) ? 0ULL : ((1ULL << (2ULL * pos)) - 1ULL);
    uint64_t low = pk & low_mask;
    uint64_t high = (pk & ((1ULL << 58) - 1ULL)) >> (2ULL * (pos + 1));
    return (uint64_t(L - 1) << 58) | low | (high << (2ULL * pos));
}

// Full Native C++20/OpenMP Bounded-RAM Quantification Engine:
//   - Barcode-hash disk-sharded external spill for 500M-2B reads in bounded spill memory (bit-exact with in-memory!)
//   - 2-bit packed uint64_t neighbour probing (~24 B/item instead of 4.5 KB/CB & 3.3 KB/UMI!)
//   - Opt-in isoform CSR matrix (compute_isoforms) & incremental memory release
//   - 64-bit record indexing (zero uint32_t wrap above 4.29B reads!)
static inline QuantResult run_native_quantification(
    MolAccumulator& acc,
    uint32_t n_genes,
    uint32_t n_txs,
    bool apply_renyi2,
    const std::unordered_set<std::string>* whitelist,
    bool allow_indel_umi,
    int nt,
    bool compute_isoforms = false
) {
    (void)nt;
    double t0 = omp_get_wtime();
    QuantResult qr;
    acc.finalize_writes();
    qr.used_disk_spill = acc.spilled;
    qr.X_tot.n_cols = qr.X_spl.n_cols = qr.X_uns.n_cols = qr.X_amb.n_cols = n_genes;
    if (compute_isoforms) qr.X_iso.n_cols = n_txs;
    if (acc.total_recs == 0) return qr;

    // 1. Inspect barcode & UMI length heterogeneity (only build indel deletion maps if variable-length exists!)
    size_t min_cb_len = SIZE_MAX, max_cb_len = 0;
    for (const auto& [pk, cnt] : acc.cb_counts) {
        (void)cnt;
        size_t l = packed_dna_len(pk, acc.cb_fallback_pool);
        if (l < min_cb_len) min_cb_len = l;
        if (l > max_cb_len) max_cb_len = l;
    }
    const bool has_varlen_cb = allow_indel_umi && (min_cb_len != max_cb_len);
    const bool has_umi = (acc.umi_n_obs > 0);
    const bool has_varlen_umi = allow_indel_umi && has_umi && (acc.min_umi_len != acc.max_umi_len);

    // Exact nucleotide-composition Rényi-2 effective UMI diversity M_eff = (1 / sum_b p_b^2)^L_umi
    double m_eff = 0.0;
    if (has_umi) {
        double tot_b = double(acc.umi_base_cnt[0] + acc.umi_base_cnt[1] + acc.umi_base_cnt[2] + acc.umi_base_cnt[3]);
        double avg_l = double(acc.umi_len_sum) / double(acc.umi_n_obs);
        if (tot_b > 0.0 && avg_l >= 1.0) {
            double p2 = 0.0;
            for (int b = 0; b < 4; ++b) {
                double pb = double(acc.umi_base_cnt[b]) / tot_b;
                p2 += pb * pb;
            }
            if (p2 > 0.0) m_eff = std::pow(1.0 / p2, std::min(avg_l, 20.0));
        }
    }
    qr.umi_m_eff = m_eff;

    // 2. Compact Global Barcode Error Correction (2-bit packed uint64_t neighbour probing -> ~24 B/parent CB!)
    std::unordered_map<uint64_t, uint64_t> cb_remap; // raw cb_pk -> corrected cb_pk (only entries that changed!)
    int64_t n_bc_merged = 0;

    if (whitelist && !whitelist->empty()) {
        std::unordered_set<uint64_t> wl_u64;
        wl_u64.reserve(whitelist->size() * 2);
        std::unordered_set<std::string> wl_str;
        for (const auto& w : *whitelist) {
            uint64_t pk = 0;
            if (pack_dna_inline(w, pk)) wl_u64.insert(pk);
            else wl_str.insert(w);
        }
        for (const auto& [pk, cnt] : acc.cb_counts) {
            (void)cnt;
            if ((pk >> 63) == 0) {
                if (wl_u64.count(pk)) continue;
                uint64_t hit = 0; bool found = false;
                size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
                for (size_t i = 0; i < L && !found; ++i) {
                    uint64_t sh = 2ULL * i;
                    for (uint64_t d = 1; d <= 3; ++d) {
                        uint64_t nb = pk ^ (d << sh);
                        if (wl_u64.count(nb)) { hit = nb; found = true; break; }
                    }
                }
                if (found) { cb_remap[pk] = hit; n_bc_merged++; }
            } else {
                const std::string s = acc.cb_fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)];
                if (whitelist->count(s)) continue;
                static constexpr char ACGT[4] = {'A', 'C', 'G', 'T'};
                std::string tmp = s; bool found = false;
                for (size_t i = 0; i < s.size() && !found; ++i) {
                    char orig = s[i];
                    for (char b : ACGT) {
                        if (b == orig) continue;
                        tmp[i] = b;
                        if (whitelist->count(tmp)) {
                            cb_remap[pk] = acc.encode_cb(tmp);
                            n_bc_merged++; found = true; break;
                        }
                    }
                    tmp[i] = orig;
                }
            }
        }
    } else if (acc.cb_counts.size() >= 2) {
        // Whitelist-free shared-(gene, UMI) edit-1 deconvolution using 2-bit packed uint64_t probing!
        std::vector<std::pair<uint64_t, uint64_t>> cb_list(acc.cb_counts.begin(), acc.cb_counts.end());
        std::sort(cb_list.begin(), cb_list.end(), [&](const auto& a, const auto& b) {
            if (a.second != b.second) return a.second > b.second;
            return packed_dna_str(a.first, acc.cb_fallback_pool) < packed_dna_str(b.first, acc.cb_fallback_pool);
        });

        // Build compact parent set (cb_counts >= 10 reads)
        std::unordered_map<uint64_t, uint64_t> parent_u64; // parent cb_pk -> read count
        parent_u64.reserve(cb_list.size() / 4 + 64);
        std::unordered_map<std::string, uint64_t> parent_str;
        // Optional indel deletion map ONLY when variable-length barcodes exist!
        std::unordered_map<uint64_t, std::vector<uint64_t>> parent_del1;
        for (const auto& [pk, cnt] : cb_list) {
            if (cnt < 10) break;
            if ((pk >> 63) == 0) {
                parent_u64[pk] = cnt;
                if (has_varlen_cb) {
                    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
                    if (L > 2) {
                        for (size_t i = 0; i < L; ++i) parent_del1[del1_u64(pk, i, L)].push_back(pk);
                    }
                }
            } else {
                parent_str[acc.cb_fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)]] = pk;
            }
        }

        if (!parent_u64.empty() || !parent_str.empty()) {
            // Find which children actually have >= 1 candidate parent (usually a small subset!)
            // and which parents actually need their (g_eq, umi) set collected for LBF scoring!
            std::unordered_map<uint64_t, std::vector<uint64_t>> child_cands;
            for (const auto& [pk, n_c] : cb_list) {
                std::vector<uint64_t> cands;
                if ((pk >> 63) == 0) {
                    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
                    for_each_sub1_u64(pk, [&](uint64_t nb) {
                        auto it = parent_u64.find(nb);
                        if (it != parent_u64.end() && it->second > n_c) cands.push_back(nb);
                    });
                    if (has_varlen_cb) {
                        // Child is 1 base shorter than parent (deletion in child)
                        auto itd = parent_del1.find(pk);
                        if (itd != parent_del1.end()) {
                            for (uint64_t ppk : itd->second) if (parent_u64[ppk] > n_c) cands.push_back(ppk);
                        }
                        // Child is 1 base longer than parent (insertion in child)
                        if (L > 2) {
                            for (size_t i = 0; i < L; ++i) {
                                uint64_t dp = del1_u64(pk, i, L);
                                auto it = parent_u64.find(dp);
                                if (it != parent_u64.end() && it->second > n_c) cands.push_back(dp);
                            }
                        }
                    }
                } else {
                    const std::string& s = acc.cb_fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)];
                    static constexpr char ACGT[4] = {'A', 'C', 'G', 'T'};
                    std::string tmp = s;
                    for (size_t i = 0; i < s.size(); ++i) {
                        char orig = s[i];
                        for (char b : ACGT) {
                            if (b == orig) continue;
                            tmp[i] = b;
                            uint64_t npk = 0;
                            if (pack_dna_inline(tmp, npk)) {
                                auto it = parent_u64.find(npk);
                                if (it != parent_u64.end() && it->second > n_c) cands.push_back(npk);
                            } else {
                                auto it = parent_str.find(tmp);
                                if (it != parent_str.end() && acc.cb_counts[it->second] > n_c) cands.push_back(it->second);
                            }
                        }
                        tmp[i] = orig;
                    }
                }
                if (!cands.empty()) {
                    std::sort(cands.begin(), cands.end());
                    cands.erase(std::unique(cands.begin(), cands.end()), cands.end());
                    if (has_umi) {
                            }
                    child_cands.emplace(pk, std::move(cands));
                }
            }

            // Collect exact content-hashed (gene_eq_hash, umi_hash) molecules for error-child barcodes first
            // (tiny set), then retain only matching hashes for candidate parents in one streaming pass:
            // 100% exact shared-molecule recall, 100% order- and thread-invariant, and strictly bounded RAM!
            std::vector<uint64_t> gene_eq_hash(acc.gene_eq_pool.size(), 0);
            for (size_t gi = 0; gi < acc.gene_eq_pool.size(); ++gi) {
                gene_eq_hash[gi] = static_cast<uint64_t>(VecU32Hash{}(acc.gene_eq_pool[gi]));
            }
            std::unordered_map<uint64_t, std::vector<uint64_t>> child_mols;
            std::unordered_map<uint64_t, std::vector<uint64_t>> parent_mols;
            uint64_t n_genes_obs = 1;
            if (has_umi && !child_cands.empty()) {
                std::unordered_set<uint64_t> parent_cbs;
                parent_cbs.reserve(child_cands.size() * 2);
                for (const auto& [cpk, cands] : child_cands)
                    for (uint64_t ppk : cands) parent_cbs.insert(ppk);

                child_mols.reserve(child_cands.size() * 2);
                std::unordered_set<uint64_t> child_mol_set;
                std::unordered_set<uint32_t> obs_genes;
                std::vector<PackedRec> sbuf;

                for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                    acc.read_raw_shard(sh, sbuf);
                    for (const auto& rec : sbuf) {
                        if (obs_genes.size() < 200000) obs_genes.insert(rec.g_eq_id);
                        if (child_cands.count(rec.cb_pk)) {
                            uint64_t u_h = ((rec.umi_pk >> 63) == 0)
                                ? q_mix64(rec.umi_pk)
                                : q_fnv1a(acc.umi_fallback_pool[static_cast<size_t>(rec.umi_pk & 0x7FFFFFFFFFFFFFFFULL)]);
                            uint64_t mh = q_mix64(gene_eq_hash[rec.g_eq_id] ^ u_h);
                            child_mols[rec.cb_pk].push_back(mh);
                            child_mol_set.insert(mh);
                        }
                    }
                }
                n_genes_obs = std::max<uint64_t>(100ULL, obs_genes.size());
                for (auto& [k_cb, mv] : child_mols) {
                    std::sort(mv.begin(), mv.end());
                    mv.erase(std::unique(mv.begin(), mv.end()), mv.end());
                }

                if (!child_mol_set.empty()) {
                    parent_mols.reserve(parent_cbs.size() * 2);
                    for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                        acc.read_raw_shard(sh, sbuf);
                        for (const auto& rec : sbuf) {
                            if (parent_cbs.count(rec.cb_pk)) {
                                uint64_t u_h = ((rec.umi_pk >> 63) == 0)
                                    ? q_mix64(rec.umi_pk)
                                    : q_fnv1a(acc.umi_fallback_pool[static_cast<size_t>(rec.umi_pk & 0x7FFFFFFFFFFFFFFFULL)]);
                                uint64_t mh = q_mix64(gene_eq_hash[rec.g_eq_id] ^ u_h);
                                if (child_mol_set.count(mh)) parent_mols[rec.cb_pk].push_back(mh);
                            }
                        }
                    }
                    for (auto& [k_cb, mv] : parent_mols) {
                        std::sort(mv.begin(), mv.end());
                        mv.erase(std::unique(mv.begin(), mv.end()), mv.end());
                    }
                }
            }
            const double m_space = std::max(1000.0, m_eff);
            const double p_rand_scale = 1.0 / (double(n_genes_obs) * m_space);

            std::unordered_map<uint64_t, uint64_t> direct_parent;
            direct_parent.reserve(child_cands.size() * 2);
            for (const auto& [pk, cands] : child_cands) {
                uint64_t n_c = acc.cb_counts[pk];
                if (!has_umi) {
                    if (n_c == 1) {
                        uint64_t best_n = 0, best_p = pk;
                        for (uint64_t ppk : cands) {
                            uint64_t np = acc.cb_counts[ppk];
                            if (np >= 500 && (np > best_n || (np == best_n && packed_dna_str(ppk, acc.cb_fallback_pool) < packed_dna_str(best_p, acc.cb_fallback_pool)))) {
                                best_n = np; best_p = ppk;
                            }
                        }
                        if (best_p != pk) direct_parent[pk] = best_p;
                    }
                    continue;
                }
                auto it_cm = child_mols.find(pk);
                if (it_cm == child_mols.end() || it_cm->second.empty()) continue;
                const auto& cm = it_cm->second;
                uint64_t best_p = pk;
                double best_lbf = 0.0;
                for (uint64_t ppk : cands) {
                    size_t ov = 0;
                    auto it_pm = parent_mols.find(ppk);
                    if (it_pm != parent_mols.end()) {
                        const auto& pm = it_pm->second;
                        size_t ia = 0, ib = 0;
                        while (ia < cm.size() && ib < pm.size()) {
                            if (cm[ia] == pm[ib]) { ov++; ia++; ib++; }
                            else if (cm[ia] < pm[ib]) ia++;
                            else ib++;
                        }
                    }
                    size_t non_ov = cm.size() - ov;
                    double p_rand = std::min(0.5, std::max(1e-12, double(acc.cb_counts[ppk]) * p_rand_scale));
                    double lbf_mol = (ov > 0)
                        ? (double(ov) * (-std::log(p_rand)) - 1.5 * double(non_ov))
                        : -std::min(15.0, 4.0 * double(cm.size()));
                    double lbf_prior = std::log(std::max(1e-6, double(acc.cb_counts[ppk]) / std::max(1.0, 20.0 * double(n_c))));
                    double lbf = lbf_prior + lbf_mol;
                    if (lbf > best_lbf || (std::abs(lbf - best_lbf) <= 1e-12 && best_p != pk &&
                        packed_dna_str(ppk, acc.cb_fallback_pool) < packed_dna_str(best_p, acc.cb_fallback_pool))) {
                        best_lbf = lbf; best_p = ppk;
                    }
                }
                if (best_p != pk) direct_parent[pk] = best_p;
            }
            // Path compression to root parent
            for (const auto& [pk, p0] : direct_parent) {
                uint64_t cur = p0;
                for (int hop = 0; hop < 8; ++hop) {
                    auto it = direct_parent.find(cur);
                    if (it == direct_parent.end()) break;
                    cur = it->second;
                }
                if (cur != pk) { cb_remap[pk] = cur; n_bc_merged++; }
            }
        }
    }
    qr.n_bc_merged = n_bc_merged;

    // 3. Repartition records by CORRECTED barcode shard (if spilled -> 32 clean corrected spill shards; if in-memory -> 32 in-memory vectors!)
    std::vector<PackedRec> corr_mem[MolAccumulator::N_SHARDS];
    std::string corr_paths[MolAccumulator::N_SHARDS];
    uint64_t corr_disk_recs[MolAccumulator::N_SHARDS] = {0};
    auto cleanup_corr = [&]() {
        for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
            if (!corr_paths[sh].empty()) { std::remove(corr_paths[sh].c_str()); corr_paths[sh].clear(); }
        }
    };

    try {
        if (!acc.spilled) {
            for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                for (auto& rec : acc.shard_bufs[sh]) {
                    auto it = cb_remap.find(rec.cb_pk);
                    if (it != cb_remap.end()) rec.cb_pk = it->second;
                    uint32_t dsh = acc.shard_for(rec.cb_pk);
                    corr_mem[dsh].push_back(rec);
                }
                std::vector<PackedRec>().swap(acc.shard_bufs[sh]);
            }
        } else {
            struct CorrFileGuard {
                FILE* fps[MolAccumulator::N_SHARDS] = {nullptr};
                ~CorrFileGuard() {
                    for (uint32_t i = 0; i < MolAccumulator::N_SHARDS; ++i)
                        if (fps[i]) { std::fclose(fps[i]); fps[i] = nullptr; }
                }
            } cg;
            std::vector<PackedRec> cbufs[MolAccumulator::N_SHARDS];
            for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                corr_paths[sh] = acc.spill_prefix + "_c" + std::to_string(sh) + ".bin";
                cg.fps[sh] = std::fopen(corr_paths[sh].c_str(), "wb");
                if (!cg.fps[sh]) throw std::runtime_error("Cannot open corrected spill shard: " + corr_paths[sh]);
                cbufs[sh].reserve(4096);
            }
            std::vector<PackedRec> sbuf;
            for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                acc.read_raw_shard(sh, sbuf);
                if (!acc.shard_paths[sh].empty()) { std::remove(acc.shard_paths[sh].c_str()); acc.shard_paths[sh].clear(); }
                for (auto& rec : sbuf) {
                    auto it = cb_remap.find(rec.cb_pk);
                    if (it != cb_remap.end()) rec.cb_pk = it->second;
                    uint32_t dsh = acc.shard_for(rec.cb_pk);
                    cbufs[dsh].push_back(rec);
                    if (cbufs[dsh].size() >= 4096) {
                        if (std::fwrite(cbufs[dsh].data(), sizeof(PackedRec), cbufs[dsh].size(), cg.fps[dsh]) != cbufs[dsh].size())
                            throw std::runtime_error("Disk write error writing corrected spill shard");
                        corr_disk_recs[dsh] += cbufs[dsh].size();
                        cbufs[dsh].clear();
                    }
                }
            }
            for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                if (!cbufs[sh].empty()) {
                    if (std::fwrite(cbufs[sh].data(), sizeof(PackedRec), cbufs[sh].size(), cg.fps[sh]) != cbufs[sh].size())
                        throw std::runtime_error("Disk write error flushing corrected spill shard");
                    corr_disk_recs[sh] += cbufs[sh].size();
                    cbufs[sh].clear();
                }
                FILE* fp_c = cg.fps[sh]; cg.fps[sh] = nullptr;
                if (std::fclose(fp_c) != 0) throw std::runtime_error("Failed closing corrected spill shard");
            }
        }
        // Free global maps before bucket-by-bucket quantification to keep RAM minimal!
        cb_remap.clear();
        acc.cb_counts.clear();

        // 4. Bucket-by-Bucket Parallel Per-Cell UMI Dedup + SQUAREM EM + Direct CSR Assembly!
        //    Only 1/32nd of cells reside in RAM at any instant!
        qr.X_tot.n_cols = n_genes; qr.X_tot.indptr.push_back(0);
        qr.X_spl.n_cols = n_genes; qr.X_spl.indptr.push_back(0);
        qr.X_uns.n_cols = n_genes; qr.X_uns.indptr.push_back(0);
        qr.X_amb.n_cols = n_genes; qr.X_amb.indptr.push_back(0);
        if (compute_isoforms) { qr.X_iso.n_cols = n_txs; qr.X_iso.indptr.push_back(0); }

        struct CellOut {
            std::string name;
            int64_t n_reads = 0;
            float tot_umis = 0.0f, spl_frac = 0.0f, uns_frac = 0.0f, mean_pep = 0.0f;
            std::vector<std::pair<uint32_t, float>> tot, spl, uns, amb, iso;
        };

        std::vector<PackedRec> b_recs;
        for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
            if (!acc.spilled) {
                b_recs.swap(corr_mem[sh]);
            } else {
                b_recs.clear();
                if (corr_disk_recs[sh] > 0) {
                    FILE* f = std::fopen(corr_paths[sh].c_str(), "rb");
                    if (!f) throw std::runtime_error("Cannot open corrected spill shard for read: " + corr_paths[sh]);
                    std::fseek(f, 0, SEEK_END);
                    long sz = std::ftell(f);
                    std::fseek(f, 0, SEEK_SET);
                    size_t n = (sz > 0) ? (static_cast<size_t>(sz) / sizeof(PackedRec)) : 0;
                    b_recs.resize(n);
                    if (n && std::fread(b_recs.data(), sizeof(PackedRec), n, f) != n) {
                        std::fclose(f);
                        throw std::runtime_error("Truncated corrected spill shard read");
                    }
                    std::fclose(f);
                }
                if (!corr_paths[sh].empty()) { std::remove(corr_paths[sh].c_str()); corr_paths[sh].clear(); }
            }
            if (b_recs.empty()) continue;

            // Group shard records by cb_pk (using 64-bit size_t indices -> zero uint32_t wrap!)
            std::unordered_map<uint64_t, std::vector<size_t>> by_cb;
            for (size_t i = 0; i < b_recs.size(); ++i) by_cb[b_recs[i].cb_pk].push_back(i);
            std::vector<std::pair<std::string, uint64_t>> shard_cbs;
            shard_cbs.reserve(by_cb.size());
            for (const auto& [pk, _] : by_cb) shard_cbs.push_back({packed_dna_str(pk, acc.cb_fallback_pool), pk});
            std::sort(shard_cbs.begin(), shard_cbs.end());

            const size_t n_sh_cells = shard_cbs.size();
            std::vector<CellOut> sh_outs(n_sh_cells);

            #pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
            for (size_t ci = 0; ci < n_sh_cells; ++ci) {
                CellOut& co = sh_outs[ci];
                co.name = shard_cbs[ci].first;
                const auto& ridxs = by_cb.at(shard_cbs[ci].second);
                co.n_reads = static_cast<int64_t>(ridxs.size());
                double pep_sum = 0.0;
                for (size_t ri : ridxs) pep_sum += b_recs[ri].pep;
                co.mean_pep = static_cast<float>(pep_sum / std::max<size_t>(1, ridxs.size()));

                std::unordered_map<std::vector<uint32_t>, double, VecU32Hash> eq_tot, eq_s, eq_u, eq_a, eq_tx;

                if (!has_umi) {
                    for (size_t ri : ridxs) {
                        const auto& rec = b_recs[ri];
                        const auto& gv = acc.gene_eq_pool[rec.g_eq_id];
                        eq_tot[gv] += 1.0;
                        if (rec.status == 0) eq_s[gv] += 1.0;
                        else if (rec.status == 1) eq_u[gv] += 1.0;
                        else eq_a[gv] += 1.0;
                        if (compute_isoforms && rec.t_eq_id != UINT32_MAX) eq_tx[acc.tx_eq_pool[rec.t_eq_id]] += 1.0;
                    }
                } else {
                    std::unordered_map<uint64_t, std::vector<size_t>> by_umi;
                    by_umi.reserve(ridxs.size());
                    for (size_t ri : ridxs) by_umi[b_recs[ri].umi_pk].push_back(ri);

                    struct PreMol {
                        uint64_t umi_pk;
                        uint32_t orig_cnt;
                        std::vector<uint32_t> g_union;
                        std::vector<size_t> rec_ids;
                    };
                    std::vector<PreMol> pre_mols;
                    pre_mols.reserve(by_umi.size());
                    for (auto& [upk, u_recs] : by_umi) {
                        if (u_recs.size() == 1) {
                            pre_mols.push_back({upk, 1, acc.gene_eq_pool[b_recs[u_recs[0]].g_eq_id], std::move(u_recs)});
                            continue;
                        }
                        std::sort(u_recs.begin(), u_recs.end(), [&](size_t a, size_t b) {
                            const auto& ga = acc.gene_eq_pool[b_recs[a].g_eq_id];
                            const auto& gb = acc.gene_eq_pool[b_recs[b].g_eq_id];
                            if (ga != gb) return ga < gb;
                            return b_recs[a].status < b_recs[b].status;
                        });
                        std::vector<std::pair<std::vector<uint32_t>, std::vector<size_t>>> comps;
                        for (size_t ri : u_recs) {
                            const auto& gv = acc.gene_eq_pool[b_recs[ri].g_eq_id];
                            std::vector<size_t> hit_idx;
                            for (size_t k = 0; k < comps.size(); ++k) {
                                const auto& cg = comps[k].first;
                                bool ov = false;
                                size_t ia = 0, ib = 0;
                                while (ia < gv.size() && ib < cg.size()) {
                                    if (gv[ia] == cg[ib]) { ov = true; break; }
                                    if (gv[ia] < cg[ib]) ia++; else ib++;
                                }
                                if (ov) hit_idx.push_back(k);
                            }
                            if (hit_idx.empty()) comps.push_back({gv, {ri}});
                            else {
                                size_t b0 = hit_idx[0];
                                auto& bg = comps[b0].first; auto& br = comps[b0].second;
                                bg.insert(bg.end(), gv.begin(), gv.end());
                                br.push_back(ri);
                                for (size_t hi = hit_idx.size(); hi-- > 1; ) {
                                    size_t k = hit_idx[hi];
                                    bg.insert(bg.end(), comps[k].first.begin(), comps[k].first.end());
                                    br.insert(br.end(), comps[k].second.begin(), comps[k].second.end());
                                    comps.erase(comps.begin() + k);
                                }
                                std::sort(bg.begin(), bg.end());
                                bg.erase(std::unique(bg.begin(), bg.end()), bg.end());
                            }
                        }
                        for (auto& [cg, cr] : comps) pre_mols.push_back({upk, static_cast<uint32_t>(cr.size()), std::move(cg), std::move(cr)});
                    }

                    std::sort(pre_mols.begin(), pre_mols.end(), [&](const PreMol& a, const PreMol& b) {
                        if (a.orig_cnt != b.orig_cnt) return a.orig_cnt > b.orig_cnt;
                        if (a.umi_pk != b.umi_pk) {
                            bool fa = (a.umi_pk >> 63) != 0, fb = (b.umi_pk >> 63) != 0;
                            if (fa != fb) return !fa;
                            if (!fa) return a.umi_pk < b.umi_pk;
                            return packed_dna_str(a.umi_pk, acc.umi_fallback_pool) < packed_dna_str(b.umi_pk, acc.umi_fallback_pool);
                        }
                        return a.g_union < b.g_union;
                    });

                    // Compact 2-bit packed uint64_t directional UMI deduplication (~24 B/mol instead of 3.3 KB/mol!)
                    struct MolCluster {
                        uint64_t rep_umi;
                        uint32_t orig_cnt;
                        std::vector<uint32_t> g_union;
                        std::vector<size_t> rec_ids;
                    };
                    std::vector<MolCluster> mols;
                    mols.reserve(pre_mols.size());
                    std::unordered_map<uint64_t, std::vector<uint32_t>> umi_u64_idx;
                    umi_u64_idx.reserve(pre_mols.size() * 2 + 16);
                    std::unordered_map<uint64_t, std::vector<uint32_t>> umi_del1_idx;
                    if (has_varlen_umi) umi_del1_idx.reserve(pre_mols.size() * 4 + 16);

                    std::vector<uint32_t> cand_mids;
                    for (auto& pm : pre_mols) {
                        cand_mids.clear();
                        if ((pm.umi_pk >> 63) == 0) {
                            size_t L = static_cast<size_t>((pm.umi_pk >> 58) & 31ULL);
                            if (L > 0) {
                                for_each_sub1_u64(pm.umi_pk, [&](uint64_t nb) {
                                    auto it = umi_u64_idx.find(nb);
                                    if (it != umi_u64_idx.end()) cand_mids.insert(cand_mids.end(), it->second.begin(), it->second.end());
                                });
                                if (has_varlen_umi) {
                                    auto itd = umi_del1_idx.find(pm.umi_pk);
                                    if (itd != umi_del1_idx.end()) cand_mids.insert(cand_mids.end(), itd->second.begin(), itd->second.end());
                                    if (L > 1) {
                                        for (size_t i = 0; i < L; ++i) {
                                            auto it = umi_u64_idx.find(del1_u64(pm.umi_pk, i, L));
                                            if (it != umi_u64_idx.end()) cand_mids.insert(cand_mids.end(), it->second.begin(), it->second.end());
                                        }
                                    }
                                }
                            }
                        }

                        int best_m = -1;
                        uint32_t best_cnt = 0;
                        uint32_t req_parent = std::max<uint32_t>(2, 2 * pm.orig_cnt - 1);
                        if (!cand_mids.empty()) {
                            std::sort(cand_mids.begin(), cand_mids.end());
                            cand_mids.erase(std::unique(cand_mids.begin(), cand_mids.end()), cand_mids.end());
                            for (uint32_t mid : cand_mids) {
                                const auto& mc = mols[mid];
                                if (mc.orig_cnt < req_parent) continue;
                                bool share_g = false;
                                size_t ia = 0, ib = 0;
                                while (ia < pm.g_union.size() && ib < mc.g_union.size()) {
                                    if (pm.g_union[ia] == mc.g_union[ib]) { share_g = true; break; }
                                    if (pm.g_union[ia] < mc.g_union[ib]) ia++; else ib++;
                                }
                                if (!share_g) continue;
                                if (mc.orig_cnt > best_cnt || (mc.orig_cnt == best_cnt && best_m >= 0 && mc.rep_umi < mols[best_m].rep_umi)) {
                                    best_cnt = mc.orig_cnt; best_m = static_cast<int>(mid);
                                }
                            }
                        }

                        if (best_m >= 0) {
                            auto& dst = mols[best_m];
                            dst.rec_ids.insert(dst.rec_ids.end(), pm.rec_ids.begin(), pm.rec_ids.end());
                            dst.g_union.insert(dst.g_union.end(), pm.g_union.begin(), pm.g_union.end());
                            std::sort(dst.g_union.begin(), dst.g_union.end());
                            dst.g_union.erase(std::unique(dst.g_union.begin(), dst.g_union.end()), dst.g_union.end());
                        } else {
                            uint32_t mid = static_cast<uint32_t>(mols.size());
                            uint64_t upk = pm.umi_pk;
                            mols.push_back({upk, pm.orig_cnt, std::move(pm.g_union), std::move(pm.rec_ids)});
                            if ((upk >> 63) == 0) {
                                size_t L = static_cast<size_t>((upk >> 58) & 31ULL);
                                if (L > 0) {
                                    umi_u64_idx[upk].push_back(mid);
                                    if (has_varlen_umi && L > 1) {
                                        for (size_t i = 0; i < L; ++i) umi_del1_idx[del1_u64(upk, i, L)].push_back(mid);
                                    }
                                }
                            }
                        }
                    }

                    for (const auto& m : mols) {
                        uint32_t sv[3] = {0, 0, 0};
                        std::vector<uint32_t> g_inter;
                        bool first_g = true;
                        for (size_t ri : m.rec_ids) {
                            const auto& rec = b_recs[ri];
                            if (rec.status < 3) sv[rec.status]++;
                            const auto& gv = acc.gene_eq_pool[rec.g_eq_id];
                            if (first_g) { g_inter = gv; first_g = false; }
                            else if (!g_inter.empty()) {
                                std::vector<uint32_t> tmp;
                                std::set_intersection(g_inter.begin(), g_inter.end(), gv.begin(), gv.end(), std::back_inserter(tmp));
                                g_inter.swap(tmp);
                            }
                        }
                        std::vector<uint32_t> g_final = g_inter.empty() ? m.g_union : std::move(g_inter);
                        eq_tot[g_final] += 1.0;
                        if (sv[0] > 0 && sv[1] == 0) eq_s[g_final] += 1.0;
                        else if (sv[1] > 0 && sv[0] == 0) eq_u[g_final] += 1.0;
                        else eq_a[g_final] += 1.0;

                        if (compute_isoforms) {
                            std::vector<uint32_t> t_inter, t_union;
                            bool first_t = true;
                            for (size_t ri : m.rec_ids) {
                                uint32_t tid = b_recs[ri].t_eq_id;
                                if (tid == UINT32_MAX) continue;
                                const auto& tv = acc.tx_eq_pool[tid];
                                t_union.insert(t_union.end(), tv.begin(), tv.end());
                                if (first_t) { t_inter = tv; first_t = false; }
                                else if (!t_inter.empty()) {
                                    std::vector<uint32_t> tmp;
                                    std::set_intersection(t_inter.begin(), t_inter.end(), tv.begin(), tv.end(), std::back_inserter(tmp));
                                    t_inter.swap(tmp);
                                }
                            }
                            if (!t_inter.empty()) eq_tx[t_inter] += 1.0;
                            else if (!t_union.empty()) {
                                std::sort(t_union.begin(), t_union.end());
                                t_union.erase(std::unique(t_union.begin(), t_union.end()), t_union.end());
                                eq_tx[t_union] += 1.0;
                            }
                        }
                    }
                }

                auto map_to_items = [](const std::unordered_map<std::vector<uint32_t>, double, VecU32Hash>& mp) {
                    std::vector<EqItem> out; out.reserve(mp.size());
                    for (const auto& [gv, c] : mp) out.push_back({gv, c});
                    std::sort(out.begin(), out.end(), [](const EqItem& a, const EqItem& b) { return a.genes < b.genes; });
                    return out;
                };

                std::vector<std::pair<uint32_t, double>> g_tot, t_tot;
                std::unordered_map<uint32_t, double> theta_g, theta_t;
                solve_cell_em_squarem(map_to_items(eq_tot), g_tot, theta_g);
                if (compute_isoforms && !eq_tx.empty()) solve_cell_em_squarem(map_to_items(eq_tx), t_tot, theta_t);

                auto project_layer = [&](const std::unordered_map<std::vector<uint32_t>, double, VecU32Hash>& sub) {
                    std::unordered_map<uint32_t, double> acc_m;
                    for (const auto& [eq, c] : sub) {
                        if (eq.size() == 1) { acc_m[eq[0]] += c; continue; }
                        double s = 0.0;
                        for (uint32_t g : eq) { auto it = theta_g.find(g); if (it != theta_g.end()) s += it->second; }
                        if (s > 1e-300) {
                            double inv = c / s;
                            for (uint32_t g : eq) {
                                auto it = theta_g.find(g);
                                if (it != theta_g.end() && it->second > 0.0) acc_m[g] += it->second * inv;
                            }
                        } else {
                            double w = c / double(eq.size());
                            for (uint32_t g : eq) acc_m[g] += w;
                        }
                    }
                    return acc_m;
                };
                auto g_spl = project_layer(eq_s);
                auto g_uns = project_layer(eq_u);
                auto g_amb = project_layer(eq_a);
                auto g_tot_map = project_layer(eq_tot);
                g_tot.clear(); g_tot.reserve(g_tot_map.size());
                for (const auto& [g, v] : g_tot_map) if (v > 1e-12) g_tot.push_back({g, v});

                if (apply_renyi2 && has_umi && m_eff > 100.0) {
                    for (auto& [g, u] : g_tot) {
                        if (u > 0.01 * m_eff) {
                            double u_c = -m_eff * std::log(std::max(1e-6, 1.0 - std::min(u, m_eff - 1.0) / m_eff));
                            double sc = u_c / std::max(1e-12, u);
                            u = u_c;
                            if (g_spl.count(g)) g_spl[g] *= sc;
                            if (g_uns.count(g)) g_uns[g] *= sc;
                            if (g_amb.count(g)) g_amb[g] *= sc;
                        }
                    }
                }

                std::sort(g_tot.begin(), g_tot.end());
                double tot_u = 0.0, spl_u = 0.0, uns_u = 0.0;
                co.tot.reserve(g_tot.size());
                for (const auto& [g, v] : g_tot) { tot_u += v; co.tot.push_back({g, static_cast<float>(v)}); }
                for (const auto& [g, v] : g_spl) spl_u += v;
                for (const auto& [g, v] : g_uns) uns_u += v;
                auto sort_map = [](const std::unordered_map<uint32_t, double>& mp, std::vector<std::pair<uint32_t, float>>& dst) {
                    dst.reserve(mp.size());
                    for (const auto& [g, v] : mp) if (v > 1e-9) dst.push_back({g, static_cast<float>(v)});
                    std::sort(dst.begin(), dst.end());
                };
                sort_map(g_spl, co.spl);
                sort_map(g_uns, co.uns);
                sort_map(g_amb, co.amb);
                if (compute_isoforms) {
                    std::sort(t_tot.begin(), t_tot.end());
                    co.iso.reserve(t_tot.size());
                    for (const auto& [t, v] : t_tot) co.iso.push_back({t, static_cast<float>(v)});
                }
                co.tot_umis = static_cast<float>(tot_u);
                co.spl_frac = static_cast<float>(spl_u / std::max(1.0, tot_u));
                co.uns_frac = static_cast<float>(uns_u / std::max(1.0, tot_u));
            }

            // Append this shard's cells directly to final CSRs and immediately free shard memory!
            for (size_t ci = 0; ci < n_sh_cells; ++ci) {
                auto& co = sh_outs[ci];
                qr.obs_names.push_back(std::move(co.name));
                qr.obs_reads.push_back(co.n_reads);
                qr.obs_umis.push_back(co.tot_umis);
                qr.obs_genes.push_back(static_cast<int64_t>(co.tot.size()));
                qr.obs_pep.push_back(co.mean_pep);
                for (auto& [g, v] : co.tot) { qr.X_tot.indices.push_back(int32_t(g)); qr.X_tot.data.push_back(v); }
                qr.X_tot.indptr.push_back(int64_t(qr.X_tot.indices.size()));
                for (auto& [g, v] : co.spl) { qr.X_spl.indices.push_back(int32_t(g)); qr.X_spl.data.push_back(v); }
                qr.X_spl.indptr.push_back(int64_t(qr.X_spl.indices.size()));
                for (auto& [g, v] : co.uns) { qr.X_uns.indices.push_back(int32_t(g)); qr.X_uns.data.push_back(v); }
                qr.X_uns.indptr.push_back(int64_t(qr.X_uns.indices.size()));
                for (auto& [g, v] : co.amb) { qr.X_amb.indices.push_back(int32_t(g)); qr.X_amb.data.push_back(v); }
                qr.X_amb.indptr.push_back(int64_t(qr.X_amb.indices.size()));
                if (compute_isoforms) {
                    for (auto& [t, v] : co.iso) { qr.X_iso.indices.push_back(int32_t(t)); qr.X_iso.data.push_back(v); }
                    qr.X_iso.indptr.push_back(int64_t(qr.X_iso.indices.size()));
                }
            }
            b_recs.clear();
        }
    } catch (...) {
        cleanup_corr();
        throw;
    }
    cleanup_corr();

    const size_t n_cells = qr.obs_names.size();
    qr.X_tot.n_rows = qr.X_spl.n_rows = qr.X_uns.n_rows = qr.X_amb.n_rows = static_cast<uint32_t>(n_cells);
    if (compute_isoforms) qr.X_iso.n_rows = static_cast<uint32_t>(n_cells);

    // 5. Output row order is deterministic (content-hashed shard order, sorted lexicographically within each shard).

    // 6. Strictly Scale-Invariant Zipf-Critical Log-Rank Inflection Cell Caller:
    //    On y(t) = log10(max(1, u(10^t))) vs t = log10(rank), -dy/dt = 1.0 is the Zipf integrability boundary
    //    where local molecule flux r * u(r) transitions from rising (cell/ambient plateau) to falling.
    //    Every cliff with -dy/dt > 1.0 is scored by a single dimensionless, strictly scale-invariant functional:
    //      score = slope * ((y_mid - y_min) / (y_max - y_min))^2
    //    which smoothly prioritizes the upper cell-to-ambient cliff over a terminal ambient-to-dust cliff with
    //    zero absolute UMI cutoffs and zero multi-tier fallback ladders.
    qr.obs_p_cell.assign(n_cells, 1.0f);
    qr.obs_is_cell.assign(n_cells, 1);
    qr.n_cells_called = static_cast<int64_t>(n_cells);
    if (n_cells >= 20) {
        std::vector<double> u_desc(n_cells);
        for (size_t i = 0; i < n_cells; ++i) u_desc[i] = std::max(1.0, double(qr.obs_umis[i]));
        std::sort(u_desc.begin(), u_desc.end(), std::greater<double>());
        const size_t r_min = std::min<size_t>(10, n_cells - 1);
        const double t_lo = std::log10(double(r_min));
        const double t_hi = std::log10(double(n_cells));
        if (t_hi > t_lo + 0.05) {
            constexpr int G = 200;
            double tg[G], yg[G], ysm[G], sl[G];
            for (int i = 0; i < G; ++i) {
                tg[i] = t_lo + (t_hi - t_lo) * double(i) / double(G - 1);
                size_t ridx = std::min<size_t>(n_cells - 1, static_cast<size_t>(std::max(0.0, std::round(std::pow(10.0, tg[i])) - 1.0)));
                yg[i] = std::log10(u_desc[ridx]);
            }
            constexpr int R = 12;
            double kern[2 * R + 1], ksum = 0.0;
            for (int k = -R; k <= R; ++k) { kern[k + R] = std::exp(-0.5 * (double(k) / 4.0) * (double(k) / 4.0)); ksum += kern[k + R]; }
            for (int k = 0; k <= 2 * R; ++k) kern[k] /= ksum;
            for (int i = 0; i < G; ++i) {
                double acc_y = 0.0;
                for (int k = -R; k <= R; ++k) {
                    int j = std::clamp(i + k, 0, G - 1);
                    acc_y += yg[j] * kern[k + R];
                }
                ysm[i] = acc_y;
            }
            const double dt = (t_hi - t_lo) / double(G - 1);
            for (int i = 0; i < G; ++i) {
                int i0 = std::max(0, i - 1), i1 = std::min(G - 1, i + 1);
                sl[i] = -(ysm[i1] - ysm[i0]) / (double(i1 - i0) * dt);
            }
            const double y_max = ysm[0], y_min = ysm[G - 1];
            const double y_span = std::max(0.1, y_max - y_min);
            double best_sc = -1.0, best_y = 0.0, best_w = 0.1;
            for (int i = 2; i < G - 2; ++i) {
                if (sl[i] > sl[i - 1] && sl[i] >= sl[i + 1] && sl[i] > 1.0) {
                    int jl = i, jr = i;
                    while (jl > 0 && sl[jl] > 0.5) jl--;
                    while (jr < G - 1 && sl[jr] > 0.5) jr++;
                    double rel_mid = std::clamp((ysm[i] - y_min) / y_span, 0.0, 1.0);
                    double sc = sl[i] * rel_mid * rel_mid;
                    if (sc > best_sc) {
                        best_sc = sc;
                        best_y = ysm[i];
                        best_w = std::max(0.05, 0.25 * std::max(0.05, ysm[jl] - ysm[jr]));
                    }
                }
            }
            if (best_sc > 0.0) {
                int64_t nc = 0;
                for (size_t i = 0; i < n_cells; ++i) {
                    double xi = std::log10(std::max(1.0, double(qr.obs_umis[i])));
                    double p = 1.0 / (1.0 + std::exp(std::clamp((best_y - xi) / best_w, -50.0, 50.0)));
                    qr.obs_p_cell[i] = static_cast<float>(p);
                    qr.obs_is_cell[i] = (p >= 0.5) ? 1 : 0;
                    nc += qr.obs_is_cell[i];
                }
                qr.n_cells_called = nc;
            }
        }
    }

    qr.quant_sec = omp_get_wtime() - t0;
    return qr;
}

} // namespace vernier
