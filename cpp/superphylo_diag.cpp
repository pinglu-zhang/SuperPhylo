// SPDX-License-Identifier: GPL-3.0-or-later
// superphylo-diag: Native C++17 + OpenMP diagnostic, scoring, support-transfer,
// and streaming MSA trimming kernel for SuperPhylo.
// g++ -O3 -std=c++17 -fopenmp -Wall -Wextra superphylo_diag.cpp -o bin/superphylo-diag
#include "checked_io.h"
#include <algorithm>
#include <charconv>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

namespace {

static uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Key128 {
    uint64_t a = 0, b = 0;
    bool operator==(const Key128 &o) const { return a == o.a && b == o.b; }
    bool operator<(const Key128 &o) const { return a != o.a ? a < o.a : b < o.b; }
    Key128 operator^(const Key128 &o) const { return {a ^ o.a, b ^ o.b}; }
};

struct Key128Hash {
    size_t operator()(const Key128 &k) const noexcept {
        return (size_t)(k.a ^ (k.b * 0x9e3779b97f4a7c15ULL));
    }
};

static Key128 leaf_key(int id) {
    uint64_t x = (uint64_t)(id + 1);
    return {mix64(x * 0x517cc1b727220a95ULL), mix64(x * 0x2545f4914f6cdd1dULL ^ 0x123456789abcdef0ULL)};
}

static Key128 canonical_key(Key128 x, Key128 total) {
    Key128 comp = total ^ x;
    return (x < comp) ? x : comp;
}

static string json_escape(const string &s) {
    string out;
    out.reserve(s.size() + 4);
    for (char c : s) {
        switch (c) {
            case '\"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default: out += c; break;
        }
    }
    return out;
}

static string quote_newick(const string &s) {
    if (s.find_first_of(" \t\r\n(),:;[]'\"") == string::npos) return s;
    string out = "'";
    for (char c : s) {
        out += c;
        if (c == '\'') out += c;
    }
    return out + "'";
}

static void append_list_file(const string &list_path, vector<string> &out) {
    ifstream f(list_path);
    if (!f) throw runtime_error("Failed to open list file: " + list_path);
    string line;
    while (getline(f, line)) {
        size_t a = line.find_first_not_of(" \t\r\n");
        if (a == string::npos || line[a] == '#') continue;
        size_t b = line.find_last_not_of(" \t\r\n");
        out.push_back(line.substr(a, b - a + 1));
    }
}

struct Taxa {
    vector<string> names;
    unordered_map<string, int> id;
    vector<Key128> keys;
    Key128 total{};
};

struct RootedTree {
    int n_leaves = 0;
    int root = 0;
    vector<vector<int>> children;
    vector<int> parent;
    vector<int> leaf_id;      // >=0 for leaf, -1 for internal
    vector<double> support;   // raw parsed support, <0 if absent
    vector<double> length;    // raw parsed branch length, <0 if absent
    vector<string> raw_label; // preserved for writer
    vector<int> postorder;    // children before parent
    vector<int> subtree_size;
    vector<Key128> subtree_key;
    vector<int> first_leaf;   // leftmost leaf_id in subtree (for exact iTOL LCA pair)
    vector<int> last_leaf;    // rightmost leaf_id in subtree (for exact iTOL LCA pair)
    bool support_is_percent = false;
};

struct NewickParser {
    string data;
    size_t pos = 0;
    string path;

    explicit NewickParser(const string &p) : path(p) {
        ifstream f(p, ios::binary | ios::ate);
        if (!f) throw runtime_error("Failed to open Newick file: " + p);
        auto sz = f.tellg();
        if (sz <= 0) throw runtime_error("Empty or unreadable Newick file: " + p);
        data.resize((size_t)sz);
        f.seekg(0);
        if (!f.read(data.data(), (streamsize)data.size())) {
            throw runtime_error("Failed to read Newick file: " + p);
        }
    }

    char peek() {
        while (pos < data.size()) {
            while (pos < data.size() && (unsigned char)data[pos] <= ' ') ++pos;
            if (pos >= data.size()) return '\0';
            if (data[pos] != '[') return data[pos];
            int depth = 1;
            while (depth && pos + 1 < data.size()) {
                char c = data[++pos];
                depth += (c == '[') - (c == ']');
            }
            if (depth) throw runtime_error("Unclosed Newick comment in " + path);
            ++pos;
        }
        return '\0';
    }

    string read_label() {
        char c = peek();
        if (c == '\'' || c == '"') {
            string name;
            ++pos;
            while (pos < data.size()) {
                char a = data[pos++];
                if (a == c && (pos >= data.size() || data[pos] != c)) return name;
                if (a == c) ++pos;
                name += a;
            }
            throw runtime_error("Unclosed quoted label in " + path);
        }
        size_t begin = pos;
        while (pos < data.size() && data[pos] != ':' && data[pos] != ',' &&
               data[pos] != '(' && data[pos] != ')' && data[pos] != ';' && data[pos] != '[') ++pos;
        size_t end = pos;
        while (end > begin && (unsigned char)data[end - 1] <= ' ') --end;
        string token = data.substr(begin, end - begin);
        if (token.find_first_of(" \t\r\n]") != string::npos)
            throw runtime_error("Malformed Newick label in " + path);
        return token;
    }

    double read_length() {
        if (peek() != ':') return -1.0;
        ++pos;
        peek();
        if (pos >= data.size()) throw runtime_error("Missing branch length in " + path);
        const char *a = data.data() + pos;
        double val = -1.0;
        auto res = from_chars(a + (*a == '+'), data.data() + data.size(), val);
        if (res.ec == errc{} && isfinite(val)) {
            pos = (size_t)(res.ptr - data.data());
            return max(0.0, val);
        }
        throw runtime_error("Invalid branch length in " + path);
    }

    RootedTree parse(Taxa &taxa, bool define_taxa) {
        RootedTree t;
        auto make_node = [&](int p) -> int {
            int u = (int)t.children.size();
            t.children.emplace_back();
            t.parent.push_back(p);
            t.leaf_id.push_back(-1);
            t.support.push_back(-1.0);
            t.length.push_back(-1.0);
            t.raw_label.emplace_back();
            if (p >= 0) t.children[p].push_back(u);
            return u;
        };

        int cur = make_node(-1);
        vector<int> tip_nodes;
        vector<string> tip_names;

        auto malformed = [&]() { throw runtime_error("Malformed or truncated Newick in " + path); };
        if (peek() != '(') malformed();
        bool need_child = true;
        while (true) {
            char c = peek();
            if (c == '\0') malformed();
            if (c == ';') {
                ++pos;
                if (need_child || cur != 0 || peek() || pos != data.size()) malformed();
                break;
            }
            if (need_child == (c == ',' || c == ')')) malformed();
            need_child = c == '(' || c == ',';
            if (c == '(') {
                ++pos;
                cur = make_node(cur);
            } else if (c == ',') {
                ++pos;
                if (t.parent[cur] < 0) throw runtime_error("Malformed Newick (unexpected ','): " + path);
                cur = make_node(t.parent[cur]);
            } else if (c == ')') {
                ++pos;
                if (t.parent[cur] < 0) throw runtime_error("Malformed Newick (unmatched ')'): " + path);
                cur = t.parent[cur];
                string lbl = read_label();
                t.raw_label[cur] = lbl;
                if (!lbl.empty()) {
                    // Support may be "0.95" or "95/100" -> take first number
                    double val = -1.0;
                    const char *s = lbl.data();
                    auto res = from_chars(s + (*s == '+'), s + lbl.size(), val);
                    if (res.ptr > s) t.support[cur] = val;
                }
                t.length[cur] = read_length();
            } else {
                string lbl = read_label();
                t.raw_label[cur] = lbl;
                if (lbl.empty()) malformed();
                tip_nodes.push_back(cur);
                tip_names.push_back(lbl);
                t.length[cur] = read_length();
            }
        }

        // Collapse unary root wrapper if present
        t.root = 0;
        while (t.children[t.root].size() == 1 && t.raw_label[t.root].empty()) {
            t.root = t.children[t.root][0];
            t.parent[t.root] = -1;
        }

        int n = (int)tip_nodes.size();
        if (n < 4) throw runtime_error("Tree has fewer than 4 leaves (" + to_string(n) + "): " + path);
        t.n_leaves = n;

        if (define_taxa) {
            taxa.names = tip_names;
            sort(taxa.names.begin(), taxa.names.end());
            taxa.id.clear();
            taxa.id.reserve((size_t)n * 2);
            taxa.keys.resize(n);
            taxa.total = {0, 0};
            for (int i = 0; i < n; ++i) {
                taxa.id.emplace(taxa.names[i], i);
                taxa.keys[i] = leaf_key(i);
                taxa.total = taxa.total ^ taxa.keys[i];
            }
            if ((int)taxa.id.size() != n) {
                throw runtime_error("Duplicate leaf labels detected in tree: " + path);
            }
        } else if (n != (int)taxa.names.size()) {
            throw runtime_error("Leaf count mismatch in " + path + ": expected " +
                                to_string(taxa.names.size()) + ", got " + to_string(n));
        }

        vector<char> seen(n, 0);
        for (int i = 0; i < n; ++i) {
            auto it = taxa.id.find(tip_names[i]);
            if (it == taxa.id.end()) {
                throw runtime_error("Leaf '" + tip_names[i] + "' not found in reference taxa (" + path + ")");
            }
            if (seen[it->second]++) throw runtime_error("Duplicate leaf " + tip_names[i] + " in " + path);
            t.leaf_id[tip_nodes[i]] = it->second;
        }

        // Build iterative postorder and compute subtree sizes & 128-bit split hashes
        vector<int> pre;
        pre.reserve(t.children.size());
        vector<int> st{t.root};
        while (!st.empty()) {
            int u = st.back();
            st.pop_back();
            pre.push_back(u);
            for (int v : t.children[u]) st.push_back(v);
        }
        t.postorder.assign(pre.rbegin(), pre.rend());
        int nn = (int)t.children.size();
        t.subtree_size.assign(nn, 0);
        t.subtree_key.assign(nn, {0, 0});
        t.first_leaf.assign(nn, -1);
        t.last_leaf.assign(nn, -1);
        double max_sup = -1.0;

        for (int u : t.postorder) {
            if (t.children[u].empty()) {
                int lid = t.leaf_id[u];
                if (lid >= 0) {
                    t.subtree_size[u] = 1;
                    t.subtree_key[u] = taxa.keys[lid];
                    t.first_leaf[u] = lid;
                    t.last_leaf[u] = lid;
                }
            } else {
                int sz = 0;
                Key128 k{0, 0};
                int fl = -1, ll = -1;
                for (int v : t.children[u]) {
                    sz += t.subtree_size[v];
                    k = k ^ t.subtree_key[v];
                    if (t.first_leaf[v] >= 0) {
                        if (fl < 0) fl = t.first_leaf[v];
                        ll = t.last_leaf[v];
                    }
                }
                t.subtree_size[u] = sz;
                t.subtree_key[u] = k;
                t.first_leaf[u] = fl;
                t.last_leaf[u] = ll;
                if (u != t.root && t.support[u] > max_sup) max_sup = t.support[u];
            }
        }
        t.support_is_percent = (max_sup > 1.0 + 1e-6);
        return t;
    }
};

struct SplitInfo {
    Key128 key;
    int node = -1;
    int minor_size = 0;
    bool minor_is_subtree = true;
    double sh = -1.0;
    double length = -1.0;
};

static vector<SplitInfo> extract_unique_splits(const RootedTree &t, const Taxa &taxa) {
    unordered_map<Key128, size_t, Key128Hash> seen;
    seen.reserve((size_t)t.n_leaves * 2);
    vector<SplitInfo> out;
    out.reserve((size_t)t.n_leaves);
    int n = t.n_leaves;
    for (int u : t.postorder) {
        if (u == t.root || t.children[u].empty()) continue;
        int sz = t.subtree_size[u];
        if (sz <= 1 || sz >= n - 1) continue;
        Key128 ck = canonical_key(t.subtree_key[u], taxa.total);
        double sh = t.support[u];
        if (sh >= 0.0 && t.support_is_percent) sh /= 100.0;
        auto it = seen.find(ck);
        if (it == seen.end()) {
            bool minor_sub = (sz <= n - sz);
            seen.emplace(ck, out.size());
            out.push_back({ck, u, min(sz, n - sz), minor_sub, sh, t.length[u]});
        } else {
            // Binary root split appears on both children of root; keep higher support & sum length
            SplitInfo &s = out[it->second];
            if (sh > s.sh) s.sh = sh;
            if (t.length[u] >= 0.0) {
                s.length = (s.length >= 0.0 ? s.length : 0.0) + t.length[u];
            }
        }
    }
    return out;
}

static void collect_subtree_leaves(const RootedTree &t, int start_node, vector<int> &out) {
    out.clear();
    vector<int> st{start_node};
    while (!st.empty()) {
        int u = st.back();
        st.pop_back();
        if (t.children[u].empty()) {
            if (t.leaf_id[u] >= 0) out.push_back(t.leaf_id[u]);
        } else {
            for (int v : t.children[u]) st.push_back(v);
        }
    }
}

// ============================ SUBCOMMAND 1: diagnose ============================

struct DiagTierStats {
    int total = 0;
    int gold = 0;
    int green = 0;
    int yellow = 0;
    int red_sh = 0;
    int unsupported = 0;
    int sh_high = 0;
    int sh_high_red = 0;
    double sum_ebc = 0.0;
    int tbe_evaluated = 0;
    int tbe_low_20 = 0; // Splits with transfer-tolerance frequency <= 0.20
};

static int cmd_diagnose(int argc, char **argv) {
    string target_path, support_kind = "sh";
    vector<string> rep_paths, list_paths;
    string out_dir;
    double mid_frac = 0.01;
    double deep_frac = 0.05;
    double sh_red = 0.95;
    double ebc_red = 0.20;
    double ebc_green = 0.90;
    double sh_gold = 0.90;
    double tbe_max_frac = 0.05;
    double tbe_max_ebc = -1.0; // <0 => auto: evaluate all non-green (< ebc_green) mid/deep splits
    int tbe_max_edges = 500;
    bool compute_tbe = true;
    int threads = 0;

    for (int i = 0; i < argc; ++i) {
        string a = argv[i];
        if (a == "--tree" && i + 1 < argc) target_path = argv[++i];
        else if (a == "--support-kind" && i + 1 < argc) support_kind = argv[++i];
        else if ((a == "-o" || a == "--out-dir") && i + 1 < argc) out_dir = argv[++i];
        else if (a == "--mid-frac" && i + 1 < argc) mid_frac = parse_fraction_arg(a, argv[++i]);
        else if (a == "--deep-frac" && i + 1 < argc) deep_frac = parse_fraction_arg(a, argv[++i]);
        else if (a == "--sh-red" && i + 1 < argc) sh_red = parse_fraction_arg(a, argv[++i]);
        else if (a == "--ebc-red" && i + 1 < argc) ebc_red = parse_fraction_arg(a, argv[++i]);
        else if (a == "--ebc-green" && i + 1 < argc) ebc_green = parse_fraction_arg(a, argv[++i]);
        else if (a == "--sh-gold" && i + 1 < argc) sh_gold = parse_fraction_arg(a, argv[++i]);
        else if (a == "--tbe-max-frac" && i + 1 < argc) tbe_max_frac = parse_fraction_arg(a, argv[++i]);
        else if (a == "--tbe-max-ebc" && i + 1 < argc) tbe_max_ebc = parse_fraction_arg(a, argv[++i]);
        else if (a == "--tbe-max-edges" && i + 1 < argc) tbe_max_edges = parse_int_arg(a, argv[++i]);
        else if (a == "--no-tbe") compute_tbe = false;
        else if ((a == "-t" || a == "--threads") && i + 1 < argc) threads = parse_int_arg(a, argv[++i]);
        else if (a == "--replicates") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                string item = argv[++i];
                if (!item.empty() && item[0] == '@') {
                    list_paths.push_back(item.substr(1));
                    append_list_file(list_paths.back(), rep_paths);
                }
                else rep_paths.push_back(item);
            }
        } else if (a == "-l" || a == "--list") {
            if (i + 1 >= argc) throw runtime_error("Missing tree list");
            list_paths.push_back(argv[++i]);
            append_list_file(list_paths.back(), rep_paths);
        } else {
            throw runtime_error("Unknown option for diagnose: " + a);
        }
    }
    if (mid_frac >= deep_frac || ebc_red > ebc_green)
        throw runtime_error("Require --mid-frac < --deep-frac and --ebc-red <= --ebc-green");
    if (support_kind != "sh" && support_kind != "ebc" &&
        support_kind != "bootstrap" && support_kind != "unknown")
        throw runtime_error("Expected --support-kind sh, ebc, bootstrap or unknown");
    if (!out_dir.empty()) {
        list_paths.push_back(target_path);
        list_paths.insert(list_paths.end(), rep_paths.begin(), rep_paths.end());
        check_outputs(list_paths, {out_dir + "/edges_diagnostics.tsv", out_dir + "/red_flags.tsv",
                      out_dir + "/depth_summary.tsv", out_dir + "/diagnostics_summary.json",
                      compute_tbe ? out_dir + "/rogue_taxa.tsv" : ""});
    }
    if (target_path.empty() || rep_paths.empty()) {
        throw runtime_error("diagnose requires --tree <target.nwk> and --replicates <r1 ... | @list>");
    }
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads(threads);
#else
    (void)threads;
#endif

    auto t0 = chrono::steady_clock::now();
    Taxa taxa;
    RootedTree target = NewickParser(target_path).parse(taxa, true);
    int n = target.n_leaves;
    int r = (int)rep_paths.size();

    vector<SplitInfo> target_splits = extract_unique_splits(target, taxa);
    if (support_kind != "sh") {
        for (auto &split : target_splits) split.sh = -1.0;
    }
    int ns = (int)target_splits.size();

    unordered_map<Key128, int, Key128Hash> target_map;
    target_map.reserve((size_t)ns * 2 + 16);
    for (int i = 0; i < ns; ++i) target_map.emplace(target_splits[i].key, i);

    vector<RootedTree> reps(r);
    vector<int> exact_counts(ns, 0);
    string err_msg;

    #pragma omp parallel
    {
        vector<int> local_cnt(ns, 0);
        #pragma omp for schedule(dynamic)
        for (int j = 0; j < r; ++j) {
            try {
                RootedTree rt = NewickParser(rep_paths[j]).parse(taxa, false);
                unordered_map<Key128, char, Key128Hash> seen_in_rep;
                seen_in_rep.reserve((size_t)n * 2);
                for (int u : rt.postorder) {
                    if (u == rt.root || rt.children[u].empty()) continue;
                    int sz = rt.subtree_size[u];
                    if (sz <= 1 || sz >= n - 1) continue;
                    Key128 ck = canonical_key(rt.subtree_key[u], taxa.total);
                    if (seen_in_rep.emplace(ck, 1).second) {
                        auto it = target_map.find(ck);
                        if (it != target_map.end()) ++local_cnt[it->second];
                    }
                }
                if (compute_tbe) reps[j] = move(rt);
            } catch (const exception &ex) {
                #pragma omp critical
                {
                    if (err_msg.empty()) err_msg = ex.what();
                }
            }
        }
        #pragma omp critical
        {
            for (int i = 0; i < ns; ++i) exact_counts[i] += local_cnt[i];
        }
    }
    if (!err_msg.empty()) throw runtime_error(err_msg);

    vector<double> ebc(ns, 0.0);
    vector<int> tier(ns, 0); // 0=shallow, 1=mid, 2=deep
    vector<string> light(ns);
    vector<int> tbe_candidates;

    const double eff_tbe_max_ebc = (tbe_max_ebc >= 0.0) ? tbe_max_ebc : ebc_green;
    for (int i = 0; i < ns; ++i) {
        ebc[i] = (double)exact_counts[i] / (double)r;
        double rel = (double)target_splits[i].minor_size / (double)n;
        tier[i] = (rel >= deep_frac) ? 2 : (rel >= mid_frac ? 1 : 0);
        double sh = target_splits[i].sh;
        bool has_sh = (sh >= 0.0);
        if (ebc[i] >= ebc_green) {
            light[i] = (has_sh && sh >= sh_gold) ? "GOLD" : "GREEN";
        } else if (has_sh && sh >= sh_red && ebc[i] < ebc_red) {
            light[i] = "RED_SH";
        } else if (ebc[i] >= ebc_red) {
            light[i] = "YELLOW";
        } else {
            light[i] = "UNSUPPORTED";
        }
        bool tbe_eligible = (tbe_max_ebc >= 0.0)
            ? (ebc[i] <= eff_tbe_max_ebc + 1e-12)
            : (ebc[i] < eff_tbe_max_ebc - 1e-12);
        if (compute_tbe && tier[i] >= 1 && tbe_eligible && target_splits[i].minor_size >= 3) {
            tbe_candidates.push_back(i);
        }
    }

    // Prioritize low-EBC (Red/Unsupported) splits first, then yellow mid/deep splits, largest clades first
    sort(tbe_candidates.begin(), tbe_candidates.end(), [&](int a, int b) {
        bool a_low = (ebc[a] <= ebc_red + 1e-12);
        bool b_low = (ebc[b] <= ebc_red + 1e-12);
        if (a_low != b_low) return a_low > b_low;
        if (target_splits[a].minor_size != target_splits[b].minor_size)
            return target_splits[a].minor_size > target_splits[b].minor_size;
        return a < b;
    });
    if ((int)tbe_candidates.size() > tbe_max_edges) {
        tbe_candidates.resize((size_t)tbe_max_edges);
    }

    vector<double> pert_tbe(ns, -1.0);
    vector<double> pert_tbe_tol(ns, -1.0);
    vector<double> mean_transfer(ns, -1.0);
    vector<int> rogue_leaf_hits(n, 0);
    vector<int> rogue_leaf_edges(n, 0);

    if (compute_tbe && !tbe_candidates.empty()) {
        int nc = (int)tbe_candidates.size();
        #pragma omp parallel
        {
            vector<uint8_t> inA(n, 0);
            vector<int> sub_leaves;
            vector<int> in_cnt;
            vector<uint8_t> in_best_u;
            vector<int> local_rogue_hits(n, 0);
            vector<int> local_rogue_edges(n, 0);

            #pragma omp for schedule(dynamic)
            for (int ci = 0; ci < nc; ++ci) {
                int idx = tbe_candidates[ci];
                const SplitInfo &sp = target_splits[idx];
                int p_sz = sp.minor_size;
                fill(inA.begin(), inA.end(), 0);
                collect_subtree_leaves(target, sp.node, sub_leaves);
                if (sp.minor_is_subtree) {
                    for (int lid : sub_leaves) inA[lid] = 1;
                } else {
                    fill(inA.begin(), inA.end(), 1);
                    for (int lid : sub_leaves) inA[lid] = 0;
                }

                double sum_tbe = 0.0;
                double sum_d = 0.0;
                int tol_hits = 0;
                int max_tol_d = (int)floor(tbe_max_frac * (double)p_sz);
                int rogue_d_cap = max(5, max_tol_d);
                vector<uint8_t> edge_rogue_seen(n, 0);

                for (int j = 0; j < r; ++j) {
                    const RootedTree &rt = reps[j];
                    int nn = (int)rt.children.size();
                    in_cnt.assign(nn, 0);
                    int best_d = p_sz - 1;
                    int best_u = -1;
                    bool best_use_sub = true;

                    for (int u : rt.postorder) {
                        if (rt.children[u].empty()) {
                            int lid = rt.leaf_id[u];
                            in_cnt[u] = (lid >= 0 && inA[lid]) ? 1 : 0;
                        } else {
                            int c = 0;
                            for (int v : rt.children[u]) c += in_cnt[v];
                            in_cnt[u] = c;
                            if (u != rt.root) {
                                int sz = rt.subtree_size[u];
                                if (sz > 1 && sz < n - 1) {
                                    int d_sub = (p_sz - c) + (sz - c);
                                    int d_comp = c + ((n - sz) - (p_sz - c));
                                    if (d_sub < best_d) {
                                        best_d = d_sub;
                                        best_u = u;
                                        best_use_sub = true;
                                    }
                                    if (d_comp < best_d) {
                                        best_d = d_comp;
                                        best_u = u;
                                        best_use_sub = false;
                                    }
                                }
                            }
                        }
                    }
                    sum_d += (double)best_d;
                    sum_tbe += 1.0 - (double)best_d / (double)(p_sz - 1);
                    if (best_d <= max_tol_d) ++tol_hits;

                    // Attribute small transfers (strictly smaller than trivial p_sz - 1) to rogue leaves
                    if (best_u >= 0 && best_d > 0 && best_d < p_sz - 1 && best_d <= rogue_d_cap) {
                        in_best_u.assign(n, 0);
                        collect_subtree_leaves(rt, best_u, sub_leaves);
                        for (int lid : sub_leaves) in_best_u[lid] = 1;
                        for (int lid = 0; lid < n; ++lid) {
                            uint8_t side = best_use_sub ? in_best_u[lid] : (uint8_t)(1 - in_best_u[lid]);
                            if (side != inA[lid]) {
                                ++local_rogue_hits[lid];
                                edge_rogue_seen[lid] = 1;
                            }
                        }
                    }
                }
                for (int lid = 0; lid < n; ++lid) {
                    if (edge_rogue_seen[lid]) ++local_rogue_edges[lid];
                }
                pert_tbe[idx] = sum_tbe / (double)r;
                pert_tbe_tol[idx] = (double)tol_hits / (double)r;
                mean_transfer[idx] = sum_d / (double)r;
            }

            #pragma omp critical
            {
                for (int lid = 0; lid < n; ++lid) {
                    rogue_leaf_hits[lid] += local_rogue_hits[lid];
                    rogue_leaf_edges[lid] += local_rogue_edges[lid];
                }
            }
        }
    }

    DiagTierStats stats[3];
    for (int i = 0; i < ns; ++i) {
        DiagTierStats &st = stats[tier[i]];
        ++st.total;
        st.sum_ebc += ebc[i];
        if (light[i] == "GOLD") { ++st.gold; ++st.green; }
        else if (light[i] == "GREEN") ++st.green;
        else if (light[i] == "YELLOW") ++st.yellow;
        else if (light[i] == "RED_SH") ++st.red_sh;
        else ++st.unsupported;

        if (target_splits[i].sh >= 0 && target_splits[i].sh >= sh_red) {
            ++st.sh_high;
            if (ebc[i] < ebc_red) ++st.sh_high_red;
        }
        if (pert_tbe_tol[i] >= 0.0) {
            ++st.tbe_evaluated;
            if (pert_tbe_tol[i] <= 0.20 + 1e-12) ++st.tbe_low_20;
        }
    }

    static const char *TIER_NAMES[3] = {"shallow", "mid", "deep"};
    if (!out_dir.empty()) {
        // 1. edges_diagnostics.tsv & red_flags.tsv
        ofstream f_all(out_dir + "/edges_diagnostics.tsv", ios::binary);
        ofstream f_red(out_dir + "/red_flags.tsv", ios::binary);
        if (!f_all || !f_red) throw runtime_error("Failed to open output files in: " + out_dir);
        const char *hdr = "edge_id\tclade_size\trel_depth\tdepth_tier\tsh_support\texact_count\tebc\ttraffic_light\tpert_tbe\tpert_tbe_tol\tmean_transfer\tbranch_length\tlca_leaf_a\tlca_leaf_b\n";
        f_all << hdr;
        f_red << hdr;
        for (int i = 0; i < ns; ++i) {
            char buf[384];
            double rel = (double)target_splits[i].minor_size / (double)n;
            snprintf(buf, sizeof(buf),
                     "%d\t%d\t%.6f\t%s\t%.4f\t%d\t%.6f\t%s\t%.4f\t%.4f\t%.3f\t%.6g",
                     i + 1, target_splits[i].minor_size, rel, TIER_NAMES[tier[i]],
                     target_splits[i].sh, exact_counts[i], ebc[i], light[i].c_str(),
                     pert_tbe[i], pert_tbe_tol[i], mean_transfer[i], target_splits[i].length);
            int u = target_splits[i].node;
            int la = (u >= 0 && u < (int)target.first_leaf.size()) ? target.first_leaf[u] : -1;
            int lb = (u >= 0 && u < (int)target.last_leaf.size()) ? target.last_leaf[u] : -1;
            string la_s = (la >= 0) ? taxa.names[la] : "";
            string lb_s = (lb >= 0) ? taxa.names[lb] : "";
            f_all << buf << '\t' << la_s << '\t' << lb_s << '\n';
            if (light[i] == "RED_SH") f_red << buf << '\t' << la_s << '\t' << lb_s << '\n';
        }

        finish_output(f_all, out_dir + "/edges_diagnostics.tsv");
        finish_output(f_red, out_dir + "/red_flags.tsv");

        // 2. depth_summary.tsv
        ofstream f_sum(out_dir + "/depth_summary.tsv", ios::binary);
        f_sum << "depth_tier\ttotal_splits\tgold\tgreen_total\tyellow\tred_sh\tunsupported\tsh_ge_95\tsh_ge_95_red\tred_rate_among_sh95\tmean_ebc\ttbe_evaluated\ttbe_true_conflict\n";
        for (int ti = 0; ti < 3; ++ti) {
            const auto &st = stats[ti];
            double rr = st.sh_high > 0 ? 100.0 * st.sh_high_red / st.sh_high : 0.0;
            double me = st.total > 0 ? st.sum_ebc / st.total : 0.0;
            char buf[320];
            snprintf(buf, sizeof(buf), "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.4f\t%d\t%d\n",
                     TIER_NAMES[ti], st.total, st.gold, st.green, st.yellow, st.red_sh,
                     st.unsupported, st.sh_high, st.sh_high_red, rr, me,
                     st.tbe_evaluated, st.tbe_low_20);
            f_sum << buf;
        }

        finish_output(f_sum, out_dir + "/depth_summary.tsv");

        // 3. rogue_taxa.tsv
        if (compute_tbe) {
            vector<int> ridx;
            for (int lid = 0; lid < n; ++lid) if (rogue_leaf_hits[lid] > 0) ridx.push_back(lid);
            sort(ridx.begin(), ridx.end(), [&](int a, int b) {
                if (rogue_leaf_hits[a] != rogue_leaf_hits[b]) return rogue_leaf_hits[a] > rogue_leaf_hits[b];
                return rogue_leaf_edges[a] > rogue_leaf_edges[b];
            });
            ofstream f_rog(out_dir + "/rogue_taxa.tsv", ios::binary);
            f_rog << "rank\tleaf_id\ttransfer_hits\taffected_edges\n";
            int limit = min((int)ridx.size(), 500);
            for (int k = 0; k < limit; ++k) {
                int lid = ridx[k];
                f_rog << (k + 1) << '\t' << taxa.names[lid] << '\t'
                      << rogue_leaf_hits[lid] << '\t' << rogue_leaf_edges[lid] << '\n';
            }
            finish_output(f_rog, out_dir + "/rogue_taxa.tsv");
        }
    }

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ostringstream js;
    js << fixed << setprecision(4);
    js << "{"
       << "\"n_leaves\":" << n
       << ",\"n_replicates\":" << r
       << ",\"compute_tbe\":" << (compute_tbe ? "true" : "false")
       << ",\"support_kind\":\"" << support_kind << "\""
       << ",\"n_target_splits\":" << ns
       << defaultfloat << setprecision(17)
       << ",\"thresholds\":{\"mid_frac\":" << mid_frac
       << ",\"deep_frac\":" << deep_frac
       << ",\"sh_red\":" << sh_red
       << ",\"ebc_red\":" << ebc_red
       << ",\"ebc_green\":" << ebc_green
       << ",\"sh_gold\":" << sh_gold << ",\"tbe_max_frac\":" << tbe_max_frac
       << ",\"tbe_max_ebc\":" << eff_tbe_max_ebc << "}"
       << fixed << setprecision(4)
       << ",\"tiers\":{";
    for (int ti = 0; ti < 3; ++ti) {
        const auto &st = stats[ti];
        if (ti > 0) js << ",";
        js << "\"" << TIER_NAMES[ti] << "\":{"
           << "\"total\":" << st.total
           << ",\"gold\":" << st.gold
           << ",\"green\":" << st.green
           << ",\"yellow\":" << st.yellow
           << ",\"red_sh\":" << st.red_sh
           << ",\"unsupported\":" << st.unsupported
           << ",\"sh_ge_95\":" << st.sh_high
           << ",\"sh_ge_95_red\":" << st.sh_high_red
           << ",\"red_pct_among_sh95\":" << (st.sh_high > 0 ? 100.0 * st.sh_high_red / st.sh_high : 0.0)
           << ",\"mean_ebc\":" << (st.total > 0 ? st.sum_ebc / st.total : 0.0)
           << ",\"tbe_evaluated\":" << st.tbe_evaluated
           << ",\"tbe_true_conflict\":" << st.tbe_low_20
           << "}";
    }
    js << "},\"elapsed_s\":" << dt << "}";
    string out_json = js.str();
    if (!out_dir.empty()) {
        ofstream fj(out_dir + "/diagnostics_summary.json", ios::binary);
        fj << out_json << "\n";
        finish_output(fj, out_dir + "/diagnostics_summary.json");
    }
    printf("%s\n", out_json.c_str());
    check_stdout();
    return 0;
}

// ============================ SUBCOMMAND 2: taxonomy ============================

struct TaxBest {
    double f1 = 0.0;
    double prec = 0.0;
    double rec = 0.0;
    int node = -1;
    bool use_sub = true;
    int tp = 0;
    int clade_sz = 0;
    double support = -1.0;
};

static vector<TaxBest> score_tree_taxonomy(const RootedTree &t, const vector<int> &leaf_tax,
                                           const vector<int> &tax_tot, int k) {
    int n = t.n_leaves;
    int nn = (int)t.children.size();
    vector<TaxBest> best(k);
    // The count matrix uses nn * min(k, 64) * sizeof(int) bytes per active batch.
    // One million nodes and 64 taxa with 32-bit counts require about 244 MiB.
    const int BATCH = 64;
    for (int b0 = 0; b0 < k; b0 += BATCH) {
        int b1 = min(k, b0 + BATCH);
        int bw = b1 - b0;
        vector<int> cnt((size_t)nn * bw, 0);
        for (int u : t.postorder) {
            int *row = cnt.data() + (size_t)u * bw;
            if (t.children[u].empty()) {
                int lid = t.leaf_id[u];
                if (lid >= 0) {
                    int tx = leaf_tax[lid];
                    if (tx >= b0 && tx < b1) row[tx - b0] = 1;
                }
            } else {
                for (int v : t.children[u]) {
                    const int *vrow = cnt.data() + (size_t)v * bw;
                    for (int j = 0; j < bw; ++j) row[j] += vrow[j];
                }
                if (u != t.root) {
                    int sz = t.subtree_size[u];
                    if (sz > 0 && sz < n) {
                        double sup = t.support[u];
                        if (sup >= 0.0 && t.support_is_percent) sup /= 100.0;
                        for (int j = 0; j < bw; ++j) {
                            int ti = b0 + j;
                            int tot = tax_tot[ti];
                            int tp_a = row[j];
                            if (tp_a > 0) {
                                double f1_a = (2.0 * tp_a) / (double)(sz + tot);
                                if (f1_a > best[ti].f1 + 1e-12 ||
                                    (fabs(f1_a - best[ti].f1) <= 1e-12 && sup > best[ti].support)) {
                                    best[ti] = {f1_a, (double)tp_a / sz, (double)tp_a / tot,
                                                u, true, tp_a, sz, sup};
                                }
                            }
                            int tp_b = tot - tp_a;
                            if (tp_b > 0) {
                                int sz_b = n - sz;
                                double f1_b = (2.0 * tp_b) / (double)(sz_b + tot);
                                if (f1_b > best[ti].f1 + 1e-12 ||
                                    (fabs(f1_b - best[ti].f1) <= 1e-12 && sup > best[ti].support)) {
                                    best[ti] = {f1_b, (double)tp_b / sz_b, (double)tp_b / tot,
                                                u, false, tp_b, sz_b, sup};
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return best;
}

static int cmd_taxonomy(int argc, char **argv) {
    string tree_path, tax_path, out_json_path, details_tsv;
    vector<string> rep_paths, list_paths;
    string col_spec = "1"; // 0-based column index (1 = second column) or header name
    int min_size = 2;
    double shattered_cut = 0.80;
    int threads = 0;

    for (int i = 0; i < argc; ++i) {
        string a = argv[i];
        if (a == "--tree" && i + 1 < argc) tree_path = argv[++i];
        else if (a == "--tax" && i + 1 < argc) tax_path = argv[++i];
        else if (a == "--col" && i + 1 < argc) col_spec = argv[++i];
        else if (a == "--min-size" && i + 1 < argc) min_size = parse_int_arg(a, argv[++i]);
        else if (a == "--shattered-cut" && i + 1 < argc) shattered_cut = parse_fraction_arg(a, argv[++i]);
        else if (a == "--details" && i + 1 < argc) details_tsv = argv[++i];
        else if ((a == "-o" || a == "--out") && i + 1 < argc) out_json_path = argv[++i];
        else if ((a == "-t" || a == "--threads") && i + 1 < argc) threads = parse_int_arg(a, argv[++i]);
        else if (a == "--replicates") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                string item = argv[++i];
                if (!item.empty() && item[0] == '@') {
                    list_paths.push_back(item.substr(1));
                    append_list_file(list_paths.back(), rep_paths);
                }
                else rep_paths.push_back(item);
            }
        } else {
            throw runtime_error("Unknown option for taxonomy: " + a);
        }
    }
    list_paths.push_back(tree_path);
    list_paths.push_back(tax_path);
    list_paths.insert(list_paths.end(), rep_paths.begin(), rep_paths.end());
    check_outputs(list_paths, {details_tsv, out_json_path});
    if (tree_path.empty() || tax_path.empty()) {
        throw runtime_error("taxonomy requires --tree <tree.nwk> and --tax <tax.tsv>");
    }
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads(threads);
#else
    (void)threads;
#endif

    auto t0 = chrono::steady_clock::now();
    Taxa taxa;
    RootedTree target = NewickParser(tree_path).parse(taxa, true);
    int n = target.n_leaves;

    // Parse taxonomy TSV
    ifstream tf(tax_path);
    if (!tf) throw runtime_error("Failed to open taxonomy TSV: " + tax_path);
    int col_idx = 1;
    bool col_is_int = true;
    for (char c : col_spec) if (c < '0' || c > '9') col_is_int = false;
    if (col_is_int) col_idx = parse_int_arg("--col", col_spec);

    unordered_map<string, string> raw_map;
    string line;
    bool first_line = true;
    char delim = '\t';
    auto trim_ws = [](string s) -> string {
        size_t a = 0;
        while (a < s.size() && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r')) ++a;
        size_t b = s.size();
        while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r')) --b;
        return s.substr(a, b - a);
    };
    auto split_row = [](const string &ln, char d) -> vector<string> {
        vector<string> cols;
        if (d == ',') {
            string cur;
            bool in_q = false;
            for (size_t i = 0; i < ln.size(); ++i) {
                char c = ln[i];
                if (in_q) {
                    if (c == '"') {
                        if (i + 1 < ln.size() && ln[i + 1] == '"') { cur.push_back('"'); ++i; }
                        else in_q = false;
                    } else cur.push_back(c);
                } else if (c == '"' && cur.find_first_not_of(" \t") == string::npos) {
                    cur.clear();
                    in_q = true;
                } else if (c == ',') {
                    cols.push_back(cur);
                    cur.clear();
                } else {
                    cur.push_back(c);
                }
            }
            cols.push_back(cur);
        } else {
            size_t start = 0;
            while (true) {
                size_t tab = ln.find(d, start);
                if (tab == string::npos) {
                    cols.push_back(ln.substr(start));
                    break;
                }
                cols.push_back(ln.substr(start, tab - start));
                start = tab + 1;
            }
        }
        return cols;
    };
    while (getline(tf, line)) {
        if (line.empty()) continue;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (first_line) {
            if (line.size() >= 3 && (unsigned char)line[0] == 0xEF &&
                (unsigned char)line[1] == 0xBB && (unsigned char)line[2] == 0xBF) {
                line.erase(0, 3);
            }
            if (line.empty()) continue;
            if (line.find('\t') == string::npos && line.find(',') != string::npos) delim = ',';
        }
        vector<string> cols = split_row(line, delim);
        if (first_line) {
            first_line = false;
            for (auto &c : cols) c = trim_ws(c);
            string key = cols[0];
            transform(key.begin(), key.end(), key.begin(), [](unsigned char c) { return std::tolower(c); });
            const bool header = key == "leaf_id" || key == "id" || key == "seq_id" || key == "taxon" ||
                key == "taxon_id" || key == "tip" || key == "name" || key == "sequence";
            if (!col_is_int) {
                auto found = find(cols.begin() + 1, cols.end(), col_spec);
                if (!header || found == cols.end())
                    throw runtime_error("Column '" + col_spec + "' not found in " + tax_path);
                col_idx = int(found - cols.begin());
            }
            if (col_idx >= (int)cols.size())
                throw runtime_error("Column " + col_spec + " out of range in " + tax_path);
            if (header) continue;
        }
        if ((int)cols.size() > col_idx) {
            string id = trim_ws(cols[0]);
            string val = trim_ws(cols[col_idx]);
            if (!id.empty() && !val.empty()) raw_map[id] = val;
        }
    }

    if (first_line) throw runtime_error("Empty taxonomy file: " + tax_path);
    map<string, int> tax_counts;
    for (int lid = 0; lid < n; ++lid) {
        auto it = raw_map.find(taxa.names[lid]);
        if (it != raw_map.end()) ++tax_counts[it->second];
    }
    vector<string> active_taxa;
    unordered_map<string, int> tax_to_idx;
    vector<int> tax_tot;
    for (const auto &kv : tax_counts) {
        if (kv.second >= min_size) {
            tax_to_idx[kv.first] = (int)active_taxa.size();
            active_taxa.push_back(kv.first);
            tax_tot.push_back(kv.second);
        }
    }
    int k = (int)active_taxa.size();
    vector<int> leaf_tax(n, -1);
    for (int lid = 0; lid < n; ++lid) {
        auto it = raw_map.find(taxa.names[lid]);
        if (it != raw_map.end()) {
            auto jt = tax_to_idx.find(it->second);
            if (jt != tax_to_idx.end()) leaf_tax[lid] = jt->second;
        }
    }

    vector<TaxBest> best = score_tree_taxonomy(target, leaf_tax, tax_tot, k);

    // Optional ensemble monophyly across replicates
    int r = (int)rep_paths.size();
    vector<int> rep_mono_cnt(k, 0);
    vector<double> rep_f1_sum(k, 0.0);
    if (r > 0 && k > 0) {
        string err_msg;
        #pragma omp parallel for schedule(dynamic)
        for (int j = 0; j < r; ++j) {
            try {
                RootedTree rt = NewickParser(rep_paths[j]).parse(taxa, false);
                auto rb = score_tree_taxonomy(rt, leaf_tax, tax_tot, k);
                #pragma omp critical
                {
                    for (int ti = 0; ti < k; ++ti) {
                        if (rb[ti].f1 >= 1.0 - 1e-12) ++rep_mono_cnt[ti];
                        rep_f1_sum[ti] += rb[ti].f1;
                    }
                }
            } catch (const exception &ex) {
                #pragma omp critical
                {
                    if (err_msg.empty()) err_msg = ex.what();
                }
            }
        }
        if (!err_msg.empty()) throw runtime_error(err_msg);
    }

    // Dissect interleaved foreign taxa for shattered clades
    vector<string> top_interleaved(k, "");
    vector<int> sub_leaves;
    vector<uint8_t> in_clade(n, 0);
    for (int ti = 0; ti < k; ++ti) {
        if (best[ti].node >= 0 && best[ti].f1 < shattered_cut) {
            fill(in_clade.begin(), in_clade.end(), 0);
            collect_subtree_leaves(target, best[ti].node, sub_leaves);
            if (best[ti].use_sub) {
                for (int lid : sub_leaves) in_clade[lid] = 1;
            } else {
                fill(in_clade.begin(), in_clade.end(), 1);
                for (int lid : sub_leaves) in_clade[lid] = 0;
            }
            unordered_map<string, int> foreign;
            for (int lid = 0; lid < n; ++lid) {
                if (in_clade[lid] && leaf_tax[lid] != ti) {
                    auto it = raw_map.find(taxa.names[lid]);
                    string lbl = (it != raw_map.end()) ? it->second : "UNLABELED";
                    ++foreign[lbl];
                }
            }
            vector<pair<int, string>> fv;
            for (const auto &kv : foreign) fv.emplace_back(kv.second, kv.first);
            sort(fv.begin(), fv.end(), [](const auto &a, const auto &b) {
                return a.first != b.first ? a.first > b.first : a.second < b.second;
            });
            ostringstream oss;
            for (size_t m = 0; m < min((size_t)3, fv.size()); ++m) {
                if (m > 0) oss << ";";
                oss << fv[m].second << ":" << fv[m].first;
            }
            top_interleaved[ti] = oss.str();
        }
    }

    if (!details_tsv.empty()) {
        ofstream fout(details_tsv, ios::binary);
        if (!fout) throw runtime_error("Failed to open details TSV: " + details_tsv);
        fout << "taxon\tn_leaves\tbest_f1\tprecision\trecall\tmonophyletic\tbest_edge_support\tcore\tsplit_off\tinterleaved\tensemble_mono_rate\tensemble_mean_f1\ttop_interleaved_taxa\n";
        for (int ti = 0; ti < k; ++ti) {
            int tot = tax_tot[ti];
            int core = best[ti].tp;
            int split_off = tot - core;
            int inter = best[ti].clade_sz - core;
            int mono = best[ti].f1 >= 1.0 - 1e-12 ? 1 : 0;
            double ens_m = r > 0 ? 100.0 * rep_mono_cnt[ti] / r : -1.0;
            double ens_f1 = r > 0 ? 100.0 * rep_f1_sum[ti] / r : -1.0;
            ostringstream row;
            row << fixed << setprecision(4) << active_taxa[ti] << '\t' << tot << '\t'
                << 100.0 * best[ti].f1 << '\t' << 100.0 * best[ti].prec << '\t'
                << 100.0 * best[ti].rec << '\t' << mono << '\t' << best[ti].support << '\t'
                << core << '\t' << split_off << '\t' << inter << '\t'
                << setprecision(2) << ens_m << '\t' << setprecision(4) << ens_f1 << '\t'
                << top_interleaved[ti] << '\n';
            fout << row.str();
        }
        finish_output(fout, details_tsv);
    }

    int mono_cnt = 0, f1_99 = 0, shattered_cnt = 0;
    double sum_f1 = 0.0;
    vector<double> f1s;
    f1s.reserve(k);
    for (int ti = 0; ti < k; ++ti) {
        double v = best[ti].f1;
        sum_f1 += v;
        f1s.push_back(v);
        if (v >= 1.0 - 1e-12) ++mono_cnt;
        if (v >= 0.99 - 1e-12) ++f1_99;
        if (v < shattered_cut) ++shattered_cnt;
    }
    double med_f1 = 0.0;
    if (!f1s.empty()) {
        sort(f1s.begin(), f1s.end());
        med_f1 = (f1s.size() % 2 == 1)
            ? f1s[f1s.size() / 2]
            : 0.5 * (f1s[f1s.size() / 2 - 1] + f1s[f1s.size() / 2]);
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    ostringstream js;
    js << fixed << setprecision(4);
    js << "{"
       << "\"n_leaves\":" << n
       << ",\"shattered_cut\":" << defaultfloat << setprecision(17) << shattered_cut
       << fixed << setprecision(4) << ",\"n_taxa\":" << k
       << ",\"monophyletic\":" << mono_cnt
       << ",\"monophyly_rate\":" << (k > 0 ? 100.0 * mono_cnt / k : 0.0)
       << ",\"f1_ge_99\":" << f1_99
       << ",\"shattered_lt_" << (int)round(shattered_cut * 100) << "\":" << shattered_cnt
       << ",\"mean_f1\":" << (k > 0 ? 100.0 * sum_f1 / k : 0.0)
       << ",\"median_f1\":" << (100.0 * med_f1)
       << ",\"n_replicates\":" << r
       << ",\"per_taxon_f1\":{";
    for (int ti = 0; ti < k; ++ti) {
        if (ti > 0) js << ",";
        js << "\"" << json_escape(active_taxa[ti]) << "\":" << (100.0 * best[ti].f1);
    }
    js << "},\"elapsed_s\":" << dt << "}";
    string out_json = js.str();
    if (!out_json_path.empty()) {
        ofstream fj(out_json_path, ios::binary);
        fj << out_json << "\n";
        finish_output(fj, out_json_path);
    }
    printf("%s\n", out_json.c_str());
    check_stdout();
    return 0;
}

// ============================ SUBCOMMAND 3: benchmark ============================

static int cmd_benchmark(int argc, char **argv) {
    string pred_path, truth_path;
    double mid_frac = 0.01, deep_frac = 0.05;
    int mid_cut = -1, deep_cut = -1;

    for (int i = 0; i < argc; ++i) {
        string a = argv[i];
        if (a == "--tree" && i + 1 < argc) pred_path = argv[++i];
        else if (a == "--truth" && i + 1 < argc) truth_path = argv[++i];
        else if (a == "--mid-frac" && i + 1 < argc) mid_frac = parse_fraction_arg(a, argv[++i]);
        else if (a == "--deep-frac" && i + 1 < argc) deep_frac = parse_fraction_arg(a, argv[++i]);
        else if (a == "--mid-cut" && i + 1 < argc) mid_cut = parse_int_arg(a, argv[++i]);
        else if (a == "--deep-cut" && i + 1 < argc) deep_cut = parse_int_arg(a, argv[++i]);
        else throw runtime_error("Unknown option for benchmark: " + a);
    }
    if ((mid_cut > 0) != (deep_cut > 0) || (mid_cut > 0 && mid_cut >= deep_cut))
        throw runtime_error("Supply both --mid-cut and --deep-cut with mid < deep");
    if (mid_frac >= deep_frac)
        throw runtime_error("Require --mid-frac < --deep-frac");
    if (pred_path.empty() || truth_path.empty()) {
        throw runtime_error("benchmark requires --tree <pred.nwk> and --truth <truth.nwk>");
    }

    auto t0 = chrono::steady_clock::now();
    Taxa taxa;
    RootedTree truth = NewickParser(truth_path).parse(taxa, true);
    RootedTree pred = NewickParser(pred_path).parse(taxa, false);
    int n = truth.n_leaves;

    auto t_splits = extract_unique_splits(truth, taxa);
    auto p_splits = extract_unique_splits(pred, taxa);

    unordered_map<Key128, int, Key128Hash> p_map;
    p_map.reserve(p_splits.size() * 2 + 16);
    for (const auto &s : p_splits) p_map.emplace(s.key, s.minor_size);

    auto get_tier = [&](int sz) -> int {
        if (mid_cut > 0 && deep_cut > 0) {
            return (sz >= deep_cut) ? 2 : (sz >= mid_cut ? 1 : 0);
        }
        double rel = (double)sz / (double)n;
        return (rel >= deep_frac) ? 2 : (rel >= mid_frac ? 1 : 0);
    };

    int t_cnt[3] = {0, 0, 0}, p_cnt[3] = {0, 0, 0}, h_cnt[3] = {0, 0, 0};
    int hit_all = 0;
    for (const auto &s : t_splits) {
        int ti = get_tier(s.minor_size);
        ++t_cnt[ti];
        if (p_map.find(s.key) != p_map.end()) {
            ++h_cnt[ti];
            ++hit_all;
        }
    }
    for (const auto &s : p_splits) ++p_cnt[get_tier(s.minor_size)];

    int nt = (int)t_splits.size(), np = (int)p_splits.size();
    int rf = (nt - hit_all) + (np - hit_all);
    double nrf = (nt + np) > 0 ? (double)rf / (double)(nt + np) : 0.0;
    double rec = nt > 0 ? 100.0 * hit_all / nt : 0.0;
    double prec = np > 0 ? 100.0 * hit_all / np : 0.0;
    double f1 = (prec + rec) > 0 ? 2.0 * prec * rec / (prec + rec) : 0.0;

    static const char *TIER_NAMES[3] = {"shallow", "mid", "deep"};
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    ostringstream js;
    js << fixed << setprecision(4);
    js << "{"
       << "\"n_leaves\":" << n
       << ",\"truth_splits\":" << nt
       << ",\"pred_splits\":" << np
       << ",\"shared_splits\":" << hit_all
       << ",\"rf\":" << rf
       << ",\"nrf\":" << nrf
       << ",\"tree_acc\":" << rec
       << ",\"recall\":" << rec
       << ",\"precision\":" << prec
       << ",\"f1\":" << f1
       << ",\"stratification\":\"" << ((mid_cut > 0 && deep_cut > 0) ? "absolute" : "relative") << "\""
       << ",\"tiers\":{";
    for (int ti = 0; ti < 3; ++ti) {
        if (ti > 0) js << ",";
        double tr = t_cnt[ti] > 0 ? 100.0 * h_cnt[ti] / t_cnt[ti] : 0.0;
        double tp = p_cnt[ti] > 0 ? 100.0 * h_cnt[ti] / p_cnt[ti] : 0.0;
        double tf = (tr + tp) > 0 ? 2.0 * tr * tp / (tr + tp) : 0.0;
        js << "\"" << TIER_NAMES[ti] << "\":{"
           << "\"truth\":" << t_cnt[ti]
           << ",\"pred\":" << p_cnt[ti]
           << ",\"shared\":" << h_cnt[ti]
           << ",\"recall\":" << tr
           << ",\"precision\":" << tp
           << ",\"f1\":" << tf
           << "}";
    }
    js << "},\"shallow\":" << (t_cnt[0] > 0 ? 100.0 * h_cnt[0] / t_cnt[0] : 0.0)
       << ",\"mid\":" << (t_cnt[1] > 0 ? 100.0 * h_cnt[1] / t_cnt[1] : 0.0)
       << ",\"deep\":" << (t_cnt[2] > 0 ? 100.0 * h_cnt[2] / t_cnt[2] : 0.0)
       << ",\"elapsed_s\":" << dt << "}";
    printf("%s\n", js.str().c_str());
    check_stdout();
    return 0;
}

// ============================ SUBCOMMAND 4: transfer-support ============================

static void write_rooted_tree(const string &out_path, const RootedTree &t, const Taxa &taxa,
                              const vector<double> &new_sup) {
    ofstream out(out_path, ios::binary);
    if (!out) throw runtime_error("Failed to open output tree: " + out_path);

    // Use an explicit stack for deep trees.
    vector<pair<int, int>> st{{t.root, 0}};
    char numbuf[64];
    while (!st.empty()) {
        auto &[u, idx] = st.back();
        if (t.children[u].empty()) {
            out << quote_newick(taxa.names[t.leaf_id[u]]);
            if (t.length[u] >= 0.0) {
                snprintf(numbuf, sizeof(numbuf), ":%.9g", t.length[u]);
                out << numbuf;
            }
            st.pop_back();
        } else if (idx == (int)t.children[u].size()) {
            out << ')';
            if (u != t.root) {
                if (new_sup[u] >= 0.0) {
                    snprintf(numbuf, sizeof(numbuf), "%.9g", new_sup[u]);
                    out << numbuf;
                }
                if (t.length[u] >= 0.0) {
                    snprintf(numbuf, sizeof(numbuf), ":%.9g", t.length[u]);
                    out << numbuf;
                }
            }
            st.pop_back();
        } else {
            out << (idx == 0 ? '(' : ',');
            int v = t.children[u][idx++];
            st.emplace_back(v, 0);
        }
    }
    out << ";\n";
    finish_output(out, out_path);
}

static int cmd_transfer_support(int argc, char **argv) {
    string topo_path, sup_path, out_path;
    for (int i = 0; i < argc; ++i) {
        string a = argv[i];
        if (a == "--topology" && i + 1 < argc) topo_path = argv[++i];
        else if (a == "--support" && i + 1 < argc) sup_path = argv[++i];
        else if ((a == "-o" || a == "--out") && i + 1 < argc) out_path = argv[++i];
        else throw runtime_error("Unknown option for transfer-support: " + a);
    }
    check_outputs({topo_path, sup_path}, {out_path});
    if (topo_path.empty() || sup_path.empty() || out_path.empty()) {
        throw runtime_error("transfer-support requires --topology <mllen.nwk> --support <ebc.nwk> --out <merged.nwk>");
    }

    auto t0 = chrono::steady_clock::now();
    Taxa taxa;
    RootedTree topo = NewickParser(topo_path).parse(taxa, true);
    RootedTree sup = NewickParser(sup_path).parse(taxa, false);
    int n = topo.n_leaves;

    auto sup_splits = extract_unique_splits(sup, taxa);
    unordered_map<Key128, double, Key128Hash> sup_map;
    sup_map.reserve(sup_splits.size() * 2 + 16);
    for (const auto &s : sup_splits) {
        if (s.sh >= 0.0) sup_map.emplace(s.key, s.sh);
    }

    vector<double> transferred(topo.children.size(), -1.0);
    int matched = 0, total_internal = 0;
    for (int u : topo.postorder) {
        if (u == topo.root || topo.children[u].empty()) continue;
        int sz = topo.subtree_size[u];
        if (sz <= 1 || sz >= n - 1) continue;
        ++total_internal;
        Key128 ck = canonical_key(topo.subtree_key[u], taxa.total);
        auto it = sup_map.find(ck);
        if (it != sup_map.end()) {
            transferred[u] = it->second;
            ++matched;
        }
    }

    write_rooted_tree(out_path, topo, taxa, transferred);
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("{\"n_leaves\":%d,\"internal_nodes\":%d,\"matched_supports\":%d,\"out_nwk\":\"%s\",\"elapsed_s\":%.6f}\n",
           n, total_internal, matched, json_escape(out_path).c_str(), dt);
    check_stdout();
    return 0;
}

// ============================ SUBCOMMAND 5: trim (O(ncols) RAM) ============================

static int cmd_trim(int argc, char **argv) {
    string in_path, out_path;
    double max_gap = 0.90;
    for (int i = 0; i < argc; ++i) {
        string a = argv[i];
        if ((a == "-i" || a == "--in") && i + 1 < argc) in_path = argv[++i];
        else if ((a == "-o" || a == "--out") && i + 1 < argc) out_path = argv[++i];
        else if (a == "--max-gap" && i + 1 < argc) max_gap = parse_fraction_arg(a, argv[++i]);
        else throw runtime_error("Unknown option for trim: " + a);
    }
    check_outputs({in_path}, {out_path});
    if (in_path.empty() || out_path.empty()) {
        throw runtime_error("trim requires --in <in.afa> --out <out.afa> [--max-gap 0.90]");
    }

    auto t0 = chrono::steady_clock::now();
    // Pass 1: count sequences & per-column gaps in O(ncols) memory
    ifstream f1(in_path, ios::binary);
    if (!f1) throw runtime_error("Failed to open input MSA: " + in_path);
    vector<uint32_t> gap_cnt;
    size_t n_seqs = 0;
    size_t col_pos = 0;
    size_t ncols = 0;
    string line;

    auto finish_seq_p1 = [&]() {
        if (n_seqs == 1) {
            ncols = col_pos;
        } else if (n_seqs > 1 && col_pos != ncols) {
            throw runtime_error("Inconsistent MSA sequence length at record #" + to_string(n_seqs) +
                                ": expected " + to_string(ncols) + ", got " + to_string(col_pos));
        }
        col_pos = 0;
    };

    while (getline(f1, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (n_seqs > 0) finish_seq_p1();
            ++n_seqs;
        } else {
            if (n_seqs == 0) throw runtime_error("MSA data before first '>' header: " + in_path);
            if (n_seqs == 1 && col_pos + line.size() > gap_cnt.size()) {
                gap_cnt.resize(col_pos + line.size(), 0);
            }
            for (char c : line) {
                if (c == ' ' || c == '\t') continue;
                if (n_seqs == 1 && col_pos >= gap_cnt.size()) gap_cnt.push_back(0);
                if (col_pos < gap_cnt.size() && (c == '-' || c == '.')) ++gap_cnt[col_pos];
                ++col_pos;
            }
        }
    }
    if (n_seqs > 0) finish_seq_p1();
    if (f1.bad()) throw runtime_error("Cannot read " + in_path);
    f1.close();

    if (n_seqs == 0 || ncols == 0) {
        throw runtime_error("Empty MSA file: " + in_path);
    }

    uint32_t max_gaps = (uint32_t)floor((double)n_seqs * max_gap + 1e-12);
    vector<uint8_t> keep(ncols, 0);
    size_t kept_cols = 0;
    for (size_t i = 0; i < ncols; ++i) {
        if (gap_cnt[i] <= max_gaps) {
            keep[i] = 1;
            ++kept_cols;
        }
    }

    // Pass 2: stream filtered columns directly to output and count post-trim residue coverage
    ifstream f2(in_path, ios::binary);
    if (!f2) throw runtime_error("Cannot reopen " + in_path);
    ofstream fout(out_path, ios::binary);
    if (!fout) throw runtime_error("Failed to open trimmed output MSA: " + out_path);
    string seq_buf;
    seq_buf.reserve(kept_cols + 1);
    string cur_id;
    size_t cur_non_gap = 0;
    size_t n_all_gap_seqs = 0;
    size_t n_low_cov_seqs = 0;
    vector<string> all_gap_ids;
    bool in_rec = false;
    col_pos = 0;

    auto finish_rec_p2 = [&]() {
        if (kept_cols > 0) {
            if (cur_non_gap == 0) {
                ++n_all_gap_seqs;
                if (all_gap_ids.size() < 20) all_gap_ids.push_back(cur_id);
            } else if ((double)cur_non_gap * 20.0 < (double)kept_cols) {
                ++n_low_cov_seqs;
            }
        }
        seq_buf.push_back('\n');
        fout.write(seq_buf.data(), (streamsize)seq_buf.size());
        seq_buf.clear();
        cur_non_gap = 0;
    };

    while (getline(f2, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (in_rec) finish_rec_p2();
            size_t id_start = line.find_first_not_of(" \t", 1);
            if (id_start == string::npos) cur_id.clear();
            else {
                size_t id_end = line.find_first_of(" \t", id_start);
                cur_id = (id_end == string::npos) ? line.substr(id_start) : line.substr(id_start, id_end - id_start);
            }
            fout.write(line.data(), (streamsize)line.size());
            fout.put('\n');
            in_rec = true;
            col_pos = 0;
        } else {
            for (char c : line) {
                if (c == ' ' || c == '\t') continue;
                if (col_pos < ncols && keep[col_pos]) {
                    seq_buf.push_back(c);
                    if (c != '-' && c != '.') ++cur_non_gap;
                }
                ++col_pos;
            }
        }
    }
    if (in_rec) finish_rec_p2();
    if (f2.bad()) throw runtime_error("Cannot read " + in_path);
    finish_output(fout, out_path);

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ostringstream ids_js;
    ids_js << '[';
    for (size_t i = 0; i < all_gap_ids.size(); ++i) {
        if (i) ids_js << ',';
        ids_js << '"' << json_escape(all_gap_ids[i]) << '"';
    }
    ids_js << ']';
    printf("{\"n_sequences\":%zu,\"raw_cols\":%zu,\"kept_cols\":%zu,\"retention_pct\":%.2f,"
           "\"max_gap\":%.4f,\"n_all_gap_seqs\":%zu,\"all_gap_ids\":%s,\"n_low_cov_seqs\":%zu,\"elapsed_s\":%.6f}\n",
           n_seqs, ncols, kept_cols, 100.0 * (double)kept_cols / (double)ncols,
           max_gap, n_all_gap_seqs, ids_js.str().c_str(), n_low_cov_seqs, dt);
    check_stdout();
    return 0;
}

static void print_help(const char *prog, FILE *stream = stderr) {
    fprintf(stream,
            "superphylo-diag 1.0.0 - Phylogenetic diagnostics and alignment utilities\n"
            "Usage: %s <subcommand> [options]\n\n"
            "Subcommands:\n"
            "  diagnose          Compare replicate split frequencies and local support by depth\n"
            "                    --support-kind sh|ebc|bootstrap|unknown (default sh)\n"
            "  taxonomy          Measure clade F1 and monophyly across replicate trees\n"
            "  benchmark         Reference-tree RF/Precision/Recall/F1 stratified by relative or absolute depth\n"
            "  transfer-support  Transfer split supports (EBC) onto a branch-length-refitted tree\n"
            "  trim              Filter alignment columns by gap fraction in two passes\n\n"
            "  -h, --help        Show usage\n"
            "  -v, --version     Print version and exit\n",
            prog);
}

} // namespace

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "superphylo-diag: error: missing subcommand\n");
        print_help(argv[0]);
        return 1;
    }
    string cmd = argv[1];
    try {
        if (argc >= 3 && (string(argv[2]) == "-h" || string(argv[2]) == "--help")) {
            const map<string, string> usage = {
                {"diagnose", "--tree TREE --replicates TREE... [--out-dir DIR] [--support-kind sh|ebc|bootstrap|unknown]\n"
                             "  [--mid-frac F] [--deep-frac F] [--sh-red F] [--ebc-red F] [--ebc-green F] [--sh-gold F]\n"
                             "  [--no-tbe] [--tbe-max-frac F] [--tbe-max-ebc F] [--tbe-max-edges N] [--threads N]"},
                {"taxonomy", "--tree TREE --tax TSV [--col NAME|INDEX] [--details TSV] [--out JSON]\n"
                             "  [--min-size N] [--shattered-cut F] [--replicates TREE...] [--threads N]\n"
                             "  Columns are 0-based. Column 0 holds leaf IDs. The first rank is column 1."},
                {"benchmark", "--tree TREE --truth TREE [--mid-frac F --deep-frac F | --mid-cut N --deep-cut N]"},
                {"transfer-support", "--topology TREE --support TREE --out TREE"},
                {"trim", "--in MSA --out MSA [--max-gap F]"}
            };
            auto it = usage.find(cmd);
            if (it != usage.end()) {
                printf("Usage: %s %s %s\n", argv[0], cmd.c_str(), it->second.c_str());
                return 0;
            }
        }
        if (cmd == "-h" || cmd == "--help") {
            print_help(argv[0], stdout);
            return 0;
        } else if (cmd == "-v" || cmd == "--version") {
            printf("superphylo-diag 1.0.0\n");
            return 0;
        } else if (cmd == "diagnose") {
            return cmd_diagnose(argc - 2, argv + 2);
        } else if (cmd == "taxonomy") {
            return cmd_taxonomy(argc - 2, argv + 2);
        } else if (cmd == "benchmark") {
            return cmd_benchmark(argc - 2, argv + 2);
        } else if (cmd == "transfer-support") {
            return cmd_transfer_support(argc - 2, argv + 2);
        } else if (cmd == "trim") {
            return cmd_trim(argc - 2, argv + 2);
        } else {
            fprintf(stderr, "superphylo-diag: error: Unknown subcommand: %s\n", cmd.c_str());
            print_help(argv[0]);
            return 1;
        }
    } catch (const exception &ex) {
        fprintf(stderr, "superphylo-diag: error: %s\n", ex.what());
        return 1;
    }
}
