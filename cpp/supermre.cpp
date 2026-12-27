// SPDX-License-Identifier: GPL-3.0-or-later
// SuperMRE: Landmark-guided Tree-Median Extended Majority-Rule Consensus
// g++ -O3 -std=c++17 -fopenmp supermre.cpp -o supermre
// supermre [options] out.nwk tree1.nwk [tree2.nwk ...]
#include "checked_io.h"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

// Each vertex heads a list in a single edge pool, regardless of degree.
struct Edge {
    int to, next;
    double support, length;
};

struct Vertex {
    int head = -1, degree = 0;
};

struct Taxa {
    vector<string> names;
    unordered_map<string, int> id;
};

struct Tree {
    vector<int> parent, order;      // preorder, with the anchor leaf first
    vector<double> weight, length; // confidence and distance to parent
    vector<double> raw_length;     // unnormalized parsed branch lengths (-1 if absent)
    int size() const { return (int)parent.size(); }
};

struct Newick {
    string data;
    size_t pos = 0;
    string source_path;

    explicit Newick(const char *path) : source_path(path ? path : "") {
        ifstream file(path, ios::binary | ios::ate);
        if (!file) {
            throw runtime_error("Failed to open Newick file: " + source_path);
        }
        auto sz = file.tellg();
        if (sz <= 0) {
            throw runtime_error("Empty or unreadable Newick file: " + source_path);
        }
        data.resize((size_t)sz);
        file.seekg(0);
        if (!file.read(data.data(), (streamsize)data.size())) {
            throw runtime_error("Failed to read Newick file: " + source_path);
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
            if (depth) throw runtime_error("Unclosed Newick comment in " + source_path);
            ++pos;
        }
        return '\0';
    }

    string label() {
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
            throw runtime_error("Unclosed quoted label in " + source_path);
        }
        size_t begin = pos;
        while (pos < data.size() && data[pos] != ':' && data[pos] != ',' &&
               data[pos] != '(' && data[pos] != ')' && data[pos] != ';' && data[pos] != '[') ++pos;
        size_t end = pos;
        while (end > begin && (unsigned char)data[end-1] <= ' ') --end;
        string token = data.substr(begin, end - begin);
        if (token.find_first_of(" \t\r\n]") != string::npos)
            throw runtime_error("Malformed Newick label in " + source_path);
        return token;
    }

    Tree read(Taxa &taxa, bool first) {
        // Count the tips while tokenizing. Internal nodes get their final
        // numbers after the label dictionary has been established.
        vector<Vertex> graph;
        vector<Edge> edges;
        vector<int> stack, tips;
        vector<string> names;
        graph.reserve(2 * taxa.names.size());
        edges.reserve(4 * taxa.names.size());
        auto add = [&](int u, int v, double s, double l) {
            edges.push_back({v,graph[u].head,s,l});
            graph[u].head = (int)edges.size()-1;
            ++graph[u].degree;
        };
        auto malformed = [&]() { throw runtime_error("Malformed or truncated Newick in " + source_path); };
        if (peek() != '(') malformed();
        bool need_child = true;
        while (true) {
            char c = peek();
            if (c == '\0') malformed();
            if (c == ';') {
                ++pos;
                if (need_child || !stack.empty() || peek() || pos != data.size()) malformed();
                break;
            }
            if (need_child == (c == ',' || c == ')')) malformed();
            need_child = c == '(' || c == ',';
            if (c == ',') {
                if (stack.empty()) malformed();
                ++pos;
                continue;
            }
            if (c == '(') {
                stack.push_back((int)graph.size());
                graph.emplace_back();
                ++pos;
                continue;
            }
            int u;
            double support = -1, length = -1;
            if (c == ')') {
                ++pos;
                if (stack.empty()) {
                    throw runtime_error("Malformed Newick (unmatched ')'): " + source_path);
                }
                u = stack.back();
                stack.pop_back();
                string s = label();
                if (!s.empty()) {
                    double parsed = -1;
                    if (parse_double_prefix(s.data(), s.data() + s.size(), parsed) > s.data())
                        support = parsed;
                }
            } else {
                u = (int)graph.size();
                graph.emplace_back();
                tips.push_back(u);
                names.push_back(label());
                if (names.back().empty()) malformed();
            }
            if (peek() == ':') {
                ++pos;
                peek();
                if (pos == data.size()) malformed();
                {
                    const char *a = data.data() + pos;
                    const char *endp = parse_double_prefix(a, data.data() + data.size(), length);
                    if (endp == a || !isfinite(length)) malformed();
                    pos = (size_t)(endp - data.data());
                    length = max(0.,length);
                }
            }
            if (!stack.empty()) {
                int p = stack.back();
                add(p,u,support,length);
                add(u,p,support,length);
            }
        }

        int n = (int)tips.size();
        if (n < 4) {
            throw runtime_error("Tree has fewer than 4 leaves (" + to_string(n) + "): " + source_path);
        }
        if (first) {
            taxa.names = names;
            sort(taxa.names.begin(), taxa.names.end());
            taxa.id.reserve(n * 2);
            for (int i = 0; i < n; ++i) taxa.id.emplace(taxa.names[i], i);
            if ((int)taxa.id.size() != n) {
                throw runtime_error("Duplicate leaf labels detected in tree: " + source_path);
            }
        } else if (n != (int)taxa.names.size()) {
            throw runtime_error("Leaf count mismatch in " + source_path + ": expected " +
                                to_string(taxa.names.size()) + ", got " + to_string(n));
        }
        const auto &id = taxa.id;
        vector<int> index(graph.size(), -2);
        vector<char> seen(n, 0);
        int anchor = 0;
        for (int i = 0; i < n; ++i) {
            auto it = id.find(names[i]);
            if (it == id.end()) {
                throw runtime_error("Unknown leaf label '" + names[i] + "' in tree: " + source_path);
            }
            if (seen[it->second]++) throw runtime_error("Duplicate leaf " + names[i] + " in " + source_path);
            index[tips[i]] = it->second;
            if (index[tips[i]] == 0) anchor = tips[i];
        }
        // Strip unary wrappers above the actual root. The parent edge
        // was added last when the child's closing parenthesis was read.
        int root = 0;
        while (graph[root].degree == 1) {
            root = edges[graph[root].head].to;
            auto &v = graph[root];
            v.head = edges[v.head].next;
            --v.degree;
        }
        // Only tips and branching vertices survive in the unrooted tree.
        int m = n;
        for (const auto &v : graph) m += v.degree >= 3;
        Tree t;
        t.parent.resize(m);
        t.order.reserve(m);
        t.weight.resize(m);
        t.length.resize(m);
        int next = n;
        stack.push_back(anchor);
        t.parent[0] = -1;
        while (!stack.empty()) {
            int u = stack.back();
            stack.pop_back();
            int x = index[u];
            t.order.push_back(x);
            for (int i = graph[u].head; i >= 0; i = edges[i].next) {
                int prev = u, v = edges[i].to;
                double support = edges[i].support, length = edges[i].length;
                // A binary serialization root and internal unary nodes
                // subdivide a single split. Keep its strongest support.
                while (graph[v].degree == 2) {
                    int j = graph[v].head;
                    if (edges[j].to == prev) j = edges[j].next;
                    prev = v;
                    v = edges[j].to;
                    support = max(support,edges[j].support);
                    if (edges[j].length >= 0) length = max(0.,length) + edges[j].length;
                }
                if (index[v] == t.parent[x]) continue;
                if (graph[v].degree >= 3) index[v] = next++;
                int y = index[v];
                t.parent[y] = x;
                t.weight[y] = support;
                t.length[y] = length;
                stack.push_back(v);
            }
        }
        // Keep unnormalized branch lengths for consensus output before scaling.
        t.raw_length = t.length;
        // Conditional reliability of an observed split. A length competes
        // against the typical positive internal length in this tree. The
        // ratio is invariant under a change of evolutionary distance units.
        vector<double> lengths;
        for (int u = n+1; u < m; ++u)
            if (t.length[u] > 0) lengths.push_back(t.length[u]);
        double scale = 1;
        if (!lengths.empty()) {
            auto mid = lengths.begin() + lengths.size()/2;
            nth_element(lengths.begin(),mid,lengths.end());
            scale = *mid;
            if (lengths.size()%2 == 0) scale = (scale + *max_element(lengths.begin(),mid))/2;
        }
        bool percent = *max_element(t.weight.begin(),t.weight.end()) > 1;
        for (int u = 1; u < m; ++u) {
            double &w = t.weight[u], &l = t.length[u];
            w = w < 0 ? 1 : percent ? w/100 : w;
            if (l >= 0 && !lengths.empty()) w *= l/(l+scale);
            l = l < 0 ? 1 : l/scale;
        }
        return t;
    }
};

// A pair of 64-bit XOR fingerprints supports both union of
// disjoint sets and taking the complement relative to a known total.
static uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Key {
    uint64_t a = 0, b = 0;
    bool operator==(Key k) const { return a == k.a && b == k.b; }
    Key operator^(Key k) const { return {a ^ k.a, b ^ k.b}; }
};
static Key tag(int i) { return {mix(2ULL*i), mix(2ULL*i+1)}; }

struct Split {
    Key key;
    int count = 0, node = -1;
};

struct Counts {
    vector<Split> slots;

    explicit Counts(size_t edges) {
        size_t capacity = 1;
        while (capacity < edges + edges/2 + 1) capacity *= 2;
        slots.resize(capacity);
    }

    size_t slot(Key k) const {
        size_t mask = slots.size()-1, h = k.a & mask;
        while (slots[h].count && !(slots[h].key == k)) h = (h+1) & mask;
        return h;
    }
    Split &operator[](Key k) { return slots[slot(k)]; }
    const Split &operator[](Key k) const { return slots[slot(k)]; }
};

// The consensus has the same anchor as the inputs. Node n is its neighbor.
// A resolution of a multifurcation only changes the parents of its children.
struct Consensus {
    int n;
    vector<int> parent, size, proj_count;
    vector<char> is_residual;
    vector<Key> key;

    explicit Consensus(int n) : n(n), parent(n+1, n), size(n+1, 1), proj_count(n+1, 0), is_residual(n+1, 0), key(n+1) {
        parent[0] = -1;
        parent[n] = 0;
        size[n] = n-1;
        for (int i = 0; i < n; ++i) key[i] = tag(i);
    }

    int add(int p, int leaves, Key k, int pcnt = 0, char residual = 0) {
        parent.push_back(p);
        size.push_back(leaves);
        proj_count.push_back(pcnt);
        is_residual.push_back(residual);
        key.push_back(k);
        return (int)parent.size()-1;
    }

    vector<vector<int>> children() const {
        vector<vector<int>> ch(parent.size());
        for (int i = 1; i < (int)parent.size(); ++i)
            if (parent[i] >= 0) ch[parent[i]].push_back(i);
        for (int u = n; u < (int)parent.size(); ++u) {
            sort(ch[u].begin(), ch[u].end(), [&](int a, int b) {
                return key[a].a != key[b].a ? key[a].a < key[b].a : key[a].b < key[b].b;
            });
        }
        return ch;
    }
};

struct KeyHash {
    size_t operator()(Key k) const noexcept {
        return (size_t)(k.a ^ (k.b * 0x9e3779b97f4a7c15ULL));
    }
};

static Consensus majority(const vector<Tree> &trees, int n, Counts &counts,
                          vector<vector<Key>> &keys) {
    Consensus c(n);
    int r = (int)trees.size();
    keys.assign(r, {});
    vector<vector<int>> sizes(r);
    #pragma omp parallel for
    for (int j = 0; j < r; ++j) {
        const auto &t = trees[j];
        auto &k = keys[j];
        auto &s = sizes[j];
        k.resize(t.size());
        s.resize(t.size());
        for (int i = t.size()-1; i >= 1; --i) {
            int u = t.order[i], p = t.parent[u];
            if (u < n) { k[u] = tag(u); s[u] = 1; }
            k[p] = k[p] ^ k[u];
            s[p] += s[u];
        }
    }
    c.key[n] = keys[0][n];
    for (int j = 0; j < r; ++j) {
        for (int u = n+1; u < trees[j].size(); ++u) {
            Key k = keys[j][u];
            auto &e = counts[k];
            e.key = k;
            if (++e.count == r/2 + 1) e.node = c.add(n, sizes[j][u], k);
        }
    }
    // Two strict majorities co-occur in some replicate, including each
    // majority clade and its immediate majority parent. Take the smallest
    // containing ancestor seen over all replicates.
    vector<int> above;
    for (int j = 0; j < r; ++j) {
        const Tree &t = trees[j];
        above.resize(t.size());
        above[n] = n;
        for (int i = 2; i < t.size(); ++i) {
            int u = t.order[i], p = above[t.parent[u]];
            int v = u < n ? u : counts[keys[j][u]].node;
            above[u] = v < 0 ? p : v;
            if (v >= 0 && c.size[p] < c.size[c.parent[v]]) c.parent[v] = p;
        }
    }
    return c;
}

// A polytomy of degree d is a problem on d blocks, one for each incident
// component. Block 0 is the component on the parent side of the vertex.
struct Layout {
    vector<vector<int>> ch;
    vector<int> polytomies, order, begin, end;

    explicit Layout(const Consensus &c)
        : ch(c.children()), begin(ch.size()), end(ch.size()) {
        vector<int> todo{c.n};
        order.push_back(0);
        while (!todo.empty()) {
            int u = todo.back();
            todo.pop_back();
            begin[u] = (int)order.size();
            end[u] = begin[u] + c.size[u];
            if (u < c.n) order.push_back(u);
            else {
                if (ch[u].size() > 2) polytomies.push_back(u);
                todo.insert(todo.end(), ch[u].begin(), ch[u].end());
            }
        }
    }
};

// Index a permutation by successive bits (a wavelet matrix). A block is
// an interval in the consensus leaf order, possibly complemented. Its
// values are positions in a replicate's leaf order.
struct Range {
    int l, r;
    bool outside;
};

struct Ranks {
    int n, bits = 0;
    vector<vector<int>> zero;

    explicit Ranks(vector<int> a) : n((int)a.size()) {
        while ((1 << bits) < n) ++bits;
        vector<int> b(n);
        for (int bit = bits-1; bit >= 0; --bit) {
            auto &z = zero.emplace_back(n+1);
            for (int i = 0; i < n; ++i) z[i+1] = z[i] + !(a[i] & (1 << bit));
            int l = 0, h = z[n];
            for (int x : a) b[(x & (1 << bit)) ? h++ : l++] = x;
            a.swap(b);
        }
    }

    int less(int l, int r, int x) const {
        if (!x || l == r) return 0;
        if (x == n) return r-l;
        int result = 0, bit = bits;
        for (const auto &z : zero) {
            int a = z[l], b = z[r];
            if ((x >> --bit) & 1) {
                result += b-a;
                l += z[n]-a;
                r += z[n]-b;
            } else {
                l = a;
                r = b;
            }
        }
        return result;
    }

    int kth(Range q, int k) const {
        int l = q.l, r = q.r, x = 0, bit = bits;
        for (const auto &z : zero) {
            int a = z[l], b = z[r];
            // The entire array is a permutation of [0,n), so the total
            // population of each prefix is known even for a complement.
            int half = 1 << --bit;
            int count = q.outside ? min(half, n-x) - (b-a) : b-a;
            if (k < count) {
                l = a;
                r = b;
            } else {
                k -= count;
                x += half;
                l += z[n]-a;
                r += z[n]-b;
            }
        }
        return x;
    }
};

// One skip pointer per vertex. Adjacent jumps of the same length combine
// into a jump twice as long plus one edge, keeping path queries logarithmic
// even on a caterpillar.
struct Index {
    const Tree &t;
    vector<int> lo, hi, leaves, jump, depth;
    vector<double> peak, distance;
    bool preferChild = false;

    explicit Index(const Tree &t, int n)
        : t(t), lo(t.size()), hi(t.size()), jump(t.size()), depth(t.size()),
          peak(t.weight), distance(t.size()) {
        leaves.reserve(n);
        for (int u : t.order) {
            lo[u] = hi[u] = (int)leaves.size();
            if (u < n) {
                leaves.push_back(u);
                ++hi[u];
            }
            if (!u) continue;
            int p = t.parent[u], a = jump[p], b = jump[a];
            depth[u] = depth[p]+1;
            distance[u] = distance[p] + t.length[u];
            jump[u] = p;
            if (depth[p]-depth[a] == depth[a]-depth[b]) {
                jump[u] = b;
                peak[u] = max(peak[u], max(peak[p], peak[a]));
            }
        }
        for (int i = t.size()-1; i > 0; --i) {
            int u = t.order[i], p = t.parent[u];
            hi[p] = max(hi[p], hi[u]);
            // At most one edge has equal tip counts on its two sides.
            // Resolve a midpoint tie there by unordered tip fingerprints.
            if (2*(hi[u]-lo[u]) == n) {
                uint64_t in = 0, out = 0;
                for (int j = 0; j < n; ++j)
                    (lo[u] <= j && j < hi[u] ? in : out) ^= mix(leaves[j]);
                preferChild = in < out;
            }
        }
    }

    bool contains(int a, int b) const { return lo[a] <= lo[b] && hi[b] <= hi[a]; }

    int lca(int a, int b) const {
        while (!contains(a,b)) a = contains(jump[a],b) ? t.parent[a] : jump[a];
        return a;
    }

    double path_weight(int u, int ancestor) const {
        double s = 0;
        while (u != ancestor) {
            if (depth[jump[u]] >= depth[ancestor]) {
                s = max(s, peak[u]);
                u = jump[u];
            } else {
                s = max(s, t.weight[u]);
                u = t.parent[u];
            }
        }
        return s;
    }

    // The median set on a tree is a path. For even m, every descendant
    // subtree containing exactly half the block contains at least one of
    // its two middle DFS positions. The deepest weak majorities on those
    // paths find the endpoints. If they coincide the other endpoint is
    // the deepest strict majority (possibly the same vertex).
    int median(const Ranks &rank, Range q, int size) const {
        int half = size/2;
        int a = leaves[rank.kth(q,half)];
        if (size == 1) return a;
        auto ascend = [&](int u, int need) {
            auto enough = [&](int v) {
                int l = lo[v], r = hi[v];
                if (r-l < need) return false;
                if (rank.n-(r-l) <= size-need) return true;
                int k = rank.less(q.l,q.r,r) - rank.less(q.l,q.r,l);
                return (q.outside ? r-l-k : k) >= need;
            };
            if (need == 1 || u == 0) return u;
            while (!enough(t.parent[u]))
                u = enough(jump[u]) ? t.parent[u] : jump[u];
            return t.parent[u];
        };
        if (size%2) return ascend(a,half+1);
        int b = leaves[rank.kth(q,half-1)];
        int x = ascend(a,half), y = ascend(b,half);
        if (x == y) y = ascend(a,half+1);
        if (x == y) return x;

        // Snap the metric midpoint to the nearest vertex. Use the
        // combinatorial metric when the entire path has zero length.
        int z = lca(x,y);
        bool flat = distance[x] == distance[z] && distance[y] == distance[z];
        auto height = [&](int v) { return flat ? double(depth[v]) : distance[v]; };
        if (height(x) < height(y)) swap(x,y);
        double target = height(z) + (height(x)-height(y))/2;
        if (target == height(z)) return z;
        while (height(t.parent[x]) > target)
            x = height(jump[x]) > target ? jump[x] : t.parent[x];
        int p = t.parent[x];
        double down = height(x)-target, up = target-height(p);
        if (down != up) return down < up ? x : p;
        // On a tied edge the larger side minimizes total tip distance.
        int twice = 2*(hi[x]-lo[x]);
        return (twice == rank.n ? preferChild : twice > rank.n) ? x : p;
    }
};

struct Branch {
    int l, r;
    double weight;
};

struct Sample {
    vector<int> order;
    vector<Branch> edges;

    // Rotate circular intervals to exclude the chosen tip.
    void orient(int tip) {
        int d = (int)order.size();
        int p = (int)(find(order.begin(),order.end(),tip) - order.begin());
        rotate(order.begin(),order.begin()+p,order.end());
        for (auto &e : edges) {
            int start = (e.l + d-p)%d, k = e.r-e.l;
            if (start == 0 || start+k > d) {
                start = (start+k)%d;
                k = d-k;
            }
            e.l = start;
            e.r = start+k;
        }
    }

    // DFS of the virtual tree of block medians. A contracted path
    // contributes at most one vote, from its strongest separating edge.
    void project(const Index &idx, const int *pos, int d) {
        order.resize(d);
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int a, int b) {
            int x = pos[a], y = pos[b];
            if (idx.lo[x] != idx.lo[y]) return idx.lo[x] < idx.lo[y];
            if (idx.hi[x] != idx.hi[y]) return idx.hi[x] > idx.hi[y];
            return a < b;
        });
        struct Path { int vertex, start; };
        vector<Path> path;
        auto close = [&](int ancestor, int end) {
            auto [x,l] = path.back();
            path.pop_back();
            if (end-l >= 2 && end-l <= d-2)
                edges.push_back({l,end,idx.path_weight(x,ancestor)});
        };
        for (int i = 0; i < d; ++i) {
            int x = pos[order[i]];
            if (!path.empty()) {
                int a = idx.lca(path.back().vertex,x);
                while (path.back().vertex != a) {
                    int l = path.back().start;
                    if (path.size() > 1 && idx.depth[path[path.size()-2].vertex] >= idx.depth[a])
                        close(path[path.size()-2].vertex,i);
                    else {
                        close(a,i);
                        path.push_back({a,l});
                    }
                }
            }
            if (path.empty() || path.back().vertex != x) path.push_back({x,i});
        }
        while (path.size() > 1) close(path[path.size()-2].vertex,d);
        orient(0);
        // The two branches of a degree-two virtual root give one split.
        if (edges.empty()) return;
        auto &last = edges.back();
        for (auto &e : edges) {
            if (&e == &last) break;
            if (e.l == last.l && e.r == last.r) {
                e.weight = max(e.weight,last.weight);
                edges.pop_back();
                break;
            }
        }
    }
};

struct Candidate {
    Key key;
    double weight;
    int count, exact;
    int tree, l, r;
};

// Store just one interval witness per split. The block fingerprints are
// unions of real taxa, so the original exact count is available even for
// a plurality that never co-occurred with its majority parent.
static vector<Candidate> candidates(const vector<Sample> &profile, const vector<Key> &blocks,
                                    const Counts &counts) {
    size_t edges = 0;
    for (auto &s : profile) edges += s.edges.size();
    vector<int> table(2*edges+1,-1);
    vector<Candidate> result;
    vector<Key> prefix(blocks.size()+1);
    for (int j = 0; j < (int)profile.size(); ++j) {
        const auto &s = profile[j];
        for (int i = 0; i < (int)s.order.size(); ++i)
            prefix[i+1] = prefix[i] ^ blocks[s.order[i]];
        for (auto [l,r,w] : s.edges) {
            Key k = prefix[l] ^ prefix[r];
            size_t h = k.a % table.size();
            while (table[h] >= 0 && !(result[table[h]].key == k))
                if (++h == table.size()) h = 0;
            if (table[h] < 0) {
                table[h] = (int)result.size();
                result.push_back({k,0,0,counts[k].count,j,l,r});
            }
            auto &e = result[table[h]];
            ++e.count;
            e.weight += w;
        }
    }
    return result;
}

// Each incident component already represents m concordant tips. Also
// credit local replication: conditional on one observation,
// (f-1)/(R-1) estimates the probability of seeing the split again. Share
// this probability among the k-1 partners on its short side and take the
// strongest neighborhood. Replicate count does not set the mass scale.
// Separate the two populations by least squares in log mass, requiring
// three landmarks to identify an unrooted attachment.
static vector<int> landmarks(const vector<int> &mass, const vector<Candidate> &votes,
                             const vector<Sample> &profile) {
    int d = (int)mass.size();
    vector<double> x(d);
    for (auto &v : votes) if (v.count > 1) {
        int start = v.l, k = v.r-v.l;
        if (k > d-k) { start = v.r; k = d-k; }
        if (2*k == d) continue;
        double repeat = double(v.count-1)/(profile.size()-1)/(k-1);
        for (int i = 0; i < k; ++i) {
            int b = profile[v.tree].order[(start+i)%d];
            x[b] = max(x[b],repeat);
        }
    }
    vector<int> a(d);
    iota(a.begin(),a.end(),0);
    for (int b : a) x[b] = log(mass[b]) + log1p(x[b]);
    sort(a.begin(),a.end(),[&](int i, int j) {
        return x[i] != x[j] ? x[i] > x[j] : i < j;
    });
    double mean = accumulate(x.begin(),x.end(),0.)/d;
    double sum = 0, best = 0;
    int cut = 0;
    for (int i = 1; i < d; ++i) {
        sum += x[a[i-1]] - mean;
        if (i < 3 || x[a[i-1]] == x[a[i]]) continue;
        double between = sum*sum/i/(d-i);
        if (between > best) { best = between; cut = i; }
    }
    a.resize(cut);
    return a;
}

struct Graft {
    Key key;
    double weight;
    int count, tree, l, r;
};

// On pruning non-landmarks a chain of edges becomes a single edge.
// Its nested intervals all have the same landmark fingerprint. The
// difference of consecutive intervals is exactly the set grafted there.
// Include the terminal cuts so that a placement next to one landmark
// competes on the same footing as an internal placement.
struct Track {
    Key key;
    int l, r;
    double weight, outer;
};

static vector<Track> trace(Sample &s, const vector<char> &core, int pivot, int tree,
                           vector<vector<Graft>> &ballots) {
    s.orient(pivot);
    int d = (int)core.size();
    vector<Key> prefix(d+1);
    vector<Branch> branches = s.edges;
    branches.push_back({1,d,-1});
    for (int i = 0; i < d; ++i) {
        int b = s.order[i];
        prefix[i+1] = prefix[i];
        if (core[b]) {
            prefix[i+1] = prefix[i] ^ tag(b);
            if (i) branches.push_back({i,i+1,-1});
        }
    }
    sort(branches.begin(),branches.end(),[](Branch a, Branch b) {
        return a.r != b.r ? a.r < b.r : a.l > b.l;
    });
    vector<Track> paths;
    Counts index(branches.size());
    for (auto [l,r,w] : branches) {
        Key k = prefix[l] ^ prefix[r];
        if (k == Key{}) continue;
        auto &e = index[k];
        double outer = w < 0 ? 1 : w;
        if (!e.count) {
            e = {k,1,(int)paths.size()};
            paths.push_back({k,l,r,w,outer});
            continue;
        }
        auto &p = paths[e.node];
        double weight = min(outer,p.outer);
        auto record = [&](int i) {
            auto &v = ballots[s.order[i]];
            auto it = find_if(v.begin(),v.end(),[&](Graft g) { return g.key == k; });
            if (it == v.end()) v.push_back({k,weight,1,tree,p.l,p.r});
            else { it->weight += weight; ++it->count; }
        };
        for (int i = l; i < p.l; ++i) record(i);
        for (int i = p.r; i < r; ++i) record(i);
        p = {k,l,r,max(w,p.weight),outer};
    }
    return paths;
}

// Conditional mode of the graft position given each restricted tree.
// Preserve unplaced tips at their observed multifurcation. Reinsert all
// tips voting for the same edge together, leaving their order unresolved.
// Root-invariant boundary-crossing damping: for each polished split, damp
// its weight by the minimum empirical side-stay frequency among non-trivial
// regrafted clades (mass >= max(2, 0.5% of split minor mass)) whose graft
// ballots actually cross the split boundary.
static Sample regraft(const vector<Sample> &profile, int j, const vector<char> &core,
                      vector<Track> &paths, const vector<vector<Graft>> &ballots,
                      const vector<int> &mass) {
    const auto &s = profile[j];
    int d = (int)s.order.size(), m = (int)paths.size();
    sort(paths.begin(),paths.end(),[](const Track &a, const Track &b) {
        return a.r != b.r ? a.r < b.r : a.l > b.l;
    });
    Counts host(m);
    vector<int> up(m, -1), stack, pos(d);
    for (int i = m-1; i >= 0; --i) {
        while (!stack.empty() && paths[stack.back()].l > paths[i].l) stack.pop_back();
        if (!stack.empty()) up[i] = stack.back();
        stack.push_back(i);
        host[paths[i].key] = {paths[i].key,1,i};
    }
    for (int i = 0; i < d; ++i) pos[s.order[i]] = i;
    vector<int> first(m,-1), vertex(m,-1), next(d,-1), begin(d);
    vector<char> moved(d);
    for (int b = 0; b < d; ++b) if (!ballots[b].empty()) {
        auto g = ballots[b].front();
        int h = host[g.key].node;
        bool edge = h >= 0;
        if (!edge) {
            // The modal edge can be contracted or contradicted here.
            // Attach at the LCA of its landmark side. Every displayed
            // split compatible with that edge then puts b on the same
            // side it would occupy if the edge had been present.
            for (int i = g.l; i < g.r; ++i) {
                int a = profile[g.tree].order[i];
                if (!core[a]) continue;
                if (h < 0) h = host[tag(a)].node;
                while (paths[h].l > pos[a] || paths[h].r <= pos[a]) h = up[h];
            }
        }
        int &head = edge ? first[h] : vertex[h];
        next[b] = head;
        head = b;
        moved[b] = true;
    }
    int r_tot = (int)profile.size();
    struct CrossEv { int mass_b; int stay_cnt; };
    vector<vector<CrossEv>> cross_pre(m), cross_post(m);
    vector<int> acc_pre(m, 0), acc_post(m, 0), touched_u;
    for (int b = 0; b < d; ++b) {
        if (!moved[b] || mass[b] < 2) continue;
        if ((int)ballots[b].size() == 1 && ballots[b][0].count == r_tot) continue;
        struct BPos { int h; int count; bool is_edge; };
        vector<BPos> bps;
        bps.reserve(ballots[b].size());
        int ph = -1;
        bool pe = false;
        int lca = -1;
        for (const auto &g : ballots[b]) {
            int hg = host[g.key].node;
            bool eg = hg >= 0;
            if (!eg) {
                for (int ii = g.l; ii < g.r; ++ii) {
                    int a = profile[g.tree].order[ii];
                    if (!core[a]) continue;
                    if (hg < 0) hg = host[tag(a)].node;
                    while (hg >= 0 && (paths[hg].l > pos[a] || paths[hg].r <= pos[a])) hg = up[hg];
                }
            }
            if (hg >= 0) {
                bps.push_back({hg, g.count, eg});
                if (ph < 0) { ph = hg; pe = eg; }
                if (lca < 0) {
                    lca = hg;
                } else {
                    while (lca >= 0 && (paths[lca].l > paths[hg].l || paths[lca].r < paths[hg].r)) {
                        lca = up[lca];
                    }
                }
            }
        }
        if (ph < 0) continue;
        int sum_all = 0;
        for (const auto &bp : bps) sum_all += bp.count;
        // Walk from each ballot node up to lca (or root if sum_all < r_tot)
        int stop_node = (sum_all < r_tot) ? -1 : lca;
        touched_u.clear();
        auto add_u = [&](int u, int dp, int dq) {
            if (acc_pre[u] == 0 && acc_post[u] == 0) touched_u.push_back(u);
            acc_pre[u] += dp;
            acc_post[u] += dq;
        };
        for (const auto &bp : bps) {
            int u = bp.h;
            add_u(u, bp.is_edge ? 0 : bp.count, bp.count);
            if (u == stop_node) continue;
            u = up[u];
            while (u >= 0 && u != stop_node) {
                add_u(u, bp.count, bp.count);
                u = up[u];
            }
            if (u >= 0 && u == lca && stop_node == lca) {
                add_u(u, bp.count, bp.count);
            }
        }
        const auto &pp = paths[ph];
        for (int u : touched_u) {
            int cpre = acc_pre[u], cpost = acc_post[u];
            acc_pre[u] = 0;
            acc_post[u] = 0;
            const auto &pu = paths[u];
            bool in_post = (pp.l >= pu.l && pp.r <= pu.r);
            bool in_pre = in_post && !(ph == u && pe);
            int sp = in_pre ? cpre : (r_tot - cpre);
            int sq = in_post ? cpost : (r_tot - cpost);
            if (sp < r_tot) cross_pre[u].push_back({mass[b], sp});
            if (sq < r_tot) cross_post[u].push_back({mass[b], sq});
        }
    }
    Sample clean;
    clean.order.reserve(d);
    vector<int> pref_mass;
    pref_mass.reserve(d + 1);
    pref_mass.push_back(0);
    auto push_b = [&](int b) {
        clean.order.push_back(b);
        pref_mass.push_back(pref_mass.back() + mass[b]);
    };
    int tot_all_mass = accumulate(mass.begin(), mass.end(), 0);
    int i = 0;
    for (int h = 0; h < (int)paths.size(); ++h) {
        auto &p = paths[h];
        while (i < p.r) {
            begin[i] = (int)clean.order.size();
            int b = s.order[i++];
            if (!moved[b]) push_b(b);
        }
        for (int b = vertex[h]; b >= 0; b = next[b]) push_b(b);
        auto emit = [&](bool include_first) {
            int l = begin[p.l], rr = (int)clean.order.size();
            if (p.weight >= 0 && rr - l >= 2 && rr - l <= d - 2) {
                int m_sub = pref_mass[rr] - pref_mass[l];
                int m_min = min(m_sub, tot_all_mass - m_sub);
                double thresh = max(2.0, 0.005 * (double)m_min);
                double sc = 1.0;
                const auto &evs = include_first ? cross_post[h] : cross_pre[h];
                for (const auto &ev : evs) {
                    if ((double)ev.mass_b >= thresh) {
                        double prob = (double)ev.stay_cnt / (double)r_tot;
                        if (prob < sc) sc = prob;
                    }
                }
                clean.edges.push_back({l, rr, p.weight * sc});
            }
        };
        emit(false);
        for (int b = first[h]; b >= 0; b = next[b]) push_b(b);
        if (first[h] >= 0) emit(true);
    }
    clean.orient(0);
    return clean;
}

static vector<Sample> polish(vector<Sample> &profile, const vector<int> &anchors,
                             const vector<int> &mass) {
    int d = (int)profile.front().order.size(), r = (int)profile.size();
    vector<char> core(d);
    for (int b : anchors) core[b] = true;
    vector<vector<Graft>> ballots(d);
    vector<vector<Track>> paths(r);
    for (int j = 0; j < r; ++j) paths[j] = trace(profile[j],core,anchors.front(),j,ballots);
    // The empirical mode minimizes placement errors. Flanking supports
    // describe local splits shared with other grafts, so use them only
    // to distinguish equally frequent locations of this particular tip.
    for (auto &v : ballots)
        sort(v.begin(),v.end(),[](Graft a, Graft b) {
            if (a.count != b.count) return a.count > b.count;
            if (a.weight != b.weight) return a.weight > b.weight;
            return a.key.a < b.key.a;
        });
    vector<Sample> clean(r);
    for (int j = 0; j < r; ++j) clean[j] = regraft(profile,j,core,paths[j],ballots,mass);
    for (auto &s : profile) s.orient(0);
    return clean;
}

// Greedy extension in descending evidence order. Paint the members of
// the proposed clade. A fully painted subtree propagates one mark to its
// parent. Compatibility is equivalent to having just one partially
// painted node, whose marked children can then be joined in any order.
struct Refinement {
    int d;
    vector<int> parent, support, degree, marks, touched;

    explicit Refinement(int d) : d(d), parent(d+1,d), support(d+1,0), degree(2*d), marks(2*d) {
        degree[d] = d-1;
    }

    void offer(const Candidate &e, const Sample &s) {
        for (int i = e.l; i < e.r; ++i) {
            int u = parent[s.order[i]];
            while (true) {
                if (!marks[u]) touched.push_back(u);
                if (++marks[u] < degree[u]) break;
                u = parent[u];
            }
        }
        int p = -1;
        for (int u : touched) if (marks[u] != degree[u]) {
            if (p >= 0) { p = -1; break; }
            p = u;
        }
        if (p >= 0 && marks[p] > 1) {
            int v = (int)parent.size();
            parent.push_back(p);
            support.push_back(e.count);
            degree[v] = marks[p];
            degree[p] -= marks[p]-1;
            for (int i = e.l; i < e.r; ++i) {
                int x = s.order[i];
                if (parent[x] == p) parent[x] = v;
            }
            for (int u : touched) if (parent[u] == p && u != p) parent[u] = v;
        }
        for (int u : touched) marks[u] = 0;
        touched.clear();
    }

    // Every resolution of an uninformative star ties.
    void star() {
        vector<int> row(d-1);
        iota(row.begin(),row.end(),1);
        for (int i = 0; i < (int)row.size()-2; i += 2) {
            int v = (int)parent.size();
            parent[row[i]] = parent[row[i+1]] = v;
            parent.push_back(d);
            support.push_back(0);
            row.push_back(v);
        }
    }
};

struct Resolution {
    vector<int> parent, support;
};

static Resolution resolve(vector<Sample> &profile, const vector<Key> &blocks,
                          const vector<int> &mass, const Counts &counts,
                          int collapse_exact, double collapse_proj) {
    int d = (int)blocks.size(), r = (int)profile.size();
    Refinement tree(d);
    auto votes = candidates(profile,blocks,counts);
    if (votes.empty()) {
        if (collapse_proj <= 0.0) tree.star();
        return {std::move(tree.parent), std::move(tree.support)};
    }
    auto anchors = landmarks(mass,votes,profile);
    if (!anchors.empty()) {
        auto clean = polish(profile,anchors,mass);
        auto extra = candidates(clean,blocks,counts);
        for (auto &e : extra) e.tree += r;
        votes.insert(votes.end(),extra.begin(),extra.end());
        for (auto &s : clean) profile.push_back(std::move(s));
    }
    // Raw and conditional votes are alternative estimates on the same
    // trees. The stronger estimate gets the first offer. A duplicate
    // cannot add votes or another edge. Exact frequency breaks ties.
    sort(votes.begin(),votes.end(),[](const Candidate &a, const Candidate &b) {
        if (a.weight != b.weight) return a.weight > b.weight;
        if (a.exact != b.exact) return a.exact > b.exact;
        if (a.count != b.count) return a.count > b.count;
        return a.key.a < b.key.a;
    });
    for (auto &e : votes) {
        // Filter weakly supported landmark splits before resolving residual polytomies.
        if (!anchors.empty() && d >= 64 && r >= 3 && collapse_exact >= 0 && collapse_proj > 0.0 &&
            e.exact <= collapse_exact && ((double)e.count / (double)r + 1e-12 < collapse_proj)) continue;
        tree.offer(e,profile[e.tree]);
        if ((int)tree.parent.size() == 2*d-2) break;
    }
    return {std::move(tree.parent), std::move(tree.support)};
}

static void install(Consensus &c, int u, const vector<int> &ch, const Resolution &res, char residual) {
    const auto &p = res.parent;
    const auto &sup = res.support;
    int d = (int)ch.size()+1, m = (int)p.size();
    vector<int> id(m), children(m);
    copy(ch.begin(),ch.end(),id.begin()+1);
    id[d] = u;
    for (int i = d+1; i < m; ++i) id[i] = c.add(u,0,{},sup[i],residual);
    for (int i = 1; i < m; ++i) if (i != d) {
        c.parent[id[i]] = id[p[i]];
        ++children[p[i]];
    }
    for (int i = 1; i < d; ++i) {
        for (int v = i; p[v] != d; v = p[v]) {
            int a = id[v], b = id[p[v]];
            c.key[b] = c.key[b] ^ c.key[a];
            c.size[b] += c.size[a];
            if (--children[p[v]]) break;
        }
    }
}

static void refine(Consensus &c, const vector<Index> &index, const Counts &counts,
                   int collapse_exact, double collapse_proj, char residual) {
    Layout layout(c);
    int r = (int)index.size(), m = (int)layout.polytomies.size();
    vector<int> offset(m+1);
    for (int i = 0; i < m; ++i)
        offset[i+1] = offset[i] + 1 + (int)layout.ch[layout.polytomies[i]].size();
    vector<vector<int>> points(r);
    #pragma omp parallel for
    for (int j = 0; j < r; ++j) {
        auto &idx = index[j];
        vector<int> permutation;
        permutation.reserve(c.n);
        for (int u : layout.order) permutation.push_back(idx.lo[u]);
        Ranks rank(std::move(permutation));
        auto place = [&](int v, bool outside) {
            int size = outside ? c.n-c.size[v] : c.size[v];
            int x = v < c.n ? v : idx.median(rank,{layout.begin[v],layout.end[v],outside},size);
            points[j].push_back(x);
        };
        points[j].reserve(offset.back());
        for (int u : layout.polytomies) {
            place(u,true);
            for (int v : layout.ch[u]) place(v,false);
        }
    }
    vector<Resolution> solutions(m);
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < m; ++i) {
        int u = layout.polytomies[i], d = offset[i+1]-offset[i];
        vector<Sample> profile(r);
        for (int j = 0; j < r; ++j)
            profile[j].project(index[j],points[j].data()+offset[i],d);
        vector<Key> blocks{c.key[c.n] ^ c.key[0] ^ c.key[u]};
        vector<int> mass{c.n-c.size[u]};
        for (int v : layout.ch[u]) {
            blocks.push_back(c.key[v]);
            mass.push_back(c.size[v]);
        }
        solutions[i] = resolve(profile,blocks,mass,counts,collapse_exact,collapse_proj);
    }
    for (int i = 0; i < m; ++i) {
        int u = layout.polytomies[i];
        install(c,u,layout.ch[u],solutions[i],residual);
    }
}

// Collapse splits that fail both raw exact replication (count <= collapse_exact)
// and landmark-polished projection consensus (proj_count / r < threshold).
// Residual splits use a minimum projection threshold of 0.50.
static int collapse_unsupported(Consensus &c, Counts &counts, int r,
                                int collapse_exact, double collapse_proj,
                                vector<char> &dropped_mask) {
    int m = (int)c.parent.size();
    dropped_mask.assign(m, 0);
    if (r < 3 || collapse_exact < 0 || collapse_proj <= 0.0) return 0;
    int dropped = 0;
    for (int u = c.n + 1; u < m; ++u) {
        double proj_frac = (double)c.proj_count[u] / (double)r;
        double thr_u = c.is_residual[u] ? max(collapse_proj, 0.50) : collapse_proj;
        if (counts[c.key[u]].count <= collapse_exact && proj_frac + 1e-12 < thr_u) {
            dropped_mask[u] = 1;
            ++dropped;
        }
    }
    if (!dropped) return 0;
    for (int u = 1; u < m; ++u) {
        if (u == c.n || dropped_mask[u]) continue;
        int p = c.parent[u];
        while (p > c.n && dropped_mask[p]) p = c.parent[p];
        c.parent[u] = p;
    }
    for (int u = c.n + 1; u < m; ++u) {
        if (dropped_mask[u]) c.parent[u] = -1;
    }
    return dropped;
}

static void write_edge_table(const char *path, const Consensus &c, Counts &counts,
                             int r, const vector<char> &dropped_mask) {
    ofstream out(path, ios::binary);
    if (!out) {
        throw runtime_error(string("Failed to open edge table for writing: ") + path);
    }
    out << "edge_id\tclade_size\trel_depth\tdepth_tier\texact_count\texact_ebc\tproj_count\tproj_ebc\tcollapsed\n";
    int m = (int)c.parent.size();
    for (int u = c.n + 1; u < m; ++u) {
        int minor_sz = min(c.size[u], c.n - c.size[u]);
        double rel = (double)minor_sz / (double)c.n;
        const char *tier = rel >= 0.05 ? "deep" : (rel >= 0.01 ? "mid" : "shallow");
        int ex = counts[c.key[u]].count;
        int pj = c.proj_count[u];
        char buf[256];
        snprintf(buf, sizeof(buf), "%d\t%d\t%.6f\t%s\t%d\t%.6f\t%d\t%.6f\t%d\n",
                 u - c.n, minor_sz, rel, tier, ex, (double)ex / r, pj, (double)pj / r,
                 dropped_mask[u] ? 1 : 0);
        out << buf;
    }
    finish_output(out, path);
}

static string quote(const string &s) {
    if (s.find_first_of(" \t\r\n(),:;[]'\"") == string::npos) return s;
    string out = "'";
    for (char c : s) {
        out += c;
        if (c == '\'') out += c;
    }
    return out + "'";
}

static double median_value(vector<double> &vals) {
    if (vals.empty()) return 0.0;
    auto mid = vals.begin() + (ptrdiff_t)(vals.size() / 2);
    nth_element(vals.begin(), mid, vals.end());
    double m = *mid;
    if (vals.size() % 2 == 0) {
        m = 0.5 * (m + *max_element(vals.begin(), mid));
    }
    return m;
}

static bool compute_branch_lengths(const vector<Tree> &trees, const Consensus &c,
                                   const vector<vector<Key>> &tree_keys,
                                   vector<double> &edge_len) {
    int n = c.n;
    int m = (int)c.parent.size();
    int r = (int)trees.size();
    bool has_any = false;
    for (int j = 0; j < r && !has_any; ++j) {
        for (double x : trees[j].raw_length) {
            if (x >= 0.0) { has_any = true; break; }
        }
    }
    edge_len.assign(m, -1.0);
    if (!has_any) return false;

    vector<double> buf;
    buf.reserve(r);
    for (int j = 0; j < r; ++j) {
        if (n < (int)trees[j].raw_length.size() && trees[j].raw_length[n] >= 0.0) {
            buf.push_back(trees[j].raw_length[n]);
        }
    }
    edge_len[0] = median_value(buf);

    for (int u = 1; u < n; ++u) {
        buf.clear();
        for (int j = 0; j < r; ++j) {
            if (trees[j].raw_length[u] >= 0.0) buf.push_back(trees[j].raw_length[u]);
        }
        edge_len[u] = median_value(buf);
    }

    unordered_map<Key, int, KeyHash> split_slot;
    vector<int> slot_node;
    split_slot.reserve((size_t)(m - n) * 2 + 16);
    for (int u = n + 1; u < m; ++u) {
        if (c.parent[u] >= 0) {
            split_slot.emplace(c.key[u], (int)slot_node.size());
            slot_node.push_back(u);
        }
    }
    vector<vector<double>> samples(slot_node.size());
    for (int j = 0; j < r; ++j) {
        const auto &t = trees[j];
        const auto &tk = tree_keys[j];
        for (int v = n + 1; v < t.size(); ++v) {
            if (t.raw_length[v] < 0.0) continue;
            auto it = split_slot.find(tk[v]);
            if (it != split_slot.end()) samples[it->second].push_back(t.raw_length[v]);
        }
    }
    for (size_t i = 0; i < slot_node.size(); ++i) {
        edge_len[slot_node[i]] = median_value(samples[i]);
    }
    return true;
}

static bool looks_like_existing_newick(const string &path) {
    namespace fs = std::filesystem;
    error_code ec;
    if (!fs::is_regular_file(path, ec)) return false;
    ifstream f(path, ios::binary);
    if (!f) return false;
    char ch = 0, first = 0;
    while (f.get(ch)) {
        if ((unsigned char)ch > ' ') { first = ch; break; }
    }
    if (first != '(') return false;
    f.clear();
    f.seekg(0, ios::end);
    auto sz = f.tellg();
    if (sz <= 0) return false;
    auto back = min<streamoff>(sz, 4096);
    f.seekg(sz - back, ios::beg);
    string tail((size_t)back, '\0');
    f.read(tail.data(), back);
    for (size_t i = (size_t)f.gcount(); i > 0; --i) {
        if ((unsigned char)tail[i - 1] > ' ') return tail[i - 1] == ';';
    }
    return false;
}

static void write_tree(const char *path, const Taxa &taxa, const Consensus &c,
                       Counts &counts, int r, const vector<double> &edge_len,
                       bool write_lengths) {
    auto ch = c.children();
    ch[c.n].push_back(0);
    vector<string> support(r+1);
    for (int i = 0; i <= r; ++i) {
        char buf[32];
        snprintf(buf, sizeof(buf), "%.9g", double(i)/r);
        support[i] = buf;
    }
    ofstream out(path, ios::binary);
    if (!out) {
        throw runtime_error(string("Failed to open output Newick file: ") + path);
    }
    char lenbuf[48];
    vector<pair<int,int>> stack{{c.n,0}};
    while (!stack.empty()) {
        auto &[u,i] = stack.back();
        if (u < c.n) {
            out << quote(taxa.names[u]);
            if (write_lengths && edge_len[u] >= 0.0) {
                snprintf(lenbuf, sizeof(lenbuf), ":%.9g", edge_len[u]);
                out << lenbuf;
            }
            stack.pop_back();
        } else if (i == (int)ch[u].size()) {
            out << ')';
            if (u != c.n) {
                out << support[counts[c.key[u]].count];
                if (write_lengths && edge_len[u] >= 0.0) {
                    snprintf(lenbuf, sizeof(lenbuf), ":%.9g", edge_len[u]);
                    out << lenbuf;
                }
            }
            stack.pop_back();
        } else {
            out << (i ? ',' : '(');
            int child = ch[u][i++];
            stack.emplace_back(child,0);
        }
    }
    out << ";\n";
    finish_output(out, path);
}

static void append_tree_list(const string &list_path, vector<string> &paths) {
    ifstream f(list_path);
    if (!f) {
        throw runtime_error("Failed to open tree list file: " + list_path);
    }
    string line;
    while (getline(f, line)) {
        size_t a = line.find_first_not_of(" \t\r\n");
        if (a == string::npos || line[a] == '#') continue;
        size_t b = line.find_last_not_of(" \t\r\n");
        paths.push_back(line.substr(a, b - a + 1));
    }
}

static void print_usage(const char *prog, FILE *stream = stderr) {
    fprintf(stream,
            "SuperMRE 1.0.0 - Build a consensus tree from Newick replicates\n"
            "Usage:\n"
            "  %s [options] -o out.nwk tree1.nwk [tree2.nwk ... | @trees.list]\n"
            "  %s [options] out.nwk tree1.nwk [tree2.nwk ... | @trees.list]\n\n"
            "Options:\n"
            "  -o, --out <nwk>          Output consensus Newick path (recommended; protects against wildcard overwrites)\n"
            "  --binary-out <nwk>       Also write the pre-collapse strictly binary MRE consensus tree\n"
            "  --collapse-proj <float>  Projection support threshold for unsupported collapse (default 0.20, 0 disables)\n"
            "  --collapse-exact <int>   Max exact replicate count eligible for collapse (default: 1)\n"
            "  --strict-binary          Disable unsupported split collapse\n"
            "  --no-branch-lengths      Omit median replicate branch lengths from output Newick\n"
            "  --force                  Allow positional output path to overwrite an existing Newick file\n"
            "  --edge-table <tsv>       Write per-edge consensus EBC/projection statistics TSV\n"
            "  -l, --list <file>        Read replicate tree paths from file (one path per line)\n"
            "  -t, --threads <int>      Number of OpenMP threads\n"
            "  -v, --version            Print version and exit\n"
            "  -h, --help               Show this help message\n",
            prog, prog);
}

int main(int argc, char **argv) {
    bool strict_binary = false;
    bool no_branch_lengths = false;
    bool force_overwrite = false;
    int collapse_exact = 1;
    double collapse_proj = 0.20;
    int threads = 0;
    string explicit_out;
    string binary_out_path;
    string edge_table_path;
    vector<string> list_files;
    vector<string> positional;

    try {
        for (int i = 1; i < argc; ++i) {
            string arg = argv[i];
            if (arg == "-h" || arg == "--help") {
                print_usage(argv[0], stdout);
                return 0;
            } else if (arg == "-v" || arg == "--version") {
                printf("supermre 1.0.0\n");
                return 0;
            } else if (arg == "--strict-binary") {
                strict_binary = true;
            } else if (arg == "--no-branch-lengths") {
                no_branch_lengths = true;
            } else if (arg == "--force") {
                force_overwrite = true;
            } else if ((arg == "-o" || arg == "--out") && i + 1 < argc) {
                explicit_out = argv[++i];
            } else if (arg == "--binary-out" && i + 1 < argc) {
                binary_out_path = argv[++i];
            } else if (arg == "--collapse-proj" && i + 1 < argc) {
                collapse_proj = parse_fraction_arg(arg, argv[++i]);
            } else if (arg == "--collapse-exact" && i + 1 < argc) {
                collapse_exact = parse_int_arg(arg, argv[++i], 0);
            } else if ((arg == "-t" || arg == "--threads") && i + 1 < argc) {
                threads = parse_int_arg(arg, argv[++i]);
            } else if ((arg == "-l" || arg == "--list") && i + 1 < argc) {
                list_files.push_back(argv[++i]);
            } else if (arg == "--edge-table" && i + 1 < argc) {
                edge_table_path = argv[++i];
            } else if (arg == "--") {
                for (++i; i < argc; ++i) positional.push_back(argv[i]);
                break;
            } else if (!arg.empty() && arg[0] == '-' && arg.size() > 1) {
                throw runtime_error("Unknown option: " + arg);
            } else {
                positional.push_back(arg);
            }
        }

        string out_path;
        size_t first_tree_idx = 0;
        if (!explicit_out.empty()) {
            out_path = explicit_out;
        } else {
            if (positional.empty()) {
                fprintf(stderr, "supermre: error: missing output path\n");
                print_usage(argv[0]);
                return 1;
            }
            out_path = positional[0];
            first_tree_idx = 1;
        }

        vector<string> tree_paths;
        for (size_t i = first_tree_idx; i < positional.size(); ++i) {
            if (!positional[i].empty() && positional[i][0] == '@') {
                append_tree_list(positional[i].substr(1), tree_paths);
            } else {
                tree_paths.push_back(positional[i]);
            }
        }
        for (const auto &lf : list_files) append_tree_list(lf, tree_paths);

        vector<string> inputs = tree_paths;
        inputs.insert(inputs.end(), list_files.begin(), list_files.end());
        for (size_t i = first_tree_idx; i < positional.size(); ++i)
            if (positional[i].find('@') == 0) inputs.push_back(positional[i].substr(1));
        if (tree_paths.empty()) {
            fprintf(stderr, "supermre: error: supply at least one replicate tree\n");
            print_usage(argv[0]);
            return 1;
        }
        check_outputs(inputs, {out_path, edge_table_path, binary_out_path});
        if (explicit_out.empty() && !force_overwrite && looks_like_existing_newick(out_path)) {
            throw runtime_error("Refusing to overwrite existing Newick tree '" + out_path +
                                "' passed as positional output. Use -o <out.nwk> <trees...> (or --force).");
        }

#ifdef _OPENMP
        if (threads > 0) omp_set_num_threads(threads);
#else
        (void)threads;
#endif

        auto start = chrono::steady_clock::now();
        int r = (int)tree_paths.size();
        Taxa taxa;
        vector<Tree> trees(r);
        trees[0] = Newick(tree_paths[0].c_str()).read(taxa, true);
        int n = (int)taxa.names.size();
        string read_error;
        #pragma omp parallel for schedule(dynamic)
        for (int j = 1; j < r; ++j) {
            try {
                trees[j] = Newick(tree_paths[j].c_str()).read(taxa, false);
            } catch (const exception &ex) {
                #pragma omp critical
                {
                    if (read_error.empty()) read_error = ex.what();
                }
            }
        }
        if (!read_error.empty()) {
            throw runtime_error(read_error);
        }

        size_t splits = 0;
        for (const Tree &t : trees) splits += t.size() - n - 1;
        Counts counts(splits);
        vector<vector<Key>> tree_keys;
        Consensus c = majority(trees, n, counts, tree_keys);
        int mrc = (int)c.parent.size() - n - 1;
        vector<Index> index;
        if (mrc < n - 3) {
            index.reserve(r);
            for (const Tree &t : trees) index.emplace_back(t, n);
        }
        int rounds = 0;
        int eff_ex = strict_binary ? -1 : collapse_exact;
        double eff_pr = strict_binary ? 0.0 : collapse_proj;
        if (eff_pr > 0.0 && (int)c.parent.size() < 2 * n - 2) {
            refine(c, index, counts, eff_ex, eff_pr, 0);
            ++rounds;
        }
        while ((int)c.parent.size() < 2 * n - 2) {
            refine(c, index, counts, -1, 0.0, 1);
            ++rounds;
        }
        vector<double> edge_len;
        bool has_lengths = !no_branch_lengths && compute_branch_lengths(trees, c, tree_keys, edge_len);
        if (!binary_out_path.empty()) {
            write_tree(binary_out_path.c_str(), taxa, c, counts, r, edge_len, has_lengths);
        }
        vector<char> dropped_mask;
        int collapsed = strict_binary
            ? (dropped_mask.assign(c.parent.size(), 0), 0)
            : collapse_unsupported(c, counts, r, collapse_exact, collapse_proj, dropped_mask);
        int out_splits = (int)c.parent.size() - n - 1 - collapsed;
        write_tree(out_path.c_str(), taxa, c, counts, r, edge_len, has_lengths);
        if (!edge_table_path.empty()) {
            write_edge_table(edge_table_path.c_str(), c, counts, r, dropped_mask);
        }
        double dt = chrono::duration<double>(chrono::steady_clock::now() - start).count();
        printf("{\"n_leaves\":%d,\"n_trees\":%d,\"mrc_splits\":%d,\"mre_splits\":%d,"
               "\"collapsed_splits\":%d,\"strict_binary\":%s,\"collapse_exact\":%d,"
               "\"collapse_proj\":%.4f,\"projection_rounds\":%d,\"has_branch_lengths\":%s,\"elapsed_s\":%.6f}\n",
               n, r, mrc, out_splits, collapsed, strict_binary ? "true" : "false",
               strict_binary ? -1 : collapse_exact, strict_binary ? 0.0 : collapse_proj,
               rounds, has_lengths ? "true" : "false", dt);
        check_stdout();
        return 0;
    } catch (const exception &ex) {
        fprintf(stderr, "supermre: error: %s\n", ex.what());
        return 1;
    }
}
