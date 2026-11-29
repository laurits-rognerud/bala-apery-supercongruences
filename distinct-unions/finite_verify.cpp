// Exhaustive verification of the maximum number of triples on 9, 10 and 11 vertices
// with distinct unions of disjoint pairs. Requires C++17 and GCC or Clang
// with unsigned __int128 support. There are no external data or library files.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using Graph = std::uint64_t;
using Family = unsigned __int128;
using Subset = unsigned;

static int size(Family x) {
    return __builtin_popcountll(static_cast<Graph>(x))
        + __builtin_popcountll(static_cast<Graph>(x >> 64));
}

static Family member(int i) { return Family(1) << i; }

static int first(Family x) {
    const Graph low = static_cast<Graph>(x);
    return low ? __builtin_ctzll(low) : 64 + __builtin_ctzll(static_cast<Graph>(x >> 64));
}

static int edge_index(int a, int b) {
    if (a < b) std::swap(a, b);
    return a * (a - 1) / 2 + b;
}

static bool adjacent(Graph graph, int a, int b) {
    return (graph >> edge_index(a, b)) & 1;
}

// Relabel graphs by sorting two vertex invariants, then minimizing the binary
// adjacency string over permutations within groups tied by those invariants.
class CanonicalLabel {
    Graph graph_, best_;
    std::array<int, 9> order_{};
    std::vector<std::vector<int>> groups_;

    void assign(unsigned group, int start, Graph prefix) {
        if (group == groups_.size()) {
            best_ = std::min(best_, prefix);
            return;
        }
        auto vertices = groups_[group];
        do {
            Graph next = prefix;
            for (unsigned j = 0; j < vertices.size(); ++j) {
                const int i = start + j;
                order_[i] = vertices[j];
                for (int p = 0; p < i; ++p) {
                    if (adjacent(graph_, order_[i], order_[p]))
                        next |= Graph(1) << edge_index(i, p);
                }
            }
            assign(group + 1, start + vertices.size(), next);
        } while (std::next_permutation(vertices.begin(), vertices.end()));
    }

public:
    Graph operator()(int n, Graph graph) {
        graph_ = graph;
        std::array<int, 9> degree{};
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < i; ++j)
                if (adjacent(graph, i, j)) { ++degree[i]; ++degree[j]; }

        std::map<std::pair<int, int>, std::vector<int>> classes;
        constexpr int powers_of_ten[] = {1,10,100,1000,10000,100000,1000000,10000000,100000000};
        for (int i = 0; i < n; ++i) {
            int neighbor_degrees = 0;
            for (int j = 0; j < n; ++j)
                if (i != j && adjacent(graph, i, j))
                    neighbor_degrees += powers_of_ten[degree[j]];
            classes[{degree[i], neighbor_degrees}].push_back(i);
        }
        groups_.clear();
        for (const auto &entry : classes) groups_.push_back(entry.second);
        best_ = ~Graph(0);
        assign(0, 0, 0);
        return best_;
    }
};

// Extend each graph by one vertex with every possible neighborhood. Every graph
// of the larger order arises up to relabeling from some graph of the preceding order.
static std::set<Graph> extend_graphs(const std::set<Graph>& previous, int n) {
    CanonicalLabel canonical;
    std::set<Graph> next;
    const int previous_edges = (n - 1) * (n - 2) / 2;
    for (Graph graph : previous)
        for (Graph neighbors = 0; neighbors < (Graph(1) << (n - 1)); ++neighbors)
            next.insert(canonical(n, graph | (neighbors << previous_edges)));
    return next;
}

class Search {
    int order_, triples_;
    Family all_;
    std::array<Family, 84> compatible_{};
    std::vector<std::vector<std::pair<int,int>>> partitions_;
    std::uint64_t calls_ = 0;

    // Search a clique of 'need' outside triples. A proper coloring of an induced
    // subgraph bounds its clique number. Each prefix of the greedy order uses
    // at most the color printed on that prefix's final vertex.
    bool clique(Family candidates, int need) {
        ++calls_;
        if (need <= 0) return true;
        if (size(candidates) < need) return false;
        std::array<int, 84> order{}, color{};
        int count = 0, colors = 0;
        Family uncolored = candidates;
        while (uncolored) {
            ++colors;
            Family color_class = uncolored;
            while (color_class) {
                const int i = first(color_class);
                uncolored &= ~member(i);
                color_class &= ~(member(i) | compatible_[i]);
                order[count] = i;
                color[count++] = colors;
            }
        }
        for (int j = count - 1; j >= 0; --j) {
            if (color[j] < need) break;
            const int i = order[j];
            if (clique(candidates & compatible_[i], need - 1)) return true;
            candidates &= ~member(i);
        }
        return false;
    }

public:
    explicit Search(int link_vertices) : order_(link_vertices), triples_(0) {
        std::array<int, 512> triple_index{};
        const unsigned end = 1u << order_;
        for (Subset t = 0; t < end; ++t)
            if (size(t) == 3) triple_index[t] = triples_++;
        all_ = member(triples_) - 1;
        for (Subset u = 0; u < end; ++u) {
            if (size(u) != 5) continue;
            std::vector<std::pair<int,int>> pairs;
            for (int i = 0; i < order_; ++i)
                for (int j = 0; j < i; ++j) {
                    const Subset pair = (1u << i) | (1u << j);
                    if ((u & pair) == pair)
                        pairs.emplace_back(edge_index(i, j), triple_index[u ^ pair]);
                }
            partitions_.push_back(std::move(pairs));
        }
    }

    bool allows(Graph link, int target) {
        for (int i = 0; i < triples_; ++i) compatible_[i] = all_ ^ member(i);
        // On each five-set U, every present link edge gives one outside triple
        // that completes it to U plus the pivot. At most one of these can occur.
        for (const auto &partitions : partitions_) {
            Family conflicts = 0;
            for (auto [edge, triple] : partitions)
                if ((link >> edge) & 1) conflicts |= member(triple);
            for (Family remaining = conflicts; remaining; remaining &= remaining - 1)
                compatible_[first(remaining)] &= ~conflicts;
        }
        return clique(all_, target - size(link));
    }

    std::uint64_t calls() const { return calls_; }
};

static void check_lower(int n, int optimum) {
    std::vector<Subset> edges;
    for (Subset t = 0; t < (1u << n); ++t)
        if (size(t) == 3 && (t & 1)) edges.push_back(t);
    for (int start = 1; start + 2 < n; start += 3) edges.push_back(7u << start);
    if (static_cast<int>(edges.size()) != optimum) throw std::runtime_error("lower size");
    std::set<Subset> unions;
    for (unsigned i = 0; i < edges.size(); ++i)
        for (unsigned j = 0; j < i; ++j)
            if (!(edges[i] & edges[j]) && !unions.insert(edges[i] | edges[j]).second)
                throw std::runtime_error("duplicate union in lower witness");
}

static void verify(const std::set<Graph>& links, int n, int optimum) {
    check_lower(n, optimum);
    Search search(n - 1);
    const int target = optimum + 1;
    int eligible = 0;
    for (Graph link : links) {
        // Some vertex has degree at least the average 3*target/n.
        if (n * size(link) < 3 * target) continue;
        ++eligible;
        if (search.allows(link, target))
            throw std::runtime_error("necessary clique found; test inconclusive");
    }
    std::cout << "n=" << n << ", optimum=" << optimum << ", eligible=" << eligible
              << ", clique nodes=" << search.calls() << '\n';
}

// To exclude 49 triples on 11 vertices, delete a minimum-degree vertex.
// The remaining ten vertices carry 36 to 39 triples. Enumerate all such
// families by their pivot links, then check whether each can be extended.
class OneVertexExtension {
    std::array<Family, 84> compatible_{};
    std::array<int, 84> triples_{};
    std::array<bool, 1024> present_{};
    std::array<int, 1024> occupied_union_{};
    std::vector<int> selected_;
    std::vector<std::vector<std::pair<int,int>>> pivot_parts_, new_parts_;
    std::uint64_t branches_ = 0, families_ = 0;
    int size_before_extension_ = 0;
    static constexpr Graph all_pairs_ = (Graph(1) << 45) - 1;

    // An ordinary exact clique search for the new vertex's 45 possible link edges.
    static bool can_add(Graph candidates, const std::array<Graph,45>& neighbors, int need) {
        if (!need) return true;
        if (size(candidates) < need) return false;
        std::array<int,45> order{}, color{};
        int count = 0, colors = 0;
        for (Graph uncolored = candidates; uncolored;) {
            ++colors;
            Graph available = uncolored;
            while (available) {
                int i = first(available);
                const Graph bit = Graph(1) << i;
                uncolored &= ~bit;
                available &= ~(bit | neighbors[i]);
                order[count] = i;
                color[count++] = colors;
            }
        }
        for (int j = count - 1; j >= 0; --j) {
            if (color[j] < need) break;
            int i = order[j];
            if (can_add(candidates & neighbors[i], neighbors, need - 1)) return true;
            candidates &= ~(Graph(1) << i);
        }
        return false;
    }

    bool can_extend_family() {
        ++families_;
        std::array<Graph,45> neighbors{};
        for (int i = 0; i < 45; ++i) neighbors[i] = all_pairs_ ^ (Graph(1) << i);
        for (const auto& partitions : new_parts_) {
            Graph conflict = 0;
            for (auto [triple, edge] : partitions)
                if (present_[triple]) conflict |= Graph(1) << edge;
            for (Graph left = conflict; left; left &= left - 1)
                neighbors[first(left)] &= ~conflict;
        }
        return can_add(all_pairs_, neighbors, 49 - size_before_extension_);
    }

    // Enumerate every clique of the required size, retaining only those whose
    // outside members also have distinct unions among themselves.
    bool enumerate(Family candidates, int need) {
        ++branches_;
        if (!need) return can_extend_family();
        if (size(candidates) < need) return false;
        std::array<int,84> order{}, color{};
        int count = 0, colors = 0;
        for (Family uncolored = candidates; uncolored;) {
            ++colors;
            Family available = uncolored;
            while (available) {
                int i = first(available);
                uncolored &= ~member(i);
                available &= ~(member(i) | compatible_[i]);
                order[count] = i;
                color[count++] = colors;
            }
        }
        for (int j = count - 1; j >= 0; --j) {
            if (color[j] < need) break;
            int i = order[j], t = triples_[i];
            bool acceptable = true;
            for (int p : selected_)
                if (!(p & t) && occupied_union_[p | t]) { acceptable = false; break; }
            if (acceptable) {
                for (int p : selected_) if (!(p & t)) ++occupied_union_[p | t];
                selected_.push_back(t);
                present_[t] = true;
                if (enumerate(candidates & compatible_[i], need - 1)) return true;
                present_[t] = false;
                selected_.pop_back();
                for (int p : selected_) if (!(p & t)) --occupied_union_[p | t];
            }
            candidates &= ~member(i);
        }
        return false;
    }

public:
    OneVertexExtension() {
        int number = 0;
        std::array<int,512> index{};
        for (int t = 0; t < 512; ++t) {
            if (size(t) != 3) continue;
            index[t] = number;
            triples_[number++] = t;
        }
        for (int u = 0; u < 1024; ++u) {
            if (size(u) != 5) continue;
            std::vector<std::pair<int,int>> pivot, fresh;
            for (int i = 0; i < 10; ++i) {
                for (int j = 0; j < i; ++j) {
                    int pair = (1 << i) | (1 << j);
                    if ((u & pair) != pair) continue;
                    fresh.emplace_back(u ^ pair, edge_index(i,j));
                    if (u < 512) pivot.emplace_back(edge_index(i,j), index[u ^ pair]);
                }
            }
            if (u < 512) pivot_parts_.push_back(std::move(pivot));
            new_parts_.push_back(std::move(fresh));
        }
    }

    bool test_link(Graph graph, int before) {
        if (10 * size(graph) < 3 * before || size(graph) > before) return false;
        size_before_extension_ = before;
        present_.fill(false);
        for (int i = 0; i < 9; ++i)
            for (int j = 0; j < i; ++j)
                if (adjacent(graph, i, j)) present_[(1 << 9) | (1 << i) | (1 << j)] = true;
        const Family all = member(84) - 1;
        for (int i = 0; i < 84; ++i) compatible_[i] = all ^ member(i);
        for (const auto& partitions : pivot_parts_) {
            Family conflict = 0;
            for (auto [edge,t] : partitions)
                if ((graph >> edge) & 1) conflict |= member(t);
            for (Family left = conflict; left; left &= left - 1)
                compatible_[first(left)] &= ~conflict;
        }
        return enumerate(all, before - size(graph));
    }

    std::uint64_t branches() const { return branches_; }
    std::uint64_t families() const { return families_; }
};

static void verify_eleven(const std::set<Graph>& links) {
    check_lower(11,48);
    OneVertexExtension search;
    for (Graph link : links)
        for (int before = 36; before <= 39; ++before)
            if (search.test_link(link, before)) throw std::runtime_error("11-vertex counterexample");
    std::cout << "n=11, optimum=48, branches=" << search.branches()
              << ", ten-vertex candidates tested=" << search.families() << '\n';
}

int main() {
    constexpr int known_graph_counts[] = {1,1,2,4,11,34,156,1044,12346,274668};
    std::set<Graph> links{0};
    for (int k = 2; k <= 9; ++k) {
        links = extend_graphs(links, k);
        if (static_cast<int>(links.size()) != known_graph_counts[k])
            throw std::runtime_error("unexpected number of graph isomorphism classes");
        std::cout << k << " link vertices: " << links.size() << " graph classes" << std::endl;
        if (k == 8) verify(links, 9, 30);
        if (k == 9) {
            verify(links, 10, 39);
            verify_eleven(links);
        }
    }
}
