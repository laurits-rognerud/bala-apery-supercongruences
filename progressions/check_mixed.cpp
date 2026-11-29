// Compile with c++ -std=c++17 -O3 check_mixed.cpp -o check_mixed
// Usage: ./check_mixed k N number_of_deleted_points
// Returns 0 and prints "impossible" iff no set of at most the stated size
// meets every k-term arithmetic progression in [1,N].
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

class Search {
public:
    Search(int length, int endpoint) : k(length), n(endpoint),
        max_step((n-1)/(k-1)), last(max_step+1), lower(max_step+1) {
        for (int d=1; d<=max_step; ++d) {
            last[d].resize(d);
            for (int r=0; r<d; ++r) {
                // Virtual point immediately before this residue class enters [1,n].
                last[d][r] = (r==0 ? 0 : r-d);
                lower[d] += blocks(d, last[d][r]);
            }
        }
    }

    bool exists(int position, int available) {
        ++nodes;
        int deadline = n+1;
        for (int d=1; d<=max_step; ++d) {
            if (lower[d] > available) return false;
            for (int hit : last[d]) deadline = std::min(deadline, hit+k*d);
        }
        if (deadline>n) return true;
        if (available==0 || deadline<=position) return false;

        // Gaps between consecutive selected points, including the end gaps
        // to virtual 0 and n+1, cannot exceed k because of step one.
        const int first = std::max(position+1, n+1-available*k);
        const int final = std::min(deadline,n);
        std::vector<int> previous(max_step+1);
        for (int x=first; x<=final; ++x) {
            // At most one disjoint block for any fixed d can be hit by x.
            // If the lower bound is tight, a choice leaving it unchanged fails.
            bool useful = true;
            for (int d=1; d<=max_step; ++d) {
                const int r = x%d;
                if (lower[d]==available && blocks(d,last[d][r])==blocks(d,x)) {
                    useful=false;
                    break;
                }
            }
            if (!useful) continue;
            for (int d=1; d<=max_step; ++d) {
                int &at = last[d][x%d];
                previous[d] = at;
                lower[d] += blocks(d,x) - blocks(d,at);
                at = x;
            }
            if (exists(x,available-1)) return true;
            for (int d=1; d<=max_step; ++d) {
                lower[d] += blocks(d,previous[d]) - blocks(d,x);
                last[d][x%d]=previous[d];
            }
        }
        return false;
    }

    std::uint64_t nodes = 0;
private:
    int k, n, max_step;
    std::vector<std::vector<int>> last;
    std::vector<int> lower;
    int blocks(int d, int hit) const { return (n-hit)/(k*d); }
};

int main(int argc, char** argv) {
    if (argc != 4) { std::cerr << "Pass k, N and number of deleted points.\n"; return 2; }
    int k=std::stoi(argv[1]), n=std::stoi(argv[2]), t=std::stoi(argv[3]);
    if (k<2 || k>n || n>10000 || t<0 || t>n) return 2;
    Search solver(k,n);
    bool possible = solver.exists(0,t);
    std::cout << (possible ? "possible" : "impossible") << " with " << t
              << " deleted points, k=" << k << ", N=" << n
              << ". Nodes checked: " << solver.nodes << "\n";
    return possible ? 1 : 0;
}
