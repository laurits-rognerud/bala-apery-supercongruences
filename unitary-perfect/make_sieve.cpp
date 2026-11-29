// Generate smallest prime factors, distinct-prime counts and prime powers.
// Native-endian uint32_t is matched by NumPy uint32 in check_eleven.py.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

template<class T>
void write_table(const std::string& name, const std::vector<T>& values) {
    std::ofstream output(name, std::ios::binary);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output.write(reinterpret_cast<const char*>(values.data()), values.size()*sizeof(T));
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: make_sieve LIMIT FILE_PREFIX\n";
        return 2;
    }
    const int limit = std::stoi(argv[1]);
    if (limit < 2 || limit > 1000000000) {
        throw std::invalid_argument("Choose a sieve limit between 2 and 10^9.");
    }
    const std::string prefix = argv[2];
    std::vector<uint32_t> smallest(limit+1), powers;
    std::vector<uint8_t> omega(limit+1);
    for (int n=2; n<=limit; ++n) {
        if (smallest[n] == 0) {
            for (int multiple=n; multiple<=limit; multiple+=n) {
                if (smallest[multiple]==0) {
                    smallest[multiple]=n;
                }
            }
            for (uint64_t q=n; q<=static_cast<uint64_t>(limit); q*=n) {
                powers.push_back(q);
            }
        }
        const int first=smallest[n], rest=n/first;
        omega[n] = omega[rest] + (rest%first!=0);
    }
    write_table(prefix+".spf",smallest);
    write_table(prefix+".omega",omega);
    write_table(prefix+".pp",powers);
    std::cout << "Sieved to " << limit << ", generated " << powers.size() << " powers.\n";
}
