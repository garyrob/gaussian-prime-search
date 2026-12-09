// Four overlapping 23-point templates on the positive real axis. See FAST-AXIS.md.
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <gmp.h>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

using U64 = std::uint64_t;
using Mask = unsigned;
constexpr unsigned block_size = 8192;
constexpr unsigned words_per_block = block_size / 64;
constexpr int sieve_bound = 4999;
constexpr std::array<int,10> wheel_primes{3,5,7,13,17,29,37,41,53,61};

struct Site { int dx, y; };
// Nonaxial offsets stand for both (x+dx,+y) and (x+dx,-y).
constexpr std::array<Site,14> sites{{
    {0,0}, {1,1}, {0,2}, {-1,3}, {-2,4}, {-3,3}, {-4,4}, {-5,5},
    {-4,6}, {-5,7}, {2,2}, {-3,7}, {-6,8}, {-7,9}
}};
// Every template includes sites 0..9 plus two of the four optional sites.
constexpr Mask common_sites = (1u << 10) - 1;
constexpr std::array<Mask,4> targets{
    common_sites | (3u << 10), common_sites | (5u << 10), common_sites | (6u << 10), common_sites | (12u << 10)
};

int bit_count(Mask bits) { return __builtin_popcount(bits); }

bool norm_divisible(Site point, int x, int prime) {
    int v = (x + point.dx) % prime;
    return (v*v + point.y*point.y) % prime == 0;
}

std::vector<Mask> allowed_targets(int p) {
    std::vector<Mask> allowed(p);
    for (int x = 0; x < p; ++x) {
        Mask blocked = 0;
        for (std::size_t i = 0; i < sites.size(); ++i)
            if (norm_divisible(sites[i], x, p)) blocked |= 1u << i;
        for (std::size_t i = 0; i < targets.size(); ++i)
            if ((blocked & targets[i]) == 0) allowed[x] |= 1u << i;
    }
    return allowed;
}

struct Residue {
    U64 x;
    Mask targets;
};

struct Range {
    U64 first, end;
    std::vector<U64> entries;
    Range(U64 lo, U64 hi) : first(lo), end(hi), entries(hi-lo) {}
};

// Each class meets the small-prime restrictions of two or more targets.
// Order by descending number of surviving targets and then ascending x.
class Wheel {
    std::vector<Range> selected;
public:
    U64 period = 4;
    U64 classes = 0;
    std::array<U64,16> counts{};

    Wheel(U64 first_block, U64 blocks) {
        counts[15] = 1;
        for (int p : wheel_primes) {
            auto masks = allowed_targets(p);
            std::array<U64,16> next{};
            for (Mask prev = 0; prev < counts.size(); ++prev) {
                for (Mask m : masks) {
                    Mask common = prev & m;
                    if (bit_count(common) >= 2) next[common] += counts[prev];
                }
            }
            counts = next;
            period *= p;
        }
        std::array<U64,5> by_size{};
        for (Mask m = 0; m < counts.size(); ++m) {
            by_size[bit_count(m)] += counts[m];
            classes += counts[m];
        }
        // All coordinates of every accepted block must fit in uint64_t. Keep
        // only complete bands, so the limit is independent of class ordering.
        U64 max_blocks = (std::numeric_limits<U64>::max() / (period * block_size)) * classes;
        if (first_block >= max_blocks || blocks > max_blocks - first_block)
            throw std::invalid_argument("block range exceeds the complete 64-bit coordinate bands");
        U64 rank = first_block % classes;
        if (blocks >= classes) {
            selected.emplace_back(0,classes);
        } else {
            U64 last = std::min(classes, rank+blocks);
            selected.emplace_back(rank,last);
            if (blocks > last-rank) selected.emplace_back(0,blocks-(last-rank));
        }

        std::array<U64,5> cursor{};
        cursor[3] = by_size[4];
        cursor[2] = by_size[4]+by_size[3];
        // Extending a sorted, partial wheel in ascending multiples of its
        // current period produces sorted coordinates in the larger wheel.
        std::vector<Residue> prefix{{3,15}};
        U64 step = 4;
        for (int p : wheel_primes) {
            auto masks = allowed_targets(p);
            bool last = p == wheel_primes.back();
            std::vector<Residue> next;
            for (int digit = 0; digit < p; ++digit) {
                U64 offset = step * digit;
                for (const auto &previous : prefix) {
                    U64 x = offset + previous.x;
                    Mask surviving = previous.targets & masks[x % p];
                    int count = bit_count(surviving);
                    if (count < 2) continue;
                    if (!last) {
                        next.push_back({x,surviving});
                        continue;
                    }
                    U64 index = cursor[count]++;
                    for (auto &span : selected) {
                        if (index >= span.first && index < span.end)
                            span.entries[index-span.first] = (x << 4) | surviving;
                    }
                }
            }
            prefix.swap(next);
            step *= p;
        }
        if (cursor[4] != by_size[4] || cursor[3] != by_size[4]+by_size[3] ||
            cursor[2] != classes) throw std::logic_error("wheel count mismatch");
    }

    Residue at(U64 index) const {
        index %= classes;
        for (const auto &span : selected) {
            if (index >= span.first && index < span.end) {
                U64 packed = span.entries[index-span.first];
                return {packed >> 4, static_cast<Mask>(packed & 15)};
            }
        }
        throw std::logic_error("requested class outside planned range");
    }
};

std::vector<int> odd_primes() {
    std::array<bool,sieve_bound+1> composite{};
    std::vector<int> primes;
    for (int p = 2; p <= sieve_bound; ++p) {
        if (composite[p]) continue;
        for (int j = p*p; j <= sieve_bound; j += p) composite[j] = true;
        if (p > 2) primes.push_back(p);
    }
    return primes;
}

int inverse(int a, int p) {
    int b = 1;
    for (int n = p-2; n; n >>= 1) {
        if (n & 1) b = b*a % p;
        a = a*a % p;
    }
    return b;
}

struct Table {
    unsigned p, inverse_word_step;
    std::vector<U64> words;
};
struct Group {
    std::vector<int> required, optional;
    std::vector<Table> tables;

    Group(Mask possible, U64 period, const std::vector<int> &primes) {
        Mask common = (1u << sites.size()) - 1, combined = 0;
        for (std::size_t i = 0; i < targets.size(); ++i) {
            if (possible & (1u << i)) {
                common &= targets[i];
                combined |= targets[i];
            }
        }
        for (std::size_t i = 0; i < sites.size(); ++i) {
            if (common & (1u << i)) required.push_back(i);
            else if (combined & (1u << i)) optional.push_back(i);
        }
        for (int p : primes) {
            // Larger inert primes can only affect the axial site in this
            // shape. Let GMP check it, as in the original discovery run.
            if (period % p == 0 || (p % 4 != 1 && p > 13)) continue;
            std::vector<bool> good(p,true);
            for (int j : required)
                for (int r = 0; r < p; ++r)
                    if (norm_divisible(sites[j],r,p)) good[r] = false;
            int step = period % p;
            int word_step = 64*step % p;
            Table table{static_cast<unsigned>(p), static_cast<unsigned>(inverse(word_step,p)),
                        std::vector<U64>(p+words_per_block)};
            // p words encode all possible starting phases of 64 successive
            // values. Append a copy of the beginning for contiguous reads.
            int phase = 0;
            for (int w = 0; w < p; ++w) {
                U64 bits = 0;
                int r = phase;
                for (int b = 0; b < 64; ++b) {
                    if (good[r]) bits |= U64(1) << b;
                    r += step;
                    if (r >= p) r -= p;
                }
                table.words[w] = bits;
                phase = (phase+word_step) % p;
            }
            for (unsigned j=p; j < table.words.size(); ++j) table.words[j]=table.words[j-p];
            tables.push_back(std::move(table));
        }
    }
};

struct Totals {
    U64 sieve_survivors=0, prime_tests=0, required_passed=0, hits=0;
};

bool probable_prime(U64 x, Site site, mpz_t work) {
    // mpz_import reads the full uint64_t even on an ABI with 32-bit longs.
    mpz_import(work,1,1,sizeof(x),0,0,&x);
    if (site.dx >= 0) mpz_add_ui(work,work,site.dx);
    else mpz_sub_ui(work,work,-site.dx);
    if (site.y != 0) {
        if (mpz_sgn(work) == 0) {
            if (site.y % 4 != 3) return false;
            mpz_set_ui(work,site.y);
        } else {
            mpz_mul(work,work,work);
            mpz_add_ui(work,work,site.y*site.y);
        }
    }
    return mpz_probab_prime_p(work,25) != 0;
}

void test(U64 x, U64 block, Mask possible, const Group &group, mpz_t work, Totals &totals) {
    ++totals.sieve_survivors;
    for (int j : group.required) {
        ++totals.prime_tests;
        if (!probable_prime(x,sites[j],work)) return;
    }
    ++totals.required_passed;
    for (int j : group.optional) {
        ++totals.prime_tests;
        if (!probable_prime(x,sites[j],work)) {
            for (std::size_t t = 0; t < targets.size(); ++t)
                if (targets[t] & (1u << j)) possible &= ~(1u << t);
            if (!possible) return;
        }
    }
    ++totals.hits;
    std::cout << "{\"candidate\":{\"x\":\"" << x << "\",\"y\":\"0\",\"target_mask\":"
              << possible << ",\"block\":" << block << "}}" << std::endl;
}

U64 number(const std::string &s) {
    U64 n;
    auto r = std::from_chars(s.data(),s.data()+s.size(),n);
    if (r.ec != std::errc() || r.ptr != s.data()+s.size())
        throw std::invalid_argument("expected an unsigned integer, got " + s);
    return n;
}

int main(int argc,char **argv) {
    try {
        U64 first=0, blocks=0;
        for (int i=1;i<argc;++i) {
            std::string opt=argv[i];
            if (opt=="--help" && argc==2) {
                std::cout << "odd_replay --start-block N --blocks COUNT\n"; return 0;
            }
            if (i+1==argc || (opt!="--start-block" && opt!="--blocks"))
                throw std::invalid_argument("usage: odd_replay --start-block N --blocks COUNT");
            U64 value=number(argv[++i]);
            if (opt=="--start-block") first=value; else blocks=value;
        }
        if (!blocks) throw std::invalid_argument("--blocks must be positive");
        auto start=std::chrono::steady_clock::now();
        Wheel wheel(first,blocks);
        std::map<Mask,Group> groups;
        const auto primes=odd_primes();
        for (Mask m=1;m<wheel.counts.size();++m)
            if (wheel.counts[m]) groups.try_emplace(m,m,wheel.period,primes);
        auto ready=std::chrono::steady_clock::now();
        mpz_t work;
        mpz_init(work);
        Totals totals;
        std::array<U64,words_per_block> words{};
        for (U64 block=first;block<first+blocks;++block) {
            Residue residue=wheel.at(block);
            const U64 anchor=residue.x + (block/wheel.classes)*block_size*wheel.period;
            const Group &group=groups.at(residue.targets);
            words.fill(~U64(0));
            for (const auto &table : group.tables) {
                unsigned phase=(anchor % table.p)*table.inverse_word_step % table.p;
                for (unsigned j=0;j<words_per_block;++j) words[j] &= table.words[phase+j];
            }
            // Divisibility by a small norm can also mean equality. Retest any
            // admitted small axis anchor directly. M is much larger than B.
            if (anchor<=sieve_bound+16) { words[0]&=~U64(1); test(anchor,block,residue.targets,group,work,totals); }
            for (unsigned j=0;j<words_per_block;++j) {
                for (U64 bits=words[j];bits;bits&=bits-1) {
                    unsigned b=__builtin_ctzll(bits);
                    test(anchor+wheel.period*(64*j+b),block,residue.targets,group,work,totals);
                }
            }
        }
        mpz_clear(work);
        auto now=std::chrono::steady_clock::now();
        std::cout << "{\"start_block\":" << first << ",\"blocks\":" << blocks
                  << ",\"placements\":" << blocks*block_size << ",\"sieve_survivors\":" << totals.sieve_survivors
                  << ",\"prime_tests\":" << totals.prime_tests << ",\"required_passed\":" << totals.required_passed
                  << ",\"hits\":" << totals.hits << ",\"setup_seconds\":" << std::chrono::duration<double>(ready-start).count()
                  << ",\"search_seconds\":" << std::chrono::duration<double>(now-ready).count() << "}\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
