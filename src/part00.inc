/*
  hanoi_metric.cpp

  General computational tool for the metric dimension of p-peg Hanoi graphs H_p^n.

  Features:
    * constructs H_p^n directly from the Tower of Hanoi move rules;
    * computes all-pairs shortest-path distances;
    * verifies an arbitrary candidate resolving set;
    * performs an exact existence test for resolving sets of a prescribed size k;
    * exploits peg-permutation symmetry by reducing fixed landmark pairs to
      canonical representatives;
    * automatically uses the same-equality-pattern pigeonhole reduction when
      k exceeds the number of vertex equality patterns (this reproduces the
      52 canonical pairs used for H_6^3, k=6);
    * otherwise can fall back to all pair orbits under peg relabelling.

  The exact search is exponential and is intended for small/moderate instances.
  OpenMP is optional and accelerates the meet-in-the-middle search used when
  four landmarks remain after a fixed canonical pair.
*/

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

namespace {

using Dist = uint16_t;
constexpr Dist INF_DIST = numeric_limits<Dist>::max();

struct Bits {
    vector<uint64_t> words;
    Bits() = default;
    explicit Bits(size_t nbits, bool ones = false)
        : words((nbits + 63) / 64, ones ? ~0ULL : 0ULL) {
        if (ones && nbits % 64 != 0 && !words.empty()) {
            words.back() &= ((1ULL << (nbits % 64)) - 1ULL);
        }
    }
};

struct PairIntersection {
    uint32_t first = 0;
    uint32_t second = 0;
    Bits bits;
};

bool bits_empty(const Bits& bits) {
    for (uint64_t w : bits.words) if (w != 0ULL) return false;
    return true;
}

bool bits_disjoint(const Bits& a, const Bits& b) {
    for (size_t i = 0; i < a.words.size(); ++i) {
        if ((a.words[i] & b.words[i]) != 0ULL) return false;
    }
    return true;
}

Bits bits_and(const Bits& a, const Bits& b) {
    Bits out;
    out.words.resize(a.words.size());
    for (size_t i = 0; i < a.words.size(); ++i) out.words[i] = a.words[i] & b.words[i];
    return out;
}

size_t bits_popcount(const Bits& bits) {
    size_t total = 0;
    for (uint64_t w : bits.words) total += static_cast<size_t>(__builtin_popcountll(w));
    return total;
}

long long safe_power(int base, int exponent) {
    if (base < 1 || exponent < 1) throw runtime_error("pegs and discs must be positive");
    long long value = 1;
    for (int i = 0; i < exponent; ++i) {
        if (value > numeric_limits<int>::max() / base) {
            throw runtime_error("p^n is too large for this implementation");
        }
        value *= base;
    }
    return value;
}

class HanoiGraph {
public:
    HanoiGraph(int pegs, int discs)
        : p(pegs), n(discs), N(static_cast<int>(safe_power(pegs, discs))) {
        if (p < 3) throw runtime_error("a Hanoi graph requires at least 3 pegs");
        if (n < 1) throw runtime_error("number of discs must be at least 1");
    }

    int pegs() const { return p; }
    int discs() const { return n; }
    int vertices() const { return N; }

    int encode(const vector<int>& state_disc_order) const {
        if (static_cast<int>(state_disc_order.size()) != n) throw runtime_error("state has wrong length");
        long long value = 0;
        long long multiplier = 1;
        for (int d = 0; d < n; ++d) {
            const int peg = state_disc_order[d];
            if (peg < 0 || peg >= p) throw runtime_error("state contains invalid peg label");
            value += static_cast<long long>(peg) * multiplier;
            multiplier *= p;
        }
        return static_cast<int>(value);
    }

    vector<int> decode(int vertex) const {
        if (vertex < 0 || vertex >= N) throw runtime_error("invalid vertex id");
        vector<int> state(n);
        for (int d = 0; d < n; ++d) {
            state[d] = vertex % p;
            vertex /= p;
        }
        return state; // disc order: disc 1, ..., disc n
    }

    vector<int> displayed_state(int vertex) const {
        vector<int> state = decode(vertex);
        reverse(state.begin(), state.end()); // s_n ... s_1, as in the paper
        return state;
    }

    int encode_displayed_state(const vector<int>& displayed) const {
        if (static_cast<int>(displayed.size()) != n) throw runtime_error("state has wrong length");
        vector<int> state = displayed;
        reverse(state.begin(), state.end());
        return encode(state);
    }

    string vertex_word(int vertex) const {
        const vector<int> s = displayed_state(vertex);
        ostringstream out;
        if (p <= 10) {
            for (int x : s) out << x;
        } else {
            out << '[';
            for (int i = 0; i < n; ++i) {
                if (i) out << ',';
                out << s[i];
            }
            out << ']';
        }
        return out.str();
    }

    int parse_vertex_word(string text) const {
        vector<int> displayed;

        if (text.size() >= 2 && text.front() == '[' && text.back() == ']') {
            text = text.substr(1, text.size() - 2);
        }

        if (text.find(',') != string::npos) {
            string token;
            stringstream ss(text);
            while (getline(ss, token, ',')) {
                if (token.empty()) throw runtime_error("empty peg label in vertex word");
                displayed.push_back(stoi(token));
            }
        } else {
            if (p > 10) {
                throw runtime_error("for p>10, vertices must use comma-separated labels, e.g. [0,11,2]");
            }
            if (static_cast<int>(text.size()) != n) {
                throw runtime_error("vertex word has wrong length");
            }
            for (char c : text) {
                if (c < '0' || c > '9') throw runtime_error("invalid character in vertex word");
                displayed.push_back(c - '0');
            }
        }

        if (static_cast<int>(displayed.size()) != n) throw runtime_error("vertex word has wrong length");
        for (int x : displayed) if (x < 0 || x >= p) throw runtime_error("vertex word contains invalid peg label");
        return encode_displayed_state(displayed);
    }

    vector<vector<int>> build_adjacency() const {
        vector<vector<int>> adjacency(N);

        for (int vertex = 0; vertex < N; ++vertex) {
            const vector<int> state = decode(vertex);
            vector<int> top(p, -1);

            // state[d] is the peg of disc d+1; the first disc encountered is topmost.
            for (int d = 0; d < n; ++d) {
                if (top[state[d]] == -1) top[state[d]] = d;
            }

            for (int source = 0; source < p; ++source) {
                if (top[source] == -1) continue;
                const int moving_disc = top[source];

                for (int target = 0; target < p; ++target) {
                    if (target == source) continue;
