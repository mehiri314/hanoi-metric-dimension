                    if (top[target] != -1 && moving_disc > top[target]) continue;

                    vector<int> next = state;
                    next[moving_disc] = target;
                    adjacency[vertex].push_back(encode(next));
                }
            }
        }

        return adjacency;
    }

    vector<vector<Dist>> all_pairs_distances(const vector<vector<int>>& adjacency) const {
        // A deliberate guard: exact metric-dimension searches already become impractical
        // well before a gigantic dense distance matrix is useful.
        const long double entries = static_cast<long double>(N) * static_cast<long double>(N);
        if (entries * sizeof(Dist) > 3.0L * 1024 * 1024 * 1024) {
            throw runtime_error("all-pairs distance matrix would exceed 3 GiB");
        }

        vector<vector<Dist>> distance(N, vector<Dist>(N, INF_DIST));
        vector<int> q(N);

        for (int source = 0; source < N; ++source) {
            int head = 0, tail = 0;
            distance[source][source] = 0;
            q[tail++] = source;

            while (head < tail) {
                const int v = q[head++];
                for (int next : adjacency[v]) {
                    if (distance[source][next] != INF_DIST) continue;
                    distance[source][next] = static_cast<Dist>(distance[source][v] + 1);
                    q[tail++] = next;
                }
            }
        }
        return distance;
    }

    vector<int> equality_pattern(int vertex) const {
        const vector<int> s = displayed_state(vertex);
        map<int, int> relabel;
        int next = 0;
        vector<int> pattern;
        pattern.reserve(n);
        for (int x : s) {
            auto it = relabel.find(x);
            if (it == relabel.end()) it = relabel.emplace(x, next++).first;
            pattern.push_back(it->second);
        }
        return pattern;
    }

    string pattern_word(const vector<int>& pattern) const {
        ostringstream out;
        if (*max_element(pattern.begin(), pattern.end()) < 10) {
            for (int x : pattern) out << x;
        } else {
            out << '[';
            for (size_t i = 0; i < pattern.size(); ++i) {
                if (i) out << ',';
                out << pattern[i];
            }
            out << ']';
        }
        return out.str();
    }

    vector<vector<int>> equality_patterns() const {
        set<vector<int>> unique;
        for (int v = 0; v < N; ++v) unique.insert(equality_pattern(v));
        return vector<vector<int>>(unique.begin(), unique.end());
    }

    // Canonicalize an oriented pair under a common peg relabelling. Labels in
    // the first vertex are assigned 0,1,... by first occurrence; any new labels
    // in the second vertex are then assigned the next unused numbers.
    pair<int, int> canonicalize_oriented_pair(int first, int second) const {
        const vector<int> A = displayed_state(first);
        const vector<int> B = displayed_state(second);
        map<int, int> relabel;
        int next = 0;
        vector<int> CA, CB;
        CA.reserve(n); CB.reserve(n);

        for (int x : A) {
            auto it = relabel.find(x);
            if (it == relabel.end()) it = relabel.emplace(x, next++).first;
            CA.push_back(it->second);
        }
        for (int x : B) {
            auto it = relabel.find(x);
            if (it == relabel.end()) it = relabel.emplace(x, next++).first;
            CB.push_back(it->second);
        }
        return {encode_displayed_state(CA), encode_displayed_state(CB)};
    }

    pair<int, int> canonicalize_unordered_pair(int a, int b) const {
        auto ab = canonicalize_oriented_pair(a, b);
        auto ba = canonicalize_oriented_pair(b, a);
        return min(ab, ba);
    }

    // Reproduces the paper's symmetry reduction in a parameter-independent way:
    // one canonical first vertex per equality pattern, then stabilizer orbits of
    // same-pattern second vertices. No explicit p! peg permutations are needed.
    vector<pair<int, int>> canonical_same_pattern_pairs(bool verbose) const {
        const auto patterns = equality_patterns();
        vector<pair<int, int>> result;

        for (const auto& pattern : patterns) {
            const int first = encode_displayed_state(pattern);
            set<pair<int, int>> reps;
            for (int second = 0; second < N; ++second) {
                if (second == first) continue;
                if (equality_pattern(second) != pattern) continue;
                reps.insert(canonicalize_oriented_pair(first, second));
            }
            result.insert(result.end(), reps.begin(), reps.end());
            if (verbose) {
                cerr << "Equality pattern " << pattern_word(pattern)
                     << ": " << reps.size() << " canonical second-vertex orbit(s)\n";
            }
        }
        return result;
    }

    vector<pair<int, int>> canonical_all_pair_orbits(bool verbose) const {
        set<pair<int, int>> reps;
        for (int a = 0; a < N; ++a) {
            for (int b = a + 1; b < N; ++b) {
                reps.insert(canonicalize_unordered_pair(a, b));
            }
        }
        if (verbose) cerr << "All-pair symmetry reduction: " << reps.size() << " pair orbit(s)\n";
        return vector<pair<int, int>>(reps.begin(), reps.end());
    }

private:
    int p;
    int n;
    int N;
};

vector<string> split_csv(const string& text) {
    vector<string> out;
    string token;
    stringstream ss(text);
    while (getline(ss, token, ',')) {
        if (!token.empty()) out.push_back(token);
    }
    return out;
}

// For p<=10 the natural comma-separated set syntax is unambiguous, e.g.
// 252,303,144. For p>10 use semicolons between vertices because each vertex
// itself uses comma-separated labels inside brackets.
vector<string> split_vertex_set(const string& text, int p) {
    if (p <= 10) return split_csv(text);
    vector<string> out;
    string token;
    stringstream ss(text);
    while (getline(ss, token, ';')) if (!token.empty()) out.push_back(token);
    return out;
}

bool verify_resolving_set(
    const HanoiGraph& graph,
    const vector<vector<Dist>>& distance,
    const vector<int>& landmarks,
    bool verbose
) {
    const int N = graph.vertices();
    set<vector<Dist>> signatures;
    for (int v = 0; v < N; ++v) {
        vector<Dist> sig;
        sig.reserve(landmarks.size());
        for (int r : landmarks) sig.push_back(distance[r][v]);
        signatures.insert(std::move(sig));
    }
    if (verbose) {
        cerr << "Resolving-set check: " << signatures.size() << " distinct signatures out of " << N << ".\n";
    }
    return static_cast<int>(signatures.size()) == N;
}

vector<Bits> build_E_sets(
    const vector<pair<int, int>>& unresolved,
    const vector<int>& candidates,
    const vector<vector<Dist>>& distance
) {
    vector<Bits> E;
    E.reserve(candidates.size());
    for (size_t r = 0; r < candidates.size(); ++r) E.emplace_back(unresolved.size());

    for (size_t bit = 0; bit < unresolved.size(); ++bit) {
        const auto [u, v] = unresolved[bit];
        for (size_t r = 0; r < candidates.size(); ++r) {
            if (distance[candidates[r]][u] == distance[candidates[r]][v]) {
                E[r].words[bit >> 6] |= (1ULL << (bit & 63));
            }
        }
    }
    return E;
}

bool recursive_completion_search(
    const vector<int>& candidates,
    const vector<Bits>& E,
    int start,
    int slots,
    const Bits& current,
    vector<int>& chosen
) {
    if (bits_empty(current)) return true;
    if (slots == 0) return false;
    if (static_cast<int>(candidates.size()) - start < slots) return false;
