    for (int i = start; i <= static_cast<int>(candidates.size()) - slots; ++i) {
        Bits next = bits_and(current, E[i]);
        chosen.push_back(candidates[i]);
        if (recursive_completion_search(candidates, E, i + 1, slots - 1, next, chosen)) return true;
        chosen.pop_back();
    }
    return false;
}

bool fixed_pair_has_completion(
    const HanoiGraph& graph,
    int first,
    int second,
    int additional,
    const vector<vector<Dist>>& distance,
    bool verbose,
    vector<int>* witness = nullptr
) {
    const auto start_time = chrono::steady_clock::now();
    const int N = graph.vertices();

    vector<pair<int, int>> unresolved;
    for (int u = 0; u < N; ++u) {
        for (int v = u + 1; v < N; ++v) {
            if (distance[first][u] == distance[first][v] &&
                distance[second][u] == distance[second][v]) {
                unresolved.emplace_back(u, v);
            }
        }
    }

    if (unresolved.empty()) {
        if (witness) witness->clear();
        return true;
    }

    vector<int> candidates;
    for (int v = 0; v < N; ++v) if (v != first && v != second) candidates.push_back(v);
    if (additional > static_cast<int>(candidates.size())) return false;

    vector<Bits> E = build_E_sets(unresolved, candidates, distance);

    // Better distinguishing landmarks first helps the generic recursive fallback.
    vector<int> order(candidates.size());
    iota(order.begin(), order.end(), 0);
    stable_sort(order.begin(), order.end(), [&](int a, int b) {
        return bits_popcount(E[a]) < bits_popcount(E[b]);
    });
    vector<int> sorted_candidates;
    vector<Bits> sorted_E;
    sorted_candidates.reserve(candidates.size());
    sorted_E.reserve(E.size());
    for (int idx : order) {
        sorted_candidates.push_back(candidates[idx]);
        sorted_E.push_back(std::move(E[idx]));
    }
    candidates.swap(sorted_candidates);
    E.swap(sorted_E);

    bool found = false;
    vector<int> local_witness;

    if (additional == 0) {
        found = false;
    } else if (additional == 1) {
        for (size_t i = 0; i < candidates.size(); ++i) {
            if (bits_empty(E[i])) {
                local_witness = {candidates[i]};
                found = true;
                break;
            }
        }
    } else if (additional == 2) {
        for (uint32_t i = 0; i < candidates.size() && !found; ++i) {
            for (uint32_t j = i + 1; j < candidates.size(); ++j) {
                if (bits_disjoint(E[i], E[j])) {
                    local_witness = {candidates[i], candidates[j]};
                    found = true;
                    break;
                }
            }
        }
    } else if (additional == 3) {
        vector<PairIntersection> pairs;
        const size_t pair_count = candidates.size() * (candidates.size() - 1ULL) / 2ULL;
        pairs.reserve(pair_count);
        for (uint32_t i = 0; i < candidates.size(); ++i) {
            for (uint32_t j = i + 1; j < candidates.size(); ++j) {
                pairs.push_back({i, j, bits_and(E[i], E[j])});
            }
        }
        for (const auto& pr : pairs) {
            for (uint32_t k = 0; k < candidates.size(); ++k) {
                if (k == pr.first || k == pr.second) continue;
                if (bits_disjoint(pr.bits, E[k])) {
                    local_witness = {candidates[pr.first], candidates[pr.second], candidates[k]};
                    found = true;
                    break;
                }
            }
            if (found) break;
        }
    } else if (additional == 4) {
        const size_t pair_count = candidates.size() * (candidates.size() - 1ULL) / 2ULL;
        const size_t words = (unresolved.size() + 63ULL) / 64ULL;
        const long double estimated_bytes = static_cast<long double>(pair_count) *
                                            (sizeof(PairIntersection) + words * sizeof(uint64_t));
        if (estimated_bytes <= 768.0L * 1024 * 1024) {
            vector<PairIntersection> pairs;
            pairs.reserve(pair_count);
            for (uint32_t i = 0; i < candidates.size(); ++i) {
                for (uint32_t j = i + 1; j < candidates.size(); ++j) {
                    pairs.push_back({i, j, bits_and(E[i], E[j])});
                }
            }

            atomic<bool> atomic_found(false);
            atomic<int64_t> found_i(-1), found_j(-1);
            const int64_t count = static_cast<int64_t>(pairs.size());

            #pragma omp parallel for schedule(dynamic, 8) if(count > 1000)
            for (int64_t i = 0; i < count; ++i) {
                if (atomic_found.load(memory_order_relaxed)) continue;
                const auto& left = pairs[static_cast<size_t>(i)];
                for (int64_t j = i + 1; j < count; ++j) {
                    if (atomic_found.load(memory_order_relaxed)) break;
                    const auto& right = pairs[static_cast<size_t>(j)];
                    if (left.first == right.first || left.first == right.second ||
                        left.second == right.first || left.second == right.second) continue;
                    if (bits_disjoint(left.bits, right.bits)) {
                        bool expected = false;
                        if (atomic_found.compare_exchange_strong(expected, true)) {
                            found_i.store(i); found_j.store(j);
                        }
                        break;
                    }
                }
            }
            found = atomic_found.load();
            if (found) {
                const auto& A = pairs[static_cast<size_t>(found_i.load())];
                const auto& B = pairs[static_cast<size_t>(found_j.load())];
                local_witness = {candidates[A.first], candidates[A.second],
                                 candidates[B.first], candidates[B.second]};
            }
        } else {
            if (verbose) {
                cerr << "  pair-intersection table would require about "
                     << fixed << setprecision(1)
                     << static_cast<double>(estimated_bytes / (1024.0L * 1024.0L))
                     << " MiB; using generic recursive search instead.\n";
            }
            Bits all(unresolved.size(), true);
            found = recursive_completion_search(candidates, E, 0, additional, all, local_witness);
        }
    } else {
        Bits all(unresolved.size(), true);
        found = recursive_completion_search(candidates, E, 0, additional, all, local_witness);
    }

    if (found && witness) *witness = local_witness;

    if (verbose) {
        const double seconds = chrono::duration<double>(chrono::steady_clock::now() - start_time).count();
        cerr << "Canonical pair {" << graph.vertex_word(first) << ","
             << graph.vertex_word(second) << "}: " << unresolved.size()
             << " unresolved vertex pair(s); "
             << (found ? "completion FOUND" : "no completion")
             << " (" << fixed << setprecision(3) << seconds << " s).\n";
    }
    return found;
}

enum class PairMode { Auto, SamePattern, AllPairs };

struct ExactResult {
    bool exists = false;
    vector<int> witness;
    size_t canonical_pairs_checked = 0;
    string reduction;
};

ExactResult exact_resolving_set_exists(
    const HanoiGraph& graph,
    int k,
    const vector<vector<Dist>>& distance,
    PairMode mode,
    bool verbose,
    int only_case = -1
) {
    ExactResult result;
    const int N = graph.vertices();
    if (k < 0 || k > N) throw runtime_error("exact-k is outside {0,...,|V|}");

    if (k == 0) {
        result.exists = (N <= 1);
        return result;
    }
    if (k == 1) {
        result.reduction = "direct one-landmark scan";
        for (int r = 0; r < N; ++r) {
            if (verify_resolving_set(graph, distance, {r}, false)) {
                result.exists = true; result.witness = {r}; return result;
            }
        }
        return result;
    }

    const auto patterns = graph.equality_patterns();
    if (mode == PairMode::Auto) {
        mode = (k > static_cast<int>(patterns.size())) ? PairMode::SamePattern : PairMode::AllPairs;
    }

    vector<pair<int, int>> canonical_pairs;
    if (mode == PairMode::SamePattern) {
        if (k <= static_cast<int>(patterns.size())) {
            throw runtime_error("same-pattern reduction is not exhaustive because k does not exceed the number of equality patterns");
        }
        canonical_pairs = graph.canonical_same_pattern_pairs(verbose);
        result.reduction = "same-equality-pattern pigeonhole reduction";
