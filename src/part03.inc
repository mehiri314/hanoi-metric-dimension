    } else {
        canonical_pairs = graph.canonical_all_pair_orbits(verbose);
        result.reduction = "all unordered vertex-pair orbits under peg relabelling";
    }

    if (only_case >= static_cast<int>(canonical_pairs.size())) {
        throw runtime_error("case index is larger than the number of canonical pairs");
    }

    const int begin = (only_case < 0 ? 0 : only_case);
    const int end = (only_case < 0 ? static_cast<int>(canonical_pairs.size()) : only_case + 1);

    for (int idx = begin; idx < end; ++idx) {
        const auto [a, b] = canonical_pairs[idx];
        vector<int> completion;
        ++result.canonical_pairs_checked;
        if (fixed_pair_has_completion(graph, a, b, k - 2, distance, verbose, &completion)) {
            result.exists = true;
            result.witness = {a, b};
            result.witness.insert(result.witness.end(), completion.begin(), completion.end());
            return result;
        }
    }
    return result;
}

void print_set(const HanoiGraph& graph, const vector<int>& vertices, ostream& out) {
    out << '{';
    for (size_t i = 0; i < vertices.size(); ++i) {
        if (i) out << ',';
        out << graph.vertex_word(vertices[i]);
    }
    out << '}';
}

void print_help() {
    cout <<
R"HELP(Hanoi graph metric-dimension tool

Usage:
  ./hanoi_metric --pegs P --discs N [action] [options]

Actions:
  --check-set V1,V2,...     Verify a candidate resolving set.
                            For p<=10, vertices are words such as 252.
  --exact-k K               Exactly decide whether a resolving K-set exists.
                            WARNING: exponential; intended for small instances.
  --paper-h63               Reproduce the H_6^3 = 7 computation from the note.

Exact-search options:
  --pair-mode auto          Default. Use same-pattern reduction when justified,
                            otherwise all unordered pair orbits.
  --pair-mode same          Force the same-equality-pattern reduction. This is
                            valid only when K exceeds the number of equality patterns.
  --pair-mode all           Use all unordered vertex-pair orbits.
  --case I                  Check only canonical pair case I (debug/reproducibility).

Other options:
  --quiet                   Suppress diagnostic output.
  --help, -h                Show this help.

Examples:
  ./hanoi_metric --pegs 6 --discs 3 --check-set 252,303,144,555,010,233,100
  ./hanoi_metric --pegs 6 --discs 3 --exact-k 6
  ./hanoi_metric --paper-h63

For p>10, write each vertex as [s_n,...,s_1] and separate vertices in a set
with semicolons.
)HELP";
}

} // namespace

int main(int argc, char** argv) {
    try {
        int p = -1, n = -1, exact_k = -1, only_case = -1;
        bool verbose = true;
        bool paper_h63 = false;
        string check_set_text;
        PairMode pair_mode = PairMode::Auto;

        for (int i = 1; i < argc; ++i) {
            string arg = argv[i];
            auto require_value = [&](const string& name) -> string {
                if (i + 1 >= argc) throw runtime_error(name + " requires a value");
                return argv[++i];
            };

            if (arg == "--pegs") p = stoi(require_value(arg));
            else if (arg == "--discs") n = stoi(require_value(arg));
            else if (arg == "--exact-k") exact_k = stoi(require_value(arg));
            else if (arg == "--check-set") check_set_text = require_value(arg);
            else if (arg == "--case") only_case = stoi(require_value(arg));
            else if (arg == "--pair-mode") {
                const string value = require_value(arg);
                if (value == "auto") pair_mode = PairMode::Auto;
                else if (value == "same") pair_mode = PairMode::SamePattern;
                else if (value == "all") pair_mode = PairMode::AllPairs;
                else throw runtime_error("--pair-mode must be auto, same, or all");
            }
            else if (arg == "--paper-h63") paper_h63 = true;
            else if (arg == "--quiet") verbose = false;
            else if (arg == "--help" || arg == "-h") { print_help(); return 0; }
            else throw runtime_error("unknown argument: " + arg);
        }

        if (paper_h63) {
            p = 6; n = 3;
            if (!check_set_text.empty() || exact_k >= 0) {
                throw runtime_error("--paper-h63 should be used without --check-set or --exact-k");
            }
        }

        if (p < 0 || n < 0) {
            if (!paper_h63) throw runtime_error("specify --pegs P and --discs N");
        }

        HanoiGraph graph(p, n);
        if (verbose) {
            cerr << "Building H_" << p << "^" << n << " with " << graph.vertices() << " vertices...\n";
        }
        const auto adjacency = graph.build_adjacency();
        const auto distance = graph.all_pairs_distances(adjacency);

        if (paper_h63) {
            const vector<string> words = {"252","303","144","555","010","233","100"};
            vector<int> landmarks;
            for (const auto& w : words) landmarks.push_back(graph.parse_vertex_word(w));

            if (!verify_resolving_set(graph, distance, landmarks, verbose)) {
                cerr << "ERROR: advertised seven-set is not resolving.\n";
                return 2;
            }
            cout << "Upper bound verified: "; print_set(graph, landmarks, cout);
            cout << " resolves H_6^3.\n";

            ExactResult lower = exact_resolving_set_exists(
                graph, 6, distance, PairMode::SamePattern, verbose, only_case);

            if (only_case < 0) {
                cout << "Symmetry reduction verified: " << lower.canonical_pairs_checked
                     << " canonical same-pattern cases checked.\n";
                if (lower.exists) {
                    cout << "ERROR: resolving six-set found: "; print_set(graph, lower.witness, cout); cout << "\n";
                    return 3;
                }
                cout << "Lower bound verified: no resolving set of size 6 exists.\n";
                cout << "Conclusion: mu(H_6^3) = 7.\n";
            } else {
                cout << "Canonical case " << only_case << (lower.exists ? " has" : " has no")
                     << " four-vertex completion.\n";
            }
            return 0;
        }

        bool did_action = false;

        if (!check_set_text.empty()) {
            did_action = true;
            vector<int> landmarks;
            for (const string& w : split_vertex_set(check_set_text, p)) {
                landmarks.push_back(graph.parse_vertex_word(w));
            }
            const bool ok = verify_resolving_set(graph, distance, landmarks, verbose);
            cout << "Candidate set "; print_set(graph, landmarks, cout);
            cout << (ok ? " IS" : " is NOT") << " a resolving set for H_" << p << "^" << n << ".\n";
            if (ok) cout << "Therefore mu(H_" << p << "^" << n << ") <= " << landmarks.size() << ".\n";
        }

        if (exact_k >= 0) {
            did_action = true;
            ExactResult result = exact_resolving_set_exists(
                graph, exact_k, distance, pair_mode, verbose, only_case);
            cout << "Exact search reduction: " << result.reduction << ".\n";
            cout << "Canonical pair cases checked: " << result.canonical_pairs_checked << ".\n";
            if (result.exists) {
                cout << "A resolving set of size at most " << exact_k << " exists; witness: ";
                print_set(graph, result.witness, cout); cout << ".\n";
            } else {
                cout << "No resolving set of size at most " << exact_k << " exists.\n";
                cout << "Therefore mu(H_" << p << "^" << n << ") >= " << (exact_k + 1) << ".\n";
            }
        }

        if (!did_action) {
            cout << "Constructed H_" << p << "^" << n << " with " << graph.vertices()
                 << " vertices and computed all-pairs distances.\n";
            cout << "Use --check-set or --exact-k for a metric-dimension computation.\n";
        }
        return 0;
    } catch (const exception& e) {
        cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
