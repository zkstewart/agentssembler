// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
// If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Sample canonical DNA words, then join by the exact word, requiring a
// single occurrence in each complete assembly. No phase labels enter here.
// Build with c++ -O3 -pthread -std=c++17 unique_markers.cpp -o unique_markers
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <future>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
struct Hit {
    Word key;
    std::uint32_t id, start;
};

struct Assembly {
    std::vector<std::string> names;
    std::vector<Hit> hits;
};

// The mixing function controls sampling only. Reverse complements always
// have the same key and hence the same inclusion decision.
Word mix(Word x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Optional full-density lookup for a small subset of the query. Store
// exact keys in a flat table. The bit mask only accelerates negative lookups.
// Both complete assemblies still participate in duplicate removal.
struct Focus {
    std::vector<Word> keys, bits;
    void build(const Assembly &subset) {
        if (subset.hits.empty()) throw std::runtime_error("no sampled words in focus");
        size_t capacity = 8;
        while (capacity < 2*subset.hits.size()) capacity *= 2;
        keys.assign(capacity, UINT64_MAX);
        bits.assign(capacity/8, 0);
        for (auto hit : subset.hits) {
            Word h = mix(hit.key);
            bits[(h >> 3) & (capacity/8-1)] |= Word(1) << (h >> 58);
            size_t i = h & (capacity-1);
            while (keys[i] != UINT64_MAX && keys[i] != hit.key) i = (i+1) & (capacity-1);
            keys[i] = hit.key;
        }
    }
    size_t index(Word key) const {
        Word h = mix(key);
        if (!(bits[(h >> 3) & (keys.size()/8-1)] & (Word(1) << (h >> 58)))) return keys.size();
        size_t i = h & (keys.size()-1);
        while (keys[i] != UINT64_MAX && keys[i] != key) i = (i+1) & (keys.size()-1);
        return keys[i] == key ? i : keys.size();
    }
};

Assembly read_fasta(const char *path, int k, int stride, const Focus &focus) {
    std::vector<char> buffer(1 << 20);
    std::ifstream in;
    in.rdbuf()->pubsetbuf(buffer.data(), buffer.size());
    in.open(path);
    if (!in) throw std::runtime_error(std::string("cannot read ") + path);
    Assembly result;
    // Repetitive focus sequence may hit hundreds of millions of positions.
    // Keep only the first position per key, saturating on the second.
    struct Position { std::uint32_t id = 0, offset = 0; };
    std::vector<Position> first(focus.keys.size());
    std::set<std::string> seen;
    const Word mask = (Word(1) << (2*k)) - 1;
    Word forward = 0, reverse = 0, pos = 0, run = 0;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!pos && !result.names.empty()) throw std::runtime_error("empty record");
            auto name = line.substr(1, line.find_first_of(" \t\r") - 1);
            if (name.empty() || !seen.insert(name).second) throw std::runtime_error("invalid FASTA name " + name);
            if (result.names.size() >= UINT32_MAX-1) throw std::runtime_error("too many records");
            result.names.push_back(name);
            pos = run = forward = reverse = 0;
            continue;
        }
        if (result.names.empty()) throw std::runtime_error("sequence before header");
        for (char c : line) {
            if (c == '\r') continue;
            if (++pos > UINT32_MAX) throw std::runtime_error("record exceeds 32-bit coordinates");
            int base;
            switch (c) {
                case 'A': case 'a': base = 0; break;
                case 'C': case 'c': base = 1; break;
                case 'G': case 'g': base = 2; break;
                case 'T': case 't': base = 3; break;
                default: run = forward = reverse = 0; continue;
            }
            forward = ((forward << 2) | base) & mask;
            reverse = (reverse >> 2) | (Word(3-base) << (2*k-2));
            if (++run < Word(k)) continue;
            Word key = std::min(forward, reverse);
            if (stride > 1 && mix(key) % stride) continue;
            if (focus.keys.empty()) {
                result.hits.push_back({key, std::uint32_t(result.names.size()-1), std::uint32_t(pos-k)});
            } else {
                auto i = focus.index(key);
                if (i == first.size()) continue;
                auto &p = first[i];
                if (p.id) p.id = UINT32_MAX;
                else p = {std::uint32_t(result.names.size()), std::uint32_t(pos-k)};
            }
        }
    }
    if (!in.eof() || !pos) throw std::runtime_error("incomplete FASTA");
    for (size_t i = 0; i < first.size(); ++i) {
        auto p = first[i];
        if (p.id && p.id != UINT32_MAX) result.hits.push_back({focus.keys[i], p.id-1, p.offset});
    }
    std::cerr << path << " records " << result.names.size() << " sampled " << result.hits.size() << '\n';
    std::sort(result.hits.begin(), result.hits.end(), [](Hit a, Hit b) { return a.key < b.key; });
    return result;
}

int main(int argc, char **argv) try {
    if (argc != 5 && argc != 6) throw std::runtime_error("usage: unique_markers QUERY.fa PANEL.fa K STRIDE [FOCUS.fa]");
    int k = std::stoi(argv[3]), stride = std::stoi(argv[4]);
    if (k < 1 || k > 31 || k%2 == 0 || stride < 1) throw std::runtime_error("need odd k in 1..31 and positive stride");
    std::ios::sync_with_stdio(false);
    Focus focus;
    if (argc == 6) focus.build(read_fasta(argv[5], k, stride, focus));
    auto query = std::async(std::launch::async, [&] { return read_fasta(argv[1], k, stride, focus); });
    auto p = read_fasta(argv[2], k, stride, focus);
    auto q = query.get();
    std::cout << "#query\tstart0\tpanel\tpanel_start0\tk\n";
    size_t j = 0, matches = 0;
    for (size_t i = 0; i < q.hits.size(); ++i) {
        auto a = q.hits[i];
        if ((i && q.hits[i-1].key == a.key) || (i+1 < q.hits.size() && q.hits[i+1].key == a.key)) continue;
        while (j < p.hits.size() && p.hits[j].key < a.key) ++j;
        if (j == p.hits.size()) break;
        auto b = p.hits[j];
        if (b.key != a.key || (j+1 < p.hits.size() && p.hits[j+1].key == b.key)) continue;
        std::cout << q.names[a.id] << '\t' << a.start << '\t' << p.names[b.id] << '\t' << b.start << '\t' << k << '\n';
        ++matches;
    }
    std::cout.flush();
    if (!std::cout) throw std::runtime_error("output failed");
    std::cerr << "unique matches " << matches << '\n';
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
