#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "common.hpp"
#include "dense_bitset.hpp"
#include "stats.hpp"

namespace {

const char *skip_delims(const char *p)
{
    while (*p == ' ' || *p == '\t' || *p == ',' || *p == '\r' || *p == '\n') {
        ++p;
    }
    return p;
}

bool parse_next_u64(const char *&p, uint64_t &out)
{
    p = skip_delims(p);
    if (*p == '\0') {
        return false;
    }
    char *end = nullptr;
    unsigned long long val = std::strtoull(p, &end, 10);
    if (end == p) {
        return false;
    }
    out = static_cast<uint64_t>(val);
    p = end;
    return true;
}

} // namespace

int main(int argc, char **argv)
{
    google::InitGoogleLogging(argv[0]);
    FLAGS_logtostderr = 1;

    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <edgepart_onefile> <num_partitions>\n";
        return 1;
    }

    const std::string path = argv[1];
    const int p = std::atoi(argv[2]);
    if (p <= 0 || static_cast<int64_t>(p) >= static_cast<int64_t>(kInvalidBid)) {
        std::cerr << "Invalid number of partitions: " << p << '\n';
        return 1;
    }

    std::ifstream inf(path);
    if (!inf.is_open()) {
        std::cerr << "Could not load: " << path
                  << ", error: " << std::strerror(errno) << '\n';
        return 1;
    }

    size_t capacity = 1 << 20;
    dense_bitset v_set(capacity);
    std::vector<dense_bitset> is_boundarys(static_cast<size_t>(p), dense_bitset(capacity));
    std::vector<eid_t> occupied(static_cast<size_t>(p), 0);

    eid_t num_edges = 0;
    size_t bytesread = 0;
    size_t linenum = 0;
    std::string line;

    std::cout << "Reading in edge list format!" << '\n';
    while (std::getline(inf, line)) {
        ++linenum;
        bytesread += line.size() + 1;
        if (linenum % 10000000 == 0) {
            std::cout << "Read " << linenum << " lines, "
                      << bytesread / 1024.0 / 1024.0 << " MB" << '\n';
        }

        const char *ptr = skip_delims(line.c_str());
        if (*ptr == '\0' || *ptr == '#' || *ptr == '%') {
            continue;
        }

        uint64_t from = 0;
        uint64_t to = 0;
        uint64_t bid = 0;
        if (!parse_next_u64(ptr, from) || !parse_next_u64(ptr, to) || !parse_next_u64(ptr, bid)) {
            std::cerr << "Input file is not in right format. "
                      << "Expecting \"<from> <to> <partition>\". "
                      << "Current line " << linenum << ": \"" << line << "\"\n";
            return 1;
        }
        if (bid >= static_cast<uint64_t>(p)) {
            std::cerr << "Partition id " << bid << " out of range [0, " << p
                      << ") on line " << linenum << '\n';
            return 1;
        }

        const uint64_t max_v = std::max(from, to);
        if (max_v >= capacity) {
            while (capacity <= max_v) {
                capacity *= 2;
            }
            v_set.resize(capacity);
            for (int b = 0; b < p; ++b) {
                is_boundarys[b].resize(capacity);
            }
        }

        is_boundarys[bid].set_bit_unsync(from);
        is_boundarys[bid].set_bit_unsync(to);
        ++occupied[bid];
        ++num_edges;
        v_set.set_bit_unsync(from);
        v_set.set_bit_unsync(to);
    }

    const vid_t num_vertices = static_cast<vid_t>(v_set.popcount());
    std::cerr << std::string(25, '#') << " Calculating Statistics " << std::string(25, '#') << '\n';

    const PartitionStats stats = compute_partition_stats(
        num_vertices, num_edges, static_cast<bid_t>(p), occupied, is_boundarys);
    print_edge_partition_stats(std::cout, stats);
    return 0;
}
