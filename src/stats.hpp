#ifndef STATS_HPP
#define STATS_HPP

#include <algorithm>
#include <cmath>
#include <numeric>

#include "common.hpp"
#include "dense_bitset.hpp"
#include "util.hpp"

struct PartitionStats {
    bid_t num_partitions = 0;
    vid_t num_vertices = 0;
    eid_t num_edges = 0;

    std::vector<vid_t> bucket_vertices;
    std::vector<eid_t> bucket_edges;

    vid_t max_part_vertices = 0;
    uint64_t all_part_vertices = 0;
    eid_t max_part_edges = 0;
    eid_t all_part_edges = 0;

    double avg_part_vertices = 0.0;
    double avg_part_edges = 0.0;
    double std_vertex_dev = 0.0;
    double std_edge_dev = 0.0;
    double vertex_jains_fairness = 0.0;
    double edge_jains_fairness = 0.0;
};

inline PartitionStats compute_partition_stats(
    vid_t num_vertices,
    eid_t num_edges,
    bid_t num_partitions,
    const std::vector<eid_t> &occupied,
    const std::vector<dense_bitset> &is_boundarys)
{
    PartitionStats s;
    s.num_partitions = num_partitions;
    s.num_vertices = num_vertices;
    s.num_edges = num_edges;
    s.bucket_vertices.assign(num_partitions, 0);
    s.bucket_edges.assign(num_partitions, 0);

    for (bid_t b = 0; b < num_partitions; ++b) {
        s.bucket_vertices[b] = static_cast<vid_t>(is_boundarys[b].popcount());
        s.bucket_edges[b] = occupied[b];
        s.max_part_vertices = std::max(s.max_part_vertices, s.bucket_vertices[b]);
        s.all_part_vertices += static_cast<uint64_t>(s.bucket_vertices[b]);
        s.max_part_edges = std::max(s.max_part_edges, s.bucket_edges[b]);
        s.all_part_edges += s.bucket_edges[b];
    }

    if (num_partitions > 0) {
        s.avg_part_vertices = static_cast<double>(s.all_part_vertices) / num_partitions;
        s.avg_part_edges = static_cast<double>(s.all_part_edges) / num_partitions;

        double var_v = 0.0;
        double var_e = 0.0;
        for (bid_t b = 0; b < num_partitions; ++b) {
            double dv = static_cast<double>(s.bucket_vertices[b]) - s.avg_part_vertices;
            double de = static_cast<double>(s.bucket_edges[b]) - s.avg_part_edges;
            var_v += dv * dv;
            var_e += de * de;
        }
        s.std_vertex_dev = std::sqrt(var_v / num_partitions);
        s.std_edge_dev = std::sqrt(var_e / num_partitions);
    }

    s.vertex_jains_fairness = jains_fairness(s.bucket_vertices);
    s.edge_jains_fairness = jains_fairness(s.bucket_edges);
    return s;
}

inline void log_edge_partition_stats(const PartitionStats &s)
{
    LOG(INFO) << std::string(25, '#') << " Calculating Statistics " << std::string(25, '#') << '\n';

    for (bid_t b = 0; b < s.num_partitions; ++b) {
        LOG(INFO) << "Bucket_info: " << static_cast<uint32_t>(b)
                  << ", vertices: " << s.bucket_vertices[b]
                  << ", edges: " << s.bucket_edges[b];
    }

    const double ideal_avg_v =
        s.num_partitions > 0 ? static_cast<double>(s.num_vertices) / s.num_partitions : 0.0;

    LOG(INFO) << std::string(20, '#') << "\tVertice    balance\t" << std::string(20, '#');
    LOG(INFO) << "Max vertice count / avg vertice count: "
              << (ideal_avg_v > 0.0 ? static_cast<double>(s.max_part_vertices) / ideal_avg_v : 0.0);
    LOG(INFO) << "Max Vertice count: " << s.max_part_vertices;
    LOG(INFO) << "Avg Vertice count(No replicate): "
              << (s.num_partitions > 0 ? s.num_vertices / s.num_partitions : 0);
    LOG(INFO) << "Vertice std_vertice_deviation / avg: "
              << (s.avg_part_vertices > 0.0 ? s.std_vertex_dev / s.avg_part_vertices : 0.0);

    LOG(INFO) << std::string(20, '#') << "\tEdge       balance\t" << std::string(20, '#');
    LOG(INFO) << "Max edge count / avg edge count: "
              << (s.avg_part_edges > 0.0 ? static_cast<double>(s.max_part_edges) / s.avg_part_edges : 0.0);
    LOG(INFO) << "Max Edge count: " << s.max_part_edges;
    LOG(INFO) << "Avg Edge count: "
              << (s.num_partitions > 0 ? s.num_edges / s.num_partitions : 0);
    LOG(INFO) << "Edge std_edge_deviation / avg: "
              << (s.avg_part_edges > 0.0 ? s.std_edge_dev / s.avg_part_edges : 0.0);

    CHECK_EQ(s.all_part_edges, s.num_edges);
    LOG(INFO) << std::string(20, '#') << "\tReplicate    factor\t" << std::string(20, '#');
    LOG(INFO) << "replication factor (final): "
              << (s.num_vertices > 0 ? static_cast<double>(s.all_part_vertices) / s.num_vertices : 0.0);
}

inline void log_vertex_partition_stats(const PartitionStats &s)
{
    LOG(INFO) << std::string(25, '#') << " Calculating Statistics " << std::string(25, '#') << '\n';

    for (bid_t b = 0; b < s.num_partitions; ++b) {
        LOG(INFO) << "Bucket_info: " << static_cast<uint32_t>(b)
                  << ", vertices: " << s.bucket_vertices[b]
                  << ", edges: " << s.bucket_edges[b];
    }

    const double ideal_avg_v =
        s.num_partitions > 0 ? static_cast<double>(s.num_vertices) / s.num_partitions : 0.0;

    LOG(INFO) << std::string(20, '#') << "\tVertice    balance\t" << std::string(20, '#');
    LOG(INFO) << "Max vertice count / avg vertice count: "
              << (ideal_avg_v > 0.0 ? static_cast<double>(s.max_part_vertices) / ideal_avg_v : 0.0);
    LOG(INFO) << "Max Vertice count: " << s.max_part_vertices;
    LOG(INFO) << "Avg Vertice count(No replicate): "
              << (s.num_partitions > 0 ? s.num_vertices / s.num_partitions : 0);
    LOG(INFO) << "Vertice std_vertice_deviation / avg: "
              << (s.avg_part_vertices > 0.0 ? s.std_vertex_dev / s.avg_part_vertices : 0.0);
    LOG(INFO) << "Vertice jains_fairness: " << s.vertex_jains_fairness;

    LOG(INFO) << std::string(20, '#') << "\tEdge       balance\t" << std::string(20, '#');
    LOG(INFO) << "Max edge count / avg edge count: "
              << (s.avg_part_edges > 0.0 ? static_cast<double>(s.max_part_edges) / s.avg_part_edges : 0.0);
    LOG(INFO) << "Max Edge count: " << s.max_part_edges;
    LOG(INFO) << "Avg Edge count: "
              << (s.num_partitions > 0 ? s.num_edges / s.num_partitions : 0);
    LOG(INFO) << "Edge std_edge_deviation / avg: "
              << (s.avg_part_edges > 0.0 ? s.std_edge_dev / s.avg_part_edges : 0.0);
    LOG(INFO) << "Edge jains_fairness: " << s.edge_jains_fairness;

    CHECK_EQ(s.all_part_vertices, static_cast<uint64_t>(s.num_vertices));

    LOG(INFO) << std::string(20, '#') << "\tEdge  cut  ratio\t" << std::string(20, '#');
    const eid_t total_cut_edges = s.all_part_edges >= s.num_edges ? s.all_part_edges - s.num_edges : 0;
    LOG(INFO) << "Edge cut ratio (final): "
              << (s.num_edges > 0 ? static_cast<double>(total_cut_edges) / s.num_edges : 0.0);
}

inline void print_edge_partition_stats(std::ostream &out, const PartitionStats &s)
{
    for (bid_t b = 0; b < s.num_partitions; ++b) {
        out << "Bucket_info: " << static_cast<uint32_t>(b)
            << ", vertices: " << s.bucket_vertices[b]
            << ", edges: " << s.bucket_edges[b] << '\n';
    }

    const double ideal_avg_v =
        s.num_partitions > 0 ? static_cast<double>(s.num_vertices) / s.num_partitions : 0.0;

    out << std::string(20, '#') << "\tVertice    balance\t" << std::string(20, '#') << '\n';
    out << "Max vertice count / avg vertice count: "
        << (ideal_avg_v > 0.0 ? static_cast<double>(s.max_part_vertices) / ideal_avg_v : 0.0) << '\n';
    out << "Max Vertice count: " << s.max_part_vertices << '\n';
    out << "Avg Vertice count(No replicate): "
        << (s.num_partitions > 0 ? s.num_vertices / s.num_partitions : 0) << '\n';
    out << "Vertice std_vertice_deviation / avg: "
        << (s.avg_part_vertices > 0.0 ? s.std_vertex_dev / s.avg_part_vertices : 0.0) << '\n';

    out << std::string(20, '#') << "\tEdge       balance\t" << std::string(20, '#') << '\n';
    out << "Max edge count / avg edge count: "
        << (s.avg_part_edges > 0.0 ? static_cast<double>(s.max_part_edges) / s.avg_part_edges : 0.0) << '\n';
    out << "Max Edge count: " << s.max_part_edges << '\n';
    out << "Avg Edge count: "
        << (s.num_partitions > 0 ? s.num_edges / s.num_partitions : 0) << '\n';
    out << "Edge std_edge_deviation / avg: "
        << (s.avg_part_edges > 0.0 ? s.std_edge_dev / s.avg_part_edges : 0.0) << '\n';

    out << std::string(20, '#') << "\tReplicate    factor\t" << std::string(20, '#') << '\n';
    out << "replication factor (final): "
        << (s.num_vertices > 0 ? static_cast<double>(s.all_part_vertices) / s.num_vertices : 0.0) << '\n';
}

#endif
