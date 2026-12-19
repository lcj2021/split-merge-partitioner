/*
 * vertex2edgepart.cpp
 *
 *  Created on: June 19, 2023
 *      Author: lcj2021
 *      Base on: Mayerrn
 *      Description: Transform vertex partition (e.g. METIS/Fennel/BPart) to edge partition.
 *              If k == 1, outputs the converted edge partition under p partitions directly.
 *              If k > 1, merges p * k vertex partitions into p partitions via BucketMerger.
 */

#include <cerrno>
#include <cstdlib>

#include "vertex2edgepart.hpp"

namespace {

const char *skip_delims(const char *p)
{
    while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') {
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

Vertex2EdgePart::Vertex2EdgePart(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg)), rd(), gen(rd())
{
    writer = make_edgepart_writer(config);
    LOG(INFO) << "basefilename: " << config.filename;
    num_partitions = static_cast<bid_t>(config.p);
    k = config.k;
}

void Vertex2EdgePart::init_datastructures()
{
    const size_t total_buckets = static_cast<size_t>(num_partitions) * static_cast<size_t>(k);
    vertex2bucket.assign(num_vertices + 1, kInvalidBid);
    bucket_info.clear();
    bucket_info.reserve(total_buckets);
    for (size_t b = 0; b < total_buckets; ++b) {
        bucket_info.emplace_back(num_edges, static_cast<bid_t>(b));
    }
}

void Vertex2EdgePart::read_vertexpart()
{
    const std::string partition_method = config.split_method();
    const std::string partfilename =
        vertex_partitioned_name(config.filename, partition_method, config.p * k);
    LOG(INFO) << partfilename;

    std::ifstream partfile(partfilename);
    CHECK(partfile.is_open()) << "Could not open vertex partition file: " << partfilename;

    const size_t total_buckets = static_cast<size_t>(num_partitions) * static_cast<size_t>(k);
    std::string line;
    vid_t current_vertex = 0;
    while (std::getline(partfile, line)) {
        const char *p = skip_delims(line.c_str());
        if (*p == '\0') {
            continue;
        }
        uint64_t raw_part = 0;
        CHECK(parse_next_u64(p, raw_part)) << "Invalid partition id line: \"" << line << "\"";
        CHECK_LT(raw_part, total_buckets);
        ++current_vertex; // 1-based vertex id (METIS convention)
        CHECK_LE(current_vertex, num_vertices);
        const bid_t part = static_cast<bid_t>(raw_part);
        vertex2bucket[current_vertex] = part;
        ++bucket_info[part].occupied;
    }
}

bid_t Vertex2EdgePart::vertex2edgepartID(vid_t u, vid_t v)
{
    const bid_t target_u = vertex2bucket[u];
    const bid_t target_v = vertex2bucket[v];
    if (target_u == target_v) {
        return target_u;
    }
    return (gen() & 1) == 0 ? target_u : target_v;
}

bool Vertex2EdgePart::split_in_adjlist()
{
    const std::string adj_path = config.filename + ".adjlist";
    std::ifstream fin(adj_path);
    if (!fin.is_open()) {
        LOG(INFO) << "Could not load: " << adj_path << ", error: " << std::strerror(errno);
        return false;
    }
    LOG(INFO) << "Reading in adjacency list format: " << adj_path;

    std::string line;
    eid_t linenum = 0;
    eid_t curr_edge_cnt = 0;

    while (std::getline(fin, line)) {
        const char *p = skip_delims(line.c_str());
        if (*p == '\0' || *p == '#' || *p == '%') {
            continue;
        }
        ++linenum;

        if (linenum == 1) {
            uint64_t nv = 0, ne = 0;
            if (!parse_next_u64(p, nv) || !parse_next_u64(p, ne)) {
                LOG(INFO) << "First line must contain num verts and num edges";
                return false;
            }
            num_vertices = static_cast<vid_t>(nv);
            num_edges = static_cast<eid_t>(ne);
            LOG(INFO) << "Vertices: " << num_vertices << ", Edges: " << num_edges;

            edges.clear();
            edges.reserve(num_edges);
            init_datastructures();
            read_vertexpart();
            continue;
        }

        const vid_t from = static_cast<vid_t>(linenum - 1);
        // Skip leading vertex weight token (METIS fmt=010)
        uint64_t vertex_weight = 0;
        if (!parse_next_u64(p, vertex_weight)) {
            continue;
        }

        uint64_t raw_to = 0;
        while (parse_next_u64(p, raw_to)) {
            const vid_t to = static_cast<vid_t>(raw_to);
            if (from < to) {
                edges.emplace_back(from, to);
                const bid_t part_u = vertex2bucket[from];
                const bid_t part_v = vertex2bucket[to];
                bucket_info[part_u].is_mirror.set_bit_unsync(curr_edge_cnt);
                bucket_info[part_v].is_mirror.set_bit_unsync(curr_edge_cnt);
                ++curr_edge_cnt;
            }
        }
    }
    return true;
}

bool Vertex2EdgePart::split_in_edgelist()
{
    const std::string bin_path = binedgelist_name(config.filename);
    std::ifstream fin(bin_path, std::ios::binary | std::ios::ate);
    if (!fin.is_open()) {
        return false;
    }

    const auto filesize = static_cast<uint64_t>(fin.tellg());
    LOG(INFO) << "file size: " << filesize;
    fin.seekg(0, std::ios::beg);

    fin.read(reinterpret_cast<char *>(&num_vertices), sizeof(num_vertices));
    fin.read(reinterpret_cast<char *>(&num_edges), sizeof(num_edges));

    LOG(INFO) << "num_vertices: " << num_vertices << ", num_edges: " << num_edges;
    if (sizeof(vid_t) + sizeof(eid_t) + num_edges * sizeof(edge_t) != filesize) {
        LOG(INFO) << "sizeof(vid_t) + sizeof(eid_t) + num_edges * sizeof(edge_t) != filesize";
        return false;
    }

    edges.resize(num_edges);
    init_datastructures();
    read_vertexpart();
    if (num_edges > 0) {
        fin.read(reinterpret_cast<char *>(edges.data()),
                 static_cast<std::streamsize>(sizeof(edge_t) * num_edges));
    }

    for (eid_t eid = 0; eid < num_edges; ++eid) {
        if (eid % 500'000'000 == 0) {
            LOG(INFO) << "edgelist lines read: " << eid;
        }
        vid_t &from = edges[eid].first;
        vid_t &to = edges[eid].second;
        ++from;
        ++to;
        const bid_t part_u = vertex2bucket[from];
        const bid_t part_v = vertex2bucket[to];
        bucket_info[part_u].is_mirror.set_bit_unsync(eid);
        bucket_info[part_v].is_mirror.set_bit_unsync(eid);
    }
    return true;
}

void Vertex2EdgePart::merge()
{
    eid_t all_part_edges_cnt = 0;
    for (const auto &info : bucket_info) {
        all_part_edges_cnt += info.is_mirror.popcount();
    }
    if (num_edges > 0) {
        LOG(INFO) << "Edge cut ratio: "
                  << static_cast<double>(all_part_edges_cnt - num_edges) / num_edges;
    }

    MergeResult merged = BucketMerger::merge(bucket_info, num_partitions, k, config.fast_merge);

    for (size_t b = 0; b < merged.buckets.size(); ++b) {
        LOG(INFO) << "Bucket_info " << static_cast<uint32_t>(merged.buckets[b].old_id)
                  << ", edges: " << merged.buckets[b].replicas
                  << ", vertices: " << merged.buckets[b].occupied
                  << ", rank: " << b;
    }

    assigned_vertices = 0;
    for (vid_t vid = 1; vid <= num_vertices; ++vid) {
        bid_t &v_bucket = vertex2bucket[vid];
        if (v_bucket < merged.old_to_new.size() && merged.old_to_new[v_bucket] != kInvalidBid) {
            v_bucket = merged.old_to_new[v_bucket];
            ++assigned_vertices;
        } else {
            LOG(ERROR) << "Vertice(id): " << vid
                       << ", bucket: " << static_cast<uint32_t>(v_bucket)
                       << ", should not be left in the final round";
        }
    }
}

void Vertex2EdgePart::split()
{
    if (!split_in_edgelist() && !split_in_adjlist()) {
        LOG(FATAL) << "Read graph failed!";
    }

    merge();
    CHECK_EQ(assigned_vertices, num_vertices);

    is_boundarys.assign(num_partitions, dense_bitset(num_vertices + 1));
    occupied.assign(num_partitions, 0);

    if (config.write_mode != "none") {
        LOG(INFO) << "Writing result...";
    }
    for (const auto &edge : edges) {
        const vid_t from = edge.first;
        const vid_t to = edge.second;
        const bid_t target_p = vertex2edgepartID(from, to);
        ++occupied[target_p];
        is_boundarys[target_p].set_bit_unsync(from);
        is_boundarys[target_p].set_bit_unsync(to);
        writer->save_edge(from, to, target_p);
    }

    writer->close();
    calculate_stats();
}
