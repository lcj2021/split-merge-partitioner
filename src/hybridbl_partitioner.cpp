#include <numeric>

#include "hybridbl_partitioner.hpp"

HybridBLPartitioner::HybridBLPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg))
{
    std::ifstream fin = init_edge_partitioner(true, false);

    const double average_degree =
        num_vertices > 0 ? num_edges * 2.0 / num_vertices : 0.0;
    LOG(INFO) << "average_degree: " << average_degree;
    LOG(INFO) << "degree_threshold: " << degree_threshold;
    LOG(INFO) << "gamma: " << gamma;

    adj_out.resize(num_vertices);
    adj_in.resize(num_vertices);
    edgelist2bucket.assign(num_edges, kInvalidBid);

    Q.resize(num_partitions);
    V = dense_bitset(num_vertices);
    super.assign(num_vertices, kInvalidVid);
    free_vertex.resize(num_partitions, 0);
    std::iota(free_vertex.begin(), free_vertex.end(), 0);

    Timer read_timer;
    read_timer.start();
    LOG(INFO) << "loading...";
    load_edges(fin, edges);

    LOG(INFO) << "constructing...";
    adj_out.build(edges);
    adj_in.build_reverse(edges);

    read_timer.stop();
    LOG(INFO) << "time used for graph input and construction: " << read_timer.get_time();
}

void HybridBLPartitioner::split()
{
    LOG(INFO) << "partition `" << config.filename << "'";
    LOG(INFO) << "number of partitions: " << static_cast<uint32_t>(num_partitions);

    LOG(INFO) << "partitioning...";
    partition_time.start();

    while (true) {
        bool stop = true;
        for (bid_t m = 0; m < num_partitions; ++m) {
            if (Q[m].empty()) {
                const bool has_free_vertex = get_free_vertex(m);
                stop = stop && !has_free_vertex;
                if (!has_free_vertex) {
                    continue;
                }

                const vid_t vid = free_vertex[m];
                if (adj_in[vid].size() < degree_threshold && super[vid] == kInvalidVid) {
                    init_fusion(m, vid, 0);
                } else if (adj_in[vid].size() >= degree_threshold) {
                    fission(m, vid);
                }
            } else {
                stop = false;
                auto [uid, root, dist] = Q[m].front();
                Q[m].pop();
                if (dist < gamma && super[uid] == kInvalidVid) {
                    fusion(m, uid, root, dist);
                }
            }
        }
        if (stop) {
            break;
        }
    }

    writer->close();
    partition_time.stop();
    total_time.stop();

    CHECK_EQ(assigned_edges, num_edges);
    LOG(INFO) << "partition time: " << partition_time.get_time();
    LOG(INFO) << "total partition time: " << total_time.get_time();
    calculate_stats();
}

void HybridBLPartitioner::init_fusion(bid_t machine, vid_t vid, vid_t dist)
{
    super[vid] = vid;
    bid_t candidate = 0;
    eid_t candidate_size = std::numeric_limits<eid_t>::max();
    for (bid_t b = 0; b < num_partitions; ++b) {
        if (occupied[b] < candidate_size) {
            candidate = b;
            candidate_size = occupied[b];
        }
    }
    root_bucket[vid] = candidate;
    fusion(machine, vid, vid, dist);
}

void HybridBLPartitioner::fusion(bid_t machine, vid_t vid, vid_t root, vid_t dist)
{
    V.set_bit_unsync(vid);
    const vid_t current_super = super[root];
    CHECK_EQ(current_super, root);
    super[vid] = current_super;
    const bid_t current_super_bid = root_bucket[root];

    for (int direction = 0; direction < 2; ++direction) {
        adjlist_t &neighbors = direction ? adj_out[vid] : adj_in[vid];
        for (size_t i = 0; i < neighbors.size(); ++i) {
            const eid_t eid = neighbors[i].v;
            CHECK_LT(eid, num_edges);
            if (edgelist2bucket[eid] != kInvalidBid) {
                continue;
            }
            const vid_t uid = direction ? edges[eid].second : edges[eid].first;
            assign_edge(current_super_bid, direction ? vid : uid, direction ? uid : vid, eid);
            Q[machine].emplace(uid, root, dist + 1);
        }
    }
}

void HybridBLPartitioner::fission(bid_t /*machine*/, vid_t vid)
{
    V.set_bit_unsync(vid);
    adjlist_t &neighbors = adj_out[vid];
    for (size_t i = 0; i < neighbors.size(); ++i) {
        const eid_t eid = neighbors[i].v;
        CHECK_LT(eid, num_edges);
        if (edgelist2bucket[eid] != kInvalidBid) {
            continue;
        }
        const vid_t uid = edges[eid].second;
        assign_edge(static_cast<bid_t>(uid % num_partitions), vid, uid, eid);
    }
}

void HybridBLPartitioner::release_working_memory()
{
    adj_out.clear();
    adj_in.clear();
    root_bucket.clear();
    super.clear();
    super.shrink_to_fit();
    V = dense_bitset();
    Q.clear();
    Q.shrink_to_fit();
}
