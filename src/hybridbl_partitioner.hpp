#ifndef HYBRIDBL_PARTITIONER_HPP
#define HYBRIDBL_PARTITIONER_HPP

#include <queue>
#include <tuple>
#include <unordered_map>

#include "ne_graph.hpp"
#include "partitioner.hpp"

/* Hybrid-BL (Topology refactorization) */
class HybridBLPartitioner : public EdgePartitioner
{
private:
    eid_t assigned_edges = 0;

    graph_t adj_out, adj_in;
    std::unordered_map<vid_t, bid_t> root_bucket;

    vid_t degree_threshold = 100;
    vid_t gamma = 3;
    std::vector<vid_t> super;

    // V[vid] == 1 if vid has been handled
    dense_bitset V;
    std::vector<vid_t> free_vertex;
    // Per-machine BFS queues of (vid, root, dist)
    std::vector<std::queue<std::tuple<vid_t, vid_t, vid_t>>> Q;

    void assign_edge(bid_t bucket, vid_t from, vid_t to, eid_t edge_id)
    {
        writer->save_edge(from, to, bucket);
        CHECK_EQ(edgelist2bucket[edge_id], kInvalidBid);
        edgelist2bucket[edge_id] = bucket;
        is_boundarys[bucket].set_bit_unsync(from);
        is_boundarys[bucket].set_bit_unsync(to);
        ++assigned_edges;
        ++occupied[bucket];
    }

    bool get_free_vertex(bid_t machine)
    {
        while (free_vertex[machine] < num_vertices && V.get(free_vertex[machine])) {
            free_vertex[machine] += num_partitions;
        }
        return free_vertex[machine] < num_vertices;
    }

    void init_fusion(bid_t machine, vid_t vid, vid_t dist);
    void fusion(bid_t machine, vid_t vid, vid_t root, vid_t dist);
    void fission(bid_t machine, vid_t vid);

public:
    explicit HybridBLPartitioner(PartitionConfig cfg);
    void split() override;
    void release_working_memory() override;
};

#endif
