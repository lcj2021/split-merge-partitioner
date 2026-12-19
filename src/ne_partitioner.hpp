#ifndef NE_PARTITIONER_HPP
#define NE_PARTITIONER_HPP

#include <random>

#include "min_heap.hpp"
#include "ne_graph.hpp"
#include "partitioner.hpp"

/* Neighbor Expansion (NE) */
class NePartitioner : public EdgePartitioner
{
private:
    static constexpr double kBalanceRatio = 1.00;

    eid_t assigned_edges = 0;
    bid_t bucket = 0;
    double average_degree = 0.0;
    eid_t capacity = 0;

    graph_t adj_out, adj_in;
    MinHeap<vid_t, vid_t> min_heap;
    std::vector<dense_bitset> is_cores;

    vid_t rand_vertice_id = 0;
    std::random_device rd;
    std::mt19937 gen;
    std::uniform_int_distribution<vid_t> dis;

    void assign_edge(bid_t target_bucket, vid_t from, vid_t to, size_t edge_id)
    {
        writer->save_edge(from, to, target_bucket);
        if (config.called_by_fsm) {
            CHECK_EQ(edgelist2bucket[edge_id], kInvalidBid);
            edgelist2bucket[edge_id] = target_bucket;
        }
        ++assigned_edges;
        ++occupied[target_bucket];
        --degrees[from];
        --degrees[to];
    }

    void add_boundary(vid_t vid);
    void occupy_vertex(vid_t vid, vid_t d);
    bool get_free_vertex_by_rand(vid_t &vid);
    bool get_free_vertex(vid_t &vid);
    void assign_remaining();

public:
    explicit NePartitioner(PartitionConfig cfg);
    void split() override;
    void release_working_memory() override;
};

#endif
