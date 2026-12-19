#ifndef HEP_PARTITIONER_HPP
#define HEP_PARTITIONER_HPP

#include <random>
#include <type_traits>

#include "csr_graph.hpp"
#include "hdrf_scorer.hpp"
#include "min_heap.hpp"
#include "partitioner.hpp"

/* Hybrid Edge Partitioner (HEP) */
template <typename TAdj>
class HepPartitioner : public EdgePartitioner
{
private:
    static constexpr double kBalanceRatio = 1.00;

    std::random_device rd;
    std::mt19937 gen;

    eid_t assigned_edges = 0;
    eid_t num_h2h_edges = 0;
    bid_t bucket = 0;
    double average_degree = 0.0;
    eid_t capacity = 0;
    eid_t capacity_in_memory = 0;
    eid_t num_invalidated_edges = 0;

    CsrGraph<TAdj> mem_graph;
    MinHeap<vid_t, vid_t> min_heap;
    HdrfScorer scorer;

    dense_bitset is_in_a_core;
    dense_bitset is_high_degree;
    dense_bitset has_high_degree_neighbor;

    vid_t search_index_free_vertex = 0;
    std::vector<vid_t> vid_id_not_in_boundary;

    void assign_edge(bid_t cbucket, vid_t from, TAdj &v_e)
    {
        writer->save_edge(from, v_e.vid, cbucket);
        ++assigned_edges;
        ++occupied[cbucket];
        is_boundarys[cbucket].set_bit_unsync(from);
        is_boundarys[cbucket].set_bit_unsync(v_e.vid);
        if constexpr (std::is_same_v<TAdj, AdjEntryWithBid>) {
            v_e.bid = cbucket;
        }
    }

    void assign_h2h_edge(bid_t cbucket, vid_t from, vid_t to, eid_t edge_id)
    {
        writer->save_edge(from, to, cbucket);
        ++assigned_edges;
        ++occupied[cbucket];
        is_boundarys[cbucket].set_bit_unsync(from);
        is_boundarys[cbucket].set_bit_unsync(to);
        if constexpr (std::is_same_v<TAdj, AdjEntryWithBid>) {
            edgelist2bucket[edge_id] = cbucket;
        }
    }

    void in_memory_add_boundary(vid_t vid);
    void in_memory_occupy_vertex(vid_t vid, vid_t d);
    bool in_memory_get_free_vertex(vid_t &vid);
    void in_memory_clean_up_neighbors(vid_t vid, dense_bitset &is_core, dense_bitset &is_boundary);
    bool check_edge_hybrid() const;

    void load_in_memory(std::ifstream &fin);
    void partition_in_memory();
    void in_memory_assign_remaining();
    void hdrf_streaming();
    void compute_extended_stats() const;

public:
    explicit HepPartitioner(PartitionConfig cfg);
    void split() override;

    eid_t for_each_assigned_edge(
        const std::function<void(bid_t &, vid_t, vid_t)> &handler) override;

    void release_working_memory() override;
};

#endif
