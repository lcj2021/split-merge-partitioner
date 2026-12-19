#ifndef HYBRID_PARTITIONER_HPP
#define HYBRID_PARTITIONER_HPP

#include "partitioner.hpp"

/* Hybrid (PowerLyra) */
class HybridPartitioner : public EdgePartitioner
{
private:
    /// @ref PowerLyra EuroSys2015: degree threshold = 100
    vid_t degree_threshold = 100;
    eid_t assigned_edges = 0;

    void assign_edge(bid_t bucket, vid_t from, vid_t to, eid_t edge_id)
    {
        writer->save_edge(from, to, bucket);
        if (config.called_by_fsm) {
            edgelist2bucket[edge_id] = bucket;
        }
        is_boundarys[bucket].set_bit_unsync(from);
        is_boundarys[bucket].set_bit_unsync(to);
        ++assigned_edges;
        ++occupied[bucket];
    }

public:
    explicit HybridPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
