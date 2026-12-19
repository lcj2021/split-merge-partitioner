#ifndef HDRF_PARTITIONER_HPP
#define HDRF_PARTITIONER_HPP

#include <random>

#include "hdrf_scorer.hpp"
#include "partitioner.hpp"

class HdrfPartitioner : public EdgePartitioner
{
private:
    std::random_device rd;
    std::mt19937 gen;
    HdrfScorer scorer;

    void assign_edge(bid_t bucket, vid_t from, vid_t to, eid_t edge_id)
    {
        writer->save_edge(from, to, bucket);
        if (config.called_by_fsm) {
            edgelist2bucket[edge_id] = bucket;
        }
        ++occupied[bucket];
        is_boundarys[bucket].set_bit_unsync(from);
        is_boundarys[bucket].set_bit_unsync(to);
        scorer.update_after_assign(bucket, occupied);
    }

public:
    explicit HdrfPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
