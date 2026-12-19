#ifndef RAND_PARTITIONER_HPP
#define RAND_PARTITIONER_HPP

#include "partitioner.hpp"

class RandPartitioner : public EdgePartitioner
{
private:
    void assign_edge(bid_t bucket, vid_t from, vid_t to, eid_t edge_id)
    {
        writer->save_edge(from, to, bucket);
        if (config.called_by_fsm) {
            edgelist2bucket[edge_id] = bucket;
        }
        ++occupied[bucket];
        is_boundarys[bucket].set_bit_unsync(from);
        is_boundarys[bucket].set_bit_unsync(to);
    }

public:
    explicit RandPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
