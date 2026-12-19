#ifndef EBV_PARTITIONER_HPP
#define EBV_PARTITIONER_HPP

#include <random>

#include "partitioner.hpp"

class EbvPartitioner : public EdgePartitioner
{
private:
    std::random_device rd;
    std::mt19937 gen;

    double avg_edge_cnt = 0.0;
    std::vector<vid_t> num_bucket_vertices;
    eid_t num_vertices_all_buckets = 0;

    void assign_edge(bid_t bucket, vid_t from, vid_t to, eid_t edge_id)
    {
        writer->save_edge(from, to, bucket);
        if (config.called_by_fsm) {
            edgelist2bucket[edge_id] = bucket;
        }
        ++occupied[bucket];
        if (!is_boundarys[bucket].get(from)) {
            ++num_bucket_vertices[bucket];
            ++num_vertices_all_buckets;
            is_boundarys[bucket].set_bit_unsync(from);
        }
        if (!is_boundarys[bucket].get(to)) {
            ++num_bucket_vertices[bucket];
            ++num_vertices_all_buckets;
            is_boundarys[bucket].set_bit_unsync(to);
        }
    }

    bid_t best_scored_partition(vid_t u, vid_t v);
    double compute_partition_score(vid_t u, vid_t v, bid_t bucket_id) const;

public:
    explicit EbvPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
