#ifndef FENNEL_PARTITIONER_HPP
#define FENNEL_PARTITIONER_HPP

#include <cmath>
#include <random>
#include <tuple>

#include "partitioner.hpp"

class FennelPartitioner : public VertexPartitioner
{
private:
    std::random_device rd;
    std::mt19937 gen;

    std::vector<eid_t> w_;
    eid_t capacity = 0;

    // Parameters
    double gamma = 1.5;
    double alpha = 0.0;

    double intra_partition_cost(double sz) const
    {
        return alpha * gamma * std::pow(sz, gamma - 1.0);
    }

    void assign_vertex(bid_t bucket, vid_t vid, eid_t additional_edges)
    {
        writer.save_vertex(vid, bucket);
        is_boundarys[bucket].set_bit_unsync(vid);
        w_[bucket] += 1;
        occupied[bucket] += additional_edges;
    }

    /// @return <final bucket, additional edges> whose score is best for vertex v
    std::tuple<bid_t, eid_t> best_scored_partition(vid_t vid);
    std::tuple<double, eid_t> compute_partition_score(vid_t vid, bid_t bucket_id) const;

public:
    explicit FennelPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
