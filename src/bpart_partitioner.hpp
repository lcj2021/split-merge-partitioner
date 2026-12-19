#ifndef BPART_PARTITIONER_HPP
#define BPART_PARTITIONER_HPP

#include <cmath>
#include <random>
#include <tuple>

#include "partitioner.hpp"

class BPartPartitioner : public VertexPartitioner
{
private:
    std::random_device rd;
    std::mt19937 gen;

    std::vector<vid_t> num_bucket_vertices;
    std::vector<double> w_;
    double average_degree = 0.0;
    double capacity = 0.0;

    // Parameters
    /// @ref https://github.com/ustcadsl/BPart/blob/master/include/graph.hpp#L760
    double gamma = 1.5;
    double alpha = 1.5;
    /// @ref https://github.com/ustcadsl/BPart/blob/master/include/graph.hpp#L1131
    double balance_factor = 0.05;

    double intra_partition_cost(double size) const;
    void assign_vertex(size_t bucket, vid_t vid, eid_t additional_edges);
    std::tuple<size_t, eid_t> best_scored_partition(vid_t vid, size_t active_buckets);
    std::tuple<double, vid_t> compute_partition_score(vid_t vid, size_t bucket_id) const;

public:
    explicit BPartPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
