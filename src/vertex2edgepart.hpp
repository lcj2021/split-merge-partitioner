#ifndef VERTEX2EDGEPART_HPP
#define VERTEX2EDGEPART_HPP

#include <random>

#include "merger.hpp"
#include "partitioner.hpp"

class Vertex2EdgePart : public EdgePartitioner
{
private:
    std::random_device rd;
    std::mt19937 gen;

    int32_t k = 1;
    std::vector<bid_t> vertex2bucket; // 1-indexed (METIS convention): vertex id -> partition id
    vid_t assigned_vertices = 0;
    std::vector<MergeBucketInfo> bucket_info;

    void init_datastructures();
    void read_vertexpart();
    bid_t vertex2edgepartID(vid_t u, vid_t v);
    void merge();
    bool split_in_adjlist();
    bool split_in_edgelist();

public:
    explicit Vertex2EdgePart(PartitionConfig cfg);
    void split() override;
};

#endif
