#ifndef EDGELIST2ADJLIST_HPP
#define EDGELIST2ADJLIST_HPP

#include "ne_graph.hpp"
#include "partitioner.hpp"

class Edgelist2Adjlist : public PartitionerBase
{
private:
    std::vector<edge_t> edges;
    std::vector<vid_t> degrees;
    graph_t adj_out, adj_in;

public:
    explicit Edgelist2Adjlist(PartitionConfig cfg);
    void split() override;
    void calculate_stats() override {}
};

#endif
