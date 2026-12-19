#ifndef FSM_PARTITIONER_HPP
#define FSM_PARTITIONER_HPP

#include <memory>

#include "merger.hpp"
#include "partitioner.hpp"

/* Fine-grained Split-Merge Partitioner (FSM) */
class FsmPartitioner : public EdgePartitioner
{
private:
    std::unique_ptr<EdgePartitioner> split_partitioner;
    std::string split_method;
    int32_t k = 1;
    eid_t assigned_edges = 0;

    bool check_edges() const;

public:
    explicit FsmPartitioner(PartitionConfig cfg);
    void split() override;
};

#endif
