#include "hybrid_partitioner.hpp"

HybridPartitioner::HybridPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg))
{
    init_edge_partitioner(true);
    const double average_degree =
        num_vertices > 0 ? num_edges * 2.0 / num_vertices : 0.0;
    LOG(INFO) << "average_degree: " << average_degree;
}

void HybridPartitioner::split()
{
    LOG(INFO) << "partition `" << config.filename << "'";
    LOG(INFO) << "number of partitions: " << static_cast<uint32_t>(num_partitions);

    LOG(INFO) << "partitioning...";
    partition_time.start();

    stream_binary_edges(binedgelist_name(config.filename), num_edges, true,
                        [this](eid_t eid, vid_t u, vid_t v) {
                            if (eid % 50000000 == 0) {
                                LOG(INFO) << "Processing edges " << eid;
                            }
                            bid_t bucket = degrees[v] < degree_threshold
                                               ? static_cast<bid_t>(v % num_partitions)
                                               : static_cast<bid_t>(u % num_partitions);
                            assign_edge(bucket, u, v, eid);
                        });

    writer->close();
    partition_time.stop();
    total_time.stop();

    LOG(INFO) << "partition time: " << partition_time.get_time();
    LOG(INFO) << "total partition time: " << total_time.get_time();
    calculate_stats();
}
