#include "hdrf_partitioner.hpp"

HdrfPartitioner::HdrfPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg)), rd(), gen(rd())
{
    init_edge_partitioner(true);
    const eid_t capacity = static_cast<eid_t>(static_cast<double>(num_edges) / num_partitions + 1);
    scorer.reset(config.lambda, capacity, num_partitions);
}

void HdrfPartitioner::split()
{
    partition_time.start();

    stream_binary_edges(binedgelist_name(config.filename), num_edges, true,
                        [this](eid_t eid, vid_t u, vid_t v) {
                            if (eid % 50000000 == 0) {
                                LOG(INFO) << "Processing edges " << eid;
                            }
                            bid_t bucket = scorer.best_partition(
                                u, v, degrees, occupied, is_boundarys, gen);
                            assign_edge(bucket, u, v, eid);
                        });

    writer->close();
    partition_time.stop();
    total_time.stop();
    LOG(INFO) << "partition time: " << partition_time.get_time();
    LOG(INFO) << "total partition time: " << total_time.get_time();
    calculate_stats();
}
