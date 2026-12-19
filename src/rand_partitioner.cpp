#include "rand_partitioner.hpp"

RandPartitioner::RandPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg))
{
    init_edge_partitioner(false);
}

void RandPartitioner::split()
{
    partition_time.start();

    stream_binary_edges(binedgelist_name(config.filename), num_edges, true,
                        [this](eid_t eid, vid_t u, vid_t v) {
                            bid_t bucket = static_cast<bid_t>(eid % num_partitions);
                            assign_edge(bucket, u, v, eid);
                            if (eid % 50000000 == 0) {
                                LOG(INFO) << "Processing edges " << eid;
                            }
                        });

    writer->close();
    partition_time.stop();
    total_time.stop();
    LOG(INFO) << "partition time: " << partition_time.get_time();
    calculate_stats();
}
