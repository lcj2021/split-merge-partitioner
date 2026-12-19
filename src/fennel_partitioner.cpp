#include "fennel_partitioner.hpp"

FennelPartitioner::FennelPartitioner(PartitionConfig cfg)
    : VertexPartitioner(std::move(cfg)), rd(), gen(rd())
{
    init_vertex_partitioner();

    alpha = num_vertices > 0
                ? std::sqrt(static_cast<double>(num_partitions)) * static_cast<double>(num_edges)
                      / std::pow(static_cast<double>(num_vertices), 1.5)
                : 0.0;
    w_.assign(num_partitions, 0);
    capacity = static_cast<eid_t>(static_cast<double>(num_vertices) * 1.1 / num_partitions + 1);
}

void FennelPartitioner::split()
{
    partition_time.start();

    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        if (vid % 5'000'000 == 0) {
            LOG(INFO) << "Vertex processed " << vid;
        }
        const auto [bucket, additional_edges] = best_scored_partition(vid);
        assign_vertex(bucket, vid, additional_edges);
    }

    writer.close();
    partition_time.stop();
    total_time.stop();
    LOG(INFO) << "partition time: " << partition_time.get_time();
    calculate_stats();
}

std::tuple<bid_t, eid_t> FennelPartitioner::best_scored_partition(vid_t vid)
{
    double best_score = -1e18;
    bid_t best_partition = kInvalidBid;
    eid_t final_additional_edges = 0;

    for (bid_t b = 0; b < num_partitions; ++b) {
        if (w_[b] >= capacity) {
            continue;
        }
        const auto [score, additional_edges] = compute_partition_score(vid, b);
        if (score > best_score) {
            best_score = score;
            best_partition = b;
            final_additional_edges = additional_edges;
        }
    }

    if (best_partition == kInvalidBid) {
        best_partition = static_cast<bid_t>(gen() % num_partitions);
        const auto [overlap, neighbors_cnt] = overlap_partition_vertex(vid, best_partition);
        final_additional_edges = neighbors_cnt - overlap;
    }
    return {best_partition, final_additional_edges};
}

std::tuple<double, eid_t> FennelPartitioner::compute_partition_score(
    vid_t vid, bid_t bucket_id) const
{
    const double intra_partition_score = intra_partition_cost(static_cast<double>(w_[bucket_id]));
    const auto [overlap, neighbors_cnt] = overlap_partition_vertex(vid, bucket_id);
    const double inter_partition_score = static_cast<double>(overlap);
    return {inter_partition_score - intra_partition_score,
            static_cast<eid_t>(neighbors_cnt - overlap)};
}
