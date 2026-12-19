#include <algorithm>

#include "ebv_partitioner.hpp"

EbvPartitioner::EbvPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg)), rd(), gen(rd())
{
    std::ifstream fin = init_edge_partitioner(true);
    load_edges(fin, edges);

    num_bucket_vertices.assign(num_partitions, 0);
    avg_edge_cnt = static_cast<double>(num_edges) / num_partitions;
}

void EbvPartitioner::split()
{
    partition_time.start();

    std::sort(edges.begin(), edges.end(), [this](const edge_t &l, const edge_t &r) {
        return degrees[l.first] + degrees[l.second] < degrees[r.first] + degrees[r.second];
    });

    for (eid_t eid = 0; eid < num_edges; ++eid) {
        const vid_t u = edges[eid].first;
        const vid_t v = edges[eid].second;
        const bid_t bucket = best_scored_partition(u, v);
        assign_edge(bucket, u, v, eid);
        if (eid % 50000000 == 0) {
            LOG(INFO) << "Processing edges " << eid;
        }
    }

    writer->close();
    partition_time.stop();
    total_time.stop();
    LOG(INFO) << "partition time: " << partition_time.get_time();
    calculate_stats();
}

bid_t EbvPartitioner::best_scored_partition(vid_t u, vid_t v)
{
    double best_score = 1e18;
    bid_t best_partition = kInvalidBid;
    for (bid_t b = 0; b < num_partitions; ++b) {
        double score = compute_partition_score(u, v, b);
        if (score < best_score) {
            best_score = score;
            best_partition = b;
        }
    }
    if (best_partition == kInvalidBid) {
        best_partition = static_cast<bid_t>(gen() % num_partitions);
    }
    return best_partition;
}

double EbvPartitioner::compute_partition_score(vid_t u, vid_t v, bid_t bucket_id) const
{
    double su = is_boundarys[bucket_id].get(u) ? 0.0 : 1.0;
    double sv = is_boundarys[bucket_id].get(v) ? 0.0 : 1.0;

    double edge_imbalance = avg_edge_cnt > 0.0
                                ? static_cast<double>(occupied[bucket_id]) / avg_edge_cnt
                                : 0.0;
    double avg_bucket_vertices =
        static_cast<double>(num_vertices_all_buckets) / num_partitions;
    double vertex_imbalance =
        avg_bucket_vertices > 0.0
            ? static_cast<double>(num_bucket_vertices[bucket_id]) / avg_bucket_vertices
            : 0.0;

    return (su + sv) + edge_imbalance + vertex_imbalance;
}
