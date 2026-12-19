#include <algorithm>
#include <numeric>

#include "bpart_partitioner.hpp"

BPartPartitioner::BPartPartitioner(PartitionConfig cfg)
    : VertexPartitioner(std::move(cfg)), rd(), gen(rd())
{
    init_vertex_partitioner();
    vertex2bucket.assign(num_vertices, kInvalidBid);
    average_degree = num_vertices > 0 ? static_cast<double>(num_edges) * 2.0 / num_vertices : 0.0;
}

void BPartPartitioner::split()
{
    partition_time.start();

    const int32_t target_p = config.p;
    const vid_t aim_subgraph_vertex =
        static_cast<vid_t>((num_vertices + target_p - 1) / target_p);
    const eid_t aim_subgraph_edge =
        (num_edges + static_cast<eid_t>(target_p) - 1) / static_cast<eid_t>(target_p);

    int32_t num_finished_partition = 0;
    int iter = 1;
    while (num_finished_partition < target_p) {
        LOG(INFO) << "Iteration " << iter;

        const int32_t num_remain_partition = target_p - num_finished_partition;
        const size_t num_under_partition =
            (static_cast<size_t>(1) << iter) * static_cast<size_t>(num_remain_partition);
        capacity = static_cast<double>(num_vertices) / static_cast<double>(num_under_partition) * 2.0;

        w_.assign(num_under_partition, 0.0);
        is_boundarys.assign(num_under_partition, dense_bitset(num_vertices));
        num_bucket_vertices.assign(num_under_partition, 0);
        occupied.assign(num_under_partition, 0);

        for (vid_t vid = 0; vid < num_vertices; ++vid) {
            if (vertex2bucket[vid] != kInvalidBid) {
                continue;
            }
            if (vid % 5'000'000 == 0) {
                LOG(INFO) << "Vertex processed " << vid;
            }
            const auto [bucket, additional_edges] =
                best_scored_partition(vid, num_under_partition);
            assign_vertex(bucket, vid, additional_edges);
        }

        std::vector<vid_t> num_last_round_vertex(num_bucket_vertices);
        std::vector<eid_t> num_last_round_edge(occupied);

        std::vector<uint32_t> id_last_round(num_under_partition);
        std::iota(id_last_round.begin(), id_last_round.end(), 0);

        std::vector<uint32_t> parent(num_under_partition);
        std::iota(parent.begin(), parent.end(), 0);

        auto find = [&](auto &&self, uint32_t x) -> uint32_t {
            if (x == parent[x]) {
                return x;
            }
            parent[x] = self(self, parent[x]);
            return parent[x];
        };

        auto merge = [&](uint32_t x, uint32_t y) -> uint32_t {
            uint32_t x_root = find(find, x);
            uint32_t y_root = find(find, y);
            if (x_root != y_root) {
                parent[y_root] = x_root;
            }
            return x_root;
        };

        for (int round = 0; round < iter; ++round) {
            const size_t num_target_buckets = num_under_partition / (static_cast<size_t>(1) << (round + 1));
            std::vector<vid_t> num_combined_partition_vertex(num_under_partition);
            std::vector<eid_t> num_combined_partition_edge(num_under_partition);
            std::vector<uint32_t> sorted_buckets_id(id_last_round);

            std::sort(sorted_buckets_id.begin(), sorted_buckets_id.end(),
                      [&](uint32_t a, uint32_t b) {
                          return num_last_round_vertex[a] < num_last_round_vertex[b];
                      });
            id_last_round.clear();

            LOG(INFO) << "round: " << round << " num_target_buckets: " << num_target_buckets;
            for (size_t i = 0; i < sorted_buckets_id.size() / 2; ++i) {
                const uint32_t bucket_1 = sorted_buckets_id[i];
                const uint32_t bucket_2 = sorted_buckets_id[sorted_buckets_id.size() - i - 1];

                num_combined_partition_vertex[bucket_1] =
                    num_last_round_vertex[bucket_1] + num_last_round_vertex[bucket_2];
                num_combined_partition_edge[bucket_1] =
                    num_last_round_edge[bucket_1] + num_last_round_edge[bucket_2];

                const uint32_t new_root = merge(bucket_1, bucket_2);
                id_last_round.emplace_back(new_root);
            }
            for (auto &b : parent) {
                b = find(find, b);
            }

            std::swap(num_last_round_vertex, num_combined_partition_vertex);
            std::swap(num_last_round_edge, num_combined_partition_edge);
        }

        LOG(INFO) << "aim_subgraph_vertex: " << aim_subgraph_vertex
                  << " aim_subgraph_edge: " << aim_subgraph_edge;
        LOG(INFO) << static_cast<double>(aim_subgraph_vertex) * balance_factor << ' '
                  << static_cast<double>(aim_subgraph_edge) * balance_factor;

        for (size_t bucket = 0; bucket < parent.size(); ++bucket) {
            if (bucket != parent[bucket]) {
                continue;
            }
            const double delta_vertex =
                static_cast<double>(num_last_round_vertex[bucket]) - aim_subgraph_vertex;
            const double delta_edge =
                static_cast<double>(num_last_round_edge[bucket]) - aim_subgraph_edge;

            LOG(INFO) << "bucket: " << bucket
                      << " num_last_round_vertex: " << num_last_round_vertex[bucket]
                      << " delta_vertex: " << delta_vertex
                      << " num_last_round_edge: " << num_last_round_edge[bucket]
                      << " delta_edge: " << delta_edge;

            if ((std::abs(delta_vertex) < static_cast<double>(aim_subgraph_vertex) * balance_factor &&
                 std::abs(delta_edge) < static_cast<double>(aim_subgraph_edge) * balance_factor) ||
                iter == 1 || target_p - num_finished_partition <= 2) {
                for (size_t b = 0; b < parent.size(); ++b) {
                    if (parent[b] != bucket) {
                        continue;
                    }
                    for (vid_t vid = 0; vid < num_vertices; ++vid) {
                        if (is_boundarys[b].get(vid)) {
                            vertex2bucket[vid] = static_cast<bid_t>(num_finished_partition);
                        }
                    }
                }
                LOG(INFO) << "bucket: " << bucket << " is ok!";
                ++num_finished_partition;
            }
        }
        ++iter;
    }

    partition_time.stop();
    total_time.stop();
    LOG(INFO) << "partition time: " << partition_time.get_time();

    num_partitions = static_cast<bid_t>(target_p);
    w_.assign(num_partitions, 0.0);
    is_boundarys.assign(num_partitions, dense_bitset(num_vertices));
    num_bucket_vertices.assign(num_partitions, 0);
    occupied.assign(num_partitions, 0);

    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        const bid_t bucket = vertex2bucket[vid];
        writer.save_vertex(vid, bucket);
        assign_vertex(bucket, vid, 0);
    }
    writer.close();

    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        const auto &neighbors = graph[vid];
        for (vid_t i = 0; i < neighbors.size_out(); ++i) {
            const vid_t uid = neighbors[i].vid;
            const bid_t bu = vertex2bucket[uid];
            const bid_t bv = vertex2bucket[vid];
            if (bu != bv) {
                occupied[bu] += 1;
                occupied[bv] += 1;
            } else {
                occupied[bu] += 1;
            }
        }
    }

    calculate_stats();
}

std::tuple<size_t, eid_t> BPartPartitioner::best_scored_partition(
    vid_t vid, size_t active_buckets)
{
    double best_score = -1e18;
    size_t best_partition = active_buckets;
    eid_t final_additional_edges = 0;

    for (size_t b = 0; b < active_buckets; ++b) {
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

    if (best_partition == active_buckets) {
        best_partition = gen() % active_buckets;
        const auto [overlap, neighbors_cnt] = overlap_partition_vertex(vid, best_partition);
        final_additional_edges = neighbors_cnt - overlap;
    }
    return {best_partition, final_additional_edges};
}

double BPartPartitioner::intra_partition_cost(double size) const
{
    return alpha * gamma * std::pow(size, gamma - 1.0);
}

std::tuple<double, vid_t> BPartPartitioner::compute_partition_score(
    vid_t vid, size_t bucket_id) const
{
    const double intra_partition_score = intra_partition_cost(w_[bucket_id]);
    const auto [overlap, neighbors_cnt] = overlap_partition_vertex(vid, bucket_id);
    const double inter_partition_score = static_cast<double>(overlap);
    return {inter_partition_score - intra_partition_score, neighbors_cnt - overlap};
}

void BPartPartitioner::assign_vertex(size_t bucket, vid_t vid, eid_t /*additional_edges*/)
{
    is_boundarys[bucket].set_bit_unsync(vid);
    num_bucket_vertices[bucket] += 1;
    // Preserve original BPart experimental behavior (edge count accumulated in final pass).
    occupied[bucket] += 0;
    w_[bucket] = static_cast<double>(num_bucket_vertices[bucket])
               + (average_degree > 0.0 ? static_cast<double>(occupied[bucket]) * 2.0 / average_degree : 0.0);
}
