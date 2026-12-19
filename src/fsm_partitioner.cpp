#include "fsm_partitioner.hpp"
#include "dbh_partitioner.hpp"
#include "ebv_partitioner.hpp"
#include "hdrf_partitioner.hpp"
#include "hep_partitioner.hpp"
#include "hybrid_partitioner.hpp"
#include "hybridbl_partitioner.hpp"
#include "ne_partitioner.hpp"
#include "rand_partitioner.hpp"

namespace {

std::unique_ptr<EdgePartitioner> create_split_partitioner(const PartitionConfig &sub_cfg)
{
    const std::string &m = sub_cfg.method;
    if (m == "ne") {
        return std::make_unique<NePartitioner>(sub_cfg);
    }
    if (m == "hep") {
        return std::make_unique<HepPartitioner<AdjEntryWithBid>>(sub_cfg);
    }
    if (m == "hdrf") {
        return std::make_unique<HdrfPartitioner>(sub_cfg);
    }
    if (m == "ebv") {
        return std::make_unique<EbvPartitioner>(sub_cfg);
    }
    if (m == "dbh") {
        return std::make_unique<DbhPartitioner>(sub_cfg);
    }
    if (m == "rand") {
        return std::make_unique<RandPartitioner>(sub_cfg);
    }
    if (m == "hybrid") {
        return std::make_unique<HybridPartitioner>(sub_cfg);
    }
    if (m == "hybridbl") {
        return std::make_unique<HybridBLPartitioner>(sub_cfg);
    }
    LOG(FATAL) << "Unknown FSM split method: " << m;
    return nullptr;
}

} // namespace

FsmPartitioner::FsmPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg))
{
    writer = make_edgepart_writer(config);
    num_partitions = static_cast<bid_t>(config.p);
    k = config.k;
    split_method = config.split_method();

    LOG(INFO) << "k = " << k << ", num_partitions = " << static_cast<uint32_t>(num_partitions);
    CHECK_LT(static_cast<int64_t>(k) * static_cast<int64_t>(num_partitions),
             static_cast<int64_t>(kInvalidBid));

    PartitionConfig sub_cfg = config.for_fsm_split(split_method);
    split_partitioner = create_split_partitioner(sub_cfg);

    num_vertices = split_partitioner->num_vertices;
    num_edges = split_partitioner->num_edges;
    occupied.assign(num_partitions, 0);
}

bool FsmPartitioner::check_edges() const
{
    std::vector<dense_bitset> actual(num_partitions, dense_bitset(num_vertices));
    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        bool assigned_to_a_part = false;
        for (bid_t b = 0; b < num_partitions; ++b) {
            if (is_boundarys[b].get(vid)) {
                assigned_to_a_part = true;
                break;
            }
        }
        if (!assigned_to_a_part) {
            return false;
        }
    }

    split_partitioner->for_each_assigned_edge(
        [&actual](bid_t &edge_bucket, vid_t u, vid_t v) {
            actual[edge_bucket].set_bit_unsync(u);
            actual[edge_bucket].set_bit_unsync(v);
        });

    for (bid_t b = 0; b < num_partitions; ++b) {
        if (actual[b] != is_boundarys[b]) {
            return false;
        }
    }
    return true;
}

void FsmPartitioner::split()
{
    LOG(INFO) << "partition `" << config.filename << "'";
    LOG(INFO) << "number of partitions: " << static_cast<uint32_t>(num_partitions);

    Timer merge_timer;

    LOG(INFO) << "partitioning...";
    split_partitioner->split();
    split_partitioner->release_working_memory();

    const size_t total_buckets = static_cast<size_t>(num_partitions) * static_cast<size_t>(k);
    std::vector<MergeBucketInfo> merge_buckets(total_buckets);
    for (size_t b = 0; b < total_buckets; ++b) {
        merge_buckets[b].old_id = static_cast<bid_t>(b);
        merge_buckets[b].is_mirror = std::move(split_partitioner->is_boundarys[b]);
        merge_buckets[b].occupied = split_partitioner->occupied[b];
    }

    const Timer split_timer = split_partitioner->partition_time;
    partition_time = split_timer;

    std::cerr << "\n" << std::string(25, '#')
              << " Split phase end, Merge phase start "
              << std::string(25, '#') << "\n\n";

    partition_time.start();
    merge_timer.start();

    MergeResult merged = BucketMerger::merge(merge_buckets, num_partitions, k, config.fast_merge);

    assigned_edges = split_partitioner->for_each_assigned_edge(
        [&merged](bid_t &edge_bucket, vid_t /*u*/, vid_t /*v*/) {
            if (edge_bucket < merged.old_to_new.size() &&
                merged.old_to_new[edge_bucket] != kInvalidBid) {
                edge_bucket = merged.old_to_new[edge_bucket];
            } else {
                LOG(FATAL) << "bucket: " << static_cast<uint32_t>(edge_bucket)
                           << ", should not be left in the final round";
            }
        });

    merge_timer.stop();
    partition_time.stop();

    CHECK_EQ(assigned_edges, num_edges);

    is_boundarys.resize(num_partitions);
    occupied.resize(num_partitions);
    for (bid_t b = 0; b < num_partitions; ++b) {
        is_boundarys[b] = std::move(merged.buckets[b].is_mirror);
        occupied[b] = merged.buckets[b].occupied;
    }

    LOG(INFO) << "spliting time: " << split_timer.get_time();
    LOG(INFO) << "merging time: " << merge_timer.get_time();
    LOG(INFO) << "partitioning time: " << partition_time.get_time();

    calculate_stats();
    CHECK(check_edges());

    if (config.write_mode != "none") {
        LOG(INFO) << "Writing result...";
        split_partitioner->for_each_assigned_edge(
            [this](bid_t &edge_bucket, vid_t u, vid_t v) {
                writer->save_edge(u, v, edge_bucket);
            });
        writer->close();
    }
}
