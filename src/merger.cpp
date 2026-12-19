#include <algorithm>
#include <functional>
#include <queue>
#include <tuple>

#include "merger.hpp"

size_t BucketMerger::merge_bucket(std::vector<MergeBucketInfo> &buckets,
                                  size_t dst,
                                  size_t src,
                                  bool &has_intersection)
{
    size_t mirror_cnt =
        buckets[dst].is_mirror.union_with(buckets[src].is_mirror, has_intersection);
    buckets[dst].replicas = mirror_cnt;
    buckets[dst].occupied += buckets[src].occupied;
    return mirror_cnt;
}

std::vector<bid_t> BucketMerger::fast_merge(std::vector<MergeBucketInfo> &buckets,
                                            bid_t num_partitions,
                                            int32_t k)
{
    const size_t total_buckets = buckets.size();
    std::vector<bid_t> old_to_new(total_buckets, kInvalidBid);

    // <mirror_cnt, partitions_inside, index_in_buckets, final_id>
    using BucketItem = std::tuple<size_t, int32_t, size_t, bid_t>;
    std::priority_queue<BucketItem, std::vector<BucketItem>, std::greater<BucketItem>> pq;
    for (bid_t b = 0; b < num_partitions; ++b) {
        pq.emplace(0, 0, static_cast<size_t>(b), b);
    }

    bid_t next_final_id = 0;
    for (size_t b = 0; b < total_buckets; ++b) {
        auto [mirror_cnt, partitions_inside, parent_idx, parent_final_id] = pq.top();
        pq.pop();
        (void)mirror_cnt;

        if (partitions_inside == 0) {
            parent_final_id = next_final_id++;
            buckets[b].is_chosen = true;
            buckets[b].final_id = parent_final_id;
            if (1 < k) {
                pq.emplace(buckets[b].replicas, 1, b, parent_final_id);
            }
        } else {
            bool has_intersection = false;
            size_t new_cnt = merge_bucket(buckets, parent_idx, b, has_intersection);
            if (!has_intersection) {
                DLOG(WARNING) << "No intersection between bucket " << b
                              << " and " << parent_idx;
            }
            if (partitions_inside + 1 < k) {
                pq.emplace(new_cnt, partitions_inside + 1, parent_idx, parent_final_id);
            }
        }
        old_to_new[buckets[b].old_id] = parent_final_id;
    }

    return old_to_new;
}

std::vector<bid_t> BucketMerger::precise_merge(std::vector<MergeBucketInfo> &buckets,
                                               bid_t num_partitions,
                                               int32_t k)
{
    const size_t total_buckets = buckets.size();
    std::vector<bid_t> old_to_new(total_buckets, kInvalidBid);

    struct FinalSlot {
        size_t mirror_cnt = 0;
        int32_t partitions_inside = 0;
        size_t parent_idx = 0;
        bid_t final_id = kInvalidBid;
    };
    std::vector<FinalSlot> final_slots(num_partitions);

    bid_t next_final_id = 0;
    for (size_t b = 0; b < total_buckets; ++b) {
        size_t best_slot = num_partitions;
        size_t min_size_after_merge = std::numeric_limits<size_t>::max();

        for (size_t fb = 0; fb < num_partitions; ++fb) {
            const auto &slot = final_slots[fb];
            if (slot.partitions_inside == k) {
                continue;
            }
            if (slot.partitions_inside == 0) {
                best_slot = fb;
                break;
            }
            size_t merged_size =
                buckets[slot.parent_idx].is_mirror.union_popcount(buckets[b].is_mirror);
            if (merged_size < min_size_after_merge) {
                min_size_after_merge = merged_size;
                best_slot = fb;
            }
        }
        CHECK_LT(best_slot, static_cast<size_t>(num_partitions));

        auto &slot = final_slots[best_slot];
        if (slot.partitions_inside == 0) {
            slot.final_id = next_final_id++;
            slot.mirror_cnt = buckets[b].replicas;
            slot.partitions_inside = 1;
            slot.parent_idx = b;
            buckets[b].is_chosen = true;
            buckets[b].final_id = slot.final_id;
        } else {
            bool has_intersection = false;
            size_t new_cnt = merge_bucket(buckets, slot.parent_idx, b, has_intersection);
            if (!has_intersection) {
                DLOG(WARNING) << "No intersection between bucket " << b
                              << " and " << slot.parent_idx;
            }
            slot.mirror_cnt = new_cnt;
            ++slot.partitions_inside;
        }
        old_to_new[buckets[b].old_id] = slot.final_id;
    }

    return old_to_new;
}

MergeResult BucketMerger::merge(std::vector<MergeBucketInfo> &buckets,
                                bid_t num_partitions,
                                int32_t k,
                                bool use_fast_merge)
{
    const size_t total_buckets = static_cast<size_t>(num_partitions) * static_cast<size_t>(k);
    CHECK_EQ(buckets.size(), total_buckets);

    for (size_t b = 0; b < total_buckets; ++b) {
        buckets[b].replicas = buckets[b].is_mirror.popcount();
        buckets[b].is_chosen = false;
        buckets[b].final_id = kInvalidBid;
    }

    std::sort(buckets.begin(), buckets.end(),
              [](const MergeBucketInfo &l, const MergeBucketInfo &r) {
                  return l.replicas > r.replicas;
              });

    MergeResult result;
    if (use_fast_merge) {
        result.old_to_new = fast_merge(buckets, num_partitions, k);
    } else {
        result.old_to_new = precise_merge(buckets, num_partitions, k);
    }

    for (size_t b = 0; b < total_buckets; ++b) {
        DLOG(INFO) << "Bucket_info " << static_cast<uint32_t>(buckets[b].old_id)
                   << " replicas: " << buckets[b].replicas
                   << " occupied: " << buckets[b].occupied
                   << " is_chosen: " << buckets[b].is_chosen;
    }

    result.buckets.resize(num_partitions);
    for (auto &info : buckets) {
        if (info.is_chosen) {
            CHECK_LT(info.final_id, num_partitions);
            bid_t fid = info.final_id;
            info.old_id = fid;
            result.buckets[fid] = std::move(info);
        }
    }

    return result;
}
