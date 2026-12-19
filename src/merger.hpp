#ifndef MERGER_HPP
#define MERGER_HPP

#include <vector>

#include "common.hpp"
#include "dense_bitset.hpp"

struct MergeBucketInfo {
    dense_bitset is_mirror;
    eid_t occupied = 0;
    bid_t old_id = 0;
    bid_t final_id = kInvalidBid;
    size_t replicas = 0;
    bool is_chosen = false;

    MergeBucketInfo() = default;
    explicit MergeBucketInfo(size_t bitset_size, bid_t id = 0)
        : is_mirror(bitset_size), old_id(id) {}
};

struct MergeResult {
    std::vector<bid_t> old_to_new;        // indexed by old bucket id [0, p * k)
    std::vector<MergeBucketInfo> buckets; // size = p, indexed by final bucket id [0, p)
};

class BucketMerger
{
private:
    static size_t merge_bucket(std::vector<MergeBucketInfo> &buckets,
                               size_t dst,
                               size_t src,
                               bool &has_intersection);

    static std::vector<bid_t> fast_merge(std::vector<MergeBucketInfo> &buckets,
                                         bid_t num_partitions,
                                         int32_t k);

    static std::vector<bid_t> precise_merge(std::vector<MergeBucketInfo> &buckets,
                                            bid_t num_partitions,
                                            int32_t k);

public:
    static MergeResult merge(std::vector<MergeBucketInfo> &buckets,
                             bid_t num_partitions,
                             int32_t k,
                             bool use_fast_merge);
};

#endif
