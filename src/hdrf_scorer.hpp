#ifndef HDRF_SCORER_HPP
#define HDRF_SCORER_HPP

#include <algorithm>

#include "common.hpp"
#include "dense_bitset.hpp"

/// Shared HDRF scoring and partition size tracking for HdrfPartitioner and HepPartitioner.
class HdrfScorer
{
private:
    double lambda_ = 1.1;
    eid_t capacity_ = 0;
    bid_t num_partitions_ = 0;
    eid_t min_size_ = 0;
    eid_t max_size_ = 0;

public:
    HdrfScorer() = default;

    HdrfScorer(double lambda, eid_t capacity, bid_t num_partitions)
        : lambda_(lambda), capacity_(capacity), num_partitions_(num_partitions)
    {
    }

    void reset(double lambda, eid_t capacity, bid_t num_partitions)
    {
        lambda_ = lambda;
        capacity_ = capacity;
        num_partitions_ = num_partitions;
        min_size_ = 0;
        max_size_ = 0;
    }

    void init_min_max(const std::vector<eid_t> &occupied)
    {
        if (occupied.empty()) {
            min_size_ = 0;
            max_size_ = 0;
            return;
        }
        auto [mn, mx] = std::minmax_element(occupied.begin(), occupied.end());
        min_size_ = *mn;
        max_size_ = *mx;
    }

    double score(vid_t u,
                 vid_t v,
                 bid_t bucket_id,
                 const std::vector<vid_t> &degrees,
                 const std::vector<eid_t> &occupied,
                 const std::vector<dense_bitset> &is_boundarys) const
    {
        if (occupied[bucket_id] >= capacity_) {
            return -1.0;
        }
        const vid_t degree_u = degrees[u];
        const vid_t degree_v = degrees[v];
        const double sum = static_cast<double>(degree_u) + static_cast<double>(degree_v);

        double gu = 0.0;
        double gv = 0.0;
        if (sum > 0.0) {
            if (is_boundarys[bucket_id].get(u)) {
                gu = 1.0 + (1.0 - static_cast<double>(degree_u) / sum);
            }
            if (is_boundarys[bucket_id].get(v)) {
                gv = 1.0 + (1.0 - static_cast<double>(degree_v) / sum);
            }
        }

        const double gap = max_size_ >= occupied[bucket_id]
                               ? static_cast<double>(max_size_ - occupied[bucket_id])
                               : 0.0;
        const double span = max_size_ >= min_size_
                                ? static_cast<double>(max_size_ - min_size_)
                                : 0.0;
        const double bal = gap / (1.0 + span);
        return gu + gv + lambda_ * bal;
    }

    template <typename Rng>
    bid_t best_partition(vid_t u,
                         vid_t v,
                         const std::vector<vid_t> &degrees,
                         const std::vector<eid_t> &occupied,
                         const std::vector<dense_bitset> &is_boundarys,
                         Rng &rng) const
    {
        double best_score = -1.0;
        bid_t best_part = kInvalidBid;
        for (bid_t b = 0; b < num_partitions_; ++b) {
            double s = score(u, v, b, degrees, occupied, is_boundarys);
            if (s > best_score) {
                best_score = s;
                best_part = b;
            }
        }
        if (best_part == kInvalidBid) {
            best_part = static_cast<bid_t>(rng() % num_partitions_);
        }
        return best_part;
    }

    /// Must be called immediately AFTER occupied[bucket] has been incremented by 1.
    void update_after_assign(bid_t bucket, const std::vector<eid_t> &occupied)
    {
        const eid_t cur = occupied[bucket];
        if (cur > max_size_) {
            max_size_ = cur;
        }
        if (cur > 0 && cur - 1 == min_size_) {
            bool any_at_min = false;
            for (bid_t b = 0; b < num_partitions_; ++b) {
                if (occupied[b] == min_size_) {
                    any_at_min = true;
                    break;
                }
            }
            if (!any_at_min) {
                ++min_size_;
            }
        }
    }
};

#endif
