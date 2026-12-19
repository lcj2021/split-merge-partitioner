#ifndef CONFIG_HPP
#define CONFIG_HPP

#include "common.hpp"

struct PartitionConfig {
    std::string filename;
    std::string filetype = "edgelist";
    std::string method = "hep";
    std::string write_mode = "none";

    int32_t p = 32;
    int32_t k = 1;
    bool fast_merge = false;
    bool write_low_degree_edgelist = false;
    bool extended_metrics = false;
    double hdf = 100.0;
    double lambda = 1.1;

    // Set to true when this partitioner is invoked internally as the split phase of FSM
    bool called_by_fsm = false;

    bool is_fsm_method() const
    {
        return method == "fsm" || method.rfind("fsm_", 0) == 0;
    }

    bool is_v2e_method() const
    {
        return method.rfind("v2e_", 0) == 0;
    }

    std::string split_method() const
    {
        if (method == "fsm") {
            return "ne";
        }
        if (method.rfind("fsm_", 0) == 0 || method.rfind("v2e_", 0) == 0) {
            return method.substr(4);
        }
        return method;
    }

    PartitionConfig for_fsm_split(const std::string &sub_method) const
    {
        PartitionConfig sub = *this;
        sub.method = sub_method;
        sub.p = p * k;
        sub.k = 1;
        sub.write_mode = "none";
        sub.extended_metrics = false;
        sub.called_by_fsm = true;
        return sub;
    }

    void validate() const
    {
        CHECK(!filename.empty()) << "Input graph path (-filename) must not be empty";
        CHECK(filetype == "edgelist" || filetype == "adjlist")
            << "Unsupported -filetype: '" << filetype
            << "' (expected 'edgelist' or 'adjlist')";
        CHECK(write_mode == "none" || write_mode == "onefile" || write_mode == "multifile")
            << "Unsupported -write mode: '" << write_mode
            << "' (expected 'none', 'onefile', or 'multifile')";
        CHECK_GT(p, 0) << "Number of partitions (-p) must be positive";
        CHECK_GE(k, 1) << "Split factor (-k) must be >= 1";

        if (method == "v2e") {
            LOG(FATAL) << "Invalid -method 'v2e': expected 'v2e_<method>' "
                       << "(e.g. v2e_metis, v2e_fennel, v2e_bpart)";
        }

        const int64_t total_buckets = static_cast<int64_t>(p) * static_cast<int64_t>(k);
        CHECK_LT(total_buckets, static_cast<int64_t>(kInvalidBid))
            << "Total partition count p * k = " << total_buckets
            << " exceeds bid_t capacity (" << static_cast<uint64_t>(kInvalidBid) - 1
            << "). Rebuild with -DFSM_COMPACT_BID=OFF to use uint16_t.";
    }
};

#endif
