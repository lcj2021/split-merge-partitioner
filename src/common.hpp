#ifndef COMMON_HPP
#define COMMON_HPP

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <sys/stat.h>

#include <gflags/gflags.h>
#define GLOG_USE_GLOG_EXPORT
#include <glog/logging.h>

DECLARE_int32(p);
DECLARE_int32(k);
DECLARE_string(filename);
DECLARE_string(filetype);
DECLARE_string(method);
DECLARE_string(write);

DECLARE_double(hdf);
DECLARE_double(lambda);
DECLARE_bool(write_low_degree_edgelist);
DECLARE_bool(extended_metrics);
DECLARE_bool(hybrid_NE);

using vid_t = uint32_t;
using eid_t = uint64_t;
#ifdef FSM_USE_UINT8_BID
using bid_t = uint8_t;
#else
using bid_t = uint16_t;
#endif

constexpr vid_t kInvalidVid = std::numeric_limits<vid_t>::max();
constexpr bid_t kInvalidBid = std::numeric_limits<bid_t>::max();
constexpr vid_t kEdgeRemovedBit = static_cast<vid_t>(1) << 31;

struct edge_t {
    vid_t first, second;

    edge_t() : first(0), second(0) {}
    edge_t(vid_t first, vid_t second) : first(first), second(second) {}

    bool valid() const { return first < kEdgeRemovedBit; }
    void remove()
    {
        if (first < kEdgeRemovedBit) {
            first += kEdgeRemovedBit;
        }
    }
    void recover()
    {
        if (first >= kEdgeRemovedBit) {
            first -= kEdgeRemovedBit;
        }
    }
    bool operator==(const edge_t &rhs) const
    {
        return first == rhs.first && second == rhs.second;
    }
};

#endif
