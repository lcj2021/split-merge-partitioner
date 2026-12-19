#ifndef UTIL_HPP
#define UTIL_HPP

#include <algorithm>
#include <utility>

#include "common.hpp"
#include "config.hpp"

inline std::string h2hedgelist_name(const std::string &basefilename)
{
    return basefilename + ".h2h_edgelist";
}

inline std::string lowedgelist_name(const std::string &basefilename)
{
    return basefilename + ".low_edgelist";
}

inline std::string binedgelist_name(const std::string &basefilename)
{
    return basefilename + ".binedgelist";
}

inline std::string degree_name(const std::string &basefilename)
{
    return basefilename + ".degree";
}

inline std::string edge_partitioned_name(const PartitionConfig &cfg)
{
    std::string ret = cfg.filename + ".edgepart.";
    if (cfg.is_fsm_method()) {
        std::string sm = cfg.split_method();
        if (cfg.k == 1) {
            ret += sm;
            if (sm == "hep") {
                ret += "_hdf_" + std::to_string(static_cast<int>(cfg.hdf));
            }
        } else {
            ret += "fsm_" + sm + "_k_" + std::to_string(cfg.k);
        }
    } else if (cfg.method == "hep") {
        ret += "hep_hdf_" + std::to_string(static_cast<int>(cfg.hdf));
    } else if (cfg.is_v2e_method()) {
        std::string sm = cfg.split_method();
        if (cfg.k == 1) {
            ret += sm;
        } else {
            ret += "fsm_" + sm + "_k_" + std::to_string(cfg.k);
        }
    } else {
        ret += cfg.method;
    }
    ret += "." + std::to_string(cfg.p);
    return ret;
}

inline std::string edge_partitioned_name(const std::string &basefilename)
{
    PartitionConfig cfg;
    cfg.filename = basefilename;
    cfg.method = FLAGS_method;
    cfg.p = FLAGS_p;
    cfg.k = FLAGS_k;
    cfg.hdf = FLAGS_hdf;
    return edge_partitioned_name(cfg);
}

inline std::string vertex_partitioned_name(const std::string &basefilename,
                                           const std::string &method,
                                           int32_t num_parts)
{
    return basefilename + ".vertexpart." + method + "." + std::to_string(num_parts);
}

inline std::string vertex_partitioned_name(const PartitionConfig &cfg)
{
    return vertex_partitioned_name(cfg.filename, cfg.method, cfg.p);
}

inline std::string vertex_partitioned_name(const std::string &basefilename)
{
    return vertex_partitioned_name(basefilename, FLAGS_method, FLAGS_p);
}

inline bool is_exists(const std::string &name)
{
    struct stat buffer;
    return (stat(name.c_str(), &buffer) == 0);
}

class Timer
{
private:
    std::chrono::steady_clock::time_point t1_, t2_;
    double total_ = 0.0;

public:
    Timer() = default;
    void reset() { total_ = 0.0; }
    void start() { t1_ = std::chrono::steady_clock::now(); }
    void stop()
    {
        t2_ = std::chrono::steady_clock::now();
        std::chrono::duration<double> diff = t2_ - t1_;
        total_ += diff.count();
    }
    double get_time() const { return total_; }
};

template <typename T>
double jains_fairness(const std::vector<T> &values)
{
    if (values.empty()) {
        return 0.0;
    }
    double sum = 0.0;
    double sq_sum = 0.0;
    for (const auto &x : values) {
        double v = static_cast<double>(x);
        sum += v;
        sq_sum += v * v;
    }
    double denom = sq_sum * static_cast<double>(values.size());
    return denom > 0.0 ? (sum * sum) / denom : 0.0;
}

template <typename EdgeHandler>
eid_t stream_binary_edges(std::ifstream &fin,
                          eid_t num_edges,
                          bool has_header,
                          EdgeHandler &&handler,
                          eid_t chunk_size = 100000)
{
    CHECK(fin.is_open()) << "Binary edge file stream is not open";
    fin.clear();
    const std::streamoff start_offset =
        has_header ? static_cast<std::streamoff>(sizeof(vid_t) + sizeof(eid_t)) : 0;
    fin.seekg(start_offset, std::ios::beg);

    if (num_edges == 0) {
        return 0;
    }

    eid_t batch = std::min(num_edges, chunk_size);
    std::vector<edge_t> stream_edges(batch);
    eid_t remaining = num_edges;
    eid_t eid = 0;

    while (remaining > 0) {
        eid_t to_read = std::min(remaining, batch);
        fin.read(reinterpret_cast<char *>(stream_edges.data()),
                 static_cast<std::streamsize>(sizeof(edge_t) * to_read));
        CHECK(fin.good() || fin.eof())
            << "Failed reading binary edge chunk at edge " << eid;
        for (eid_t i = 0; i < to_read; ++i, ++eid) {
            handler(eid, stream_edges[i].first, stream_edges[i].second);
        }
        remaining -= to_read;
    }
    return eid;
}

template <typename EdgeHandler>
eid_t stream_binary_edges(const std::string &path,
                          eid_t num_edges,
                          bool has_header,
                          EdgeHandler &&handler,
                          eid_t chunk_size = 100000)
{
    std::ifstream fin(path, std::ios::binary);
    CHECK(fin.is_open()) << "Could not open binary edge file: " << path;
    return stream_binary_edges(fin, num_edges, has_header,
                               std::forward<EdgeHandler>(handler), chunk_size);
}

#endif
