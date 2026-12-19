#ifndef PARTITIONER_HPP
#define PARTITIONER_HPP

#include <functional>
#include <memory>
#include <utility>

#include "config.hpp"
#include "csr_graph.hpp"
#include "dense_bitset.hpp"
#include "part_writer.hpp"
#include "stats.hpp"
#include "util.hpp"

class PartitionerBase
{
public:
    PartitionConfig config;
    Timer total_time;
    Timer partition_time;
    vid_t num_vertices = 0;
    eid_t num_edges = 0;
    bid_t num_partitions = 0;

    explicit PartitionerBase(PartitionConfig cfg) : config(std::move(cfg)) {}
    virtual ~PartitionerBase() = default;

    virtual void split() = 0;
    virtual void calculate_stats() = 0;

protected:
    std::ifstream open_binary_graph();
    void load_degrees(std::vector<vid_t> &degrees) const;
    void load_edges(std::ifstream &fin, std::vector<edge_t> &edges) const;
    void load_edges(std::vector<edge_t> &edges) const;
};

class EdgePartitioner : public PartitionerBase
{
public:
    std::vector<eid_t> occupied;
    std::vector<dense_bitset> is_boundarys;
    std::vector<edge_t> edges;
    std::vector<vid_t> degrees;
    std::vector<bid_t> edgelist2bucket;

    explicit EdgePartitioner(PartitionConfig cfg) : PartitionerBase(std::move(cfg)) {}
    ~EdgePartitioner() override = default;

    void calculate_stats() override;

    /// Iterates every assigned edge, allowing FsmPartitioner to remap, verify,
    /// and write edges uniformly regardless of the split-phase algorithm.
    virtual eid_t for_each_assigned_edge(
        const std::function<void(bid_t &, vid_t, vid_t)> &handler);

    /// Optional hook to release temporary structures (e.g. adjacency lists / heaps)
    /// once split() finishes, reducing peak memory during FSM merge.
    virtual void release_working_memory() {}

protected:
    std::unique_ptr<EdgepartWriterBase<vid_t, bid_t>> writer;

    std::ifstream init_edge_partitioner(bool load_deg = true,
                                        bool alloc_edgelist2bucket = true);
};

class VertexPartitioner : public PartitionerBase
{
public:
    std::vector<eid_t> occupied;
    std::vector<dense_bitset> is_boundarys;
    std::vector<vid_t> degrees;
    std::vector<bid_t> vertex2bucket;
    CsrGraph<AdjEntry> graph;

    explicit VertexPartitioner(PartitionConfig cfg)
        : PartitionerBase(std::move(cfg)),
          writer(config, config.write_mode != "none")
    {
    }
    ~VertexPartitioner() override = default;

    void calculate_stats() override;

protected:
    VertexpartWriter<vid_t, bid_t> writer;

    void init_vertex_partitioner();
    std::pair<vid_t, vid_t> overlap_partition_vertex(vid_t vid, size_t bucket_id) const;
};

#endif
