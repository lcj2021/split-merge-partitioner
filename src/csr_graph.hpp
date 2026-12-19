#ifndef CSR_GRAPH_HPP
#define CSR_GRAPH_HPP

#include <cstdlib>
#include <utility>

#include "common.hpp"
#include "dense_bitset.hpp"

struct AdjEntryWithBid {
    vid_t vid;
    bid_t bid;

    AdjEntryWithBid() : vid(0), bid(kInvalidBid) {}
    AdjEntryWithBid(vid_t vid, bid_t bid) : vid(vid), bid(bid) {}
    explicit AdjEntryWithBid(vid_t vid) : vid(vid), bid(kInvalidBid) {}
} __attribute__((packed));

struct AdjEntry {
    vid_t vid;

    AdjEntry() : vid(0) {}
    explicit AdjEntry(vid_t vid) : vid(vid) {}
};

/// Entry in the CSR index array, preserving directed out/in neighbor partition.
template <typename TAdj>
class CsrAdjList
{
public:
    TAdj *adj = nullptr;
    vid_t len_out = 0;
    vid_t len_in = 0;

    CsrAdjList() = default;
    explicit CsrAdjList(TAdj *adj) : adj(adj), len_out(0), len_in(0) {}

    TAdj *begin() { return adj; }
    TAdj *end() { return adj + len_out + len_in; }
    const TAdj *begin() const { return adj; }
    const TAdj *end() const { return adj + len_out + len_in; }

    TAdj &operator[](vid_t idx) { return adj[idx]; }
    const TAdj &operator[](vid_t idx) const { return adj[idx]; }

    vid_t size() const { return len_out + len_in; }
    vid_t size_out() const { return len_out; }
    vid_t size_in() const { return len_in; }

    void push_back_out(TAdj data)
    {
        adj[len_out++] = data;
    }

    void push_back_in(TAdj data, vid_t offset)
    {
        // Incoming neighbors are stored after the outgoing neighbors.
        adj[len_in++ + offset] = data;
    }

    void erase_out(vid_t to_erase_pos)
    {
        std::swap(adj[to_erase_pos], adj[size_out() - 1]);
        std::swap(adj[size_out() - 1], adj[size() - 1]);
        pop_back_out();
    }

    void erase_in(vid_t to_erase_pos)
    {
        std::swap(adj[to_erase_pos], adj[size() - 1]);
        pop_back_in();
    }

    void pop_back_out() { --len_out; }
    void pop_back_in() { --len_in; }
};

/// In-memory CSR graph supporting both full graphs (Fennel/BPart)
/// and high-degree-filtered graphs (HEP/FSM-HEP).
template <typename TAdj>
class CsrGraph
{
public:
    vid_t num_vertices = 0;
    eid_t num_edges = 0;
    TAdj *neighbors = nullptr;
    std::vector<CsrAdjList<TAdj>> vdata;

    // HEP high-degree filtering metadata
    double high_degree_factor = 0.0;
    vid_t high_degree_threshold = 0;
    std::fstream h2h_file;
    std::fstream low_degree_file;
    eid_t num_h2h_edges = 0;

    CsrGraph() = default;

    CsrGraph(const CsrGraph &) = delete;
    CsrGraph &operator=(const CsrGraph &) = delete;

    CsrGraph(CsrGraph &&other) noexcept
        : num_vertices(std::exchange(other.num_vertices, 0)),
          num_edges(std::exchange(other.num_edges, 0)),
          neighbors(std::exchange(other.neighbors, nullptr)),
          vdata(std::move(other.vdata)),
          high_degree_factor(std::exchange(other.high_degree_factor, 0.0)),
          high_degree_threshold(std::exchange(other.high_degree_threshold, 0)),
          h2h_file(std::move(other.h2h_file)),
          low_degree_file(std::move(other.low_degree_file)),
          num_h2h_edges(std::exchange(other.num_h2h_edges, 0))
    {
    }

    CsrGraph &operator=(CsrGraph &&other) noexcept
    {
        if (this != &other) {
            std::free(neighbors);
            num_vertices = std::exchange(other.num_vertices, 0);
            num_edges = std::exchange(other.num_edges, 0);
            neighbors = std::exchange(other.neighbors, nullptr);
            vdata = std::move(other.vdata);
            high_degree_factor = std::exchange(other.high_degree_factor, 0.0);
            high_degree_threshold = std::exchange(other.high_degree_threshold, 0);
            h2h_file = std::move(other.h2h_file);
            low_degree_file = std::move(other.low_degree_file);
            num_h2h_edges = std::exchange(other.num_h2h_edges, 0);
        }
        return *this;
    }

    ~CsrGraph()
    {
        std::free(neighbors);
    }

    void resize(vid_t n)
    {
        num_vertices = n;
        vdata.resize(num_vertices);
    }

    void clear()
    {
        std::free(neighbors);
        neighbors = nullptr;
        num_vertices = 0;
        num_edges = 0;
        vdata.clear();
        vdata.shrink_to_fit();
    }

    /// Build full CSR graph from binary edgelist using precomputed degrees.
    void stream_build(std::ifstream &fin,
                      eid_t total_edges,
                      const std::vector<vid_t> &degrees);

    /// Build high-degree-filtered CSR graph for HEP, writing h2h edges to h2h_file.
    eid_t stream_build_filtered(std::ifstream &fin,
                                eid_t total_edges,
                                dense_bitset &is_high_degree,
                                dense_bitset &has_high_degree_neighbor,
                                std::vector<vid_t> &degrees,
                                bool write_low_degree_edgelist);

    CsrAdjList<TAdj> &operator[](vid_t idx) { return vdata[idx]; }
    const CsrAdjList<TAdj> &operator[](vid_t idx) const { return vdata[idx]; }
};

#endif
