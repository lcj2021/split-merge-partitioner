#ifndef NE_GRAPH_HPP
#define NE_GRAPH_HPP

#include <cstdlib>
#include <utility>

#include "common.hpp"

struct uint40_t {
    uint64_t v : 40;
} __attribute__((packed));

class adjlist_t
{
private:
    uint40_t *adj = nullptr;
    vid_t len = 0;

public:
    adjlist_t() = default;
    explicit adjlist_t(uint40_t *adj, vid_t len = 0) : adj(adj), len(len) {}

    uint40_t *begin() { return adj; }
    uint40_t *end() { return adj + len; }
    const uint40_t *begin() const { return adj; }
    const uint40_t *end() const { return adj + len; }

    void increment() { ++len; }
    void push_back(size_t data) { adj[len++].v = data; }
    size_t size() const { return len; }
    uint40_t &operator[](size_t idx) { return adj[idx]; }
    const uint40_t &operator[](size_t idx) const { return adj[idx]; }
    uint40_t &back() { return adj[len - 1]; }
    const uint40_t &back() const { return adj[len - 1]; }
    void pop_back() { --len; }
    void clear() { len = 0; }
};

class graph_t
{
private:
    vid_t num_vertices = 0;
    size_t nedges = 0;
    uint40_t *neighbors = nullptr;
    std::vector<adjlist_t> vdata;

    void build_impl(const std::vector<edge_t> &edges, bool reverse);

public:
    graph_t() = default;

    graph_t(const graph_t &) = delete;
    graph_t &operator=(const graph_t &) = delete;

    graph_t(graph_t &&other) noexcept
        : num_vertices(std::exchange(other.num_vertices, 0)),
          nedges(std::exchange(other.nedges, 0)),
          neighbors(std::exchange(other.neighbors, nullptr)),
          vdata(std::move(other.vdata))
    {
    }

    graph_t &operator=(graph_t &&other) noexcept
    {
        if (this != &other) {
            std::free(neighbors);
            num_vertices = std::exchange(other.num_vertices, 0);
            nedges = std::exchange(other.nedges, 0);
            neighbors = std::exchange(other.neighbors, nullptr);
            vdata = std::move(other.vdata);
        }
        return *this;
    }

    ~graph_t()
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
        nedges = 0;
        vdata.clear();
        vdata.shrink_to_fit();
    }

    size_t num_edges() const { return nedges; }

    void build(const std::vector<edge_t> &edges);
    void build_reverse(const std::vector<edge_t> &edges);

    adjlist_t &operator[](size_t idx) { return vdata[idx]; }
    const adjlist_t &operator[](size_t idx) const { return vdata[idx]; }
};

#endif
