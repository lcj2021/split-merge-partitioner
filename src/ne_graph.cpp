#include "ne_graph.hpp"

void graph_t::build_impl(const std::vector<edge_t> &edges, bool reverse)
{
    if (num_vertices == 0 || edges.empty()) {
        nedges = 0;
        for (auto &adj : vdata) {
            adj = adjlist_t();
        }
        return;
    }

    if (edges.size() > nedges) {
        uint40_t *new_buf = static_cast<uint40_t *>(
            std::realloc(neighbors, sizeof(uint40_t) * edges.size()));
        CHECK(new_buf != nullptr) << "allocation failed";
        neighbors = new_buf;
    }
    nedges = edges.size();

    std::vector<size_t> count(num_vertices, 0);
    for (size_t i = 0; i < nedges; ++i) {
        if (edges[i].valid()) {
            vid_t key = reverse ? edges[i].second : edges[i].first;
            ++count[key];
        }
    }

    vdata[0] = adjlist_t(neighbors);
    for (vid_t v = 1; v < num_vertices; ++v) {
        count[v] += count[v - 1];
        vdata[v] = adjlist_t(neighbors + count[v - 1]);
    }

    for (size_t i = 0; i < nedges; ++i) {
        if (edges[i].valid()) {
            vid_t key = reverse ? edges[i].second : edges[i].first;
            vdata[key].push_back(i);
        }
    }
}

void graph_t::build(const std::vector<edge_t> &edges)
{
    build_impl(edges, false);
}

void graph_t::build_reverse(const std::vector<edge_t> &edges)
{
    build_impl(edges, true);
}
