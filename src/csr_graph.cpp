#include <type_traits>

#include "csr_graph.hpp"
#include "util.hpp"

template <typename TAdj>
void CsrGraph<TAdj>::stream_build(std::ifstream &fin,
                                  eid_t total_edges,
                                  const std::vector<vid_t> &degrees)
{
    LOG(INFO) << "builder starts...";
    this->num_edges = total_edges;
    this->num_vertices = static_cast<vid_t>(degrees.size());
    if (num_vertices == 0) {
        return;
    }
    vdata.resize(num_vertices);

    const double average_degree = total_edges * 2.0 / num_vertices;
    LOG(INFO) << "Average degree: " << average_degree;

    // Pass 1: count outgoing degree of each vertex to place in-neighbors after out-neighbors.
    std::vector<vid_t> offsets(num_vertices, 0);
    stream_binary_edges(fin, total_edges, true, [&](eid_t /*eid*/, vid_t u, vid_t /*v*/) {
        ++offsets[u];
    });

    // Prefix sum for CSR index array.
    std::vector<eid_t> index(num_vertices, 0);
    for (vid_t v = 1; v < num_vertices; ++v) {
        index[v] = index[v - 1] + degrees[v - 1];
    }
    const eid_t neighbors_len = index[num_vertices - 1] + degrees[num_vertices - 1];

    if (neighbors_len > 0) {
        TAdj *new_buf = static_cast<TAdj *>(
            std::realloc(neighbors, sizeof(TAdj) * neighbors_len));
        CHECK(new_buf != nullptr) << "allocation failed!";
        neighbors = new_buf;

        LOG(INFO) << sizeof(TAdj) << " bytes needed per adj entry";
        LOG(INFO) << (sizeof(TAdj) * neighbors_len / 1024.0 / 1024.0 / 1024.0)
                  << " G bytes needed for neighbors";

        if constexpr (std::is_same_v<TAdj, AdjEntryWithBid>) {
            #pragma omp parallel for
            for (eid_t i = 0; i < neighbors_len; ++i) {
                neighbors[i].bid = kInvalidBid;
            }
        }
    }

    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        vdata[vid] = CsrAdjList<TAdj>(neighbors ? neighbors + index[vid] : nullptr);
    }

    // Pass 2: populate CSR column array.
    stream_binary_edges(fin, total_edges, true, [&](eid_t /*eid*/, vid_t u, vid_t v) {
        vdata[u].push_back_out(TAdj(v));
        vdata[v].push_back_in(TAdj(u), offsets[v]);
    });
}

template <typename TAdj>
eid_t CsrGraph<TAdj>::stream_build_filtered(std::ifstream &fin,
                                            eid_t total_edges,
                                            dense_bitset &is_high_degree,
                                            dense_bitset &has_high_degree_neighbor,
                                            std::vector<vid_t> &degrees,
                                            bool write_low_degree_edgelist)
{
    LOG(INFO) << "builder starts...";
    this->num_edges = total_edges;
    this->num_h2h_edges = 0;
    if (num_vertices == 0) {
        return 0;
    }

    const double average_degree = total_edges * 2.0 / num_vertices;
    high_degree_threshold = static_cast<vid_t>(average_degree * high_degree_factor);

    LOG(INFO) << "Average degree: " << average_degree;
    LOG(INFO) << "High degree threshold: " << high_degree_threshold;

    // Pass 1: compute total degrees and outgoing degree offsets.
    std::vector<vid_t> offsets(num_vertices, 0);
    stream_binary_edges(fin, total_edges, true, [&](eid_t /*eid*/, vid_t u, vid_t v) {
        ++degrees[u];
        ++degrees[v];
        ++offsets[u];
    });

    // Build CSR index array, skipping high-degree vertices.
    vid_t h_count = 0;
    if (degrees[0] > high_degree_threshold) {
        is_high_degree.set_bit_unsync(0);
        ++h_count;
    }

    std::vector<eid_t> index(num_vertices, 0);
    for (vid_t v = 1; v < num_vertices; ++v) {
        if (degrees[v - 1] <= high_degree_threshold) {
            index[v] = index[v - 1] + degrees[v - 1];
        } else {
            index[v] = index[v - 1];
        }

        if (degrees[v] > high_degree_threshold) {
            is_high_degree.set_bit_unsync(v);
            ++h_count;
        }
    }

    const eid_t last_deg =
        degrees[num_vertices - 1] <= high_degree_threshold ? degrees[num_vertices - 1] : 0;
    const eid_t neighbors_len = index[num_vertices - 1] + last_deg;
    LOG(INFO) << "neighbors_len: " << neighbors_len;

    if (neighbors_len > 0) {
        TAdj *new_buf = static_cast<TAdj *>(
            std::realloc(neighbors, sizeof(TAdj) * neighbors_len));
        CHECK(new_buf != nullptr) << "allocation failed!";
        neighbors = new_buf;

        LOG(INFO) << sizeof(TAdj) << " bytes needed per adj entry";
        LOG(INFO) << (sizeof(TAdj) * neighbors_len / 1024.0 / 1024.0 / 1024.0)
                  << " G bytes needed for neighbors";

        if constexpr (std::is_same_v<TAdj, AdjEntryWithBid>) {
            #pragma omp parallel for
            for (eid_t i = 0; i < neighbors_len; ++i) {
                neighbors[i].bid = kInvalidBid;
            }
        }
    }

    #pragma omp parallel for
    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        vdata[vid] = CsrAdjList<TAdj>(neighbors ? neighbors + index[vid] : nullptr);
    }

    LOG(INFO) << "Number of vertices with high degree: " << h_count;
    h2h_file.seekp(0, std::ios::beg);

    std::streampos pos_low(0);
    if (write_low_degree_edgelist) {
        low_degree_file.seekp(pos_low);
        low_degree_file.write(reinterpret_cast<const char *>(&num_vertices), sizeof(num_vertices));
        low_degree_file.write(reinterpret_cast<const char *>(&total_edges), sizeof(total_edges));
    }

    // Pass 2: build column array and spill h2h edges to external file.
    eid_t savings = 0;
    stream_binary_edges(fin, total_edges, true, [&](eid_t /*eid*/, vid_t u, vid_t v) {
        bool low_degree = false;
        if (degrees[u] <= high_degree_threshold) {
            vdata[u].push_back_out(TAdj(v));
            low_degree = true;
        } else {
            has_high_degree_neighbor.set_bit_unsync(v);
            ++savings;
        }

        if (degrees[v] <= high_degree_threshold) {
            vdata[v].push_back_in(TAdj(u), offsets[v]);
            low_degree = true;
        } else {
            has_high_degree_neighbor.set_bit_unsync(u);
            ++savings;
            if (degrees[u] > high_degree_threshold) {
                edge_t edge(u, v);
                h2h_file.write(reinterpret_cast<const char *>(&edge), sizeof(edge_t));
                ++num_h2h_edges;
            }
        }

        if (write_low_degree_edgelist && low_degree) {
            edge_t edge(u, v);
            low_degree_file.write(reinterpret_cast<const char *>(&edge), sizeof(edge_t));
        }
    });

    LOG(INFO) << "Edges to a high-degree vertex: " << savings;
    LOG(INFO) << "Edges between two high-degree vertices: " << num_h2h_edges;

    if (write_low_degree_edgelist) {
        const eid_t num_low_edges = total_edges - num_h2h_edges;
        low_degree_file.seekp(pos_low);
        low_degree_file.write(reinterpret_cast<const char *>(&num_vertices), sizeof(num_vertices));
        low_degree_file.write(reinterpret_cast<const char *>(&num_low_edges), sizeof(num_low_edges));
    }

    return num_h2h_edges;
}

template class CsrAdjList<AdjEntry>;
template class CsrAdjList<AdjEntryWithBid>;
template class CsrGraph<AdjEntry>;
template class CsrGraph<AdjEntryWithBid>;
