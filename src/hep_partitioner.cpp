#include "hep_partitioner.hpp"

template <typename TAdj>
HepPartitioner<TAdj>::HepPartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg)), rd(), gen(rd())
{
    std::ifstream fin = init_edge_partitioner(false, false);

    degrees.assign(num_vertices, 0);
    average_degree = num_vertices > 0 ? static_cast<double>(num_edges) * 2.0 / num_vertices : 0.0;
    capacity = static_cast<eid_t>(static_cast<double>(num_edges) * kBalanceRatio / num_partitions + 1);
    scorer.reset(config.lambda, capacity, num_partitions);

    is_in_a_core = dense_bitset(num_vertices);
    is_high_degree = dense_bitset(num_vertices);
    has_high_degree_neighbor = dense_bitset(num_vertices);

    Timer read_timer;
    read_timer.start();
    LOG(INFO) << "loading and constructing...";

    load_in_memory(fin);
    capacity_in_memory = static_cast<eid_t>(
        (static_cast<double>(num_edges) - static_cast<double>(num_h2h_edges))
            * kBalanceRatio / num_partitions + 1);

    if constexpr (std::is_same_v<TAdj, AdjEntryWithBid>) {
        edgelist2bucket.assign(num_h2h_edges, kInvalidBid);
    }

    read_timer.stop();
    LOG(INFO) << "time used for graph input and construction: " << read_timer.get_time();
}

template <typename TAdj>
void HepPartitioner<TAdj>::load_in_memory(std::ifstream &fin)
{
    mem_graph.high_degree_factor = config.hdf;
    mem_graph.h2h_file.open(h2hedgelist_name(config.filename),
                            std::ios_base::binary | std::ios_base::out | std::ios_base::trunc);
    CHECK(mem_graph.h2h_file.is_open())
        << "Could not open h2h edgelist file: " << h2hedgelist_name(config.filename);

    if (config.write_low_degree_edgelist) {
        mem_graph.low_degree_file.open(lowedgelist_name(config.filename),
                                       std::ios_base::binary | std::ios_base::out | std::ios_base::trunc);
        CHECK(mem_graph.low_degree_file.is_open())
            << "Could not open low-degree edgelist file: " << lowedgelist_name(config.filename);
    }

    mem_graph.resize(num_vertices);
    num_h2h_edges = mem_graph.stream_build_filtered(
        fin, num_edges, is_high_degree, has_high_degree_neighbor,
        degrees, config.write_low_degree_edgelist);

    mem_graph.h2h_file.close();
    if (config.write_low_degree_edgelist) {
        mem_graph.low_degree_file.close();
    }
}

template <typename TAdj>
void HepPartitioner<TAdj>::in_memory_add_boundary(vid_t vid)
{
    bool bucket_full = false;
    bool bucket_full_at_start = false;
    auto &is_core = is_in_a_core;
    auto &is_boundary = is_boundarys[bucket];

    if (is_boundary.get(vid)) {
        return;
    }
    is_boundary.set_bit_unsync(vid);

    if (is_high_degree.get(vid)) {
        is_in_a_core.set_bit_unsync(vid);
        return;
    }

    const bool vid_is_in_core = is_core.get(vid);
    const vid_t deg = mem_graph[vid].size();
    if (!vid_is_in_core) {
        min_heap.insert(deg, vid);
    }

    auto &neighbors = mem_graph[vid].adj;
    for (vid_t count = 0; count < deg; ++count) {
        if (occupied[bucket] >= capacity) {
            bucket_full = true;
        }
        if (count == 0 && bucket_full) {
            bucket_full_at_start = true;
        }

        TAdj &u = neighbors[count];
        if (is_high_degree.get(u.vid) || is_core.get(u.vid)) {
            if (!bucket_full) {
                assign_edge(bucket, vid, u);
                if (!vid_is_in_core) {
                    min_heap.decrease_or_insert(vid, 1, deg);
                }
            } else {
                assign_edge(static_cast<bid_t>(bucket + 1), vid, u);
            }
        } else if (is_boundary.get(u.vid)) {
            if (!bucket_full) {
                assign_edge(bucket, vid, u);
                min_heap.decrease_or_insert(u.vid, 1, mem_graph[u.vid].size());
                if (!vid_is_in_core) {
                    min_heap.decrease_or_insert(vid, 1, deg);
                }
            } else {
                assign_edge(static_cast<bid_t>(bucket + 1), vid, u);
            }
        }
    }

    if (bucket_full_at_start) {
        vid_id_not_in_boundary.emplace_back(vid);
    }
}

template <typename TAdj>
void HepPartitioner<TAdj>::in_memory_occupy_vertex(vid_t vid, vid_t d)
{
    CHECK(!is_in_a_core.get(vid)) << "add " << vid << " to core again";
    is_in_a_core.set_bit_unsync(vid);
    if (d == 0) {
        return;
    }

    in_memory_add_boundary(vid);
    for (vid_t i = 0; i < mem_graph[vid].size(); ++i) {
        in_memory_add_boundary(mem_graph[vid].adj[i].vid);
    }
}

template <typename TAdj>
bool HepPartitioner<TAdj>::in_memory_get_free_vertex(vid_t &vid)
{
    vid = search_index_free_vertex;
    while (vid < num_vertices && (mem_graph[vid].size() == 0 || is_in_a_core.get(vid))) {
        ++vid;
    }
    search_index_free_vertex = vid;
    return vid != num_vertices;
}

template <typename TAdj>
void HepPartitioner<TAdj>::in_memory_clean_up_neighbors(
    vid_t vid, dense_bitset &is_core, dense_bitset &is_boundary)
{
    CsrAdjList<TAdj> &neighbors = mem_graph[vid];
    const vid_t num_neigh_out = neighbors.size_out();
    const vid_t num_neigh_size = neighbors.size();
    vid_t i = 0;
    vid_t j = 0;

    for (; j < num_neigh_out; ++j) {
        vid_t u = neighbors.adj[i].vid;
        if (is_core.get(u) || is_boundary.get(u) || is_high_degree.get(u)) {
            ++num_invalidated_edges;
            neighbors.erase_out(i);
        } else {
            ++i;
        }
    }

    for (; j < num_neigh_size; ++j) {
        vid_t u = neighbors.adj[i].vid;
        if (is_core.get(u) || is_boundary.get(u) || is_high_degree.get(u)) {
            ++num_invalidated_edges;
            neighbors.erase_in(i);
        } else {
            ++i;
        }
    }
}

template <typename TAdj>
void HepPartitioner<TAdj>::partition_in_memory()
{
    bool expansion_finished = false;

    for (bucket = 0; bucket < num_partitions - 1; ++bucket) {
        LOG(INFO) << static_cast<uint32_t>(bucket) << ", ";

        while (occupied[bucket] < capacity_in_memory) {
            vid_t d = 0, vid = 0;
            if (!min_heap.get_min(d, vid)) {
                if (!in_memory_get_free_vertex(vid)) {
                    LOG(INFO) << "partition " << static_cast<uint32_t>(bucket)
                              << " stop: no free vertices";
                    expansion_finished = true;
                    break;
                }
                d = mem_graph[vid].size();
            } else {
                min_heap.remove(vid);
            }
            in_memory_occupy_vertex(vid, d);
        }

        // Clean up adjacency lists of vertices remaining in S (zero-copy heap scan)
        auto &is_core = is_in_a_core;
        auto &is_boundary = is_boundarys[bucket];
        const auto *heap_entries = min_heap.data();
        const vid_t heap_size = min_heap.size();
        for (vid_t idx = 0; idx < heap_size; ++idx) {
            in_memory_clean_up_neighbors(heap_entries[idx].second, is_core, is_boundary);
        }
        min_heap.clear();

        for (vid_t vid : vid_id_not_in_boundary) {
            is_boundary.set_unsync(vid, false);
        }
        vid_id_not_in_boundary.clear();

        if (expansion_finished) {
            break;
        }
    }

    in_memory_assign_remaining();
    LOG(INFO) << "Finished partitioning";
    LOG(INFO) << "Core vertice count: " << is_in_a_core.popcount() << ' '
              << (num_vertices > 0 ? static_cast<double>(is_in_a_core.popcount()) / num_vertices : 0.0);
}

template <typename TAdj>
void HepPartitioner<TAdj>::in_memory_assign_remaining()
{
    LOG(INFO) << "Assigned edges before assign_remaining: " << assigned_edges;
    scorer.init_min_max(occupied);

    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        if (!is_in_a_core.get(vid)) {
            auto &neighbors = mem_graph[vid].adj;
            vid_t i = 0;
            for (; i < mem_graph[vid].size_out(); ++i) {
                bid_t target = scorer.best_partition(
                    vid, neighbors[i].vid, degrees, occupied, is_boundarys, gen);
                assign_edge(target, vid, neighbors[i]);
                scorer.update_after_assign(target, occupied);
            }

            if (has_high_degree_neighbor.get(vid)) {
                for (; i < mem_graph[vid].size(); ++i) {
                    if (is_high_degree.get(neighbors[i].vid)) {
                        bid_t target = scorer.best_partition(
                            neighbors[i].vid, vid, degrees, occupied, is_boundarys, gen);
                        assign_edge(target, vid, neighbors[i]);
                        scorer.update_after_assign(target, occupied);
                    }
                }
            }
        }
    }

    LOG(INFO) << "Assigned edges before streaming: " << assigned_edges;
    LOG(INFO) << "Assigning edges between high-degree vertices";
    hdrf_streaming();
}

template <typename TAdj>
void HepPartitioner<TAdj>::hdrf_streaming()
{
    LOG(INFO) << "Streaming using HDRF algorithm.";
    scorer.init_min_max(occupied);

    stream_binary_edges(h2hedgelist_name(config.filename), mem_graph.num_h2h_edges, false,
                        [this](eid_t h2h_eid, vid_t u, vid_t v) {
                            bid_t target = scorer.best_partition(
                                u, v, degrees, occupied, is_boundarys, gen);
                            assign_h2h_edge(target, u, v, h2h_eid);
                            scorer.update_after_assign(target, occupied);
                        });
}

template <typename TAdj>
bool HepPartitioner<TAdj>::check_edge_hybrid() const
{
    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        bool assigned_to_a_part = false;
        for (bid_t b = 0; b < num_partitions; ++b) {
            if (is_boundarys[b].get(vid)) {
                assigned_to_a_part = true;
                break;
            }
        }
        if (!assigned_to_a_part) {
            return false;
        }
    }
    return true;
}

template <typename TAdj>
void HepPartitioner<TAdj>::compute_extended_stats() const
{
    eid_t total_degree_C = 0, total_degree_S = 0;
    vid_t vertex_count_C = 0, vertex_count_S = 0;
    vid_t max_degree = 0;
    for (vid_t i = 0; i < num_vertices; ++i) {
        if (degrees[i] > max_degree) {
            max_degree = degrees[i];
        }
        if (is_in_a_core.get(i)) {
            total_degree_C += degrees[i];
            ++vertex_count_C;
        } else {
            for (bid_t j = 0; j < num_partitions - 1; ++j) {
                if (is_boundarys[j].get(i)) {
                    total_degree_S += degrees[i];
                    ++vertex_count_S;
                    break;
                }
            }
        }
    }

    const double avg_deg_C =
        vertex_count_C > 0 ? static_cast<double>(total_degree_C) / vertex_count_C : 0.0;
    const double avg_deg_S =
        vertex_count_S > 0 ? static_cast<double>(total_degree_S) / vertex_count_S : 0.0;
    const double invalidation_fraction =
        num_edges > 0 ? static_cast<double>(num_invalidated_edges) / (num_edges * 2.0) : 0.0;
    LOG(INFO) << "normalized avg degree C " << (average_degree > 0.0 ? avg_deg_C / average_degree : 0.0);
    LOG(INFO) << "normalized avg degree S " << (average_degree > 0.0 ? avg_deg_S / average_degree : 0.0);
    LOG(INFO) << "fraction of edges invalidated in clean up phase " << invalidation_fraction;

    std::vector<eid_t> replication_factor_per_vertex_degree(max_degree + 1, 0);
    std::vector<vid_t> num_vertices_per_vertex_degree(max_degree + 1, 0);
    for (vid_t i = 0; i < num_vertices; ++i) {
        vid_t rep_factor = 0;
        for (const dense_bitset &is_boundary : is_boundarys) {
            if (is_boundary.get(i)) {
                ++rep_factor;
            }
        }
        const vid_t degree = degrees[i];
        replication_factor_per_vertex_degree[degree] += rep_factor;
        ++num_vertices_per_vertex_degree[degree];
    }

    std::cout << "Format: degree <whitespace> replication_factor\n";
    eid_t bucket_min_degree = 1;
    eid_t bucket_max_degree = 10;
    vid_t vertices_in_bucket = 0;
    eid_t replication_in_bucket = 0;
    for (vid_t d = 1; d <= max_degree; ++d) {
        vertices_in_bucket += num_vertices_per_vertex_degree[d];
        replication_in_bucket += replication_factor_per_vertex_degree[d];
        if (d == bucket_max_degree) {
            double result = vertices_in_bucket != 0
                                ? static_cast<double>(replication_in_bucket) / vertices_in_bucket
                                : 0.0;
            std::cout << bucket_min_degree << ' ' << bucket_max_degree << ' ' << result << '\n';
            std::cout << bucket_min_degree << ' ' << bucket_max_degree << ' '
                      << (num_vertices > 0 ? static_cast<double>(vertices_in_bucket) / num_vertices : 0.0)
                      << '\n';
            bucket_min_degree = bucket_max_degree + 1;
            bucket_max_degree *= 10;
            vertices_in_bucket = 0;
            replication_in_bucket = 0;
        }
    }
}

template <typename TAdj>
void HepPartitioner<TAdj>::split()
{
    LOG(INFO) << "partition `" << config.filename << "'";
    LOG(INFO) << "number of partitions: " << static_cast<uint32_t>(num_partitions);

    min_heap.reserve(num_vertices);

    LOG(INFO) << "partitioning...";
    partition_time.start();
    partition_in_memory();
    writer->close();
    partition_time.stop();

    calculate_stats();

    CHECK_EQ(assigned_edges, num_edges);
    CHECK(check_edge_hybrid());

    total_time.stop();
    LOG(INFO) << "partitioning time: " << partition_time.get_time();

    if (config.extended_metrics) {
        compute_extended_stats();
    }
}

template <typename TAdj>
eid_t HepPartitioner<TAdj>::for_each_assigned_edge(
    const std::function<void(bid_t &, vid_t, vid_t)> &handler)
{
    if constexpr (std::is_same_v<TAdj, AdjEntryWithBid>) {
        LOG(INFO) << "In-memory iterating edges (adjlist in memory)";
        eid_t num_adjlist_edges = 0;
        eid_t offset = 0;
        for (vid_t from = 0; from < num_vertices; ++from) {
            if (degrees[from] > mem_graph.high_degree_threshold) {
                continue;
            }
            for (vid_t i = 0; i < degrees[from]; ++i) {
                auto &to = mem_graph.neighbors[offset + i];
                bid_t edge_bucket = to.bid;
                if (edge_bucket == kInvalidBid) {
                    continue;
                }
                ++num_adjlist_edges;
                handler(edge_bucket, from, to.vid);
                to.bid = edge_bucket;
            }
            offset += degrees[from];
        }
        LOG(INFO) << "num_adjlist_edges: " << num_adjlist_edges;

        LOG(INFO) << "Streamingly iterating edges (edgelist on disk)";
        eid_t num_edgelist_edges = stream_binary_edges(
            h2hedgelist_name(config.filename), mem_graph.num_h2h_edges, false,
            [this, &handler](eid_t h2h_eid, vid_t u, vid_t v) {
                handler(edgelist2bucket[h2h_eid], u, v);
            });
        LOG(INFO) << "num_edgelist_edges: " << num_edgelist_edges;
        return num_adjlist_edges + num_edgelist_edges;
    } else {
        LOG(FATAL) << "HepPartitioner<AdjEntry> does not store per-edge partition assignments";
        return 0;
    }
}

template <typename TAdj>
void HepPartitioner<TAdj>::release_working_memory()
{
    min_heap.clear_all();
    is_in_a_core = dense_bitset();
    is_high_degree = dense_bitset();
    has_high_degree_neighbor = dense_bitset();
    vid_id_not_in_boundary.clear();
    vid_id_not_in_boundary.shrink_to_fit();
}

template class HepPartitioner<AdjEntryWithBid>;
template class HepPartitioner<AdjEntry>;
