#include "ne_partitioner.hpp"

NePartitioner::NePartitioner(PartitionConfig cfg)
    : EdgePartitioner(std::move(cfg)), rd(), gen(rd())
{
    std::ifstream fin = init_edge_partitioner(true);

    average_degree = num_vertices > 0 ? num_edges * 2.0 / num_vertices : 0.0;
    capacity = static_cast<eid_t>(static_cast<double>(num_edges) * kBalanceRatio / num_partitions + 1);
    adj_out.resize(num_vertices);
    adj_in.resize(num_vertices);
    is_cores.assign(num_partitions, dense_bitset(num_vertices));
    if (num_vertices > 0) {
        dis.param(std::uniform_int_distribution<vid_t>::param_type(0, num_vertices - 1));
    }

    Timer read_timer;
    read_timer.start();
    LOG(INFO) << "loading...";
    load_edges(fin, edges);

    LOG(INFO) << "constructing...";
    adj_out.build(edges);
    adj_in.build_reverse(edges);

    read_timer.stop();
    LOG(INFO) << "time used for graph input and construction: " << read_timer.get_time();

    size_t num_out_edges = 0;
    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        num_out_edges += adj_out[vid].size();
    }
    LOG(INFO) << "num_out_edges: " << num_out_edges;
    LOG(INFO) << "num_edges: " << num_edges;
    CHECK_EQ(num_out_edges, num_edges);
}

void NePartitioner::add_boundary(vid_t vid)
{
    auto &is_core = is_cores[bucket];
    auto &is_boundary = is_boundarys[bucket];

    if (is_boundary.get(vid)) {
        return;
    }
    is_boundary.set_bit_unsync(vid);

    if (!is_core.get(vid)) {
        min_heap.insert(static_cast<vid_t>(adj_out[vid].size() + adj_in[vid].size()), vid);
    }

    for (int direction = 0; direction < 2; ++direction) {
        adjlist_t &neighbors = direction ? adj_out[vid] : adj_in[vid];
        for (size_t i = 0; i < neighbors.size();) {
            const eid_t eid = neighbors[i].v;
            if (edges[eid].valid()) {
                vid_t u = direction ? edges[eid].second : edges[eid].first;
                if (is_core.get(u)) {
                    assign_edge(bucket, direction ? vid : u, direction ? u : vid, eid);
                    min_heap.decrease_key(vid);
                    edges[eid].remove();
                    std::swap(neighbors[i], neighbors.back());
                    neighbors.pop_back();
                } else if (is_boundary.get(u) && occupied[bucket] < capacity) {
                    assign_edge(bucket, direction ? vid : u, direction ? u : vid, eid);
                    min_heap.decrease_key(vid);
                    min_heap.decrease_key(u);
                    edges[eid].remove();
                    std::swap(neighbors[i], neighbors.back());
                    neighbors.pop_back();
                } else {
                    ++i;
                }
            } else {
                std::swap(neighbors[i], neighbors.back());
                neighbors.pop_back();
            }
        }
    }
}

void NePartitioner::occupy_vertex(vid_t vid, vid_t d)
{
    CHECK(!is_cores[bucket].get(vid)) << "add " << vid << " to core again";
    is_cores[bucket].set_bit_unsync(vid);

    if (d == 0) {
        return;
    }

    add_boundary(vid);

    for (auto &i : adj_out[vid]) {
        if (edges[i.v].valid()) {
            add_boundary(edges[i.v].second);
        }
    }
    adj_out[vid].clear();

    for (auto &i : adj_in[vid]) {
        if (edges[i.v].valid()) {
            add_boundary(edges[i.v].first);
        }
    }
    adj_in[vid].clear();
}

bool NePartitioner::get_free_vertex_by_rand(vid_t &vid)
{
    if (num_vertices == 0) {
        return false;
    }
    rand_vertice_id = dis(gen);
    vid = rand_vertice_id;
    for (vid_t step = 0; step < num_vertices; ++step) {
        vid = (vid + 1) % num_vertices;
        if (is_cores[bucket].get(vid)) {
            continue;
        }
        if (adj_out[vid].size() + adj_in[vid].size() == 0) {
            continue;
        }
        rand_vertice_id = vid;
        return true;
    }
    return false;
}

bool NePartitioner::get_free_vertex(vid_t &vid)
{
    if (num_vertices == 0) {
        return false;
    }
    vid = dis(gen);
    vid_t count = 0;
    while (count < num_vertices &&
           (adj_out[vid].size() + adj_in[vid].size() == 0 ||
            adj_out[vid].size() + adj_in[vid].size() > 2 * average_degree ||
            is_cores[bucket].get(vid))) {
        vid = (vid + ++count) % num_vertices;
    }
    return count != num_vertices;
}

void NePartitioner::assign_remaining()
{
    const bid_t last = static_cast<bid_t>(num_partitions - 1);
    auto &is_boundary = is_boundarys[last];
    auto &is_core = is_cores[last];

    for (vid_t u = 0; u < num_vertices; ++u) {
        for (auto &i : adj_out[u]) {
            if (edges[i.v].valid()) {
                assign_edge(last, u, edges[i.v].second, i.v);
                is_boundary.set_bit_unsync(u);
                is_boundary.set_bit_unsync(edges[i.v].second);
            }
        }
    }

    for (vid_t i = 0; i < num_vertices; ++i) {
        if (is_boundary.get(i)) {
            is_core.set_bit_unsync(i);
            for (bid_t b = 0; b < last; ++b) {
                if (is_cores[b].get(i)) {
                    is_core.set_unsync(i, false);
                    break;
                }
            }
        }
    }
}

void NePartitioner::split()
{
    LOG(INFO) << "partition `" << config.filename << "'";
    LOG(INFO) << "number of partitions: " << static_cast<uint32_t>(num_partitions);

    min_heap.reserve(num_vertices);

    LOG(INFO) << "partitioning...";
    partition_time.start();
    for (bucket = 0; bucket < num_partitions - 1; ++bucket) {
        std::cerr << static_cast<uint32_t>(bucket) << ", ";
        DLOG(INFO) << "sample size: " << adj_out.num_edges();
        while (occupied[bucket] < capacity) {
            vid_t d = 0, vid = 0;
            if (!min_heap.get_min(d, vid)) {
                const bool found = config.called_by_fsm
                                       ? get_free_vertex_by_rand(vid)
                                       : get_free_vertex(vid);
                if (!found) {
                    DLOG(INFO) << "partition " << static_cast<uint32_t>(bucket)
                               << " stop: no free vertices";
                    break;
                }
                d = static_cast<vid_t>(adj_out[vid].size() + adj_in[vid].size());
            } else {
                min_heap.remove(vid);
            }
            occupy_vertex(vid, d);
        }
        min_heap.clear();
        for (int direction = 0; direction < 2; ++direction) {
            for (vid_t vid = 0; vid < num_vertices; ++vid) {
                adjlist_t &neighbors = direction ? adj_out[vid] : adj_in[vid];
                for (size_t i = 0; i < neighbors.size();) {
                    if (edges[neighbors[i].v].valid()) {
                        ++i;
                    } else {
                        std::swap(neighbors[i], neighbors.back());
                        neighbors.pop_back();
                    }
                }
            }
        }
    }
    bucket = static_cast<bid_t>(num_partitions - 1);
    std::cerr << static_cast<uint32_t>(bucket) << '\n';
    assign_remaining();

    writer->close();
    partition_time.stop();
    total_time.stop();

    if (!config.called_by_fsm) {
        LOG(INFO) << "partitioning time: " << partition_time.get_time();
        LOG(INFO) << "total time: " << total_time.get_time();
    }

    CHECK_EQ(assigned_edges, num_edges);
    calculate_stats();
}

void NePartitioner::release_working_memory()
{
    adj_out.clear();
    adj_in.clear();
    is_cores.clear();
    is_cores.shrink_to_fit();
    min_heap.clear_all();
}
