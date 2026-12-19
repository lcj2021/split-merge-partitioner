#include "partitioner.hpp"
#include "conversions.hpp"

std::ifstream PartitionerBase::open_binary_graph()
{
    Timer convert_timer;
    convert_timer.start();
    Converter converter(config.filename);
    convert(config.filename, config.filetype, converter);
    convert_timer.stop();
    LOG(INFO) << "convert time: " << convert_timer.get_time();

    total_time.start();
    LOG(INFO) << "initializing partitioner";

    const std::string bin_path = binedgelist_name(config.filename);
    std::ifstream fin(bin_path, std::ios::binary | std::ios::ate);
    CHECK(fin.is_open()) << "Could not open binary edgelist: " << bin_path;

    const auto filesize = static_cast<uint64_t>(fin.tellg());
    LOG(INFO) << "file size: " << filesize;
    fin.seekg(0, std::ios::beg);

    fin.read(reinterpret_cast<char *>(&num_vertices), sizeof(num_vertices));
    fin.read(reinterpret_cast<char *>(&num_edges), sizeof(num_edges));

    LOG(INFO) << "num_vertices: " << num_vertices
              << ", num_edges: " << num_edges;
    CHECK_EQ(sizeof(vid_t) + sizeof(eid_t) + num_edges * sizeof(edge_t), filesize);
    return fin;
}

void PartitionerBase::load_degrees(std::vector<vid_t> &degrees) const
{
    degrees.resize(num_vertices);
    if (num_vertices == 0) {
        return;
    }
    const std::string deg_path = degree_name(config.filename);
    std::ifstream degree_file(deg_path, std::ios::binary);
    CHECK(degree_file.is_open()) << "Could not open degree file: " << deg_path;
    degree_file.read(reinterpret_cast<char *>(degrees.data()),
                     static_cast<std::streamsize>(num_vertices * sizeof(vid_t)));
    CHECK(degree_file.good() || degree_file.eof()) << "Failed reading degree file: " << deg_path;
}

void PartitionerBase::load_edges(std::ifstream &fin, std::vector<edge_t> &edges) const
{
    LOG(INFO) << sizeof(edge_t) * num_edges / 1024.0 / 1024.0 / 1024.0
              << " G bytes needed for edges";
    edges.resize(num_edges);
    if (num_edges == 0) {
        return;
    }
    fin.clear();
    fin.seekg(static_cast<std::streamoff>(sizeof(vid_t) + sizeof(eid_t)), std::ios::beg);
    fin.read(reinterpret_cast<char *>(edges.data()),
             static_cast<std::streamsize>(sizeof(edge_t) * num_edges));
    CHECK(fin.good() || fin.eof()) << "Failed reading binary edges";
}

void PartitionerBase::load_edges(std::vector<edge_t> &edges) const
{
    const std::string bin_path = binedgelist_name(config.filename);
    std::ifstream fin(bin_path, std::ios::binary);
    CHECK(fin.is_open()) << "Could not open binary edgelist: " << bin_path;
    load_edges(fin, edges);
}

std::ifstream EdgePartitioner::init_edge_partitioner(bool load_deg,
                                                     bool alloc_edgelist2bucket)
{
    writer = make_edgepart_writer(config);
    std::ifstream fin = open_binary_graph();
    num_partitions = static_cast<bid_t>(config.p);

    occupied.assign(num_partitions, 0);
    is_boundarys.assign(num_partitions, dense_bitset(num_vertices));
    if (config.called_by_fsm && alloc_edgelist2bucket) {
        edgelist2bucket.assign(num_edges, kInvalidBid);
    }
    if (load_deg) {
        load_degrees(degrees);
    }
    return fin;
}

void EdgePartitioner::calculate_stats()
{
    PartitionStats stats =
        compute_partition_stats(num_vertices, num_edges, num_partitions, occupied, is_boundarys);
    log_edge_partition_stats(stats);
}

eid_t EdgePartitioner::for_each_assigned_edge(
    const std::function<void(bid_t &, vid_t, vid_t)> &handler)
{
    if (edges.empty() && num_edges > 0) {
        LOG(INFO) << "Loading edges list...";
        load_edges(edges);
    }
    CHECK_EQ(edgelist2bucket.size(), num_edges);
    for (eid_t eid = 0; eid < num_edges; ++eid) {
        edges[eid].recover();
        handler(edgelist2bucket[eid], edges[eid].first, edges[eid].second);
    }
    return num_edges;
}

void VertexPartitioner::init_vertex_partitioner()
{
    std::ifstream fin = open_binary_graph();
    num_partitions = static_cast<bid_t>(config.p);

    occupied.assign(num_partitions, 0);
    is_boundarys.assign(num_partitions, dense_bitset(num_vertices));

    LOG(INFO) << "constructing...";
    load_degrees(degrees);
    graph.resize(num_vertices);
    graph.stream_build(fin, num_edges, degrees);
}

std::pair<vid_t, vid_t> VertexPartitioner::overlap_partition_vertex(
    vid_t vid, size_t bucket_id) const
{
    const auto &neighbors = graph[vid];
    vid_t overlap = 0;
    const vid_t neighbors_cnt = neighbors.size();
    for (vid_t i = 0; i < neighbors_cnt; ++i) {
        if (is_boundarys[bucket_id].get(neighbors[i].vid)) {
            ++overlap;
        }
    }
    return {overlap, neighbors_cnt};
}

void VertexPartitioner::calculate_stats()
{
    PartitionStats stats =
        compute_partition_stats(num_vertices, num_edges, num_partitions, occupied, is_boundarys);
    log_vertex_partition_stats(stats);
}
