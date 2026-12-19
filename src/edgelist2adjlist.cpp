#include "edgelist2adjlist.hpp"

Edgelist2Adjlist::Edgelist2Adjlist(PartitionConfig cfg)
    : PartitionerBase(std::move(cfg))
{
    CHECK_EQ(config.filetype, "edgelist");

    std::ifstream fin = open_binary_graph();
    adj_out.resize(num_vertices);
    adj_in.resize(num_vertices);

    Timer read_timer;
    read_timer.start();
    LOG(INFO) << "loading...";
    load_edges(fin, edges);

    LOG(INFO) << "constructing...";
    adj_out.build(edges);
    adj_in.build_reverse(edges);
    load_degrees(degrees);

    read_timer.stop();
    LOG(INFO) << "time used for graph input and construction: " << read_timer.get_time();
}

void Edgelist2Adjlist::split()
{
    const std::string out_path = config.filename + ".adjlist";
    std::vector<char> buffer(1 << 20);
    std::ofstream fout;
    fout.rdbuf()->pubsetbuf(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    fout.open(out_path, std::ios_base::out | std::ios_base::trunc);
    CHECK(fout.is_open()) << "Error opening file: " << out_path;

    fout << num_vertices << ' ' << num_edges << " 010 " << 1 << '\n';
    for (vid_t vid = 0; vid < num_vertices; ++vid) {
        fout << degrees[vid] << ' ';
        for (int direction = 0; direction < 2; ++direction) {
            const adjlist_t &neighbors = direction ? adj_out[vid] : adj_in[vid];
            for (size_t i = 0; i < neighbors.size(); ++i) {
                const vid_t uid =
                    direction ? edges[neighbors[i].v].second : edges[neighbors[i].v].first;
                fout << uid + 1 << ' ';
            }
        }
        fout << '\n';
    }
    fout.flush();
    CHECK(!fout.fail()) << "Failed writing adjlist file: " << out_path;
    fout.close();
}
