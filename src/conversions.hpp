#ifndef CONVERSIONS_HPP
#define CONVERSIONS_HPP

#include <unordered_map>

#include "util.hpp"

class Converter
{
protected:
    std::string basefilename;
    vid_t num_vertices = 0;
    eid_t num_edges = 0;
    std::vector<vid_t> degrees;
    std::ofstream fout;
    std::unordered_map<vid_t, vid_t> name2vid;

    vid_t get_vid(vid_t v)
    {
        auto [it, inserted] = name2vid.emplace(v, num_vertices);
        if (inserted) {
            degrees.push_back(0);
            ++num_vertices;
        }
        return it->second;
    }

public:
    explicit Converter(std::string basefilename)
        : basefilename(std::move(basefilename)) {}

    virtual ~Converter() = default;

    virtual bool done() const
    {
        return is_exists(binedgelist_name(basefilename)) &&
               is_exists(degree_name(basefilename));
    }

    virtual void init()
    {
        num_vertices = 0;
        num_edges = 0;
        degrees.clear();
        degrees.reserve(1 << 20);
        name2vid.clear();

        const std::string out_path = binedgelist_name(basefilename);
        fout.open(out_path, std::ios::binary | std::ios::trunc);
        CHECK(fout.is_open()) << "Could not open output file: " << out_path;
        fout.write(reinterpret_cast<const char *>(&num_vertices), sizeof(num_vertices));
        fout.write(reinterpret_cast<const char *>(&num_edges), sizeof(num_edges));
    }

    virtual void add_edge(vid_t from, vid_t to)
    {
        if (to == from) {
            LOG(WARNING) << "Tried to add self-edge " << from << "->" << to;
            return;
        }

        ++num_edges;
        from = get_vid(from);
        to = get_vid(to);
        ++degrees[from];
        ++degrees[to];

        fout.write(reinterpret_cast<const char *>(&from), sizeof(vid_t));
        fout.write(reinterpret_cast<const char *>(&to), sizeof(vid_t));
    }

    /// Add edge by raw vertex ids
    virtual void add_edge_raw(vid_t from, vid_t to)
    {
        if (to == from) {
            LOG(WARNING) << "Tried to add self-edge " << from << "->" << to;
            return;
        }

        ++num_edges;
        vid_t max_v = std::max(from, to);
        if (max_v >= num_vertices) {
            num_vertices = max_v + 1;
            degrees.resize(num_vertices, 0);
        }
        ++degrees[from];
        ++degrees[to];

        fout.write(reinterpret_cast<const char *>(&from), sizeof(vid_t));
        fout.write(reinterpret_cast<const char *>(&to), sizeof(vid_t));
    }

    virtual void finalize()
    {
        fout.seekp(0);
        fout.write(reinterpret_cast<const char *>(&num_vertices), sizeof(num_vertices));
        fout.write(reinterpret_cast<const char *>(&num_edges), sizeof(num_edges));
        CHECK(!fout.fail()) << "Failed writing binary edgelist file";
        fout.close();

        const std::string deg_path = degree_name(basefilename);
        fout.open(deg_path, std::ios::binary | std::ios::trunc);
        CHECK(fout.is_open()) << "Could not open degree file: " << deg_path;
        if (!degrees.empty()) {
            fout.write(reinterpret_cast<const char *>(degrees.data()),
                       static_cast<std::streamsize>(num_vertices * sizeof(vid_t)));
        }
        CHECK(!fout.fail()) << "Failed writing degree file";
        fout.close();
    }
};

void convert(const std::string &basefilename,
             const std::string &filetype,
             Converter &converter);

void convert(std::string basefilename, Converter *converter);

#endif
