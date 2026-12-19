#ifndef PART_WRITER_HPP
#define PART_WRITER_HPP

#include <memory>
#include <type_traits>

#include "config.hpp"
#include "util.hpp"

template <typename vertex_type, typename proc_type>
class EdgepartWriterBase
{
protected:
    // Declared BEFORE fout_ so fout_ flushes & closes while buffers_ are still alive.
    std::vector<std::vector<char>> buffers_;
    std::vector<std::ofstream> fout_;

    using new_proc_type =
        std::conditional_t<std::is_same_v<proc_type, uint8_t>, uint16_t, proc_type>;

    void open_buffered_file(const std::string &filename, size_t buffer_bytes)
    {
        buffers_.emplace_back(buffer_bytes);
        fout_.emplace_back();
        fout_.back().rdbuf()->pubsetbuf(
            buffers_.back().data(),
            static_cast<std::streamsize>(buffers_.back().size()));
        fout_.back().open(filename, std::ios_base::out | std::ios_base::trunc);
        CHECK(fout_.back().is_open()) << "Error opening file: " << filename;
    }

public:
    EdgepartWriterBase() = default;
    explicit EdgepartWriterBase(const std::string & /*basefilename*/) {}

    virtual ~EdgepartWriterBase()
    {
        close();
    }

    EdgepartWriterBase(const EdgepartWriterBase &) = delete;
    EdgepartWriterBase &operator=(const EdgepartWriterBase &) = delete;

    virtual void save_edge(vertex_type /*from*/, vertex_type /*to*/, proc_type /*proc*/) {}

    void flush()
    {
        for (auto &f : fout_) {
            if (f.is_open()) {
                f.flush();
                CHECK(!f.fail()) << "Failed to flush edge partition output file";
            }
        }
    }

    void close()
    {
        for (auto &f : fout_) {
            if (f.is_open()) {
                f.flush();
                CHECK(!f.fail()) << "Failed to write edge partition output file";
                f.close();
            }
        }
    }
};

template <typename vertex_type, typename proc_type>
class EdgepartWriterOnefile : public EdgepartWriterBase<vertex_type, proc_type>
{
    using EdgepartWriterBase<vertex_type, proc_type>::fout_;
    using EdgepartWriterBase<vertex_type, proc_type>::open_buffered_file;
    using typename EdgepartWriterBase<vertex_type, proc_type>::new_proc_type;

public:
    explicit EdgepartWriterOnefile(const PartitionConfig &cfg)
    {
        constexpr size_t kBufferBytes = 1 << 20; // 1 MB
        open_buffered_file(edge_partitioned_name(cfg), kBufferBytes);
    }

    explicit EdgepartWriterOnefile(const std::string &basefilename)
    {
        constexpr size_t kBufferBytes = 1 << 20; // 1 MB
        open_buffered_file(edge_partitioned_name(basefilename), kBufferBytes);
    }

    void save_edge(vertex_type from, vertex_type to, proc_type proc) override
    {
        fout_[0] << from << ' ' << to << ' ' << static_cast<new_proc_type>(proc) << '\n';
    }
};

template <typename vertex_type, typename proc_type>
class EdgepartWriterMultifile : public EdgepartWriterBase<vertex_type, proc_type>
{
    using EdgepartWriterBase<vertex_type, proc_type>::buffers_;
    using EdgepartWriterBase<vertex_type, proc_type>::fout_;
    using EdgepartWriterBase<vertex_type, proc_type>::open_buffered_file;
    using typename EdgepartWriterBase<vertex_type, proc_type>::new_proc_type;

    void init_files(const std::string &base_output_name, size_t num_parts)
    {
        const size_t buf_bytes = num_parts > 64 ? (64 << 10) : (256 << 10);
        buffers_.reserve(num_parts);
        fout_.reserve(num_parts);

        const std::string prefix = base_output_name + ".part";
        for (size_t b = 0; b < num_parts; ++b) {
            open_buffered_file(prefix + std::to_string(b), buf_bytes);
        }
    }

public:
    explicit EdgepartWriterMultifile(const PartitionConfig &cfg)
    {
        init_files(edge_partitioned_name(cfg), static_cast<size_t>(cfg.p));
    }

    explicit EdgepartWriterMultifile(const std::string &basefilename)
    {
        init_files(edge_partitioned_name(basefilename), static_cast<size_t>(FLAGS_p));
    }

    void save_edge(vertex_type from, vertex_type to, proc_type proc) override
    {
        fout_[static_cast<size_t>(proc)] << from << ' ' << to << '\n';
    }
};

inline std::unique_ptr<EdgepartWriterBase<vid_t, bid_t>>
make_edgepart_writer(const PartitionConfig &cfg)
{
    if (cfg.write_mode == "none") {
        return std::make_unique<EdgepartWriterBase<vid_t, bid_t>>();
    }
    if (cfg.write_mode == "onefile") {
        return std::make_unique<EdgepartWriterOnefile<vid_t, bid_t>>(cfg);
    }
    if (cfg.write_mode == "multifile") {
        return std::make_unique<EdgepartWriterMultifile<vid_t, bid_t>>(cfg);
    }
    LOG(FATAL) << "Unknown write mode: " << cfg.write_mode;
    return nullptr;
}

/// @brief ONLY SUPPORT ONEFILE MODE
template <typename vertex_type, typename proc_type>
struct VertexpartWriter
{
    // Declared BEFORE fout so fout closes while buffer_ is still alive.
    std::vector<char> buffer_;
    std::ofstream fout;
    bool write = false;

    using new_proc_type =
        std::conditional_t<std::is_same_v<proc_type, uint8_t>, uint16_t, proc_type>;

    void open_file(const std::string &filename)
    {
        constexpr size_t kBufferBytes = 1 << 20; // 1 MB
        buffer_.resize(kBufferBytes);
        fout.rdbuf()->pubsetbuf(buffer_.data(),
                                static_cast<std::streamsize>(buffer_.size()));
        fout.open(filename, std::ios_base::out | std::ios_base::trunc);
        CHECK(fout.is_open()) << "Error opening file: " << filename;
    }

    VertexpartWriter(const PartitionConfig &cfg, bool write)
        : write(write)
    {
        if (write) {
            open_file(vertex_partitioned_name(cfg));
        }
    }

    VertexpartWriter(const std::string &basefilename, bool write)
        : write(write)
    {
        if (write) {
            open_file(vertex_partitioned_name(basefilename));
        }
    }

    ~VertexpartWriter()
    {
        close();
    }

    VertexpartWriter(const VertexpartWriter &) = delete;
    VertexpartWriter &operator=(const VertexpartWriter &) = delete;

    void save_vertex(vertex_type /*vid*/, proc_type proc)
    {
        if (write) {
            fout << static_cast<new_proc_type>(proc) << '\n';
        }
    }

    void flush()
    {
        if (write && fout.is_open()) {
            fout.flush();
            CHECK(!fout.fail()) << "Failed to flush vertex partition output file";
        }
    }

    void close()
    {
        if (write && fout.is_open()) {
            fout.flush();
            CHECK(!fout.fail()) << "Failed to write vertex partition output file";
            fout.close();
        }
    }
};

#endif
