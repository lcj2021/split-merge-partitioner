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

public:
    explicit EdgepartWriterMultifile(const PartitionConfig &cfg)
    {
        const size_t num_parts = static_cast<size_t>(cfg.p);
        const size_t buf_bytes = num_parts > 64 ? (64 << 10) : (256 << 10);
        buffers_.reserve(num_parts);
        fout_.reserve(num_parts);

        const std::string prefix = edge_partitioned_name(cfg) + ".part";
        for (size_t b = 0; b < num_parts; ++b) {
            open_buffered_file(prefix + std::to_string(b), buf_bytes);
        }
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

/// @brief Vertex partition writer (only supports onefile mode).
template <typename vertex_type, typename proc_type>
class VertexpartWriter
{
private:
    // Declared BEFORE fout_ so fout_ closes while buffer_ is still alive.
    std::vector<char> buffer_;
    std::ofstream fout_;
    bool write_ = false;

    using new_proc_type =
        std::conditional_t<std::is_same_v<proc_type, uint8_t>, uint16_t, proc_type>;

public:
    VertexpartWriter(const PartitionConfig &cfg, bool write)
        : write_(write)
    {
        if (write_) {
            constexpr size_t kBufferBytes = 1 << 20; // 1 MB
            buffer_.resize(kBufferBytes);
            fout_.rdbuf()->pubsetbuf(buffer_.data(),
                                     static_cast<std::streamsize>(buffer_.size()));
            const std::string filename = vertex_partitioned_name(cfg);
            fout_.open(filename, std::ios_base::out | std::ios_base::trunc);
            CHECK(fout_.is_open()) << "Error opening file: " << filename;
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
        if (write_) {
            fout_ << static_cast<new_proc_type>(proc) << '\n';
        }
    }

    void flush()
    {
        if (write_ && fout_.is_open()) {
            fout_.flush();
            CHECK(!fout_.fail()) << "Failed to flush vertex partition output file";
        }
    }

    void close()
    {
        if (write_ && fout_.is_open()) {
            fout_.flush();
            CHECK(!fout_.fail()) << "Failed to write vertex partition output file";
            fout_.close();
        }
    }
};

#endif
