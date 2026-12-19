#include <cerrno>
#include <cstdlib>

#include "common.hpp"
#include "conversions.hpp"

namespace {

const char *skip_delims(const char *p)
{
    while (*p == ' ' || *p == '\t' || *p == ',' || *p == '\r' || *p == '\n') {
        ++p;
    }
    return p;
}

bool parse_next_vid(const char *&p, vid_t &out)
{
    p = skip_delims(p);
    if (*p == '\0') {
        return false;
    }
    char *end = nullptr;
    unsigned long val = std::strtoul(p, &end, 10);
    if (end == p) {
        return false;
    }
    out = static_cast<vid_t>(val);
    p = end;
    return true;
}

void convert_edgelist(const std::string &inputfile, Converter &converter)
{
    std::ifstream inf(inputfile);
    if (!inf.is_open()) {
        LOG(FATAL) << "Could not load: " << inputfile
                   << ", error: " << std::strerror(errno);
    }

    LOG(INFO) << "Reading in edge list format!";
    std::string line;
    size_t bytesread = 0;
    size_t linenum = 0;

    while (std::getline(inf, line)) {
        ++linenum;
        bytesread += line.size() + 1;
        if (linenum % 10000000 == 0) {
            LOG(INFO) << "Read " << linenum << " lines, "
                      << bytesread / 1024.0 / 1024.0 << " MB";
        }

        const char *p = skip_delims(line.c_str());
        if (*p == '\0' || *p == '#' || *p == '%') {
            continue;
        }

        vid_t from = 0;
        vid_t to = 0;
        if (!parse_next_vid(p, from) || !parse_next_vid(p, to)) {
            LOG(FATAL) << "Input file is not in right format. "
                       << "Expecting \"<from>\\t<to>\". "
                       << "Current line " << linenum << ": \"" << line << "\"";
        }

        if (from != to) {
            converter.add_edge(from, to);
        }
    }
}

void convert_adjlist(const std::string &inputfile, Converter &converter)
{
    std::ifstream inf(inputfile);
    if (!inf.is_open()) {
        LOG(FATAL) << "Could not load: " << inputfile
                   << ", error: " << std::strerror(errno);
    }

    LOG(INFO) << "Reading in adjacency list format!";
    std::string line;
    size_t bytesread = 0;
    size_t linenum = 0;
    size_t lastlog = 0;

    while (std::getline(inf, line)) {
        ++linenum;
        bytesread += line.size() + 1;
        if (bytesread - lastlog >= 500000000) {
            LOG(INFO) << "Read " << linenum << " lines, "
                      << bytesread / 1024.0 / 1024.0 << " MB";
            lastlog = bytesread;
        }

        const char *p = skip_delims(line.c_str());
        if (*p == '\0' || *p == '#' || *p == '%') {
            continue;
        }

        vid_t from = 0;
        if (!parse_next_vid(p, from)) {
            continue;
        }

        vid_t expected_num = 0;
        if (!parse_next_vid(p, expected_num)) {
            continue;
        }

        vid_t count = 0;
        vid_t to = 0;
        while (parse_next_vid(p, to)) {
            if (from != to) {
                converter.add_edge(from, to);
            }
            ++count;
        }
        if (expected_num != count) {
            LOG(FATAL) << "Mismatch when reading adjacency list: " << expected_num
                       << " != " << count << " on line: " << linenum;
        }
    }
}

} // namespace

void convert(const std::string &basefilename,
             const std::string &filetype,
             Converter &converter)
{
    LOG(INFO) << "converting `" << basefilename << "'";
    CHECK(!basefilename.empty()) << "empty file name";
    if (converter.done()) {
        LOG(INFO) << "skip";
        return;
    }
    converter.init();
    if (filetype == "adjlist") {
        convert_adjlist(basefilename, converter);
    } else if (filetype == "edgelist") {
        convert_edgelist(basefilename, converter);
    } else {
        LOG(FATAL) << "unknown filetype: " << filetype;
    }
    converter.finalize();
}

void convert(std::string basefilename, Converter *converter)
{
    CHECK(converter != nullptr);
    convert(basefilename, FLAGS_filetype, *converter);
}
