#include <memory>

#include "bpart_partitioner.hpp"
#include "config.hpp"
#include "dbh_partitioner.hpp"
#include "ebv_partitioner.hpp"
#include "edgelist2adjlist.hpp"
#include "fennel_partitioner.hpp"
#include "fsm_partitioner.hpp"
#include "hdrf_partitioner.hpp"
#include "hep_partitioner.hpp"
#include "hybrid_partitioner.hpp"
#include "hybridbl_partitioner.hpp"
#include "ne_partitioner.hpp"
#include "rand_partitioner.hpp"
#include "vertex2edgepart.hpp"

DECLARE_bool(help);
DECLARE_bool(helpshort);

DEFINE_int32(p, 32, "number of parititions");
DEFINE_string(filename, "", "the file name of the input graph");
DEFINE_string(filetype, "edgelist",
              "the type of input file (supports 'edgelist' and 'adjlist')");
DEFINE_string(write, "none", "write out partition result (supports 'none', 'onefile' and 'multifile')");
DEFINE_int32(k, 1, "split factor, i.e. the exact partitions count / remain partitions");
DEFINE_bool(fastmerge, false, "use fast merge?");
DEFINE_string(method, "hep",
              "partition method: hep, ne, fsm_ne, fsm_hep, hdrf, hybrid, hybridbl, ebv, dbh, rand, fennel, bpart, e2a, v2e_*");

DEFINE_bool(write_low_degree_edgelist, false, "Should the list of edges incident to a low-degree vertex be written out to a file?");
DEFINE_double(hdf, 100, "High-degree factor: hdf * average_degree = high-degree threshold (hdth).");
DEFINE_double(lambda, 1.1, "Lambda value to weigh in balancing score in streaming partitioning via HDRF");
DEFINE_bool(extended_metrics, false, "Display extended metrics in the result");
DEFINE_bool(random_streaming, false, "Use random streaming instead of HDRF in the second phase of HEP.");
DEFINE_bool(hybrid_NE, false, "Perform hybrid partitioning in HEP-style, but use NE instead of NE++ for the first phase.");

namespace {

PartitionConfig build_config_from_flags()
{
    PartitionConfig cfg;
    cfg.filename = FLAGS_filename;
    cfg.filetype = FLAGS_filetype;
    cfg.method = FLAGS_method;
    cfg.write_mode = FLAGS_write;
    cfg.p = FLAGS_p;
    cfg.k = FLAGS_k;
    cfg.fast_merge = FLAGS_fastmerge;
    cfg.write_low_degree_edgelist = FLAGS_write_low_degree_edgelist;
    cfg.extended_metrics = FLAGS_extended_metrics;
    cfg.hdf = FLAGS_hdf;
    cfg.lambda = FLAGS_lambda;
    return cfg;
}

std::unique_ptr<PartitionerBase> create_partitioner(const PartitionConfig &cfg)
{
    std::string method = cfg.method;
    if (cfg.is_fsm_method()) {
        if (cfg.k > 1) {
            return std::make_unique<FsmPartitioner>(cfg);
        }
        method = cfg.split_method();
    }

    PartitionConfig run_cfg = cfg;
    run_cfg.method = method;

    if (method == "ne") {
        return std::make_unique<NePartitioner>(run_cfg);
    }
    if (method == "hep") {
        return std::make_unique<HepPartitioner<AdjEntry>>(run_cfg);
    }
    if (method == "ebv") {
        return std::make_unique<EbvPartitioner>(run_cfg);
    }
    if (method == "dbh") {
        return std::make_unique<DbhPartitioner>(run_cfg);
    }
    if (method == "hdrf") {
        return std::make_unique<HdrfPartitioner>(run_cfg);
    }
    if (method == "rand") {
        return std::make_unique<RandPartitioner>(run_cfg);
    }
    if (method == "hybridbl") {
        return std::make_unique<HybridBLPartitioner>(run_cfg);
    }
    if (method == "hybrid") {
        return std::make_unique<HybridPartitioner>(run_cfg);
    }
    // Unmigrated vertex partitioners & format converters (migrated in PR 4)
    if (method == "fennel") {
        return std::make_unique<FennelPartitioner<adj_t>>(FLAGS_filename, false);
    }
    if (method == "bpart") {
        return std::make_unique<BPartPartitioner<adj_t>>(FLAGS_filename, false);
    }
    if (method == "e2a") {
        return std::make_unique<Edgelist2Adjlist>(FLAGS_filename);
    }
    if (cfg.is_v2e_method()) {
        return std::make_unique<Vertex2EdgePart>(FLAGS_filename, false);
    }

    LOG(FATAL) << "Unknown partition method: " << cfg.method;
    return nullptr;
}

} // namespace

int main(int argc, char *argv[])
{
    std::string usage = "-filename <path to the input graph> "
                        "[-filetype <edgelist|adjlist>] "
                        "[-p <number of partitions>] "
                        "[-k <split factor>] "
                        "[-method <hep|ne|fsm_hep|fsm_ne|hdrf|ebv|dbh|rand|hybrid|hybridbl|fennel|bpart|e2a|v2e_*>] "
                        "[-write <none|onefile|multifile>]";
    google::SetUsageMessage(usage);
    google::ParseCommandLineNonHelpFlags(&argc, &argv, true);
    google::InitGoogleLogging(argv[0]);
    FLAGS_logtostderr = 1;
    if (FLAGS_help) {
        FLAGS_help = false;
        FLAGS_helpshort = true;
    }
    google::HandleCommandLineHelpFlags();

    const PartitionConfig cfg = build_config_from_flags();
    cfg.validate();

    Timer timer;
    timer.start();

    std::unique_ptr<PartitionerBase> partitioner = create_partitioner(cfg);
    partitioner->split();

    timer.stop();
    LOG(INFO) << "total time: " << timer.get_time();
    return 0;
}
