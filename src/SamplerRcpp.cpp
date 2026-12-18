// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::depends(RcppProgress)]]

#include <RcppEigen.h>
#include <Rcpp.h>
#include <progress.hpp>
#include <random>
#include <memory>
#include <stdexcept>
#include <omp.h>

#include "GibbsSampler/GibbsCore.hpp"
#include "GibbsSampler/SamplingUtils.hpp"
#include "GibbsSampler/GibbsHooks.hpp"
#include "GibbsSampler/GibbsSteps.hpp"
#include "GibbsSampler/StepUtils.hpp"

#include "RBindings.hpp"

// Plain-C++ mirror of one normalized record spec entry from R. The Rcpp::List
// is translated into these once, on the main thread, so the per-chain configure
// lambda never touches R objects (Rcpp is not thread-safe).
struct RecordSpec {
    std::string field, name, reducer, shape;
    std::vector<int> rows, cols;
    size_t nrow = 1, ncol = 1, thin = 1;
    bool   burnin = false;
};

// Plain-C++ mirror of the normalized prior spec from R (validate_priors). Read
// once, on the main thread, so the per-chain configure lambda never touches R
// objects. The anisotropy field not used by theta_type is left as NaN (R sends
// NA for it) and never read.
struct PriorSpec {
    Eigen::VectorXd mu_mean;                 // length V (R broadcasts a scalar)
    Eigen::SparseMatrix<double> mu_prec;
    double          sigma2_shape    = 0.0;
    double          sigma2_rate     = 0.0;
    std::string     theta_type;              // "eg" | "pc"
    double          lambda_kappa    = 0.0;
    double          lambda_sigma    = 0.0;
    double          lambda_v        = 0.0;   // PC only
    double          prec_v          = 0.0;   // EG only
};

// Plain-C++ mirror of the normalized proposal spec from R (validate_proposal).
// `cov` is always the full D x D base covariance (R turns a scalar into a
// diagonal); `warmup` is the Haario fixed-proposal warm-up (0 and unused for
// the fixed proposal).
struct ProposalSpec {
    std::string     type;                    // "haario" | "fixed"
    Eigen::Matrix4d cov  = Eigen::Matrix4d::Identity();
    size_t          warmup = 0;
};

// Factory: the single place that maps a normalized proposal spec to a concrete
// ProposalStrategy. Adding a new proposal type means one branch here plus its
// R-side validation in validate_proposal(); BlockMHStep and the engine never
// change, because they only ever use the abstract ProposalStrategy interface.
// Called from configure() (which runs serially on the main thread), so the
// throw on an unknown type (a guard, since R already validated `type`) is
// safe and cannot escape into a parallel region.
static std::unique_ptr<ProposalStrategy>
make_proposal(const ProposalSpec& ps, size_t num_burn_in) {
    if (ps.type == "fixed")
        return std::make_unique<FixedProposal>(ps.cov);
    if (ps.type == "haario")
        // Haario adapts during burn-in and freezes after, so its adaptation
        // window is the sampler's burn-in (num_saved_), not a separate knob.
        return std::make_unique<ProposalHaario>(num_burn_in, ps.warmup, ps.cov);
    throw std::invalid_argument("make_proposal: unknown proposal type '" + ps.type + "'");
}

// [[Rcpp::export(name = ".run_gibbs_sampler_cpp")]]
Rcpp::List run_gibbs_sampler(
    const Eigen::SparseMatrix<double>& Phi,
    const Eigen::MatrixXd& Y,
    const Eigen::SparseMatrix<double>& Gx,
    const Eigen::SparseMatrix<double>& Gy,
    const Eigen::SparseMatrix<double>& Gxy,
    const Eigen::VectorXd& C,
    size_t num_iters,
    size_t num_burn_in,
    size_t num_chains,
    Rcpp::List spec,
    Rcpp::List priors,
    Rcpp::List proposal,
    Rcpp::List parallel
){

    Eigen::initParallel();
    Eigen::setNbThreads(1);

    omp_set_nested(1);
    omp_set_max_active_levels(2);

    using SpMat = Eigen::SparseMatrix<double>;


    const long num_obs = Y.rows();
    const long num_years = Y.cols();
    const long num_vertices = Phi.cols();

    SpMat PhiTPhi = Phi.transpose() * Phi;
    PhiTPhi.makeCompressed();

    Eigen::MatrixXd PhiTY = Phi.transpose() * Y;
    double YTY_sum = Y.squaredNorm();

    // 3. Parallel configuration, from the normalized `parallel` spec (R's
    //    validate_parallel already validated these; here we just read them).
    //    chain_threads is how many chains run concurrently (1 = serial) and
    //    chol_threads the inner factorization fan-out. Both default to 1, so
    //    parallelism is opt-in. The chain count comes from the num_chains
    //    argument and sizes the init states, the progress bar and the output.
    ParallelConfig config;
    config.chain_threads = Rcpp::as<int>(parallel["chain_threads"]);
    config.chol_threads  = Rcpp::as<int>(parallel["chol_threads"]);
    const uint32_t user_seed = static_cast<uint32_t>(Rcpp::as<int>(parallel["seed"]));

    SamplerContext ctx(
        PhiTPhi, PhiTY, C, Gx, Gy, Gxy,
        YTY_sum, num_iters, config, num_obs
    );

    // 4. Multiple chains init states
    std::vector<ModelState> init_states;
    init_states.reserve(num_chains);

    // Using a generator to compute different states (seeded from the user seed)
    std::mt19937 rng(user_seed);
    std::uniform_real_distribution<double> runif_kappa(0.5, 3.0); // kappa: broad spread of starts
    std::uniform_real_distribution<double> runif_sigma(0.5, 2.0); // sigma_beta
    std::uniform_real_distribution<double> runif_v(-0.7, 0.7);    // anisotropy, both directions
    std::uniform_real_distribution<double> runif_eps(0.01, 1.0);  // error variance

    for (size_t c = 0; c < num_chains; ++c) {
        ModelState st;
        st.spatial_coeffs = Eigen::MatrixXd::Zero(num_vertices, num_years);
        st.gp_mean = Eigen::VectorXd::Zero(num_vertices);

        st.spde_hyperparameters = Eigen::Vector4d(
            runif_kappa(rng),
            runif_sigma(rng),
            runif_v(rng),
            runif_v(rng)
        );
        st.error_variance = runif_eps(rng);

        init_states.push_back(st);
    }

    // 5. Creating the matrices with the relevant patterns
    SpMat matrix_1ring = (Gx.cwiseAbs() + Gy.cwiseAbs() + Gxy.cwiseAbs());
    SpMat matrix_2ring = matrix_1ring * matrix_1ring;
    matrix_2ring.makeCompressed();

    // 5b. Translate the normalized record spec (already validated in R) into
    //     plain C++ once, here on the main thread.
    std::vector<RecordSpec> specs;
    specs.reserve(spec.size());
    for (R_xlen_t i = 0; i < spec.size(); ++i) {
        Rcpp::List e = spec[i];
        RecordSpec rs;
        rs.field   = Rcpp::as<std::string>(e["field"]);
        rs.name    = Rcpp::as<std::string>(e["name"]);
        rs.reducer = Rcpp::as<std::string>(e["reducer"]);
        rs.shape   = Rcpp::as<std::string>(e["shape"]);
        rs.rows    = Rcpp::as<std::vector<int>>(e["rows"]);
        rs.cols    = Rcpp::as<std::vector<int>>(e["cols"]);
        rs.nrow    = Rcpp::as<size_t>(e["nrow"]);
        rs.ncol    = Rcpp::as<size_t>(e["ncol"]);
        rs.thin    = Rcpp::as<size_t>(e["thin"]);
        rs.burnin  = Rcpp::as<bool>(e["burnin"]);
        specs.push_back(std::move(rs));
    }

    // 5c. Translate the normalized prior spec (already validated in R) into
    //     plain C++ once, here on the main thread. The per-chain configure
    //     lambda below reads only these POD fields, never the Rcpp::List.
    PriorSpec pr;
    {
        Rcpp::List mu     = priors["mu"];
        Rcpp::List sigma2 = priors["sigma2"];
        Rcpp::List theta  = priors["theta"];
        pr.mu_mean      = Rcpp::as<Eigen::VectorXd>(mu["mean"]);
        pr.mu_prec       = Rcpp::as<Eigen::SparseMatrix<double>>(mu["prec"]);
        pr.sigma2_shape = Rcpp::as<double>(sigma2["shape"]);
        pr.sigma2_rate  = Rcpp::as<double>(sigma2["rate"]);
        pr.theta_type   = Rcpp::as<std::string>(theta["type"]);
        pr.lambda_kappa = Rcpp::as<double>(theta["lambda_kappa"]);
        pr.lambda_sigma = Rcpp::as<double>(theta["lambda_sigma"]);
        pr.lambda_v     = Rcpp::as<double>(theta["lambda_v"]);  // NA->NaN for EG
        pr.prec_v       = Rcpp::as<double>(theta["prec_v"]);    // NA->NaN for PC
    }

    // Creating the matrices for analyzing the patterns
    SpMat mu_pattern = pr.mu_prec.cwiseAbs() + matrix_2ring;
    SpMat asis_pattern = pr.mu_prec.cwiseAbs() + PhiTPhi.cwiseAbs();
    SpMat mh_pattern = matrix_2ring + PhiTPhi.cwiseAbs();

    mu_pattern.makeCompressed();
    asis_pattern.makeCompressed();
    mh_pattern.makeCompressed();

    // 5d. Translate the normalized proposal spec (validated in R) into plain
    //     C++ once, on the main thread, like the record and prior specs above.
    ProposalSpec pp;
    {
        pp.type   = Rcpp::as<std::string>(proposal["type"]);
        Eigen::MatrixXd cov = Rcpp::as<Eigen::MatrixXd>(proposal["cov"]);
        pp.cov    = cov;                                       // R guarantees 4x4
        pp.warmup = static_cast<size_t>(Rcpp::as<int>(proposal["warmup"]));
    }

    // 6. ChainRunner
    uint64_t base_seed = user_seed;
    ChainRunner runner(ctx, init_states, base_seed, num_iters, num_burn_in);

    // The progress bar is driven only by the lead OpenMP thread (thread 0), so
    // size it to that thread's workload. Under schedule(static) thread 0 runs
    // ceil(num_chains / chain_threads) chains: one when every chain has its own
    // thread, all of them when the run is serial. Chains on the other threads
    // advance concurrently, so the lead thread's progress tracks the wall-clock.
    const int chains_on_lead =
        (static_cast<int>(num_chains) + config.chain_threads - 1) / config.chain_threads;
    Progress p(static_cast<unsigned long>(num_iters) * chains_on_lead, true);

    runner.configure([&](GibbsEngine& engine) {
        // mu prior: shared by the centered and ASIS updates (same mean + var).
        engine.add_step(std::make_unique<MuCenteredStep>(pr.mu_mean, pr.mu_prec, mu_pattern));
        engine.add_step(std::make_unique<AsisStep>(pr.mu_mean, pr.mu_prec, asis_pattern));

        // theta prior: EG (exponential/Gaussian) or PC (penalized complexity).
        // The two share lambda_kappa / lambda_sigma but differ on the anisotropy
        // term (EG: Gaussian precision prec_v; PC: rate lambda_v).
        std::unique_ptr<ThetaPrior> theta_prior;
        if (pr.theta_type == "pc")
            theta_prior = std::make_unique<PCPrior>(pr.lambda_kappa, pr.lambda_v, pr.lambda_sigma);
        else
            theta_prior = std::make_unique<EGPrior>(pr.lambda_kappa, pr.lambda_sigma, pr.prec_v);

        engine.add_step(std::make_unique<BlockMHStep>(
            std::move(theta_prior),
            make_proposal(pp, num_burn_in),
            mh_pattern
        ));

        engine.add_step(std::make_unique<Sigma2Step>(pr.sigma2_shape, pr.sigma2_rate));

        // Recorders: one per normalized record spec entry. R already validated
        // and resolved field / slice / shape / result dims; here we only pick
        // the matching recorder and build its extractor. The burnin flag maps
        // to num_skip: keep burn-in -> skip 0, else skip past num_burn_in.
        for (const RecordSpec& rs : specs) {
            const size_t skip = rs.burnin ? 0 : num_burn_in;

            if (rs.reducer != "none") {               // online mean/sd (Welford)
                engine.add_collector(std::make_unique<SummaryRecorder>(
                    skip, rs.thin, rs.name, rs.reducer, rs.nrow, rs.ncol,
                    rbindings::make_matrix_extractor(rs.field, rs.rows, rs.cols)));
            } else if (rs.shape == "scalar") {
                engine.add_collector(std::make_unique<ScalarRecorder>(
                    num_iters, skip, rs.thin, rs.name,
                    rbindings::make_scalar_extractor(rs.field, rs.rows, rs.cols)));
            } else if (rs.shape == "vector") {
                engine.add_collector(std::make_unique<VectorRecorder>(
                    num_iters, skip, rs.thin, rs.nrow, rs.name,
                    rbindings::make_vector_extractor(rs.field, rs.rows, rs.cols)));
            } else {                                   // matrix trace
                engine.add_collector(std::make_unique<MatrixRecorder>(
                    num_iters, skip, rs.thin, rs.nrow, rs.ncol, rs.name,
                    rbindings::make_matrix_extractor(rs.field, rs.rows, rs.cols)));
            }
        }

        // OpenMP-safe modifier: Rcpp must not be called from background threads.
        engine.add_modifier([&p](const SamplerContext& c, const SamplerMemory& m, const ModelState& s) {
            if (omp_get_thread_num() == 0) {
                if (m.curr_iter % 50 == 0) {
                    Rcpp::checkUserInterrupt();
                }
                p.increment();
            }
        });
    });

    // 7. Parallel execution
    std::vector<ChainOutput> outs = runner.run();

    // 8. Return every chain to R, keyed by the spec's output names. Each entry
    //    is shaped by its recorder: scalar trace -> numeric vector, vector trace
    //    -> list of vectors, matrix trace -> list of matrices, and a reducer
    //    (mean/sd) -> a single summary matrix.
    const int n_rec = static_cast<int>(specs.size());
    Rcpp::List r_chains(static_cast<int>(num_chains));
    for (size_t i = 0; i < num_chains; ++i) {
        Rcpp::List chain(n_rec);
        Rcpp::CharacterVector chain_names(n_rec);
        for (int j = 0; j < n_rec; ++j) {
            const RecordSpec& rs = specs[j];
            if (rs.reducer != "none")
                chain[j] = Rcpp::wrap(outs[i].matrices.at(rs.name).front());
            else if (rs.shape == "matrix")
                chain[j] = Rcpp::wrap(outs[i].matrices.at(rs.name));
            else if (rs.shape == "scalar")
                chain[j] = Rcpp::wrap(outs[i].scalars.at(rs.name));
            else
                chain[j] = Rcpp::wrap(outs[i].vectors.at(rs.name));
            chain_names[j] = rs.name;
        }
        chain.names() = chain_names;
        r_chains[i] = chain;
    }

    return r_chains;
}
