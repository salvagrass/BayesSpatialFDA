#pragma once
// =====================================================================
// RBindings.hpp -- R <-> C++ glue (the "bindings" layer).
//
// Builds the extractor lambdas that specialize the generic recorders in
// GibbsSampler/GibbsHooks.hpp to a specific field + slice of ModelState.
// This is the ONE place that knows the concrete field names, so the engine
// headers stay generic and R-agnostic.
//
// A maker takes the already-validated, 0-based (field, rows, cols) from the
// normalized record spec and returns a std::function the recorder stores and
// calls once per retained draw. rows/cols are captured BY VALUE into the
// closure (they must outlive the setup scope); the current ModelState is
// passed in as an argument each call, never captured.
//
// DRY: make_matrix_extractor is the single source of truth. A vector-shaped
// slice is returned oriented as an (n x 1) matrix and a scalar as (1 x 1), so
// make_vector_extractor / make_scalar_extractor are trivial adapters over it.
// =====================================================================

#include <functional>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "GibbsSampler/SamplingUtils.hpp"   // SamplerContext, ModelState, SamplerMemory

namespace rbindings {

using ScalarFn = std::function<double(const SamplerContext&, const ModelState&, const SamplerMemory&)>;
using VectorFn = std::function<Eigen::VectorXd(const SamplerContext&, const ModelState&, const SamplerMemory&)>;
using MatrixFn = std::function<Eigen::MatrixXd(const SamplerContext&, const ModelState&, const SamplerMemory&)>;

// ---- small helpers --------------------------------------------------

// Turn "empty = all" into an explicit 0-based index list of length n.
inline std::vector<int> resolve(const std::vector<int>& idx, Eigen::Index n) {
    if (!idx.empty()) return idx;
    std::vector<int> all(static_cast<size_t>(n));
    std::iota(all.begin(), all.end(), 0);
    return all;
}

// Gather selected entries of a vector into an (k x 1) column.
inline Eigen::MatrixXd gather_col(const Eigen::VectorXd& v, const std::vector<int>& idx) {
    Eigen::MatrixXd out(idx.size(), 1);
    for (size_t i = 0; i < idx.size(); ++i) out(i, 0) = v(idx[i]);
    return out;
}

// Gather a sub-block (r and c are explicit 0-based lists).
inline Eigen::MatrixXd gather_block(const Eigen::MatrixXd& B,
                                    const std::vector<int>& r, const std::vector<int>& c) {
    Eigen::MatrixXd out(r.size(), c.size());
    for (size_t j = 0; j < c.size(); ++j)
        for (size_t i = 0; i < r.size(); ++i)
            out(i, j) = B(r[i], c[j]);
    return out;
}

// ---- the source of truth: field + slice -> MatrixXd extractor -------
// Used directly by MatrixRecorder (shape == matrix) and by SummaryRecorder
// (any shape, since it accumulates as MatrixXd). The vector/scalar adapters
// below reuse it. The index-size pattern mirrors the `shape` R computed:
// a single-element dimension collapses, so a vector slice comes back (n x 1)
// and a scalar (1 x 1).
inline MatrixFn make_matrix_extractor(const std::string& field,
                                      std::vector<int> rows, std::vector<int> cols) {
    if (field == "error_variance")
        return [](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> Eigen::MatrixXd {
            return Eigen::MatrixXd::Constant(1, 1, s.error_variance);
        };

    if (field == "new_theta")   // the MH acceptance flag (from SamplerMemory)
        return [](const SamplerContext&, const ModelState&, const SamplerMemory& m) -> Eigen::MatrixXd {
            return Eigen::MatrixXd::Constant(1, 1, m.new_theta ? 1.0 : 0.0);
        };

    if (field == "spde_hyperparameters")
        return [rows](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> Eigen::MatrixXd {
            return rows.empty() ? Eigen::MatrixXd(s.spde_hyperparameters)
                                : gather_col(s.spde_hyperparameters, rows);
        };

    if (field == "gp_mean")
        return [rows](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> Eigen::MatrixXd {
            return rows.empty() ? Eigen::MatrixXd(s.gp_mean)
                                : gather_col(s.gp_mean, rows);
        };

    if (field == "spatial_coeffs")
        return [rows, cols](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> Eigen::MatrixXd {
            const Eigen::MatrixXd& B = s.spatial_coeffs;
            if (rows.empty() && cols.empty()) return B;        // whole matrix (bulk copy)

            const bool r1 = (rows.size() == 1), c1 = (cols.size() == 1);
            if (r1 && c1)                                      // single element -> 1 x 1
                return Eigen::MatrixXd::Constant(1, 1, B(rows[0], cols[0]));
            if (r1) {                                          // a row -> oriented (|cols| x 1)
                const std::vector<int> cc = resolve(cols, B.cols());
                Eigen::MatrixXd out(cc.size(), 1);
                for (size_t j = 0; j < cc.size(); ++j) out(j, 0) = B(rows[0], cc[j]);
                return out;
            }
            if (c1) {                                          // a column -> (|rows| x 1)
                const std::vector<int> rr = resolve(rows, B.rows());
                Eigen::MatrixXd out(rr.size(), 1);
                for (size_t i = 0; i < rr.size(); ++i) out(i, 0) = B(rr[i], cols[0]);
                return out;
            }
            return gather_block(B, resolve(rows, B.rows()), resolve(cols, B.cols())); // sub-block
        };

    throw std::invalid_argument("make_matrix_extractor: unknown field '" + field + "'");
}

// ---- vector adapter: reuse the matrix extractor ---------------------
// A vector-shaped slice is (n x 1), so .col(0) is the whole thing. The return
// type is itself a (heap-allocated) VectorXd, so there is no allocation-free
// version to specialize to -- delegating to the single source of truth is the
// right default here.
inline VectorFn make_vector_extractor(const std::string& field,
                                      std::vector<int> rows, std::vector<int> cols) {
    MatrixFn m = make_matrix_extractor(field, std::move(rows), std::move(cols));
    return [m = std::move(m)](const SamplerContext& c, const ModelState& s,
                              const SamplerMemory& mem) -> Eigen::VectorXd {
        return m(c, s, mem).col(0);
    };
}

// ---- scalar maker: specialized to avoid any allocation --------------
// A scalar record is a single double each draw. Unlike the vector/matrix
// makers, whose Eigen return types must allocate anyway, the scalar path can
// return the value directly -- so we do NOT delegate to make_matrix_extractor
// (which would build a throwaway 1x1 MatrixXd every sweep). This maker feeds
// ScalarRecorder, whose observe() runs on every retained iteration, and the
// sampling loop in this codebase is kept allocation-free by design. The small
// duplication of the field dispatch is the deliberate price for that.
inline ScalarFn make_scalar_extractor(const std::string& field,
                                      std::vector<int> rows, std::vector<int> cols) {
    if (field == "error_variance")
        return [](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> double {
            return s.error_variance;
        };

    if (field == "new_theta")   // the MH acceptance flag (from SamplerMemory)
        return [](const SamplerContext&, const ModelState&, const SamplerMemory& m) -> double {
            return m.new_theta ? 1.0 : 0.0;
        };

    // Indexed scalars: R guarantees a scalar shape collapses every dimension,
    // so each present index list holds exactly one (0-based) entry.
    if (field == "spde_hyperparameters") {
        const int i = rows.at(0);
        return [i](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> double {
            return s.spde_hyperparameters(i);
        };
    }

    if (field == "gp_mean") {
        const int i = rows.at(0);
        return [i](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> double {
            return s.gp_mean(i);
        };
    }

    if (field == "spatial_coeffs") {
        const int r = rows.at(0), c = cols.at(0);
        return [r, c](const SamplerContext&, const ModelState& s, const SamplerMemory&) -> double {
            return s.spatial_coeffs(r, c);
        };
    }

    throw std::invalid_argument("make_scalar_extractor: unknown field '" + field + "'");
}

} // namespace rbindings
