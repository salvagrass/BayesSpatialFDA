// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <memory>

#include "MatrixAssembler/SPDEAssembler.hpp"
#include "MatrixAssembler/PlanarAssembler.hpp"
#include "MatrixAssembler/SphericalAssembler.hpp"

// [[Rcpp::export(name = ".build_spde_matrices_cpp")]]
Rcpp::List build_spde_matrices_cpp(
    const Eigen::MatrixXd &V,
    const Eigen::MatrixXi &F,
    const std::string &type
) {
    std::unique_ptr<SPDEAssembler> assembler;

    if (type == "planar") {
        assembler = std::make_unique<PlanarAssembler>(V, F);
    } else if (type == "spherical") {
        assembler = std::make_unique<SphericalAssembler>(V, F);
    } else {
        Rcpp::stop("Unknown assembler type: '" + type + "'. Use 'planar' or 'spherical'.");
    }

    assembler->assemble_matrices();

    return Rcpp::List::create(
        Rcpp::Named("C") = assembler->get_C(),
        Rcpp::Named("K11") = assembler->get_K11(),
        Rcpp::Named("K12") = assembler->get_K12(),
        Rcpp::Named("K22") = assembler->get_K22()
    );
}