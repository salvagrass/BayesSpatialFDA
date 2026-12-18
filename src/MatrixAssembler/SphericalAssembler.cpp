#include "SphericalAssembler.hpp"
#include "igl/massmatrix.h"
#include "igl/per_face_normals.h"
#include "igl/barycenter.h"
#include "igl/grad.h"
#include "igl/doublearea.h"

void SphericalAssembler::assemble_matrices(){
    igl::massmatrix(V,F,igl::MASSMATRIX_TYPE_BARYCENTRIC,C);


    // Constructing the stifness matrix on the sphere
    // We'll use a local reference basis for each triangle to have constant anisotropy vector
    int num_faces = F.rows();

    Eigen::MatrixXd N;
    Eigen::MatrixXd barycenters;

    igl::per_face_normals(V,F,N);
    igl::barycenter(V,F,barycenters);
    
    // Change of base matrices
    Eigen::MatrixXd B_east(num_faces,3),B_nord(num_faces,3);

    // Loop on the faces, for each face we compute the local reference basis
    for(int t=0;t<num_faces;t++){
        Eigen::Vector3d selected_normal = N.row(t);
        
        // The normal has to be external to the sphere
        if(barycenters.row(t).dot(selected_normal) < 0.0)
            selected_normal = -selected_normal;

        // Vector on the plane pointing east, computed as the crossprod(normal,vector pointing nord esternally)
        Eigen::Vector3d basis_east(-selected_normal(1),selected_normal(0),0.0); // (0,0,1) x normal
        if(basis_east.norm()<1e-8)
            basis_east = Eigen::Vector3d(0.0,-selected_normal(2),selected_normal(1)); // Clause to avoid dividing by zero when near the poles
        
        basis_east.normalize();
        B_east.row(t) = basis_east;
        B_nord.row(t) = selected_normal.cross(basis_east);
    }   


    // G is a 3|F| x |V| matrix, each row corresponds to a unique pair (triangle, coordinate)
    Eigen::SparseMatrix<double> G;
    igl::grad(V,F,G);

    Eigen::SparseMatrix<double> Gx = G.middleRows(0,num_faces);
    Eigen::SparseMatrix<double> Gy = G.middleRows(num_faces,num_faces);
    Eigen::SparseMatrix<double> Gz = G.middleRows(2*num_faces,num_faces);

    Eigen::VectorXd A;
    igl::doublearea(V,F,A);
    A *= 0.5;

    // Computing the transformation of the gradients
    Eigen::SparseMatrix<double> G_east,G_nord;

    G_east = B_east.col(0).asDiagonal()*Gx 
    + B_east.col(1).asDiagonal()*Gy 
    + B_east.col(2).asDiagonal()*Gz;
    
    G_nord = B_nord.col(0).asDiagonal()*Gx + 
    B_nord.col(1).asDiagonal()*Gy + 
    B_nord.col(2).asDiagonal()*Gz;


    K11 = G_east.transpose()*A.asDiagonal()*G_east;
    K12 = G_east.transpose()*A.asDiagonal()*G_nord + G_nord.transpose()*A.asDiagonal()*G_east;
    K22 = G_nord.transpose()*A.asDiagonal()*G_nord;
}