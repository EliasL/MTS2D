#pragma once

#include "Mesh/mesh.h"
#include <Eigen/Sparse>
#include <vector>

double referenceShearModulus(double beta, double bulkModulus);

enum class TangentAssembly { Full, Diagonal, Projected };

struct TangentStiffnessSystem {
  Eigen::SparseMatrix<double> stiffness;
  Eigen::VectorXd diagonal;
  double referenceVolume = 0;
  int nrFullDofs = 0;
  int nrActiveDofs = 0;
  std::vector<int> fullToActive;
  std::vector<int> activeToFull;
  bool valid = false;
};

// Differentiate the energy on the current smooth branch, with connectivity and
// lattice reductions held fixed. Remove fixed DOFs and, for an unanchored mesh,
// one node's x/y DOFs to remove uniform translations in the full system.
// Diagonal assembly keeps all free DOFs and never constructs a sparse matrix;
// ALGLIB applies that diagonal directly in physical coordinates.
// Projected assembly removes negative elemental curvature before accumulating
// the sparse preconditioner. On a periodic mesh without contact it retains
// the translations, which are regularized by the Cholesky shift.
TangentStiffnessSystem assembleTangentStiffness(
    const Mesh &mesh, TangentAssembly assembly = TangentAssembly::Full);
