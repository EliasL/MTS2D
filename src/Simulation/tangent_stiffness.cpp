// Tangent assembly adapted from Sylvain's tangent-preconditioning implementation.
#include "Simulation/tangent_stiffness.h"
#include "Simulation/energyFunctions.h"
#include "finite.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Sparse>

#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

using Eigen::Matrix2d;
using Eigen::Matrix3d;
using Eigen::SparseMatrix;
using Eigen::Triplet;
using Eigen::Vector3d;
using Eigen::VectorXd;

namespace {

// Tiny second-order automatic-differentiation type for the reduced metric
// variables (C11, C22, C12).  It gives the gradient and Hessian of one
// element's energy density without finite differences.
struct SecondOrderScalar {
  double value = 0.0;
  Vector3d gradient = Vector3d::Zero();
  Matrix3d hessian = Matrix3d::Zero();

  SecondOrderScalar() = default;
  SecondOrderScalar(double value_) : value(value_) {}

  static SecondOrderScalar variable(double value, int derivativeIndex) {
    SecondOrderScalar out(value);
    out.gradient[derivativeIndex] = 1.0;
    return out;
  }
};

SecondOrderScalar operator+(const SecondOrderScalar &a,
                            const SecondOrderScalar &b) {
  SecondOrderScalar out;
  out.value = a.value + b.value;
  out.gradient = a.gradient + b.gradient;
  out.hessian = a.hessian + b.hessian;
  return out;
}

SecondOrderScalar operator-(const SecondOrderScalar &a,
                            const SecondOrderScalar &b) {
  SecondOrderScalar out;
  out.value = a.value - b.value;
  out.gradient = a.gradient - b.gradient;
  out.hessian = a.hessian - b.hessian;
  return out;
}

SecondOrderScalar operator*(const SecondOrderScalar &a,
                            const SecondOrderScalar &b) {
  SecondOrderScalar out;
  out.value = a.value * b.value;
  out.gradient = a.gradient * b.value + b.gradient * a.value;
  out.hessian = a.hessian * b.value + b.hessian * a.value +
                a.gradient * b.gradient.transpose() +
                b.gradient * a.gradient.transpose();
  return out;
}

SecondOrderScalar pow(const SecondOrderScalar &x, double exponent) {
  SecondOrderScalar out;
  out.value = std::pow(x.value, exponent);
  const double first = exponent * std::pow(x.value, exponent - 1.0);
  const double second =
      exponent * (exponent - 1.0) * std::pow(x.value, exponent - 2.0);
  out.gradient = first * x.gradient;
  out.hessian = first * x.hessian + second * x.gradient * x.gradient.transpose();
  return out;
}

SecondOrderScalar log(const SecondOrderScalar &x) {
  SecondOrderScalar out;
  out.value = std::log(x.value);
  out.gradient = x.gradient / x.value;
  out.hessian =
      x.hessian / x.value -
      (x.gradient * x.gradient.transpose()) / (x.value * x.value);
  return out;
}

struct MetricEnergyDerivatives {
  Vector3d gradient = Vector3d::Zero();
  Matrix3d hessian = Matrix3d::Zero();
};

// Differentiate the shared constitutive energy in reduced-metric variables,
// then assemble the nodal tangent through F -> C -> C_R.
MetricEnergyDerivatives metricEnergyDerivatives(double C11, double C22,
                                                double C12, double beta,
                                                double K, double noise,
                                                bool triangularCubic = false) {
  const SecondOrderScalar c11 = SecondOrderScalar::variable(C11, 0);
  const SecondOrderScalar c22 = SecondOrderScalar::variable(C22, 1);
  const SecondOrderScalar c12 = SecondOrderScalar::variable(C12, 2);

  const SecondOrderScalar phi = triangularCubic
      ? TriangularCubicPotential::energyDensity(c11, c22, c12, K, noise)
      : ContiPotential::energyDensityFormula(c11, c22, c12, beta, K, noise);

  MetricEnergyDerivatives out;
  out.gradient = phi.gradient;
  out.hessian = phi.hessian;
  return out;
}

Vector3d reducedMetricVariation(const Matrix2d &F, const Matrix2d &map,
                                const Matrix2d &dF) {
  const Matrix2d dC = dF.transpose() * F + F.transpose() * dF;
  const Matrix2d dC_R = map.transpose() * dC * map;
  return Vector3d(dC_R(0, 0), dC_R(1, 1), dC_R(0, 1));
}

Vector3d reducedMetricSecondVariation(const Matrix2d &map,
                                      const Matrix2d &dF_a,
                                      const Matrix2d &dF_b) {
  const Matrix2d d2C = dF_a.transpose() * dF_b + dF_b.transpose() * dF_a;
  const Matrix2d d2C_R = map.transpose() * d2C * map;
  return Vector3d(d2C_R(0, 0), d2C_R(1, 1), d2C_R(0, 1));
}

Matrix2d nodalDeformationGradientDerivative(const TElement &element,
                                            int localNode,
                                            int component) {
  Matrix2d dF = Matrix2d::Zero();
  dF.row(component) = element.dN_dX.row(localNode);
  return dF;
}

// Project in deformation-gradient coordinates, before the map to nodal DOFs.
// Clamping a nodal stiffness would depend on the triangle's shape.
bool projectedElementStiffness(const TElement &element, const Matrix2d &metricMap,
                               const MetricEnergyDerivatives &derivatives,
                               Eigen::Matrix<double, 6, 6> &stiffness) {
  std::array<Matrix2d, 4> basis;
  Eigen::Matrix<double, 3, 4> metricJacobian;
  for (int i = 0; i < 4; ++i) {
    basis[i].setZero();
    basis[i].data()[i] = 1;
    metricJacobian.col(i) = reducedMetricVariation(element.F, metricMap, basis[i]);
  }
  Eigen::Matrix4d tangent = metricJacobian.transpose() * derivatives.hessian * metricJacobian;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j <= i; ++j) {
      tangent(i, j) += derivatives.gradient.dot(
          reducedMetricSecondVariation(metricMap, basis[i], basis[j]));
      if (!finiteValue(tangent(i, j))) return false;
    }
  }
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix4d> eig(tangent);
  if (eig.info() != Eigen::Success) return false;

  Eigen::Matrix<double, 4, 6> gradientJacobian;
  for (int i = 0; i < 6; ++i) {
    const Matrix2d derivative =
        nodalDeformationGradientDerivative(element, i / 2, i % 2);
    gradientJacobian.col(i) = Eigen::Map<const Eigen::Vector4d>(derivative.data());
  }
  const Eigen::Matrix<double, 4, 6> modes = eig.eigenvectors().transpose() * gradientJacobian;
  stiffness = element.getInitArea() *
              (modes.transpose() * eig.eigenvalues().cwiseMax(0).asDiagonal() * modes);
  return true;
}

} // namespace

// Second derivative of phi(F^T F) along F = I + gamma e_x e_y^T.
double referenceShearModulus(double beta, double bulkModulus) {
  const auto derivatives = metricEnergyDerivatives(1, 1, 0, beta, bulkModulus, 1);
  return 2 * derivatives.gradient[1] + derivatives.hessian(2, 2);
}

TangentStiffnessSystem assembleTangentStiffness(const Mesh &inputMesh,
                                               TangentAssembly assembly) {
  TangentStiffnessSystem result;
  const bool diagonalOnly = assembly == TangentAssembly::Diagonal;
  const bool project = assembly == TangentAssembly::Projected;

  Mesh scratch;
  const Mesh *mesh = &inputMesh;
  if (inputMesh.getUpdateState() == Mesh::UpdateState::Dirty) {
    scratch = inputMesh;
    scratch.ensureForces();
    mesh = &scratch;
  }

  result.nrFullDofs = mesh->freeDofCount();
  result.fullToActive.assign(static_cast<size_t>(result.nrFullDofs), -1);

  std::vector<std::array<int, 2>> freeIndexFromNode(mesh->nrNodes, {-1, -1});
  mesh->forEachFreeDof([&](size_t index, const NodeId &id, int axis) {
    freeIndexFromNode[id.i][axis] = static_cast<int>(index);
  });

  // On a periodic mesh without contact, leave rigid translations in the
  // projected system. The positive Cholesky shift lifts their zero modes.
  const bool shiftOnly = project && mesh->usingPBC && mesh->indenter.radius <= 0;
  std::vector<char> removeDof(static_cast<size_t>(result.nrFullDofs), 0);
  const size_t activeNodes = mesh->activeNodeCount();
  // Select translation pins only when the sparse system removes its rigid modes
  // explicitly.
  if (!diagonalOnly && !shiftOnly && activeNodes > 0) {
    for (int axis = 0; axis < 2; ++axis) {
      const auto &ids = mesh->freeNodesByAxis[axis];
      if (ids.size() == activeNodes) {
        removeDof[freeIndexFromNode[ids.front().i][axis]] = 1;
      }
    }
  }

  for (int i = 0; i < result.nrFullDofs; ++i) {
    if (!removeDof[static_cast<size_t>(i)]) {
      result.fullToActive[static_cast<size_t>(i)] = result.nrActiveDofs++;
      result.activeToFull.push_back(i);
    }
  }

  std::vector<Triplet<double>> triplets;
  if (diagonalOnly) {
    result.diagonal = VectorXd::Zero(result.nrActiveDofs);
  } else {
    triplets.reserve(static_cast<size_t>(mesh->nrElements) * 36);
  }

  for (const TElement &element : mesh->elements) {
    const double area = element.getInitArea();
    result.referenceVolume += area;

    const Matrix2d metricMap = element.reducedMetricMap();
    const MetricEnergyDerivatives metricDerivatives = metricEnergyDerivatives(
        element.C_R(0, 0), element.C_R(1, 1), element.C_R(0, 1), element.beta,
        element.K, element.noise, element.usesTriangularCubic());

    std::array<Matrix2d, 6> dF_dof;
    std::array<Vector3d, 6> dc_dof;
    std::array<int, 6> activeDofByLocal;
    Eigen::Matrix<double, 6, 6> projected;
    // Abort the projected assembly if an element has invalid curvature or its
    // eigenproblem fails.
    if (project && !projectedElementStiffness(element, metricMap, metricDerivatives, projected)) {
      return result;
    }

    for (int localNode = 0; localNode < 3; ++localNode) {
      const auto &freeIndices = freeIndexFromNode[static_cast<size_t>(
          element.ghostNodes[localNode].referenceId.i)];
      for (int component = 0; component < 2; ++component) {
        const int localDof = 2 * localNode + component;
        if (!project) {
          dF_dof[localDof] = nodalDeformationGradientDerivative(element, localNode, component);
          dc_dof[localDof] = reducedMetricVariation(element.F, metricMap, dF_dof[localDof]);
        }

        const int fullDof = freeIndices[component];
        activeDofByLocal[localDof] = fullDof < 0 ? -1 : result.fullToActive[fullDof];
      }
    }

    for (int p = 0; p < 6; ++p) {
      const int activeP = activeDofByLocal[static_cast<size_t>(p)];
      if (activeP < 0) {
        continue;
      }

      for (int q = 0; q < 6; ++q) {
        const int activeQ = activeDofByLocal[static_cast<size_t>(q)];
        if (activeQ < 0) {
          continue;
        }
        if (diagonalOnly && activeP != activeQ) {
          continue;
        }

        if (project) {
          triplets.emplace_back(activeP, activeQ, projected(p, q));
          continue;
        }
        const Vector3d d2c_pq = reducedMetricSecondVariation(metricMap, dF_dof[p], dF_dof[q]);
        const double stiffness = area * (dc_dof[p].dot(metricDerivatives.hessian * dc_dof[q]) +
                                         metricDerivatives.gradient.dot(d2c_pq));
        if (diagonalOnly) {
          // Compare global indices: on tiny periodic meshes, different local
          // corners can refer to the same physical displacement component.
          result.diagonal[activeP] += stiffness;
        } else {
          triplets.emplace_back(activeP, activeQ, stiffness);
        }
      }
    }
  }

  if (mesh->indenter.usesPenalty()) {
    for (const NodeId &id : mesh->freeNodeIds) {
      const auto contact = mesh->indenter.contact((*mesh)[id]->pos(), mesh->load);
      if (contact.penetration <= 0) continue;
      const Matrix2d normal = contact.normal * contact.normal.transpose();
      // Within contact, differentiate k (R - d) n. At the circle centre
      // the radial direction is singular, so use its limiting normal block.
      Matrix2d hessian = CircularIndenter::stiffness * normal;
      // The tangential contact curvature is negative inside the obstacle.
      if (!project && contact.distance > 0) {
        hessian -= CircularIndenter::stiffness * (contact.penetration / contact.distance) *
                   (Matrix2d::Identity() - normal);
      }
      const auto &indices = freeIndexFromNode[id.i];
      for (int row = 0; row < 2; ++row) {
        if (indices[row] < 0) continue;
        const int activeRow = result.fullToActive[indices[row]];
        if (activeRow < 0) continue;
        if (diagonalOnly) {
          result.diagonal[activeRow] += hessian(row, row);
          continue;
        }
        for (int col = 0; col < 2; ++col) {
          if (indices[col] < 0) continue;
          const int activeCol = result.fullToActive[indices[col]];
          if (activeCol >= 0) triplets.emplace_back(activeRow, activeCol, hessian(row, col));
        }
      }
    }
  }

  if (!finiteValue(result.referenceVolume) || result.referenceVolume <= 0.0) {
    return result;
  }
  if (diagonalOnly) {
    for (int i = 0; i < result.diagonal.size(); ++i) {
      if (!finiteValue(result.diagonal[i])) {
        return result;
      }
    }
    result.valid = true;
    return result;
  }
  for (const auto &triplet : triplets) {
    if (!finiteValue(triplet.value())) {
      return result;
    }
  }

  result.stiffness =
      SparseMatrix<double>(result.nrActiveDofs, result.nrActiveDofs);
  result.stiffness.setFromTriplets(triplets.begin(), triplets.end());
  result.stiffness.makeCompressed();
  result.valid = true;
  return result;
}
