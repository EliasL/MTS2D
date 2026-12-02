#include "stiffness_preconditioner.h"
#include "finite.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
Eigen::VectorXd asVector(const alglib::real_1d_array &array) {
  return Eigen::Map<const Eigen::VectorXd>(array.getcontent(), array.length());
}

bool samePattern(const Eigen::SparseMatrix<double> &a,
                 const Eigen::SparseMatrix<double> &b) {
  return a.rows() == b.rows() && a.nonZeros() == b.nonZeros() &&
         std::equal(a.outerIndexPtr(), a.outerIndexPtr() + a.outerSize() + 1,
                    b.outerIndexPtr()) &&
         (a.nonZeros() == 0 || std::equal(a.innerIndexPtr(), a.innerIndexPtr() + a.nonZeros(),
                                         b.innerIndexPtr()));
}
} // namespace

bool StiffnessPreconditioner::build(const Mesh &mesh,
                                  const alglib::real_1d_array &physical,
                                  PreconditionerKind requestedKind) {
  auto next = assembleTangentStiffness(
      mesh, requestedKind == PreconditionerKind::Diagonal ? TangentAssembly::Diagonal
                                                        : TangentAssembly::Projected);
  // An exact-tangent refresh can reuse symbolic analysis when the compressed
  // sparsity pattern is unchanged.
  const bool reuseAnalysis = ready && kind == PreconditionerKind::ExactTangent &&
      requestedKind == kind && next.valid && samePattern(tangent.stiffness, next.stiffness);
  ready = false;
  kind = requestedKind;
  shift = 0;
  tangent = std::move(next);
  // A usable preconditioner needs at least one active component and the current
  // physical vector layout.
  if (!tangent.valid || tangent.nrActiveDofs == 0 ||
      physical.length() != tangent.nrFullDofs) {
    return false;
  }

  if (kind == PreconditionerKind::Diagonal) {
    // ALGLIB requires a positive Hessian diagonal, not its inverse. Floor small
    // or negative entries so the native preconditioner remains positive.
    const double floor = 1e-8 * std::max(1.0, tangent.diagonal.cwiseAbs().maxCoeff());
    diagonal.setlength(tangent.nrFullDofs);
    for (int i = 0; i < tangent.nrFullDofs; ++i) {
      diagonal[i] = std::max(tangent.diagonal[i], floor);
    }
    ready = true;
  } else {
    const double meanDiagonal = tangent.stiffness.diagonal().mean();
    if (!finiteValue(meanDiagonal) || meanDiagonal < 0) return false;
    if (!reuseAnalysis) factor.analyzePattern(tangent.stiffness);
    const double baseShift = std::max(1e-12, 1e-6 * meanDiagonal);
    for (double multiplier : {1.0, 100.0, 10000.0}) {
      shift = multiplier * baseShift;
      if (!finiteValue(shift)) break;
      if (factor.factorize(tangent.stiffness, shift)) {
        ready = true;
        break;
      }
    }
  }
  if (!ready) {
    return false;
  }
  freeNodesByAxis = mesh.freeNodesByAxis;
  nrNodes = mesh.nrNodes;
  activeNodes = mesh.activeNodeCount();
  buildOrigin = asVector(physical);
  startAt(physical);
  return true;
}

bool StiffnessPreconditioner::compatibleWith(
    const Mesh &mesh, PreconditionerKind requestedKind) const {
  return ready && kind == requestedKind && nrNodes == mesh.nrNodes &&
         activeNodes == mesh.activeNodeCount() &&
         freeNodesByAxis == mesh.freeNodesByAxis;
}

void StiffnessPreconditioner::startAt(const alglib::real_1d_array &physical) {
  if (!ready || physical.length() != tangent.nrFullDofs) {
    throw std::invalid_argument("Invalid preconditioner origin.");
  }
  origin = asVector(physical);
}

void StiffnessPreconditioner::physicalToTransformed(
    const alglib::real_1d_array &physical, alglib::real_1d_array &z) const {
  // The forward coordinate map takes a full displacement vector and gathers its
  // active components.
  if (!ready || !usesTransformedCoordinates() ||
      physical.length() != tangent.nrFullDofs) {
    throw std::invalid_argument("Invalid physical preconditioner coordinates.");
  }
  Eigen::VectorXd active(tangent.nrActiveDofs);
  for (int i = 0; i < tangent.nrActiveDofs; ++i) {
    const int full = tangent.activeToFull[i];
    active[i] = physical[full] - origin[full];
  }
  const Eigen::VectorXd transformed = factor.toTransformed(active);
  z.setlength(tangent.nrActiveDofs);
  for (int i = 0; i < tangent.nrActiveDofs; ++i) {
    z[i] = transformed[i];
  }
}

void StiffnessPreconditioner::transformedToPhysical(
    const alglib::real_1d_array &z, alglib::real_1d_array &physical) const {
  // The inverse map takes active solver coordinates and restores the full
  // physical vector.
  if (!ready || !usesTransformedCoordinates() ||
      z.length() != tangent.nrActiveDofs) {
    throw std::invalid_argument("Invalid transformed preconditioner coordinates.");
  }
  const Eigen::VectorXd active = factor.toPhysical(asVector(z));
  physical.setlength(tangent.nrFullDofs);
  for (int i = 0; i < tangent.nrFullDofs; ++i) {
    physical[i] = origin[i];
  }
  for (int i = 0; i < tangent.nrActiveDofs; ++i) {
    const int full = tangent.activeToFull[i];
    physical[full] += active[i];
  }
}

void StiffnessPreconditioner::physicalGradientToTransformed(
    const alglib::real_1d_array &physicalGrad,
    alglib::real_1d_array &gradient) const {
  // The gradient transformation starts with a force component for every
  // physical degree of freedom in the solver layout.
  if (!ready || !usesTransformedCoordinates() ||
      physicalGrad.length() != tangent.nrFullDofs) {
    throw std::invalid_argument("Invalid physical preconditioner gradient.");
  }
  Eigen::VectorXd active(tangent.nrActiveDofs);
  for (int i = 0; i < tangent.nrActiveDofs; ++i) {
    active[i] = physicalGrad[tangent.activeToFull[i]];
  }
  // This is the chain rule for the changed coordinates, not an approximation
  // to the physical gradient. Together with the inverse coordinate map it
  // gives the optimizer a stiffness-aware physical search direction.
  active = factor.transformGradient(active);
  // ALGLIB passes a fixed-size proxy here; resizing that proxy is forbidden.
  if (gradient.length() != tangent.nrActiveDofs) {
    gradient.setlength(tangent.nrActiveDofs);
  }
  for (int i = 0; i < tangent.nrActiveDofs; ++i) {
    gradient[i] = active[i];
  }
}

double StiffnessPreconditioner::maxDisplacementSinceBuild(
    const alglib::real_1d_array &physical) const {
  const size_t xCount = freeNodesByAxis[0].size();
  const size_t yCount = freeNodesByAxis[1].size();
  const auto change = [&](size_t index) { return physical[index] - buildOrigin[index]; };
  Eigen::Vector2d mean = Eigen::Vector2d::Zero();
  if (activeNodes > 0 && xCount == activeNodes) {
    for (size_t x = 0; x < xCount; ++x) mean.x() += change(x);
    mean.x() /= activeNodes;
  }
  if (activeNodes > 0 && yCount == activeNodes) {
    for (size_t y = 0; y < yCount; ++y) mean.y() += change(xCount + y);
    mean.y() /= activeNodes;
  }

  double maximum = 0;
  size_t x = 0, y = 0;
  // Merge the two ordered node lists to measure the displacement per node.
  while (x < xCount || y < yCount) {
    const int xNode = x < xCount ? freeNodesByAxis[0][x].i : nrNodes;
    const int yNode = y < yCount ? freeNodesByAxis[1][y].i : nrNodes;
    const double dx = xNode <= yNode ? change(x++) - mean.x() : 0;
    const double dy = yNode <= xNode ? change(xCount + y++) - mean.y() : 0;
    maximum = std::max(maximum, std::sqrt(dx * dx + dy * dy));
  }
  return maximum;
}
