#pragma once

#include "tangent_stiffness.h"
#include "sparse_cholesky.h"
#include <optimization.h>
#include <cereal/cereal.hpp>

struct PreconditionerStatistics {
  size_t builds = 0;
  size_t reuses = 0;
  size_t fallbacks = 0;
  double buildMilliseconds = 0;
  size_t exactTangentSolves = 0;
  size_t stallRestarts = 0;
  size_t stallRecoveries = 0;
  size_t aboveTolerance = 0;

  template <class Archive> void serialize(Archive &ar) {
    ar(cereal::make_nvp("builds", builds), cereal::make_nvp("reuses", reuses),
       cereal::make_nvp("fallbacks", fallbacks),
       cereal::make_nvp("buildMilliseconds", buildMilliseconds));
    if constexpr (Archive::is_loading::value) {
      if (ar.getNodeName() == nullptr) return; // Checkpoint predates stall diagnostics.
    }
    ar(cereal::make_nvp("exactTangentSolves", exactTangentSolves),
       cereal::make_nvp("stallRestarts", stallRestarts),
       cereal::make_nvp("stallRecoveries", stallRecoveries),
       cereal::make_nvp("aboveTolerance", aboveTolerance));
  }
};

enum class PreconditionerKind { ExactTangent, Diagonal };

// The exact mode factors the projected and shifted tangent. Ignoring the
// permutation, z = L^T (u - origin) and grad_z = L^-1 grad_u. The factor
// stays fixed during each optimizer call. The mesh supplies physical forces.
// The diagonal mode stores only positive stiffness entries for ALGLIB's native
// diagonal preconditioner. It leaves displacement coordinates unchanged.
class StiffnessPreconditioner {
public:
  explicit StiffnessPreconditioner(
      SparseBackend backend = SparseCholesky::defaultBackend())
      : backend(backend), factor(backend) {}
  bool build(const Mesh &mesh, const alglib::real_1d_array &physical,
             PreconditionerKind kind = PreconditionerKind::ExactTangent);
  bool compatibleWith(
      const Mesh &mesh,
      PreconditionerKind kind = PreconditionerKind::ExactTangent) const;
  bool usesTransformedCoordinates() const {
    return kind == PreconditionerKind::ExactTangent;
  }
  const alglib::real_1d_array &diagonalValues() const { return diagonal; }
  int activeDofs() const { return tangent.nrActiveDofs; }
  double diagonalShift() const { return shift; }
  SparseBackend sparseBackend() const { return backend; }
  double maxDisplacementSinceBuild(const alglib::real_1d_array &physical) const;

  // Recenter each solve without refactorizing. In particular, a node pinned to
  // remove translations must stay at its current guess, not an older origin.
  void startAt(const alglib::real_1d_array &physical);
  void physicalToTransformed(const alglib::real_1d_array &physical,
                             alglib::real_1d_array &z) const;
  void transformedToPhysical(const alglib::real_1d_array &z,
                             alglib::real_1d_array &physical) const;
  void physicalGradientToTransformed(const alglib::real_1d_array &physicalGrad,
                                     alglib::real_1d_array &gradient) const;

private:
  TangentStiffnessSystem tangent;
  SparseBackend backend;
  SparseCholesky factor;
  Eigen::VectorXd origin;
  Eigen::VectorXd buildOrigin;
  std::array<std::vector<NodeId>, 2> freeNodesByAxis;
  int nrNodes = 0;
  size_t activeNodes = 0;
  alglib::real_1d_array diagonal;
  PreconditionerKind kind = PreconditionerKind::ExactTangent;
  double shift = 0;
  bool ready = false;
};
