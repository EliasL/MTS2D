#ifndef NODE_H
#define NODE_H
#include <ostream>
#pragma once

#include "Data/cereal_help.h"
#include <Eigen/Core>
#include <array>
#include <cereal/types/array.hpp> // Cereal serialization for std::vector
#include <stdexcept>
#include <string>
using namespace Eigen;

// 4-8 nodes per element is common. 12 elements on one node should be enough as
// a max, and should never actually occur.
#define MAX_ELEMENTS_PER_NODE 12 // Feel free to increase for debugging

/**
 * @brief Identifier for a node.
 *
 * This structure holds the indices that uniquely identify a node's
 * position within a 2D surface, as well as a flattened index for a 1D
 * representation.
 */
struct NodeId {
  int i;          // Flattened index
  Vector2i idPos; // {col, row}
  int cols;

  NodeId();
  NodeId(int row_, int col_, int cols_);
  NodeId(int i_, int cols_);

  inline int row() const { return idPos.y(); }
  inline int col() const { return idPos.x(); }

  friend std::ostream &operator<<(std::ostream &os, const NodeId &nodeId);

  template <class Archive> void serialize(Archive &ar) {
    ar(MAKE_NVP(i), MAKE_NVP(idPos), MAKE_NVP(cols));
  }
};

enum class FixedDofs { Free = 0, X = 1, Y = 2, Both = 3 };
FixedDofs parseFixedDofs(const std::string &value);

struct GhostNode;

/**
 * @brief Represents a node.
 *
 * Nodes are used to define the geometry of a surface and its physical
 * properties, such as forces applied at the node points.
 *
 * We make pos and init_pos be private variables to avoid the user
 * forgetting to update the dispacement.
 */
struct Node {
public:
  // Constructor to initialize the arrays with default values
  Node();

  // Constructor to initialize a Node with coordinates.
  Node(double x, double y);
  Node(int row, int col, int cols);
  Node(double a, int row, int col, int cols);

  NodeId id;      // The identifier for this node.
  Vector2d f;     // The force experienced by the node.
  bool fixedNode; // Both components are constrained.

  bool isFixed(int axis) const {
    return fixedNode || (partialConstraint & (1 << axis));
  }
  void fix(FixedDofs dofs) {
    if (fixedNode) return;
    partialConstraint |= static_cast<int>(dofs);
    if (partialConstraint == static_cast<int>(FixedDofs::Both)) {
      fixedNode = true;
      partialConstraint = 0;
    }
  }

  // Fixed-size arrays for element information
  // Fixed-size array for element indices
  std::array<int, MAX_ELEMENTS_PER_NODE> connectedElements;
  // Fixed-size array for node indices
  std::array<int, MAX_ELEMENTS_PER_NODE> nodeIndexInElement;

  int elementCount = 0; // Tracks the current number of elements

private:
  // Whenever we update x/y or init x/y, we also need to update u x/y,
  // therefore, we need to make these private and access them through functions.
  // Otherwise, the user might forget to update u if they change the pos
  Vector2d m_pos;     // Current state x
  Vector2d m_ref_pos; // Reference state X
  Vector2d m_u;       // Displacement u
  int partialConstraint = 0; // A single constrained component, when present.

public:
  // Set the x and y variables
  void setPos(const Vector2d &pos);
  void addPos(const Vector2d &pos);

  // Set the initial x and y variables
  void setRefPos(const Vector2d &ref_pos);

  // Set the pos using current initial pos and displacement
  void setDisplacement(const Vector2d &disp);
  void setDisplacement(int axis, double value) {
    m_u[axis] = value;
    m_pos[axis] = m_ref_pos[axis] + value;
  }

  // Adds a vector to the displacement of the node
  void addDisplacement(const Vector2d &dispChange);

  // Add a force to the node
  void addForce(const Vector2d &f);

  // Set f_x and f_y to 0
  void resetForce();

  void applyDeformation(const Matrix2d &deformation);

  // Getters, making them read-only from outside.
  const Vector2d &pos() const { return m_pos; }
  const Vector2d &ref_pos() const { return m_ref_pos; }
  const Vector2d &u() const { return m_u; }

  friend std::ostream &operator<<(std::ostream &os, const Node &node);

  friend bool compareNodesInternal(const Node &lhs, const Node &rhs,
                                   std::string *debugMsg, int tabNumber);

private:
  // Function to update displacement based on the current and initial positions.
  void updateDisplacement();

  friend class cereal::access; // Necessary to serialize private members
  template <class Archive> void serialize(Archive &ar) {
    ar(MAKE_NVP(id), MAKE_NVP(f), MAKE_NVP(fixedNode),
       MAKE_NVP(connectedElements), MAKE_NVP(nodeIndexInElement),
       MAKE_NVP(elementCount), MAKE_NVP(m_pos), MAKE_NVP(m_ref_pos),
       MAKE_NVP(m_u));
    if constexpr (Archive::is_loading::value) {
      partialConstraint = 0;
      if (ar.getNodeName() != nullptr) ar(MAKE_NVP(partialConstraint));
      // A fully fixed node cannot also carry a partial-axis constraint.
      if (partialConstraint < 0 || partialConstraint > 2 ||
          (fixedNode && partialConstraint != 0)) {
        throw std::invalid_argument("Invalid node constraints in checkpoint.");
      }
    } else if (partialConstraint != 0) {
      ar(MAKE_NVP(partialConstraint));
    }
  }

};

// Elements will not be given "real" nodes, they will only use these ghost
// nodes, which are imperfect copies of reference nodes in the matrix of "real"
// nodes in the mesh. By using GhostNodes, we can create several different
// copies of the real node, but shifted in different directions as needed to
// construct the periodic boundary.

struct GhostNode {
public:
  NodeId referenceId; // The identifier for the real node.
  Vector2i id; // {col, row} + periodic shift gives a unique value to each gn.

  Vector2d f; // The force experienced by this node.

  Vector2i periodicShift; // Shift from reference pos across the system
  Vector2d pos;           // Current state x
  Vector2d ref_pos;       // Reference state X
  Vector2d u;             // Displacement u

  GhostNode(const Node *referenceNode, Vector2i periodicShift, int cols,
            const Matrix2d &latticeBasis, const Matrix2d &currentDeformation,
            const Matrix2d &referenceDeformation = Matrix2d::Identity());

  GhostNode(const Node *referenceNode, int row, int col, int cols,
            const Matrix2d &latticeBasis, const Matrix2d &currentDeformation,
            const Matrix2d &referenceDeformation = Matrix2d::Identity());

  GhostNode(const Node *referenceNode, const Matrix2d &latticeBasis,
            const Matrix2d &deformation,
            const Matrix2d &referenceDeformation = Matrix2d::Identity());

  GhostNode(const Node *referenceNode, int row, int col, int cols,
            const Matrix2d &currentDeformation);

  GhostNode(const Node *referenceNode, const Matrix2d &deformation);

  GhostNode(const Node *referenceNode, Vector2d targetPos, int rows, int cols,
            const Matrix2d &latticeBasis, const Matrix2d &currentDeformation,
            const Matrix2d &referenceDeformation = Matrix2d::Identity());

  GhostNode(Vector2d currentPos, Vector2d referencePos);

  GhostNode()
      : referenceId(), id(Vector2i::Zero()), f(Vector2d::Zero()),
        periodicShift(Vector2i::Zero()), pos(Vector2d::Zero()),
        ref_pos(Vector2d::Zero()), u(Vector2d::Zero()) {
    referenceId.i = -1;
  }

  void updateCurrentPosition(
      const Node *referenceNode, const Matrix2d &currentDeformation,
      const Matrix2d &latticeBasis,
      const Matrix2d &referenceDeformation = Matrix2d::Identity());

  void updateReferencePosition(Vector2d new_ref_pos);
  void transformReferencePosition(Matrix2d trans,
                                  Vector2d oldAnchor = Vector2d::Zero(),
                                  Vector2d newAnchor = Vector2d::Zero());

  void applyPeriodicShift(const Vector2i &deltaShift,
                          const Matrix2d &latticeBasis,
                          const Matrix2d &currentDeformation);

  template <class Archive> void serialize(Archive &ar) {
    ar(MAKE_NVP(referenceId), MAKE_NVP(id), MAKE_NVP(f),
       MAKE_NVP(periodicShift), MAKE_NVP(pos), MAKE_NVP(ref_pos), MAKE_NVP(u));
  }

};

std::ostream &operator<<(std::ostream &os, const GhostNode &node);

/**
 * @brief Transforms a node by applying a transformation matrix.
 *
 * This function applies a linear transformation defined by a matrix to the
 * node's position.
 *
 * @param matrix The transformation matrix to apply.
 * @param n The node to transform.
 * @return The transformed node.
 */
Node transform(const Matrix2d &matrix, const Node &n);
void transformInPlace(const Matrix2d &matrix, Node &n);

/**
 * @brief Translates a node by a given displacement.
 *
 * This function adds a displacement to the node's position, with an optional
 * multiplier to scale the displacement.
 *
 * @param n The original node to be translated.
 * @param delta The displacement to apply to the node.
 * @param multiplier A scaling factor for the displacement (default is 1).
 * @return The translated node.
 */
Node translate(const Node &n, const Node &delta, double multiplier = 1);
void translateInPlace(Node &n, const Vector2d &disp, double multiplier = 1);
void translateInPlace(Node &n, double x, double y, double multiplier = 1);
void translateInPlace(Node &n, const Node &delta, double multiplier = 1);

// Overload the << operator for Vector2d
std::ostream &operator<<(std::ostream &os, const Vector2d &arr);

bool operator==(const NodeId &lhs, const NodeId &rhs);
bool operator!=(const NodeId &lhs, const NodeId &rhs);
bool operator==(const Node &lhs, const Node &rhs);
bool operator!=(const Node &lhs, const Node &rhs);
bool operator==(const GhostNode &lhs, const GhostNode &rhs);
bool operator!=(const GhostNode &lhs, const GhostNode &rhs);

#endif // NODE_H
