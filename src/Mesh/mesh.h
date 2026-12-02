#ifndef MESH_H
#define MESH_H
#pragma once

#include "Simulation/constitutive_reference.h"
#include "Data/cereal_help.h"
#include "Eigen/Core"
#include "node.h"
#include "tElement.h"
#include <array>
#include <cereal/types/vector.hpp>
#include <filesystem>
#include <string_view>
#include <type_traits>
#include <unordered_set>
#include <vector>

// The neighbours should be indexed using these defines for added readability
#define LEFT_N Vector2i(-1, 0)
#define RIGHT_N Vector2i(1, 0)
#define UP_N Vector2i(0, 1)
#define DOWN_N Vector2i(0, -1)

enum class VtuFieldLevel;

struct CircularIndenter {
  static constexpr double stiffness = 100;
  double radius = 0;
  bool projection = false;
  Vector2d unloadedTip = Vector2d::Zero();
  std::vector<NodeId> pinnedNodes;

  struct Contact {
    double penetration = 0;
    double distance = 0;
    Vector2d normal = Vector2d::Zero();
  };

  bool usesPenalty() const { return radius > 0 && !projection; }
  double samplingWindow(double spacing) const;
  Contact contact(const Vector2d &position, double depth) const;
  template <class Archive> void serialize(Archive &ar) {
    ar(MAKE_NVP(radius), MAKE_NVP(projection), MAKE_NVP(unloadedTip), MAKE_NVP(pinnedNodes));
  }
};

/**
 * @brief The Mesh class represents a 2D surface mesh of nodes.
 *
 * It tracks nodes at the surface's border, neighbors, and manages the creation
 * of triangular elements formed by neighboring nodes.
 *
 * NB: The nodes in the elements are seperate from the nodes in the mesh. This
 * means that you should modify the nodes in the mesh before creating the
 * elements. The elements will then create copies of the nodes with the
 * modifications.
 */
class Mesh {
public:
  enum class UpdateState { Dirty, Forces, Geometry, Full };
  // A matrix representing the mesh of nodes.
  // Using RowMajored makes more natural indexing:
  /*
    6   7   8
    3   4   5
    0   1   2
  */
  Matrix<Node, Dynamic, Dynamic, Eigen::RowMajor> nodes;

  // A collection of elements formed by triangles of nodes.
  // We use pointers so that the nodes in the elements can have a reference
  // to the mesh. Otherwise, we would need to set the reference at
  // initialization.
  std::vector<TElement> elements;

  // Undirected edge identified by sorted real node ids.
  struct EdgeKey {
    int nodeIdA = 0;
    int nodeIdB = 0;
    EdgeKey() = default;
    EdgeKey(int nodeId1, int nodeId2) {
      if (nodeId1 <= nodeId2) {
        nodeIdA = nodeId1;
        nodeIdB = nodeId2;
      } else {
        nodeIdA = nodeId2;
        nodeIdB = nodeId1;
      }
    }
    bool operator==(const EdgeKey &o) const noexcept {
      return nodeIdA == o.nodeIdA && nodeIdB == o.nodeIdB;
    }
  };

  struct EdgeKeyHash {
    std::size_t operator()(const EdgeKey &k) const noexcept {
      const auto hi = static_cast<uint64_t>(static_cast<uint32_t>(k.nodeIdA));
      const auto lo = static_cast<uint64_t>(static_cast<uint32_t>(k.nodeIdB));
      return static_cast<std::size_t>((hi << 32) ^ lo);
    }
  };

  using EdgeSet = std::unordered_set<EdgeKey, EdgeKeyHash>;

  // Counts accepted forward edge flips since the last counter reset.
  std::size_t totalEdgeFlipsInStep = 0;
  bool compareEdgeFlipOptions = false;
  bool minimum_transport_distance = true;
  double edgeFlipChosenMinusOtherEnergyInStep = 0.0;
  bool edgeFlipAlwaysChoseLowerEnergyInStep = true;
  // Symmetric-difference of old/new shared edges over all accepted flips
  // since the last counter reset. Its size is always even, and half of it is
  // the net number of flips needed to get from the start-of-step topology to
  // the current topology.
  EdgeSet edgeFlipDeltaSinceLastStep;

  // Nodes with both components constrained, and nodes with at least one free.
  std::vector<NodeId> fixedNodeIds;
  std::vector<NodeId> freeNodeIds;

  CircularIndenter indenter;
  double indentationForce = 0;
  double indentationContactEnergy = 0;
  int indentationContacts = 0;
  void initializeIndenter(double radius, bool projection);
  bool projectIndenterContacts(bool releasePrevious);

  // Solver coordinates are packed in component order, all free x then all free y.
  std::array<std::vector<NodeId>, 2> freeNodesByAxis;
  size_t activeNodeCount() const { return fixedNodeIds.size() + freeNodeIds.size(); }
  size_t freeDofCount() const {
    return freeNodesByAxis[0].size() + freeNodesByAxis[1].size();
  }

  template <typename Function> void forEachFreeDof(Function function) const {
    size_t index = 0;
    for (int axis = 0; axis < 2; ++axis) {
      for (const NodeId &id : freeNodesByAxis[axis]) {
        function(index++, id, axis);
      }
    }
  }

  // The characteristic dimension of the mesh.
  double a;

  // Number of rows of nodes in the mesh.
  int rows;
  // Number of columns of nodes in the mesh.
  int cols;

  // This is the number rows and columns of pairs of element in the mesh
  // Consider grouping up two and two triangular elements to form squares,
  // The number of rows and columns of this unit depends on whether or not
  // we are using periodic boundary conditions. This is useful when constructing
  // the elements.
  int ePairCols() const { return usingPBC ? cols : cols - 1; }
  int ePairRows() const { return usingPBC ? rows : rows - 1; }

  // The applied load on the mesh.
  // This variable is not used for physics. The physics are solely based on
  // the position of the boundary nodes. This value is stored for logging
  // purposes.
  double load;

  // Number of load steps taken.
  int loadSteps;

  // If we want to shear the entire mesh, we use the periodic transform, but
  // if we want to create a change in the current load without moving any of
  // the nodes, we use the periodic load (which applies only to the "distances"
  // between the periodically repeated systems).

  // We need to know how to tile the system periodically. This transformation
  // is applied to the diplacement of the periodic nodes.
  Matrix2d currentDeformation;
  // Deformation used for periodic shifts in the reference configuration.
  // Captured when setRefConfiguration() is called.
  Matrix2d referenceDeformation = Matrix2d::Identity();

  // The number of triangles created in the mesh.
  int nrElements;
  // Nr of nodes
  int nrNodes;

  // We calculate the total energy during the simulation, and the average
  // energy is useful to plot, so we keep this value here for easy access.
  double totalEnergy = 0;
  double averageEnergy = 0;
  // This might also be usefull
  double maxEnergy = 0;
  double maxForce = 0;          // Max force component in mesh.
  double averageP11 = 0;        // Reference-area average of FirstPiola[0,0]
  // Reference-area average of element PK1 P_12. PK1 is a two-point tensor:
  // its second index belongs to each element's independently assigned reference
  // map. Differently oriented element references can therefore produce
  // orientation-dependent cancellation in a raw P_12 average. It is also not
  // generally conjugate to the left-multiplicative affine shear used by
  // Simulation::applyDeformation (simple shear). For that path the exact first-order quantity
  // is the reference-area average of (P F^T)_12 = J sigma_12;
  // averageSigma12 is the simple approximation when J is close to one.
  double averageP12 = 0;
  double averageP21 = 0;        // Reference-area average of FirstPiola[1,0]
  double averageP22 = 0;        // Reference-area average of FirstPiola[1,1]
  double averageSigma11 = 0;    // Current-area average of cauchy stress[0,0]
  double averageSigma12 = 0;    // Current-area average of cauchy stress[0,1]
  double averageSigma22 = 0;    // Current-area average of cauchy stress[1,1]
  double averageSigmaTrace = 0; // Current-area average of sigma.trace()
  int maxM3Nr = 0;
  int sumM3Nr = 0;
  int maxPlasticJump = 0;
  int minPlasticJump = 0;
  std::array<int, 4> redQuadrantCounts = {0, 0, 0, 0};
  std::array<int, 4> redQuadrantFixedCounts = {0, 0, 0, 0};
  Vector2d com = {0, 0}; // Center of mass

  // Number of plastic changes is last loading step.
  int nr_elements_with_m3_change = 0;
  // Number of plastic changes during the minimization of a single step.
  int nr_elements_with_m3_changeInStep = 0;

  // Controls the standard deviation of the quenched dissorder in the mesh.
  double QDSD = 0;

  // Energy function settings used when creating elements.
  std::string energyFunction = "contiSquare";
  double bulkModulus = 4.0;
  double contiBeta = 0;
  // Basis for periodic shifts in grid coordinates.
  Matrix2d latticeBasis = Matrix2d::Identity();
  bool staggeredRows = false;

  // Flag for using periodic or fixed boundary conditions.
  bool usingPBC;

  bool meshReconnected = false;

  // Flag for diagonal meshing.
  std::string diagonal;

  // This is the number of iterations the mesh has gone through in the current
  // loading step.
  int nrMinItterations = 0;

  // This is the number of update function calls the minimuzation algorithm has
  // used in the current loading step.
  int nrMinFunctionCalls = 0;
  int nrMinItterationsSinceLastReconnect = 0;
  int nrMinFunctionCallsSinceLastReconnect = 0;

  // These are sometimes convenient to access through the mesh instead of the
  // simulation, so they are stored here as well.
  std::string simName = "defaultName";
  std::string dataPath = "";

  // the bounding rectangle of the mesh: max x, min x, max y, min y
  std::array<double, 4> bounds = {-1000000, 1000000, -1000000, 1000000};

  // Default constructor.
  Mesh();

  // Constructor to initialize the mesh with a specified number of rows,
  // columns, and characteristic dimension.
  Mesh(int rows, int cols, double a = 1, double QDSD = 0, bool usingPBC = true,
       std::string diagonal = "major",
       std::string energyFunction = "contiSquare", double bulkModulus = 4,
       bool staggerTriangularRows = true, double contiBeta = 0);

  Mesh(int rows, int cols, bool usingPBC, std::string diagonal);

  Mesh(int rows, int cols, bool usingPBC);

  // Update latticeBasis based on energyFunction and a.
  void updateLatticeBasis();
  Vector2d initialLatticePosition(int row, int col) const;

  // Overloaded indexing operator to access nodes by their NodeId.
  Node *operator[](const NodeId &id) { return &nodes(id.i); }
  // Const overloaded indexing operator to access nodes by their NodeId.
  const Node *operator[](const NodeId &id) const { return &nodes(id.i); }

  // Overloaded indexing operator to access nodes by their NodeId.
  Node *operator[](GhostNode &gn) { return &nodes(gn.referenceId.i); }

  // Overloaded indexing operator to access nodes by their NodeId.
  const Node *operator[](const GhostNode &gn) const {
    return &nodes(gn.referenceId.i);
  }

  // Determines if a node is at the border of the mesh.
  bool isFixedNode(const NodeId &n_id) const;

  // Note that this load variable is ONLY for logging. It does not affect the
  // physics of the simulation.
  // This adds a load to the mesh load variable, but also increases the
  // load steps counter. Therefore, this function should always be used
  // when increasing the load during a step.
  void addLoad(double loadChange);

  // Applies a transform to all nodes in the mesh, including the PBC.
  void applyTransformation(const Matrix2d &transformation);

  // Applies a transform to the border nodes.
  void applyTransformationToFixedNodes(const Matrix2d &transformation);

  // Applies a transform to the periodic boundary tranform.
  // (see how it affects the pos function in PeriodicNode. )
  void applyTransformationToSystemDeformation(const Matrix2d &transformation);

  // Apply translation to all nodes in the mesh.
  void applyTranslation(const Vector2d &displacement);

  // This sets the current position as the initial position of the mesh.
  void setRefConfiguration();

  // Calculates averages.
  double averageResolvedShearStress() const;

  // Fixes the border nodes in the mesh.
  void fixBorderNodes();

  // Fixes the node in the bottom left corner of the mesh.
  void fixBottomLeftCorner();

  // Fixes the nodes in a given row.
  void fixNodesInRow(int row, FixedDofs dofs = FixedDofs::Both);

  // Fixes the nodes in a given column.
  void fixNodesInColumn(int column, FixedDofs dofs = FixedDofs::Both);

  // Print element connectivity (for debugging).
  void printConnectivity(bool realId = true);

  // Retrives the node at a given position. (with PBC wrapping if applicable)
  Node *getNode(const Vector2i &rowCol);
  // Creates a ghost node at a given position. Position will not be wrapped, but
  // still use the correct reference node.
  GhostNode getGhostNode(const Vector2i &rowCol);
  // Retrives the neighbour of a node at a given direction.
  Node *getNeighbourNode(const Node &node, const Vector2i &direction);

  // Gets 4 nodes from grid
  std::array<Node *, 4> getSquareNodes(int row, int col);

  // Gets 4 nodes from grid and converts to ghost nodes
  std::array<GhostNode, 4> getSquareGhostNodes(int row, int col);

  // Calculates element indices for a given row and column
  std::pair<int, int> getElementIndices(int row, int col);

  // Similar to getSquareGhostNodes, but using elements instead of row and col
  std::array<GhostNode, 4> getElementPairNodes(const TElement &e1,
                                               const TElement &e2);

  // Creates or updates two triangular elements based on the specified diagonal
  // direction
  void createElementPair(const std::array<GhostNode, 4> &ghosts, int e1i,
                         int e2i, bool majorDiagonalOrder,
                         bool preserveNoise = false);
  void createElementPair(const std::array<const GhostNode *, 4> &ghostsPtr,
                         int e1i, int e2i, bool majorDiagonalOrder,
                         bool preserveNoise = false);
  void createElementPair(const std::array<GhostNode, 3> &e1,
                         const std::array<GhostNode, 3> &e2, int e1i, int e2i,
                         bool preserveNoise = false);
  void createElementPair(const std::array<const GhostNode *, 3> &e1,
                         const std::array<const GhostNode *, 3> &e2, int e1i,
                         int e2i, bool preserveNoise);

  // Creates triangles from neighboring nodes to form the elements of the mesh.
  void createElements();

  // When we create tElements, it's index is added to the nodes so the nodes
  // know what elements they are connected to. When we reconnect, we need to
  // remove these connections.
  void removeElementsFromNodes(int row, int col,
                               const std::vector<int> elementIndexes);

  void removeElementsFromNodes(std::vector<Node *> nodes,
                               const std::vector<int> elIndexToRemove);

  void removeElementsFromNodes(const std::vector<const GhostNode *> gNodes,
                               const std::vector<int> elIndexToRemove);

  void removeElementFromNodes(const TElement &element);

  // This reconnectes one pair of triangles (4 nodes) to have their diagonal in
  // the specified direction.
  void setDiagonal(int row, int col, bool majorDiagonalOrder);

  // This function goes through each pair of elements and checks if the pair
  // should flip their diagonal
  MTS_NOINLINE bool reconnect(bool onlyCheck = false,
                              EdgeSet *lockedEdges = nullptr);

  MTS_NOINLINE bool reconnectDelaunay();

  // This function takes two elements that should both have large angles, and
  // reconfigures the 4 nodes into two new elements that have smaller angles.
  void flipEdge(TElement &e1, TElement &e2);

  // Sometimes, the element pair will be accross the periodic boundary. This
  // case needs special care
  bool checkAndFixPeriodicElementPair(TElement &e1, TElement &e2);

  // counts the number of elements connected to a specific ghost node. This is
  // different from the number of elements connected to the reference node of
  // that ghost node
  int countConnectionsInGhostNode(const GhostNode &gn);

  // This function moves one element so that it is appropreately next to another
  // element
  void moveElementToTwin(TElement &elementToMove, const TElement &fixedElement);

  // Uses information from the nodes to recreate a mesh structure.
  void recreateElements();

  // Loops over all elements, updates them, and accumulates forces/energy.
  void updateElements();
  // Marks cached element data as stale after node changes.
  void markDirty();
  // Ensure element forces/energy are up to date.
  void ensureForces();
  // Ensure element geometry (G/angleNode) is up to date.
  void ensureGeometry();
  // Ensure full element data (cauchy stress/angles) is up to date.
  void ensureFull();
  UpdateState getUpdateState() const { return updateState; }

  // Updates the node positions using the data array.
  void updateNodePositions(const double *data, size_t length);
  // Saves node displacements into the provided buffer (x block then y block).
  void saveNodeDisplacements(std::vector<double> &displacements) const;

  struct DisplacementSnapshot {
    std::vector<double> displacements;
  };

  void captureDisplacementSnapshot(DisplacementSnapshot &snapshot) const;
  DisplacementSnapshot displacementSnapshot() const;
  double rmsDistanceToMesh(const Mesh &other, bool subtractCom = true) const;
  double rmsDistanceToDisplacementSnapshot(const DisplacementSnapshot &snapshot,
                                           bool subtractCom = true) const;

  // Loops through all elements connected to node and updates the force
  void updateNodeForce(Node &node);

  // Uses the ids in the elements to update the force on the nodes.
  void applyForceFromElementsToNodes();

  // Calculates averages and updates plastic event counters.
  MTS_NOINLINE void updateAveragesAndPlasticEvents();
  void updateForceStateAveragesAndPlasticEvents();
  // Counts plastic events without updating forces, geometry, or averages.
  void updatePlasticEventCounts();

  void updateCom();

  // Reset forces, update elements, calculate forces and energy.
  void updateMesh();

  // This function should be called at the end of each loading step to reset
  // the counters keeping track of how many times things have been called.
  // And some other stuff. Important to call after writing also.
  void resetCounters();

  void resetPastPlasticCount(bool endOfStep = true);

  void setSimNameAndDataPath(std::string name, std::string path);

  void updateBoundingBox();
  void updateAngles();
  // Rebuild per-node element connectivity from the current elements.
  void rebuildConnectivity();
  void loadInitialMesh(const std::filesystem::path &path, const std::string &sha256);

  void moveMeshSection(double minX, double minY, Vector2d disp,
                       bool moveFixed = true, bool moveFree = false);
  void moveMeshSection(double minX, double minY, Vector2d disp, bool moveFixed,
                       bool moveFree, double maxX);
  void moveMeshSection(double minX, double minY, Vector2d disp, bool moveFixed,
                       bool moveFree, double maxX, double maxY);

  void writeToVtu(std::string filename = "", bool minimizationStep = false,
                  bool useReferenceElements = false);
  MTS_NOINLINE void writeToVtu(std::string filename, bool minimizationStep,
                               VtuFieldLevel level, std::string nameSuffix = "",
                               bool useReferenceElements = false);
  std::size_t edgeFlipsFromLastStep() const;
  double freeForceL2Norm() const;

private:
  // Fills in the IDs of nodes that are not at the border.
  void m_updateFixedAndFreeNodeIds();

  // Sets the positions of nodes in the mesh based on mesh dimensions and
  // spacing.
  void m_createNodes();

  // Update elements with force/energy only (fast path).
  MTS_NOINLINE void updateElementsForces();
  void updateIndenterForces();
  // Update elements with geometry needed for reconnect (G + angleNode).
  MTS_NOINLINE void updateElementsGeometry();
  // Update elements with derived fields (F/C/m/sigma/angles).
  MTS_NOINLINE void updateElementsFull();
  void throwIfReductionExploded(const TElement &element,
                                std::string_view context) const;
  void removeElementsFromNodes(const std::array<const GhostNode *, 4> &gNodes,
                               int e1i, int e2i);
  void removeElementsFromNodes(const std::array<Node *, 4> &nodes, int e1i,
                               int e2i);

  // Creates the NodeId of a node at a given position.
  NodeId m_makeNId(int row, int col);

  // Helper function to make ghost node

  // This function automatically sets the periodic shift based on row and col
  GhostNode m_gn(const Node *n, int row, int col);
  // This function automatically sets the periodic shift based on targetPos
  GhostNode m_gn(const Node *n, const Vector2d targetPos);
  // This function uses no shift and mirrors the reference nodes position
  GhostNode m_gn(const Node *n);

  // Creates ghost nodes from reference nodes.
  std::array<GhostNode, 4>
  m_makeGhostNodes(const std::array<Node *, 4> referenceNodes, int row,
                   int col);

  // Debugging function to confirm that forces are low after reconnecting
  void checkForces(std::vector<Node *> nodes);
  void checkForces(const std::vector<GhostNode> nodes);

  // Scratch buffer for per-thread force accumulation.
  std::vector<Vector2d> forceScratch;
  int forceScratchThreads = 0;
  UpdateState updateState = UpdateState::Dirty;

  friend class cereal::access; // Necessary to serialize private members.
  template <class Archive> void serialize(Archive &ar);
};

std::ostream &operator<<(std::ostream &os, const Mesh &mesh);

/**
 * @brief Transforms all nodes in a mesh by applying a transformation matrix.
 *
 * This function applies a linear transformation defined by a matrix to the
 * node's position.
 *
 * @param matrix The transformation matrix to apply.
 * @param mesh The mesh to transform.
 */
void transform(const Matrix2d &matrix, Mesh &mesh);
// Only transform nodes in the provided list.
void transform(const Matrix2d &matrix, Mesh &mesh,
               std::vector<NodeId> nodesToTransform);

/**
 * @brief Translates all nodes in a mesh by a given displacement.
 *
 * This function adds a displacement to the node's position, with an optional
 * multiplier to scale the displacement.
 *
 * @param mesh The original node to be translated.
 * @param x The displacement in the x direction.
 * @param y The displacement in the y direction.
 */
void translate(Mesh &mesh, double x, double y);
// Only translate nodes in the provided list.
void translate(Mesh &mesh, std::vector<NodeId> nodesToTranslate, double x,
               double y);

template <class Archive> void Mesh::serialize(Archive &ar) {
  // Serialize fields using the MAKE_NVP macro.
  ar(MAKE_NVP(nodes), MAKE_NVP(elements), MAKE_NVP(fixedNodeIds),
     MAKE_NVP(freeNodeIds), MAKE_NVP(a), MAKE_NVP(rows), MAKE_NVP(cols),
     MAKE_NVP(load), MAKE_NVP(loadSteps), MAKE_NVP(currentDeformation),
     MAKE_NVP(nrElements), MAKE_NVP(nrNodes), MAKE_NVP(totalEnergy),
     MAKE_NVP(averageEnergy), MAKE_NVP(maxEnergy), MAKE_NVP(QDSD));
  ar(MAKE_NVP(referenceDeformation), MAKE_NVP(nr_elements_with_m3_change),
     MAKE_NVP(nr_elements_with_m3_changeInStep), MAKE_NVP(usingPBC),
     MAKE_NVP(nrMinItterations), MAKE_NVP(nrMinFunctionCalls),
     MAKE_NVP(nrMinItterationsSinceLastReconnect),
     MAKE_NVP(nrMinFunctionCallsSinceLastReconnect), MAKE_NVP(simName),
     MAKE_NVP(dataPath), MAKE_NVP(bounds), MAKE_NVP(energyFunction),
     MAKE_NVP(minimum_transport_distance), MAKE_NVP(bulkModulus),
     MAKE_NVP(maxM3Nr), MAKE_NVP(sumM3Nr), MAKE_NVP(maxPlasticJump),
     MAKE_NVP(minPlasticJump), MAKE_NVP(maxForce), MAKE_NVP(averageP11),
     MAKE_NVP(averageP12), MAKE_NVP(averageP21), MAKE_NVP(averageP22),
     MAKE_NVP(averageSigma11), MAKE_NVP(averageSigma12), MAKE_NVP(averageSigma22),
     MAKE_NVP(averageSigmaTrace), MAKE_NVP(com));

  if constexpr (Archive::is_loading::value) {
    if (usesTriangularReference(energyFunction)) {
      const char *field = ar.getNodeName();
      if (field == nullptr || std::string(field) != "constitutiveReference") {
        throw std::invalid_argument(
            "This triangular checkpoint predates the area-normalized reference. "
            "Resume with the original executable or start a new run.");
      }
      std::string constitutiveReference;
      ar(MAKE_NVP(constitutiveReference));
      if (constitutiveReference != "areaNormalizedTriangular") {
        throw std::invalid_argument("Unsupported triangular constitutive reference.");
      }
    }
    indenter = {};
    const char *field = ar.getNodeName();
    if (field && std::string_view(field) == "indenter") ar(MAKE_NVP(indenter));
    staggeredRows = false;
    field = ar.getNodeName();
    if (field && std::string_view(field) == "staggeredRows") ar(MAKE_NVP(staggeredRows));
    contiBeta = 0;
    field = ar.getNodeName();
    if (field && std::string_view(field) == "contiBeta") ar(MAKE_NVP(contiBeta));
    // Reject unrecognized trailing fields and staggered rows without a
    // triangular reference.
    if (ar.getNodeName() != nullptr || (staggeredRows && !usesTriangularReference(energyFunction))) {
      throw std::invalid_argument("Invalid mesh layout in checkpoint.");
    }
    updateLatticeBasis();
    rebuildConnectivity();
    m_updateFixedAndFreeNodeIds();
    totalEdgeFlipsInStep = 0;
    edgeFlipDeltaSinceLastStep.clear();
    updateState = UpdateState::Dirty;
  } else {
    if (usesTriangularReference(energyFunction)) {
      const std::string constitutiveReference = "areaNormalizedTriangular";
      ar(MAKE_NVP(constitutiveReference));
    }
    if (indenter.radius > 0) ar(MAKE_NVP(indenter));
    if (staggeredRows) ar(MAKE_NVP(staggeredRows));
    if (contiBeta != 0) ar(MAKE_NVP(contiBeta));
  }
}

// Cereal save function for matrices
// https://stackoverflow.com/questions/22884216/serializing-eigenmatrix-using-cereal-library
namespace cereal {

template <class Archive, class _Scalar, int _Rows, int _Cols, int _Options,
          int _MaxRows, int _MaxCols>
inline void save(Archive &ar,
                 const Eigen::Matrix<_Scalar, _Rows, _Cols, _Options, _MaxRows,
                                     _MaxCols> &m) {
  // Serialize matrix dimensions
  ar(cereal::make_nvp("rows", m.rows()), cereal::make_nvp("cols", m.cols()));

  // Store data as a vector for compatibility with XML/JSON
  std::vector<_Scalar> data(m.data(), m.data() + m.size());
  ar(cereal::make_nvp("data", data));
}

template <class Archive, class _Scalar, int _Rows, int _Cols, int _Options,
          int _MaxRows, int _MaxCols>
inline void
load(Archive &ar,
     Eigen::Matrix<_Scalar, _Rows, _Cols, _Options, _MaxRows, _MaxCols> &m) {
  int rows, cols;
  ar(cereal::make_nvp("rows", rows), cereal::make_nvp("cols", cols));

  // Load vector data
  std::vector<_Scalar> data;
  ar(cereal::make_nvp("data", data));

  // Resize Eigen matrix and copy data
  m.resize(rows, cols);
  std::copy(data.begin(), data.end(), m.data());
}

} // namespace cereal

bool operator==(const Mesh &lhs, const Mesh &rhs);
bool operator!=(const Mesh &lhs, const Mesh &rhs);

#endif
