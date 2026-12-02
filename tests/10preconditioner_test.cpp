#include "Simulation/simulation.h"
#include "Simulation/stiffness_preconditioner.h"
#include "run/doctest.h"
#include <Eigen/Eigenvalues>
#include <cmath>
#include <algorithm>

namespace {
alglib::real_1d_array displacements(const Mesh &mesh) {
  alglib::real_1d_array u;
  u.setlength(mesh.freeDofCount());
  mesh.forEachFreeDof([&](size_t index, const NodeId &id, int axis) {
    u[index] = mesh[id]->u()[axis];
  });
  return u;
}

Eigen::VectorXd gradient(Mesh &mesh, const alglib::real_1d_array &u) {
  mesh.updateNodePositions(u.getcontent(), u.length());
  mesh.ensureForces();
  Eigen::VectorXd result(mesh.freeDofCount());
  mesh.forEachFreeDof([&](size_t index, const NodeId &id, int axis) {
    result[index] = -mesh[id]->f[axis];
  });
  return result;
}
} // namespace

TEST_CASE("Initialization is independent of solver settings and restores them") {
  std::vector<double> reference;
  for (const std::string minimizer : {"LBFGS", "CG", "FIRE"}) {
    for (const std::string mode : {"none", "exactTangent"}) {
      for (int threads : {1, 2}) {
        CAPTURE(minimizer);
        CAPTURE(mode);
        CAPTURE(threads);
        omp_set_num_threads(threads);
        Config config;
        config.setDefaultValues();
        config.rows = config.cols = 5;
        config.name = "epsrInitialization";
        config.forceReRun = true;
        config.boundary = "periodic";
        config.startLoad = 0.15;
        config.initialGuessNoise = 1e-3;
        config.nrThreads = threads;
        config.minimizer = minimizer;
        config.preconditioner = mode;
        config.epsR = 0.5;
        config.LBFGSNrCorrections = 3;
        config.LBFGSEpsg = config.LBFGSEpsf = config.LBFGSEpsx = 1;
        config.LBFGSMaxIterations = 1;
        config.showProgress = -1;
        config.writeMeshVTUs = config.writeDumps = false;
        Simulation simulation(config, "test_data", true);
        std::string original = serializeToXml(simulation.config);
        simulation.setStepLogger([](Simulation &s, void *expected) {
          CHECK(serializeToXml(s.config) == *static_cast<std::string *>(expected));
          CHECK(omp_get_max_threads() == s.config.nrThreads);
        }, &original);
        simulation.firstStep();
        CHECK(simulation.mesh.maxForce < 1e-6);
        CHECK(serializeToXml(simulation.config) == original);
        CHECK(omp_get_max_threads() == threads);
        CHECK(simulation.preconditionerStatistics().builds == 0);
        std::vector<double> current;
        simulation.mesh.saveNodeDisplacements(current);
        if (reference.empty()) {
          reference = current;
        }
        CHECK(current == reference);
      }
    }
  }
}

TEST_CASE("Tangent preconditioning defaults on and validates configuration") {
  CHECK(initializeConfig({}).preconditioner == "exactTangent");
  CHECK(initializeConfig({{"preconditioner", "none"}}).preconditioner == "none");
  CHECK(initializeConfig({{"preconditioner", "diagonal"}}).preconditioner ==
        "diagonal");
  CHECK_THROWS_AS(initializeConfig({{"preconditioner", "unknown"}}),
                  std::invalid_argument);
  CHECK_THROWS_AS(initializeConfig({{"preconditionerUpdate", "unknown"}}),
                  std::invalid_argument);
  CHECK_THROWS_AS(initializeConfig({{"preconditionerDisplacementThreshold", "0"}}),
                  std::invalid_argument);
}

TEST_CASE("Tangent preparation time is cumulative across reuse, rebuilds and resume") {
  Config config;
  config.setDefaultValues();
  config.rows = config.cols = 7;
  config.boundary = "periodic";
  config.initialGuessNoise = 1e-3;
  config.epsR = 1e-6;
  config.showProgress = -1;
  Simulation simulation(config, "", false);
  simulation.mesh.applyTransformation(getShear(0.08));
  simulation.initSolver();
  CHECK(simulation.preconditionerStatistics().buildMilliseconds == 0);
  simulation.applyLoadStepToGuess();
  simulation.addNoiseToGuess();
  simulation.minimize(false);
  const double first = simulation.preconditionerStatistics().buildMilliseconds;
  REQUIRE(first > 0);
  CHECK(simulation.preconditionerStatistics().builds == 1);
  const auto headers = getCsvHeaders(simulation);
  const auto column = std::find(headers.begin(), headers.end(), "tangent_preparation_time_s");
  REQUIRE(column != headers.end());
  const auto row = getStringVector(simulation);
  CHECK(std::stod(row[std::distance(headers.begin(), column)]) == doctest::Approx(first / 1000.0));

  simulation.applyLoadStepToGuess();
  simulation.minimize(false);
  CHECK(simulation.preconditionerStatistics().buildMilliseconds == first);
  CHECK(simulation.preconditionerStatistics().reuses == 1);
  simulation.config.preconditionerUpdate = "every";
  simulation.applyLoadStepToGuess();
  simulation.minimize(false);
  const double rebuilt = simulation.preconditionerStatistics().buildMilliseconds;
  CHECK(rebuilt > first);
  CHECK(simulation.preconditionerStatistics().builds == 2);

  Simulation restored;
  deserializeFromXml(serializeToXml(simulation), restored);
  restored.initSolver(); // Clears the factorization, but must keep cumulative diagnostics.
  CHECK(restored.preconditionerStatistics().buildMilliseconds == rebuilt);
  CHECK(restored.preconditionerStatistics().builds == 2);
  CHECK(restored.preconditionerStatistics().reuses == 1);
  CHECK(restored.preconditionerStatistics().exactTangentSolves == 3);
  restored.applyLoadStepToGuess();
  restored.minimize(false);
  const double resumed = restored.preconditionerStatistics().buildMilliseconds;
  CHECK(resumed > rebuilt);
  CHECK(restored.preconditionerStatistics().builds == 3);
  restored.config.preconditioner = "none";
  restored.applyLoadStepToGuess();
  restored.minimize(false);
  CHECK(restored.preconditionerStatistics().buildMilliseconds == resumed);
}

TEST_CASE("Assembled tangent matches finite differences of physical forces") {
  enum class Constraints { Fixed, Periodic, Mixed };
  for (auto constraints : {Constraints::Fixed, Constraints::Periodic, Constraints::Mixed}) {
    for (const auto &potential : {"contiSquare", "contiTriangular", "triangularCubic"}) {
      Mesh mesh(5, 5, 1, 0.01, constraints == Constraints::Periodic, "major", potential, 4);
      if (constraints == Constraints::Fixed) {
        mesh.fixBorderNodes();
      }
      if (constraints == Constraints::Mixed) {
        mesh.fixNodesInRow(0, FixedDofs::Y);
        mesh.fixNodesInRow(-1, FixedDofs::Y);
      }
      mesh.applyTransformation(getShear(0.08));
      mesh.ensureForces();
      const auto system = assembleTangentStiffness(mesh);
      REQUIRE(system.valid);
      if (constraints == Constraints::Mixed) {
        CHECK(system.nrActiveDofs == 39);
      }
      const auto origin = displacements(mesh);
      Eigen::VectorXd direction(system.nrActiveDofs);
      auto plus = origin;
      auto minus = origin;
      const double h = 1e-6;
      for (int i = 0; i < system.nrActiveDofs; ++i) {
        direction[i] = std::sin(i + 0.3);
        const int full = system.activeToFull[i];
        plus[full] += h * direction[i];
        minus[full] -= h * direction[i];
      }
      const Eigen::VectorXd gPlus = gradient(mesh, plus);
      const Eigen::VectorXd gMinus = gradient(mesh, minus);
      Eigen::VectorXd difference(system.nrActiveDofs);
      for (int i = 0; i < system.nrActiveDofs; ++i) {
        const int full = system.activeToFull[i];
        difference[i] = (gPlus[full] - gMinus[full]) / (2 * h);
      }
      const Eigen::VectorXd predicted = system.stiffness * direction;
      CHECK((predicted - difference).norm() / predicted.norm() < 1e-5);
    }
  }
}

TEST_CASE("Projected tangent retains stable curvature and removes negative shear curvature") {
  Mesh mesh(4, 4, 1, 0, true, "major", "contiSquare", 4);
  const auto raw = assembleTangentStiffness(mesh);
  const auto projected = assembleTangentStiffness(mesh, TangentAssembly::Projected);
  REQUIRE(raw.valid);
  REQUIRE(projected.valid);
  REQUIRE(projected.nrActiveDofs == mesh.freeDofCount());
  Eigen::MatrixXd restricted(raw.nrActiveDofs, raw.nrActiveDofs);
  for (int i = 0; i < raw.nrActiveDofs; ++i) {
    for (int j = 0; j < raw.nrActiveDofs; ++j) {
      restricted(i, j) = projected.stiffness.coeff(raw.activeToFull[i], raw.activeToFull[j]);
    }
  }
  CHECK(Eigen::MatrixXd(raw.stiffness).isApprox(restricted, 1e-12));
  Eigen::MatrixXd translations = Eigen::MatrixXd::Zero(projected.nrActiveDofs, 2);
  mesh.forEachFreeDof([&](size_t index, const NodeId &, int axis) {
    translations(projected.fullToActive[index], axis) = 1;
  });
  CHECK((projected.stiffness * translations).norm() < 1e-11);

  mesh.applyTransformation(getShear(0.30));
  const auto sheared = assembleTangentStiffness(mesh);
  const auto regularized = assembleTangentStiffness(mesh, TangentAssembly::Projected);
  REQUIRE(sheared.valid);
  REQUIRE(regularized.valid);
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> before(
      Eigen::MatrixXd(sheared.stiffness), Eigen::EigenvaluesOnly);
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> after(
      Eigen::MatrixXd(regularized.stiffness), Eigen::EigenvaluesOnly);
  REQUIRE(before.info() == Eigen::Success);
  REQUIRE(after.info() == Eigen::Success);
  CHECK(before.eigenvalues().minCoeff() < -1e-3);
  CHECK(after.eigenvalues().minCoeff() >= -1e-11);
}

TEST_CASE("Diagonal assembly matches the full tangent without its translation pins") {
  for (bool periodic : {false, true}) {
    for (const auto &potential : {"contiSquare", "contiTriangular"}) {
      Mesh mesh(5, 5, 1, 0.01, periodic, "major", potential, 4);
      if (!periodic) {
        mesh.fixBorderNodes();
      }
      mesh.applyTransformation(getShear(0.08));
      mesh.ensureForces();
      const auto full = assembleTangentStiffness(mesh);
      const auto diagonal =
          assembleTangentStiffness(mesh, TangentAssembly::Diagonal);
      REQUIRE(full.valid);
      REQUIRE(diagonal.valid);
      CHECK(diagonal.stiffness.rows() == 0);
      CHECK(diagonal.nrActiveDofs == diagonal.nrFullDofs);
      for (int i = 0; i < full.nrActiveDofs; ++i) {
        CHECK(diagonal.diagonal[full.activeToFull[i]] ==
              doctest::Approx(full.stiffness.coeff(i, i)).epsilon(1e-12));
      }
    }
  }
}

TEST_CASE("Circular penalty contact contributes radial force and curvature") {
  Mesh mesh(4, 5, false);
  mesh.fixNodesInRow(0);
  const auto baseline = assembleTangentStiffness(mesh, TangentAssembly::Diagonal);
  REQUIRE(baseline.valid);
  mesh.initializeIndenter(0.6, false);
  mesh.load = 0.1;
  mesh.markDirty();
  mesh.ensureForces();
  const auto tangent = assembleTangentStiffness(mesh, TangentAssembly::Diagonal);
  REQUIRE(tangent.valid);
  CHECK(mesh.indentationContacts == 1);
  CHECK(mesh.indentationForce == doctest::Approx(10));
  CHECK(mesh.indentationContactEnergy == doctest::Approx(0.5));
  mesh.forEachFreeDof([&](size_t index, const NodeId &id, int axis) {
    if (id.row() == 3 && id.col() == 2) {
      // At the centreline d = 0.5, so k = 100 in the normal direction
      // and -k(0.1/0.5) in the transverse direction.
      CHECK(tangent.diagonal[index] - baseline.diagonal[index] ==
            doctest::Approx(axis == 0 ? -20 : 100));
    }
  });
}

TEST_CASE("Diagonal assembly includes coincident periodic element corners") {
  Mesh mesh(1, 2, 1, 0, true, "major", "contiSquare", 4);
  mesh.applyTransformation(getShear(0.08));
  mesh.ensureForces();
  const auto diagonal =
      assembleTangentStiffness(mesh, TangentAssembly::Diagonal);
  REQUIRE(diagonal.valid);
  const auto origin = displacements(mesh);
  const double h = 1e-6;
  for (int i = 0; i < origin.length(); ++i) {
    auto plus = origin;
    auto minus = origin;
    plus[i] += h;
    minus[i] -= h;
    const auto gPlus = gradient(mesh, plus);
    const auto gMinus = gradient(mesh, minus);
    CHECK(diagonal.diagonal[i] ==
          doctest::Approx((gPlus[i] - gMinus[i]) / (2 * h)).epsilon(1e-5));
  }
}

TEST_CASE("Native diagonal preconditioner floors nonpositive curvature") {
  Mesh mesh(3, 3, 1, 0, false, "major", "contiSquare", 4);
  mesh.fixBorderNodes();
  for (auto &element : mesh.elements) {
    element.K = -100;
  }
  mesh.markDirty();
  mesh.ensureForces();
  const auto diagonal =
      assembleTangentStiffness(mesh, TangentAssembly::Diagonal);
  REQUIRE(diagonal.valid);
  REQUIRE(diagonal.diagonal.minCoeff() < 0);
  StiffnessPreconditioner preconditioner;
  REQUIRE(preconditioner.build(mesh, displacements(mesh),
                               PreconditionerKind::Diagonal));
  CHECK_FALSE(preconditioner.usesTransformedCoordinates());
  for (int i = 0; i < diagonal.nrFullDofs; ++i) {
    CHECK(preconditioner.diagonalValues()[i] > 0);
  }
}

TEST_CASE("Transformed gradient differentiates the unchanged physical energy") {
  Mesh mesh(5, 5, 1, 0.01, true, "major", "contiSquare", 4);
  mesh.applyTransformation(getShear(0.08));
  mesh.ensureForces();
  auto origin = displacements(mesh);
  StiffnessPreconditioner preconditioner;
  REQUIRE(preconditioner.build(mesh, origin));
  const auto projected = assembleTangentStiffness(mesh, TangentAssembly::Projected);
  REQUIRE(projected.valid);
  CHECK(preconditioner.diagonalShift() == doctest::Approx(1e-6 * projected.stiffness.diagonal().mean()));
  alglib::real_1d_array z;
  preconditioner.physicalToTransformed(origin, z);
  CHECK(z.length() == origin.length());
  for (int i = 0; i < z.length(); ++i) {
    z[i] = 1e-3 * std::sin(i + 0.2);
  }
  alglib::real_1d_array physical;
  preconditioner.transformedToPhysical(z, physical);
  alglib::real_1d_array roundTrip;
  preconditioner.physicalToTransformed(physical, roundTrip);
  for (int i = 0; i < z.length(); ++i) {
    CHECK(roundTrip[i] == doctest::Approx(z[i]).epsilon(1e-9));
  }
  const auto g = gradient(mesh, physical);
  alglib::real_1d_array physicalGradient;
  physicalGradient.setcontent(g.size(), g.data());
  alglib::real_1d_array transformedGradient;
  preconditioner.physicalGradientToTransformed(physicalGradient,
                                              transformedGradient);
  const double h = 1e-5;
  auto plus = z;
  auto minus = z;
  double predicted = 0;
  for (int i = 0; i < z.length(); ++i) {
    const double direction = std::cos(i + 0.1);
    plus[i] += h * direction;
    minus[i] -= h * direction;
    predicted += transformedGradient[i] * direction;
  }
  preconditioner.transformedToPhysical(plus, physical);
  gradient(mesh, physical);
  const double energyPlus = mesh.totalEnergy;
  preconditioner.transformedToPhysical(minus, physical);
  gradient(mesh, physical);
  const double energyMinus = mesh.totalEnergy;
  CHECK((energyPlus - energyMinus) / (2 * h) ==
        doctest::Approx(predicted).epsilon(1e-5).scale(1e-7));

  // Reusing the factor must not move the periodic translation anchor back to
  // the displacement at which the factor was first built.
  origin[0] += 0.2;
  origin[origin.length() / 2] -= 0.1;
  preconditioner.startAt(origin);
  preconditioner.physicalToTransformed(origin, z);
  preconditioner.transformedToPhysical(z, physical);
  for (int i = 0; i < origin.length(); ++i) {
    CHECK(physical[i] == origin[i]);
  }
}

TEST_CASE("Preconditioned and ordinary minimizers find the same elastic state") {
  for (bool periodic : {false, true}) {
    for (const auto &minimizer : {"LBFGS", "CG"}) {
      const std::string modes[] = {"none", "diagonal", "exactTangent"};
      double energies[3];
      for (int mode = 0; mode < 3; ++mode) {
        INFO("periodic=", periodic, ", minimizer=", std::string(minimizer),
             ", mode=", modes[mode]);
        Config config;
        config.setDefaultValues();
        config.rows = 7;
        config.cols = 7;
        config.boundary = periodic ? "periodic" : "fixed";
        config.minimizer = minimizer;
        config.preconditioner = modes[mode];
        config.initialGuessNoise = 1e-3;
        config.epsR = 1e-6;
        config.showProgress = -1;
        config.forceReRun = true;
        Simulation simulation(config, "", false);
        if (!periodic) {
          simulation.mesh.fixBorderNodes();
        }
        simulation.mesh.applyTransformation(getShear(0.08));
        simulation.initSolver();
        simulation.applyLoadStepToGuess();
        simulation.addNoiseToGuess();
        simulation.minimize(false);
        energies[mode] = simulation.mesh.totalEnergy;
        CHECK(simulation.mesh.maxForce < 2e-6);
        CHECK(simulation.preconditionerStatistics().fallbacks == 0);
        CHECK(simulation.preconditionerStatistics().builds == size_t(mode != 0));
        if (mode != 0) {
          simulation.applyLoadStepToGuess();
          simulation.minimize(false);
          CHECK(simulation.preconditionerStatistics().reuses == 1);
          simulation.config.preconditioner = "none";
          simulation.applyLoadStepToGuess();
          simulation.minimize(false);
          CHECK(simulation.mesh.maxForce < 2e-6);
        }
      }
      CHECK(energies[0] == doctest::Approx(energies[1]).epsilon(1e-8));
      CHECK(energies[0] == doctest::Approx(energies[2]).epsilon(1e-8));
    }
  }
}

TEST_CASE("Changing preconditioner modes clears native solver state") {
  for (bool periodic : {false, true}) {
    for (const std::string minimizer : {"LBFGS", "CG"}) {
      Config config;
      config.setDefaultValues();
      config.rows = config.cols = 5;
      config.boundary = periodic ? "periodic" : "fixed";
      config.minimizer = minimizer;
      config.showProgress = -1;
      config.forceReRun = true;
      Simulation simulation(config, "", false);
      if (!periodic) {
        simulation.mesh.fixBorderNodes();
      }
      simulation.mesh.applyTransformation(getShear(0.08));
      simulation.initSolver();
      for (const std::string mode : {"diagonal", "exactTangent", "diagonal",
                                     "none", "diagonal", "none"}) {
        CAPTURE(mode);
        CAPTURE(minimizer);
        CAPTURE(periodic);
        simulation.config.preconditioner = mode;
        simulation.applyLoadStepToGuess();
        simulation.addNoiseToGuess(1e-3);
        simulation.minimize(false);
        const int expected = mode == "diagonal" ? 2 : 0;
        if (minimizer == "LBFGS") {
          CHECK(simulation.dataLink.LBFGS_state->c_ptr()->prectype == expected);
        } else {
          CHECK(simulation.dataLink.CG_state->c_ptr()->prectype == expected);
        }
        CHECK(simulation.preconditionerStatistics().fallbacks == 0);
        CHECK(simulation.mesh.maxForce < config.epsR);
      }
    }
  }
}

TEST_CASE("Tangent backend survives legacy checkpoint restart and config overrides") {
  namespace fs = std::filesystem;
  CHECK(initializeConfig({}).tangentBackend ==
        SparseCholesky::name(SparseCholesky::defaultBackend()));
  CHECK_THROWS_AS(initializeConfig({{"tangentBackend", "unknown"}}),
                  std::invalid_argument);
  if (!SparseCholesky::available(SparseBackend::Cholmod)) {
    CHECK_THROWS_AS(initializeConfig({{"tangentBackend", "cholmod"}}),
                    std::invalid_argument);
  }

  Config config;
  config.setDefaultValues();
  config.name = "backend_restart";
  config.boundary = "periodic";
  config.showProgress = -1;
  config.initialGuessNoise = 0;
  Simulation source(config, "test_data", false);
  source.initSolver();
  std::string legacy = serializeToXml(source);
  const auto begin = legacy.find("<tangentBackend>");
  const auto end = legacy.find("</tangentBackend>");
  REQUIRE(begin != std::string::npos);
  REQUIRE(end != std::string::npos);
  legacy.erase(begin, end + std::string("</tangentBackend>").size() - begin);
  const auto statsBegin = legacy.find("<exactTangentSolves>");
  const auto statsEnd = legacy.find("</aboveTolerance>");
  REQUIRE(statsBegin != std::string::npos);
  REQUIRE(statsEnd != std::string::npos);
  legacy.erase(statsBegin, statsEnd + std::string("</aboveTolerance>").size() - statsBegin);

  const fs::path folder = fs::path("test_data") / "backend_restart_inputs";
  fs::create_directories(folder);
  const auto configPath = (folder / "config.conf").string();
  {
    std::ofstream out(configPath);
    out << "name = backend_restart\nboundary = periodic\nshowProgress = -1\n"
           "initialGuessNoise = 0\n";
  }
  for (const std::string extension : {".xml", ".xml.gz"}) {
    const auto dump = (folder / ("legacy" + extension)).string();
    if (extension == ".xml.gz") {
      REQUIRE(saveCompressedGz(dump, legacy));
    } else {
      std::ofstream out(dump);
      out << legacy;
    }
    Simulation replay;
    loadFromFile(dump, replay);
    CHECK(replay.config.tangentBackend == "eigen");
    CHECK(replay.preconditionerStatistics().exactTangentSolves == 0);
    replay.initializeLoadedStateWithoutOutput();
    replay.applyDeformation({Direction::Horizontal, 1e-4});
    replay.minimize(false);
    CHECK(replay.mesh.maxForce < replay.config.epsR);

    Simulation resumed;
    Simulation::loadSimulation(resumed, dump, configPath, "test_data", true);
    CHECK(resumed.config.tangentBackend == "eigen");
    resumed.applyDeformation({Direction::Horizontal, 1e-4});
    resumed.minimize(false);
    CHECK(resumed.mesh.maxForce < resumed.config.epsR);
    Simulation restored;
    deserializeFromXml(serializeToXml(resumed), restored);
    CHECK(restored.config.tangentBackend == "eigen");
  }

  if (SparseCholesky::available(SparseBackend::Cholmod)) {
    source.config.tangentBackend = "cholmod";
    const auto dump = (folder / "cholmod.xml.gz").string();
    saveToFile(dump, source);
    Simulation restored;
    Simulation::loadSimulation(restored, dump, configPath, "test_data", true);
    CHECK(restored.config.tangentBackend == "cholmod");
    {
      std::ofstream out(configPath, std::ios::app);
      out << "tangentBackend = eigen\n";
    }
    Simulation overridden;
    Simulation::loadSimulation(overridden, dump, configPath, "test_data", true);
    CHECK(overridden.config.tangentBackend == "eigen");
  }
}
