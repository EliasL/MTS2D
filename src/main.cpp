#include "Data/data_export.h"
#include "Data/param_parser.h"
#include "Simulation/protocols.h"
#include "Simulation/run_folder.h"
#include "Simulation/simulation.h"
#include <cstdlib>
#include <getopt.h>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>

namespace {
class DumpLoadError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

std::string trim(const std::string &str) {
  size_t first = str.find_first_not_of(' ');
  if (std::string::npos == first) {
    return str;
  }
  size_t last = str.find_last_not_of(' ');
  return str.substr(first, (last - first + 1));
}

void handleInputArgs(int argc, char *argv[]) {
  std::string configPath;
  std::string dumpPath;
  std::string outputPath;
  // The program will check if the folder already contains a completed
  // simulation. If the simulation is complete, the program will terminate
  // and not rerun the simulation unless forceReRun is true.
  bool forceReRun = false;
  double makeDumpAt = -1.0;
  bool resume = false;
  std::string meshPreviewPath;

  int opt;
  const option longOptions[] = {
      {"makeDumpAt", required_argument, nullptr, 1000},
      {"resume", no_argument, nullptr, 1001},
      {"preview-mesh", required_argument, nullptr, 1002},
      {nullptr, 0, nullptr, 0},
  };
  while ((opt = getopt_long(argc, argv, "c:d:o:r", longOptions, nullptr)) !=
         -1) {
    switch (opt) {
    case 'c':
      configPath = trim(optarg);
      break;
    case 'd':
      dumpPath = trim(optarg);
      break;
    case 'o':
      outputPath = trim(optarg);
      break;
    case 'r':
      forceReRun = true;
      break;
    case 1001:
      resume = true;
      break;
    case 1002:
      meshPreviewPath = optarg;
      break;
    case 1000:
      makeDumpAt = std::stod(trim(optarg));
      break;
    default:
      std::cerr << "Usage: " << argv[0]
                << " -c <Config File> -d <Dump File> [-o <Output Path>] [-r] "
                   "[--makeDumpAt <load>] or -c <Config File> --preview-mesh <VTU File>\n";
      throw std::invalid_argument("Invalid command-line arguments");
    }
  }
  if (!meshPreviewPath.empty()) {
    // Mesh preview takes a configuration and a VTU destination outside the run
    // and resume modes.
    if (optind != argc || configPath.empty() || !dumpPath.empty() || !outputPath.empty() ||
        resume || forceReRun || makeDumpAt != -1.0) {
      throw std::invalid_argument("--preview-mesh requires only -c and a VTU destination.");
    }
    previewInitialMesh(parseConfigFile(configPath), meshPreviewPath);
    return;
  }
  if (optind < argc) {
    // Managed run folders and explicit configuration, dump, or output paths are
    // separate entry points.
    if (optind + 1 != argc || !configPath.empty() || !dumpPath.empty() || !outputPath.empty())
      throw std::invalid_argument("Use one run folder or explicit -c/-d/-o arguments");
    runSimulationFolder(argv[optind], resume, makeDumpAt);
    return;
  }
  if (resume) throw std::invalid_argument("--resume requires a run folder");

  // Check if dumpPath is provided
  if (!dumpPath.empty()) {
    auto sPtr = std::make_shared<Simulation>(); // Create a shared pointer to
                                                // a new Simulation object

    if (!configPath.empty()) { // Check if configPath is provided
      std::cout << "Overwriting simulation settings using\n - " << configPath
                << '\n';
    } else {
      // Try to find configPath in the same folder as dumpPath
      configPath = searchForConfig(dumpPath);
      if (configPath.empty()) { // If no configPath is found
        // Technically, we don't need a config file, since we can use the
        // settings from the dump, but to force the user to always keep a
        // config file in the folder, we throw an error here by design.
        std::cerr << "Error! No config provided or found in the same folder as "
                     "the dump file.\n";
        throw std::invalid_argument("No configuration provided or found");
      }
    }
    // Load and resume the simulation using the provided or found configPath
    try {
      Simulation::loadSimulation(*sPtr, dumpPath, configPath, outputPath,
                                 forceReRun);
    } catch (const cereal::Exception &error) {
      throw DumpLoadError("Failed to load dump " + dumpPath + ": " +
                          error.what());
    }

    std::cout << "Resuming simulation using " << dumpPath << '\n'
              << " - Config File: " << sPtr->config.name << '\n'
              << " - Data Path: " << sPtr->dataPath << '\n'
              << sPtr->config << '\n'
              << " - Current Load: " << sPtr->mesh.load << '\n';
    if (makeDumpAt > sPtr->mesh.load) {
      std::cout << "Making dump at: " << makeDumpAt << '\n';
    }
    std::cout << std::endl;
    runSimulationProtocol(sPtr->config, sPtr->dataPath, sPtr,
                            makeDumpAt); // Run the simulation protocol

    // If dumpPath is not provided but configPath is
  } else {
    if (configPath.empty()) {
      // Try to find configPath in the same folder as dumpPath
      configPath = searchForConfig(dumpPath);
      if (configPath.empty()) { // If no configPath is found
        // Technically, we don't need a config file, since we can use the
        // settings from the dump, but to force the user to always keep a
        // config file in the folder, we throw an error here by design.
        std::cerr << "Error! No config provided or found in the same folder as "
                     "the dump file.\n";
        throw std::invalid_argument("No configuration provided or found");
      }
    }
    Config config = parseConfigFile(configPath); // Parse the configuration file
    config.forceReRun = forceReRun; // Set the forceReRun flag in the config

    if (outputPath.empty()) {        // If outputPath is not provided
      outputPath = findOutputPath(); // Find the output path
    }

    // Run the simulation with the provided configuration
    std::cout << "Running simulation with:\n"
              << " - Config File: " << configPath << '\n'
              << " - Data Path: " << outputPath << '\n'
              << config << std::endl;

    runSimulationProtocol(config, outputPath, nullptr,
                            makeDumpAt); // Run the simulation protocol
  }
}

} // namespace

int main(int argc, char *argv[]) {
  // MTSManager probes build capabilities with standalone flags.
  if (argc == 2 && std::string_view(argv[1]) == "--supports-constrained-delaunay") return 0;
  if (argc == 2 && std::string_view(argv[1]) == "--supports-conti-2-phase") return 0;
  if (argc == 2 && std::string_view(argv[1]) == "--supports-triangular-cubic") return 0;
  try {
    // This starts the simulation.
    handleInputArgs(argc, argv);
    // If the simulation is already complete,
    // the program will terminate:
  } catch (const SimulationAlreadyComplete &e) {
    std::cout << e.what() << std::endl;
    return EXIT_SUCCESS;
  } catch (const DumpLoadError &error) {
    std::cerr << error.what() << std::endl;
    return 2;
  } catch (const std::exception &error) {
    std::cerr << error.what() << std::endl;
    return EXIT_FAILURE;
  }
}
