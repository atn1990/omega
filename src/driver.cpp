// <driver.cpp>
//   Facilities for reading automata from files and processing command-line
//   options.

#include <algorithm>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/split.hpp>
#include <boost/assert.hpp>
#include <boost/dynamic_bitset.hpp>
#include <boost/program_options.hpp>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <list>
#include <map>
#include <memory>
#include <print>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Automaton.h"
#include "BuchiAutomaton.h"
#include "Debug.h"
#include "ECA.h"
#include "RabinAutomaton.h"
#include "Util.h"

// #include <string_view>
// #include <sstream>

// #include <gperftools/profiler.h>

extern int verbose;  // sets verbosity level for debugging output
// extern size_t num_threads; // number of threads to execute concurrently
extern std::string dotfile;

using namespace omega;

// Read a "u:v" pair from infile (may be stdin) and parse the input
bool ReadUV(std::istream& stream, const uint32_t alphabet, std::string& U,
            std::string& V) {
  if (!std::getline(stream, U, ':') || !std::getline(stream, V)) {
    return false;
  }

  auto pred = [alphabet](unsigned char c) {
    return std::isdigit(c) && (c - '0') < alphabet;
  };

  if (!std::all_of(U.begin(), U.end(), pred) ||
      !std::all_of(V.begin(), V.end(), pred)) {
    V.clear();
  }

  return true;
}

// Output a classification of the ECA from an input trace file
void classify(const std::string& filename) {
  // maps a trace to the rules having that trace
  std::unordered_map<std::string, std::list<uint8_t>> map;

  // sort traces according to the lowest numbered rule in its class
  // auto cmp =
  //   [&](const std::string &tr1, const std::string &tr2) {
  //     return map.find(tr1)->second.front() < map.find(tr2)->second.front();
  //   };
  // decltype(cmp)

  // maps a size of a class to a set of traces of that class size
  std::map<int, std::set<std::string>> class_map;

  std::ifstream file(filename);
  if (file.fail()) {
    std::print(std::cerr, "Could not open file: {}\n", filename);
    exit(EXIT_FAILURE);
  }

  std::string str;
  while (std::getline(file, str)) {
    if (str.front() == '#') {
      std::print("{}\n", str);
      continue;
    }

    // std::istringstream stream(str);
    const char* ptr = str.c_str();
    char* endptr = nullptr;

    uint8_t rule = std::strtol(ptr, &endptr, 10);
    std::print("{:3}: ", rule);
    // auto start = str.begin();
    // std::advance(start, endptr - ptr);
    // str.erase(str.begin(), start);

    str = endptr;

    // std::isspace is overloaded
    auto pred = [](unsigned char c) { return std::isspace(c); };

    // remove whitespace from str
    str.erase(std::remove_if(str.begin(), str.end(), pred), str.end());
    std::print("{}\n", str);

    // find the trace, inserting a new empty list if it is not present
    auto itr = map.try_emplace(str).first;

    itr->second.push_back(rule);
  }

  std::print("\n\n");
  for (auto trace : map) {
    // find the class for this size, inserting a new empty set if absent
    auto itr = class_map.try_emplace(trace.second.size()).first;
    itr->second.insert(trace.first);
  }

  // the map stores keys in ascending order, so traverse the class_map in
  // reverse to output the largest classes first
  for (auto r_itr = class_map.rbegin(); r_itr != class_map.rend(); ++r_itr) {
    std::print("Class: {}\nSize: {}\n", r_itr->first, r_itr->second.size());

    for (auto c : r_itr->second) {
      for (auto n : map.find(c)->second) {
        std::print("{:3}  ", n);
      }

      std::print("\n\n");
    }

    std::print("\n");
  }

  file.close();
}

// Convert description of a Büchi automaton from a file
std::unique_ptr<BuchiAutomaton> ReadBuchi(const std::string& filename,
                                          TransitionMap& map) {
  std::ifstream file(filename);
  if (file.fail()) {
    std::print(std::cerr, "Could not open file: {}\n", filename);
    exit(EXIT_FAILURE);
  }

  auto alphabet = 0U;
  auto states = 0U;
  auto transitions = 0U;
  [[maybe_unused]] auto count = 0U;

  boost::dynamic_bitset<> I;
  boost::dynamic_bitset<> F;

  std::string str;
  while (std::getline(file, str)) {
    if (str.front() != '#') {
      continue;
    }

    if (str == "# STATES") {
      file >> states;
      std::getline(file, str);
    } else if (str == "# ALPHABET") {
      file >> alphabet;
      std::getline(file, str);

      // optimization: use uint8_t to represent transition symbols on edges
      BOOST_ASSERT(alphabet <= UINT8_MAX + 1);
    } else if (str == "# TRANSITIONS") {
      file >> transitions;
      std::getline(file, str);
    } else if (str == "# BEGIN TRANSITIONS") {
      auto u = 0U, v = 0U, s = 0U;

      DBG(OutputType::General, std::print("# TRANSITIONS\n"));

      while (std::getline(file, str) && str != "# END TRANSITIONS") {
        // ignore empty lines
        if (str.empty()) {
          continue;
        }

        if (sscanf(str.c_str(), "%u %u %u", &u, &s, &v) != 3) {
          std::print(std::cerr, "Malformed transition: {}\n", str);
          exit(EXIT_FAILURE);
        }

        map.insert({{u, s}, v});
        DBG(OutputType::General, std::print("({}, {}) -> {}\n", u, s, v));

        count++;
      }

      DBG(OutputType::General, std::print("\n"));
    } else if (str == "# INITIAL") {
      file >> I;
      std::getline(file, str);

      DBG(OutputType::General, std::print("# INITIAL\n{}\n\n", I));
    } else if (str == "# FINAL") {
      file >> F;
      std::getline(file, str);

      DBG(OutputType::General, std::print("# FINAL\n{}\n\n", F));
    }
  }

  file.close();

  // Remove useless final states. If they're all final, don't bother.
  // if (F.count() != F.size()) {
  //   DBG(OutputType::General, std::print("# Removing useless final
  //   states\n\n")); BOOST_ASSERT(F.count() != 0);
  //   // TODO: remove useless final states
  // }

  BOOST_ASSERT(states != 0);
  BOOST_ASSERT(alphabet != 0);
  BOOST_ASSERT(transitions != 0);
  BOOST_ASSERT(count == transitions);
  BOOST_ASSERT(I.size() == states);
  BOOST_ASSERT(F.size() == states);
  BOOST_ASSERT(!I.empty());
  BOOST_ASSERT(!F.empty());

  // DBG(OutputType::General), {
  //   std::print("# STATES      {}\n", states);
  //   std::print("# ALPHABET    {}\n", alphabet);
  //   std::print("# TRANSITIONS {}\n\n", transitions);
  // });

  auto B = std::make_unique<BuchiAutomaton>(alphabet, states);
  B->Init(map);
  B->initial_states = I;
  B->final_states = F;

  DBG(OutputType::General, B->Print());

  return B;
}

// Read two Büchi automata from a file and construct the product automaton
void Intersection(const std::vector<std::string>& input) {
  TransitionMap map_A, map_B;

  auto A = ReadBuchi(input.front(), map_A);
  auto B = ReadBuchi(input.back(), map_B);
  auto output = Intersection(*A, *B);

  DBG(OutputType::Quiet, output->Print());
}

// Read two Büchi automata from a file and construct the union automaton
void DisjointUnion(const std::vector<std::string>& input) {
  TransitionMap map_A, map_B;

  auto A = ReadBuchi(input.front(), map_A);
  auto B = ReadBuchi(input.back(), map_B);
  auto output = DisjointUnion(*A, *B);

  DBG(OutputType::Quiet, output->Print());
}

void print_help(const char* name) {
  std::print("Omega Version 1.9.0 2026/07/02\n");
  std::print(
      "Copyright (c) 2011-2026, Adrian Trejo Nuñez "
      "(atrejo@andrew.cmu.edu)\n\n");
  std::print("usage: {} [options] file\n", name);
}

int main(int argc, char* argv[]) {
  namespace opt = boost::program_options;

  opt::options_description desc("All Options");
  opt::variables_map var_map;

  desc.add_options()("help,h", "Display This Information")

      ("file,f", opt::value<std::vector<std::string>>(),
       "Input File Containing Description of an Automaton")

          ("classify", opt::value<std::vector<std::string>>(),
           "Input File Traces of ECAs")

              ("swap,s", "Swap Update and Create in Safra's Algorithm")(
                  "clean,c", "Clean Up Rabin Pairs")("minimize,m",
                                                     "Minimize Rabin Automaton")

                  ("product", "Product Construction of Büchi Automata")(
                      "union", "Union Construction of Büchi Automata")

                      ("canonical", opt::value<int>()->notifier(&Canonical),
                       "Output Transition Table for Canonical DeBruijn "
                       "Automaton")(
                          "run,r", opt::value<int>(),
                          "Construct DeBruijn Elementary Cellular Automaton")(
                          "dfa", opt::value<int>(),
                          "Construct Minimal DeBruijn Automaton")(
                          "tabulate",
                          "Output Classification Table of Elementary Cellular "
                          "Automaton")("k", opt::value<int>()->default_value(1),
                                       "Parameter for Büchi Constructions")(
                          "pattern", opt::value<std::string>(),
                          "Pattern to Avoid in Büchi Constructions")

                          ("interactive,i", "Interactive Testing")(
                              "test,t", opt::value<std::string>(),
                              "Test Input from File")

                              ("outfile,o", "Output to .aut File")(
                                  "dot", opt::value<std::string>(),
                                  "Output To .dot File")
      // ("threads",
      //  opt::value<size_t>(&num_threads)->default_value(4),
      //  "Number of Threads to Execute Concurrently")
      ("verbose,v",
       opt::value<int>(&verbose)->default_value(
           std::to_underlying(OutputType::General)),
       "Verbosity Level\n  0: Outfile\n  1: Quiet\n  2: General\n  3: Debug");

  // Allow user to type:
  //   > ./driver file.aut
  // Instead of:
  //   > ./driver --file file.aut
  opt::positional_options_description p;
  p.add("file", -1);

  opt::store(
      opt::command_line_parser(argc, argv).options(desc).positional(p).run(),
      var_map);

  if (var_map.count("help")) {
    print_help(argv[0]);
    std::cout << desc << std::endl;

    std::exit(EXIT_SUCCESS);
  }

  opt::notify(var_map);

  // try {
  //   opt::store(
  //       opt::parse_config_file<char>("omega.cfg", desc), var_map);
  // } catch (const opt::reading_file& e) {
  //   std::print("Error: {}\n", e.what());
  // }

  if (var_map.count("dot")) {
    dotfile = var_map["dot"].as<std::string>();
    std::print("{}\n", dotfile);
  }

  if (var_map.count("outfile")) {
    verbose = std::to_underlying(OutputType::Outfile);
  }

  std::vector<std::string> patterns;
  if (var_map.count("pattern")) {
    boost::split(patterns, var_map["pattern"].as<std::string>(),
                 boost::is_any_of(","));
  }

  // Buchi transition function may be non-deterministic, so allow for multiple
  // transitions under the same symbol.
  TransitionMap map;

  std::unique_ptr<BuchiAutomaton> B;

  std::string filename;
  if (var_map.count("file")) {
    filename = var_map["file"].as<std::vector<std::string>>().front();
    B = ReadBuchi(filename, map);
  } else {
    auto k = std::max(var_map["k"].as<int>(), 1);

    if (var_map.count("run")) {
      Run(var_map["run"].as<int>(), k, patterns);
    } else if (var_map.count("dfa")) {
      Minimal(var_map["dfa"].as<int>(), k);
    } else if (var_map.count("tabulate")) {
      if (var_map["k"].defaulted()) {
        Tabulate();
      } else {
        Tabulate(k);
      }
    } else if (var_map.count("product")) {
      Intersection(var_map["file"].as<std::vector<std::string>>());
    } else if (var_map.count("union")) {
      DisjointUnion(var_map["file"].as<std::vector<std::string>>());
    } else if (var_map.count("classify")) {
      filename = var_map["classify"].as<std::vector<std::string>>().front();
      classify(filename);
    } else {
      print_help(argv[0]);
      std::print("must specify input file\n");
      std::cout << desc << std::endl;

      return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
  }

  DeterminizeOpts opts;
  opts.SwapUpdateCreate = var_map.count("swap");
  auto R = B->Determinize(map, opts);

  DBG(OutputType::Quiet, R->Print());

  if (var_map.count("clean")) {
    R->Clean();
  }

  if (var_map.count("minimize")) {
    R->Minimize();
  }

  BOOST_ASSERT(!R->pairs.empty());

  if (var_map.count("interactive")) {
    std::print("Interactive mode.\n");
    std::print("Enter \"u:v\" pair (EOF to stop): ");

    std::string U, V;
    while (ReadUV(std::cin, R->num_alphabet, U, V)) {
      // if input is malformed, ReadUV sets first character of V to nullptr
      if (V[0] != '\0') {
        R->TestUV(U, V);
      }

      std::print("\nEnter \"u,v\" pair (EOF to stop): ");
    }

    std::print("\n");
  }

  if (var_map.count("test")) {
    filename = var_map["test"].as<std::string>();

    std::ifstream file(filename);
    if (file.fail()) {
      std::print(std::cerr, "Could not open file: {}\n", filename);
      exit(EXIT_FAILURE);
    }

    std::string U, V;
    while (ReadUV(file, R->num_alphabet, U, V)) {
      // if input is malformed, ReadUV sets first character of V to nullptr
      if (V[0] != '\0') {
        R->TestUV(U, V);
      }

      std::print("\n");
    }

    file.close();
  }

  return EXIT_SUCCESS;
}
