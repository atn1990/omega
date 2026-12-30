// <ECA.cpp>
//   Functions to construct and test properties of Büchi automata.

#include "ECA.h"

#include <algorithm>
#include <boost/assert.hpp>
#include <boost/dynamic_bitset.hpp>
#include <cstdlib>
#include <format>
#include <memory>
#include <optional>
#include <print>
#include <queue>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Automaton.h"
#include "BuchiAutomaton.h"
#include "Debug.h"
#include "Util.h"

#define DE_BRUIJN_SIZE 4
#define DE_BRUIJN_TRANSITIONS 8
#define DE_BRUIJN_ALPHABET 2

#define ECA_SIZE 10
#define ECA_ALPHABET 4
#define ECA_INITIAL 0

namespace std {

template <>
struct formatter<omega::ShiftType> {
  constexpr auto parse(format_parse_context& ctx) {
    return ctx.begin();
  }

  auto format(const omega::ShiftType& s, format_context& ctx) const {
    if (s == omega::ShiftType::Left) {
      return format_to(ctx.out(), "Left");
    } else if (s == omega::ShiftType::Right) {
      return format_to(ctx.out(), "Right");
    } else {
      return format_to(ctx.out(), "Unknown");
    }
  }
};

}  // namespace std

namespace omega {

// Print the rule table of an elementary cellular automaton
void RuleTable(int_type rule) {
  std::print("# RuleTable({})\n", rule);

  // 8 transitions in total
  for (auto i = 0U; i < DE_BRUIJN_TRANSITIONS; i++) {
    std::print("{:03b} = {}\n", i, map_bit(rule, i));
  }

  std::print("\n");
}

struct GlobalMapOpts {
  bool full = true;
  bool negated = false;
};

// Constructs a Büchi automaton that verifies the global map for a given pair of
// tracks
//   rule: the ECA rule number
//      k: the number of tracks
//   pair: indicates which tracks evolve under the global map
//   opts: indicates some options for constructing the automaton
std::unique_ptr<BuchiAutomaton> GlobalMap(
    int_type rule, int_type k, int_pair pair,
    GlobalMapOpts opts = GlobalMapOpts()) {
  BOOST_ASSERT_MSG(pair.first < k, "Track index 'pair.first' is out of bounds");
  BOOST_ASSERT_MSG(pair.second < k,
                   "Track index 'pair.second' is out of bounds");
  BOOST_ASSERT_MSG(pair.first != pair.second,
                   "Track indices in 'pair' must be different");

  // S = 2^k, N = 10
  auto num_states = ECA_SIZE;
  if (!opts.full) {
    num_states--;
  }

  auto M = std::make_unique<BuchiAutomaton>(std::exp2(k), num_states);

  DBG(OutputType::General, {
    std::print("# GlobalMap(");
    if (opts.negated) {
      std::print("x{} -/> x{})", pair.first, pair.second);
    } else {
      std::print("x{} --> x{})", pair.first, pair.second);
    }
    std::print("  N = {}, k = {}, S = 2^k = {}\n\n", num_states, k,
               M->num_alphabet);
  });

  auto type = boost::get(boost::vertex_name, M->graph);
  auto label = boost::get(boost::edge_name, M->graph);

  // If negated == true, then full must be true as well, since the negated
  // automaton requires a crash state to be present
  BOOST_ASSERT_MSG(
      opts.negated ? opts.full : true,
      "If 'opts.negated' is true, then 'opts.full' must also be true");

  // Crash state (omitted if opts.full == false)
  // If opts.negated == true, then it is a final state
  graph_t::vertex_descriptor crash;
  if (opts.full) {
    crash = boost::vertex(ECA_SIZE - 1, M->graph);

    if (opts.negated) {
      M->final_states.set(ECA_SIZE - 1);
      type[crash] = NodeType::Final;
    } else {
      type[crash] = NodeType::None;
    }

    // Absorbing state, so add an edge for every symbol to itself
    for (auto i = 0UL; i < M->num_alphabet; i++) {
      auto [e, added] = boost::add_edge(crash, crash, M->graph);
      label[e] = i;
    }
  }

  // Initial state
  auto initial = boost::vertex(0, M->graph);
  type[initial] = NodeType::Initial;
  M->initial_states.set(0);

  auto width = binary_digits(M->num_alphabet - 1);
  DBG(OutputType::Debug, std::print("# width = {}\n", width));

  // There are 4 "initial" states of the form 0:x2:y2
  for (auto i = 0U; i < M->num_alphabet; i++) {
    // decompose i into two bits x2:y2
    auto x2 = map_bit(i, pair.first);
    auto y2 = map_bit(i, pair.second);

    // The numbering of states corresponds to the binary representation of its
    // component bits, accounting for the initial state
    auto u = boost::vertex(compose_3(0, x2, y2) + 1, M->graph);

    DBG(OutputType::Debug,
        std::print("*  {:0{}b}  -->  [0{} {}]\n", i, width, x2, y2));

    auto [e, b] = boost::add_edge(initial, u, M->graph);
    label[e] = i;
  }

  DBG(OutputType::Debug, std::print("\n"));

  // There are 8 possible combinations of x1:x2:y2 in total
  for (auto i = 0U; i < ECA_SIZE - 2; i++) {
    auto u = boost::vertex(i + 1, M->graph);

    // decompose i into three bits x1:x2:y2
    auto x1 = get_bit(i, 2);
    auto x2 = get_bit(i, 1);
    auto y2 = get_bit(i, 0);

    // 4 possible combinations of x3:y3
    for (auto j = 0U; j < M->num_alphabet; j++) {
      // decompose j into two bits x3:y3
      auto x3 = get_bit(j, pair.first);
      auto y3 = get_bit(j, pair.second);
      auto v = boost::vertex(compose_3(x2, x3, y3) + 1, M->graph);

      DBG(OutputType::Debug,
          std::print("{}  [{}{} {}]  {:0{}b}", i, x1, x2, y2, j, width));

      // x1:x2 -> x2:x3
      //   :y2      :y3
      // if and only if MAP(rule, x1:x2:x3) == y2
      if (map_bit(rule, compose_3(x1, x2, x3)) == y2) {
        DBG(OutputType::Debug, std::print("  -->  {}  [{}{} {}]\n",
                                          compose_3(x2, x3, y3), x2, x3, y3));
        DBG(OutputType::Debug, std::print("  {}{}{} --> {}\n", x1, x2, x3, y2));

        auto [e, added] = boost::add_edge(u, v, M->graph);
        label[e] = j;
      } else {
        DBG(OutputType::Debug, std::print("  -->  X\n"));

        if (opts.full) {
          auto [e, added] = boost::add_edge(u, crash, M->graph);
          label[e] = j;
        }
      }
    }

    DBG(OutputType::Debug, std::print("\n"));

    if (opts.negated) {
      type[u] = NodeType::None;
    } else {
      type[u] = NodeType::Final;
      M->final_states.set(i + 1);
    }
  }

  M->num_vertices = boost::num_vertices(M->graph);
  M->num_edges = boost::num_edges(M->graph);

  DBG(OutputType::Debug, std::print("\n"));
  DBG(OutputType::Debug, M->Print());

  if (!opts.full) {
    M->Clean();

    // Since initial states are also final
    // TODO: remove if changed
    // M->final_states.reset(0);

    DBG(OutputType::General, M->Print());
  }

  return M;
}

// Construct a Büchi automaton to check if two tracks are equal
//      k: the number of tracks
//   pair: indicates which tracks should be checked for equality
std::unique_ptr<BuchiAutomaton> Equality(int_type k, int_pair pair) {
  BOOST_ASSERT_MSG(pair.first < k, "Track index 'pair.first' is out of bounds");
  BOOST_ASSERT_MSG(pair.second < k,
                   "Track index 'pair.second' is out of bounds");
  BOOST_ASSERT_MSG(pair.first != pair.second,
                   "Track indices in 'pair' must be different");
  auto M = std::make_unique<BuchiAutomaton>(std::exp2(k), 1);

  auto label = boost::get(boost::edge_name, M->graph);
  auto type = boost::get(boost::vertex_name, M->graph);

  auto u = boost::vertex(0, M->graph);
  type[u] = NodeType::Both;

  for (auto i = 0U; i < M->num_alphabet; i++) {
    if (map_bit(i, pair.first) == map_bit(i, pair.second)) {
      auto [e, added] = boost::add_edge(u, u, M->graph);
      BOOST_ASSERT(added);

      label[e] = i;
    }
  }

  M->Resize();
  DBG(OutputType::General, M->Print());

  return M;
}

// Modify a Büchi automaton to ensure that two specified tracks are equal
void Equality(BuchiAutomaton& M, int_pair pair) {
  BOOST_ASSERT_MSG(
      static_cast<int_type>(std::exp2(pair.first)) < M.num_alphabet,
      "Track index 'pair.first' is out of bounds");
  BOOST_ASSERT_MSG(
      static_cast<int_type>(std::exp2(pair.second)) < M.num_alphabet,
      "Track index 'pair.second' is out of bounds");
  BOOST_ASSERT_MSG(pair.first != pair.second,
                   "Track indices in 'pair' must be different");

  DBG(OutputType::General,
      std::print("# x{} == x{}\n", pair.first, pair.second));

  auto label = boost::get(boost::edge_name, M.graph);

  boost::remove_edge_if(
      [&pair, &label](const auto& edge) {
        auto symbol = label[edge];
        return map_bit(symbol, pair.first) != map_bit(symbol, pair.second);
      },
      M.graph);

  M.Resize();
  DBG(OutputType::General, M.Print());

  M.Reachable();
  DBG(OutputType::General, M.Print());
}

// Specialized product construction with the inequality automaton
// The product P is two copies of M, one where the tracks have not differed,
// and one where they have
std::unique_ptr<BuchiAutomaton> Inequality(BuchiAutomaton& M, int_pair pair) {
  BOOST_ASSERT_MSG(
      static_cast<int_type>(std::exp2(pair.first)) < M.num_alphabet,
      "Track index 'pair.first' is out of bounds");
  BOOST_ASSERT_MSG(
      static_cast<int_type>(std::exp2(pair.second)) < M.num_alphabet,
      "Track index 'pair.second' is out of bounds");
  BOOST_ASSERT_MSG(pair.first != pair.second,
                   "Track indices in 'pair' must be different");

  auto P = std::make_unique<BuchiAutomaton>(M.num_alphabet);

  DBG(OutputType::Debug,
      std::print("# Inequality({}, {})\n", pair.first, pair.second));
  DBG(OutputType::Debug,
      std::print("# (N = {}, S = {})\n\n", M.num_vertices, M.num_alphabet));
  DBG(OutputType::Debug, std::print("# Initial States\n"));

  const auto vertex_width = decimal_digits(M.num_vertices);

  std::unordered_map<std::pair<int_type, bool>, graph_t::vertex_descriptor> map;
  std::queue<std::tuple<int_type, bool, graph_t::vertex_descriptor>> queue;

  auto label = boost::get(boost::edge_name, P->graph);
  auto type = boost::get(boost::vertex_name, P->graph);

  auto label_M = boost::get(boost::edge_name, M.graph);
  auto index_M = boost::get(boost::vertex_index, M.graph);

  static constexpr auto EQ = false;
  static constexpr auto NE = true;

  for (auto i : dynamic_bitset_iterator(M.initial_states)) {
    // Add a vertex to the graph representing the state (i, EQ).
    auto u = boost::add_vertex(P->graph);

    // Store (i, EQ) -> u in the map.
    map.insert({{i, EQ}, u});

    // Fill in the graph as a BFS from the initial vertices.
    queue.push({i, EQ, u});

    // The state (i, EQ) is an initial state in P.
    type[u] = NodeType::Initial;

    DBG(OutputType::Debug, std::print("({:{}}, {:d})\n", i, vertex_width, EQ));
  }

  DBG(OutputType::Debug, std::print("\n"));

  const auto edge_width = binary_digits(P->num_alphabet - 1);
  DBG(OutputType::Debug, std::print("# edge width = {}\n", edge_width));

  while (!queue.empty()) {
    auto [source, source_component, u] = queue.front();
    queue.pop();

    DBG(OutputType::Debug,
        std::print("({:{}}, {:d})\n", source, vertex_width, source_component));

    for (auto [e_itr, e_end] =
             boost::out_edges(boost::vertex(source, M.graph), M.graph);
         e_itr != e_end; ++e_itr) {
      auto symbol = label_M[*e_itr];

      auto target = index_M[boost::target(*e_itr, M.graph)];
      auto component = source_component;

      // If the tracks are not equal, go into the second component.
      if (get_bit(symbol, pair.first) != get_bit(symbol, pair.second)) {
        component = NE;
      }

      DBG(OutputType::Debug,
          std::print("  {:0{}b}  -->  ({:{}}, {:d})", symbol, edge_width,
                     target, vertex_width, component));

      auto itr = map.find({target, component});

      // Add a new vertex to the product machine.
      if (itr == map.end()) {
        DBG(OutputType::Debug, std::print("  *"));

        auto v = boost::add_vertex(P->graph);

        if (component == NE && M.final_states[target]) {
          type[v] = NodeType::Final;
        } else {
          type[v] = NodeType::None;
        }

        itr = map.insert({{target, component}, v}).first;

        queue.push({target, component, v});
      }

      // Add a new edge from u to the target vertex.
      auto [e, added] = boost::add_edge(u, itr->second, P->graph);
      label[e] = symbol;

      DBG(OutputType::Debug, std::print("\n"));
    }

    DBG(OutputType::Debug, std::print("\n"));
  }

  P->Resize();

  // Remove all initial states from the set of final states.
  // P->final_states &= ~P->initial_states;

  DBG(OutputType::General, P->Print());

  return P;
}

// Construct a Büchi automaton to check if two tracks are not equal
//      k: the number of tracks
//   pair: indicates which tracks should be checked for inequality
std::unique_ptr<BuchiAutomaton> Inequality(int_type k, int_pair pair) {
  auto M = std::make_unique<BuchiAutomaton>(std::exp2(k), 2);

  auto label = boost::get(boost::edge_name, M->graph);
  auto type = boost::get(boost::vertex_name, M->graph);

  auto u = boost::vertex(0, M->graph);
  auto v = boost::vertex(1, M->graph);

  type[u] = NodeType::Initial;
  type[v] = NodeType::Final;

  for (auto i = 0U; i < M->num_alphabet; i++) {
    if (get_bit(i, pair.first) == get_bit(i, pair.second)) {
      auto [e, added] = boost::add_edge(u, u, M->graph);
      label[e] = i;
    } else {
      auto [e, added] = boost::add_edge(u, v, M->graph);
      label[e] = i;
    }

    auto [e, added] = boost::add_edge(v, v, M->graph);
    label[e] = i;
  }

  M->num_edges = 2 * M->num_alphabet;
  M->initial_states.set(0);
  M->final_states.set(1);

  DBG(OutputType::General, M->Print());

  return M;
}

// Construct a Büchi automaton that accepts iff a specific track does not match
// a forbidden ω-word
//   k: the number of tracks
//   n: the index of the track to check against the pattern
//   p: the forbidden pattern (<0|1>+"*" where '*' repeats the last symbol
//   forever)
std::unique_ptr<BuchiAutomaton> Pattern(int_type k, int_type n,
                                        const std::string_view& p) {
  BOOST_ASSERT_MSG(p.length() >= 2,
                   "Pattern 'p' must have at least two symbols");
  BOOST_ASSERT_MSG(p.find_first_not_of("01*") == std::string_view::npos,
                   "Pattern 'p' may only contain '0', '1', and '*'");
  BOOST_ASSERT_MSG(
      std::count(p.begin(), p.end(), '*') == 1 && p.back() == '*',
      "Pattern 'p' must have exactly one '*' and must be the last character");

  auto M = std::make_unique<BuchiAutomaton>(std::exp2(k), p.length());
  auto label = boost::get(boost::edge_name, M->graph);
  auto type = boost::get(boost::vertex_name, M->graph);

  // u is the final absorbing state
  auto u = boost::vertex(p.length() - 1, M->graph);
  type[u] = NodeType::Final;
  M->final_states.set(p.length() - 1);
  for (auto j = 0U; j < M->num_alphabet; j++) {
    // Since u is an absorbing state, add an edge for every symbol to itself
    auto [e, added] = boost::add_edge(u, u, M->graph);
    label[e] = j;
  }

  for (auto i = 0U; i + 1 < p.length(); i++) {
    auto v = boost::vertex(i, M->graph);

    // Handle the last state before the absorbing state u differently
    // It has a self-loop for the last symbol of the pattern before the '*'
    auto w = boost::vertex(i + 2 == p.length() ? i : i + 1, M->graph);

    if (i == 0) {
      type[v] = NodeType::Initial;
      M->initial_states.set(i);
    } else {
      type[v] = NodeType::None;
    }

    for (auto j = 0U; j < M->num_alphabet; j++) {
      int_type symbol = p[i] - '0';
      // If the input matches the pattern, transition to state w
      // Otherwise, transition to u (the absorbing state)
      if (map_bit(j, n) == symbol) {
        auto [e, added] = boost::add_edge(v, w, M->graph);
        label[e] = j;
      } else {
        auto [e, added] = boost::add_edge(v, u, M->graph);
        label[e] = j;
      }
    }
  }

  M->num_edges = boost::num_edges(M->graph);

  DBG(OutputType::General, M->Print());

  return M;
}

// Construct a Büchi automaton that checks if a track is a finite configuration
// (but has at least one)
std::unique_ptr<BuchiAutomaton> Finite(int_type k, int_type n,
                                       const std::string_view& s) {
  auto num_states = 2;
  auto M = std::make_unique<BuchiAutomaton>(std::exp2(k), num_states);
  auto label = boost::get(boost::edge_name, M->graph);
  auto type = boost::get(boost::vertex_name, M->graph);

  auto u = boost::vertex(0, M->graph);
  type[u] = NodeType::Initial;

  auto v = boost::vertex(1, M->graph);
  type[v] = NodeType::Final;

  // finite occurrence of s[1]
  for (auto j = 0UL; j < M->num_alphabet; j++) {
    if (map_bit(j, n) != static_cast<int_type>(s[1] - '0')) {
      auto [e, b] = boost::add_edge(v, v, M->graph);
      label[e] = j;
    }

    auto [e, b] = boost::add_edge(u, u, M->graph);
    label[e] = j;

    std::tie(e, b) = boost::add_edge(u, v, M->graph);
    label[e] = j;
  }

  M->Resize();
  M->final_states.reset(0);

  DBG(OutputType::General, M->Print());

  auto N = std::make_unique<BuchiAutomaton>(std::exp2(k), 2);
  label = boost::get(boost::edge_name, N->graph);
  type = boost::get(boost::vertex_name, N->graph);

  u = boost::vertex(0, N->graph);
  type[u] = NodeType::Initial;

  v = boost::vertex(1, N->graph);
  type[v] = NodeType::Final;

  // at least one occurrence of s[1]
  for (auto j = 0UL; j < N->num_alphabet; j++) {
    if (map_bit(j, n) != static_cast<int_type>(s[1] - '0')) {
      auto [e, b] = boost::add_edge(u, u, N->graph);
      label[e] = j;
    }

    else {
      auto [e, b] = boost::add_edge(u, v, N->graph);
      label[e] = j;
    }

    auto [e, b] = boost::add_edge(v, v, N->graph);
    label[e] = j;
  }

  N->Resize();
  N->final_states.reset(0);

  DBG(OutputType::General, N->Print());

  return Intersection(*M, *N);
}

// Construct a Büchi automaton that checks if track1 is a left or right shift of
// track2
//   @param k: the number of tracks
//   @param pair: a pair of indices indicating which tracks to compare
//   @param shift: a ShiftType indicating whether to perform a left or right
//   shift
//   @param full: if true, the automaton will include a crash state that absorbs
//   all transitions
//                if false, the automaton will not include the crash state
//   @return: a unique pointer to the constructed Büchi automaton
// The automaton will have 4 states if `full` is true, and 3 states otherwise
//   0: initial state
//   1: final state for track1
//   2: final state for track2
//   3: crash state (only if `full` is true)
// The transitions are defined such that:
//   - From the initial state, transition to either state 1 or 2 based on the
//   corresponding track's symbol
//   - From state 1, transition to state 1 or 2 if the corresponding track's
//   symbol matches the previous symbol read
//   - If the corresponding track's symbol does not match, transition to the
//   crash state if `full` is true
//   - Similarly, from state 2, transition to state 1 or 2 based on the
//   corresponding track's symbol, or to the crash state if `full` is true and
//   the symbol does not match
//   - The crash state absorbs all transitions, meaning any symbol will loop
//   back to itself
std::unique_ptr<BuchiAutomaton> Shift(int_type k, int_pair pair,
                                      ShiftType shift, bool full = false) {
  BOOST_ASSERT_MSG(pair.first < k, "Track index 'pair.first' is out of bounds");
  BOOST_ASSERT_MSG(pair.second < k,
                   "Track index 'pair.second' is out of bounds");
  BOOST_ASSERT_MSG(pair.first != pair.second,
                   "Track indices in 'pair' must be different");

  DBG(OutputType::Debug, std::print("# {}-Shift({}, {{{}, {}}})\n", shift, k,
                                    pair.first, pair.second));

  auto num_states = 4;
  if (!full) {
    num_states--;
  }

  auto M = std::make_unique<BuchiAutomaton>(std::exp2(k), num_states);

  auto label = boost::get(boost::edge_name, M->graph);
  auto type = boost::get(boost::vertex_name, M->graph);

  // initial state
  auto initial = boost::vertex(0, M->graph);
  type[initial] = NodeType::Initial;
  M->initial_states.set(0);

  // crash state
  auto crash = initial;
  if (full) {
    crash = boost::vertex(3, M->graph);
    type[crash] = NodeType::None;
  }

  for (auto i = 0UL; i < M->num_alphabet; i++) {
    auto n = 0;
    if (shift == ShiftType::Left) {
      n = get_bit(i, pair.second);
    } else {
      n = get_bit(i, pair.first);
    }

    auto u = boost::vertex(n + 1, M->graph);

    // add edge from initial state
    auto [e, added] = boost::add_edge(initial, u, M->graph);
    label[e] = i;

    if (full) {
      // add edge on crash state
      auto [e, added] = boost::add_edge(crash, crash, M->graph);
      label[e] = i;
    }
  }

  for (auto i = 0UL; i < 2; i++) {
    auto u = boost::vertex(i + 1, M->graph);
    type[u] = NodeType::Final;

    for (auto j = 0UL; j < M->num_alphabet; j++) {
      auto n = 0;
      if (shift == ShiftType::Left) {
        n = get_bit(j, pair.second);
      } else {
        n = get_bit(j, pair.first);
      }
      auto v = boost::vertex(n + 1, M->graph);

      // previous symbol of x matches the current symbol of y
      if (shift == ShiftType::Left) {
        if (get_bit(j, pair.first) == i) {
          auto [e, added] = boost::add_edge(u, v, M->graph);
          label[e] = j;
        } else if (full) {
          auto [e, added] = boost::add_edge(u, crash, M->graph);
          label[e] = j;
        }
      } else {
        if (get_bit(j, pair.second) == i) {
          auto [e, added] = boost::add_edge(u, v, M->graph);
          label[e] = j;
        } else if (full) {
          auto [e, added] = boost::add_edge(u, crash, M->graph);
          label[e] = j;
        }
      }
    }
  }

  M->Resize();

  DBG(OutputType::General, M->Print());

  return M;
}

bool Shift(int_type rule, int_type k, ShiftType shift) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");
  BOOST_ASSERT_MSG(k >= 1, "Parameter 'k' must be at least 1");

  DBG(OutputType::General, std::print("# Shift({}, {}, {})\n", rule, k, shift));

  GlobalMapOpts opts;
  opts.full = false;

  auto M = GlobalMap(rule, k + 1, {0, 1}, opts);

  for (auto i = 1U; i < k; i++) {
    auto N = GlobalMap(rule, k + 1, {i, i + 1}, opts);

    DBG(OutputType::Debug, std::print("# x0 -> x{}\n", i + 1));
    M = Intersection(*M, *N);
  }

  for (auto i = 0U; i < k; i++) {
    for (auto j = i + 1; j <= k; j++) {
      DBG(OutputType::General, std::print("# x{} != x{}\n", i, j));
      M = Inequality(*M, {i, j});
    }
  }

  auto S = Shift(k + 1, {0, k}, shift);
  M = Intersection(*M, *S);

  // ensure the target doesn't match a forbidden pattern
  std::vector<std::string> p = {"0*", "1*"};
  for (const auto& s : p) {
    DBG(OutputType::General, std::print("# y != {}\n", s));
    auto N = Pattern(k + 1, k, s);

    DBG(OutputType::General, std::print("# [x -> y] && [y != {}]\n", s));
    M = Intersection(*M, *N);
  }

  return !M->Empty();
}

// Construct a Büchi automaton to check if an ECA has a fixed-point.
// A one-way infinite elementary cellular automaton has a fixed-point if there
// exists a configuration that evolves to itself after one application of the
// global map.
bool FixedPoint(int_type rule) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");

  GlobalMapOpts opts;
  opts.full = false;

  DBG(OutputType::General, std::print("# FixedPoint({})\n", rule));

  // Construct x_0 -> x_1 and x_0 == x_1
  DBG(OutputType::General, std::print("# x0 -> x1\n"));
  auto M = GlobalMap(rule, 2, {0, 1}, opts);

  DBG(OutputType::General, std::print("# x0 == x1\n"));
  Equality(*M, {0, 1});

  return !M->Empty();

  // std::unique_ptr<BuchiAutomaton> N;
  // ensure fixed point isn't forbidden
  // for (auto i = 0UL; i < p.size(); i++) {
  //   // finite support
  //   if (p[i][0] == 'f') {
  //     if ((p[i][1] == '1') && MAP(rule, 0)) {
  //       std::print("X  ");
  //       continue;
  //     }

  //     else if ((p[i][1] == '0') && !MAP(rule, 7)) {
  //       std::print("X  ");
  //       continue;
  //     }

  //     DBG(OutputType::General, std::print("# x0 == {}\n", p[i]));
  //     N = Finite(2, 0, p[i]);
  //     DBG(OutputType::General, std::print("# [x -> x] && x0 == {}\n", p[i]));
  //   } else {
  //     DBG(OutputType::General, std::print("# x0 != {}\n", p[i]));
  //     N = Pattern(2, 0, p[i]);
  //     DBG(OutputType::General, std::print("# [x -> x] && x0 != {}\n", p[i]));
  //   }

  //   M = Intersection(*M, *N);

  //   // std::print("{}  ", !M->Empty());
  //   return !M->Empty();
  // }
}

// Construct a Büchi automaton to check if an ECA has a k-cycle.
//
// A one-way infinite elementary cellular automaton has a k-cycle if there
// exists a configuration that evolves to itself after k applications of the
// global map.
//
// Furthermore, the cycle must be proper, i.e., not a d-cycle where d is a
// divisor of k.
bool Cycle(int_type rule, int_type k) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");
  BOOST_ASSERT_MSG(k >= 1, "Parameter 'k' must be at least 1");

  GlobalMapOpts opts;
  opts.full = false;

  // construct x_1 -> x_2
  // for i = {2, ..., k-1}, construct x_i -> x_{i+1} and x_1 -> x_{i+1}
  // finally, construct x_k -> x_1 and x_1 -> x_1 from x_1 -> x_k

  DBG(OutputType::General, std::print("# Cycle({}, {})\n", rule, k));
  auto M = GlobalMap(rule, k + 1, {0, 1}, opts);

  for (auto i = 1U; i < k; i++) {
    auto N = GlobalMap(rule, k + 1, {i, i + 1}, opts);

    DBG(OutputType::General, std::print("# x0 -> x{}\n", i + 1));
    M = Intersection(*M, *N);
  }

  Equality(*M, {0, k});

  // make sure cycle is a proper k-cycle
  for (auto i = 1U; i < k; i++) {
    if ((k % i) == 0) {
      DBG(OutputType::General, std::print("# x0 != x{}\n", i));
      M = Inequality(*M, {0, i});
    }
  }

  return !M->Empty();
}

// Construct a Büchi automaton to check if an ECA has a k-predecessor
//
// A one-way infinite elementary cellular automaton has a k-predecessor if and
// only if there exist k distinct configurations x_1, ..., x_k evolving to a
// single configuration y after one application of the global map
bool Predecessor(int_type rule, int_type k) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");
  BOOST_ASSERT_MSG(k >= 1, "Parameter 'k' must be at least 1");

  DBG(OutputType::General, std::print("# Predecessor({}, {})\n", rule, k));

  DBG(OutputType::General, std::print("# x0 -> y\n"));
  auto M = GlobalMap(rule, k + 1, {0, k});

  for (auto i = 1U; i < k; i++) {
    DBG(OutputType::General, std::print("# x{} -> y\n", i));
    auto N = GlobalMap(rule, k + 1, {i, k});

    DBG(OutputType::General, std::print("# x0, ..., x{} -> y\n", i));
    M = Intersection(*M, *N);
  }

  for (auto i = 0UL; i < k - 1; i++) {
    for (auto j = i + 1; j < k; j++) {
      DBG(OutputType::General,
          std::print("# [x -> y] && [x{} != x{}]\n", i, j));
      M = Inequality(*M, {i, j});
    }
  }

  // ensure the target doesn't match a forbidden pattern
  std::vector<std::string> p = {"0*", "1*"};
  for (const auto& s : p) {
    DBG(OutputType::General, std::print("# y != {}\n", s));
    auto N = Pattern(k + 1, k, s);

    DBG(OutputType::General, std::print("# [x -> y] && [y != {}]\n", s));
    M = Intersection(*M, *N);
  }

  return !M->Empty();
}

// A rule r is nilpotent after k applications if and only if there exists a
// configuration x_0 such that for all configurations u, u evolves to the same
// configuration y after k applications of the global map, and y is a fixed
// point
bool Nilpotent(int_type rule, int_type k) {
  BOOST_ASSERT_MSG(rule <= 255,
                   "Parameter 'rule' must be in the range [0, 255]");
  BOOST_ASSERT_MSG(k >= 1, "Parameter 'k' must be at least 1");

  // RuleTable(rule);

  GlobalMapOpts opts;
  opts.full = false;

  DBG(OutputType::General, std::print("# Nilpotent({}, {})\n", rule, k));
  DBG(OutputType::General, std::print("# x0 -> x1\n"));
  auto M = GlobalMap(rule, k + 2, {0, 1}, opts);

  for (auto i = 1U; i <= k; i++) {
    DBG(OutputType::General, std::print("# x{} -> x{}\n", i, i + 1));
    auto N = GlobalMap(rule, k + 2, {i, i + 1}, opts);

    DBG(OutputType::General, std::print("# x0 -> x{}\n", i + 1));
    M = Intersection(*M, *N);
  }

  // make sure that x_k is a fixed point
  DBG(OutputType::General,
      std::print("# [x0 -> x{}] && [x{} == x{}]\n", k + 1, k, k + 1));
  Equality(*M, {k, k + 1});

  for (auto i = 0U; i <= k; i++) {
    M->ProjectLabel();
  }

  // M->final_states.reset(0);

  DBG(OutputType::General, M->Print());

  if (M->num_vertices == 0) {
    return false;
  }

  auto map = M->Map();
  auto R = M->Determinize(*map);

  DBG(OutputType::General, R->Print());

  // R->Clean();
  // R->Minimize();
  // R->Clean();

  return R->Universal();
}

// Construct a Büchi automaton to check if an ECA has in-degree k
//
// A one-way infinite elementary cellular automaton has in-degree k if and
// only if there exist k distinct configurations x_1, ..., x_k evolving to a
// single configuration y after one application of the global map, and any
// other configuration u does not evolve to y

// \forall u, \exists x_1, ..., x_k, y:
// [(x_1 -> y) && ... && (x_k -> y) && (x_1 != x_2) && ... && (x_{k-1} != x_k)
//   && ((u -> y) => (u = x_1) || ... || (u = x_k))]
// Equivalently:
// \not\exists u, \exists x_1, ..., x_k, y:
// [(x_1 -/> y) || ... || (x_k -/> y) || (x_1 == x_2) || ... || (x_{k-1} == x_k)
//   || ((u -> y) && (u != x_1) && ... && (u != x_k))]
bool InDegree(int_type rule, int_type k) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");
  BOOST_ASSERT_MSG(k > 0, "Parameter 'k' must be at least 1");

  // Track  Symbol
  // 0      y
  // 1      x_1
  // ...    ...
  // k      x_k
  // k+1    u

  DBG(OutputType::General, std::print("# InDegree({}, {})\n", rule, k));

  GlobalMapOpts opts;
  opts.negated = true;

  // The u term is (u -> y) && (u != x_1) && ... && (u != x_k), which is the
  // negation of the implication ((u -> y) => (u == x_1) || ... || (u == x_k)).
  // It uses the positive global map, not the negated one.
  DBG(OutputType::General, std::print("# u -> y\n"));
  auto M = GlobalMap(rule, k + 2, {k + 1, 0});

  for (auto i = 1UL; i <= k; i++) {
    DBG(OutputType::General, std::print("# [u -> y] && (x{} != u)\n", i));
    M = Inequality(*M, {i, k + 1});
  }

  for (auto i = 1U; i <= k; i++) {
    DBG(OutputType::General, std::print("# x{} -/> y\n", i));
    auto N = GlobalMap(rule, k + 2, {i, 0}, opts);

    DBG(OutputType::General, std::print("# [u -> y] || (x{} -/> y)\n", i));
    M = DisjointUnion(*M, *N);
  }

  for (auto i = 1U; i < k; i++) {
    for (auto j = i + 1; j <= k; j++) {
      DBG(OutputType::General, std::print("# x{} == x{}\n", i, j));
      auto N = Equality(k + 2, {i, j});

      DBG(OutputType::General,
          std::print("# [u -> y] || [x -/> y] || (x{} == x{})\n", i, j));
      M = DisjointUnion(*M, *N);
    }
  }

  DBG(OutputType::General,
      std::print("# [u -> y] || [x -/> y] || [x_i == x_j]\n"));

  // Remove track k+1 (u)
  M->ProjectLabel();

  auto map = M->Map();
  auto R = M->Determinize(*map);

  DBG(OutputType::General, R->Print());

  // Minimizing before the universality check does not change the result
  // (Universal() is invariant under language-preserving minimization), and it
  // is a net performance loss here: Universal() only explores states reachable
  // from vertex 0 and short-circuits on the first witnessing SCC, so it is
  // cheap even on very large automata, whereas Minimize() processes the entire
  // state set and its cost grows with size. Measured over every rule at k=1 and
  // k=2 (sizes up to ~690k states), minimizing was slower on 100% of automata.
  // R->Minimize();
  // R->Clean();
  // R->Minimize();

  // boost::write_graphviz(std::cout, R->graph, boost::default_writer(),
  // make_label_writer(boost::get(boost::edge_name, R->graph)));

  return !R->Universal();
}

// The global map is injective for a given rule r iff:
//   \forall    x,y,z: [(x -> z) && (y -> z) => (x == y)]
//   \notexists x,y,z: [(x -> z) && (y -> z) && (x != y)]
bool Injective(int_type rule) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");

  GlobalMapOpts opts;
  opts.full = false;

  DBG(OutputType::General, std::print("# Injective({})\n", rule));
  DBG(OutputType::General, std::print("# x -> z\n"));
  auto M = GlobalMap(rule, 3, {0, 2}, opts);

  DBG(OutputType::General, std::print("# y -> z\n"));
  auto N = GlobalMap(rule, 3, {1, 2}, opts);

  DBG(OutputType::General, std::print("# (x -> z) && (y -> z)\n"));
  M = Intersection(*M, *N);

  DBG(OutputType::General, std::print("# (x -> z) && (y -> z) && (x != y)\n"));
  M = Inequality(*M, {0, 1});

  // M->Minimize();

  return M->Empty();
}

// The global map for a given rule r is surjective iff:
//   \forall y, \exists x : x -> y
bool Surjective(int_type rule) {
  BOOST_ASSERT_MSG(rule < 256,
                   "Parameter 'rule' must be in the range [0, 255]");

  GlobalMapOpts opts;
  opts.full = false;

  DBG(OutputType::General, std::print("# Surjective({})\n", rule));
  DBG(OutputType::General, std::print("# x -> y\n"));
  auto M = GlobalMap(rule, 2, {1, 0}, opts);

  DBG(OutputType::General, std::print("# _ -> y\n"));
  M->ProjectLabel();

  auto map = M->Map();
  auto R = M->Determinize(*map);

  DBG(OutputType::General, R->Print());

  // R->Clean();
  // R->Minimize();

  return R->Universal();
}

// Generate the canonical one-step verifying automaton
void Canonical(int_type r) {
  BuchiAutomaton B(DE_BRUIJN_ALPHABET, DE_BRUIJN_SIZE);
  TransitionMap de_bruijn;

  RuleTable(r);

  std::print("# x -> y\n");
  auto M = GlobalMap(r, 2, {0, 1});

  // 8 transitions in total
  for (auto i = 0UL; i < DE_BRUIJN_TRANSITIONS; i++) {
    de_bruijn.insert({{source(i), map_bit(r, i)}, target(i, 1)});
  }

  B.Init(de_bruijn);
  B.initial_states.set(0);
  B.initial_states.set(1);
  B.final_states.set();

  std::print("# De Bruijn\n");
  B.Print();

  exit(EXIT_SUCCESS);
}

// Apply the global map of a given rule for a given pattern n of width k
int_type Map(int_type rule, int_type n, int_type k) {
  constexpr static auto mask = 0x7U;

  if (k == 0) {
    return n;
  }

  auto width = 2 * k - 1;
  auto step = 0;
  auto count = 0UL;

  DBG(OutputType::Debug,
      std::print("# Map({}, {:0{}b}, {})\n", rule, n, 2 * k + 1, k));
  if (verbose > std::to_underlying(OutputType::Debug) && k > 1) {
    std::print("# p({:0{}b})\n", n, 2 * k + 1);
  }

  while (count < width) {
    DBG(OutputType::Debug, std::print("p({:0{}b})  =  {}\n", n & mask, 3,
                                      map_bit(rule, n & mask)););

    step = step | (map_bit(rule, n & mask) << count);

    n = n >> 1;
    count++;
  }

  DBG(OutputType::Debug, std::print("\n"));

  return Map(rule, step, k - 1);
}

// Apply the transducer for the given rule to the language accepted by M
std::unique_ptr<BuchiAutomaton> Cover(int_type rule, const BuchiAutomaton& M) {
  std::queue<int_pair> queue;

  // Q_B is the cartesian product of Q_M and {00,01,10,11}
  auto size = 4 * M.num_vertices;

  boost::dynamic_bitset<> visited(size);

  auto B = std::make_unique<BuchiAutomaton>(2, size);
  TransitionMap de_bruijn;

  auto index = boost::get(boost::vertex_index, M.graph);
  auto label = boost::get(boost::edge_name, M.graph);

  for (auto i : dynamic_bitset_iterator(M.initial_states)) {
    auto u = boost::vertex(i, M.graph);

    for (auto [e_itr, e_end] = boost::out_edges(u, M.graph); e_itr != e_end;
         ++e_itr) {
      auto v = boost::target(*e_itr, M.graph);
      auto q_M = index[v];

      auto a = label[*e_itr];

      queue.push({q_M, a});

      visited.set(compose_3(q_M, 0, a));
      B->initial_states.set(compose_3(q_M, 0, a));
    }
  }

  boost::dynamic_bitset<> S = ~M.final_states;
  B->final_states.set();

  for (auto i : dynamic_bitset_iterator(S)) {
    B->final_states.reset(compose_3(i, 0, 0));
    B->final_states.reset(compose_3(i, 0, 1));
    B->final_states.reset(compose_3(i, 1, 0));
    B->final_states.reset(compose_3(i, 1, 1));
  }

  while (!queue.empty()) {
    auto [q_M, q_T] = queue.front();

    queue.pop();

    DBG(OutputType::Debug, std::print("({}, {})\n", q_M, q_T));

    auto u = boost::vertex(q_M, M.graph);
    auto q = compose_3(q_M, 0, q_T);

    for (auto [e_itr, e_end] = boost::out_edges(u, M.graph); e_itr != e_end;
         ++e_itr) {
      auto v = boost::target(*e_itr, M.graph);
      q_M = index[v];

      // M: p --> (a)   p'
      // T: q --> (a/b) q'
      //
      // M': (p, q) --> (b) (p', q')
      // The input is a, and the output is b = rho(q : a).

      auto a = label[*e_itr];
      auto b = Map(rule, compose_3(0, q_T, a), 1);
      auto k = compose_3(q_M, q_T & 0x1, a);

      // The transition leaves q_T and goes to (q_T & 0x1) : a
      de_bruijn.insert({{q, b}, k});

      DBG(OutputType::Debug,
          std::print("  -->  ({}, {})\n\n", q_M, compose_3(0, q_T & 0x1, a)));

      if (!visited[k]) {
        visited.set(k);
        queue.push({q_M, compose_3(0, q_T & 0x1, a)});
      }
    }
  }

  B->Init(de_bruijn);

  DBG(OutputType::Debug, B->Print());

  auto map = B->Map();
  auto N = B->RabinScott(*map);

  N->Minimize();

  return N;
}

// Creates a one-state Büchi automaton that accepts all configurations with an
// alphabet of size k
std::unique_ptr<BuchiAutomaton> Top(int_type k) {
  TransitionMap de_bruijn;

  for (auto i = 0UL; i < k; i++) {
    de_bruijn.insert({{0, i}, 0});
  }

  auto B = std::make_unique<BuchiAutomaton>(k, 1);
  B->Init(de_bruijn);

  B->initial_states.set(0);
  B->final_states.set();

  DBG(OutputType::Debug, B->Print());

  return B;
}

// Generates the k-cover of a global map
void Minimal(int_type rule, int_type k) {
  auto B = Top(2);

  for (auto i = 0U; i < k; i++) {
    B = Cover(rule, *B);
  }

  std::print("{},", B->num_vertices);
}

// Construct a Büchi automaton to verify a property of the specified one-way
// infinite elementary cellular automaton
void Run(int_type r, int_type k, const std::vector<std::string>& p) {
  BOOST_ASSERT_MSG(k >= 1, "k must be at least 1");

  DBG(OutputType::Debug, {
    std::print("rule = {}\n", r);
    std::print("k    = {}\n\n", k);
    std::print("p    = {{\n");
    for (auto& s : p) {
      std::print("  {}\n", s);
    }
    std::print("}}\n\n");

    RuleTable(r);
  });

  std::print("Injective({}) = {}\n", r, Injective(r));
  std::print("Surjective({}) = {}\n", r, Surjective(r));
  std::print("Cycle({}, {}) = {}\n", r, k, Cycle(r, k));
  std::print("Predecessor({}, {}) = {}\n", r, k, Predecessor(r, k));
  std::print("InDegree({}, {}) = {}\n", r, k,
             InDegree(r, std::max(k - 1, int_type{1})));
  std::print("Nilpotent({}, {}) = {}\n", r, k, Nilpotent(r, k));
  std::print("Shift({}, {}, Left) = {}\n", r, k, Shift(r, k, ShiftType::Left));
  std::print("Shift({}, {}, Right) = {}\n", r, k,
             Shift(r, k, ShiftType::Right));
  // Minimal(r, k);
  // Cover(r, nullptr);
  std::print("\n");
}

void Tabulate(std::optional<int_type> k) {
  std::vector<std::string> f0 = {"f0"};
  std::vector<std::string> f1 = {"f1"};
  std::vector<std::string> x;
  std::vector<std::string> y = {"0*", "1*"};
  std::vector<std::string> z = {
      "0*", "1*", "01*", "001*", "011*", "0001*", "0011*", "0111*",
      // "00001*",
      // "00011*",
      // "00101*",
      // "01001*",
      // "00111*",
      // "01011*",
      // "01111*",
  };

  // for (auto i = 0; i < 256; i++) {
  //   std::print("{:3}  {}  {:8b}  {}\n",
  //              i, decimal_digits(i), i, binary_digits(i));
  // }

  for (auto i = 0; i < 256; i++) {
    std::print("{:3}", i);
    std::print("  {:d}", Injective(i));
    std::print("  {:d}", Surjective(i));

    if (k.has_value()) {
      // for (const auto& p : {y, z, f0, f1}) {
      //   std::print("  {:d}", FixedPoint(i, k.value(), p));
      // }

      std::print("  {:d}", Cycle(i, k.value()));
      std::print("  {:d}", Nilpotent(i, k.value()));
      std::print("  {:d}", InDegree(i, k.value()));
      std::print("  {:d}", Predecessor(i, k.value()));
      std::print("  {:d}", Shift(i, k.value(), ShiftType::Left));
      std::print("  {:d}", Shift(i, k.value(), ShiftType::Right));
    } else {
      for (auto j = 1; j <= 6; j++) {
        std::print("  {:d}", Cycle(i, j));
      }

      for (auto j = 1; j <= 4; j++) {
        std::print("  {:d}", Nilpotent(i, j));
      }

      for (auto j = 1; j <= 3; j++) {
        std::print("  {:d}", InDegree(i, j));
      }

      for (auto j = 1; j <= 4; j++) {
        std::print("  {:d}", Predecessor(i, j));
        // std::print("  {:d}", Predecessor(i, j, z));
      }

      for (auto j = 1; j <= 4; j++) {
        std::print("  {:d}", Shift(i, j, ShiftType::Left));
      }
      for (auto j = 1; j <= 4; j++) {
        std::print("  {:d}", Shift(i, j, ShiftType::Right));
      }

      // for (auto j = 1; j <= 4; j++) {
      //   Minimal(i, j);
      // }
    }

    std::print("\n");
  }
}

}  // namespace omega
