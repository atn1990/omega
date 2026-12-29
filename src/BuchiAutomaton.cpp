// BuchiAutomaton.cpp
// * Implementation of the BuchiAutomaton class.

#include "BuchiAutomaton.h"

#include <algorithm>
#include <boost/assert.hpp>
#include <boost/dynamic_bitset.hpp>
#include <boost/functional/hash.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/depth_first_search.hpp>
#include <boost/graph/properties.hpp>
// Must precede graphviz.hpp: graphviz.hpp pulls in boost::get overloads that
// shadow ::get(const T*, ptrdiff_t) inside strong_components.hpp.
#include <boost/graph/strong_components.hpp>
// #include <boost/graph/graphviz.hpp>
#include <boost/graph/visitors.hpp>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <print>
#include <queue>
#include <source_location>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "Automaton.h"
#include "Debug.h"
#include "RabinAutomaton.h"
#include "Safra.h"
#include "Util.h"

// TODO: See if any macros from here are useful?
// #include <boost/graph/graph_utility.hpp>
// #include <boost/graph/iteration_macros.hpp>

namespace logger {
bool enabled{true};
}  // namespace logger

namespace omega {

BuchiAutomaton::BuchiAutomaton(size_type num_alphabet, size_type num_vertices)
    : Automaton(num_alphabet, num_vertices),
      initial_states(num_vertices),
      final_states(num_vertices) {}

// Given a non-deterministic transition function, fill in the initialized
// graph with the corresponding edges.
//
// `map` is an unordered_multimap representing the edges
// (vertex * symbol -> vertex) of the non-deterministic Büchi automaton.
//
// Assumes the underlying graph of the Büchi automaton is initialized with the
// correct number of states.
void BuchiAutomaton::Init(const TransitionMap& map) {
  auto label = boost::get(boost::edge_name, graph);
  auto state = boost::get(boost::vertex_name, graph);

  for (auto i = 0U; i < num_vertices; i++) {
    auto u = boost::vertex(i, graph);

    for (auto j = 0U; j < num_alphabet; j++) {
      // find all edges leaving vertex i under symbol j
      for (auto [itr, end] = map.equal_range({i, j}); itr != end; ++itr) {
        // the second element of the iterator is the new state
        auto v = boost::vertex(itr->second, graph);

        auto [e, added] = boost::add_edge(u, v, graph);
        label[e] = j;
      }
    }

    if (initial_states[i] && final_states[i]) {
      state[u] = NodeType::Both;
    } else if (initial_states[i]) {
      state[u] = NodeType::Initial;
    } else if (final_states[i]) {
      state[u] = NodeType::Final;
    } else {
      state[u] = NodeType::None;
    }
  }

  num_edges = boost::num_edges(graph);
}

// Pretty printing of Büchi automata.
// Supports printing to a file format (e.g. `buchi.aut`) for storage.
void BuchiAutomaton::Print() const {
  const auto width = decimal_digits(num_vertices - 1);

  if (verbose == std::to_underlying(OutputType::Outfile)) {
    std::print("# BUCHI\n");
    std::print("# RABIN SIZE: ?\n");
    std::print("# RABIN TRANSITIONS: ?\n");

    std::print("# STATES\n{}\n", num_vertices);
    std::print("# ALPHABET\n{}\n", num_alphabet);
    std::print("# TRANSITIONS\n{}\n", num_edges);

    std::print("# BEGIN TRANSITIONS\n");
    Automaton::Print();
    std::print("# END TRANSITIONS\n");

    std::print("# INITIAL\n");
    std::print("{}\n", initial_states);

    std::print("# FINAL\n");
    std::print("{}\n", final_states);

    std::print("# BUCHI EOF");
  } else {
    std::print("# STATES      {}\n", num_vertices);
    std::print("# ALPHABET    {}\n", num_alphabet);
    std::print("# TRANSITIONS {}\n\n", num_edges);

    Automaton::Print();

    std::print("# INITIAL\n");
    if (verbose > std::to_underlying(OutputType::General)) {
      for (auto i : dynamic_bitset_iterator(initial_states)) {
        std::print("  {:{}}", i, width);
      }

      if (initial_states.none()) {
        std::print("Empty");
      }

      std::print("\n");
    } else {
      std::print("{}\n", initial_states);
    }

    std::print("# FINAL\n");
    if (verbose > std::to_underlying(OutputType::General)) {
      for (auto i : dynamic_bitset_iterator(final_states)) {
        std::print("  {:{}}", i, width);
      }

      if (final_states.none()) {
        std::print("Empty");
      }

      std::print("\n");
    } else {
      std::print("{}\n", final_states);
    }
  }

  std::print("\n\n");
}

// Helper function to update the internal variables of the Büchi automaton
// after the underlying graph has been modified to ensure algorithms still
// work correctly.
//
// Uses the vertex_name property of the vertices to correctly keep track of
// the initial and final states even if their id has changed.
void BuchiAutomaton::Resize() {
  Automaton::Resize();

  initial_states.resize(num_vertices);
  initial_states.reset();

  final_states.resize(num_vertices);
  final_states.reset();

  auto state = boost::get(boost::vertex_name, graph);

  for (auto i = 0U; i < num_vertices; i++) {
    auto u = boost::vertex(i, graph);

    if (state[u] == NodeType::Both) {
      initial_states.set(i);
      final_states.set(i);
    } else if (state[u] == NodeType::Initial) {
      // TODO: Are initial states also final?
      initial_states.set(i);
    } else if (state[u] == NodeType::Final) {
      final_states.set(i);
    }
  }
}

// Removes all useless vertices from the underlying transition graph.
// A vertex is useless if it has no outgoing edges, or if its outgoing edges
// are only to useless vertices.
// This is done by repeatedly removing all vertices with no outgoing edges until
// no more can be removed.
void BuchiAutomaton::Clean() {
  [[maybe_unused]] auto num_removed = 0UL;

  auto done = false;
  while (!done) {
    done = true;

    for (auto [itr, end] = boost::vertices(graph); itr != end; ++itr) {
      if (boost::out_degree(*itr, graph) == 0) {
        // Removes all in edges
        // May create additional empty vertices
        boost::clear_vertex(*itr, graph);

        // Invalidates iterators so they have to be recreated
        // Must call clear_vertex() before remove_vertex()
        boost::remove_vertex(*itr, graph);

        num_removed++;
        done = false;
        break;
      }
    }
  }

  DBG(OutputType::Debug, std::print("Vertices Removed: {}\n\n", num_removed));

  // The graph may have changed so update the state of the automaton.
  Resize();
}

// Custom DFS visitor to compute the accessible part of an automaton.
class dfs_reachable_visitor : public boost::default_dfs_visitor {
public:
  dfs_reachable_visitor(boost::dynamic_bitset<>& set) : reachable(set) {}

  template <typename Vertex, typename Graph>
  void discover_vertex(Vertex u, const Graph&) {
    reachable.set(u);
  }

  template <typename Vertex, typename Graph>
  void finish_vertex(Vertex u, const Graph&) const {}

  template <typename Edge, typename Graph>
  void examine_edge(Edge e, const Graph&) const {}

  boost::dynamic_bitset<>& reachable;
};

// Identify and remove inaccessible states from the underlying graph.
void BuchiAutomaton::Reachable() {
  // visitor keeps track of all discovered vertices
  boost::dynamic_bitset<> reachable(num_vertices);
  dfs_reachable_visitor visitor(reachable);

  auto index = boost::get(boost::vertex_index, graph);
  // only search the connected components of initial states
  for (auto i : dynamic_bitset_iterator(initial_states)) {
    auto v = boost::vertex(i, graph);

    color_map_t color_map(num_vertices, index);
    boost::depth_first_visit(graph, v, visitor, color_map);
  }

  DBG(OutputType::Debug, std::print("Reachable: {}\n\n", reachable));

  reachable.flip();

  if (reachable.any()) {
    for (auto i : dynamic_bitset_iterator(reachable)) {
      auto v = boost::vertex(i, graph);
      boost::clear_vertex(v, graph);
    }

    Clean();
  }
}

// Project away the most significant symbol from the edges of the underlying
// transition graph.
// A label is a sequence of bits corresponding to input on a set of tracks.
// Removing a track may result in a non-deterministic transition system.
void BuchiAutomaton::ProjectLabel() {
  DBG(OutputType::General, std::print("# ProjectLabel()\n"));

  BOOST_ASSERT(num_alphabet > 1 && (num_alphabet & (num_alphabet - 1)) == 0);

  // The alphabet of the automaton is cut in half.
  num_alphabet >>= 1;

  // Create a mask to erase the most significant bit of the label on an edge.
  // Note: only works if num_alphabet is a power of two.
  size_type mask = num_alphabet - 1;

  auto index = boost::get(boost::vertex_index, graph);
  auto label = boost::get(boost::edge_name, graph);

  for (auto i = 0U; i < num_vertices; i++) {
    auto v = boost::vertex(i, graph);

    // Explore all outgoing edges of the current vertex.
    auto done = false;
    while (!done) {
      done = true;

      std::unordered_set<int_pair> edges;
      for (auto [e_itr, e_end] = boost::out_edges(v, graph); e_itr != e_end;
           ++e_itr) {
        auto target = boost::target(*e_itr, graph);
        auto symbol = label[*e_itr] & mask;
        label[*e_itr] = symbol;

        auto itr = edges.find({index[target], symbol});

        // Update the label on the edge and record it to prevent duplicates
        if (itr == edges.end()) {
          edges.insert({index[target], symbol});
        } else {
          // Remove the duplicated edge.
          boost::remove_edge(*e_itr, graph);
          done = false;
          break;
        }
      }
    }
  }

  // by removing duplicated edges, no vertices become inaccessible
  num_edges = boost::num_edges(graph);

  DBG(OutputType::General, Print());
}

// Generate a representation of the underlying transition graph as an unordered
// hash multimap.
// The keys are (vertex, symbol) pairs and the values are vertices.
std::unique_ptr<TransitionMap> BuchiAutomaton::Map() const {
  auto map = std::make_unique<TransitionMap>();

  auto index = boost::get(boost::vertex_index, graph);
  auto symbol = boost::get(boost::edge_name, graph);

  for (auto [itr, end] = boost::edges(graph); itr != end; ++itr) {
    auto u = boost::source(*itr, graph);
    auto v = boost::target(*itr, graph);

    map->insert({{index[u], symbol[*itr]}, index[v]});
  }

  return map;
}

// Display a path in a graph ending at a target vertex `v` using the vertices
// in the predecessor list `pred`, generated from a breadth first search
// traversal of the underlying transition graph.
void BuchiAutomaton::FindPath(std::vector<graph_t::vertex_descriptor>& pred,
                              graph_t::vertex_descriptor& v,
                              std::vector<int_type>& path) {
  auto index = boost::get(boost::vertex_index, graph);
  auto symbol = boost::get(boost::edge_name, graph);
  const auto vertex_width = decimal_digits(num_vertices - 1);
  const auto edge_width = binary_digits(num_alphabet - 1);

  if (pred[v] == v) {
    return;
  }

  FindPath(pred, pred[v], path);

  const auto width = binary_digits(num_alphabet - 1);
  for (auto [itr, end] = boost::in_edges(v, graph); itr != end; ++itr) {
    auto s = boost::source(*itr, graph);
    if (s != pred[v]) {
      continue;
    }

    path.push_back(symbol[*itr]);

    std::print("({:{}}, {:0{}b})  -->  {:{}}\n", index[s], vertex_width,
               symbol[*itr], edge_width, index[v], vertex_width);

    return;
  }
}

// Find a cycle within a strongly connected component containing the source
// vertex s.
void BuchiAutomaton::FindCycle(graph_t::vertex_descriptor& s,
                               std::vector<int>& component,
                               std::vector<int_type>& path) {
  auto vertex_index = boost::get(boost::vertex_index, graph);
  auto symbol = boost::get(boost::edge_name, graph);
  const auto vertex_width = decimal_digits(num_vertices - 1);
  const auto edge_width = binary_digits(num_alphabet - 1);

  auto [e, loop] = boost::edge(s, s, graph);
  if (loop) {
    path.push_back(symbol[e]);

    std::print("({:{}}, {:0{}b})  -->  {:{}}\n", vertex_index[s], vertex_width,
               symbol[e], edge_width, vertex_index[s], vertex_width);

    return;
  }

  // Since s is in a strongly connected component and it doesn't have a
  // self-loop, there must exist some neighbor t in the same component.
  graph_t::vertex_descriptor t = s;

  for (auto [itr, end] = boost::out_edges(s, graph); itr != end; ++itr) {
    t = boost::target(*itr, graph);

    if (component[vertex_index[t]] == component[vertex_index[s]]) {
      path.push_back(symbol[*itr]);

      std::print("({:{}}, {:0{}b})  -->  {:{}}\n", vertex_index[s],
                 vertex_width, symbol[*itr], edge_width, vertex_index[t],
                 vertex_width);

      break;
    }
  }

  // Predecessor Map
  std::vector<graph_t::vertex_descriptor> pred(num_vertices);

  auto visitor = boost::make_bfs_visitor(
      boost::record_predecessors(&pred[0], boost::on_tree_edge()));

  boost::breadth_first_search(graph, t, boost::visitor(visitor));

  pred[t] = t;

  FindPath(pred, s, path);
}

// Checks if the language recognized by the automaton is empty.
bool BuchiAutomaton::Empty() {
  DBG(OutputType::General, std::print("# Empty()\n\n"));

  if (final_states.none()) {
    // If there are no final states, the language is empty.
    DBG(OutputType::General, std::print("The language is empty\n"));
    return true;
  }

  // Generate the strongly connected components using Tarjan's algorithm.
  std::vector<int> component(num_vertices);
  const auto scc = boost::strong_components(graph, &component[0]);
  DBG(OutputType::Debug,
      std::print("Strongly Connected Components: {}\n", scc));

  // Generate the component lists.
  std::vector<std::vector<graph_t::vertex_descriptor>> component_lists(scc);
  boost::build_component_lists(graph, scc, &component[0], component_lists);

  const auto vertex_width = decimal_digits(num_vertices - 1);
  const auto scc_width = decimal_digits(scc - 1);
  auto vertex_index = boost::get(boost::vertex_index, graph);

  // Identify the non-trivial components.
  for (auto& list : component_lists) {
    bool trivial = true;

    for (auto& u : list) {
      auto k = vertex_index[u];
      DBG(OutputType::Debug, std::print("component({:{}})  =  {:{}}\n", k,
                                        vertex_width, component[k], scc_width));

      // A component is non-trivial if it contains a final state.
      if (final_states[k]) {
        trivial = false;
      }
    }

    if (trivial) {
      // Mark all vertices in this component as trivial.
      for (auto& u : list) {
        component[vertex_index[u]] = TRIVIAL;
      }
    } else if (list.size() == 1) {
      auto& u = list[0];
      auto [e, loop] = boost::edge(u, u, graph);

      // A component of exactly one final state is trivial unless the state has
      // a self loop.
      if (!loop) {
        component[vertex_index[u]] = TRIVIAL;
      }
    }
  }

  DBG(OutputType::General, std::print("\nNon-Trivial Components\n"));

  bool all_trivial = true;

  // Print the non-trivial components.
  for (auto& list : component_lists) {
    for (auto& u : list) {
      auto k = vertex_index[u];
      if (component[k] != TRIVIAL) {
        all_trivial = false;
        DBG(OutputType::General,
            std::print("component({:{}})  =  {:{}}\n", k, vertex_width,
                       component[k], scc_width));
      }
    }
  }

  if (all_trivial) {
    DBG(OutputType::General, std::print("All components are trivial\n"));
    return true;
  }

  DBG(OutputType::General, std::print("\n"));

  // Compute reachability from the initial states with a single multi-source
  // breadth-first traversal. The language is non-empty iff some final state
  // lies in a non-trivial strongly connected component and is reachable from an
  // initial state. Sharing one color map and predecessor forest across every
  // initial state keeps the whole search O(V + E) rather than running an
  // independent O(V + E) BFS per initial state.
  std::vector<graph_t::vertex_descriptor> pred(num_vertices);
  color_map_t color_map(num_vertices, vertex_index);

  // Initialize the search forest: every vertex is white and its own root.
  for (size_type k = 0; k < num_vertices; k++) {
    auto w = boost::vertex(k, graph);
    pred[k] = w;
    boost::put(color_map, w, color_t::white());
  }

  auto visitor = boost::make_bfs_visitor(
      boost::record_predecessors(&pred[0], boost::on_tree_edge()));

  for (auto i : dynamic_bitset_iterator(initial_states)) {
    auto u = boost::vertex(i, graph);

    // Only seed a search from an initial state not yet discovered; the shared
    // color map accumulates reachability across all initial states.
    if (boost::get(color_map, u) == color_t::white()) {
      boost::breadth_first_visit(graph, u,
                                 boost::visitor(visitor).color_map(color_map));
    }
  }

  bool empty = true;
  for (auto j : dynamic_bitset_iterator(final_states)) {
    auto v = boost::vertex(j, graph);

    if (component[j] == TRIVIAL) {
      continue;
    }

    // If color[v] == white, then v was unreachable from every initial state.
    if (boost::get(color_map, v) == color_t::white()) {
      continue;
    }

    // A reachable final state in a non-trivial component witnesses an accepting
    // run, so the language is non-empty.
    empty = false;
    break;
  }

  if (!empty) {
    DBG(OutputType::General, {
      // Select the witness with the same precedence as the original
      // per-initial-state search: the smallest initial state (in iteration
      // order) that reaches an accepting component, then the smallest such
      // final state. Because the multi-source search seeds initial states in
      // increasing order, the root of a vertex in the shared predecessor forest
      // is the smallest-indexed initial state that reaches it, so minimizing
      // (root, final) reproduces the original (initial, final) witness.
      bool found = false;
      graph_t::vertex_descriptor witness = graph_t::null_vertex();
      int_type witness_final = 0;
      int_type witness_root = 0;

      for (auto j : dynamic_bitset_iterator(final_states)) {
        auto v = boost::vertex(j, graph);

        if (component[j] == TRIVIAL) {
          continue;
        }

        if (boost::get(color_map, v) == color_t::white()) {
          continue;
        }

        // Recover the initial state at the root of this vertex's search tree.
        auto root = v;
        while (pred[root] != root) {
          root = pred[root];
        }
        auto root_index = vertex_index[root];

        if (!found || root_index < witness_root) {
          found = true;
          witness = v;
          witness_final = j;
          witness_root = root_index;
        }
      }

      std::vector<int_type> path;

      // Output the path from the initial state to the final state
      std::print("{}  -->  {}\n", witness_root, witness_final);
      FindPath(pred, witness, path);

      // Output a cycle in the strongly connected component
      std::print("\n{}  -->  {}\n", witness_final, witness_final);
      FindCycle(witness, component, path);
      std::print("\n");

      const auto tracks = binary_digits(num_alphabet - 1);
      // Output the labels of the edges visited
      for (auto k = 0UL; k < tracks; k++) {
        // Print the phantom zero except for the last track
        if (k + 1 < tracks) {
          std::print("0  ");
        } else {
          std::print("   ");
        }

        for (auto l : path) {
          std::print("{}  ", map_bit(l, k));
        }

        std::print("\n");
      }

      std::print("\n");
    });
  }

  DBG(OutputType::General, std::print("\n"));

  return empty;
}

inline void who(
    const std::source_location sloc = std::source_location::current()) {
  if (logger::enabled) {
    std::print("{}\n", sloc.function_name());
  }
}

struct SafraTreeHash {
  size_t operator()(const std::shared_ptr<SafraTree>& tree) const {
    // who();
    return tree->hash_value();
  }
};

struct SafraTreeEq {
  bool operator()(const std::shared_ptr<SafraTree>& t1,
                  const std::shared_ptr<SafraTree>& t2) const {
    // who();
    if (t1 != nullptr && t2 != nullptr) {
      return (*t1) == (*t2);
    } else {
      return t1 == t2;
    }
  }
};

template <class Name>
class label_writer {
public:
  label_writer(Name _name) : name(_name) {}

  template <class VertexOrEdge>
  void operator()(std::ostream& os, const VertexOrEdge& v) const {
    os << "[label=\"" << static_cast<int_type>(name[v]) << "\"]";
  }

private:
  Name name;
};

// Converts a non-deterministic Büchi automaton into a deterministic Rabin
// automaton using Safra's determinization algorithm.

// Safra's algorithm consists of the following six steps:
//   - unmark
//   - update
//   - create
//   - horizontal_merge
//   - kill_empty
//   - vertical_merge

// Starting from the initial tree, these steps are iterated on each tree for
// each input symbol until no new tree is produced.

// A queue of SafraTree pointers keeps track of the next tree to compute:
//   - pop a tree from the front of the queue and run the six steps of the
//     algorithm for every input symbol
//   - if a tree is unique, hash it, give it a unique index number, and push
//     it to the end of the queue

// A std::unordered_multimap keeps track of the transitions for the input
// automaton, as well as the computed Rabin automaton.

// Every time a non-empty tree is found, check if it is in the hash table:
//   - if it is, retrieve the stored tree, and store a new transition from the
//     index of the old tree and the current input symbol to the index of the
//     stored tree
//   - otherwise, use the lowest index number available and store a new
//     transition as before

// Once the algorithm terminates, convert the hashed transitions into a graph
// with the hashed trees as vertices. Extract the Rabin pairs from the stored
// trees.
std::unique_ptr<RabinAutomaton> BuchiAutomaton::Determinize(
    const TransitionMap& map, DeterminizeOpts opts) const {
  std::unordered_set<std::shared_ptr<SafraTree>, SafraTreeHash, SafraTreeEq>
      set;
  std::queue<std::shared_ptr<SafraTree>> queue;

  // Dense, row-major transition table indexed by `state * num_alphabet +
  // symbol`. Safra's construction yields a complete deterministic table, so a
  // flat vector is far more compact and cache-friendly than a hash map keyed by
  // (state, symbol) pairs. States are discovered in increasing index order, so
  // the table is grown geometrically as new rows are needed. New slots are
  // filled with a sentinel so debug builds can detect a duplicate write to the
  // same (state, symbol), the invariant the old unordered_map::insert provided.
  constexpr auto unset = std::numeric_limits<int_type>::max();
  std::vector<int_type> transitions;
  auto num_transitions = 0UL;
  auto set_transition = [&](int_type state, int_type symbol, int_type target) {
    const auto idx = state * num_alphabet + symbol;
    if (idx >= transitions.size()) {
      transitions.resize(std::max<size_t>(idx + 1, transitions.size() * 2),
                         unset);
    }
    BOOST_ASSERT_MSG(transitions[idx] == unset, "duplicate Rabin transition");
    transitions[idx] = target;
    num_transitions++;
  };

  auto empty_index = -1L;

  auto num_empty = 0UL;
  [[maybe_unused]] auto num_trees = 1UL;

  auto initial =
      std::make_shared<SafraTree>(num_vertices, initial_states, final_states);

  // The initial tree has index 0
  DBG(OutputType::General, {
    std::print("# Determinize()\n");
    std::print("Index:  {}\n", initial->index);
    initial->PrintTree();
  });

  // hash the initial tree and push a copy onto the queue
  set.insert(initial);
  queue.push(std::make_shared<SafraTree>(*initial));

  const auto width = binary_digits(num_alphabet - 1);
  while (!queue.empty()) {
    auto T = queue.front();
    queue.pop();

    DBG(OutputType::General, {
      std::print("Index:  {}\n", T->index);
      T->PrintTree();
    });

    // save time by unmarking the tree once
    T->Unmark();
    DBG(OutputType::General, {
      std::print("# Unmark()\n");
      T->PrintTree();
    });

    // if update and create are swapped, children are created once per new tree
    if (opts.SwapUpdateCreate) {
      T->Create(final_states);
      DBG(OutputType::General, {
        std::print("# Create()\n");
        T->PrintTree();
      });
    }

    for (auto i = 0U; i < num_alphabet; i++) {
      auto U = std::make_shared<SafraTree>(*T);
      num_trees++;

      U->Update(map, i);
      DBG(OutputType::General, {
        std::print("# Update() f(_, {:0{}b})\n", i, width);
        U->PrintTree();
      });

      // update and create steps are interchangable
      if (!opts.SwapUpdateCreate) {
        U->Create(final_states);
        DBG(OutputType::General, {
          std::print("# Create()\n");
          U->PrintTree();
        });
      }

      U->HorizontalMerge();
      DBG(OutputType::General, {
        std::print("# HorizontalMerge()\n");
        U->PrintTree();
      });

      U->KillEmpty();
      DBG(OutputType::General, {
        std::print("# KillEmpty()\n");
        U->PrintTree();
      });

      // delete empty trees
      if (U->root == nullptr) {
        if (num_empty == 0) {
          U->names.reset();
          // U->marked.reset();

          // create a single root node with empty label and unmarked
          // boost::dynamic_bitset<> L(num_vertices);
          // U->Init(L, ~L);

          empty_index = set.size();
          U->index = empty_index;

          set.insert(U);

          // The empty tree is an absorbing state with a self-loop under all
          // transition symbols.
          for (auto j = 0U; j < num_alphabet; j++) {
            set_transition(empty_index, j, (int_type)empty_index);
          }

          num_empty = num_alphabet;
          num_trees += num_alphabet;

          DBG(OutputType::General, std::print("# Unique  {}\n\n", U->index));
        } else {
          DBG(OutputType::General, std::print("# Empty  {}\n\n", empty_index));
        }

        set_transition(T->index, i, (int_type)empty_index);
        num_empty++;

        continue;
      }

      U->VerticalMerge();
      DBG(OutputType::General, {
        std::print("# VerticalMerge()\n");
        U->PrintTree();
      });

      auto itr = set.find(U);
      if (itr == set.end()) {
        // unique tree
        //  - add it to the hash table of trees
        //  - push it to the queue of pending trees
        //  - add the corresponding transition
        U->index = set.size();

        set.insert(U);
        queue.push(std::make_shared<SafraTree>(*U));

        set_transition(T->index, i, U->index);
        DBG(OutputType::General,
            std::print("# f({}, {}) -> {}\n\n", T->index, i, U->index));
        DBG(OutputType::General, std::print("# Unique  {}\n\n", U->index));
      } else {
        // same as a previously computed tree
        // add the corresponding transition
        set_transition(T->index, i, (*itr)->index);
        DBG(OutputType::General,
            std::print("# f({}, {}) -> {}\n\n", T->index, i, (*itr)->index));
        DBG(OutputType::General, std::print("# Index  {}\n\n", (*itr)->index));
      }
    }
  }

  // double check # trees hashed is the same as # trees indexed
  BOOST_ASSERT(num_trees == num_transitions + 1);

  // The table must be complete: exactly one transition per (state, symbol) for
  // every discovered state, with no missing or duplicated entries.
  BOOST_ASSERT(num_transitions == set.size() * num_alphabet);

  DBG(OutputType::Quiet, {
    std::print("# Trees Generated    {}\n", num_trees);
    std::print("# Trees Hashed       {}\n", set.size());
    std::print("# Empty Trees        {}\n", num_empty);
    std::print("# Rabin Transitions  {}\n\n", num_transitions);
  });

  DBG(OutputType::General, {
    std::print("# Trees\n");

    for (auto& tree : set) {
      std::print("Index: {}\n", tree->index);
      tree->PrintTree();
    }

    // for (auto i = 0UL; i < set.size(); i++) {
    //   for (auto k = 0UL; k < num_alphabet; k++) {
    //     auto itr = rabin_map.find({i, k});
    //     if (itr != rabin_map.end()) {
    //       std::print("({}, {}) -> {}\n", i, k, itr->second);
    //     }
    //   }
    // }

    std::print("\n");
  });

  // Trim the geometric over-allocation down to the exact dense size before
  // handing the table off, so the spare capacity does not erode the memory win.
  transitions.resize(set.size() * num_alphabet);
  transitions.shrink_to_fit();

  auto rabin = std::make_unique<RabinAutomaton>(num_alphabet, set.size());
  rabin->Init(transitions);

  DBG(OutputType::Quiet, std::print("\n# PAIRS\n"));

  // Rabin left and right
  // L is set of trees in which state i does not appear
  // R is set of trees in which state i is marked
  boost::dynamic_bitset<> L(set.size());
  boost::dynamic_bitset<> R(set.size());

  for (auto i = 0U; i < 2 * num_vertices; i++) {
    L.reset();
    R.reset();

    // Iterate over all trees and fill the bitsets L and R.
    for (auto& tree : set) {
      if (!tree->names[2 * i]) {
        L.set(tree->index);
      } else if (tree->names[2 * i + 1]) {
        R.set(tree->index);
      }
    }

    // L and R must be disjoint.
    BOOST_ASSERT((L & R).none());

    // If R is not empty, then state i appears marked in at least one tree,
    // therefore (L, R) form a valid rabin condition.
    if (R.any()) {
      rabin->pairs.push_back({L, R});

      DBG(OutputType::Quiet, {
        std::print("i = {}\n", (i / 2));
        std::print("L = {}\n", rabin->pairs.back().left);
        std::print("R = {}\n", rabin->pairs.back().right);
      });
    }
  }

  // if (!dotfile.empty()) {
  //   std::ofstream file(dotfile);
  //   if (file.fail()) {
  //     std::print(std::cerr, "Failed to open file: {}\n", dotfile);
  //     exit(EXIT_FAILURE);
  //   }

  //   boost::write_graphviz(
  //       file, rabin->graph, boost::default_writer(),
  //       label_writer(boost::get(boost::edge_name, rabin->graph)));

  //   file.close();
  // }

  return rabin;
}

boost::dynamic_bitset<> Update(boost::dynamic_bitset<>& Q,
                               const TransitionMap& map, int_type symbol) {
  boost::dynamic_bitset<> L(Q.size());
  //= new boost::dynamic_bitset<>(Q->size());

  // for each state in Q, find all reachable states under the given
  // symbol and add them to the new label set
  for (auto i : dynamic_bitset_iterator(Q)) {
    // T.equal_range returns a pair of iterators that give all values that
    // state i maps to under the given symbol
    // if itr == end, then there is no transition
    for (auto [itr, end] = map.equal_range({i, symbol}); itr != end; ++itr) {
      // the second element of the iterator is the new state
      L.set(itr->second);
    }
  }

  return L;
}

namespace {

// Output iterator that folds each block produced by boost::to_block_range
// directly into a hash seed, avoiding a temporary heap allocation per call.
struct hash_block_sink {
  using iterator_category = std::output_iterator_tag;
  using value_type = void;
  using difference_type = std::ptrdiff_t;
  using pointer = void;
  using reference = void;

  size_t* seed;

  hash_block_sink& operator=(boost::dynamic_bitset<>::block_type block) {
    boost::hash_combine(*seed, block);
    return *this;
  }
  hash_block_sink& operator*() {
    return *this;
  }
  hash_block_sink& operator++() {
    return *this;
  }
  hash_block_sink operator++(int) {
    return *this;
  }
};

// Hashes a dynamic_bitset by combining its underlying blocks plus the logical
// size. Streaming blocks avoids the ~64-bit limit (and exceptions) of
// to_ulong(), so RabinScott can determinize subsets over more than 64 states.
struct BitsetHash {
  size_t operator()(const boost::dynamic_bitset<>& bs) const {
    size_t seed = 0;
    boost::hash_combine(seed, bs.size());
    boost::to_block_range(bs, hash_block_sink{&seed});
    return seed;
  }
};

}  // namespace

std::unique_ptr<BuchiAutomaton> BuchiAutomaton::RabinScott(
    const TransitionMap& map) const {
  TransitionMap dfa_map;

  std::unordered_map<boost::dynamic_bitset<>, size_type, BitsetHash> hash;
  boost::dynamic_bitset<> Q = initial_states;
  boost::dynamic_bitset<> N;

  std::vector<boost::dynamic_bitset<>> state_list;
  std::queue<boost::dynamic_bitset<>> queue;

  [[maybe_unused]] size_type num_states = 1;
  size_type num_empty = 0;
  size_type empty_index = 0;
  size_type N_index;

  // push the initial state onto the queue, list, and hash table
  hash.insert({Q, 0});
  state_list.push_back(Q);
  queue.push(Q);

  while (!queue.empty()) {
    Q = queue.front();
    queue.pop();

    auto itr = hash.find(Q);
    BOOST_ASSERT(itr != hash.end());

    size_type index = itr->second;

    DBG(OutputType::General, std::print("Index:  {}  {}\n", index, Q));

    for (auto i = 0UL; i < num_alphabet; i++) {
      N = Update(Q, map, i);
      num_states++;

      // sink
      if (N.none()) {
        if (num_empty == 0) {
          empty_index = state_list.size();

          hash.insert(std::make_pair(N, empty_index));
          state_list.push_back(N);

          // The empty tree is an absorbing state with a self-loop under all
          // transition symbols
          for (auto j = 0UL; j < num_alphabet; j++) {
            dfa_map.insert({{empty_index, j}, empty_index});
          }

          num_empty = num_alphabet;

          DBG(OutputType::General,
              std::print("# Unique  {}  {}\n\n", empty_index, N));
        } else {
          DBG(OutputType::General,
              std::print("\n# Empty  {}\n\n", empty_index));
        }

        dfa_map.insert({{index, i}, empty_index});
        num_empty++;

        continue;
      }

      itr = hash.find(N);

      // unique state
      // - add the bitset to the hash table of states
      // - push the state to the queue of pending states
      // - add the corresponding transition
      if (itr == hash.end()) {
        N_index = state_list.size();

        queue.push(N);
        state_list.push_back(N);

        dfa_map.insert({{index, i}, N_index});

        DBG(OutputType::General,
            std::print("# Unique  {}  {}\n\n", N_index, N));

        hash.insert(std::make_pair(N, N_index));
      } else {
        // same as a previously computed tree
        // add the corresponding transition
        dfa_map.insert({{index, i}, itr->second});
        DBG(OutputType::General, std::print("# Index  {}\n\n", itr->second));
      }
    }
  }

  // double check # trees hashed is the same as # trees indexed
  BOOST_ASSERT(state_list.size() == hash.size());

  // container used to store transition function uses an uint32_t to store
  // the key of the tree, so make sure result didn't overflow
  BOOST_ASSERT(state_list.size() <= UINT32_MAX);

  DBG(OutputType::Quiet, {
    std::print("# STATES GENERATED {}\n", num_states);
    std::print("# STATES HASHED    {}\n", hash.size());
    std::print("# EMPTY STATES     {}\n", num_empty);
    std::print("# TRANSITIONS      {}\n\n", dfa_map.size());
  });

  DBG(OutputType::General, std::print("# STATES\n"));

  // dfa_map.insert({{state_list.size(), 0}, 0});

  auto B = std::make_unique<BuchiAutomaton>(num_alphabet, state_list.size());
  B->Init(dfa_map);

  B->initial_states.set(0);
  B->final_states.reset();

  for (auto i = 0U; i < state_list.size(); i++) {
    boost::dynamic_bitset<> S(state_list[i]);

    DBG(OutputType::General, std::print("Index: {}  {}\n", i, S));

    if (S.any() && S.intersects(final_states)) {
      B->final_states.set(i);
    }
  }

  DBG(OutputType::General, std::print("\n"));
  DBG(OutputType::Debug, B->Print());

  return B;
}

void BuchiAutomaton::Minimize() {
  int64_t sink = -1;

  int64_t e0 = -1;
  int64_t e1 = -1;

  std::vector<int> E(num_vertices);

  DBG(OutputType::General, std::print("# Minimize()\n\n"));

  auto width = decimal_digits(num_vertices - 1);

  // Find identical bitsets, assign them to the same class, then proceed with
  // normal minimization algorithm.
  for (auto i = 0U; i < num_vertices; i++) {
    if (!final_states[i]) {
      if (e0 == -1) {
        e0 = i;
        E[i] = i;
        sink = i;
      } else {
        E[i] = e0;
      }
    } else {
      if (e1 == -1) {
        e1 = i;
        E[i] = i;
      } else {
        E[i] = e1;
      }
    }

    DBG(OutputType::General,
        std::print("{:{}}  index = {:{}}    {:d}\n", i, width, E[i], width,
                   final_states.test(i)));
  }
  if (false) {
    std::unordered_map<bool, int> H;
    int i = 0;
    auto H_itr = H.find(final_states[i]);

    if (H_itr != H.end()) {
      E[i] = H_itr->second;

      DBG(OutputType::General,
          std::print("{:{}}  index = {:{}}    {:d}\n", i, width, E[i], width,
                     final_states.test(i)));
    } else {
      // assign unique index to the ith pair
      E[i] = i;
      H.insert(std::pair<bool, int>(final_states[i], i));

      if (!final_states[i]) {
        sink = E[i];
      }

      DBG(OutputType::General,
          std::print("{:{}}  index = {:{}}    {:d} (*)\n", i, width, E[i],
                     width, final_states.test(i)));
    }
  }

  DBG(OutputType::General, std::print("\n"));

  [[maybe_unused]] size_type num_rounds = 0;
  size_type num_states = 0;

  width = std::max(width, decltype(width){2});

  std::vector<int> prev(num_vertices);
  std::vector<int> temp(num_vertices);
  std::vector<int> names(num_vertices);

  auto index = boost::get(boost::vertex_index, graph);
  auto label = boost::get(boost::edge_name, graph);
  width = binary_digits(num_alphabet - 1);

  bool equivalent = false;
  while (!equivalent) {
    num_rounds++;

    DBG(OutputType::General,
        std::print("{:{}}:", "E", binary_digits(num_alphabet - 1)));

    // prev is the initial equivalence class at the start of the round
    for (auto i = 0UL; i < num_vertices; i++) {
      temp[i] = -1;
      prev[i] = E[i];

      DBG(OutputType::General, std::print("  {:{}}", prev[i], width));
    }

    for (auto s = 0UL; s < num_alphabet; s++) {
      std::unordered_map<int_pair, int_type> m(num_vertices);

      DBG(OutputType::General, std::print("\n{:0{}b}:", s, width));

      for (auto j = 0UL; j < num_vertices; j++) {
        auto u = boost::vertex(j, graph);

        // find all edges leaving the current vertex and check if any match
        // the current input symbol
        for (auto [itr, end] = boost::out_edges(u, graph); itr != end; ++itr) {
          auto v = boost::target(*itr, graph);

          // if matching edge is found, update class of vertex to target class
          if (s == boost::get(label, *itr)) {
            temp[j] = E[index[v]];
            break;
          }
        }

        DBG(OutputType::General, std::print("  {:{}}", temp[j], width));
      }

      DBG(OutputType::General,
          std::print("\n{:{}}:", "*", binary_digits(num_alphabet - 1)));

      size_type current = 0;
      equivalent = true;
      for (auto j = 0UL; j < num_vertices; j++) {
        auto itr = m.find({E[j], temp[j]});

        if (itr == m.end()) {
          m.insert({{E[j], temp[j]}, j});
          E[j] = j;
          names[j] = current++;
        } else {
          E[j] = itr->second;
          names[j] = names[E[j]];
        }

        if (prev[j] != E[j]) {
          equivalent = false;
        }

        temp[j] = -1;
        DBG(OutputType::General, std::print("  {:{}}", E[j], width));
      }

      num_states = m.size();
      DBG(OutputType::General,
          std::print("\nUnique states = {}\n", num_states));
    }

    DBG(OutputType::General, std::print("\n\n"));
  }

  DBG(OutputType::Quiet, std::print("Rounds = {}\n", num_rounds));

  // once behavioral equivalence is computed, merge equivalent states
  if (num_states == num_vertices) {
    DBG(OutputType::General, std::print("All states behaviorally unique.\n\n"));
    return;
  }

  // create a new graph with only the unique states
  // renumber the states so that the unique states are consecutive
  graph_t H(num_states);

  auto label_H = boost::get(boost::edge_name, H);
  for (auto i = 0UL; i < num_vertices; i++) {
    if (E[i] != static_cast<int>(i)) {
      continue;
    }

    auto u = boost::vertex(i, graph);
    for (auto [itr, end] = boost::out_edges(u, graph); itr != end; ++itr) {
      auto v = boost::target(*itr, graph);
      auto j = index[v];

      // u is the source and v is the target
      auto u_H = boost::vertex(names[i], H);
      auto v_H = boost::vertex(names[j], H);

      auto [e, b] = boost::add_edge(u_H, v_H, H);

      // label the transition with the current symbol
      label_H[e] = label[*itr];
    }
  }

  DBG(OutputType::General,
      std::print("States removed = {}\n\n", num_vertices - num_states));

  graph = H;

  // make the new initial and final state sets
  boost::dynamic_bitset<> I(num_states);
  boost::dynamic_bitset<> F(num_states);

  // I.set(names[initial_states.find_first()]);
  for (auto i : dynamic_bitset_iterator(initial_states)) {
    I.set(names[i]);
  }
  // F.set();
  for (auto i : dynamic_bitset_iterator(final_states)) {
    F.set(names[i]);
  }

  if (sink != -1) {
    F.reset(names[sink]);
  }

  num_vertices = num_states;
  initial_states = I;
  final_states = F;

  DBG(OutputType::Quiet, Print());
}

// Given two Büchi automata A and B, produce the intersection automaton C
// Uses a modified pebbling construction similar to intersection of DFAs
std::unique_ptr<BuchiAutomaton> Intersection(const BuchiAutomaton& A,
                                             const BuchiAutomaton& B) {
  BOOST_ASSERT_MSG(A.num_alphabet == B.num_alphabet,
                   "Alphabets of A and B must be the same");

  auto C = std::make_unique<BuchiAutomaton>(A.num_alphabet);
  const auto A_width = decimal_digits(A.num_vertices - 1);
  const auto B_width = decimal_digits(B.num_vertices - 1);
  const auto C_width = binary_digits(C->num_alphabet - 1);

  auto label_A = boost::get(boost::edge_name, A.graph);
  auto index_A = boost::get(boost::vertex_index, A.graph);

  auto label_B = boost::get(boost::edge_name, B.graph);
  auto index_B = boost::get(boost::vertex_index, B.graph);

  auto label_C = boost::get(boost::edge_name, C->graph);
  auto type_C = boost::get(boost::vertex_name, C->graph);

  // map: (state in A, state in B, component) -> vertex_descriptor in C
  std::unordered_map<std::tuple<int_type, int_type, NodeType>,
                     graph_t::vertex_descriptor>
      map;

  std::queue<
      std::tuple<int_type, int_type, NodeType, graph_t::vertex_descriptor>>
      queue;

  DBG(OutputType::Debug,
      std::print("# N(A) = {}, N(B) = {}, S = {}\n# Initial States\n",
                 A.num_vertices, B.num_vertices, C->num_alphabet));

  for (auto i : dynamic_bitset_iterator(A.initial_states)) {
    for (auto j : dynamic_bitset_iterator(B.initial_states)) {
      // Add a new vertex to the graph representing the state (i, j,
      // NodeType::Initial)
      auto u = boost::add_vertex(C->graph);

      // Store (i, j, NodeType::Initial) -> u in the map
      map.insert({{i, j, NodeType::Initial}, u});

      // Fill in the graph as a BFS from the initial states
      queue.push({i, j, NodeType::Initial, u});

      // The state (i, j, NodeType::Initial) is both initial and final
      type_C[u] = NodeType::Both;
      DBG(OutputType::Debug, std::print("({:{}}, {:{}}, {})\n", i, A_width, j,
                                        B_width, type_C[u]));
    }
  }

  DBG(OutputType::Debug, std::print("\n"));

  while (!queue.empty()) {
    auto [idx_source_A, idx_source_B, component, u_C] = queue.front();
    queue.pop();

    DBG(OutputType::Debug,
        std::print("({:{}}, {:{}}, {})\n", idx_source_A, A_width, idx_source_B,
                   B_width, component));

    auto u_A = boost::vertex(idx_source_A, A.graph);
    auto u_B = boost::vertex(idx_source_B, B.graph);

    if (component == NodeType::Initial) {
      // NodeType::Initial -> NodeType::Final1 on next input
      component = NodeType::Final1;
    } else if (component == NodeType::Final1 && A.final_states[idx_source_A]) {
      // NodeType::Final1 -> FinalType::Final2 when a final state of A is seen
      component = NodeType::Final2;
    } else if (component == NodeType::Final2 && B.final_states[idx_source_B]) {
      // NodeType::Final2 -> NodeType::Initial when a final state of B is seen
      component = NodeType::Initial;
    }

    // Explore out edges of u_A in A and match them with out edges of u_B in B.
    // BGL_FORALL_OUTEDGES(u_A, e_A, A.graph, graph_t) {
    for (auto [itr_A, end_A] = boost::out_edges(u_A, A.graph); itr_A != end_A;
         ++itr_A) {
      auto symbol = label_A[*itr_A];

      auto target_A = boost::target(*itr_A, A.graph);
      auto idx_target_A = index_A[target_A];

      // BGL_FORALL_OUTEDGES(u_B, e_B, B.graph, graph_t) {
      for (auto [itr_B, end_B] = boost::out_edges(u_B, B.graph); itr_B != end_B;
           ++itr_B) {
        if (symbol != label_B[*itr_B]) {
          continue;
        }

        auto target_B = boost::target(*itr_B, B.graph);
        auto idx_target_B = index_B[target_B];

        DBG(OutputType::Debug,
            std::print("  {:0{}b}  -->  ({:{}}, {:{}}, {})", symbol, C_width,
                       idx_target_A, A_width, idx_target_B, B_width,
                       component));

        auto tuple = std::make_tuple(idx_target_A, idx_target_B, component);
        auto itr = map.find(tuple);

        // Add a new vertex to the product machine.
        if (itr == map.end()) {
          DBG(OutputType::Debug, std::print("  *"));

          auto v = boost::add_vertex(C->graph);

          if (component == NodeType::Initial) {
            type_C[v] = NodeType::Final;
          } else {
            type_C[v] = NodeType::None;
          }

          itr = map.insert({tuple, v}).first;

          queue.push({idx_target_A, idx_target_B, component, v});
        }

        // Add a new edge to the target vertex.
        auto [e_C, added] = boost::add_edge(u_C, itr->second, C->graph);
        label_C[e_C] = symbol;

        DBG(OutputType::Debug, std::print("\n"));
      }
    }

    DBG(OutputType::Debug, std::print("\n"));
  }

  C->Clean();
  DBG(OutputType::Debug, C->Print());

  return C;
}

/**
 * Given two Büchi automata, produce the union automaton.
 *
 * Merge the two disjoint graphs into a single graph with two components.
 **/
std::unique_ptr<BuchiAutomaton> DisjointUnion(const BuchiAutomaton& A,
                                              const BuchiAutomaton& B) {
  auto num_alphabet = std::max(A.num_alphabet, B.num_alphabet);
  auto num_vertices = A.num_vertices + B.num_vertices;
  auto M = std::make_unique<BuchiAutomaton>(num_alphabet, num_vertices);

  auto label = boost::get(boost::edge_name, M->graph);
  auto state = boost::get(boost::vertex_name, M->graph);

  auto index_A = boost::get(boost::vertex_index, A.graph);
  auto state_A = boost::get(boost::vertex_name, A.graph);
  auto label_A = boost::get(boost::edge_name, A.graph);

  for (auto i = 0UL; i < A.num_vertices; i++) {
    auto u = boost::vertex(i, M->graph);
    auto u_A = boost::vertex(i, A.graph);

    if (A.initial_states[i]) {
      M->initial_states.set(i);
    }

    if (A.final_states[i]) {
      M->final_states.set(i);
    }

    for (auto [itr, end] = boost::out_edges(u_A, A.graph); itr != end; ++itr) {
      auto v_A = boost::target(*itr, A.graph);

      auto index = index_A[v_A];
      auto symbol = label_A[*itr];

      auto v = boost::vertex(index, M->graph);

      auto [e, b] = boost::add_edge(u, v, M->graph);
      label[e] = symbol;
    }

    state[u] = state_A[u_A];
  }

  auto index_B = boost::get(boost::vertex_index, B.graph);
  auto state_B = boost::get(boost::vertex_name, B.graph);
  auto label_B = boost::get(boost::edge_name, B.graph);

  for (auto i = 0UL; i < B.num_vertices; i++) {
    auto u = boost::vertex(i + A.num_vertices, M->graph);
    auto u_B = boost::vertex(i, B.graph);

    if (B.initial_states[i]) {
      M->initial_states.set(i + A.num_vertices);
    }

    if (B.final_states[i]) {
      M->final_states.set(i + A.num_vertices);
    }

    for (auto [itr, end] = boost::out_edges(u_B, B.graph); itr != end; ++itr) {
      auto v_B = boost::target(*itr, B.graph);

      auto index = index_B[v_B] + A.num_vertices;
      auto symbol = label_B[*itr];

      auto v = boost::vertex(index, M->graph);

      auto [e, b] = boost::add_edge(u, v, M->graph);
      label[e] = symbol;
    }

    state[u] = state_B[u_B];
  }

  M->num_edges = A.num_edges + B.num_edges;

  DBG(OutputType::General, M->Print());

  return M;
}

}  // namespace omega
