#define BOOST_TEST_MODULE OmegaTest

#include <boost/dynamic_bitset.hpp>
#include <boost/test/included/unit_test.hpp>
#include <cstdlib>
#include <format>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Automaton.h"
#include "BuchiAutomaton.h"
#include "ECA.h"
#include "RabinAutomaton.h"
#include "Util.h"

using namespace omega;

boost::dynamic_bitset<> make_bitset(std::string s) {
  return boost::dynamic_bitset<>(std::move(s));
}

extern int verbose;

struct GlobalFixture {
  void setup() {
    verbose = std::to_underlying(omega::OutputType::Quiet);

    const std::string_view flag = "--verbose";
    const std::string_view flageq = "--verbose=";
    auto& suite = boost::unit_test::framework::master_test_suite();
    for (auto i = 1; i < suite.argc; i++) {
      std::string arg = suite.argv[i];
      if (arg == flag) {
        if (i + 1 < suite.argc) {
          const char* value = suite.argv[i + 1];
          char* end = nullptr;
          const auto v = std::strtol(value, &end, 10);
          if (end != value && *end == '\0') {
            verbose = static_cast<int>(v);
            i++;
          }
        }
      } else if (arg.rfind(flageq, 0) == 0) {
        const char* value = arg.c_str() + flageq.size();
        char* end = nullptr;
        const auto v = std::strtol(value, &end, 10);
        if (end != value && *end == '\0') {
          verbose = static_cast<int>(v);
        }
      }
    }
  }

  void teardown() {}
};

BOOST_TEST_GLOBAL_FIXTURE(GlobalFixture);

BOOST_AUTO_TEST_SUITE(DeterminizeTests)

BOOST_AUTO_TEST_CASE(DeterminizeTest1) {
  BuchiAutomaton B(2, 2);

  // Accepts strings with a finite number of 1s followed by infinitely many 0s
  TransitionMap m = {
      {{0, 0}, 0},
      {{0, 1}, 0},
      {{0, 0}, 1},
      {{1, 0}, 1},
  };

  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("10");
  B.Init(m);

  B.Print();

  auto R = B.Determinize(m);

  BOOST_CHECK_EQUAL(R->num_vertices, 2);
  BOOST_CHECK_EQUAL(R->num_edges, 4);

  auto col = {RabinPair("01", "10")};
  BOOST_CHECK_EQUAL_COLLECTIONS(R->pairs.begin(), R->pairs.end(), col.begin(),
                                col.end());
}

BOOST_AUTO_TEST_CASE(DeterminizeTest2) {
  BuchiAutomaton B(2, 2);

  // Accepts strings with a finite number of 1s (at least 1) followed by
  // infinitely many 0s
  TransitionMap m = {
      {{0, 0}, 0},
      {{0, 1}, 0},
      {{0, 1}, 1},
      {{1, 0}, 1},
  };

  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("10");
  B.Init(m);

  B.Print();

  auto R = B.Determinize(m);

  BOOST_CHECK_EQUAL(R->num_vertices, 3);
  BOOST_CHECK_EQUAL(R->num_edges, 6);

  auto col = {RabinPair("101", "010"), RabinPair("011", "100")};
  BOOST_CHECK_EQUAL_COLLECTIONS(R->pairs.begin(), R->pairs.end(), col.begin(),
                                col.end());
}

BOOST_AUTO_TEST_CASE(DeterminizeTest3) {
  BuchiAutomaton B(3, 2);

  // Accepts strings where every occurrence of the symbol 2 is followed, later
  // in the word, by at least one 0
  TransitionMap m = {
      {{0, 0}, 0}, {{0, 1}, 0}, {{0, 1}, 1}, {{0, 2}, 1},
      {{1, 0}, 0}, {{1, 1}, 1}, {{1, 2}, 1},
  };

  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("01");
  B.Init(m);

  B.Print();

  omega::DeterminizeOpts opts;
  opts.SwapUpdateCreate = true;
  auto R = B.Determinize(m, opts);
  R->Minimize();

  BOOST_CHECK_EQUAL(R->num_vertices, 4);
  BOOST_CHECK_EQUAL(R->num_edges, 12);

  auto col = {RabinPair("0000", "0011")};
  BOOST_CHECK_EQUAL_COLLECTIONS(R->pairs.begin(), R->pairs.end(), col.begin(),
                                col.end());
}

BOOST_AUTO_TEST_SUITE_END()

// --- New test coverage ---------------------------------------------------
//
// Tests below are grouped by topic. Whenever an assertion is a numeric
// quantity that would normally be hard to hand-derive (num_vertices,
// num_edges, etc. for new automata) it is justified by an invariant that
// must hold for any correct implementation -- never by a hand-computed
// determinization result. The few places where we compare against a
// concrete "characterization" value follow the same style as the existing
// DeterminizeTest1/2/3 cases.

BOOST_AUTO_TEST_SUITE(DeterminizeInvariants)

// Determinization is a deterministic function of its input: running it
// twice on the same input must produce identical Rabin automata
// (same vertex/edge counts and the same set of accepting pairs).
BOOST_AUTO_TEST_CASE(DeterminizeIsReproducible) {
  BuchiAutomaton B(2, 2);
  TransitionMap m = {
      {{0, 0}, 0},
      {{0, 1}, 0},
      {{0, 1}, 1},
      {{1, 0}, 1},
  };
  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("10");
  B.Init(m);

  auto R1 = B.Determinize(m);

  BuchiAutomaton B2(2, 2);
  B2.initial_states = make_bitset("01");
  B2.final_states = make_bitset("10");
  B2.Init(m);
  auto R2 = B2.Determinize(m);

  BOOST_TEST(R1->num_vertices == R2->num_vertices);
  BOOST_TEST(R1->num_edges == R2->num_edges);
  BOOST_CHECK_EQUAL_COLLECTIONS(R1->pairs.begin(), R1->pairs.end(),
                                R2->pairs.begin(), R2->pairs.end());
}

// Every RabinPair produced by Determinize must have left/right bitsets
// whose width matches the determinized state space (num_vertices), and
// all pairs in the same automaton must share that width. Also, the
// resulting automaton must be non-trivial (>0 vertices, >0 edges).
BOOST_AUTO_TEST_CASE(DeterminizePairsHaveUniformWidth) {
  BuchiAutomaton B(2, 2);
  TransitionMap m = {
      {{0, 0}, 0},
      {{0, 1}, 0},
      {{0, 1}, 1},
      {{1, 0}, 1},
  };
  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("10");
  B.Init(m);

  auto R = B.Determinize(m);

  BOOST_TEST(R->num_vertices > 0u);
  BOOST_TEST(R->num_edges > 0u);
  BOOST_TEST(R->pairs.size() > 0u);

  for (const auto& p : R->pairs) {
    BOOST_TEST(p.left.size() == R->num_vertices);
    BOOST_TEST(p.right.size() == R->num_vertices);
  }
}

// Minimize() should be idempotent: minimizing an already-minimized
// automaton must not change its size or accepting pairs.
BOOST_AUTO_TEST_CASE(MinimizeIsIdempotent) {
  BuchiAutomaton B(3, 2);
  TransitionMap m = {
      {{0, 0}, 0}, {{0, 1}, 0}, {{0, 1}, 1}, {{0, 2}, 1},
      {{1, 0}, 0}, {{1, 1}, 1}, {{1, 2}, 1},
  };
  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("01");
  B.Init(m);

  omega::DeterminizeOpts opts;
  opts.SwapUpdateCreate = true;
  auto R = B.Determinize(m, opts);
  R->Minimize();

  const auto v = R->num_vertices;
  const auto e = R->num_edges;
  const auto pairs = R->pairs;

  R->Minimize();

  BOOST_TEST(R->num_vertices == v);
  BOOST_TEST(R->num_edges == e);
  BOOST_CHECK_EQUAL_COLLECTIONS(R->pairs.begin(), R->pairs.end(), pairs.begin(),
                                pairs.end());
}

BOOST_AUTO_TEST_SUITE_END()

// -------------------------------------------------------------------------
// Empty
// -------------------------------------------------------------------------
//
// Empty() decides whether the omega-language recognized by a Buchi automaton
// is empty. By the standard characterization, the language is non-empty iff
// some final state lies on a reachable cycle (equivalently, a final state in a
// non-trivial strongly connected component is reachable from an initial state).
// Every expectation below follows directly from that invariant for a
// hand-constructed graph, never from an opaque computed result.

BOOST_AUTO_TEST_SUITE(EmptyTests)

// A Buchi automaton with no final states accepts nothing.
BOOST_AUTO_TEST_CASE(NoFinalStatesIsEmpty) {
  BuchiAutomaton B(2, 1);
  TransitionMap m = {
      {{0, 0}, 0},
  };
  B.initial_states = make_bitset("1");
  B.final_states = make_bitset("0");
  B.Init(m);

  BOOST_TEST(B.Empty() == true);
}

// A single initial+final state with a self loop has an accepting run
// (the loop visits the final state infinitely often), so the language is
// non-empty.
BOOST_AUTO_TEST_CASE(FinalSelfLoopIsNonEmpty) {
  BuchiAutomaton B(2, 1);
  TransitionMap m = {
      {{0, 0}, 0},
  };
  B.initial_states = make_bitset("1");
  B.final_states = make_bitset("1");
  B.Init(m);

  BOOST_TEST(B.Empty() == false);
}

// A final state with no incoming cycle cannot be visited infinitely often:
// state 0 (initial) transitions once to state 1 (final), which is a sink.
// There is no accepting run, so the language is empty.
BOOST_AUTO_TEST_CASE(FinalWithoutCycleIsEmpty) {
  BuchiAutomaton B(2, 2);
  TransitionMap m = {
      {{0, 0}, 1},
  };
  B.initial_states = make_bitset("01");
  B.final_states = make_bitset("10");
  B.Init(m);

  BOOST_TEST(B.Empty() == true);
}

// A final state on a reachable non-trivial cycle yields an accepting run.
// state 0 (initial) reaches the 2-cycle 1 <-> 2, whose member 2 is final.
BOOST_AUTO_TEST_CASE(ReachableFinalCycleIsNonEmpty) {
  BuchiAutomaton B(2, 3);
  TransitionMap m = {
      {{0, 0}, 1},
      {{1, 0}, 2},
      {{2, 0}, 1},
  };
  B.initial_states = make_bitset("001");
  B.final_states = make_bitset("100");
  B.Init(m);

  BOOST_TEST(B.Empty() == false);
}

// The same final cycle 1 <-> 2 exists, but no initial state reaches it
// (state 0 is the only initial state and has no outgoing edges). With the
// accepting cycle unreachable, the language is empty.
BOOST_AUTO_TEST_CASE(UnreachableFinalCycleIsEmpty) {
  BuchiAutomaton B(2, 3);
  TransitionMap m = {
      {{1, 0}, 2},
      {{2, 0}, 1},
  };
  B.initial_states = make_bitset("001");
  B.final_states = make_bitset("100");
  B.Init(m);

  BOOST_TEST(B.Empty() == true);
}

// With multiple initial states, an accepting cycle reachable from only one of
// them still makes the language non-empty. Here state 0 is a dead initial
// state while state 1 (also initial) reaches the final cycle 2 <-> 3.
BOOST_AUTO_TEST_CASE(MultipleInitialStatesReachableIsNonEmpty) {
  BuchiAutomaton B(2, 4);
  TransitionMap m = {
      {{1, 0}, 2},
      {{2, 0}, 3},
      {{3, 0}, 2},
  };
  B.initial_states = make_bitset("0011");
  B.final_states = make_bitset("1000");
  B.Init(m);

  BOOST_TEST(B.Empty() == false);
}

// With multiple initial states but no accepting cycle reachable from any of
// them (both initial states lead to distinct sinks), the language is empty.
BOOST_AUTO_TEST_CASE(MultipleInitialStatesNoCycleIsEmpty) {
  BuchiAutomaton B(2, 4);
  TransitionMap m = {
      {{0, 0}, 2},
      {{1, 0}, 3},
  };
  B.initial_states = make_bitset("0011");
  B.final_states = make_bitset("1000");
  B.Init(m);

  BOOST_TEST(B.Empty() == true);
}

// A non-final state on a cycle does not make the language non-empty: the only
// cycle 1 <-> 2 contains no final state, and the lone final state 0 is not on
// any cycle.
BOOST_AUTO_TEST_CASE(NonFinalCycleIsEmpty) {
  BuchiAutomaton B(2, 3);
  TransitionMap m = {
      {{0, 0}, 1},
      {{1, 0}, 2},
      {{2, 0}, 1},
  };
  B.initial_states = make_bitset("001");
  B.final_states = make_bitset("001");
  B.Init(m);

  BOOST_TEST(B.Empty() == true);
}

BOOST_AUTO_TEST_SUITE_END()

// -------------------------------------------------------------------------
// RabinPair
// -------------------------------------------------------------------------

BOOST_AUTO_TEST_SUITE(RabinPairTests)

// The (size_type) ctor must produce two zero-initialized bitsets of the
// requested width.
BOOST_AUTO_TEST_CASE(NumBitsCtorIsZeroInitialized) {
  RabinPair p(5);
  BOOST_TEST(p.left.size() == 5u);
  BOOST_TEST(p.right.size() == 5u);
  BOOST_TEST(p.left.none());
  BOOST_TEST(p.right.none());
}

// The (string,string) and (bitset,bitset) ctors must agree, since
// dynamic_bitset(std::string) is the documented way to build one from a
// 0/1 string.
BOOST_AUTO_TEST_CASE(StringAndBitsetCtorsAgree) {
  RabinPair a("101", "010");
  RabinPair b(make_bitset("101"), make_bitset("010"));
  BOOST_TEST(a == b);
  BOOST_TEST(!(a != b));
}

// Equality is reflexive and symmetric; inequality is its negation.
BOOST_AUTO_TEST_CASE(EqualityIsReflexiveAndSymmetric) {
  RabinPair a("101", "010");
  RabinPair b("101", "010");
  RabinPair c("100", "010");

  BOOST_TEST(a == a);
  BOOST_TEST(a == b);
  BOOST_TEST(b == a);
  BOOST_TEST(a != c);
  BOOST_TEST(c != a);
  BOOST_TEST(!(a == c));
}

// Reset() clears both sides while preserving width.
BOOST_AUTO_TEST_CASE(ResetClearsBitsKeepsWidth) {
  RabinPair p("101", "110");
  const auto w_left = p.left.size();
  const auto w_right = p.right.size();

  p.Reset();

  BOOST_TEST(p.left.size() == w_left);
  BOOST_TEST(p.right.size() == w_right);
  BOOST_TEST(p.left.none());
  BOOST_TEST(p.right.none());
}

// Resize() resets bits and changes both sides to the requested width.
BOOST_AUTO_TEST_CASE(ResizeChangesWidthAndResets) {
  RabinPair p("1010", "0101");
  p.Resize(7);

  BOOST_TEST(p.left.size() == 7u);
  BOOST_TEST(p.right.size() == 7u);
  BOOST_TEST(p.left.none());
  BOOST_TEST(p.right.none());
}

// operator<< must round-trip through std::ostringstream and produce a
// non-empty string for non-trivial inputs.
BOOST_AUTO_TEST_CASE(StreamOperatorProducesOutput) {
  RabinPair p("101", "010");
  std::ostringstream os;
  os << p;
  const auto s = os.str();
  BOOST_TEST(!s.empty());
}

BOOST_AUTO_TEST_SUITE_END()

// -------------------------------------------------------------------------
// std::hash specializations and std::formatter for dynamic_bitset
// -------------------------------------------------------------------------

BOOST_AUTO_TEST_SUITE(UtilTests)

// Equal keys must hash equal (the basic hash invariant). Combined with
// operator==, that's enough for use as an unordered_map key.
BOOST_AUTO_TEST_CASE(PairHashIsConsistent) {
  std::hash<std::pair<int, int>> h;
  std::pair<int, int> a{3, 7};
  std::pair<int, int> b{3, 7};

  BOOST_TEST(h(a) == h(b));

  std::unordered_map<std::pair<int, int>, std::string> m;
  m[{1, 2}] = "x";
  m[{3, 4}] = "y";
  BOOST_TEST(m.at({1, 2}) == "x");
  BOOST_TEST(m.at({3, 4}) == "y");
}

BOOST_AUTO_TEST_CASE(TupleHashIsConsistent) {
  std::hash<std::tuple<int, int, int>> h;
  std::tuple<int, int, int> a{1, 2, 3};
  std::tuple<int, int, int> b{1, 2, 3};

  BOOST_TEST(h(a) == h(b));

  std::unordered_map<std::tuple<int, int, int>, int> m;
  m[{1, 2, 3}] = 10;
  m[{4, 5, 6}] = 20;
  BOOST_TEST((m.at({1, 2, 3}) == 10));
  BOOST_TEST((m.at({4, 5, 6}) == 20));
}

// std::format("{}", bs) must agree with boost::to_string(bs) since that
// is exactly what the formatter delegates to.
BOOST_AUTO_TEST_CASE(BitsetFormatterMatchesBoostToString) {
  auto bs = make_bitset("10110");
  std::string expected;
  boost::to_string(bs, expected);
  BOOST_TEST(std::format("{}", bs) == expected);

  auto empty = boost::dynamic_bitset<>{};
  std::string expected_empty;
  boost::to_string(empty, expected_empty);
  BOOST_TEST(std::format("{}", empty) == expected_empty);
}

BOOST_AUTO_TEST_SUITE_END()

// -------------------------------------------------------------------------
// ECA predicates
// -------------------------------------------------------------------------

BOOST_AUTO_TEST_SUITE(ECA_Predicates)

// Surjectivity / injectivity for the trivial constant rules: rule 0 maps
// everything to all-zeros, rule 255 maps everything to all-ones, so
// neither is injective nor surjective
// Rule 204 is the identity, so it is both (bijective)
// Rule 51 is the negation of the identity, so it is also both
BOOST_AUTO_TEST_CASE(InjectiveSurjectiveTrivialRules) {
  for (auto rule : {0, 255}) {
    BOOST_TEST(Injective(rule) == false);
    BOOST_TEST(Surjective(rule) == false);
  }

  for (auto rule : {51, 204}) {
    BOOST_TEST(Injective(rule) == true);
    BOOST_TEST(Surjective(rule) == true);
  }
}

// The all-zero configuration is a 1-cycle of every rule whose lookup table
// sends 000 -> 0 (i.e. rule bit 0 is 0). Cycle(rule, 1) is equivalent to
// FixedPoint(rule) (the implementation imposes no inequality constraint when
// k == 1), so we restate that link here
// Rule 51 sets bit 0 = 1, so 000 -> 1 and the all-zero configuration is *not*
// fixed; in fact rule 51 has no fixed point at all, so Cycle(51, 1) is false
// Rule 0 sends every cell to 0, so the all-zero configuration is fixed
// Rule 255 sends every cell to 1, so the all-one configuration is fixed
// Rule 204 is the identity rule (new cell == middle cell), so every
// configuration is fixed
// Rule 51 has lookup table 0b00110011: bit i of the rule selects new cell
// value for neighborhood i (= 4*l + 2*m + r)
// The output equals (NOT m), independent of l and r
// A configuration x is a fixed point iff x_i == NOT x_i for every i, which is
// impossible -- therefore no fixed point exists
BOOST_AUTO_TEST_CASE(CycleOneMatchesFixedPoint) {
  std::map<int_type, bool> expected = {
      {0, true},
      {51, false},
      {204, true},
      {255, true},
  };

  for (auto [rule, result] : expected) {
    BOOST_TEST(Cycle(rule, 1) == result);
    BOOST_CHECK_EQUAL(Cycle(rule, 1), FixedPoint(rule));
  }
}

// InDegree(rule, k) is true iff some configuration y has in-degree exactly k,
// i.e. it has exactly k distinct preimages under one application of the global
// map (and no others)
//
// For one-way infinite ECAs (left boundary x_{-1} = 0) the rules fall into a
// few classes:
//   - Constant rules 0 and 255 collapse every configuration onto a single
//     image, so the only configuration in the image has infinite in-degree and
//     no configuration has a finite in-degree -- neither k = 1 nor k = 2 holds
//   - Boundary-invertible (bijective) rules have in-degree exactly 1
//     everywhere, so InDegree(rule, 1) is true and InDegree(rule, 2) is false:
//       * 204 is the identity (output == centre cell)
//       * 51 is its complement (output == NOT centre cell)
//       * 240 outputs the left neighbour and 195 its complement
//       * 60 outputs left XOR centre
//   - Two-to-one rules have in-degree exactly 2 everywhere, so
//     InDegree(rule, 1) is false and InDegree(rule, 2) is true:
//       * 170 outputs the right neighbour (the right-most cell is free)
//       * 90 outputs left XOR right, 150 outputs left XOR centre XOR right
//       * 105 is the complement of 150, and 154 is also two-to-one
BOOST_AUTO_TEST_CASE(InDegreeOneAndTwo) {
  // rule -> {expected InDegree(rule, 1), expected InDegree(rule, 2)}
  std::map<int_type, std::vector<bool>> expected = {
      {0, {false, false}},  {255, {false, false}}, {204, {true, false}},
      {51, {true, false}},  {60, {true, false}},   {195, {true, false}},
      {240, {true, false}}, {170, {false, true}},  {150, {false, true}},
      {90, {false, true}},  {105, {false, true}},  {154, {false, true}},
  };

  for (auto [rule, result] : expected) {
    for (auto k = 1; k <= 2; k++) {
      BOOST_TEST(InDegree(rule, k) == result[k - 1],
                 std::format("InDegree({}, {})", rule, k));
    }
  }
}

// InDegree(rule, 3) is true iff some configuration y has exactly three distinct
// preimages under one application of the global map.
//
// False cases (no configuration has in-degree exactly three):
//   - The constant rules 0 and 255 collapse everything onto a single image with
//     infinite in-degree, so no finite in-degree occurs at all.
//   - The boundary-invertible (bijective) rules 204, 51, 60, 195 and 240 have
//     in-degree exactly 1 for every configuration.
//   - The two-to-one rules 170, 90, 150, 105 and 154 have in-degree exactly 2
//     for every configuration.
//   In each of these classes the in-degree is the same for every configuration
//   (1, 2, or infinite), so three is never attained.
//
// True cases: rules whose preimage count is non-uniform can have a
// configuration with exactly three preimages. Rule 1 (output 1 only on the all
// zero neighbourhood) is the smallest example. Take the configuration
//     y = 0 0 0 0 1 1 1 1 ...   (four zeros followed by all ones).
// With the left boundary x_{-1} = 0, the four leading zeros of y force x_2 = 1
// and x_j = 0 for all j >= 3, while the only remaining freedom is the pair
// (x_0, x_1), which must avoid (0, 0). That leaves exactly three preimages:
//     0 1 1 0 0 0 ...,   1 0 1 0 0 0 ...,   1 1 1 0 0 0 ...
// so InDegree(1, 3) holds. Rules 2 and 3 likewise admit a configuration with
// exactly three preimages.
BOOST_AUTO_TEST_CASE(InDegreeThree) {
  std::map<int_type, bool> expected = {
      // constant rules: only image has infinite in-degree
      {0, false},
      {255, false},
      // bijective rules: in-degree 1 everywhere
      {204, false},
      {51, false},
      {60, false},
      {195, false},
      {240, false},
      // two-to-one rules: in-degree 2 everywhere
      {170, false},
      {90, false},
      {150, false},
      {105, false},
      {154, false},
      // non-uniform rules with a configuration of in-degree exactly 3
      {1, true},
      {2, true},
      {3, true},
  };

  for (auto [rule, result] : expected) {
    BOOST_TEST(InDegree(rule, 3) == result,
               std::format("InDegree({}, 3)", rule));
  }
}

// Predecessor(rule, k) is true iff there exists a target configuration y --
// which is neither the all-zero nor the all-one configuration (both excluded by
// the forbidden-pattern filter "0*" / "1*" inside Predecessor) -- that has at
// least k distinct preimages under one application of the global map.
//
// This mirrors the in-degree classes used above, but asks "at least k" rather
// than "exactly k":
//   - Constant rules 0 and 255 send every configuration onto a single image
//     (all-zeros for 0, all-ones for 255). That sole image is exactly the
//     configuration excluded by the filter, so no admissible y has any preimage
//     and Predecessor is false for every k.
//   - Boundary-invertible (bijective) rules have in-degree exactly 1 for every
//     configuration, so an admissible y has one preimage: Predecessor holds for
//     k = 1 but not k = 2 or 3.
//       * 204 is the identity, 51 its complement (NOT centre)
//       * 240 outputs the left neighbour, 60 outputs left XOR centre
//   - Two-to-one rules have in-degree exactly 2 for every configuration, so
//     Predecessor holds for k = 1 and k = 2 but not k = 3.
//       * 170 outputs the right neighbour, 90 outputs left XOR right,
//         150 outputs left XOR centre XOR right, 105 is the complement of 150
BOOST_AUTO_TEST_CASE(PredecessorUniformClasses) {
  // rule -> {Predecessor(rule, 1), Predecessor(rule, 2), Predecessor(rule, 3)}
  std::map<int_type, std::vector<bool>> expected = {
      // constant rules: their only image is the excluded all-0 / all-1 config
      {0, {false, false, false}},
      {255, {false, false, false}},
      // bijective rules: in-degree 1 everywhere
      {204, {true, false, false}},
      {51, {true, false, false}},
      {60, {true, false, false}},
      {240, {true, false, false}},
      // two-to-one rules: in-degree 2 everywhere
      {90, {true, true, false}},
      {170, {true, true, false}},
      {150, {true, true, false}},
      {105, {true, true, false}},
  };

  for (auto [rule, result] : expected) {
    for (auto k = 1; k <= 3; k++) {
      BOOST_TEST(Predecessor(rule, k) == result[k - 1],
                 std::format("Predecessor({}, {})", rule, k));
    }
  }
}

// Rules whose preimage count is non-uniform can drive some admissible target
// configuration to three or more distinct preimages, so Predecessor holds at
// k = 1, 2 and 3. Rule 1 (output 1 only on the all-zero neighbourhood) is the
// smallest example: the configuration 0 0 0 0 1 1 1 1 ... already has exactly
// three preimages (see the InDegree(1, 3) analysis above), and its neighbours
// rules 2 and 3 behave the same way. Rule 110 -- the Turing-complete rule -- is
// likewise richly non-uniform. None of these images are the excluded all-0 /
// all-1 configurations.
BOOST_AUTO_TEST_CASE(PredecessorNonUniform) {
  for (auto rule : {1, 2, 3, 110}) {
    for (auto k = 1; k <= 3; k++) {
      BOOST_TEST(Predecessor(rule, k) == true,
                 std::format("Predecessor({}, {})", rule, k));
    }
  }
}

// A configuration with at least k preimages also has at least k-1 preimages, so
// Predecessor(rule, k) must imply Predecessor(rule, k-1). Check this monotonic
// staircase across a spread of rules covering each in-degree class.
BOOST_AUTO_TEST_CASE(PredecessorMonotoneInK) {
  for (auto rule : {0, 204, 90, 110}) {
    for (auto k = 2; k <= 3; k++) {
      if (Predecessor(rule, k)) {
        BOOST_TEST(
            Predecessor(rule, k - 1) == true,
            std::format("Predecessor({}, {}) implies Predecessor({}, {})", rule,
                        k, rule, k - 1));
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(ECATest1, *boost::unit_test::disabled()) {
  Run(110, 1, {});
}

BOOST_AUTO_TEST_CASE(BaseTest) {
  BOOST_TEST(Cycle(0, 2) == false);
  BOOST_TEST(Cycle(255, 2) == false);
  BOOST_TEST(Nilpotent(0, 1) == true);
  BOOST_TEST(Nilpotent(204, 1) == true);
  BOOST_TEST(Nilpotent(255, 1) == true);
  BOOST_TEST(Shift(2, 1, ShiftType::Left) == true);
  BOOST_TEST(Shift(0, 1, ShiftType::Right) == false);
  BOOST_TEST(Shift(16, 1, ShiftType::Right) == true);
  BOOST_TEST(Shift(255, 1, ShiftType::Right) == false);
}

BOOST_AUTO_TEST_CASE(Rule110Test) {
  BOOST_TEST(Injective(110) == false);
  BOOST_TEST(Surjective(110) == false);
  BOOST_TEST(Cycle(110, 1) == true);
  BOOST_TEST(Cycle(110, 2) == true);
  BOOST_TEST(Cycle(110, 3) == true);
  BOOST_TEST(Cycle(110, 5) == true);
  BOOST_TEST(Cycle(110, 7) == true);
  BOOST_TEST(Nilpotent(110, 2) == false);
}

BOOST_AUTO_TEST_SUITE_END()
