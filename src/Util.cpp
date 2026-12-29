#include "Util.h"

#include <boost/assert.hpp>
#include <boost/stacktrace.hpp>
#include <cstdlib>
#include <iostream>
#include <string>

int verbose = 1;

std::string dotfile = "";
// size_t num_threads = 1;

namespace boost {

void assertion_failed_msg(char const* expr, char const* msg,
                          char const* function, char const* /*file*/,
                          long line) {
  std::cerr << "Expression '" << expr << "' is false in function '" << function
            << "' @" << line << ": " << (msg ? msg : "<...>")
            << ".\nBacktrace:\n"
            << boost::stacktrace::stacktrace() << '\n';
  std::abort();
}

void assertion_failed(char const* expr, char const* function, char const* file,
                      long line) {
  ::boost::assertion_failed_msg(expr, nullptr, function, file, line);
}

}  // namespace boost
