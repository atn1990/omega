#pragma once

// Debug.h
//   Preprocessor debug macros (kept in a header since C++ modules cannot
//   export macros).

#include <ostream>
#include <utility>

extern int verbose;

#ifdef OMEGA_DEBUG
#define DBG(N, x)                         \
  if (verbose >= std::to_underlying(N)) { \
    x;                                    \
  }

#define DBG_VAR(os, var)                                                  \
  (os) << __FILE__ << ":" << __LINE__ << " (" << __func__ << ") " << #var \
       << " = [" << (var) << "]" << std::endl
#else
#define DBG(N, x)
#define DBG_VAR(os, var)
#endif
