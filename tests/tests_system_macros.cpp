// The C library defines minor(dev), major(dev) and makedev(maj, min) as function-like macros:
// <sys/sysmacros.h> with glibc (included by <sys/types.h> before glibc 2.28, as in the 2.17 sysroot
// of conda-forge), <sys/types.h> on macOS. A function or a lambda of gbs called by one of these
// names stops compiling after them (gbs-brep/fillet.h, then gbs-brep/full_round.h, had a lambda
// `minor`).
//
// The macros of the C library are not enough to catch it here: in a template never instantiated (as
// most of gbs-brep is), `minor(x.p[1])` expands to an expression that still depends on the template
// parameters, and the compiler reports nothing until the instantiation (the full_round.h case went
// through this test and broke the conda-forge build). So the system headers are read first (their
// include guards keep them from coming back later), then the three names are redefined as calls,
// without arguments, to functions declared nowhere: a call that does not depend on any template
// parameter, an error as soon as the compiler reads it, in a template or not, instantiated or not.
#if __has_include(<sys/sysmacros.h>)
#include <sys/sysmacros.h>
#endif
#if __has_include(<sys/types.h>)
#include <sys/types.h>
#endif
#undef minor
#undef major
#undef makedev
#define minor(dev) gbs_calls_the_c_library_macro_minor()
#define major(dev) gbs_calls_the_c_library_macro_major()
#define makedev(maj, min) gbs_calls_the_c_library_macro_makedev()

#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-io/iges_brep.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>

#include <string_view>

#define GBS_SYSTEM_MACROS_STR_(x) #x
#define GBS_SYSTEM_MACROS_STR(x) GBS_SYSTEM_MACROS_STR_(x)

TEST(tests_system_macros, headers_compile_after_them)
{
    // still the trapped macros: no header undefined or redefined them before the end
    ASSERT_EQ(std::string_view{GBS_SYSTEM_MACROS_STR(minor(0))}, std::string_view{"gbs_calls_the_c_library_macro_minor()"});
    ASSERT_EQ(std::string_view{GBS_SYSTEM_MACROS_STR(major(0))}, std::string_view{"gbs_calls_the_c_library_macro_major()"});
    ASSERT_EQ(std::string_view{GBS_SYSTEM_MACROS_STR(makedev(0, 0))}, std::string_view{"gbs_calls_the_c_library_macro_makedev()"});
}
