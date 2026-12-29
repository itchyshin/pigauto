// The coverage job compiles without optimisation (-O0), which makes the matrix code up to 200 times
// slower. With g++ this asks for optimised code there as well. In a normal build, which is
// optimised already, it does nothing. It has to come before every other include.
#if defined(__GNUC__) && !defined(__clang__) && !defined(__OPTIMIZE__)
#pragma GCC optimize("O2", "inline", "inline-functions", "inline-small-functions")
#endif
