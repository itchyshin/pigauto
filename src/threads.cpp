// How many threads the matrix library and OpenMP use, read and set.
//
// The functions are looked up by name while R runs, because which library R uses is
// known only then. A library that is not there is reported as absent, and nothing is set.

#include "coverage_build.h"
#include <Rcpp.h>
#include <string>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace {

void* find_symbol(const char* name) {
#ifdef _WIN32
  static const char* files[] = {"Rblas.dll", "libopenblas.dll", "mkl_rt.2.dll", "mkl_rt.1.dll", "mkl_rt.dll",
                                "libgomp-1.dll", "libiomp5md.dll"};
  for (const char* file : files) {
    HMODULE lib = GetModuleHandleA(file);
    if (!lib) continue;
    FARPROC at = GetProcAddress(lib, name);
    if (at) return reinterpret_cast<void*>(at);
  }
  return nullptr;
#else
  return dlsym(RTLD_DEFAULT, name);
#endif
}

template <typename F> F as_function(const char* name) {
  return reinterpret_cast<F>(find_symbol(name));
}

typedef int (*get_int)();
typedef void (*set_int)(int);
typedef long (*get_long)();
typedef void (*set_long)(long);
typedef int (*set_apple)(unsigned int);
typedef unsigned int (*get_apple)();
typedef const char* (*get_text)();

// Libraries whose pair of functions take and give an int. FlexiBLAS comes first: it stands
// in front of the library that does the work.
struct Library { const char* name; const char* get; const char* set; };
const Library plain[] = {
  {"FlexiBLAS", "flexiblas_get_num_threads", "flexiblas_set_num_threads"},
  {"OpenBLAS", "openblas_get_num_threads", "openblas_set_num_threads"},
  {"MKL", "MKL_Get_Max_Threads", "MKL_Set_Num_Threads"}
};

const Library* find_plain() {
  for (const Library& lib : plain) if (find_symbol(lib.get) && find_symbol(lib.set)) return &lib;
  return nullptr;
}
bool has_blis() { return find_symbol("bli_thread_get_num_threads") && find_symbol("bli_thread_set_num_threads"); }
bool has_apple() { return find_symbol("BLASGetThreading") && find_symbol("BLASSetThreading"); }

}  // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List threads_get_cpp() {
  Rcpp::String blas = NA_STRING, config = NA_STRING;
  int blas_threads = NA_INTEGER, omp_threads = NA_INTEGER;
  if (const Library* lib = find_plain()) {
    blas = lib->name;
    blas_threads = as_function<get_int>(lib->get)();
    if (std::string(lib->name) == "OpenBLAS") {
      if (get_text text = as_function<get_text>("openblas_get_config")) config = text();
    }
  } else if (has_blis()) {
    blas = "BLIS";
    blas_threads = static_cast<int>(as_function<get_long>("bli_thread_get_num_threads")());
  } else if (has_apple()) {
    // Apple's library knows only "one" (1) and "many" (0), given here as 1 and missing.
    blas = "Accelerate";
    if (as_function<get_apple>("BLASGetThreading")() == 1U) blas_threads = 1;
  }
  if (find_symbol("omp_set_num_threads")) {
    if (get_int get = as_function<get_int>("omp_get_max_threads")) omp_threads = get();
  }
  return Rcpp::List::create(Rcpp::Named("blas") = blas, Rcpp::Named("blas_threads") = blas_threads,
                            Rcpp::Named("omp_threads") = omp_threads, Rcpp::Named("config") = config);
}

// `NA` leaves a library as it is. Apple's library knows only "one" and "many": 1 means one, `NA`
// (its number as read above) many, and any other number leaves it alone, so that it is never raised.
// OpenMP first: OpenBLAS built with OpenMP takes its number from there at the next call.
// [[Rcpp::export(rng = false)]]
void threads_set_cpp(int omp, int blas) {
  if (omp != NA_INTEGER) if (set_int set = as_function<set_int>("omp_set_num_threads")) set(omp);
  if (const Library* lib = find_plain()) {
    if (blas != NA_INTEGER) as_function<set_int>(lib->set)(blas);
  } else if (has_blis()) {
    if (blas != NA_INTEGER) as_function<set_long>("bli_thread_set_num_threads")(static_cast<long>(blas));
  } else if (has_apple()) {
    if (blas == 1 || blas == NA_INTEGER) as_function<set_apple>("BLASSetThreading")(blas == 1 ? 1U : 0U);
  }
}
