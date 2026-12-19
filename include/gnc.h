#ifndef GNC_H
#define GNC_H
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32)
#  ifdef GNC_BUILD_LIB
#    define GNC_PUBLIC __declspec(dllexport)
#  else
#    define GNC_PUBLIC __declspec(dllimport)
#  endif
#else
#  define GNC_PUBLIC __attribute__((visibility("default")))
#endif

/* Returns the GNC semantic version string (e.g., "1.0.0"). */
GNC_PUBLIC const char* gnc_version(void);

/* Executes any GNC CLI command in-process (zero fork/exec overhead), capturing
 * stdout and stderr into heap-allocated NUL-terminated strings that must be
 * released with gnc_free_string(). Only text is safe to capture. Write binary
 * archives and BGZF streams to files. Calls serialize and redirect the process
 * C++ standard streams during capture. argv[0] should be "gnc". Returns 0 on success. */
GNC_PUBLIC int gnc_run_cli_capture(
    int argc,
    const char* const* argv,
    char** out_stdout,
    char** out_stderr
);

/* Direct archives only. Open and fetch return NULL on failure. Use exact
 * record names and zero-based half-open bounds. Free each returned string
 * with gnc_free_string. Finish all requests before closing the handle. */
typedef struct gnc_reader gnc_reader;
GNC_PUBLIC gnc_reader* gnc_reader_open(const char* path);
GNC_PUBLIC char* gnc_reader_fetch(const gnc_reader* reader, const char* name, size_t lo, size_t hi);
GNC_PUBLIC void gnc_reader_close(gnc_reader* reader);

/* Releases a captured or fetched string. Safe to call with NULL. */
GNC_PUBLIC void gnc_free_string(char* ptr);

#ifdef __cplusplus
}
#endif

#endif /* GNC_H */
