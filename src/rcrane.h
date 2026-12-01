#ifndef RCRANE_H
#define RCRANE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* CRANE event correction (--crane). The library given with --crane must export the C API of
 * CRANE's libcrane.so (crane.h):
 *
 *   crane_model *crane_load(const char *hmm_file, float p_stay, float p_skip, float var_scale,
 *                           int window_size, float blend, float prune_threshold,
 *                           float stay_threshold, int remove_noise, int remove_stays);
 *   int64_t crane_correct(crane_model *m, const float *events, int64_t n, float *corrected);
 *   void crane_free(crane_model *m);
 *
 * The model is loaded (and all its precomputation done) once at startup, is read-only afterwards,
 * and is shared by all mapping threads; crane_correct is thread-safe. */

typedef struct ri_crane_s {
	void *dl, *model;
	int64_t (*correct)(void *model, const float *events, int64_t n, float *corrected);
	void (*free)(void *model);
} ri_crane_t;

/**
 * Loads the CRANE library and HMM.
 *
 * @param fn		path to libcrane.so
 * @param hmm		path to the HMM model file
 * @param params	"p_stay,p_skip,var_scale,blend"
 *
 * @return		loaded CRANE context, NULL on failure (reason printed to stderr)
 */
ri_crane_t *ri_crane_load(const char *fn, const char *hmm, const char *params);
void ri_crane_destroy(ri_crane_t *c);

/**
 * Corrects n events in place; the result is never longer than the input.
 *
 * @return		number of corrected events, negative on error
 */
int64_t ri_crane_correct(const ri_crane_t *c, float *events, uint32_t n);

#ifdef __cplusplus
}
#endif
#endif //RCRANE_H
