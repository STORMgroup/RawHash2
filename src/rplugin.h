#ifndef RPLUGIN_H
#define RPLUGIN_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Segmentation plugin API (--seg-plugin). A plugin is a shared library exporting: */

/**
 * Called once before mapping. Load models and allocate per-thread state here.
 *
 * @param args		string given with --seg-plugin-args ("" if not set)
 * @param n_threads	rh_seg_events() is called with tid in [0, n_threads)
 *
 * @return		plugin context passed to the other functions, NULL on failure
 */
void *rh_seg_init(const char *args, int n_threads);

/**
 * Convert one chunk of a read's raw signal into normalized event values.
 * Called concurrently from up to n_threads threads, never with the same tid at once.
 *
 * @param ctx		context returned by rh_seg_init()
 * @param tid		thread index in [0, n_threads)
 * @param sig		signal values (pA) of the chunk
 * @param n_sig		length of $sig
 * @param events	output buffer with room for n_sig events
 *
 * @return		number of events written to $events, negative on error
 */
int rh_seg_events(void *ctx, int tid, const float *sig, uint32_t n_sig, float *events);

/** Optional: free the context returned by rh_seg_init() */
void rh_seg_destroy(void *ctx);

typedef struct ri_seg_plugin_s {
	void *dl, *ctx;
	int (*events)(void *ctx, int tid, const float *sig, uint32_t n_sig, float *events);
	void (*destroy)(void *ctx);
} ri_seg_plugin_t;

ri_seg_plugin_t *ri_seg_plugin_load(const char *fn, const char *args, int n_threads);
void ri_seg_plugin_destroy(ri_seg_plugin_t *p);

#ifdef __cplusplus
}
#endif
#endif //RPLUGIN_H
