#include "rcrane.h"
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>

/* crane_load() parameters not exposed on the command line: the CRANE CLI defaults
 * (window_size, prune_threshold, stay_threshold, remove_noise, remove_stays) */
#define RI_CRANE_WINDOW		20
#define RI_CRANE_PRUNE		1e-6f
#define RI_CRANE_STAY_THR	0.5f
#define RI_CRANE_NOISE		1
#define RI_CRANE_STAYS		1

typedef void *(*crane_load_f)(const char*, float, float, float, int, float, float, float, int, int);

/* "p_stay,p_skip,var_scale,blend" -> p[4]; returns 0 on success */
static int parse_params(const char *s, float p[4])
{
	char *end;
	int i;
	for (i = 0; i < 4; ++i) {
		p[i] = strtof(s, &end);
		if (end == s) return -1;
		if (i < 3 && *end != ',') return -1;
		s = end + 1;
	}
	return *end == 0 ? 0 : -1;
}

ri_crane_t *ri_crane_load(const char *fn, const char *hmm, const char *params)
{
	crane_load_f load;
	float p[4];
	ri_crane_t *c;

	if (!params || parse_params(params, p) < 0) {
		fprintf(stderr, "[ERROR] --crane-params expects 4 comma-separated numbers p_stay,p_skip,var_scale,blend, got '%s'\n", params ? params : "");
		return 0;
	}
	c = (ri_crane_t*)calloc(1, sizeof(ri_crane_t));
	if ((c->dl = dlopen(fn, RTLD_NOW | RTLD_LOCAL)) == 0) {
		fprintf(stderr, "[ERROR] failed to load CRANE library: %s\n", dlerror());
		free(c);
		return 0;
	}
	load = (crane_load_f)dlsym(c->dl, "crane_load");
	c->correct = (int64_t (*)(void*, const float*, int64_t, float*))dlsym(c->dl, "crane_correct");
	c->free = (void (*)(void*))dlsym(c->dl, "crane_free");
	if (!load || !c->correct || !c->free) {
		fprintf(stderr, "[ERROR] CRANE library '%s' must export crane_load, crane_correct and crane_free\n", fn);
		dlclose(c->dl); free(c);
		return 0;
	}
	/* RI_CRANE_NOISE=0 and RI_CRANE_STAYS=0 (environment) switch off one of the two mechanisms of CRANE */
	const char *noise = getenv("RI_CRANE_NOISE"), *stays = getenv("RI_CRANE_STAYS");
	if ((c->model = load(hmm, p[0], p[1], p[2], RI_CRANE_WINDOW, p[3], RI_CRANE_PRUNE, RI_CRANE_STAY_THR,
	                     noise ? atoi(noise) : RI_CRANE_NOISE, stays ? atoi(stays) : RI_CRANE_STAYS)) == 0) {
		fprintf(stderr, "[ERROR] failed to load CRANE model '%s'\n", hmm);
		dlclose(c->dl); free(c);
		return 0;
	}
	fprintf(stderr, "[M::%s] CRANE model %s: p_stay=%g p_skip=%g var_scale=%g blend=%g\n", __func__, hmm, p[0], p[1], p[2], p[3]);
	return c;
}

void ri_crane_destroy(ri_crane_t *c)
{
	if (!c) return;
	c->free(c->model);
	dlclose(c->dl);
	free(c);
}

int64_t ri_crane_correct(const ri_crane_t *c, float *events, uint32_t n)
{
	/* crane_correct copies its input before writing the output, so in-place correction is safe */
	return c->correct(c->model, events, (int64_t)n, events);
}
