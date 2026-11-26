#include "rplugin.h"
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>

ri_seg_plugin_t *ri_seg_plugin_load(const char *fn, const char *args, int n_threads)
{
	void *(*init)(const char*, int);
	ri_seg_plugin_t *p = (ri_seg_plugin_t*)calloc(1, sizeof(ri_seg_plugin_t));

	if ((p->dl = dlopen(fn, RTLD_NOW | RTLD_LOCAL)) == 0) {
		fprintf(stderr, "[ERROR] failed to load segmentation plugin: %s\n", dlerror());
		free(p);
		return 0;
	}
	init = (void *(*)(const char*, int))dlsym(p->dl, "rh_seg_init");
	p->events = (int (*)(void*, int, const float*, uint32_t, float*))dlsym(p->dl, "rh_seg_events");
	p->destroy = (void (*)(void*))dlsym(p->dl, "rh_seg_destroy");
	if (!init || !p->events) {
		fprintf(stderr, "[ERROR] segmentation plugin '%s' must export rh_seg_init and rh_seg_events\n", fn);
		dlclose(p->dl); free(p);
		return 0;
	}
	if ((p->ctx = init(args ? args : "", n_threads)) == 0) {
		fprintf(stderr, "[ERROR] rh_seg_init failed in segmentation plugin '%s'\n", fn);
		dlclose(p->dl); free(p);
		return 0;
	}
	return p;
}

void ri_seg_plugin_destroy(ri_seg_plugin_t *p)
{
	if (!p) return;
	if (p->destroy) p->destroy(p->ctx);
	dlclose(p->dl);
	free(p);
}
