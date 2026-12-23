#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <errno.h>

#include "rawhash.h"
#include "ketopt.h"
#include "rextdata.h"
#ifndef NGRPCRH
#include "rlive.h"
#endif

#define RH_VERSION "2.5-rna"

static ko_longopt_t long_options[] = {
	{ (char*)"level_column",     	ko_required_argument, 	300 },
	{ (char*)"q-mid-occ",     		ko_required_argument, 	301 },
	{ (char*)"mid_occ_frac",     	ko_required_argument, 	302 },
	{ (char*)"min-events",			ko_required_argument, 	303 },
	{ (char*)"bw",					ko_required_argument, 	304 },
	{ (char*)"max-target-gap",		ko_required_argument, 	305 },
	{ (char*)"max-query-gap",		ko_required_argument, 	306 },
	{ (char*)"min-anchors",			ko_required_argument, 	307 },
	{ (char*)"min-score",			ko_required_argument, 	308 },
	{ (char*)"chain-gap-scale",		ko_required_argument, 	309 },
	{ (char*)"chain-skip-scale",	ko_required_argument, 	310 },
	{ (char*)"best-chains",			ko_required_argument, 	311 },
	{ (char*)"primary-ratio",		ko_required_argument, 	312 },
	{ (char*)"primary-length",		ko_required_argument, 	313 },
	{ (char*)"max-skips",			ko_required_argument, 	314 },
	{ (char*)"max-iterations",		ko_required_argument, 	315 },
	{ (char*)"rmq",					ko_no_argument, 	  	316 },
	{ (char*)"rmq-inner-dist",		ko_required_argument, 	317 },
	{ (char*)"rmq-size-cap",		ko_required_argument, 	318 },
	{ (char*)"bw-long",				ko_required_argument, 	319 },
	{ (char*)"max-chunks",			ko_required_argument, 	320 },
	{ (char*)"min-mapq",			ko_required_argument, 	321 },
	{ (char*)"alt-drop",			ko_required_argument, 	322 },
	{ (char*)"w-besta",				ko_required_argument, 	323 },
	{ (char*)"w-bestma",			ko_required_argument, 	324 },
	{ (char*)"w-bestq",				ko_required_argument, 	325 },
	{ (char*)"w-bestmq",			ko_required_argument, 	326 },
	{ (char*)"w-bestmc",			ko_required_argument, 	327 },
	{ (char*)"w-threshold",			ko_required_argument, 	328 },
	{ (char*)"bp-per-sec",			ko_required_argument, 	329 },
	{ (char*)"sample-rate",			ko_required_argument, 	330 },
	{ (char*)"chunk-size",			ko_required_argument, 	331 },
	{ (char*)"seg-window-length1",	ko_required_argument, 	332 },
	{ (char*)"seg-window-length2",	ko_required_argument, 	333 },
	{ (char*)"seg-threshold1",		ko_required_argument, 	334 },
	{ (char*)"seg-threshold2",		ko_required_argument, 	335 },
	{ (char*)"seg-peak-height",		ko_required_argument, 	336 },
	{ (char*)"sequence-until",     	ko_no_argument,       	337 },
	{ (char*)"threshold",			ko_required_argument, 	338 },
	{ (char*)"n-samples",			ko_required_argument, 	339 },
	{ (char*)"test-frequency",		ko_required_argument, 	340 },
	{ (char*)"min-reads",			ko_required_argument, 	341 },
	{ (char*)"occ-frac",			ko_required_argument, 	342 },
	{ (char*)"store-sig",			ko_no_argument, 	  	344 },
	{ (char*)"sig-target",			ko_no_argument, 	  	345 },
	{ (char*)"disable-adaptive",	ko_no_argument, 	  	346 },
	{ (char*)"sig-diff",			ko_required_argument,	347 },
	{ (char*)"align",				ko_no_argument, 	  	348 },
	{ (char*)"dtw-evaluate-chains",	ko_no_argument,		  	349 },
	{ (char*)"dtw-output-cigar",	ko_no_argument,		  	350 },
	{ (char*)"dtw-border-constraint", ko_required_argument,	351 },
	{ (char*)"dtw-log-scores",		ko_no_argument,			352 },
	{ (char*)"no-chainingscore-filtering",	ko_no_argument,	353 },
	{ (char*)"dtw-match-bonus",		ko_required_argument,	354 },
	{ (char*)"output-chains",		ko_no_argument,			355 },
	{ (char*)"dtw-fill-method",		ko_required_argument,	356 },
	{ (char*)"dtw-min-score", 		ko_required_argument, 	357 },
	{ (char*)"log-anchors",			ko_no_argument,			358 },
	{ (char*)"log-num-anchors",		ko_no_argument,			359 },
	{ (char*)"rev-collision-count", ko_required_argument, 	360 },
	{ (char*)"chn-rev-bump", 		ko_required_argument, 	361 },
	{ (char*)"rev-query",			ko_no_argument, 		362 },
	{ (char*)"r10",					ko_no_argument, 		363 },
	{ (char*)"fine-min",			ko_required_argument, 	364 },
	{ (char*)"fine-max",			ko_required_argument, 	365 },
	{ (char*)"fine-range",			ko_required_argument, 	366 },
	{ (char*)"out-quantize",		ko_no_argument,  		367 },
	{ (char*)"no-event-detection",	ko_no_argument,  		368 },
	{ (char*)"io-thread",			ko_required_argument, 	369 },
	{ (char*)"min-score2",			ko_required_argument, 	370 },
	{ (char*)"version",				ko_no_argument, 	  	371 },
	{ (char*)"peaks-file",			ko_required_argument, 	372 },
	{ (char*)"events-file",			ko_required_argument, 	373 },
	{ (char*)"moves-file",			ko_required_argument, 	374 },
	{ (char*)"min-seg-length",		ko_required_argument, 	375 },
	{ (char*)"max-seg-length",		ko_required_argument, 	376 },
	{ (char*)"no-index-ext-data",	ko_no_argument,       	392 },
#ifndef NGRPCRH
	{ (char*)"live",				ko_no_argument,       	377 },
	{ (char*)"live-host",			ko_required_argument, 	378 },
	{ (char*)"live-port",			ko_required_argument, 	379 },
	{ (char*)"live-first-channel",	ko_required_argument, 	380 },
	{ (char*)"live-last-channel",	ko_required_argument, 	381 },
	{ (char*)"live-tls",			ko_no_argument,       	382 },
	{ (char*)"live-tls-cert",		ko_required_argument, 	383 },
	{ (char*)"live-duration",		ko_required_argument, 	384 },
	{ (char*)"live-debug",			ko_no_argument,       	385 },
	{ (char*)"live-no-sig-filter",	ko_no_argument,       	386 },
	{ (char*)"live-uncalibrated",	ko_no_argument,       	387 },
	{ (char*)"live-eject-list",	ko_required_argument,	507 },
#endif
	{ (char*)"skip-first-events",	ko_required_argument, 	388 },
	{ (char*)"debug-read",			ko_required_argument, 	389 },
	// removed: quant-sig-diff (390) — merged into --sig-diff
	{ (char*)"n-buckets",			ko_required_argument,	391 },
	{ (char*)"events-pos-file",		ko_required_argument,	393 },
	{ (char*)"seg-method",			ko_required_argument,	400 },
	{ (char*)"tv-lambda",			ko_required_argument,	402 },
	{ (char*)"pers-delta",			ko_required_argument,	403 },
	{ (char*)"pers-delta2",			ko_required_argument,	399 },
	{ (char*)"probe-margin",		ko_required_argument,	401 },
	{ (char*)"probe-budget",		ko_required_argument,	404 },
	{ (char*)"seed-encoding",		ko_required_argument,	412 },
	{ (char*)"query-all-seeds",		ko_no_argument,			415 },
	{ (char*)"rna",					ko_no_argument,			450 },
	{ (char*)"rna-polya-trim",		ko_no_argument,			451 },
	{ (char*)"rna-gene-collapse",	ko_no_argument,			452 },
	{ (char*)"rna-min-spb",		ko_required_argument,	453 },
	{ (char*)"rna-spb-max",		ko_required_argument,	454 },
	{ (char*)"rna-dump-chains",	ko_no_argument,			455 },
	{ (char*)"raw-plateau-val",	ko_no_argument,			456 },
	{ (char*)"query-pers-delta",	ko_required_argument,	457 },
	{ (char*)"store-ref-ext",		ko_no_argument,			458 },
	{ (char*)"verify-ext-dp",		ko_no_argument,			459 },
	{ (char*)"verify-top-k",		ko_required_argument,	460 },
	{ (char*)"verify-band",		ko_required_argument,	461 },
	{ (char*)"verify-skip-mq",	ko_required_argument,	462 },
	{ (char*)"verify-min-v",		ko_required_argument,	463 },
	{ (char*)"verify-min-dv",		ko_required_argument,	464 },
	{ (char*)"verify-max-ratio",	ko_required_argument,	465 },
	{ (char*)"rna-early-er",		ko_no_argument,			466 },
	{ (char*)"rna-merge-chains",	ko_no_argument,			467 },
	{ (char*)"rna-cal-mapq",		ko_no_argument,			468 },
	{ (char*)"rna-group-calls",	ko_no_argument,			469 },
	{ (char*)"rna-rep-mask",		ko_no_argument,			470 },
	{ (char*)"rna-causal-polya",	ko_no_argument,			471 },
	{ (char*)"rna-strict-verify",	ko_no_argument,			472 },
	{ (char*)"rna-group-adapt",	ko_no_argument,			473 },
	{ (char*)"rna-tiled-verify",	ko_no_argument,			474 },
	{ (char*)"rna-short-verify",	ko_no_argument,			475 },
	{ (char*)"rna-pair-gap",		ko_required_argument,	476 },
	{ (char*)"verify-scale-inv",	ko_required_argument,	477 },
	{ (char*)"verify-gap-pen",	ko_required_argument,	478 },
	{ (char*)"verify-tile-floor",	ko_required_argument,	479 },
	{ (char*)"verify-big-dv",		ko_required_argument,	480 },
	{ (char*)"verify-z-norm",		ko_no_argument,			481 },
	{ (char*)"rna-ref-skip",		ko_no_argument,			482 },
	{ (char*)"rna-dtw-top-k",		ko_required_argument,	483 },
	{ (char*)"rna-dtw-min-sim",	ko_required_argument,	484 },
	{ (char*)"rna-dtw-min-dsim",	ko_required_argument,	485 },
	{ (char*)"rna-dtw-max-len",	ko_required_argument,	486 },
	{ (char*)"rna-dtw-band",		ko_required_argument,	487 },
	{ (char*)"rna-dtw-warp-pen",	ko_required_argument,	488 },
	{ (char*)"rna-dtw-min-ov",		ko_required_argument,	489 },
	{ (char*)"rna-dtw-agree-dsim",	ko_required_argument,	490 },
	{ (char*)"rna-border-spb",		ko_required_argument,	491 },
	{ (char*)"rna-dtw-full-mode",	ko_required_argument,	492 },
	{ (char*)"rna-dtw-min-z",		ko_required_argument,	493 },
	{ (char*)"rna-dtw-agree-z",	ko_required_argument,	494 },
	{ (char*)"rna-min-chain-ext",	ko_required_argument,	495 },
	{ (char*)"rna-max-full-samples",ko_required_argument,	496 },
	{ (char*)"rna-rep-max-p",		ko_required_argument,	497 },
	{ (char*)"rna-dtw-rt-solo",		ko_required_argument,	498 },
	{ (char*)"rna-qc-rev-stride",	ko_required_argument,	499 },
	{ (char*)"su-mode",				ko_required_argument,	500 },
	{ (char*)"su-tv-tol",			ko_required_argument,	501 },
	{ (char*)"su-drift-margin",		ko_required_argument,	502 },
	{ (char*)"rna-er-adapt",		ko_required_argument,	503 },
	{ (char*)"rna-er-floor",		ko_required_argument,	504 },
	{ (char*)"rna-er-frac",		ko_required_argument,	505 },
	{ (char*)"rna-er-warmup",		ko_required_argument,	506 },
	{ (char*)"speed-invariant",		ko_required_argument,	416 },
	{ (char*)"peak-valley-quant",	ko_required_argument,	417 },
	{ (char*)"robust-seeds",		ko_no_argument,			418 },
	{ (char*)"chunk-overlap",		ko_required_argument,	419 },
	{ (char*)"tv-speed-scale",		ko_required_argument,	420 },
	{ (char*)"max-chunk-anchors",	ko_required_argument,	421 },
	{ (char*)"robust-seeds-block",	ko_no_argument,			422 },
	{ (char*)"tv-pivot",			ko_required_argument,	423 },
	{ (char*)"probe-occ-divisor",	ko_required_argument,	424 },
	{ (char*)"idf-weight",			ko_required_argument,	425 },
	{ (char*)"mapq-floors",			ko_required_argument,	426 },
	{ (char*)"runner-up-ratio",		ko_no_argument,			427 },
	{ (char*)"help",					ko_no_argument,			428 },
	{ (char*)"help-advanced",			ko_no_argument,			429 },
	{ (char*)"help-legacy",			ko_no_argument,			430 },
	{ (char*)"help-all",				ko_no_argument,			431 },
	{ (char*)"no-robust-seeds",		ko_no_argument,			432 },
	{ (char*)"no-query-all-seeds",	ko_no_argument,			433 },
	{ (char*)"no-runner-up-ratio",	ko_no_argument,			434 },
	{ (char*)"robust-norm",			ko_no_argument,			435 },
	{ (char*)"no-robust-norm",		ko_no_argument,			436 },
	{ (char*)"su-rel-tol",			ko_required_argument,	437 },
	{ (char*)"su-min-abund",		ko_required_argument,	438 },
	{ (char*)"su-alpha",			ko_required_argument,	439 },
	{ (char*)"su-drift-alpha",		ko_required_argument,	440 },
	{ (char*)"su-unit",				ko_required_argument,	441 },
	{ (char*)"taxon-map",			ko_required_argument,	442 },
	{ (char*)"uncapped-chunks",		ko_no_argument,			443 },
	{ 0, 0, 0 }
};

static inline int64_t mm_parse_num(const char *str)
{
	double x;
	char *p;
	x = strtod(str, &p);
	if (*p == 'G' || *p == 'g') x *= 1e9, ++p;
	else if (*p == 'M' || *p == 'm') x *= 1e6, ++p;
	else if (*p == 'K' || *p == 'k') x *= 1e3, ++p;
	return (int64_t)(x + .499);
}

static inline void yes_or_no(ri_mapopt_t *opt, int64_t flag, int long_idx, const char *arg, int yes_to_set)
{
	if (yes_to_set) {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) opt->flag |= flag;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) opt->flag &= ~flag;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	} else {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) opt->flag &= ~flag;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) opt->flag |= flag;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	}
}

static void apply_r10_chemistry(ri_idxopt_t *io, ri_mapopt_t *mo)
{
	io->k = 9;

	io->window_length1 = 3; io->window_length2 = 6;
	io->threshold1 = 5.5f; io->threshold2 = 3.5f;
	io->peak_height = 0.2f;

	mo->window_length1 = 3; mo->window_length2 = 6;
	mo->threshold1 = 5.5f; mo->threshold2 = 3.5f;
	mo->peak_height = 0.2f;

	mo->chain_gap_scale = 1.2f;

	io->bp_per_sec = 400;
	mo->bp_per_sec = 400;
	io->sample_rate = 5000; io->sample_per_base = (float)io->sample_rate / io->bp_per_sec;
	mo->sample_rate = 5000; mo->sample_per_base = (float)mo->sample_rate / mo->bp_per_sec;
}

static void apply_r10_sensitive_quant(ri_idxopt_t *io)
{
	io->n_buckets = 8;
	io->q = 3;
	io->fine_min = -2.0f;
	io->fine_max = 2.0f;
	io->fine_range = 0.75f;
}

static void apply_r10_persistence(ri_idxopt_t *io, ri_mapopt_t *mo)
{
	apply_r10_chemistry(io, mo);
	apply_r10_sensitive_quant(io);

	io->seg_method = RI_SEG_PERSISTENCE;
	mo->seg_method = RI_SEG_PERSISTENCE;
	io->flag |= (RI_I_PERSISTENCE | RI_I_HASHMODE | RI_I_MARGINSEL);
	io->flag &= ~RI_I_MARGINBLK;

	io->tv_lambda = 0.20f;   mo->tv_lambda = 0.20f;
	io->pers_delta = 0.55f;  mo->pers_delta = 0.55f;
	io->pers_delta2 = 0.0f;  mo->pers_delta2 = 0.0f;
	io->hash_mode = 1;
	io->tc_quant = 1;

	mo->probe_budget = 9;
	mo->probe_margin = 0.20f;
	mo->q_no_min = 1;
	io->speed_inv = 1.0f;      mo->speed_inv = 1.0f;
	mo->chunk_overlap = 1;
	io->tv_speed_scale = 1.0f; mo->tv_speed_scale = 1.0f;
	io->tv_pivot = 15.0f;      mo->tv_pivot = 15.0f;
	mo->use_s2_ratio = 1;
	io->norm_mode = 1;         mo->norm_mode = 1;
	mo->w_threshold = 0.65f;
	mo->mapq_floor_c1 = 0;
	mo->mapq_floor_c2 = 0;
	mo->mapq_floor_c3 = 0;
	mo->mapq_floor_end = 10;
	mo->bw = 500;
	mo->chain_gap_scale = 0.9f;
	mo->min_chaining_score = 20;
	mo->min_mapq = 2;
}

static void apply_r10ava_base(ri_idxopt_t *io, ri_mapopt_t *mo)
{
	apply_r10_persistence(io, mo);
	io->flag |= RI_I_SIG_TARGET;
	mo->flag |= RI_M_ALL_CHAINS;
	mo->flag |= RI_M_NO_ADAPTIVE;
	mo->pri_ratio = 0.0f;
	mo->mid_occ_frac = 1e-3f;
	mo->bw = 2000;
	mo->max_target_gap_length = 2500;
	mo->max_query_gap_length = 2500;
	mo->chain_gap_scale = 0.5f;
	mo->min_mapq = 5;
}

int ri_set_opt(const char *preset, ri_idxopt_t *io, ri_mapopt_t *mo)
{
	ri_idxopt_init(io);
	ri_mapopt_init(mo);
	if (preset == 0) {
		apply_r10_persistence(io, mo);
		io->e = 11;
		io->w = 2;
	} else if (strcmp(preset, "r10") == 0) {
		apply_r10_persistence(io, mo);
		io->e = 11;
		io->w = 2;
	} else if (strcmp(preset, "r10large") == 0 || strcmp(preset, "r10fast") == 0) {
		apply_r10_persistence(io, mo);
		io->e = 13;
		io->w = 4;
	} else if (strcmp(preset, "r9") == 0) {
		// Legacy R9.4 default/sensitive (initialized by ri_idxopt_init / ri_mapopt_init)
	} else if (strcmp(preset, "r9small") == 0) {
		io->e = 6;
		mo->bw = 100; mo->max_target_gap_length = 500; mo->max_query_gap_length = 500;
		mo->max_num_chunk = 5; mo->min_chaining_score = 10; mo->chain_gap_scale = 1.2f; mo->chain_skip_scale = 0.3f;
	} else if (strcmp(preset, "r9large") == 0) {
		io->n_buckets = 12;
		io->q = 4;
		io->fine_min = -1.5f;
		io->fine_max = 1.5f;
		io->fine_range = 0.6f;
		mo->min_mapq = 5; mo->min_chaining_score = 10; mo->chain_gap_scale = 0.6f;
	} else if (strcmp(preset, "r9faster") == 0) {
		io->e = 11; io->w = 3;
		mo->max_num_chunk = 5; mo->min_mapq = 5; mo->min_chaining_score = 10; mo->chain_gap_scale = 0.6f;
	} else if (strcmp(preset, "r10-ttest") == 0) {
		apply_r10_chemistry(io, mo);
		apply_r10_sensitive_quant(io);
	} else if (strcmp(preset, "r10large-ttest") == 0) {
		mo->min_mapq = 5;
		mo->min_chaining_score = 10;
		apply_r10_chemistry(io, mo);
		io->n_buckets = 12;
		io->q = 4;
		io->fine_min = -1.6f;
		io->fine_max = 1.6f;
		io->fine_range = 0.6f;
	} else if (strcmp(preset, "r10ava") == 0) {
		apply_r10ava_base(io, mo);
		io->e = 14;
		io->w = 4;
		mo->probe_budget = 3;
		mo->min_chaining_score = 40;
		mo->min_chaining_score2 = 75;
		mo->min_num_anchors = 5;
	} else if (strcmp(preset, "r10ava-fast") == 0 || strcmp(preset, "r10ava-large") == 0) {
		apply_r10ava_base(io, mo);
		io->e = 13;
		io->w = 4;
		mo->probe_budget = 0;
		mo->min_chaining_score = 30;
		mo->min_chaining_score2 = 50;
		mo->min_num_anchors = 5;
	} else if (strcmp(preset, "r10ava-short") == 0 || strcmp(preset, "r10ava-viral") == 0) {
		apply_r10ava_base(io, mo);
		io->e = 11;
		io->w = 2;
		mo->probe_budget = 3;
		mo->min_chaining_score = 20;
		mo->min_chaining_score2 = 50;
		mo->min_num_anchors = 3;
	} else if (strcmp(preset, "r10ava-sensitive") == 0) {
		apply_r10ava_base(io, mo);
		io->e = 12;
		io->w = 3;
		mo->probe_budget = 3;
		mo->min_chaining_score = 40;
		mo->min_chaining_score2 = 75;
		mo->min_num_anchors = 5;
	} else if (strcmp(preset, "r10ava-ttest") == 0) {
		ri_set_opt("ava", io, mo);
		apply_r10_chemistry(io, mo);
		apply_r10_sensitive_quant(io);

	} else if (strcmp(preset, "ava-viral") == 0) {
		io->e = 6;
		mo->chain_gap_scale = 1.2f; mo->chain_skip_scale = 0.3f;

		io->w = 0;
		io->diff = 0;
		mo->min_chaining_score = 20;
		mo->min_chaining_score2 = 30;
		mo->min_num_anchors = 5;
		mo->min_mapq = 5;
		mo->bw = 1000;
		mo->max_target_gap_length = 2500;
		mo->max_query_gap_length = 2500;

		io->flag |= RI_I_SIG_TARGET;
		mo->flag |= RI_M_ALL_CHAINS;
		mo->flag |= RI_M_NO_ADAPTIVE;

		mo->pri_ratio = 0.0f;
	} else if (strcmp(preset, "ava") == 0) {
		//default
		io->w = 3;
		io->diff = 0;
		mo->min_chaining_score = 40;
		mo->min_chaining_score2 = 75;
		mo->min_num_anchors = 5;
		mo->min_mapq = 5;
		mo->bw = 5000;
		mo->max_target_gap_length = 2500;
		mo->max_query_gap_length = 2500;

		// mo->min_mid_occ = 5000;

		io->flag |= RI_I_SIG_TARGET;
		mo->flag |= RI_M_ALL_CHAINS;
		mo->flag |= RI_M_NO_ADAPTIVE;

		mo->pri_ratio = 0.0f;
	} else if (strcmp(preset, "ava-sensitive") == 0) {
		//default
		io->w = 0;
		io->diff = 0;
		mo->min_chaining_score = 75;
		mo->min_chaining_score2 = 100;
		mo->min_num_anchors = 5;
		mo->min_mapq = 5;
		mo->bw = 1000;
		mo->max_target_gap_length = 2500;
		mo->max_query_gap_length = 2500;

		// mo->min_mid_occ = 10000;

		io->flag |= RI_I_SIG_TARGET;
		mo->flag |= RI_M_ALL_CHAINS;
		mo->flag |= RI_M_NO_ADAPTIVE;

		mo->pri_ratio = 0.0f;
	} else if (strcmp(preset, "ava-large") == 0) {
		mo->chain_gap_scale = 0.6f;

		io->w = 5;
		io->diff = 0;
		mo->min_chaining_score = 20;
		mo->min_chaining_score2 = 50;
		mo->min_num_anchors = 2;
		mo->min_mapq = 2;
		mo->bw = 5000;
		mo->max_target_gap_length = 2500;
		mo->max_query_gap_length = 2500;

		// mo->min_mid_occ = 10000;

		io->flag |= RI_I_SIG_TARGET;
		mo->flag |= RI_M_ALL_CHAINS;
		mo->flag |= RI_M_NO_ADAPTIVE;

		mo->pri_ratio = 0.0f;
	} else if (strcmp(preset, "rna") == 0 || strcmp(preset, "rna-sensitive") == 0 || strcmp(preset, "rna-fast") == 0) {
		/* Dedicated Direct RNA SQK-RNA004 presets (4 kHz, 3'->5', independent of DNA defaults).
		 * -x rna           : Balanced high-accuracy Direct RNA004 (local-z straddled tc=10, e=10, dual-scale, ref-skip)
		 * -x rna-sensitive : Shares the -x rna index; deeper probing & lower occ cutoff for maximum recall
		 * -x rna-fast      : Compact fast index (e=11, single-scale) for maximum channels/core */
		apply_r10_persistence(io, mo);
		io->k = 9;
		io->w = 2;
		io->sample_rate = 4000; io->bp_per_sec = 115; io->sample_per_base = 4000.0f / 115.0f;
		mo->sample_rate = 4000; mo->bp_per_sec = 115; mo->sample_per_base = 4000.0f / 115.0f;
		io->flag |= (RI_I_RNA | RI_I_RAW_PLAT_VAL | RI_I_STORE_EXT | RI_I_STORE_SIG | RI_I_RNA_REPMASK);
		io->pers_delta = 0.65f;
		if (strcmp(preset, "rna-fast") == 0) {
			io->e = 11;
			io->pers_delta2 = 0.0f;
			io->hash_mode = 1;
			io->tc_quant = 1;
		} else {
			io->e = 10;
			io->pers_delta2 = 0.45f;
			io->hash_mode = 2;
			io->tc_quant = 10;
			io->flag |= RI_I_RNA_REFSKIP;
		}
		/* RNA004 4 kHz Real-Time defaults (add --disable-adaptive for entire-strand mode) */
		mo->chunk_size = 10000;
		mo->max_num_chunk = 12;
		mo->tv_lambda = 2.5f;
		mo->tv_speed_scale = 0.5f;
		mo->tv_pivot = 38.0f;
		mo->q_pers_delta = 0.35f;
		mo->rna_min_spb = 27.0f;
		mo->rna_border_spb = 30.0f;
		mo->rna_spb_max = 160.0f;
		/* RNA mature-transcript chaining (tighter than intron/SV-tolerant DNA) */
		mo->bw = 200;
		mo->chain_gap_scale = 1.2f;
		mo->max_target_gap_length = 2000;
		mo->max_query_gap_length = 2000;
		mo->min_chaining_score = 12;
		mo->min_events = 20;
		mo->mid_occ_frac = 0.002f;
		mo->probe_budget = 9;
		if (strcmp(preset, "rna-sensitive") == 0) {
			mo->probe_budget = 16;
			mo->mid_occ_frac = 0.001f;
		}
		/* Subcritical anchor-grounded tiled extrema SW + joint DTW_semiglobal rescue */
		mo->flag |= (RI_M_RNA_POLYA_TRIM | RI_M_RNA_CAUSAL_POLYA | RI_M_RNA_GENE_COLLAPSE |
		             RI_M_RNA_EARLY_ER | RI_M_RNA_MERGE_CHAINS | RI_M_RNA_CAL_MAPQ |
		             RI_M_RNA_GROUP_CALLS | RI_M_RNA_STRICT_VERIFY | RI_M_RNA_TILED_VERIFY |
		             RI_M_RNA_SHORT_VERIFY | RI_M_RAW_PLAT_VAL | RI_M_VERIFY_EXT_DP);
		mo->verify_top_k = 64;
		mo->verify_band = 50;
		mo->verify_skip_mq = 30;
		mo->verify_scale_inv = 2.6f;
		mo->verify_gap_pen = 0.70f;
		mo->verify_tile_floor = 14.0f;
		mo->verify_min_v = 20.0f;
		mo->verify_min_dv = 8.0f;
		mo->verify_max_ratio = 0.80f;
		mo->verify_big_dv = 25.0f;
		mo->rna_dtw_top_k = 24;
		mo->rna_dtw_band = 0;
		mo->rna_dtw_max_len = 450;
		mo->rna_dtw_min_ov = 120;
		mo->rna_dtw_min_sim = 0.45f;
		mo->rna_dtw_min_dsim = 0.035f;
		mo->rna_dtw_agree_dsim = 0.015f;
		mo->rna_dtw_full_mode = 1;
		mo->rna_dtw_min_z = 3.5f;
		mo->rna_dtw_agree_z = 2.5f;
		mo->rna_min_chain_ext = 0;
		mo->rna_max_full_samples = 1000000u;
		io->rna_rep_max_p = 400;
		mo->rna_dtw_rt_solo = 0;
		mo->rna_qc_rev_stride = -1; /* auto front-loaded: 1/10 up to 20k reads, then 1/200 */
		mo->rna_er_adapt = 1;
		mo->rna_er_floor = 18.0f;
		mo->rna_er_frac = 0.72f;
		mo->rna_er_warmup = 2000u;
		mo->su_mode = 1;
		mo->su_tv_tol = 0.15f;
		mo->su_drift_margin = 0.05f;
	} else if (strcmp(preset, "sequence-until") == 0) {
		//default
	} else return -1;
	return 0;
}

int ri_mapopt_parse_dtw_border_constraint(ri_mapopt_t *opt, char* arg){
	if(strcmp(arg, "global") == 0){
		opt->dtw_border_constraint = RI_M_DTW_BORDER_CONSTRAINT_GLOBAL;
	}
	else if(strcmp(arg, "sparse") == 0){
		opt->dtw_border_constraint = RI_M_DTW_BORDER_CONSTRAINT_SPARSE;
	}
	else if(strcmp(arg, "local") == 0){
		opt->dtw_border_constraint = RI_M_DTW_BORDER_CONSTRAINT_LOCAL;
	}
	else{
		return -1;
	}
	return 0;
}

int ri_mapopt_parse_dtw_fill_method(ri_mapopt_t *opt, char* arg) {
    if (strcmp(arg, "banded") == 0) {
        opt->dtw_fill_method = RI_M_DTW_FILL_METHOD_BANDED;
    } else if (strcmp(arg, "full") == 0) {
        opt->dtw_fill_method = RI_M_DTW_FILL_METHOD_FULL;
    } else if (strncmp(arg, "banded=", 7) == 0) {
        opt->dtw_fill_method = RI_M_DTW_FILL_METHOD_BANDED;
        opt->dtw_band_radius_frac = atof(arg + 7);
    } else {
        return -1;
    }
    return 0;
}

const char* ri_maptopt_dtw_mode_to_string(uint32_t dtw_border_constraint){
	switch(dtw_border_constraint){
		case RI_M_DTW_BORDER_CONSTRAINT_GLOBAL:
			return "full";
		case RI_M_DTW_BORDER_CONSTRAINT_SPARSE:
			return "sparse";
		case RI_M_DTW_BORDER_CONSTRAINT_LOCAL:
			return "window";
		default:
			return "unknown";
	}
}

int main(int argc, char *argv[])
{
	const char *opt_str = "k:d:p:e:q:w:n:o:t:K:I:x:hV";
	ketopt_t o = KETOPT_INIT;
	ri_mapopt_t opt;
  	ri_idxopt_t ipt;
	int c, n_threads = 3, io_n_threads = 1;
	// int n_parts;
	char *fnw = 0, *fpore = 0, *fpeaks = 0, *fevents = 0, *fevents_pos = 0, *fmoves = 0, *s;
	int load_ext_data_full = 0; // --no-index-ext-data: 1 = legacy full upfront load; 0 = indexed batch loading (default)
	FILE *fp_help = stderr;
	int help_mode = 0; /* bitmask: 1=standard, 2=advanced, 4=legacy */
	ri_idx_reader_t *idx_rdr;
	ri_idx_t *ri;

	ri_verbose = 3;
	liftrlimit();
	ri_realtime0 = ri_realtime();
	ri_set_opt(0, &ipt, &opt);

#ifndef NGRPCRH
	int live_mode = 0;
	ri_live_opt_t live_opt;
	ri_live_opt_init(&live_opt);
#endif

	const char *user_preset = NULL;
	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) {
		if (c == 'x') {
			user_preset = o.arg;
			if (ri_set_opt(o.arg, &ipt, &opt) < 0) {
				if (strcmp(o.arg, "sensitive") == 0 || strcmp(o.arg, "fast") == 0 ||
				    strcmp(o.arg, "viral") == 0 || strcmp(o.arg, "faster") == 0) {
					fprintf(stderr, "[ERROR] preset '%s' was renamed in RawHash2 v2.5 to avoid R9/R10 ambiguity.\n"
					                "        For R10.x (default): use '-x r10' (<500 Mb) or '-x r10large' (>=500 Mb).\n"
					                "        For legacy R9.4:     use '-x r9small', '-x r9', '-x r9large', or '-x r9faster'.\n", o.arg);
				} else {
					fprintf(stderr, "[ERROR] unknown preset '%s'\n", o.arg);
				}
				return 1;
			}
		} else if (c == ':') {
			fprintf(stderr, "[ERROR] missing option argument\n");
			return 1;
		} else if (c == '?') {
			fprintf(stderr, "[ERROR] unknown option in \"%s\"\n", argv[o.i - 1]);
			return 1;
		}
	}
	o = KETOPT_INIT;

	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) {
		if (c == 363) { // --r10: deprecated backward-compat flag; never override an explicit r10* preset
			if (user_preset && strncmp(user_preset, "r10", 3) == 0) {
				fprintf(stderr, "[W::%s] --r10 is redundant with '-x %s' and ignored.\n", __func__, user_preset);
			} else if (!user_preset) {
				fprintf(stderr, "[W::%s] --r10 is deprecated (R10 is already the default preset '-x r10').\n", __func__);
			} else if (strcmp(user_preset, "ava") == 0) {
				fprintf(stderr, "[W::%s] '-x ava --r10' is deprecated; use '-x r10ava'.\n", __func__);
				ri_set_opt("r10ava", &ipt, &opt);
			} else if (strcmp(user_preset, "ava-sensitive") == 0) {
				fprintf(stderr, "[W::%s] '-x ava-sensitive --r10' is deprecated; use '-x r10ava-sensitive'.\n", __func__);
				ri_set_opt("r10ava-sensitive", &ipt, &opt);
			} else if (strcmp(user_preset, "ava-viral") == 0) {
				fprintf(stderr, "[W::%s] '-x ava-viral --r10' is deprecated; use '-x r10ava-viral'.\n", __func__);
				ri_set_opt("r10ava-viral", &ipt, &opt);
			} else if (strcmp(user_preset, "ava-large") == 0) {
				fprintf(stderr, "[W::%s] '-x ava-large --r10' is deprecated; use '-x r10ava-large'.\n", __func__);
				ri_set_opt("r10ava-large", &ipt, &opt);
			} else {
				fprintf(stderr, "[W::%s] --r10 overrides '-x %s' with '-x r10' (prefer '-x r10' or '-x r10large').\n", __func__, user_preset);
				ri_set_opt("r10", &ipt, &opt);
			}
		}
	}
	o = KETOPT_INIT;

	int q_set_by_user = 0, n_buckets_set_by_user = 0;
	int diff_set_by_user = 0, skip_first_set_by_user = 0, rna_er_adapt_set_by_user = 0;
	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) {
		if (c == 'd') fnw = o.arg;
		else if (c == 'p') fpore = o.arg;
		else if (c == 'k') ipt.k = atoi(o.arg);
		else if (c == 'e') ipt.e = atoi(o.arg);
		else if (c == 'q') { ipt.q = atoi(o.arg); q_set_by_user = 1; }
		else if (c == 'w') ipt.w = atoi(o.arg);
		else if (c == 'n') ipt.n = atoi(o.arg);
		else if (c == 't') n_threads = atoi(o.arg);
		else if (c == 'v') ri_verbose = atoi(o.arg);
		else if (c == 'K') {opt.mini_batch_size = mm_parse_num(o.arg);}
		else if (c == 'I') {int64_t bs = mm_parse_num(o.arg); if (bs > 0) ipt.batch_size = (uint64_t)bs;}
		else if (c == 'h') { fp_help = stdout; help_mode |= 1; }
		else if (c == 'o') {
			if (strcmp(o.arg, "-") != 0) {
				if (freopen(o.arg, "wb", stdout) == NULL) {
					fprintf(stderr, "[ERROR]\033[1;31m failed to write the output to file '%s'\033[0m: %s\n", o.arg, strerror(errno));
					exit(1);
				}
			}
		}
		else if (c == 300) ipt.lev_col = atoi(o.arg);// --level_column
		else if (c == 301) { //--q-mid-occ
			opt.min_mid_occ = strtol(o.arg, &s, 10); // min
			if (*s == ',') opt.max_mid_occ = strtol(s + 1, &s, 10); //max
			// opt.q_mid_occ = atoi(o.arg);// --q-mid-occ
		}
		else if (c == 302) opt.mid_occ_frac = atof(o.arg);// --occ-frac
		else if (c == 303) opt.min_events = (uint32_t)atoi(o.arg); // --min-events
		else if (c == 304) opt.bw = atoi(o.arg);// --bw
		else if (c == 305) opt.max_target_gap_length = atoi(o.arg);// --max-target-gap
		else if (c == 306) opt.max_query_gap_length = atoi(o.arg);// --max-query-gap
		else if (c == 307) opt.min_num_anchors = atoi(o.arg);// --min-anchors
		else if (c == 308) opt.min_chaining_score = atoi(o.arg);// --min-score
		else if (c == 309) opt.chain_gap_scale = atof(o.arg);// --chain-gap-scale
		else if (c == 310) opt.chain_skip_scale = atof(o.arg);// --chain-skip-scale
		else if (c == 311) opt.best_n = atoi(o.arg);// --best-chains
		else if (c == 312) opt.mask_level = atof(o.arg);// --primary-ratio
		else if (c == 313) opt.mask_len = atoi(o.arg);// --primary-length
		else if (c == 314) opt.max_num_skips = atoi(o.arg);// --max-skips
		else if (c == 315) opt.max_chain_iter = atoi(o.arg);// --max-iterations
		else if (c == 316) opt.flag |= RI_M_RMQ; // --rmq
		else if (c == 317) opt.rmq_inner_dist = atoi(o.arg); // --rmq-inner-dist
		else if (c == 318) opt.rmq_size_cap = atoi(o.arg); // --rmq-size-cap
		else if (c == 319) opt.bw_long = atoi(o.arg);// --bw-long
		else if (c == 320) opt.max_num_chunk = atoi(o.arg);// --max-chunks
		else if (c == 321) opt.min_mapq = atoi(o.arg);// --min-mapq
		else if (c == 322) opt.alt_drop = atof(o.arg);// --alt-drop
		else if (c == 323) opt.w_besta = atof(o.arg);// --w-besta
		else if (c == 324) opt.w_bestma = atof(o.arg);// --w-bestma
		else if (c == 325) opt.w_bestq = atof(o.arg);// --w-bestq
		else if (c == 326) opt.w_bestmq = atof(o.arg);// --w-bestmq
		else if (c == 327) opt.w_bestmc = atof(o.arg);// --w-bestmc
		else if (c == 328) opt.w_threshold = atof(o.arg);// --w-threshold
		else if (c == 329) {
			opt.bp_per_sec = atoi(o.arg); opt.sample_per_base = (float)opt.sample_rate / opt.bp_per_sec;
			ipt.bp_per_sec = atoi(o.arg); ipt.sample_per_base = (float)ipt.sample_rate / ipt.bp_per_sec;
		}// --bp-per-sec
		else if (c == 330) {
			opt.sample_rate = atoi(o.arg); opt.sample_per_base = (float)opt.sample_rate / opt.bp_per_sec;
			ipt.sample_rate = atoi(o.arg); ipt.sample_per_base = (float)ipt.sample_rate / ipt.bp_per_sec;
		}// --sample-rate
		else if (c == 331) opt.chunk_size = atoi(o.arg);// --chunk-size
		else if (c == 332) {opt.window_length1 = atoi(o.arg); ipt.window_length1 = atoi(o.arg);}// --seg-window-length1
		else if (c == 333) {opt.window_length2 = atoi(o.arg); ipt.window_length2 = atoi(o.arg);}// --seg-window-length2
		else if (c == 334) {opt.threshold1 = atof(o.arg); ipt.threshold1 = atof(o.arg);}// --seg-threshold1
		else if (c == 335) {opt.threshold2 = atof(o.arg); ipt.threshold2 = atof(o.arg);}// --seg-threshold2
		else if (c == 336) {opt.peak_height = atof(o.arg); ipt.peak_height = atof(o.arg);}// --seg-peak-height
		else if (c == 337) opt.flag |= RI_M_SEQUENCEUNTIL;// --sequence-until
		else if (c == 338) { fprintf(stderr, "[W::main] --threshold is deprecated and ignored; use --su-rel-tol FLOAT (e.g. 0.20)\n"); }
		else if (c == 437) opt.t_threshold = atof(o.arg);// --su-rel-tol
		else if (c == 339) { opt.tn_samples = atoi(o.arg); fprintf(stderr, "[W::main] --n-samples is deprecated and ignored by the interval-based Sequence Until rule\n"); }
		else if (c == 340) opt.ttest_freq = atoi(o.arg);// --test-frequency
		else if (c == 341) opt.tmin_reads = atoi(o.arg);// --min-reads
		else if (c == 438) opt.su_min_abund = atof(o.arg);// --su-min-abund
		else if (c == 439) opt.su_alpha = atof(o.arg);// --su-alpha
		else if (c == 440) opt.su_drift_alpha = atof(o.arg);// --su-drift-alpha
		else if (c == 441) { // --su-unit
			if (strcmp(o.arg, "reads") == 0) opt.su_use_samples = 0;
			else if (strcmp(o.arg, "samples") == 0) opt.su_use_samples = 1;
			else { fprintf(stderr, "[ERROR] unknown --su-unit \"%s\" (expected \"reads\" or \"samples\")\n", o.arg); return 1; }
		}
		else if (c == 442) opt.su_taxon_map = o.arg;// --taxon-map
		else if (c == 443) opt.max_num_chunk = 0u;// --uncapped-chunks (read whole signal chunk by chunk)
		else if (c == 342) opt.mid_occ_frac = atof(o.arg);// --occ-frac
		else if (c == 344) {ipt.flag |= RI_I_STORE_SIG;} // --store-sig
		else if (c == 345) {ipt.flag |= RI_I_SIG_TARGET;} // --sig-target
		else if (c == 346) {opt.flag |= RI_M_NO_ADAPTIVE;} // --disable-adaptive
		else if (c == 347) {ipt.diff = atoi(o.arg); diff_set_by_user = 1;} // --sig-diff INT
		else if (c == 348) {opt.flag |= RI_M_ALIGN;} // --align
		else if (c == 349) opt.flag |= RI_M_DTW_EVALUATE_CHAINS; // --dtw-evaluate-chains
		else if (c == 350) opt.flag |= RI_M_DTW_OUTPUT_CIGAR; // --dtw-output-cigar
		else if (c == 351) { //--dtw-border-constraint
			if(ri_mapopt_parse_dtw_border_constraint(&opt, o.arg) != 0){
				fprintf(stderr, "[ERROR] unknown DTW border constraint in \"%s\"\n", argv[o.i - 1]);
				return 1;
			}
		}
		else if (c == 352) opt.flag |= RI_M_DTW_LOG_SCORES; // --dtw-log-scores
		else if (c == 353) opt.flag |= RI_M_DISABLE_CHAININGSCORE_FILTERING; // --no-chainingscore-filtering
		else if (c == 354) opt.dtw_match_bonus = atof(o.arg); // --dtw-match-bonus
		else if (c == 355) opt.flag |= RI_M_OUTPUT_CHAINS; // --output-chains
		else if (c == 356) { //dtw-fill-method
			if(ri_mapopt_parse_dtw_fill_method(&opt, o.arg) != 0){
				fprintf(stderr, "[ERROR] unknown DTW fill method in \"%s\"\n", argv[o.i - 1]);
				return 1;
			}
		}
		else if (c == 357) opt.dtw_min_score = atof(o.arg); // --dtw-min-score
		else if (c == 358) opt.flag |= RI_M_LOG_ANCHORS; // --log-anchors
		else if (c == 359) opt.flag |= RI_M_LOG_NUM_ANCHORS; // --log-num-anchors
		else if (c == 360) opt.rev_col_limit = atoi(o.arg); // --rev-collision-count
		else if (c == 361) opt.chn_rev_bump = atof(o.arg); // --chn-rev-bump
		// else if (c == 362) {ipt.flag |= RI_I_REV_QUERY;}// --rev-query
		else if (c == 364) {ipt.fine_min = atof(o.arg);}// --fine-min
		else if (c == 365) {ipt.fine_max = atof(o.arg);}// --fine-max
		else if (c == 366) {ipt.fine_range = atof(o.arg);}// --fine-range
		else if (c == 367) {ipt.flag |= RI_I_OUT_QUANTIZE; ipt.flag |= RI_I_SIG_TARGET;}// --out-quantize
		else if (c == 368) {ipt.flag |= RI_I_NO_EVENT_DETECTION;}// --no-event-detection
		else if (c == 369) {io_n_threads = atoi(o.arg);}// --io-thread
		else if (c == 370) opt.min_chaining_score2 = atoi(o.arg);// --min-score2
		else if (c == 371) {puts(RH_VERSION); return 0;}// --version
		else if (c == 372) fpeaks = o.arg; // --peaks-file
		else if (c == 373) fevents = o.arg; // --events-file
		else if (c == 374) fmoves = o.arg; // --moves-file
		else if (c == 375) opt.min_segment_length = (uint32_t)atoi(o.arg); // --min-seg-length
		else if (c == 376) opt.max_segment_length = (uint32_t)atoi(o.arg); // --max-seg-length
		else if (c == 392) load_ext_data_full = 1; // --no-index-ext-data: legacy full upfront load
#ifndef NGRPCRH
		else if (c == 377) live_mode = 1; // --live
		else if (c == 378) live_opt.host = o.arg; // --live-host
		else if (c == 379) live_opt.port = atoi(o.arg); // --live-port
		else if (c == 380) live_opt.first_channel = (uint32_t)atoi(o.arg); // --live-first-channel
		else if (c == 381) live_opt.last_channel = (uint32_t)atoi(o.arg); // --live-last-channel
		else if (c == 382) live_opt.use_tls = 1; // --live-tls
		else if (c == 383) live_opt.tls_cert_path = o.arg; // --live-tls-cert
		else if (c == 384) live_opt.duration_seconds = atoi(o.arg); // --live-duration
		else if (c == 385) live_opt.debug = 1; // --live-debug
		else if (c == 386) live_opt.no_sig_filter = 1; // --live-no-sig-filter
		else if (c == 387) live_opt.uncalibrated = 1; // --live-uncalibrated
		else if (c == 507) live_opt.eject_list_path = o.arg; // --live-eject-list
#endif
		else if (c == 388) { opt.skip_first_events = (uint32_t)atoi(o.arg); skip_first_set_by_user = 1; } // --skip-first-events
		else if (c == 389) opt.debug_read = o.arg; // --debug-read
		// removed: case 390 (quant-sig-diff) — merged into --sig-diff (case 347)
		else if (c == 391) { ipt.n_buckets = atoi(o.arg); n_buckets_set_by_user = 1; } // --n-buckets
		else if (c == 393) fevents_pos = o.arg; // --events-pos-file
		else if (c == 400) { // --seg-method
			if (strcmp(o.arg, "ttest") == 0) {
				ipt.seg_method = RI_SEG_TTEST;
				opt.seg_method = RI_SEG_TTEST;
				ipt.flag &= ~(RI_I_PERSISTENCE | RI_I_HASHMODE | RI_I_MARGINSEL | RI_I_MARGINBLK);
				ipt.hash_mode = 0; ipt.tc_quant = 0;
			} else if (strcmp(o.arg, "persistence") == 0) {
				ipt.seg_method = RI_SEG_PERSISTENCE;
				opt.seg_method = RI_SEG_PERSISTENCE;
				ipt.flag |= RI_I_PERSISTENCE;
			} else {
				fprintf(stderr, "[ERROR] unknown --seg-method '%s' (expected 'persistence' or 'ttest')\n", o.arg);
				return 1;
			}
		}
		else if (c == 402) { ipt.tv_lambda = atof(o.arg); opt.tv_lambda = ipt.tv_lambda; } // --tv-lambda
		else if (c == 403) { ipt.pers_delta = atof(o.arg); opt.pers_delta = ipt.pers_delta; } // --pers-delta
		else if (c == 399) { ipt.pers_delta2 = atof(o.arg); opt.pers_delta2 = ipt.pers_delta2; } // --pers-delta2
		else if (c == 401) { opt.probe_margin = atof(o.arg); } // --probe-margin
		else if (c == 404) { opt.probe_budget = atoi(o.arg); } // --probe-budget
		else if (c == 412) { ipt.hash_mode = atoi(o.arg); if (ipt.hash_mode > 0) ipt.flag |= RI_I_HASHMODE; } // --seed-encoding
		else if (c == 415) { opt.q_no_min = 1; } // --query-all-seeds
		else if (c == 450) { ipt.flag |= RI_I_RNA; ipt.sample_rate = 4000; ipt.bp_per_sec = 100; ipt.sample_per_base = 40.0f; opt.sample_rate = 4000; opt.bp_per_sec = 100; opt.sample_per_base = 40.0f; } // --rna
		else if (c == 451) { opt.flag |= RI_M_RNA_POLYA_TRIM; } // --rna-polya-trim
		else if (c == 452) { opt.flag |= RI_M_RNA_GENE_COLLAPSE; } // --rna-gene-collapse
		else if (c == 453) { opt.rna_min_spb = atof(o.arg); ipt.rna_min_spb = opt.rna_min_spb; if (!rna_er_adapt_set_by_user) opt.rna_er_adapt = 0; } // --rna-min-spb
		else if (c == 454) { opt.rna_spb_max = atof(o.arg); ipt.rna_spb_max = opt.rna_spb_max; } // --rna-spb-max
		else if (c == 455) { opt.flag |= RI_M_RNA_DUMP_CHAINS; } // --rna-dump-chains
		else if (c == 456) { opt.flag |= RI_M_RAW_PLAT_VAL; ipt.flag |= RI_I_RAW_PLAT_VAL; } // --raw-plateau-val
		else if (c == 457) { opt.q_pers_delta = atof(o.arg); } // --query-pers-delta
		else if (c == 458) { ipt.flag |= RI_I_STORE_EXT; } // --store-ref-ext
		else if (c == 459) { opt.flag |= RI_M_VERIFY_EXT_DP; } // --verify-ext-dp
		else if (c == 460) { opt.verify_top_k = atoi(o.arg); } // --verify-top-k
		else if (c == 461) { opt.verify_band = atoi(o.arg); } // --verify-band
		else if (c == 462) { opt.verify_skip_mq = atoi(o.arg); } // --verify-skip-mq
		else if (c == 463) { opt.verify_min_v = atof(o.arg); } // --verify-min-v
		else if (c == 464) { opt.verify_min_dv = atof(o.arg); } // --verify-min-dv
		else if (c == 465) { opt.verify_max_ratio = atof(o.arg); } // --verify-max-ratio
		else if (c == 466) { opt.flag |= RI_M_RNA_EARLY_ER; } // --rna-early-er
		else if (c == 467) { opt.flag |= RI_M_RNA_MERGE_CHAINS; } // --rna-merge-chains
		else if (c == 468) { opt.flag |= RI_M_RNA_CAL_MAPQ; } // --rna-cal-mapq
		else if (c == 469) { opt.flag |= RI_M_RNA_GROUP_CALLS; } // --rna-group-calls
		else if (c == 470) { ipt.flag |= RI_I_RNA_REPMASK; } // --rna-rep-mask
		else if (c == 471) { opt.flag |= RI_M_RNA_CAUSAL_POLYA; } // --rna-causal-polya
		else if (c == 472) { opt.flag |= RI_M_RNA_STRICT_VERIFY; } // --rna-strict-verify
		else if (c == 473) { opt.flag |= RI_M_RNA_GROUP_ADAPT; } // --rna-group-adapt
		else if (c == 474) { opt.flag |= RI_M_RNA_TILED_VERIFY; } // --rna-tiled-verify
		else if (c == 475) { opt.flag |= RI_M_RNA_SHORT_VERIFY; } // --rna-short-verify
		else if (c == 476) { opt.verify_pair_gap = atof(o.arg); } // --rna-pair-gap
		else if (c == 477) { opt.verify_scale_inv = atof(o.arg); } // --verify-scale-inv
		else if (c == 478) { opt.verify_gap_pen = atof(o.arg); } // --verify-gap-pen
		else if (c == 479) { opt.verify_tile_floor = atof(o.arg); } // --verify-tile-floor
		else if (c == 480) { opt.verify_big_dv = atof(o.arg); } // --verify-big-dv
		else if (c == 481) { opt.flag |= RI_M_RNA_VERIFY_ZNORM; } // --verify-z-norm
		else if (c == 482) { ipt.flag |= RI_I_RNA_REFSKIP; } // --rna-ref-skip
		else if (c == 483) { opt.rna_dtw_top_k = atoi(o.arg); } // --rna-dtw-top-k
		else if (c == 484) { opt.rna_dtw_min_sim = atof(o.arg); } // --rna-dtw-min-sim
		else if (c == 485) { opt.rna_dtw_min_dsim = atof(o.arg); } // --rna-dtw-min-dsim
		else if (c == 486) { opt.rna_dtw_max_len = atoi(o.arg); } // --rna-dtw-max-len
		else if (c == 487) { opt.rna_dtw_band = atoi(o.arg); } // --rna-dtw-band
		else if (c == 488) { opt.rna_dtw_warp_pen = atof(o.arg); } // --rna-dtw-warp-pen
		else if (c == 489) { opt.rna_dtw_min_ov = atoi(o.arg); } // --rna-dtw-min-ov
		else if (c == 490) { opt.rna_dtw_agree_dsim = atof(o.arg); } // --rna-dtw-agree-dsim
		else if (c == 491) { opt.rna_border_spb = atof(o.arg); } // --rna-border-spb
		else if (c == 492) { opt.rna_dtw_full_mode = atoi(o.arg); } // --rna-dtw-full-mode
		else if (c == 493) { opt.rna_dtw_min_z = atof(o.arg); } // --rna-dtw-min-z
		else if (c == 494) { opt.rna_dtw_agree_z = atof(o.arg); } // --rna-dtw-agree-z
		else if (c == 495) { opt.rna_min_chain_ext = atoi(o.arg); } // --rna-min-chain-ext
		else if (c == 496) { opt.rna_max_full_samples = (uint32_t)strtoul(o.arg, NULL, 10); } // --rna-max-full-samples
		else if (c == 497) { ipt.rna_rep_max_p = atoi(o.arg); } // --rna-rep-max-p
		else if (c == 498) { opt.rna_dtw_rt_solo = atoi(o.arg); } // --rna-dtw-rt-solo
		else if (c == 499) { opt.rna_qc_rev_stride = atoi(o.arg); } // --rna-qc-rev-stride
		else if (c == 500) { // --su-mode
			if (strcmp(o.arg, "bonferroni") == 0) opt.su_mode = 0;
			else if (strcmp(o.arg, "rna-profile") == 0) opt.su_mode = 1;
			else if (strcmp(o.arg, "rna-prop") == 0) opt.su_mode = 2;
			else { fprintf(stderr, "[ERROR] unknown --su-mode \"%s\" (expected bonferroni, rna-profile, or rna-prop)\n", o.arg); return 1; }
		}
		else if (c == 501) { opt.su_tv_tol = atof(o.arg); } // --su-tv-tol
		else if (c == 502) { opt.su_drift_margin = atof(o.arg); } // --su-drift-margin
		else if (c == 503) { opt.rna_er_adapt = atoi(o.arg); rna_er_adapt_set_by_user = 1; } // --rna-er-adapt
		else if (c == 504) { opt.rna_er_floor = atof(o.arg); } // --rna-er-floor
		else if (c == 505) { opt.rna_er_frac = atof(o.arg); } // --rna-er-frac
		else if (c == 506) { opt.rna_er_warmup = (uint32_t)strtoul(o.arg, NULL, 10); } // --rna-er-warmup
		else if (c == 416) { opt.speed_inv = atof(o.arg); ipt.speed_inv = opt.speed_inv; } // --speed-invariant
		else if (c == 417) { ipt.tc_quant = atoi(o.arg); if (ipt.tc_quant > 0) ipt.flag |= RI_I_HASHMODE; } // --peak-valley-quant
		else if (c == 418) { ipt.flag |= (RI_I_HASHMODE | RI_I_MARGINSEL); } // --robust-seeds
		else if (c == 419) { opt.chunk_overlap = (uint32_t)atoi(o.arg); } // --chunk-overlap
		else if (c == 420) { opt.tv_speed_scale = atof(o.arg); ipt.tv_speed_scale = opt.tv_speed_scale; } // --tv-speed-scale
		else if (c == 421) { opt.anchor_budget = atoi(o.arg); } // --max-chunk-anchors
		else if (c == 422) { ipt.flag |= (RI_I_HASHMODE | RI_I_MARGINSEL | RI_I_MARGINBLK); } // --robust-seeds-block
		else if (c == 423) { opt.tv_pivot = atof(o.arg); ipt.tv_pivot = opt.tv_pivot; } // --tv-pivot
		else if (c == 424) { opt.probe_occ_div = atoi(o.arg); } // --probe-occ-divisor
		else if (c == 425) { opt.idf_weight = atof(o.arg); } // --idf-weight
		else if (c == 426) { int c1=0,c2=0,c3=0,ce=-1; if (sscanf(o.arg, "%d,%d,%d,%d", &c1, &c2, &c3, &ce) >= 3) { opt.mapq_floor_c1=c1; opt.mapq_floor_c2=c2; opt.mapq_floor_c3=c3; opt.mapq_floor_end=ce; } } // --mapq-floors
		else if (c == 427) { opt.use_s2_ratio = 1; } // --runner-up-ratio
		else if (c == 428) { fp_help = stdout; help_mode |= 1; } // --help
		else if (c == 429) { fp_help = stdout; help_mode |= 2; } // --help-advanced
		else if (c == 430) { fp_help = stdout; help_mode |= 4; } // --help-legacy
		else if (c == 431) { fp_help = stdout; help_mode = 7; } // --help-all
		else if (c == 432) { ipt.flag &= ~(RI_I_MARGINSEL | RI_I_MARGINBLK); } // --no-robust-seeds
		else if (c == 433) { opt.q_no_min = 0; } // --no-query-all-seeds
		else if (c == 434) { opt.use_s2_ratio = 0; } // --no-runner-up-ratio
		else if (c == 435) { opt.norm_mode = 1; ipt.norm_mode = 1; } // --robust-norm
		else if (c == 436) { opt.norm_mode = 0; ipt.norm_mode = 0; } // --no-robust-norm
		else if (c == 'V') {puts(RH_VERSION); return 0;}
	}

	/* Reconcile -q (bits) and --n-buckets (count). They cannot both be user-set. */
	if (q_set_by_user && n_buckets_set_by_user) {
		fprintf(stderr, "[ERROR] -q and --n-buckets are mutually exclusive: pick one (or neither, in which case the default n_buckets=%d is used).\n", ipt.n_buckets);
		return 1;
	}
	if (n_buckets_set_by_user) {
		if (ipt.n_buckets < 2 || ipt.n_buckets > (1<<7)) {
			fprintf(stderr, "[ERROR] --n-buckets must be in [2, %d]; got %d.\n", 1<<7, ipt.n_buckets);
			return 1;
		}
		/* Derive q = ceil(log2(n_buckets)). */
		int q = 0;
		while ((1 << q) < ipt.n_buckets) ++q;
		ipt.q = q;
	} else if (q_set_by_user) {
		if (ipt.q < 1 || ipt.q > 7) {
			fprintf(stderr, "[ERROR] -q must be in [1, 7]; got %d.\n", ipt.q);
			return 1;
		}
		ipt.n_buckets = 1 << ipt.q;
	}
	/* Hash-budget constraint: e * q (+ parity/scale bits for persistence) must fit in (64 - RI_HASH_SHIFT) = 58 bits. */
	{
		int extra_bits = (ipt.flag & RI_I_PERSISTENCE) ? (1 + (ipt.pers_delta2 > 0.0f ? 1 : 0)) : 0;
		int eff_q = ipt.q;
		if (ipt.tc_quant == 1 || ipt.tc_quant == 2 || ipt.tc_quant == 5 || ipt.tc_quant == 7 || ipt.tc_quant == 9 || ipt.tc_quant == 11) eff_q = 2;
		else if (ipt.tc_quant == 3 || ipt.tc_quant == 4 || ipt.tc_quant == 6 || ipt.tc_quant == 8 || ipt.tc_quant == 10) eff_q = 3;
		if (ipt.e * eff_q + extra_bits > 64 - 6) {
			fprintf(stderr, "[ERROR] hash bit budget exceeded (64 - RI_HASH_SHIFT = 58): e=%d, q=%d, extra=%d, total=%d.\n", ipt.e, eff_q, extra_bits, ipt.e * eff_q + extra_bits);
			return 1;
		}
	}

	if ((fpeaks != 0) + (fevents != 0) + (fmoves != 0) > 1) {
		fprintf(stderr, "[ERROR] --peaks-file, --events-file, and --moves-file are mutually exclusive. Specify only one.\n");
		return 1;
	}

	/* Apply external segmentation defaults after all CLI options (including --no-robust-norm) are parsed. */
	if (fmoves) {
		if (!skip_first_set_by_user) opt.skip_first_events = 1;
		if (!diff_set_by_user) ipt.diff = -1;
	} else if (fpeaks) {
		if (!skip_first_set_by_user && opt.norm_mode == 0) opt.skip_first_events = 1;
		if (!diff_set_by_user) ipt.diff = -1;
	}

	if (argc == o.ind || fp_help == stdout) {
		if (help_mode == 0) help_mode = 1;

		fprintf(fp_help, "Usage: rawhash2 [options] <target.fa>|<target.idx> [query.fast5|.pod5|.slow5] [...]\n");

		if (help_mode & 1) {
			fprintf(fp_help, "Options:\n");

			fprintf(fp_help, "  General:\n");
			fprintf(fp_help, "    -h, --help         show standard options\n");
			fprintf(fp_help, "    --help-advanced    show advanced tuning, external segmentation, and debug options\n");
			fprintf(fp_help, "    --help-legacy      show legacy R9.4 presets and t-test segmentation options\n");
			fprintf(fp_help, "    --help-all         show all options (standard + advanced + legacy)\n");
			fprintf(fp_help, "    -V, --version      show version number\n");

			fprintf(fp_help, "\n  Presets:\n");
			fprintf(fp_help, "    -x STR       preset (applied before other options) [r10]\n");
			fprintf(fp_help, "      Mapping presets (R10.x, default):\n");
			fprintf(fp_help, "        r10                R10.x default (viral/bacterial/medium genomes up to ~500M; e=11, w=2)\n");
			fprintf(fp_help, "        r10large           R10.x large/mammalian genomes (e.g. human; e=13, w=4)\n");
			fprintf(fp_help, "      Direct RNA (SQK-RNA004, 4 kHz) transcriptome presets:\n");
			fprintf(fp_help, "        rna                Direct RNA default (e=10, w=2, adaptive event-rate gate, SW+DTW verification)\n");
			fprintf(fp_help, "        rna-fast           Direct RNA fast/lower-RAM mode (e=11, w=2, single-scale seeding)\n");
			fprintf(fp_help, "      Rawsamble (R10.x all-vs-all overlapping) presets:\n");
			fprintf(fp_help, "        r10ava             R10.x all-vs-all overlapping (universal default; e=14, w=4)\n");
			fprintf(fp_help, "        r10ava-fast        R10.x faster/lower-RAM overlapping for large or deep datasets (e=13, w=4, pb=0)\n");
			fprintf(fp_help, "        r10ava-short       R10.x overlapping for ultra-short viral/small-pool datasets (<1 kb; e=11, w=2)\n");
			fprintf(fp_help, "      (See --help-legacy for R9.4, R10 t-test, and R9 Rawsamble presets.)\n");

			fprintf(fp_help, "\n  Input/Output:\n");
			fprintf(fp_help, "    -o FILE           output file [stdout]\n");
			fprintf(fp_help, "    -t INT            number of threads [%d]\n", n_threads);
			fprintf(fp_help, "    --io-thread INT   I/O threads for S/BLOW5 (must be < -t) [%d]\n", io_n_threads);
			fprintf(fp_help, "    -K NUM            minibatch size [500M]\n");

			fprintf(fp_help, "\n  Pore Model:\n");
			fprintf(fp_help, "    -p FILE              pore model file []\n");
			fprintf(fp_help, "    -k INT               k-mer size in the pore model [%d] (9 for R10, 6 for R9.4)\n", ipt.k);
			fprintf(fp_help, "    --level_column INT   0-based column for mean values in pore file [%d]\n", ipt.lev_col);

			fprintf(fp_help, "\n  Indexing:\n");
			fprintf(fp_help, "    -d FILE        dump index to FILE (strongly recommended before mapping) []\n");
			fprintf(fp_help, "    -I NUM         split index for every ~NUM input bases (~9-16 GB RAM/Gbp in ava) [8G]\n");
			fprintf(fp_help, "    -e INT         number of extrema/events packed per seed [%d] (also applies during mapping)\n", ipt.e);
			fprintf(fp_help, "    -w INT         reference seed-selection window size [%d]\n", ipt.w);
			fprintf(fp_help, "    --store-sig    store reference signal in index (required for DTW alignment)\n");
			fprintf(fp_help, "    --sig-target   reference contains signal values instead of bases (for overlapping)\n");

			fprintf(fp_help, "\n  Seeding & Probing:\n");
			fprintf(fp_help, "    --probe-budget INT        max boundary-flip probe seeds per query seed (0 disables) [%d]\n", opt.probe_budget);
			fprintf(fp_help, "    --probe-margin FLOAT      max distance to a bucket edge to allow a boundary flip [%g]\n", opt.probe_margin);
			fprintf(fp_help, "    --q-mid-occ INT1[,INT2]   min/max seed occurrence cutoff for filtering repeats [%d,%d]\n", opt.min_mid_occ, opt.max_mid_occ);

			fprintf(fp_help, "\n  Chaining:\n");
			fprintf(fp_help, "    --bw INT                   max gap in chain [%d]\n", opt.bw);
			fprintf(fp_help, "    --max-target-gap INT       max reference gap in chain [%d]\n", opt.max_target_gap_length);
			fprintf(fp_help, "    --max-query-gap INT        max query gap in chain [%d]\n", opt.max_query_gap_length);
			fprintf(fp_help, "    --min-anchors INT          min anchors per chain [%d]\n", opt.min_num_anchors);
			fprintf(fp_help, "    --min-score INT            min chain score [%d]\n", opt.min_chaining_score);
			fprintf(fp_help, "    --best-chains INT          secondary chains to keep [%d]\n", opt.best_n);
			fprintf(fp_help, "    --chain-gap-scale FLOAT    gap penalty scale [%g]\n", opt.chain_gap_scale);
			fprintf(fp_help, "    --chain-skip-scale FLOAT   skip penalty scale [%g]\n", opt.chain_skip_scale);

			fprintf(fp_help, "\n  Mapping & Decision:\n");
			fprintf(fp_help, "    --chunk-size INT              raw signal samples processed per streaming chunk [%u]\n", opt.chunk_size);
			fprintf(fp_help, "    --max-chunks INT              stop after INT chunks if still unmapped (0 = uncapped, read whole signal) [%u]\n", opt.max_num_chunk);
			fprintf(fp_help, "    --min-mapq INT                min MAPQ to report mapping (when end floor is unset) [%d]\n", opt.min_mapq);
			fprintf(fp_help, "    --w-threshold FLOAT           adaptive decision confidence threshold [%g]\n", opt.w_threshold);
			fprintf(fp_help, "    --mapq-floors C1,C2,C3,END    min MAPQ required at chunks 1, 2, 3+, and read end [%d,%d,%d,%d]\n", opt.mapq_floor_c1, opt.mapq_floor_c2, opt.mapq_floor_c3, opt.mapq_floor_end);
			fprintf(fp_help, "    --disable-adaptive            process entire signal (no early stopping)\n");

			fprintf(fp_help, "\n  Signal Segmentation:\n");
			fprintf(fp_help, "    --seg-method STR     signal segmentation method: persistence or ttest [%s]\n", opt.seg_method == RI_SEG_PERSISTENCE ? "persistence" : "ttest");
			fprintf(fp_help, "    --tv-lambda FLOAT    total-variation denoising strength (persistence mode) [%g]\n", opt.tv_lambda);
			fprintf(fp_help, "    --pers-delta FLOAT   min peak-to-valley prominence to keep an extremum [%g]\n", opt.pers_delta);

			fprintf(fp_help, "\n  Signal Alignment (DTW, as introduced in RawAlign):\n");
			fprintf(fp_help, "    --dtw-evaluate-chains        score chains using DTW alignment [no] (requires --store-sig)\n");
			fprintf(fp_help, "    --dtw-output-cigar           include CIGAR string in output [no]\n");
			fprintf(fp_help, "    --dtw-border-constraint STR  alignment scope: global, sparse, local [sparse]\n");
			fprintf(fp_help, "    --dtw-fill-method STR        matrix computation: full, banded[=FRAC] [banded]\n");
			fprintf(fp_help, "    --dtw-match-bonus FLOAT      match score bonus [%g]\n", opt.dtw_match_bonus);
			fprintf(fp_help, "    --dtw-min-score FLOAT        min DTW score to report alignment [%g]\n", opt.dtw_min_score);


			fprintf(fp_help, "\n  Sequence Until (real-time abundance estimation):\n");
			fprintf(fp_help, "    --sequence-until         activate Sequence Until mode (simultaneous Wilson CI + split-half drift guard)\n");
			fprintf(fp_help, "    --su-rel-tol FLOAT       max relative CI half-width per taxon above floor [%g]\n", opt.t_threshold);
			fprintf(fp_help, "    --su-min-abund FLOAT     abundance floor; taxa with upper CI bound below this are exempt [%g]\n", opt.su_min_abund);
			fprintf(fp_help, "    --su-alpha FLOAT         simultaneous CI error rate across all taxa [%g]\n", opt.su_alpha);
			fprintf(fp_help, "    --su-drift-alpha FLOAT   split-half G-test alpha (0 disables drift guard) [%g]\n", opt.su_drift_alpha);
			fprintf(fp_help, "    --su-unit STR            weighting unit: reads (default) or samples (experimental, pore time) [reads]\n");
			fprintf(fp_help, "    --taxon-map FILE         optional contig<TAB>taxon TSV (else auto-groups TAXON|contig prefixes)\n");
			fprintf(fp_help, "    --test-frequency INT     evaluate stopping rule every INT processed reads [%u]\n", opt.ttest_freq);
			fprintf(fp_help, "    --min-reads INT          min total processed reads before first check [%u]\n", opt.tmin_reads);

#ifndef NGRPCRH
			fprintf(fp_help, "\n  Live Streaming (MinKNOW/Icarust):\n");
			fprintf(fp_help, "    --live                    enable real-time gRPC streaming from MinKNOW/Icarust\n");
			fprintf(fp_help, "    --live-host STR           gRPC server hostname [localhost]\n");
			fprintf(fp_help, "    --live-port INT           gRPC server port [10001]\n");
			fprintf(fp_help, "    --live-first-channel INT  first channel to monitor, 1-indexed [1]\n");
			fprintf(fp_help, "    --live-last-channel INT   last channel to monitor, 1-indexed [512]\n");
			fprintf(fp_help, "    --live-tls                use TLS encryption (for real MinKNOW)\n");
			fprintf(fp_help, "    --live-tls-cert FILE      path to CA certificate for TLS\n");
			fprintf(fp_help, "    --live-duration INT       run for INT seconds, 0 = until experiment ends [0]\n");
			fprintf(fp_help, "    --live-debug              print chunk metadata to stderr (no mapping)\n");
			fprintf(fp_help, "    --live-no-sig-filter      disable 30-200 pA signal filter in streaming\n");
			fprintf(fp_help, "    --live-uncalibrated       request uncalibrated data, apply per-channel cal\n");
			fprintf(fp_help, "    --live-eject-list FILE    file of gene IDs/prefixes to eject (default: eject all mapped)\n");
#endif
		}

		if (help_mode & 2) {
			fprintf(fp_help, "\nAdvanced Options (combine with -x <preset> to inspect preset defaults):\n");

			fprintf(fp_help, "  Indexing (Advanced):\n");
			fprintf(fp_help, "    -q INT                    quantization bits [%d] (mutually exclusive with --n-buckets)\n", ipt.q);
			fprintf(fp_help, "    --n-buckets INT           number of quantization buckets [%d] (mutually exclusive with -q)\n", ipt.n_buckets);
			fprintf(fp_help, "    --fine-min FLOAT          lower bound of fine quantization range [%g]\n", ipt.fine_min);
			fprintf(fp_help, "    --fine-max FLOAT          upper bound of fine quantization range [%g]\n", ipt.fine_max);
			fprintf(fp_help, "    --fine-range FLOAT        fraction of buckets inside the fine range [%g]\n", ipt.fine_range);
			fprintf(fp_help, "    --sig-diff INT            skip events if quantized change <= INT [%d] (-1 disables)\n", ipt.diff);
			fprintf(fp_help, "    --seed-encoding INT       extrema normalization before hashing: 0=raw, 1=window-centered, 2=zscore, 3=step-diff [%d]\n", ipt.hash_mode);
			fprintf(fp_help, "    --peak-valley-quant INT   separate peak/valley quantization table (0=off, 1-4=built-in tables) [%d]\n", ipt.tc_quant);
			fprintf(fp_help, "    --robust-seeds            pick the seed furthest from bucket edges in each reference w-window [%s]\n", ((ipt.flag & RI_I_MARGINSEL) && !(ipt.flag & RI_I_MARGINBLK)) ? "yes" : "no");
			fprintf(fp_help, "    --no-robust-seeds         disable robust seed selection (use standard min-hash minimizers)\n");
			fprintf(fp_help, "    --robust-seeds-block      disjoint-block variant of --robust-seeds [%s]\n", (ipt.flag & RI_I_MARGINBLK) ? "yes" : "no");

			fprintf(fp_help, "\n  Seeding & Probing (Advanced):\n");
			fprintf(fp_help, "    --query-all-seeds         query every seed against a w>0 index instead of query minimizers [%s]\n", opt.q_no_min ? "yes" : "no");
			fprintf(fp_help, "    --no-query-all-seeds      use query minimizers matching the index window w\n");
			fprintf(fp_help, "    --probe-occ-divisor INT   divide repeat cutoff for multi-flip probes (0 disables) [%d]\n", opt.probe_occ_div);
			fprintf(fp_help, "    --max-chunk-anchors INT   rarest-first cap on anchors per 400 bp chunk (0 disables) [%d]\n", opt.anchor_budget);
			fprintf(fp_help, "    --idf-weight FLOAT        downweight repetitive seeds by inverse frequency (0 disables) [%g]\n", opt.idf_weight);

			fprintf(fp_help, "\n  Chaining (Advanced):\n");
			fprintf(fp_help, "    --min-events INT          min events per chunk before chaining [%u]\n", opt.min_events);
			fprintf(fp_help, "    --primary-ratio FLOAT     primary chain coverage ratio [%g]\n", opt.mask_level);
			fprintf(fp_help, "    --primary-length INT      primary chain coverage length [%d]\n", opt.mask_len);
			fprintf(fp_help, "    --max-skips INT           stop after INT iterations without improvement [%d]\n", opt.max_num_skips);
			fprintf(fp_help, "    --max-iterations INT      max predecessor anchors to inspect [%d]\n", opt.max_chain_iter);
			fprintf(fp_help, "    --rmq                     use RMQ chaining (faster, less accurate)\n");
			fprintf(fp_help, "    --rmq-inner-dist INT      RMQ inner distance [%d]\n", opt.rmq_inner_dist);
			fprintf(fp_help, "    --rmq-size-cap INT        RMQ cap size [%d]\n", opt.rmq_size_cap);
			fprintf(fp_help, "    --bw-long INT             long-gap re-chaining threshold (>--bw to enable) [%d]\n", opt.bw_long);

			fprintf(fp_help, "\n  Mapping & Decision (Advanced):\n");
			fprintf(fp_help, "    --runner-up-ratio         compare best chain to runner-up (1 - s2/s1) instead of mean score [%s]\n", opt.use_s2_ratio ? "yes" : "no");
			fprintf(fp_help, "    --no-runner-up-ratio      revert to mean-chain score ratio in decision rule\n");
			fprintf(fp_help, "    --speed-invariant FLOAT   per-read speed-invariant coordinate scaling (0=off, 1=full) [%g]\n", opt.speed_inv);
			fprintf(fp_help, "    --bp-per-sec INT          prior/fallback translocation speed in bp/s (inferred per read when --speed-invariant>0) [%u]\n", opt.bp_per_sec);
			fprintf(fp_help, "    --sample-rate INT         prior/fallback sampling rate in Hz (used with --bp-per-sec) [%u]\n", opt.sample_rate);
			fprintf(fp_help, "    --chunk-overlap INT       carry signal tail across chunks (0=off, 1=auto e+2 extrema, >1=samples) [%u]\n", opt.chunk_overlap);
			fprintf(fp_help, "    --alt-drop FLOAT          secondary-chain MAPQ drop factor [%g]\n", opt.alt_drop);
			fprintf(fp_help, "    --w-besta FLOAT           decision weight: best anchor count [%g]\n", opt.w_besta);
			fprintf(fp_help, "    --w-bestma FLOAT          decision weight: best/mean anchor ratio [%g]\n", opt.w_bestma);
			fprintf(fp_help, "    --w-bestq FLOAT           decision weight: best MAPQ [%g]\n", opt.w_bestq);
			fprintf(fp_help, "    --w-bestmq FLOAT          decision weight: best/mean MAPQ ratio [%g]\n", opt.w_bestmq);
			fprintf(fp_help, "    --w-bestmc FLOAT          decision weight: chain score separation ratio [%g]\n", opt.w_bestmc);

			fprintf(fp_help, "\n  Signal Segmentation (Advanced):\n");
			fprintf(fp_help, "    --robust-norm             activity-gated block normalization with stall/drift handling [%s]\n", opt.norm_mode ? "yes" : "no");
			fprintf(fp_help, "    --no-robust-norm          revert to legacy per-chunk/read MAD z-normalization\n");
			fprintf(fp_help, "    --tv-speed-scale FLOAT    scale denoising up for slower-than-normal reads (0=off, 1=linear) [%g]\n", opt.tv_speed_scale);
			fprintf(fp_help, "    --tv-pivot FLOAT          samples/base threshold above which --tv-speed-scale activates [%g]\n", opt.tv_pivot);
			fprintf(fp_help, "    --pers-delta2 FLOAT       optional secondary persistence threshold (0 disables) [%g]\n", opt.pers_delta2);
			fprintf(fp_help, "    --min-seg-length INT      skip segments shorter than INT [%u]\n", opt.min_segment_length);
			fprintf(fp_help, "    --max-seg-length INT      skip segments longer than INT [%u]\n", opt.max_segment_length);

			fprintf(fp_help, "\n  External Segmentation:\n");
			fprintf(fp_help, "    --peaks-file FILE         pre-computed peak positions (read_id<TAB>peak1 peak2 ...)\n");
			fprintf(fp_help, "    --events-file FILE        pre-computed event values (read_id<TAB>ev1 ev2 ...)\n");
			fprintf(fp_help, "    --events-pos-file FILE    end sample position of each event in --events-file (chunk-by-chunk mapping)\n");
			fprintf(fp_help, "    --moves-file FILE         dorado move table (read_id<TAB>mv:B:c,STRIDE,...<TAB>ts:i:OFFSET)\n");
			fprintf(fp_help, "    --skip-first-events INT   skip first INT events [%u] (auto-set to 1 with --moves-file)\n", opt.skip_first_events);
			fprintf(fp_help, "    --no-index-ext-data       load external peaks/events/moves fully into RAM at startup\n");
			fprintf(fp_help, "    Note: --peaks-file, --events-file, and --moves-file are mutually exclusive.\n");

			fprintf(fp_help, "\n  Debug/Logging:\n");
			fprintf(fp_help, "    --out-quantize                 output quantized signal values (no mapping performed)\n");
			fprintf(fp_help, "    --no-event-detection           skip event detection (use with external segmentation data)\n");
			fprintf(fp_help, "    --log-anchors                  log seed/anchor positions to stderr\n");
			fprintf(fp_help, "    --log-num-anchors              log anchor counts per read to stderr\n");
			fprintf(fp_help, "    --output-chains                log chain details to stderr\n");
			fprintf(fp_help, "    --debug-read STR               print detailed diagnostics for a specific read\n");
			fprintf(fp_help, "    --dtw-log-scores               log DTW alignment scores to stderr\n");
			fprintf(fp_help, "    --no-chainingscore-filtering   disable chain score filtering\n");
		}

		if (help_mode & 4) {
			fprintf(fp_help, "\nLegacy Options (R9.4 chemistry, t-test segmentation, and backward-compatible presets):\n");

			fprintf(fp_help, "  Legacy Presets:\n");
			fprintf(fp_help, "    -x r9              legacy R9.4 standard genomes (<500M; k=6, e=8, w=2, ttest)\n");
			fprintf(fp_help, "    -x r9small         legacy R9.4 small/viral genomes (<10M; k=6, e=6, ttest)\n");
			fprintf(fp_help, "    -x r9large         legacy R9.4 large genomes (500M-5G; k=6, n_buckets=12, ttest)\n");
			fprintf(fp_help, "    -x r9faster        legacy R9.4 very large genomes (>5G; k=6, e=11, w=3, ttest)\n");
			fprintf(fp_help, "    -x r10-ttest       legacy R10.x t-test segmentation (k=9, e=8, w=2, n_buckets=8)\n");
			fprintf(fp_help, "    -x r10large-ttest  legacy R10.x large-genome t-test (k=9, e=8, w=2, n_buckets=12)\n");
			fprintf(fp_help, "    -x r10ava-ttest    legacy R10.x t-test all-vs-all overlapping (Rawsamble)\n");
			fprintf(fp_help, "    -x r10ava-sensitive R10.x sensitive overlapping (e=12, w=3, pb=3)\n");
			fprintf(fp_help, "    -x ava             legacy R9.4 all-vs-all overlapping (Rawsamble)\n");
			fprintf(fp_help, "    -x ava-sensitive   legacy R9.4 sensitive overlapping\n");
			fprintf(fp_help, "    -x ava-viral       legacy R9.4 viral overlapping\n");
			fprintf(fp_help, "    -x ava-large       legacy R9.4 large-genome overlapping (>10G)\n");
			fprintf(fp_help, "    --r10              deprecated flag (R10 is default; ignored when an r10* preset is set)\n");
			fprintf(fp_help, "    Preset aliases: r10fast -> r10large, r10ava-large -> r10ava-fast, r10ava-viral -> r10ava-short\n");
			fprintf(fp_help, "    (legacy R9 names viral/sensitive/fast/faster now error with migration hints)\n");

			fprintf(fp_help, "\n  Legacy T-Test Signal Segmentation (use with -x r9*, -x r10-ttest, or --seg-method ttest):\n");
			fprintf(fp_help, "    --seg-method ttest         switch segmentation to Welch's t-test [%s]\n", opt.seg_method == RI_SEG_TTEST ? "active" : "inactive");
			fprintf(fp_help, "    --seg-window-length1 INT   short detector window [%u]\n", opt.window_length1);
			fprintf(fp_help, "    --seg-window-length2 INT   long detector window [%u]\n", opt.window_length2);
			fprintf(fp_help, "    --seg-threshold1 FLOAT     peak threshold for short window [%g]\n", opt.threshold1);
			fprintf(fp_help, "    --seg-threshold2 FLOAT     peak threshold for long window [%g]\n", opt.threshold2);
			fprintf(fp_help, "    --seg-peak-height FLOAT    min peak prominence [%g]\n", opt.peak_height);
			fprintf(fp_help, "    --min-seg-length INT       skip segments shorter than INT [%u]\n", opt.min_segment_length);
			fprintf(fp_help, "    --max-seg-length INT       skip segments longer than INT [%u]\n", opt.max_segment_length);

			fprintf(fp_help, "\n  Legacy Device Speed (required by t-test for bp coordinate scaling):\n");
			fprintf(fp_help, "    --bp-per-sec INT           translocation speed in bp/s [%u]\n", opt.bp_per_sec);
			fprintf(fp_help, "    --sample-rate INT          sampling rate in Hz [%u]\n", opt.sample_rate);
		}

		if (help_mode == 1) {
			fprintf(fp_help, "\nRun with --help-advanced (tuning/external/debug), --help-legacy (R9.4/t-test), or --help-all.\n");
		}

		return fp_help == stdout? 0 : 1;
	}

	if(n_threads < io_n_threads){
		fprintf(stderr, "[ERROR] The overall number of threads (-t [%d]) must NOT be smaller than the number of IO threads (--io-thread [%d).\n", n_threads, io_n_threads);
		return 1;
	}

	if(ipt.w && ipt.n){
		fprintf(stderr, "[ERROR] minimizer window 'w' ('%d') and BLEND 'neighbor' ('%d') values cannot be set together. At least one of them must be zero to enable one of the seeding options: %s\n", ipt.w, ipt.n, strerror(errno));
		return 1;
	}

	idx_rdr = ri_idx_reader_open(argv[o.ind], &ipt, fnw);
	if (idx_rdr == 0) {
		fprintf(stderr, "[ERROR] failed to open file '%s': %s\n", argv[o.ind], strerror(errno));
		return 1;
	}

	if (!idx_rdr->is_idx && fnw == 0 && argc - o.ind < 2 && !(ipt.flag&RI_I_OUT_QUANTIZE)
#ifndef NGRPCRH
		&& !live_mode
#endif
	) {
		fprintf(stderr, "[ERROR] missing input: please specify a query FAST5/SLOW5/POD5 file(s) to map or option -d to store the index in a file before running the mapping\n");
		ri_idx_reader_close(idx_rdr);
		return 1;
	}

	
	ri_pore_t pore;
	memset(&pore, 0, sizeof(ri_pore_t));
	pore.max_val = -5000.0;
	pore.min_val = 5000.0;
	if(!(ipt.flag&RI_I_OUT_QUANTIZE)){
		if(!idx_rdr->is_idx && fpore == 0){
			fprintf(stderr, "[ERROR] missing input: please specify a pore model file with -p when generating an index\n");
			ri_idx_reader_close(idx_rdr);
			return 1;
		}else if(!idx_rdr->is_idx && fpore){
			load_pore(fpore, ipt.k, ipt.lev_col, &pore);
			if(!pore.pore_vals){
				fprintf(stderr, "[ERROR] cannot parse the k-mer pore model file. Please see the example k-mer model files provided in the RawHash repository.\n");
				ri_idx_reader_close(idx_rdr);
				return 1;
			}
		}
	}

	/* External segmentation data.
	 * Default path (load_ext_data_full == 0): build a lightweight offset index at startup
	 *   (read_id -> byte offset only); the mapping pipeline loads only the per-batch subset
	 *   from disk via fseek+parse. Bounded memory on huge files (~MB-scale offset hash + 1 batch
	 *   resident at a time).
	 * Legacy path (load_ext_data_full == 1, via --no-index-ext-data): load and parse the entire
	 *   file into a full khash at startup. Faster steady-state mapping but requires the entire
	 *   parsed dataset to fit in RAM. */
	if (fpeaks) {
		if (load_ext_data_full) {
			opt.ext_peaks = ri_load_ext_peaks(fpeaks);
		} else {
			opt.ext_peaks_index = ri_index_ext_peaks(fpeaks);
		}
		if (!opt.ext_peaks && !opt.ext_peaks_index) {
			fprintf(stderr, "[ERROR] failed to %s peaks file '%s'\n",
				load_ext_data_full ? "load" : "index", fpeaks);
			ri_idx_reader_close(idx_rdr);
			return 1;
		}
	}
	if (fevents) {
		if (load_ext_data_full) {
			opt.ext_events = ri_load_ext_events(fevents);
		} else {
			opt.ext_events_index = ri_index_ext_events(fevents);
		}
		if (!opt.ext_events && !opt.ext_events_index) {
			fprintf(stderr, "[ERROR] failed to %s events file '%s'\n",
				load_ext_data_full ? "load" : "index", fevents);
			ri_idx_reader_close(idx_rdr);
			return 1;
		}
	}
	if (fevents_pos) {
		if (!fevents) {
			fprintf(stderr, "[ERROR] --events-pos-file requires --events-file\n");
			ri_idx_reader_close(idx_rdr);
			return 1;
		}
		opt.ext_events_pos = ri_load_ext_peaks(fevents_pos);
		if (!opt.ext_events_pos) {
			fprintf(stderr, "[ERROR] failed to load events position file '%s'\n", fevents_pos);
			ri_idx_reader_close(idx_rdr);
			return 1;
		}
	}
	if (fmoves) {
		if (load_ext_data_full) {
			opt.ext_peaks = ri_load_ext_moves(fmoves);
		} else {
			opt.ext_peaks_index = ri_index_ext_moves(fmoves);
		}
		if (!opt.ext_peaks && !opt.ext_peaks_index) {
			fprintf(stderr, "[ERROR] failed to %s moves file '%s'\n",
				load_ext_data_full ? "load" : "index", fmoves);
			ri_idx_reader_close(idx_rdr);
			return 1;
		}
	}

	int su_idx_parts = 0;
	while ((ri = ri_idx_reader_read(idx_rdr, &pore, n_threads, io_n_threads)) != 0) {
		int ret;
		if (ri_verbose >= 3)
			fprintf(stderr, "[M::%s::%.3f*%.2f] loaded/built the index for %d target sequence(s)\n",
					__func__, ri_realtime() - ri_realtime0, ri_cputime() / (ri_realtime() - ri_realtime0), ri->n_seq);
		if (argc != o.ind + 1
#ifndef NGRPCRH
			|| live_mode
#endif
		) ri_mapopt_update(&opt, ri);
		if (idx_rdr->is_idx && (argc != o.ind + 1
#ifndef NGRPCRH
			|| live_mode
#endif
		) && ((ri->flag & RI_I_PERSISTENCE) != (ipt.flag & RI_I_PERSISTENCE))) {
			fprintf(stderr, "[W::%s] index was built with %s segmentation, which differs from the selected preset (%s); mapping will follow the index segmentation mode (use a matching -x preset, e.g. -x r10-ttest/-x r9 for legacy RI2 indexes or -x r10/-x r10large for RH2p5 indexes)\n",
			        __func__, (ri->flag & RI_I_PERSISTENCE) ? "persistence" : "t-test", (ipt.flag & RI_I_PERSISTENCE) ? "persistence" : "t-test");
		}
		if (ri_verbose >= 3) ri_idx_stat(ri);
		if (opt.flag & RI_M_SEQUENCEUNTIL) {
			if (ri_su_validate_opts(opt.t_threshold, opt.su_min_abund, opt.su_alpha,
			                        opt.su_drift_alpha, opt.tmin_reads, opt.ttest_freq) != 0) {
				ri_idx_destroy(ri);
				ri_idx_reader_close(idx_rdr);
				return 1;
			}
#ifndef NGRPCRH
			if (live_mode) {
				fprintf(stderr, "[ERROR] --sequence-until is not yet supported in live mode\n");
				ri_idx_destroy(ri);
				ri_idx_reader_close(idx_rdr);
				return 1;
			}
#endif
			if ((ri->flag & RI_I_SIG_TARGET) && (argc - (o.ind + 1) > 0)) {
				fprintf(stderr, "[ERROR] --sequence-until is only supported for reference-guided mapping, not all-vs-all signal overlapping\n");
				ri_idx_destroy(ri);
				ri_idx_reader_close(idx_rdr);
				return 1;
			}
			if (su_idx_parts > 0) {
				fprintf(stderr, "[ERROR] --sequence-until does not support multi-part indexes; rebuild with a larger -I batch size\n");
				ri_idx_destroy(ri);
				ri_idx_reader_close(idx_rdr);
				return 1;
			}
			su_idx_parts++;
		}
		if (((opt.flag & RI_M_DTW_OUTPUT_CIGAR) && !(opt.flag & RI_M_DTW_EVALUATE_CHAINS)) ||
		    ((opt.flag & RI_M_DTW_EVALUATE_CHAINS) &&
		     (!(ri->flag & RI_I_STORE_SIG) || (ri->flag & RI_I_PERSISTENCE)) &&
		     (argc - (o.ind + 1) > 0
#ifndef NGRPCRH
		      || live_mode
#endif
		     ))) {
			if ((opt.flag & RI_M_DTW_OUTPUT_CIGAR) && !(opt.flag & RI_M_DTW_EVALUATE_CHAINS))
				fprintf(stderr, "[ERROR] --dtw-output-cigar requires --dtw-evaluate-chains (with t-test segmentation, e.g. -x r9 or -x r10-ttest)\n");
			else if (ri->flag & RI_I_PERSISTENCE)
				fprintf(stderr, "[ERROR] --dtw-evaluate-chains is only supported with t-test segmentation (e.g. -x r9 or -x r10-ttest), not persistence mode\n");
			else
				fprintf(stderr, "[ERROR] --dtw-evaluate-chains requires an index built with --store-sig\n");
			ri_idx_destroy(ri);
			ri_idx_reader_close(idx_rdr);
			if(pore.pore_vals) free(pore.pore_vals);
			if(pore.pore_inds) free(pore.pore_inds);
			if(opt.ext_peaks) ri_destroy_ext_peaks(opt.ext_peaks);
			if(opt.ext_events) ri_destroy_ext_events(opt.ext_events);
			if(opt.ext_events_pos) ri_destroy_ext_peaks(opt.ext_events_pos);
			if(opt.ext_peaks_index) ri_destroy_ext_peaks_index(opt.ext_peaks_index);
			if(opt.ext_events_index) ri_destroy_ext_events_index(opt.ext_events_index);
			return 1;
		}
#ifndef NGRPCRH
		if (live_mode) {
			ret = ri_map_live(ri, &opt, &live_opt, n_threads);
		} else
#endif
		if (argc - (o.ind + 1) == 0) {
			fprintf(stderr, "[INFO] No files to query index on. Only the index is constructed.\n");
			ri_idx_destroy(ri);
			continue; // no query files, just creating the index
		} else {
			ret = ri_map_file_frag(ri, argc - (o.ind + 1), (const char**)&argv[o.ind + 1], &opt, n_threads, io_n_threads);
		}
		ri_idx_destroy(ri);
		if (ret < 0) {
			fprintf(stderr, "ERROR: failed to map the query file\n");
			exit(EXIT_FAILURE);
		}
	}
	int idx_load_failed = !(ipt.flag & RI_I_OUT_QUANTIZE) &&
	                      ((idx_rdr->n_parts == 0) || idx_rdr->load_err || (idx_rdr->is_idx && !ri_idx_reader_eof(idx_rdr)));
	if (idx_load_failed && idx_rdr->n_parts == 0) {
		fprintf(stderr, "[ERROR] failed to load or construct any index from '%s'\n", argv[o.ind]);
	}
	ri_idx_reader_close(idx_rdr);
	if (idx_load_failed) { fprintf(stderr, "[ERROR] failed to load or construct any index from '%s'\n", argv[o.ind]); return 1; }
	if(pore.pore_vals)free(pore.pore_vals);
	if(pore.pore_inds)free(pore.pore_inds);
	/* Free legacy full-load hashes (will be NULL when using indexed batch path) */
	if(opt.ext_peaks) ri_destroy_ext_peaks(opt.ext_peaks);
	if(opt.ext_events) ri_destroy_ext_events(opt.ext_events);
	if(opt.ext_events_pos) ri_destroy_ext_peaks(opt.ext_events_pos);
	/* Free the offset indexes (which keep file handles open) */
	if(opt.ext_peaks_index) ri_destroy_ext_peaks_index(opt.ext_peaks_index);
	if(opt.ext_events_index) ri_destroy_ext_events_index(opt.ext_events_index);

	if (fflush(stdout) == EOF) {
		perror("[ERROR] failed to write the results");
		exit(EXIT_FAILURE);
	}

	if (ri_verbose >= 3) {
		fprintf(stderr, "[M::%s] Version: %s\n", __func__, RH_VERSION);
		// fprintf(stderr, "[M::%s] CMD:", __func__);
		// for (i = 0; i < argc; ++i) fprintf(stderr, " %s", argv[i]);
		fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__, ri_realtime() - ri_realtime0, ri_cputime(), ri_peakrss() / 1024.0 / 1024.0 / 1024.0);
	}
	return idx_load_failed ? 1 : 0;
}
