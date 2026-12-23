#include "roptions.h"
#include <limits.h>

void ri_idxopt_init(ri_idxopt_t *opt)
{
	memset(opt, 0, sizeof(ri_idxopt_t));
	opt->e = 8; opt->w = 2; opt->q = 3; opt->n = 0; opt->k = 6, opt->lev_col = 1;
	opt->n_buckets = 7;  /* 2^q by default; CLI may override with --n-buckets */
	opt->b = 14;
	opt->diff = 0; // quantized sig-diff: skip if |quant_diff| <= diff; -1 disables filtering
	opt->mini_batch_size = 50000000;
	opt->batch_size = 8000000000ULL;

	opt->fine_min = -1.6f;
	opt->fine_max = 1.6f;
	opt->fine_range = 0.75f;

	opt->window_length1 = 3; //--seg-window-length1
    opt->window_length2 = 9; //--seg-window-length2
    opt->threshold1 = 4.0f; //--seg-threshold1
    opt->threshold2 = 3.5f; //--seg-threshold2
    opt->peak_height = 0.4f; //--seg-peak-height

	// opt->window_length1 = 3; //--seg-window-length1
    // opt->window_length2 = 6; //--seg-window-length2
    // opt->threshold1 = 1.4f; //--seg-threshold1
    // opt->threshold2 = 9.0f; //--seg-threshold2
    // opt->peak_height = 0.2f; //--seg-peak-height

	opt->bp_per_sec = 450; //--bp-per-sec
	opt->sample_rate = 4000; //--sample-rate
	opt->sample_per_base = (float)opt->sample_rate / opt->bp_per_sec;

	opt->seg_method = RI_SEG_TTEST;
	opt->tv_lambda = 0.20f;
	opt->pers_delta = 0.55f;
	opt->pers_delta2 = 0.0f;
	opt->hash_mode = 0;
	opt->tc_quant = 0;
	opt->rna_rep_max_p = 30;
	opt->norm_mode = 0;
	opt->tv_speed_scale = 0.0f;
	opt->tv_pivot = 15.0f;
	opt->speed_inv = 0.0f;
	opt->rna_min_spb = 0.0f;
	opt->rna_spb_max = 0.0f;
}

void ri_mapopt_init(ri_mapopt_t *opt)
{
	memset(opt, 0, sizeof(ri_mapopt_t));

	opt->bp_per_sec = 450; //--bp-per-sec
	opt->sample_rate = 4000; //--sample-rate
	opt->chunk_size = 4000; //--chunk-size
	opt->sample_per_base = (float)opt->sample_rate / opt->bp_per_sec;

	//seeding
	// opt->mid_occ_frac = 75e-4f; //--mid-occ-frac
	opt->mid_occ_frac = 1e-2f; //--mid-occ-frac
	// opt->mid_occ_frac = 5e-3f; //--mid-occ-frac
	opt->q_occ_frac = 1e-2f; //--q-occ-frac
	opt->min_mid_occ = 50; //--q-mid-occ [I1, I2]
	opt->max_mid_occ = 500000; //--q-mid-occ [I1, I2]

	opt->max_max_occ = 32767;
	opt->occ_dist = 500;

	//chaining
	opt->bw = 500; //--bw
	opt->bw_long = 0; //--bw-long
	opt->max_target_gap_length = 2500; //--max-target-gap
	opt->max_query_gap_length = 2500; //--max-query-gap
	opt->max_chain_iter = 200; //--max-iterations
	opt->max_num_skips = 5; //--max-skips
	opt->min_num_anchors = 2; //--min-anchors
	// opt->num_best_chains = 3; //--best-chains
	opt->min_chaining_score = 15; //--min-score
	opt->min_chaining_score2 = 0; //--min-score2
	opt->rmq_inner_dist = 1000; //--rmq-inner-dist
	opt->rmq_size_cap = 100000; //--rmq-size-cap
	opt->chain_gap_scale = 0.8f; //--chain-gap-scale
	opt->chain_skip_scale = 0.0f; //--chain-skip-scale

	opt->mask_level = 0.5f; //--primary-ratio
	opt->mask_len = INT_MAX; //--primary-length
	
	opt->pri_ratio = 0.3f;
	opt->best_n = 0; //--best-chains

	opt->top_n_mean = 0; //--top-n-mean

	opt->alt_drop = 0.15f; //--alt-drop

	opt->w_bestmq=0.05f; //--w-bestmq
	opt->w_bestmc=0.6f; //--w-bestmc
	opt->w_bestq=0.35f; //--w-bestq
	opt->w_besta=0.2f; //--w-besta
	opt->w_bestma=0.2f; //--w-bestma
	// opt->w_best2c=0.1f; //--w-best2c
	opt->w_threshold = 0.45f; //--w-threshold

	opt->mini_batch_size = 500000000; //-K

	opt->step_size = 1;
	opt->min_events = 50; //--min-events
	opt->max_num_chunk = 10;//--max-chunks

	opt->min_mapq = 2; //--min-mapq

	//dtw
	opt->dtw_border_constraint = RI_M_DTW_BORDER_CONSTRAINT_SPARSE;
	opt->dtw_fill_method = RI_M_DTW_FILL_METHOD_BANDED;
	opt->dtw_band_radius_frac = 0.10f;
	opt->dtw_match_bonus = 0.4f;
	opt->dtw_min_score = 20.0f;

	//Reverse complementing
	opt->rev_col_limit = 100;
	opt->chn_rev_bump = 1.0f;

	//Default options for event detection.
	opt->seg_method = RI_SEG_TTEST;
	opt->tv_lambda = 0.20f;
	opt->pers_delta = 0.55f;
	opt->pers_delta2 = 0.0f;
	opt->probe_budget = 0;
	opt->probe_margin = 0.20f;
	opt->q_no_min = 0;
	opt->speed_inv = 0.0f;
	opt->chunk_overlap = 0;
	opt->tv_speed_scale = 0.0f;
	opt->tv_pivot = 15.0f;
	opt->anchor_budget = 0;
	opt->probe_occ_div = 0;
	opt->rna_min_spb = 0.0f;
	opt->rna_spb_max = 0.0f;
	opt->q_pers_delta = 0.0f;
	opt->verify_top_k = 50;
	opt->verify_band = 30;
	opt->verify_skip_mq = 25;
	opt->verify_min_v = 25.0f;
	opt->verify_min_dv = 10.0f;
	opt->verify_max_ratio = 0.85f;
	opt->verify_pair_gap = 0.0f;
	opt->verify_scale_inv = 2.0f;
	opt->verify_gap_pen = 0.55f;
	opt->verify_tile_floor = 15.0f;
	opt->verify_big_dv = 0.0f;
	opt->rna_dtw_top_k = 0;
	opt->rna_dtw_min_sim = 0.52f;
	opt->rna_dtw_min_dsim = 0.04f;
	opt->rna_dtw_max_len = 450;
	opt->rna_dtw_band = 0;
	opt->rna_dtw_warp_pen = 0.15f;
	opt->rna_dtw_min_ov = 120;
	opt->rna_dtw_agree_dsim = 0.015f;
	opt->rna_border_spb = 0.0f;
	opt->rna_dtw_full_mode = 1;
	opt->rna_dtw_min_z = 3.5f;
	opt->rna_dtw_agree_z = 2.5f;
	opt->rna_min_chain_ext = 0;
	opt->rna_max_full_samples = 0;
	opt->rna_dtw_rt_solo = 0;
	opt->rna_qc_rev_stride = 0;
	opt->su_mode = 0;
	opt->su_tv_tol = 0.15f;
	opt->su_drift_margin = 0.05f;
	opt->rna_er_adapt = 0;
	opt->rna_er_floor = 18.0f;
	opt->rna_er_frac = 0.72f;
	opt->rna_er_warmup = 2000u;
	opt->idf_weight = 0.0f;
	opt->mapq_floor_c1 = 0;
	opt->mapq_floor_c2 = 0;
	opt->mapq_floor_c3 = 0;
	opt->mapq_floor_end = -1;
	opt->use_s2_ratio = 0;
	opt->norm_mode = 0;
	opt->window_length1 = 3; //--seg-window-length1
    opt->window_length2 = 9; //--seg-window-length2
    opt->threshold1 = 4.0f; //--seg-threshold1
    opt->threshold2 = 3.5f; //--seg-threshold2
    opt->peak_height = 0.4f; //--seg-peak-height

	// opt->window_length1 = 3; //--seg-window-length1
    // opt->window_length2 = 7; //--seg-window-length2
    // opt->threshold1 = 4.0f; //--seg-threshold1
    // opt->threshold2 = 3.0f; //--seg-threshold2
    // opt->peak_height = 0.4f; //--seg-peak-height

	// opt->window_length1 = 3; //--seg-window-length1
    // opt->window_length2 = 6; //--seg-window-length2
    // opt->threshold1 = 1.4f; //--seg-threshold1
    // opt->threshold2 = 9.0f; //--seg-threshold2
    // opt->peak_height = 0.2f; //--seg-peak-height

	//TODO: RNA values:
	// opt->window_length1 = 7,
	// opt->window_length2 = 14,
	// opt->threshold1 = 2.5f,
	// opt->threshold2 = 9.0f,
	// opt->peak_height = 1.0f;

	//Segment length filtering for gen_events
	opt->min_segment_length = 0;   // no minimum by default (backward compatible)
	opt->max_segment_length = 500; // existing behavior
	opt->skip_first_events = 0; // number of leading events to skip (0 = none)

	//Sequence Until parameters (simultaneous Wilson CI + upper-bound exemption + split-half drift guard)
	opt->t_threshold = 0.20f;    // --su-rel-tol / --threshold
	opt->su_min_abund = 0.01f;   // --su-min-abund
	opt->su_alpha = 0.05f;       // --su-alpha
	opt->su_drift_alpha = 0.01f; // --su-drift-alpha
	opt->su_use_samples = 0;     // --su-unit reads|samples
	opt->su_taxon_map = NULL;    // --taxon-map
	opt->tn_samples = 5;         // deprecated
	opt->ttest_freq = 500;       // --test-frequency
	opt->tmin_reads = 1000;      // --min-reads
}