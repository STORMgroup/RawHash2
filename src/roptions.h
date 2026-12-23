#include <stdint.h>
#include <string.h> //for memset
// #include "rindex.h"

#ifndef ROPTIONS_H
#define ROPTIONS_H

#define RI_I_NAIVE		0x1
#define RI_I_MIN		0x2
#define RI_I_BLEND		0x4
#define RI_I_SYNCMER	0x8
#define RI_I_STORE_SIG	0x10
#define RI_I_SIG_TARGET	0x20
#define RI_I_REV_QUERY	0x40
#define RI_I_OUT_QUANTIZE 0x80
#define RI_I_NO_EVENT_DETECTION 0x100
#define RI_I_PERSISTENCE 0x200
#define RI_I_HASHMODE    0x2000
#define RI_I_REFSTAT     0x4000
#define RI_I_MARGINSEL   0x8000
#define RI_I_MARGINBLK   0x10000
#define RI_I_RNA         0x20000
#define RI_I_STORE_EXT   0x40000
#define RI_I_RNA_REPMASK 0x100000
#define RI_I_RNA_REFSKIP 0x200000
#define RI_I_RAW_PLAT_VAL 0x80000

#define RI_SEG_TTEST 0
#define RI_SEG_PERSISTENCE 1

#define RI_M_SEQUENCEUNTIL	0x1
#define RI_M_RMQ			0x2
#define RI_M_HARD_MLEVEL	0x4
#define RI_M_NO_SPAN		0x8
#define RI_M_ALIGN			0x10
#define RI_M_NO_ADAPTIVE	0x20
//DTW related
#define RI_M_DTW_EVALUATE_CHAINS 0x40
#define RI_M_DTW_OUTPUT_CIGAR	0x80
#define RI_M_DTW_LOG_SCORES		0x100
#define RI_M_DISABLE_CHAININGSCORE_FILTERING 0x200
#define RI_M_OUTPUT_CHAINS		0x400
#define RI_M_LOG_ANCHORS		0x800
#define RI_M_LOG_NUM_ANCHORS	0x1000
//Overlapping related
#define RI_M_ALL_CHAINS			0x2000

//Characterization related
#define RI_M_OUT_ALL_CHAINS 0x4000
#define RI_M_RNA_POLYA_TRIM 0x8000
#define RI_M_RNA_GENE_COLLAPSE 0x10000
#define RI_M_RNA_DUMP_CHAINS 0x20000
#define RI_M_RAW_PLAT_VAL 0x40000
#define RI_M_VERIFY_EXT_DP 0x80000
#define RI_M_RNA_EARLY_ER 0x100000
#define RI_M_RNA_MERGE_CHAINS 0x200000
#define RI_M_RNA_CAL_MAPQ 0x400000
#define RI_M_RNA_GROUP_CALLS 0x800000
#define RI_M_RNA_CAUSAL_POLYA 0x1000000
#define RI_M_RNA_STRICT_VERIFY 0x2000000
#define RI_M_RNA_GROUP_ADAPT 0x4000000
#define RI_M_RNA_TILED_VERIFY 0x8000000LL
#define RI_M_RNA_SHORT_VERIFY 0x10000000LL
#define RI_M_RNA_VERIFY_ZNORM 0x20000000LL

//DTW related
#define RI_M_DTW_BORDER_CONSTRAINT_GLOBAL	0
#define RI_M_DTW_BORDER_CONSTRAINT_SPARSE	1
#define RI_M_DTW_BORDER_CONSTRAINT_LOCAL	2
#define RI_M_DTW_FILL_METHOD_FULL		0
#define RI_M_DTW_FILL_METHOD_BANDED		1

#ifdef __cplusplus
extern "C" {
#endif

// indexing and mapping options
typedef struct ri_idxopt_s{
	short b, w, e, n, q, k, lev_col;
	uint32_t flag;
	int n_buckets;  /* number of distinct quantization buckets; q is derived as ceil(log2(n_buckets)) */
	int64_t mini_batch_size;
	uint64_t batch_size;

	int diff;
	float fine_min, fine_max, fine_range;

	uint32_t window_length1;
	uint32_t window_length2;
	float threshold1;
	float threshold2;
	float peak_height;

	float sample_per_base;
	uint32_t bp_per_sec;
	uint32_t sample_rate;

	int seg_method;
	float tv_lambda;
	float pers_delta;
	float pers_delta2;
	int hash_mode;
	int tc_quant;
	int norm_mode;
	float tv_speed_scale;
	float tv_pivot;
	float speed_inv;
	float rna_min_spb;
	float rna_spb_max;
	int rna_rep_max_p;

} ri_idxopt_t;

typedef struct ri_mapopt_s{

	//ONT Device specific parameters
	uint32_t bp_per_sec;
	uint32_t sample_rate;
	uint32_t chunk_size;
	float sample_per_base;

	//Seeding parameters
	float mid_occ_frac;
	int32_t min_mid_occ, max_mid_occ;
	float q_occ_frac;

	int32_t mid_occ;     // ignore seeds with occurrences above this threshold
	int32_t max_occ, max_max_occ, occ_dist;

	//Chaining parameters
	uint32_t min_events;
	int bw;
	int bw_long;
	int max_target_gap_length;
	int max_query_gap_length;
	int max_chain_iter;
	int rmq_inner_dist;
	int rmq_size_cap;
	int max_num_skips;
	int min_num_anchors;
	int min_chaining_score;
	int min_chaining_score2;
	float chain_gap_scale;
	float chain_skip_scale;

	float w_bestq, w_besta, w_bestma, w_bestmq, w_bestmc, w_threshold;

	float mask_level;
	int mask_len;
	float pri_ratio;
	int best_n;

	int top_n_mean;

	float alt_drop;

	//Mapping parameters
	uint32_t step_size;
	uint32_t max_num_chunk;
	// uint32_t min_chain_anchor;

	int min_mapq;

	uint32_t dtw_border_constraint;
	uint32_t dtw_fill_method;
	float dtw_band_radius_frac;
	float dtw_match_bonus;
	float dtw_min_score;

	float t_threshold;        /* Sequence Until: max relative CI half-width (--su-rel-tol / --threshold) */
	float su_min_abund;       /* Sequence Until: abundance floor (--su-min-abund) */
	float su_alpha;           /* Sequence Until: simultaneous CI alpha (--su-alpha) */
	float su_drift_alpha;     /* Sequence Until: split-half G-test alpha (--su-drift-alpha; <=0 disables) */
	int su_use_samples;       /* Sequence Until: 0 = reads (unit weight), 1 = raw signal samples (--su-unit) */
	const char *su_taxon_map; /* Sequence Until: optional contig->taxon TSV path (--taxon-map) */
	uint32_t tn_samples;      /* deprecated (retained for CLI compatibility) */
	uint32_t ttest_freq;      /* Sequence Until: check interval in total processed reads (--test-frequency) */
	uint32_t tmin_reads;      /* Sequence Until: min total processed reads before first check (--min-reads) */
	
	int64_t flag;    // see ri_F_* macros
	int64_t mini_batch_size; // size of a batch of query bases to process in parallel

	//Reverse complementing
	uint32_t rev_col_limit;
	float chn_rev_bump;

	//Event detector options
	int seg_method;
	uint32_t window_length1;
	uint32_t window_length2;
	float threshold1;
	float threshold2;
	float peak_height;
	float tv_lambda;
	float pers_delta;
	float pers_delta2;
	int probe_budget;
	float probe_margin;
	int q_no_min;
	float speed_inv;
	uint32_t chunk_overlap;
	float tv_speed_scale;
	float tv_pivot;
	int anchor_budget;
	int probe_occ_div;
	float idf_weight;
	int mapq_floor_c1;
	int mapq_floor_c2;
	int mapq_floor_c3;
	int mapq_floor_end;
	int use_s2_ratio;
	int norm_mode;

	//Segment length filtering for gen_events()
	uint32_t min_segment_length;  // minimum segment length (skip shorter segments, 0 = no min filter)
	uint32_t max_segment_length;  // maximum segment length (skip longer segments, default 500)
	uint32_t skip_first_events;   // number of leading events to skip (default 0; auto-set to 1 with --moves-file)

	//External segmentation data (NULL = use internal event detection).
	//
	//Two paths exist for external data:
	//  (a) Full upfront load (legacy): main.c calls ri_load_ext_peaks/moves/events,
	//      stores the resulting full hash on ext_peaks/ext_events. The mapping pipeline
	//      reads ext_peaks/ext_events directly. Memory cost = full file in RAM.
	//
	//  (b) Indexed batch loading (low-memory): main.c calls ri_index_ext_peaks/moves/events
	//      and stores the offset index on ext_peaks_index/ext_events_index. ext_peaks/
	//      ext_events stay NULL on the pipeline-shared opt. The mapping pipeline's step 0
	//      builds a per-batch small khash via ri_batch_load_ext_peaks/events, stashes it
	//      on step_mt::batch_ext_peaks/events, and uses step_mt::batch_opt (a shallow copy
	//      of this struct with ext_peaks/events overridden) for per-read lookups. Memory
	//      cost = offset index (~92 B/read) + one batch's worth of data, freed each batch.
	//
	//Only ONE path should be active per --peaks-file/--moves-file/--events-file argument.
	void *ext_peaks;	// ri_ext_peaks_t* (full hash; NULL when using indexed batch path)
	void *ext_events;	// ri_ext_events_t* (full hash; NULL when using indexed batch path)
	void *ext_peaks_index;	// ri_ext_peaks_index_t* (offset index; NULL when using full-load path)
	void *ext_events_index;	// ri_ext_events_index_t* (offset index; NULL when using full-load path)
	void *ext_events_pos;	// ri_ext_peaks_t*

	//Debug output (NULL = disabled; set via --debug-read READID)
	const char *debug_read;	// when non-NULL, print detailed diagnostics for this read
	float rna_min_spb;
	float rna_spb_max;
	float q_pers_delta;
	int verify_top_k;
	int verify_band;
	int verify_skip_mq;
	float verify_min_v;
	float verify_min_dv;
	float verify_max_ratio;
	float verify_pair_gap;
	float verify_scale_inv;
	float verify_gap_pen;
	float verify_tile_floor;
	float verify_big_dv;
	int rna_dtw_top_k;
	float rna_dtw_min_sim;
	float rna_dtw_min_dsim;
	int rna_dtw_max_len;
	int rna_dtw_band;
	float rna_dtw_warp_pen;
	int rna_dtw_min_ov;
	float rna_dtw_agree_dsim;
	float rna_border_spb;
	int rna_dtw_full_mode;
	float rna_dtw_min_z;
	float rna_dtw_agree_z;
	int rna_min_chain_ext;
	uint32_t rna_max_full_samples;
	int rna_dtw_rt_solo;
	int rna_qc_rev_stride;
	int su_mode;
	float su_tv_tol;
	float su_drift_margin;
	int rna_er_adapt;
	float rna_er_floor;
	float rna_er_frac;
	uint32_t rna_er_warmup;
} ri_mapopt_t;

/**
 * Initializes the default indexing options
 *
 * @param opt	pointer to the indexing options
 * 
 */
void ri_idxopt_init(ri_idxopt_t *opt);

/**
 * Initializes the default mapping options
 *
 * @param opt	pointer to the mapping options
 * 
 */
void ri_mapopt_init(ri_mapopt_t *opt);

#ifdef __cplusplus
}
#endif
#endif //ROPTIONS_H