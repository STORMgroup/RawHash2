#include "rmap.h"
#include <assert.h>
#include "kthread.h"
#include "rh_kvec.h"
#include "rutils.h"
#include "rsketch.h"
#include "revent.h"
#include "rseed.h"
#include "sequence_until.h"
#include "dtw.h"
#include "chain.h"
#include "khash.h"
#include "rextdata.h"

#include <math.h>
#include <float.h>  // for FLT_MAX
#include <stdbool.h>
#include <stdio.h>   // for snprintf
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <pthread.h>

#define RMAP_MAX(a, b) ((a) > (b) ? (a) : (b))

/**
 * Convert a dtw_result alignment path to a string of (i,j,diff) tuples.
 * Returns a malloc'd string that the caller must free.
 */
static char *dtwresult_to_string(const dtw_result *res)
{
	/* estimate: each element is at most ~30 chars "(12345,12345,1.234567)" */
	size_t cap = res->alignment_length * 32 + 1;
	char *buf = (char *)malloc(cap);
	size_t pos = 0;
	for (size_t i = 0; i < res->alignment_length; i++) {
		int n = snprintf(buf + pos, cap - pos, "(%zu,%zu,%f)",
		                 res->alignment[i].position.i,
		                 res->alignment[i].position.j,
		                 res->alignment[i].difference);
		pos += n;
	}
	return buf;
}

#ifdef PROFILERH
double ri_filereadtime = 0.0;
double ri_signaltime = 0.0;
double ri_sketchtime = 0.0;
double ri_seedtime = 0.0;
double ri_chaintime = 0.0;
double ri_maptime = 0.0;
double ri_maptime_multithread = 0.0;
double ri_seedsorttime = 0.0;
double ri_chainsorttime = 0.0;
#endif

static ri_tbuf_t *ri_tbuf_init(void)
{
	ri_tbuf_t *b;
	b = (ri_tbuf_t*)calloc(1, sizeof(ri_tbuf_t));
	b->km = ri_km_init();
	return b;
}

static void ri_tbuf_destroy(ri_tbuf_t *b)
{
	if (b == 0) return;
	if (b->pod5_i16) free(b->pod5_i16);
	if (b->pod5_f32) free(b->pod5_f32);
	ri_km_destroy(b->km);
	free(b);
}

/**
 * Find seed matches between a chunk of a raw signal and a reference genome
 * 
 * @param km     		thread-local memory pool; using NULL falls back to malloc()
 * @return seed_hits    seed hits
 *               		a[i].x = strand | ref_id | ref_pos
 *               		a[i].y = flags  | q_span | q_pos
 */
static int ri_ext_bsearch(const ri_ref_ext_t *a, int n, uint32_t bp) {
	int lo = 0, hi = n;
	while (lo < hi) {
		int mid = lo + ((hi - lo) >> 1);
		if ((a[mid].pos_type & 0x3FFFFFFFu) < bp) lo = mid + 1;
		else hi = mid;
	}
	return lo;
}


static void rna_znorm_buf(const float *src, int n, float *dst) {
	double s = 0.0, s2 = 0.0;
	for (int i = 0; i < n; ++i) { s += src[i]; s2 += (double)src[i] * src[i]; }
	float mu = (float)(s / (double)n);
	double var = s2 / (double)n - (double)mu * mu;
	float isd = (var > 1e-4) ? (float)(1.0 / sqrt(var)) : 1.0f;
	for (int i = 0; i < n; ++i) dst[i] = (src[i] - mu) * isd;
}

static float ri_banded_ext_sw(const ri_ref_ext_t *q, int nq,
                              const ri_ref_ext_t *r, int nr,
                              int r_off, int band, float gap_pen, float pair_gap, float scale_inv, int z_norm) {
	if (nq <= 0 || nr <= 0) return 0.0f;
	float q_mu = 0.0f, q_isd = 1.0f, r_mu = 0.0f, r_isd = 1.0f;
	if (z_norm && nq >= 12) {
		double qs = 0.0, q2 = 0.0;
		for (int i = 0; i < nq; ++i) { qs += q[i].val; q2 += (double)q[i].val * q[i].val; }
		q_mu = (float)(qs / nq);
		double qv = q2 / nq - (double)q_mu * q_mu;
		if (qv > 0.04) q_isd = (float)(1.0 / sqrt(qv));
		int r_lo = 1 + r_off - band - 1; if (r_lo < 0) r_lo = 0;
		int r_hi = nq + r_off + band;    if (r_hi > nr) r_hi = nr;
		int rc = 0; double rs = 0.0, r2 = 0.0;
		for (int j = r_lo; j < r_hi; ++j) {
			if (r[j].pos_type & 0x40000000u) continue;
			rs += r[j].val; r2 += (double)r[j].val * r[j].val; ++rc;
		}
		if (rc >= 12) {
			r_mu = (float)(rs / rc);
			double rv = r2 / rc - (double)r_mu * r_mu;
			if (rv > 0.04) r_isd = (float)(1.0 / sqrt(rv));
		}
	}
	int W = 2 * band + 1;
	int use_pair = (pair_gap > 0.0f);
	float st_prev2[256], st_prev[256], st_curr[256];
	float *prev2 = (W + 4 <= 256) ? st_prev2 : (float*)malloc((size_t)(W + 4) * sizeof(float));
	float *prev  = (W + 4 <= 256) ? st_prev  : (float*)malloc((size_t)(W + 4) * sizeof(float));
	float *curr  = (W + 4 <= 256) ? st_curr  : (float*)malloc((size_t)(W + 4) * sizeof(float));
	memset(prev2, 0, (size_t)(W + 4) * sizeof(float));
	memset(prev,  0, (size_t)(W + 4) * sizeof(float));
	float best = 0.0f;
	for (int i = 1; i <= nq; ++i) {
		float qvi = (q[i - 1].val - q_mu) * q_isd;
		uint32_t qti = q[i - 1].pos_type & 0x80000000u;
		int j_base = i + r_off - band;
		int b0 = (1 - j_base > 0) ? (1 - j_base) : 0;
		int b1 = (nr - j_base < W - 1) ? (nr - j_base) : (W - 1);
		if (b0 > b1 || b0 >= W || b1 < 0) {
			memset(curr, 0, (size_t)W * sizeof(float));
			float *tf = prev2; prev2 = prev; prev = curr; curr = tf;
			continue;
		}
		if (b0 > 0) memset(curr, 0, (size_t)b0 * sizeof(float));
		if (b1 + 1 < W) memset(curr + (b1 + 1), 0, (size_t)(W - 1 - b1) * sizeof(float));
		float left = 0.0f;
		for (int b = b0; b <= b1; ++b) {
			int j = j_base + b;
			const ri_ref_ext_t *rj = &r[j - 1];
			float d_sc;
			if (rj->pos_type & 0x40000000u) {
				d_sc = 0.0f;
			} else if (qti == (rj->pos_type & 0x80000000u)) {
				float diff = fabsf(qvi - (rj->val - r_mu) * r_isd);
				d_sc = 1.0f - diff * scale_inv;
				float min_dsc = (scale_inv > 2.2f) ? -1.5f : -1.0f;
				if (d_sc < min_dsc) d_sc = min_dsc;
			} else {
				d_sc = -2.0f;
			}
			float v = prev[b] + d_sc;
			if (v < 0.0f) v = 0.0f;
			if (b + 1 < W) {
				float up = prev[b + 1] - gap_pen;
				if (up > v) v = up;
			}
			if (b > b0) {
				float lf = left - gap_pen;
				if (lf > v) v = lf;
			}
			if (use_pair) {
				if (i >= 2 && b + 2 < W) {
					float up2 = prev2[b + 2] - pair_gap;
					if (up2 > v) v = up2;
				}
				if (b >= b0 + 2) {
					float lf2 = curr[b - 2] - pair_gap;
					if (lf2 > v) v = lf2;
				}
			}
			curr[b] = v;
			left = v;
			if (v > best) best = v;
		}
		float *tf = prev2; prev2 = prev; prev = curr; curr = tf;
	}
	if (W + 4 > 256) { free(prev2); free(prev); free(curr); }
	return best;
}

static mm128_t *collect_seed_hits(void *km,
								  int is_all_vs_all,
								  int max_occ,
								  int max_max_occ,
                              	  int dist,
								  const ri_idx_t *ri,
								  const char *qname,
								  ri_reg1_t* reg,
								  const mm128_v *riv,
								  uint32_t qlen,
								  int64_t *n_seed_pos,
								  int *rep_len,
								  int dedup,
								  int32_t q_pos_shift,
								  int anchor_budget,
								  int probe_occ_div,
								  float idf_weight,
								  int min_cnt)
{
	int i, n_seed_m;
	ri_seed_t *seed_hits0;
	mm128_t *seed_hits;
	uint32_t mask_pos = (1ULL<<31)-1;
	uint64_t mask_id_shift = (((1ULL<<RI_ID_SHIFT) - 1)<<RI_ID_SHIFT)>>RI_POS_SHIFT;
	uint32_t n_targets = ri->n_seq;
	int use_bucket = (!is_all_vs_all && n_targets > 0 && n_targets <= 2048);

	seed_hits0 = ri_collect_matches(km, &n_seed_m, qlen, max_occ, max_max_occ, dist, ri, riv, n_seed_pos, rep_len, anchor_budget, probe_occ_div);
	int64_t tot_raw = *n_seed_pos + (int64_t)reg->n_prev_anchors;
	if (tot_raw == 0) {
		if (seed_hits0) ri_kfree(km, seed_hits0);
		*n_seed_pos = 0;
		return NULL;
	}

	size_t *b_cnt = NULL;
	uint32_t n_bkt = 0;
	if (use_bucket) {
		n_bkt = n_targets << 1;
		b_cnt = (size_t*)ri_kmalloc(km, (size_t)n_bkt * sizeof(size_t));
		memset(b_cnt, 0, (size_t)n_bkt * sizeof(size_t));
	}

	seed_hits = (mm128_t*)ri_kmalloc(km, (size_t)tot_raw * sizeof(mm128_t));
	for (i = 0, *n_seed_pos = 0; i < n_seed_m; ++i) {
		ri_seed_t *s_match = &seed_hits0[i];
		const uint64_t *hits = s_match->cr;
		uint32_t k, nn = s_match->n;
		uint32_t eff_span = s_match->q_span;
		if (idf_weight > 0.0f && nn > 0) {
			float ref_m = (max_occ > 2) ? (float)max_occ : 64.0f;
			float u_idf = log2f(ref_m / (float)nn + 1.0f) / log2f(ref_m + 1.0f);
			float mult = (1.0f - idf_weight) + idf_weight * (0.15f + 1.50f * u_idf);
			int ws = (int)((float)s_match->q_span * mult + 0.5f);
			if (ws < 3) ws = 3;
			if (ws > 60) ws = 60;
			eff_span = (uint32_t)ws;
		}
		int32_t qp_abs = (int32_t)(s_match->q_pos >> RI_POS_SHIFT) + (int32_t)reg->offset + q_pos_shift;
		if (qp_abs < 0) qp_abs = 0;
		uint64_t y_val = (uint64_t)s_match->seg_id << RI_SEED_SEG_SHIFT | (uint64_t)eff_span << RI_ID_SHIFT | (uint32_t)qp_abs;
		if (s_match->is_tandem) y_val |= RI_SEED_TANDEM;

		uint32_t last_tid = UINT32_MAX;
		int last_skip = 0;
		for (k = 0; k < nn; ++k) {
			uint64_t hk = hits[k];
			uint32_t tid = (uint32_t)(hk >> RI_ID_SHIFT);
			if (is_all_vs_all) {
				if (tid != last_tid) {
					last_tid = tid;
					const char *rn = (ri->flag & RI_I_SIG_TARGET) ? ri->sig[tid].name : ri->seq[tid].name;
					last_skip = (strcmp(qname, rn) >= 0);
				}
				if (last_skip) continue;
			}
			uint32_t ref_pos = (uint32_t)(hk >> RI_POS_SHIFT) & mask_pos;
			uint32_t st = (uint32_t)(hk & 1ULL);
			mm128_t *p = &seed_hits[(*n_seed_pos)++];
			p->x = (hk & mask_id_shift) | ref_pos | ((uint64_t)st << 63);
			p->y = y_val;
			if (use_bucket) ++b_cnt[(st ? n_targets : 0U) + tid];
		}
	}
	if (seed_hits0) { ri_kfree(km, seed_hits0); seed_hits0 = NULL; }

	if (reg->n_prev_anchors > 0) {
		memcpy(seed_hits + *n_seed_pos, reg->prev_anchors, reg->n_prev_anchors * sizeof(mm128_t));
		if (use_bucket) {
			for (uint32_t k = 0; k < reg->n_prev_anchors; ++k) {
				uint64_t px = reg->prev_anchors[k].x;
				uint32_t st = (uint32_t)(px >> 63);
				uint32_t tid = (uint32_t)((px >> RI_ID_SHIFT) & 0x7FFFFFFFULL);
				++b_cnt[(st ? n_targets : 0U) + tid];
			}
		}
		*n_seed_pos += reg->n_prev_anchors;
		if (reg->prev_anchors) { ri_kfree(km, reg->prev_anchors); reg->prev_anchors = NULL; }
		reg->n_prev_anchors = 0;
	}

	#ifdef PROFILERH
	double ssort_t = ri_realtime();
	#endif
	if (use_bucket && *n_seed_pos > 256) {
		size_t *b_off = (size_t*)ri_kmalloc(km, (size_t)(n_bkt + 1) * sizeof(size_t));
		size_t sum = 0;
		for (uint32_t b = 0; b < n_bkt; ++b) {
			size_t c = b_cnt[b];
			if (min_cnt >= 2 && c < (size_t)min_cnt) { b_off[b] = sum; b_cnt[b] = 0; continue; }
			b_off[b] = sum;
			sum += c;
		}
		b_off[n_bkt] = sum;
		if (sum == 0) {
			*n_seed_pos = 0;
			ri_kfree(km, b_off);
			ri_kfree(km, b_cnt);
		} else {
			mm128_t *dst = (mm128_t*)ri_kmalloc(km, sum * sizeof(mm128_t));
			size_t *cur = (size_t*)ri_kmalloc(km, (size_t)n_bkt * sizeof(size_t));
			memcpy(cur, b_off, (size_t)n_bkt * sizeof(size_t));
			for (int64_t r = 0; r < *n_seed_pos; ++r) {
				uint64_t x = seed_hits[r].x;
				uint32_t bi = ((x >> 63) ? n_targets : 0U) + (uint32_t)((x >> RI_ID_SHIFT) & 0x7FFFFFFFULL);
				if (b_cnt[bi] == 0) continue;
				dst[cur[bi]++] = seed_hits[r];
			}
			ri_kfree(km, cur);
			/* Reuse seed_hits as scratch buffer for per-bucket 31-bit LSD sort */
			for (uint32_t b = 0; b < n_bkt; ++b) {
				size_t cnt = b_off[b + 1] - b_off[b];
				if (cnt > 1) radix_sort_128x_32_buf(dst + b_off[b], dst + b_off[b + 1], seed_hits);
			}
			ri_kfree(km, seed_hits);
			ri_kfree(km, b_off);
			ri_kfree(km, b_cnt);
			seed_hits = dst;
			*n_seed_pos = (int64_t)sum;
		}
	} else {
		if (b_cnt) ri_kfree(km, b_cnt);
		radix_sort_128x_km(km, seed_hits, seed_hits + *n_seed_pos);
	}
	if (*n_seed_pos > 1 && dedup) {
		/* Canonicalize equal-.x runs by (uint32_t)q_pos before deduplicating adjacent (x, q_pos) */
		int64_t w = 0, r = 0, n_sp = *n_seed_pos;
		while (r < n_sp) {
			int64_t r2 = r + 1;
			uint64_t rx = seed_hits[r].x;
			while (r2 < n_sp && seed_hits[r2].x == rx) ++r2;
			if (r2 - r == 1) {
				seed_hits[w++] = seed_hits[r];
			} else {
				for (int64_t a = r + 1; a < r2; ++a) {
					mm128_t tmp = seed_hits[a];
					uint32_t qtmp = (uint32_t)tmp.y;
					int64_t b = a;
					while (b > r && qtmp < (uint32_t)seed_hits[b - 1].y) {
						seed_hits[b] = seed_hits[b - 1];
						--b;
					}
					seed_hits[b] = tmp;
				}
				seed_hits[w++] = seed_hits[r];
				for (int64_t a = r + 1; a < r2; ++a) {
					if ((uint32_t)seed_hits[a].y != (uint32_t)seed_hits[w - 1].y)
						seed_hits[w++] = seed_hits[a];
				}
			}
			r = r2;
		}
		*n_seed_pos = w;
	}
	#ifdef PROFILERH
	ri_seedsorttime += ri_realtime() - ssort_t;
	#endif
	return seed_hits;
}

void align_chain(mm_reg1_t *chain, mm128_t* anchors, const ri_idx_t *ri, const float* read_events, const uint32_t n_read_events, const ri_mapopt_t *opt, bool cigar, float min_score, dtw_result *out_result){
	int rid = chain->rid;
	int rs;
	if(ri->flag&RI_I_SIG_TARGET) rs = chain->rev?(uint32_t)(ri->sig[rid].l_sig+1-chain->re):chain->rs;
	else rs = chain->rev?(uint32_t)(ri->seq[rid].len+1-chain->re):chain->rs;
	float* ref = (chain->rev)?ri->R[rid]:ri->F[rid];
	// uint32_t r_len = (chain->rev)?ri->r_l_sig[rid]:ri->f_l_sig[rid];

	if(out_result) {
		out_result->alignment = NULL;
		out_result->alignment_length = 0;
		out_result->cost = 0.0f;
	}
	if (!read_events || !ref) {
		chain->alignment_score = 0.0f;
		return;
	}

	/* When cigar traceback is requested, always use global full DTW on the
	   chain's coordinate range regardless of the configured mode.  The
	   scoring was already done in the first pass; this second call only
	   needs the alignment path. */
	if(cigar && out_result){
		float* revents = ref + chain->rs;
		const uint32_t rlen = chain->re - chain->rs + 1;
		const float* qevents = read_events + chain->qs;
		const uint32_t qlen = chain->qe - chain->qs + 1;

		dtw_result res = DTW_global_tb(qevents, qlen, revents, rlen, false);
		chain->alignment_score = qlen*opt->dtw_match_bonus - res.cost;
		/* Offset positions to absolute coordinates */
		for(size_t k = 0; k < res.alignment_length; k++){
			res.alignment[k].position.i += chain->qs;
			res.alignment[k].position.j += chain->rs;
		}
		*out_result = res;
		return;
	}

	float dtw_cost = 0.0f;
	uint32_t num_aligned_read_events = 0;
	if(opt->dtw_border_constraint == RI_M_DTW_BORDER_CONSTRAINT_GLOBAL){
		float* revents = ref + chain->rs;
		const uint32_t rlen = chain->re - chain->rs + 1;

		const float* qevents = read_events + chain->qs;
		const uint32_t qlen = chain->qe - chain->qs + 1;

		float max_attainable_score = qlen*opt->dtw_match_bonus;
		if(max_attainable_score < min_score){
			chain->alignment_score = -1e10;
			return;
		}
		if(opt->dtw_fill_method == RI_M_DTW_FILL_METHOD_FULL){
			dtw_cost = DTW_global(qevents, qlen, revents, rlen, false);
		}
		else{
			int band_radius = RMAP_MAX(1, (int)(qlen*opt->dtw_band_radius_frac));
			dtw_cost = DTW_global_slantedbanded_antidiagonalwise(qevents, qlen, revents, rlen, band_radius, false);
		}
		num_aligned_read_events = qlen;
	}
	else if(opt->dtw_border_constraint == RI_M_DTW_BORDER_CONSTRAINT_SPARSE){
		uint32_t alignment_parts = chain->cnt-1;

		//these are only needed for the early termination condition
		const uint32_t qFulllen = chain->qe - chain->qs + 1;
		float current_max_attainable_score = qFulllen*opt->dtw_match_bonus; //max score if the remaining part of the read were matching perfectly

		for(size_t alignment_part=0; alignment_part<alignment_parts; alignment_part++){
			//TODO: some of these could be merged when they are very short, for performance
			const mm128_t start_anchor = anchors[alignment_part];
			const mm128_t end_anchor = anchors[alignment_part+1];

			float* revents = ref + (uint32_t)start_anchor.x;
			const uint32_t rlen =  (uint32_t)end_anchor.x - (uint32_t)start_anchor.x + 1;

			const float* qevents = read_events + (uint32_t)start_anchor.y;
			const uint32_t qlen = (uint32_t)end_anchor.y - (uint32_t)start_anchor.y + 1;
			if(current_max_attainable_score < min_score){
				chain->alignment_score = -1e10;
				return;
			}

			bool exclude_last_element = (alignment_part != alignment_parts-1);
			float sub_dtw_cost;
			if(opt->dtw_fill_method == RI_M_DTW_FILL_METHOD_FULL){
				sub_dtw_cost = DTW_global(qevents, qlen, revents, rlen, exclude_last_element);
			}
			else{
				int band_radius = RMAP_MAX(1, (int)(qlen*opt->dtw_band_radius_frac));
				sub_dtw_cost = DTW_global_slantedbanded_antidiagonalwise(qevents, qlen, revents, rlen, band_radius, exclude_last_element);
			}
			dtw_cost += sub_dtw_cost;
			current_max_attainable_score -= sub_dtw_cost;
			num_aligned_read_events += qlen;
		}
	}
	else{
		fprintf(stderr, "ERROR: invalid border constraint\n");
		exit(EXIT_FAILURE);
	}

	chain->alignment_score = num_aligned_read_events*opt->dtw_match_bonus - dtw_cost;

	if(opt->flag & RI_M_DTW_LOG_SCORES){
		// char str[256];
		fprintf(stderr, "chaining_score=%d alignment_score=%f\n", chain->score, chain->alignment_score);
		// fprintf(stderr, str);
	}
}

void ri_map_frag(const ri_idx_t *ri,
				const uint32_t s_len,
				const float *sig,
				ri_reg1_t* reg,
				ri_tbuf_t *b,
				const ri_mapopt_t *opt,
				const char *qname,
				double* mean_sum,
				double* std_dev_sum,
				uint32_t* n_events_sum,
				const uint32_t c_count)
{	
	uint32_t n_events = 0;

	#ifdef PROFILERH
	double signal_t = ri_realtime();
	#endif

	float* events = NULL;
	float *p_vals1 = NULL, *p_vals2 = NULL;
	uint32_t *p_pos1 = NULL, *p_pos2 = NULL;
	int8_t *p_typ1 = NULL, *p_typ2 = NULL;
	uint32_t p_n1 = 0, p_n2 = 0;
	int32_t q_pos_shift = 0;
	const ri_ext_events_entry_t *ext_ev = ri_lookup_ext_events(opt->ext_events, qname);
	const ri_ext_peaks_entry_t *ext_pk = ri_lookup_ext_peaks(opt->ext_peaks, qname);
	int use_persistence = (!ext_ev && !ext_pk && (ri->flag & RI_I_PERSISTENCE));

	if (ext_ev && reg->ext_chunked) {
		const ri_ext_peaks_entry_t *pos = ri_lookup_ext_peaks(opt->ext_events_pos, qname);
		uint32_t lo = 0, hi = ext_ev->n_events, a, z;
		while (lo < hi) { uint32_t m = (lo + hi) >> 1; if (pos->peaks[m] <= reg->ext_s_qs) lo = m + 1; else hi = m; }
		a = lo; hi = ext_ev->n_events;
		while (lo < hi) { uint32_t m = (lo + hi) >> 1; if (pos->peaks[m] <= reg->ext_s_qe) lo = m + 1; else hi = m; }
		z = lo;
		n_events = z - a;
		if (n_events > 0) {
			events = (float*)ri_kmalloc(b->km, n_events * sizeof(float));
			memcpy(events, ext_ev->events + a, n_events * sizeof(float));
		}
		if ((ri->flag & RI_I_PERSISTENCE) && events && n_events > 0) {
			p_vals1 = (float*)ri_kmalloc(b->km, (size_t)n_events * sizeof(float));
			p_pos1  = (uint32_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(uint32_t));
			p_typ1  = (int8_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(int8_t));
			p_n1 = ri_persistent_extrema(events, n_events, ri->pers_delta, p_pos1, p_vals1, p_typ1);
			if (ri->pers_delta2 > 0.0f) {
				p_vals2 = (float*)ri_kmalloc(b->km, (size_t)n_events * sizeof(float));
				p_pos2  = (uint32_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(uint32_t));
				p_typ2  = (int8_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(int8_t));
				p_n2 = ri_persistent_extrema(events, n_events, ri->pers_delta2, p_pos2, p_vals2, p_typ2);
			}
			ri_kfree(b->km, events); events = NULL;
			use_persistence = 1;
		}
	} else if (ext_ev) {
		/* External events: copy into km-allocated buffer, skip detect_events entirely */
		n_events = ext_ev->n_events;
		events = (float*)ri_kmalloc(b->km, n_events * sizeof(float));
		memcpy(events, ext_ev->events, n_events * sizeof(float));
		if ((ri->flag & RI_I_PERSISTENCE) && events && n_events > 0) {
			p_vals1 = (float*)ri_kmalloc(b->km, (size_t)n_events * sizeof(float));
			p_pos1  = (uint32_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(uint32_t));
			p_typ1  = (int8_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(int8_t));
			p_n1 = ri_persistent_extrema(events, n_events, ri->pers_delta, p_pos1, p_vals1, p_typ1);
			if (ri->pers_delta2 > 0.0f) {
				p_vals2 = (float*)ri_kmalloc(b->km, (size_t)n_events * sizeof(float));
				p_pos2  = (uint32_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(uint32_t));
				p_typ2  = (int8_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(int8_t));
				p_n2 = ri_persistent_extrema(events, n_events, ri->pers_delta2, p_pos2, p_vals2, p_typ2);
			}
			ri_kfree(b->km, events); events = NULL;
			use_persistence = 1;
		}
	} else if (ext_pk) {
		/* External peaks: normalize signal, remap indices, run gen_events.
		 * When skip_first_events > 0 (default 1 for --moves-file), trim the
		 * signal at peaks[N-1] so the first N events (e.g., adapter region)
		 * are excluded from normalization and event generation entirely. */
		const float *pk_sig = sig;
		uint32_t pk_s_len = s_len;
		const uint32_t *pk_peaks = ext_pk->peaks;
		uint32_t pk_n_peaks = ext_pk->n_peaks;
		uint32_t *adj_peaks = NULL;
		uint32_t skip_n = opt->skip_first_events;

		if (skip_n > 0 && skip_n <= pk_n_peaks) {
			/* The first skip_n peaks define skip_n events to discard.
			 * Trim signal at peaks[skip_n - 1] and adjust remaining peaks. */
			uint32_t trim_peak_idx = skip_n - 1;
			if (ext_pk->peaks[trim_peak_idx] > 0 && ext_pk->peaks[trim_peak_idx] < s_len) {
				uint32_t trim_offset = ext_pk->peaks[trim_peak_idx];
				pk_sig = sig + trim_offset;
				pk_s_len = s_len - trim_offset;
				pk_n_peaks = ext_pk->n_peaks - skip_n;
				if (pk_n_peaks > 0) {
					adj_peaks = (uint32_t*)ri_kmalloc(b->km, pk_n_peaks * sizeof(uint32_t));
					for (uint32_t i = 0; i < pk_n_peaks; i++)
						adj_peaks[i] = ext_pk->peaks[i + skip_n] - trim_offset;
					pk_peaks = adj_peaks;
				}
			}
		}

		events = detect_events_with_ext_peaks(b->km, pk_s_len, pk_sig,
			pk_peaks, pk_n_peaks,
			opt->min_segment_length, opt->max_segment_length,
			mean_sum, std_dev_sum, n_events_sum, &n_events, opt->norm_mode);

		if (adj_peaks) ri_kfree(b->km, adj_peaks);
		if ((ri->flag & RI_I_PERSISTENCE) && events && n_events > 0) {
			p_vals1 = (float*)ri_kmalloc(b->km, (size_t)n_events * sizeof(float));
			p_pos1  = (uint32_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(uint32_t));
			p_typ1  = (int8_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(int8_t));
			p_n1 = ri_persistent_extrema(events, n_events, ri->pers_delta, p_pos1, p_vals1, p_typ1);
			if (ri->pers_delta2 > 0.0f) {
				p_vals2 = (float*)ri_kmalloc(b->km, (size_t)n_events * sizeof(float));
				p_pos2  = (uint32_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(uint32_t));
				p_typ2  = (int8_t*)ri_kmalloc(b->km, (size_t)n_events * sizeof(int8_t));
				p_n2 = ri_persistent_extrema(events, n_events, ri->pers_delta2, p_pos2, p_vals2, p_typ2);
			}
			ri_kfree(b->km, events); events = NULL;
			use_persistence = 1;
		}
	} else if (use_persistence) {
		uint32_t ov_len = (opt->chunk_overlap > 0 && reg->tail_len > 0 && reg->tail_sig) ? reg->tail_len : 0;
		float spb = (opt->sample_per_base > 0.0f) ? opt->sample_per_base : 1.0f;
		float rho_ref = (ri->ref_ext_per_bp > 0.05f) ? ri->ref_ext_per_bp : 0.48f;
		float prev_spb = (reg->cum_extrema >= 8) ? ((float)reg->cum_samples / ((float)reg->cum_extrema / rho_ref)) : 0.0f;
		uint32_t non_stall_samples = s_len;
		int regime_reset = 0, is_stall_chunk = 0;
		int is_full = (opt->flag & RI_M_NO_ADAPTIVE) ? 1 : 0;
		float q_delta = (opt->q_pers_delta > 0.0f) ? opt->q_pers_delta : ri->pers_delta;
		float q_delta2 = (ri->pers_delta2 > 0.0f && opt->q_pers_delta > 0.0f && ri->pers_delta > 0.0f)
		               ? (opt->q_pers_delta * (ri->pers_delta2 / ri->pers_delta)) : ri->pers_delta2;
		int nm_arg = opt->norm_mode | ((opt->flag & RI_M_RAW_PLAT_VAL) ? 0x100 : 0);
		int want_tv_ev = (opt->rna_dtw_top_k > 0 && (ri->flag & RI_I_STORE_SIG) && ri->F && !(opt->flag & RI_M_ALL_CHAINS)) ? 1 : 0;
		float *tv_chunk = NULL;
		if (ov_len > 0 || opt->tv_speed_scale > 0.0f || nm_arg > 0 || want_tv_ev) {
			detect_events_persistence_ex(b->km, s_len, sig, reg->tail_sig, ov_len,
				opt->tv_lambda, opt->tv_speed_scale, opt->tv_pivot, prev_spb, rho_ref, q_delta, q_delta2,
				mean_sum, std_dev_sum, n_events_sum,
				&p_vals1, &p_pos1, &p_typ1, &p_n1,
				&p_vals2, &p_pos2, &p_typ2, &p_n2,
				nm_arg, is_full, &non_stall_samples, &regime_reset, &is_stall_chunk,
				want_tv_ev ? &tv_chunk : NULL);
			if (is_stall_chunk) {
				if (tv_chunk) ri_kfree(b->km, tv_chunk);
				reg->n_stall_chunks++;
				reg->tail_len = 0;
				return;
			}
			if (regime_reset) {
				reg->n_norm_resets++;
				ov_len = 0;
				reg->cum_samples = 0;
				reg->cum_extrema = 0;
			}
		} else {
			detect_events_persistence(b->km, s_len, sig, opt->tv_lambda, q_delta, ri->pers_delta2,
				mean_sum, std_dev_sum, n_events_sum,
				&p_vals1, &p_pos1, &p_typ1, &p_n1,
				&p_vals2, &p_pos2, &p_typ2, &p_n2);
		}
		uint32_t n_new_ext1 = p_n1;
		if (ov_len > 0 && p_n1 > 0) {
			uint32_t first_new = 0;
			while (first_new < p_n1 && p_pos1[first_new] < ov_len) ++first_new;
			n_new_ext1 = p_n1 - first_new;
			uint32_t keep_bridge = (uint32_t)(ri->e > 1 ? ri->e - 1 : 0);
			uint32_t first_keep = (first_new > keep_bridge) ? (first_new - keep_bridge) : 0;
			if (first_keep > 0) {
				p_n1 -= first_keep;
				memmove(p_vals1, p_vals1 + first_keep, (size_t)p_n1 * sizeof(float));
				memmove(p_pos1,  p_pos1  + first_keep, (size_t)p_n1 * sizeof(uint32_t));
				memmove(p_typ1,  p_typ1  + first_keep, (size_t)p_n1 * sizeof(int8_t));
			}
			if (p_n2 > 0) {
				uint32_t fn2 = 0;
				while (fn2 < p_n2 && p_pos2[fn2] < ov_len) ++fn2;
				uint32_t fk2 = (fn2 > keep_bridge) ? (fn2 - keep_bridge) : 0;
				if (fk2 > 0) {
					p_n2 -= fk2;
					memmove(p_vals2, p_vals2 + fk2, (size_t)p_n2 * sizeof(float));
					memmove(p_pos2,  p_pos2  + fk2, (size_t)p_n2 * sizeof(uint32_t));
					memmove(p_typ2,  p_typ2  + fk2, (size_t)p_n2 * sizeof(int8_t));
				}
			}
		}
		if (opt->chunk_overlap > 0 && !(opt->flag & RI_M_NO_ADAPTIVE)) {
			uint32_t save_n = opt->chunk_overlap;
			uint32_t need_ext = (uint32_t)(ri->e + 2);
			if (p_n1 >= need_ext) {
				uint32_t p_raw = p_pos1[p_n1 - need_ext];
				if (p_raw >= ov_len) {
					uint32_t in_sig = p_raw - ov_len;
					if (in_sig > 12) in_sig -= 12; else in_sig = 0;
					uint32_t dyn_n = s_len - in_sig;
					if (dyn_n > save_n) save_n = dyn_n;
				} else if (s_len > save_n) {
					save_n = s_len;
				}
			}
			if (save_n > 1024) save_n = 1024;
			if (save_n > s_len) save_n = s_len;
			if (save_n > reg->tail_cap) {
				float *ns = (float*)realloc(reg->tail_sig, (size_t)save_n * sizeof(float));
				if (ns) { reg->tail_sig = ns; reg->tail_cap = save_n; }
			}
			if (reg->tail_sig && save_n > 0 && save_n <= reg->tail_cap) {
				memcpy(reg->tail_sig, sig + (s_len - save_n), (size_t)save_n * sizeof(float));
				reg->tail_len = save_n;
			}
		}
		uint32_t n_chunk_bp = 1;
		if (opt->speed_inv < 0.0f) {
			float rho = (opt->speed_inv <= -0.99f && ri->ref_ext_per_bp > 0.05f) ? ri->ref_ext_per_bp : -opt->speed_inv;
			float inv_rho = 1.0f / rho;
			for (uint32_t pi = 0; pi < p_n1; ++pi) p_pos1[pi] = (uint32_t)((float)pi * inv_rho + 0.5f);
			float spb_est = (n_new_ext1 >= 4) ? ((float)s_len / ((float)n_new_ext1 * inv_rho)) : spb;
			float spb_hi_neg = (opt->rna_spb_max > 5.0f) ? opt->rna_spb_max : 40.0f;
			if (spb_est < 5.0f) spb_est = 5.0f;
			if (spb_est > spb_hi_neg) spb_est = spb_hi_neg;
			for (uint32_t pi = 0; pi < p_n2; ++pi) p_pos2[pi] = (uint32_t)((float)p_pos2[pi] / spb_est + 0.5f);
			n_chunk_bp = (n_new_ext1 >= 4) ? (uint32_t)((float)n_new_ext1 * inv_rho + 0.5f) : (uint32_t)((float)s_len / spb + 0.5f);
			if (ov_len > 0 && p_n1 > n_new_ext1) q_pos_shift = -(int32_t)((float)(p_n1 - n_new_ext1) * inv_rho + 0.5f);
		} else if (opt->speed_inv > 0.0f) {
			uint32_t eff_s_len = (opt->norm_mode > 0) ? non_stall_samples : s_len;
			if (eff_s_len > 0) {
				reg->cum_samples += (uint64_t)eff_s_len;
				reg->cum_extrema += (uint64_t)n_new_ext1;
			}
			float rho = (opt->speed_inv >= 0.99f && ri->ref_ext_per_bp > 0.05f) ? ri->ref_ext_per_bp : opt->speed_inv;
			float prior_bp = 20.0f;
			float spb_est = ((float)reg->cum_samples + prior_bp * spb) / ((float)reg->cum_extrema / rho + prior_bp);
			float spb_hi_pos = (opt->rna_spb_max > 5.0f) ? opt->rna_spb_max : 40.0f;
			if (spb_est < 5.0f) spb_est = 5.0f;
			if (spb_est > spb_hi_pos) spb_est = spb_hi_pos;
			for (uint32_t pi = 0; pi < p_n1; ++pi) p_pos1[pi] = (uint32_t)((float)p_pos1[pi] / spb_est + 0.5f);
			for (uint32_t pi = 0; pi < p_n2; ++pi) p_pos2[pi] = (uint32_t)((float)p_pos2[pi] / spb_est + 0.5f);
			n_chunk_bp = (uint32_t)((float)eff_s_len / spb_est + 0.5f);
			if (ov_len > 0) q_pos_shift = -(int32_t)((float)ov_len / spb_est + 0.5f);
		} else {
			for (uint32_t pi = 0; pi < p_n1; ++pi) p_pos1[pi] = (uint32_t)((float)p_pos1[pi] / spb + 0.5f);
			for (uint32_t pi = 0; pi < p_n2; ++pi) p_pos2[pi] = (uint32_t)((float)p_pos2[pi] / spb + 0.5f);
			n_chunk_bp = (uint32_t)((float)s_len / spb + 0.5f);
			if (ov_len > 0) q_pos_shift = -(int32_t)((float)ov_len / spb + 0.5f);
		}
		if (n_chunk_bp == 0) n_chunk_bp = 1;
		n_events = n_chunk_bp;
		if (tv_chunk) {
			reg->events = (float*)ri_krealloc(b->km, reg->events, (size_t)(reg->offset + n_events) * sizeof(float));
			for (uint32_t bi = 0; bi < n_events; ++bi) {
				uint32_t s0 = (uint32_t)((uint64_t)bi * s_len / n_events);
				uint32_t s1 = (uint32_t)((uint64_t)(bi + 1) * s_len / n_events);
				if (s1 <= s0) s1 = (s0 < s_len) ? (s0 + 1) : s_len;
				double acc = 0.0;
				for (uint32_t si = s0; si < s1; ++si) acc += tv_chunk[si];
				reg->events[reg->offset + bi] = (float)(acc / (double)(s1 - s0));
			}
			ri_kfree(b->km, tv_chunk);
			tv_chunk = NULL;
		}
		if ((opt->flag & RI_M_VERIFY_EXT_DP) && (ri->flag & RI_I_STORE_EXT) && p_n1 > 0 && n_new_ext1 > 0) {
			uint32_t idx_new = (p_n1 > n_new_ext1) ? (p_n1 - n_new_ext1) : 0;
			uint32_t add_n = p_n1 - idx_new;
			if (reg->n_q_ext + add_n > reg->m_q_ext) {
				uint32_t nm = reg->m_q_ext ? reg->m_q_ext : 256;
				while (nm < reg->n_q_ext + add_n) nm *= 2;
				reg->q_ext = (ri_ref_ext_t*)realloc(reg->q_ext, (size_t)nm * sizeof(ri_ref_ext_t));
				reg->m_q_ext = nm;
			}
			for (uint32_t k = idx_new; k < p_n1; ++k) {
				int32_t gp = (int32_t)reg->offset + (int32_t)p_pos1[k] + q_pos_shift;
				if (gp < 0) gp = 0;
				reg->q_ext[reg->n_q_ext].val = p_vals1[k];
				reg->q_ext[reg->n_q_ext].pos_type = ((uint32_t)gp & 0x3FFFFFFFu) | (p_typ1[k] > 0 ? 0x80000000u : 0u);
				reg->n_q_ext++;
			}
		}
	} else {
		/* Legacy t-test event detection.
		 * For non-ext_pk paths, skip_first_events is applied after generation. */
		events = detect_events(b->km, s_len, sig,
			opt->window_length1, opt->window_length2, opt->threshold1, opt->threshold2, opt->peak_height,
			opt->min_segment_length, opt->max_segment_length, mean_sum, std_dev_sum, n_events_sum, &n_events);
		if (events && opt->skip_first_events > 0 && opt->skip_first_events < n_events) {
			uint32_t skip_n = opt->skip_first_events;
			n_events -= skip_n;
			memmove(events, events + skip_n, n_events * sizeof(float));
		}
	}

	#ifdef PROFILERH
	ri_signaltime += ri_realtime() - signal_t;
	#endif

	if (use_persistence && (ri->flag & RI_I_RNA) && (opt->flag & RI_M_RNA_EARLY_ER) && (opt->rna_min_spb > 0.0f || opt->rna_spb_max > 0.0f) && !(opt->flag & RI_M_ALL_CHAINS)) {
		float er_chk = (reg->offset + n_events > 0) ? ((float)reg->proc_samples / (float)(reg->offset + n_events)) : 0.0f;
		float er_cut = (opt->flag & RI_M_NO_ADAPTIVE) ? opt->rna_min_spb
		             : ((reg->n_chunks_proc <= 1) ? (opt->rna_min_spb - 4.0f) : (opt->rna_min_spb - 1.5f));
		float er_max_cut = (opt->flag & RI_M_NO_ADAPTIVE) ? opt->rna_spb_max
		                 : ((reg->n_chunks_proc <= 1) ? (opt->rna_spb_max + 20.0f) : (opt->rna_spb_max + 10.0f));
		int fail_lo = (opt->rna_min_spb > 0.0f && er_chk < er_cut);
		int fail_hi = (opt->rna_spb_max > 0.0f && er_chk > er_max_cut);
		if (fail_lo || fail_hi) {
			reg->offset += n_events;
			reg->early_abort = 1;
			if (p_vals1) ri_kfree(b->km, p_vals1);
			if (p_pos1)  ri_kfree(b->km, p_pos1);
			if (p_typ1)  ri_kfree(b->km, p_typ1);
			if (p_vals2) ri_kfree(b->km, p_vals2);
			if (p_pos2)  ri_kfree(b->km, p_pos2);
			if (p_typ2)  ri_kfree(b->km, p_typ2);
			return;
		}
	}

	if (use_persistence) {
		uint32_t min_p_need = ((ri->flag & RI_I_HASHMODE) && ri->hash_mode == 3) ? (uint32_t)(ri->e + 1) : (uint32_t)ri->e;
		if ((p_n1 < min_p_need && p_n2 < min_p_need) || (reg->offset == 0 && n_events < opt->min_events)) {
			if (p_vals1) ri_kfree(b->km, p_vals1);
			if (p_pos1) ri_kfree(b->km, p_pos1);
			if (p_typ1) ri_kfree(b->km, p_typ1);
			if (p_vals2) ri_kfree(b->km, p_vals2);
			if (p_pos2) ri_kfree(b->km, p_pos2);
			if (p_typ2) ri_kfree(b->km, p_typ2);
			reg->offset += n_events;
			return;
		}
	} else if (n_events < opt->min_events) {
		if(events){ri_kfree(b->km, events); events = NULL;}
		return;
	}

	//Copy events to the end of reg->events with ri_krealloc
	if((opt->flag&RI_M_DTW_EVALUATE_CHAINS) && events){
		reg->events = (float*)ri_krealloc(b->km, reg->events, (reg->offset+n_events) * sizeof(float));
		memcpy(reg->events + reg->offset, events, n_events * sizeof(float));
	}

	#ifdef PROFILERH
	double sketch_t = ri_realtime();
	#endif

	/* Debug: event count before sketching */
	uint32_t n_events_before_sketch = use_persistence ? p_n1 : n_events;

	//Sketching
	mm128_v riv = {0,0,0};
	if (use_persistence) {
		int has_scale2 = (ri->pers_delta2 > 0.0f) ? 1 : 0;
		int w_q = opt->q_no_min ? 0 : ri->w;
		if (ri->flag & RI_I_HASHMODE) {
			ri_sketch_extrema_ex(b->km, p_vals1, p_pos1, p_typ1, 0, 0, p_n1,
			                     ri->diff, w_q, ri->e, ri->q, ri->n_buckets, ri->k,
			                     ri->fine_min, ri->fine_max, ri->fine_range,
			                     has_scale2, 0, ri->hash_mode, ri->tc_quant, 0,
			                     opt->probe_budget, opt->probe_margin, NULL, &riv);
			if (has_scale2) {
				ri_sketch_extrema_ex(b->km, p_vals2, p_pos2, p_typ2, 0, 0, p_n2,
				                     ri->diff, w_q, ri->e, ri->q, ri->n_buckets, ri->k,
				                     ri->fine_min, ri->fine_max, ri->fine_range,
				                     1, 1, ri->hash_mode, ri->tc_quant, 0,
				                     opt->probe_budget, opt->probe_margin, NULL, &riv);
			}
		} else {
			if (p_n1 >= (uint32_t)ri->e)
				ri_sketch_extrema(b->km, p_vals1, p_pos1, p_typ1, 0, 0, p_n1,
				                  ri->diff, w_q, ri->e, ri->q, ri->n_buckets, ri->k,
				                  ri->fine_min, ri->fine_max, ri->fine_range,
				                  has_scale2, 0, opt->probe_budget, opt->probe_margin, &riv);
			if (has_scale2 && p_n2 >= (uint32_t)ri->e) {
				ri_sketch_extrema(b->km, p_vals2, p_pos2, p_typ2, 0, 0, p_n2,
				                  ri->diff, w_q, ri->e, ri->q, ri->n_buckets, ri->k,
				                  ri->fine_min, ri->fine_max, ri->fine_range,
				                  1, 1, opt->probe_budget, opt->probe_margin, &riv);
			}
		}
		if (p_vals1) ri_kfree(b->km, p_vals1);
		if (p_pos1) ri_kfree(b->km, p_pos1);
		if (p_typ1) ri_kfree(b->km, p_typ1);
		if (p_vals2) ri_kfree(b->km, p_vals2);
		if (p_pos2) ri_kfree(b->km, p_pos2);
		if (p_typ2) ri_kfree(b->km, p_typ2);
	} else if (opt->probe_budget > 0) {
		ri_sketch_mp(b->km, events, 0, 0, n_events, ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k, ri->fine_min, ri->fine_max, ri->fine_range, opt->probe_budget, opt->probe_margin, &riv);
	} else {
		ri_sketch(b->km, events, 0, 0, n_events, ri->diff, ri->w, ri->e, ri->n, ri->q, ri->n_buckets, ri->k, ri->fine_min, ri->fine_max, ri->fine_range, &riv, 0);
	}

	// if(ri->flag&RI_I_REV_QUERY){
	// 	uint32_t span = ri->k+ri->e-1;
	// 	mm128_v riv_rev = {0,0,0};
	// 	mm128_t rev_anchor = {0,0};
	// 	short ext = 0;
	// 	ri_sketch_rev(b->km, events, 0, 1, n_events, ri->diff, ri->w, ri->e+ext, ri->n, ri->q, ri->k, ri->fine_min, ri->fine_max, ri->fine_range, &riv_rev, 0);

	// 	// rh_kv_resize(mm128_t, b->km, riv, riv.n + riv_rev.n);
	// 	rh_kv_resize(mm128_t, b->km, riv, riv_rev.n);

	// 	// fprintf(stderr, "n_events: %u rev.n: %u ", n_events, riv_rev.n);

	// 	for(int i = 0; i < riv_rev.n; ++i){
	// 		const uint64_t *cr;
	// 		mm128_t *p = &(riv_rev.a[i]);
			
	// 		int t;
	// 		cr = ri_idx_rev_get(ri, p->x, &t);
			
	// 		if (t == 0 || t > opt->rev_col_limit) continue;
	// 		for(int k = 0; k < t; ++k){
	// 			// fprintf(stderr, "cr: %lu k: %d, ", (cr[k]), k);
	// 			rev_anchor.y = p->y;
	// 			rev_anchor.x = ((cr[k])<<RI_HASH_SHIFT) | span;
	// 			rh_kv_push(mm128_t, b->km, riv, rev_anchor);
	// 		}
	// 	}
	// 	// fprintf(stderr, "\n");

	// 	if(riv_rev.a){ri_kfree(b->km, riv_rev.a); riv_rev.a = NULL; riv_rev.n = riv_rev.m = 0;}
	// }

	if(events){ri_kfree(b->km, events); events = NULL;}
	// if (opt->q_occ_frac > 0.0f) ri_seed_mz_flt(b->km, &riv, opt->mid_occ, opt->q_occ_frac);

	#ifdef PROFILERH
	ri_sketchtime += ri_realtime() - sketch_t;
	#endif

	#ifdef PROFILERH
	double seed_t = ri_realtime();
	#endif

	// int n_seed_m, n_seed_mini;
	int rep_len;
	int64_t n_seed_pos;
	// ri_seed_t *seed_matches;
	mm128_t *seed_hits;
	uint64_t *u;
	uint32_t hash;
	// uint64_t *seed_mini;

	//Seeding
	seed_hits = collect_seed_hits(b->km, (opt->flag&RI_M_ALL_CHAINS)?1:0, opt->mid_occ, opt->max_max_occ, opt->occ_dist, ri, qname, reg, &riv, n_events, &n_seed_pos, &rep_len, (ri->flag & RI_I_PERSISTENCE) || opt->probe_budget > 0, q_pos_shift, opt->anchor_budget, opt->probe_occ_div, opt->idf_weight, opt->min_num_anchors);
	uint32_t n_seeds_generated = (uint32_t)riv.n; /* save before free for debug output */
	if(riv.a){ri_kfree(b->km, riv.a); riv.a = NULL; riv.n = riv.m = 0;}
	// ri_kfree(b->km, seed_mini);

	#ifdef PROFILERH
	ri_seedtime += ri_realtime() - seed_t;
	#endif

	#ifdef PROFILERH
	double chain_t = ri_realtime();
	#endif

	//Chaining (DP or RMQ)
	int max_gap = (opt->max_target_gap_length > opt->max_query_gap_length)?opt->max_target_gap_length:opt->max_query_gap_length;
	float chn_pen_gap = opt->chain_gap_scale * 0.01 * (ri->e + ri->k - 1), chn_pen_skip = opt->chain_skip_scale * 0.01 * (ri->e + ri->k - 1);
	mm128_t **prev_anc_ptr = ((opt->flag & RI_M_NO_ADAPTIVE) && !(opt->bw_long > opt->bw)) ? NULL : &(reg->prev_anchors);
	if(!(opt->flag & RI_M_RMQ)){
		#ifdef PROFILERH
		double profile_chain_sort = 0.0;
		seed_hits = mg_lchain_dp(opt->max_target_gap_length, opt->max_query_gap_length, opt->bw, opt->max_num_skips, 
								opt->max_chain_iter, opt->min_num_anchors, opt->min_chaining_score, chn_pen_gap,
								chn_pen_skip, &n_seed_pos, seed_hits, prev_anc_ptr, &(reg->n_cregs), &u, b->km, &profile_chain_sort);
		ri_chainsorttime += profile_chain_sort;
		#else
		seed_hits = mg_lchain_dp(opt->max_target_gap_length, opt->max_query_gap_length, opt->bw, opt->max_num_skips,
								opt->max_chain_iter, opt->min_num_anchors, opt->min_chaining_score, chn_pen_gap,
								chn_pen_skip, &n_seed_pos, seed_hits, prev_anc_ptr, &(reg->n_cregs), &u, b->km, NULL);
		#endif
	}else
		seed_hits = mg_lchain_rmq(max_gap, opt->rmq_inner_dist, opt->bw, opt->max_num_skips, opt->rmq_size_cap,
							 	  opt->min_num_anchors, opt->min_chaining_score, chn_pen_gap, chn_pen_skip, &n_seed_pos,
								  seed_hits, &(reg->prev_anchors), &(reg->n_cregs), &u, b->km);

	if(opt->bw_long > opt->bw){
		seed_hits = mg_lchain_rmq(max_gap, opt->rmq_inner_dist, opt->bw_long, opt->max_num_skips, opt->rmq_size_cap,
							 	  opt->min_num_anchors, opt->min_chaining_score, chn_pen_gap, chn_pen_skip, &n_seed_pos,
								  seed_hits, &(reg->prev_anchors), &(reg->n_cregs), &u, b->km);
	}

	reg->n_prev_anchors = 0;
	if(prev_anc_ptr && n_seed_pos>0) reg->n_prev_anchors = n_seed_pos;
	else if(reg->prev_anchors){ri_kfree(b->km, reg->prev_anchors); reg->prev_anchors = NULL;}

	hash = 0;
	hash ^= __ac_Wang_hash(reg->offset+n_events) + __ac_Wang_hash(11);
	hash  = __ac_Wang_hash(hash);

	//Find primary chains
	reg->creg = mm_gen_regs(b->km, hash, reg->offset+n_events, reg->n_cregs, u, seed_hits);
	if (rep_len < 0) rep_len = 0;
	typedef struct { int n_rec; uint32_t rid[6]; int32_t as[6], cnt[6], rs[6], re[6], qs[6], qe[6]; } rna_grec_t;
	rna_grec_t gene_recs[128];
	int has_gene_recs = 0;
	int use_tiled = (opt->flag & RI_M_RNA_TILED_VERIFY) ? 1 : 0;
	if ((opt->flag & RI_M_RNA_GENE_COLLAPSE) && !(opt->flag & RI_M_ALL_CHAINS) && reg->n_cregs > 0) {
		/* Collapse same-gene isoform chains BEFORE mm_set_parent_ex; optionally merge non-overlapping
		 * same-gene chains and retain distinct anchored records per gene for verification. */
		int max_kept = use_tiled ? 128 : ((opt->flag & (RI_M_RNA_DUMP_CHAINS | RI_M_VERIFY_EXT_DP)) ? 64 : 32);
		int max_rec = use_tiled ? 6 : 4;
		int kept = 0, any_merged = 0;
		has_gene_recs = 1;
		for (int ci = 0; ci < reg->n_cregs; ++ci) {
			const char *g1; size_t l1;
			const char *nm1 = ri->seq[reg->creg[ci].rid].name;
			const char *p1 = strchr(nm1, '|');
			if (!p1) { g1 = nm1; l1 = strlen(nm1); }
			else { const char *p2 = strchr(p1 + 1, '|'); g1 = p1 + 1; l1 = p2 ? (size_t)(p2 - (p1 + 1)) : strlen(p1 + 1); }
			int hit_j = -1;
			for (int kj = 0; kj < kept; ++kj) {
				const char *g2; size_t l2;
				const char *nm2 = ri->seq[reg->creg[kj].rid].name;
				const char *q1 = strchr(nm2, '|');
				if (!q1) { g2 = nm2; l2 = strlen(nm2); }
				else { const char *q2 = strchr(q1 + 1, '|'); g2 = q1 + 1; l2 = q2 ? (size_t)(q2 - (q1 + 1)) : strlen(q1 + 1); }
				if (l1 == l2 && memcmp(g1, g2, l1) == 0) { hit_j = kj; break; }
			}
			if (hit_j < 0) {
				if (kept < max_kept) {
					if (kept != ci) reg->creg[kept] = reg->creg[ci];
					gene_recs[kept].n_rec = 1;
					gene_recs[kept].rid[0] = (uint32_t)reg->creg[ci].rid;
					gene_recs[kept].as[0]  = reg->creg[ci].as;
					gene_recs[kept].cnt[0] = reg->creg[ci].cnt;
					gene_recs[kept].rs[0]  = reg->creg[ci].rs;
					gene_recs[kept].re[0]  = reg->creg[ci].re;
					gene_recs[kept].qs[0]  = reg->creg[ci].qs;
					gene_recs[kept].qe[0]  = reg->creg[ci].qe;
					++kept;
				}
			} else if (opt->flag & RI_M_RNA_MERGE_CHAINS) {
				rna_grec_t *gr = &gene_recs[hit_j];
				uint32_t cur_rid = (uint32_t)reg->creg[ci].rid;
				int32_t qs1 = reg->creg[hit_j].qs, qe1 = reg->creg[hit_j].qe;
				int32_t qs2 = reg->creg[ci].qs,    qe2 = reg->creg[ci].qe;
				int32_t ov = ((qe1 < qe2 ? qe1 : qe2) - (qs1 > qs2 ? qs1 : qs2));
				int32_t lmin = ((qe1 - qs1) < (qe2 - qs2)) ? (qe1 - qs1) : (qe2 - qs2);
				int non_ov = (ov < 50 && (lmin <= 0 || ov * 4 < lmin));
				int seen_r = 0;
				for (int rk = 0; rk < gr->n_rec; ++rk) {
					if (gr->rid[rk] == cur_rid) {
						if (!use_tiled) { seen_r = 1; break; }
						/* In tiled mode, allow multiple non-overlapping chain pieces on same rid (e.g. exon skip) */
						int32_t rov = ((gr->qe[rk] < qe2 ? gr->qe[rk] : qe2) - (gr->qs[rk] > qs2 ? gr->qs[rk] : qs2));
						if (rov >= 50) { seen_r = 1; break; }
					}
				}
				if (!seen_r && gr->n_rec < max_rec) {
					int idx_r = gr->n_rec++;
					gr->rid[idx_r] = cur_rid;
					gr->as[idx_r]  = reg->creg[ci].as;
					gr->cnt[idx_r] = reg->creg[ci].cnt;
					gr->rs[idx_r]  = reg->creg[ci].rs;
					gr->re[idx_r]  = reg->creg[ci].re;
					gr->qs[idx_r]  = qs2;
					gr->qe[idx_r]  = qe2;
				}
				int allow_merge = non_ov;
				if (use_tiled && allow_merge) {
					/* Guard against giant-gene random noise accumulation:
					 * require meaningful chain score >= 32, and if same rid require collinearity within 2.5kb */
					if (reg->creg[ci].score < 32) {
						allow_merge = 0;
					} else if (cur_rid == (uint32_t)reg->creg[hit_j].rid) {
						int32_t rs1 = reg->creg[hit_j].rs, re1 = reg->creg[hit_j].re;
						int32_t rs2 = reg->creg[ci].rs,    re2 = reg->creg[ci].re;
						int col_fwd = (qs2 >= qe1 - 50 && rs2 >= re1 - 50 && abs((rs2 - re1) - (qs2 - qe1)) < 2500);
						int col_bwd = (qe2 <= qs1 + 50 && re2 <= rs1 + 50 && abs((rs1 - re2) - (qs1 - qe2)) < 2500);
						if (!col_fwd && !col_bwd) allow_merge = 0;
					}
				}
				if (allow_merge) {
					reg->creg[hit_j].score += reg->creg[ci].score;
					reg->creg[hit_j].cnt   += reg->creg[ci].cnt;
					if (qs2 < reg->creg[hit_j].qs) reg->creg[hit_j].qs = qs2;
					if (qe2 > reg->creg[hit_j].qe) reg->creg[hit_j].qe = qe2;
					any_merged = 1;
				}
			}
		}
		reg->n_cregs = kept;
		if (any_merged && kept > 1) {
			for (int a = 1; a < kept; ++a) {
				mm_reg1_t key_c = reg->creg[a];
				rna_grec_t key_g = gene_recs[a];
				int b_i = a - 1;
				while (b_i >= 0 && reg->creg[b_i].score < key_c.score) {
					reg->creg[b_i + 1] = reg->creg[b_i];
					gene_recs[b_i + 1] = gene_recs[b_i];
					--b_i;
				}
				reg->creg[b_i + 1] = key_c;
				gene_recs[b_i + 1] = key_g;
			}
		}
	}
	if ((opt->flag & RI_M_RNA_DUMP_CHAINS) && qname) {
		int max_d = reg->n_cregs < 50 ? reg->n_cregs : 50;
		flockfile(stderr);
		fprintf(stderr, "RNACHAINS\t%s\t%d\t%u\t%llu", qname, reg->n_cregs, reg->offset + n_events, (unsigned long long)reg->proc_samples);
		for (int di = 0; di < max_d; ++di) {
			const char *nm = ri->seq[reg->creg[di].rid].name;
			const char *p1 = strchr(nm, '|');
			const char *gid = p1 ? (p1 + 1) : nm;
			const char *p2 = p1 ? strchr(gid, '|') : NULL;
			int gl = p2 ? (int)(p2 - gid) : (int)strlen(gid);
			int tl = p1 ? (int)(p1 - nm) : (int)strlen(nm); fprintf(stderr, "%c%.*s:%.*s:%d:%d:%d-%d:%d-%d", di == 0 ? '\t' : ',', tl, nm, gl, gid, reg->creg[di].score, reg->creg[di].cnt, reg->creg[di].rs, reg->creg[di].re, reg->creg[di].qs, reg->creg[di].qe);
		}
		fputc('\n', stderr);
		funlockfile(stderr);
	}
	mm_set_parent_ex(b->km, opt->mask_level, opt->mask_len, reg->n_cregs, reg->creg, opt->flag&RI_M_HARD_MLEVEL, opt->alt_drop, opt->bw);
	int dp_accepted = 0;
	int dp_rejected = 0;
	reg->verified_or_highmq = 0;
	reg->grp_accepted = 0;
	reg->accept_path = 0;
	if (reg->tied_genes) { free(reg->tied_genes); reg->tied_genes = NULL; reg->has_tied_creg = 0; }
	if ((opt->flag & RI_M_VERIFY_EXT_DP) && (ri->flag & RI_I_STORE_EXT) && !(opt->flag & RI_M_ALL_CHAINS) && reg->n_cregs > 0) {
		float er_now = (reg->offset + n_events > 0) ? ((float)reg->proc_samples / (float)(reg->offset + n_events)) : 0.0f;
		int pass_er_now = ((opt->rna_min_spb <= 0.0f) || (er_now >= opt->rna_min_spb)) &&
		                  ((opt->rna_spb_max <= 0.0f) || (er_now <= opt->rna_spb_max));
		if (pass_er_now) {
			mm_set_mapq(b->km, reg->n_cregs, reg->creg, opt->min_chaining_score, rep_len, 0);
			int is_er_border = (opt->rna_border_spb > 0.0f && er_now < opt->rna_border_spb);
			int need_dp = (reg->creg[0].mapq < opt->verify_skip_mq);
			if (!need_dp && is_er_border && reg->creg[0].mapq < 45) need_dp = 1;
			if (!need_dp && !(opt->flag & RI_M_NO_ADAPTIVE) && reg->n_chunks_proc <= 1 && (reg->creg[0].mapq < 60 || reg->creg[0].score < 120))
				need_dp = 1;
			if (!need_dp && opt->rna_min_chain_ext > 0 && reg->n_q_ext < (uint32_t)opt->rna_min_chain_ext)
				need_dp = 1;
			if (!need_dp) {
				reg->verified_or_highmq = 1;
				reg->accept_path = 1;
			} else if (reg->n_q_ext < ((opt->flag & RI_M_RNA_SHORT_VERIFY) ? 24u : 40u)) {
				if (opt->flag & RI_M_RNA_STRICT_VERIFY) {
					dp_rejected = 1;
				} else {
					reg->verified_or_highmq = 1;
				}
			} else {
				int max_c = use_tiled ? 128 : 64;
				int n_cand = (reg->n_cregs < opt->verify_top_k) ? reg->n_cregs : opt->verify_top_k;
				if (n_cand > max_c) n_cand = max_c;
				float cand_sc[128];
				float v1 = -1.0f, v2 = 0.0f;
				int best_i = -1;
				int nq_tot = (int)reg->n_q_ext;
				const int half_w = 220; /* <=440 extrema (~1.3 kb) for legacy single-window mode */
				int n_tiles = 1, tile_s[8], tile_e[8];
				if (use_tiled) {
					if (nq_tot <= 520) {
						n_tiles = 1; tile_s[0] = 0; tile_e[0] = nq_tot;
					} else {
						int tw = 400;
						n_tiles = (nq_tot + tw - 1) / tw;
						if (n_tiles > 8) n_tiles = 8;
						if (nq_tot <= n_tiles * tw) {
							for (int ti = 0; ti < n_tiles; ++ti) {
								tile_s[ti] = ti * tw;
								tile_e[ti] = (tile_s[ti] + tw < nq_tot) ? (tile_s[ti] + tw) : nq_tot;
							}
						} else {
							/* Evenly sample 8 disjoint 400-extrema windows across very long (>10 kb) reads */
							for (int ti = 0; ti < n_tiles; ++ti) {
								int ts = (int)((int64_t)ti * (nq_tot - tw) / (n_tiles - 1));
								tile_s[ti] = ts;
								tile_e[ti] = ts + tw;
							}
						}
					}
				}
				for (int ci = 0; ci < n_cand; ++ci) {
					int n_r = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].n_rec : 1;
					float best_sc_g = -1.0f;
					if (!use_tiled) {
						for (int rk = 0; rk < n_r; ++rk) {
							uint32_t rid = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].rid[rk] : (uint32_t)reg->creg[ci].rid;
							int32_t c_qs = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].qs[rk]  : reg->creg[ci].qs;
							int32_t c_qe = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].qe[rk]  : reg->creg[ci].qe;
							int32_t c_rs = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].rs[rk]  : reg->creg[ci].rs;
							int32_t c_re = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].re[rk]  : reg->creg[ci].re;
							uint64_t r0 = ri->ref_ext_off[rid], r1 = ri->ref_ext_off[rid + 1];
							int nr = (int)(r1 - r0);
							if (nr <= 0) continue;
							uint32_t qmid = (uint32_t)((c_qs + c_qe) / 2);
							uint32_t rmid = (uint32_t)((c_rs + c_re) / 2);
							int qi_m = ri_ext_bsearch(reg->q_ext, nq_tot, qmid);
							int ri_m = ri_ext_bsearch(ri->ref_ext + r0, nr, rmid);
							int qs_i = (qi_m > half_w) ? (qi_m - half_w) : 0;
							int qe_i = (qi_m + half_w < nq_tot) ? (qi_m + half_w) : nq_tot;
							int nq_sub = qe_i - qs_i;
							float sc = ri_banded_ext_sw(reg->q_ext + qs_i, nq_sub, ri->ref_ext + r0, nr, ri_m - (qi_m - qs_i), opt->verify_band, opt->verify_gap_pen, opt->verify_pair_gap, opt->verify_scale_inv, (opt->flag & RI_M_RNA_VERIFY_ZNORM) ? 1 : 0);
							if (sc > best_sc_g) best_sc_g = sc;
						}
					} else {
						float tile_best[8] = {0,0,0,0,0,0,0,0};
						for (int rk = 0; rk < n_r; ++rk) {
							uint32_t rid = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].rid[rk] : (uint32_t)reg->creg[ci].rid;
							int32_t c_as = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].as[rk]  : reg->creg[ci].as;
							int32_t c_cnt= (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].cnt[rk] : reg->creg[ci].cnt;
							uint64_t r0 = ri->ref_ext_off[rid], r1 = ri->ref_ext_off[rid + 1];
							int nr = (int)(r1 - r0);
							if (nr <= 0 || c_cnt <= 0 || !seed_hits) continue;
							/* Map chain anchors to query extrema indices once */
							int32_t aq0 = (int32_t)seed_hits[c_as].y;
							int32_t aq1 = (int32_t)seed_hits[c_as + c_cnt - 1].y;
							int qi_lo = ri_ext_bsearch(reg->q_ext, nq_tot, (uint32_t)(aq0 < aq1 ? aq0 : aq1));
							int qi_hi = ri_ext_bsearch(reg->q_ext, nq_tot, (uint32_t)(aq0 > aq1 ? aq0 : aq1));
							for (int ti = 0; ti < n_tiles; ++ti) {
								int ts = tile_s[ti], te = tile_e[ti];
								if (n_tiles > 1 && (qi_hi < ts - 140 || qi_lo > te + 140)) continue;
								uint32_t tmid_q = reg->q_ext[(ts + te) / 2].pos_type & 0x3FFFFFFFu;
								/* Find actual chain anchor closest to tile midpoint, plus endpoints in tile */
								int best_k = c_as + c_cnt / 2;
								int64_t best_d = (1LL << 60);
								int first_k = -1, last_k = -1;
								uint32_t t_qmin = reg->q_ext[ts].pos_type & 0x3FFFFFFFu;
								uint32_t t_qmax = reg->q_ext[te - 1].pos_type & 0x3FFFFFFFu;
								for (int ak = c_as; ak < c_as + c_cnt; ++ak) {
									uint32_t aq = (uint32_t)seed_hits[ak].y;
									int64_t d = (aq >= tmid_q) ? (int64_t)(aq - tmid_q) : (int64_t)(tmid_q - aq);
									if (d < best_d) { best_d = d; best_k = ak; }
									if (aq >= t_qmin && aq <= t_qmax) {
										if (first_k < 0) first_k = ak;
										last_k = ak;
									}
								}
								/* Evaluate anchored at closest real anchor */
								int qi_a = ri_ext_bsearch(reg->q_ext, nq_tot, (uint32_t)seed_hits[best_k].y);
								int ri_a = ri_ext_bsearch(ri->ref_ext + r0, nr, (uint32_t)seed_hits[best_k].x);
								int off0 = ri_a - (qi_a - ts);
								float sc = ri_banded_ext_sw(reg->q_ext + ts, te - ts, ri->ref_ext + r0, nr, off0, opt->verify_band, opt->verify_gap_pen, opt->verify_pair_gap, opt->verify_scale_inv, (opt->flag & RI_M_RNA_VERIFY_ZNORM) ? 1 : 0);
								if (sc > tile_best[ti]) tile_best[ti] = sc;
								/* If chain anchors inside this tile shift diagonal by > band/2 (exon skip), also try endpoints */
								if (first_k >= 0 && last_k > first_k) {
									int qi_f = ri_ext_bsearch(reg->q_ext, nq_tot, (uint32_t)seed_hits[first_k].y);
									int ri_f = ri_ext_bsearch(ri->ref_ext + r0, nr, (uint32_t)seed_hits[first_k].x);
									int off_f = ri_f - (qi_f - ts);
									if (abs(off_f - off0) > opt->verify_band / 2) {
										float scf = ri_banded_ext_sw(reg->q_ext + ts, te - ts, ri->ref_ext + r0, nr, off_f, opt->verify_band, opt->verify_gap_pen, opt->verify_pair_gap, opt->verify_scale_inv, (opt->flag & RI_M_RNA_VERIFY_ZNORM) ? 1 : 0);
										if (scf > tile_best[ti]) tile_best[ti] = scf;
									}
									int qi_l = ri_ext_bsearch(reg->q_ext, nq_tot, (uint32_t)seed_hits[last_k].y);
									int ri_l = ri_ext_bsearch(ri->ref_ext + r0, nr, (uint32_t)seed_hits[last_k].x);
									int off_l = ri_l - (qi_l - ts);
									if (abs(off_l - off0) > opt->verify_band / 2 && abs(off_l - off_f) > opt->verify_band / 2) {
										float scl = ri_banded_ext_sw(reg->q_ext + ts, te - ts, ri->ref_ext + r0, nr, off_l, opt->verify_band, opt->verify_gap_pen, opt->verify_pair_gap, opt->verify_scale_inv, (opt->flag & RI_M_RNA_VERIFY_ZNORM) ? 1 : 0);
										if (scl > tile_best[ti]) tile_best[ti] = scl;
									}
								}
							}
						}
						/* Combine disjoint tiles without random-noise inflation */
						int best_ti = 0;
						for (int ti = 1; ti < n_tiles; ++ti)
							if (tile_best[ti] > tile_best[best_ti]) best_ti = ti;
						best_sc_g = tile_best[best_ti];
						float tfl = opt->verify_tile_floor;
						for (int ti = 0; ti < n_tiles; ++ti) {
							if (ti != best_ti && tile_best[ti] > tfl + 5.0f)
								best_sc_g += (tile_best[ti] - tfl);
						}
					}
					cand_sc[ci] = best_sc_g;
					if (best_sc_g > v1) { v2 = (v1 > 0.0f ? v1 : 0.0f); v1 = best_sc_g; best_i = ci; }
					else if (best_sc_g > v2) { v2 = best_sc_g; }
				}
				float margin = v1 - v2;
				float ratio = (v1 > 1e-6f) ? (v2 / v1) : 1.0f;
				if ((opt->flag & RI_M_RNA_DUMP_CHAINS) && qname) {
					flockfile(stderr);
					fprintf(stderr, "RNADP\t%s\t%d\t%d\t%d\t%.1f\t%.1f\t%.3f\t%d\t%s", qname, nq_tot, n_tiles, n_cand, v1, v2, ratio, best_i, best_i >= 0 ? ri->seq[reg->creg[best_i].rid].name : "*");
					for (int di = 0; di < n_cand && di < 10; ++di) fprintf(stderr, "%c%s:%.1f", di==0?'\t':',', ri->seq[reg->creg[di].rid].name, cand_sc[di]);
					fputc('\n', stderr); funlockfile(stderr);
				}
				float eff_min_v = opt->verify_min_v;
				float eff_min_dv = opt->verify_min_dv;
				float eff_max_ratio = opt->verify_max_ratio;
				if ((opt->flag & RI_M_RNA_SHORT_VERIFY) && nq_tot < 110) {
					float frac = (float)nq_tot / 110.0f;
					eff_min_v = opt->verify_min_v * frac;
					float v_fl = opt->verify_min_v * 0.57f; if (v_fl < 9.0f) v_fl = 9.0f;
					if (eff_min_v < v_fl) eff_min_v = v_fl;
					eff_min_dv = opt->verify_min_dv * frac;
					float dv_fl = opt->verify_min_dv * 0.65f; if (dv_fl < 4.5f) dv_fl = 4.5f;
					if (eff_min_dv < dv_fl) eff_min_dv = dv_fl;
					if (v1 < opt->verify_min_v && eff_max_ratio > 0.65f) eff_max_ratio = 0.65f;
				}
				if (is_er_border) {
					if (eff_min_v < 26.0f) eff_min_v = 26.0f;
					if (eff_min_dv < 11.0f) eff_min_dv = 11.0f;
				}
				int pass_rat = (ratio <= eff_max_ratio) || (opt->verify_big_dv > 0.0f && margin >= opt->verify_big_dv && ratio <= 0.90f);
				if (best_i >= 0 && v1 >= eff_min_v && margin >= eff_min_dv && pass_rat) {
					if (best_i != 0) reg->creg[0] = reg->creg[best_i];
					reg->creg[0].alignment_score = v1;
					int mq;
					if (opt->flag & RI_M_RNA_CAL_MAPQ) {
						float eff_m = margin * (1.0f - ratio);
						mq = (int)(6.0f + 0.55f * eff_m);
						if (mq < 5) mq = 5;
						if (mq > 50) mq = 50;
					} else {
						mq = 25 + (int)(1.5f * margin);
						if (mq > 60) mq = 60;
					}
					reg->creg[0].mapq = mq;
					reg->creg[0].parent = reg->creg[0].id;
					reg->creg[0].subsc = (int)v2;
					reg->n_cregs = 1;
					dp_accepted = 1;
					reg->verified_or_highmq = 1;
					reg->accept_path = ((opt->flag & RI_M_RNA_SHORT_VERIFY) && nq_tot < 110) ? 3 : 2;
					if (reg->tied_genes) { free(reg->tied_genes); reg->tied_genes = NULL; reg->has_tied_creg = 0; }
				} else {
					dp_rejected = 1;
					if ((opt->flag & RI_M_RNA_GROUP_CALLS) && best_i >= 0 && v1 >= opt->verify_min_v) {
						/* Check if strong top hit is near-tied with 2..6 genes (paralogs/readthroughs) */
						int tied_idx[8]; int n_tied = 0;
						float v_outside = 0.0f;
						for (int ci = 0; ci < n_cand; ++ci) {
							if (cand_sc[ci] >= 0.90f * v1) {
								if (n_tied < 8) tied_idx[n_tied++] = ci;
								else n_tied++;
							} else if (cand_sc[ci] > v_outside) {
								v_outside = cand_sc[ci];
							}
						}
						float grp_margin = v1 - v_outside;
						float grp_ratio = (v1 > 1e-6f) ? (v_outside / v1) : 1.0f;
						if (n_tied >= 2 && n_tied <= 6 && grp_margin >= opt->verify_min_dv && grp_ratio <= opt->verify_max_ratio) {
							char gbuf[512]; gbuf[0] = 0;
							size_t gpos = 0;
							for (int ti = 0; ti < n_tied; ++ti) {
								const char *nm = ri->seq[reg->creg[tied_idx[ti]].rid].name;
								const char *p1 = strchr(nm, '|');
								const char *gid = p1 ? (p1 + 1) : nm;
								const char *p2 = p1 ? strchr(gid, '|') : NULL;
								size_t gl = p2 ? (size_t)(p2 - gid) : strlen(gid);
								if (gpos + gl + 2 < sizeof(gbuf)) {
									if (gpos > 0) gbuf[gpos++] = ',';
									memcpy(gbuf + gpos, gid, gl); gpos += gl; gbuf[gpos] = 0;
								}
							}
							if (reg->tied_genes) free(reg->tied_genes);
							reg->tied_genes = strdup(gbuf);
							reg->tied_v1 = v1;
							if (best_i != 0) reg->creg[0] = reg->creg[best_i];
							reg->creg[0].alignment_score = v1;
							reg->creg[0].subsc = (int)v_outside;
							reg->tied_creg = reg->creg[0];
							reg->tied_creg.mapq = 0;
							reg->has_tied_creg = 1;
							if ((opt->flag & RI_M_RNA_GROUP_ADAPT) && !(opt->flag & RI_M_NO_ADAPTIVE) &&
							    reg->n_chunks_proc >= 2 && v1 >= opt->verify_min_v + 15.0f) {
								reg->creg[0].mapq = 0;
								reg->n_cregs = 1;
								reg->grp_accepted = 1;
								reg->accept_path = 6;
							}
						} else if (reg->tied_genes) {
							free(reg->tied_genes); reg->tied_genes = NULL; reg->has_tied_creg = 0;
						}
					}
					/* Dense per-base DTW rescue (dtw.c DTW_semiglobal) with pool-calibrated z-score & SW agreement */
					if (!is_er_border && opt->rna_dtw_top_k > 0 && (ri->flag & RI_I_STORE_SIG) && ri->F && reg->events && !reg->grp_accepted &&
					    (!(opt->flag & RI_M_NO_ADAPTIVE) || opt->rna_dtw_full_mode > 0)) {
						int is_adap = !(opt->flag & RI_M_NO_ADAPTIVE);
						int n_qev = (int)(reg->offset + n_events);
						int min_ov = (opt->rna_dtw_min_ov > 40) ? opt->rna_dtw_min_ov : 120;
						int min_qev_run = is_adap ? (min_ov < 160 ? 160 : min_ov) : min_ov;
						if (n_qev >= min_qev_run) {
							int dtw_k = is_adap ? (opt->rna_dtw_top_k > 16 ? 16 : opt->rna_dtw_top_k) : opt->rna_dtw_top_k;
							if (dtw_k > n_cand) dtw_k = n_cand;
							if (dtw_k > 32) dtw_k = 32;
							/* Build shortlist: top half by extrema SW score + top half by raw chain rank */
							int cidx[32]; int nc_dtw = 0; uint8_t used_ci[128]; memset(used_ci, 0, sizeof(used_ci));
							int half_k = (dtw_k + 1) / 2;
							for (int pick = 0; pick < half_k && nc_dtw < dtw_k; ++pick) {
								int b_ci = -1; float b_v = -1e9f;
								for (int ci = 0; ci < n_cand; ++ci) {
									if (!used_ci[ci] && cand_sc[ci] > b_v) { b_v = cand_sc[ci]; b_ci = ci; }
								}
								if (b_ci < 0) break;
								used_ci[b_ci] = 1; cidx[nc_dtw++] = b_ci;
							}
							for (int ci = 0; ci < n_cand && nc_dtw < dtw_k; ++ci) {
								if (!used_ci[ci]) { used_ci[ci] = 1; cidx[nc_dtw++] = ci; }
							}
							int max_l = (opt->rna_dtw_max_len > 80) ? opt->rna_dtw_max_len : 550;
							if (max_l > 950) max_l = 950;
							int band = opt->rna_dtw_band;
							float wpen = opt->rna_dtw_warp_pen;
							float qn_buf[1024], rn_buf[2048];
							float d1 = -1e9f, d2 = -1e9f; int d_best = -1, best_lq = 0;
							float dtw_pool[32]; int n_dtw_eval = 0;
							for (int di = 0; di < nc_dtw; ++di) {
								int ci = cidx[di];
								int n_r = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].n_rec : 1;
								float best_sim_g = -1e9f; int best_lq_g = 0;
								for (int rk = 0; rk < n_r; ++rk) {
									uint32_t rid = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].rid[rk] : (uint32_t)reg->creg[ci].rid;
									int32_t c_as = (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].as[rk]  : reg->creg[ci].as;
									int32_t c_cnt= (has_gene_recs && (opt->flag & RI_M_RNA_MERGE_CHAINS)) ? gene_recs[ci].cnt[rk] : reg->creg[ci].cnt;
									if (rid >= ri->n_seq || !ri->F[rid] || (int)ri->f_l_sig[rid] < min_ov || c_cnt <= 0 || !seed_hits) continue;
									int flen = (int)ri->f_l_sig[rid];
									int ak_list[2]; int n_win = 1;
									ak_list[0] = c_as + c_cnt / 2;
									if (n_qev >= 900 && flen >= 900 && c_cnt >= 4) {
										int q_first = (int)seed_hits[c_as].y;
										int q_last  = (int)seed_hits[c_as + c_cnt - 1].y;
										if (q_last - q_first >= 450) {
											n_win = 2;
											ak_list[0] = c_as + c_cnt / 4;
											ak_list[1] = c_as + (3 * c_cnt) / 4;
										}
									}
									float sim_sum = 0.0f; int lq_sum = 0; int win_ok = 0;
									int win_max = (n_win == 2) ? ((max_l * 4) / 5) : max_l;
									for (int wi = 0; wi < n_win; ++wi) {
										int32_t aq = (int32_t)seed_hits[ak_list[wi]].y;
										int32_t ar = (int32_t)seed_hits[ak_list[wi]].x;
										int q_lo = (aq > ar) ? (aq - ar) : 0;
										int q_hi = aq + (flen - ar);
										if (q_hi > n_qev) q_hi = n_qev;
										int ov = q_hi - q_lo;
										if (ov < min_ov) continue;
										int Lq = (ov < win_max) ? ov : win_max;
										int qs = aq - Lq / 2;
										if (qs < q_lo) qs = q_lo;
										if (qs + Lq > q_hi) qs = q_hi - Lq;
										int pad = (band > 0) ? (band + 15) : (Lq / 5);
										if (pad < 30) pad = 30; if (pad > 160) pad = 160;
										int rs = ar - (aq - qs) - pad;
										int re = ar + (qs + Lq - aq) + pad;
										if (rs < 0) rs = 0;
										if (re > flen) re = flen;
										int Lr = re - rs;
										if (Lr < Lq || Lr > 2000) continue;
										rna_znorm_buf(reg->events + qs, Lq, qn_buf);
										rna_znorm_buf(ri->F[rid] + rs, Lr, rn_buf);
										float cost;
										if (band > 0) {
											int diag_off = (ar - rs) - (aq - qs);
											cost = DTW_semiglobal_banded(qn_buf, (uint32_t)Lq, rn_buf, (uint32_t)Lr, diag_off, band, wpen);
										} else {
											cost = DTW_semiglobal(qn_buf, (uint32_t)Lq, rn_buf, (uint32_t)Lr, false);
										}
										if (cost < 1e9f) {
											sim_sum += (1.0f - cost / (float)Lq) * (float)Lq;
											lq_sum += Lq;
											win_ok++;
										}
									}
									if (win_ok > 0 && lq_sum > 0) {
										float sim = sim_sum / (float)lq_sum;
										if (sim > best_sim_g) { best_sim_g = sim; best_lq_g = lq_sum; }
									}
								}
								if (best_sim_g > -1e8f && n_dtw_eval < 32) dtw_pool[n_dtw_eval++] = best_sim_g;
								if (best_sim_g > d1) { d2 = d1; d1 = best_sim_g; d_best = ci; best_lq = best_lq_g; }
								else if (best_sim_g > d2) { d2 = best_sim_g; }
							}
							float dsim = (d2 > -1e8f) ? (d1 - d2) : d1;
							float len_fac = (best_lq < 400) ? sqrtf((float)best_lq / 400.0f) : 1.0f;
							float dsim_eff = dsim * len_fac;
							/* Pool-calibrated robust z-score of d1 vs background candidates (excluding top 1 or top 2) */
							float dtw_z = 0.0f;
							if (n_dtw_eval >= 3) {
								float bg[32]; int nbg = 0;
								for (int k = 0; k < n_dtw_eval; ++k) bg[nbg++] = dtw_pool[k];
								for (int a = 1; a < nbg; ++a) {
									float v = bg[a]; int b2 = a - 1;
									while (b2 >= 0 && bg[b2] > v) { bg[b2 + 1] = bg[b2]; --b2; }
									bg[b2 + 1] = v;
								}
								int drop_top = (nbg >= 6) ? 2 : 1;
								int nb = nbg - drop_top;
								float bg_med = (nb & 1) ? bg[nb / 2] : 0.5f * (bg[nb / 2 - 1] + bg[nb / 2]);
								float dev[32];
								for (int k = 0; k < nb; ++k) dev[k] = fabsf(bg[k] - bg_med);
								for (int a = 1; a < nb; ++a) {
									float v = dev[a]; int b2 = a - 1;
									while (b2 >= 0 && dev[b2] > v) { dev[b2 + 1] = dev[b2]; --b2; }
									dev[b2 + 1] = v;
								}
								float mad = (nb & 1) ? dev[nb / 2] : 0.5f * (dev[nb / 2 - 1] + dev[nb / 2]);
								float scale = 1.4826f * mad;
								if (scale < 0.025f) scale = 0.025f;
								dtw_z = (d1 - bg_med) / scale;
							} else if (d2 > -1e8f) {
								dtw_z = (d1 - d2) / 0.025f;
							}
							float dtw_z_eff = dtw_z * len_fac;
							if ((opt->flag & RI_M_RNA_DUMP_CHAINS) && qname && d_best >= 0) {
								flockfile(stderr);
								fprintf(stderr, "RNADTW\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.2f\t%.2f\t%d\t%s\n", qname, best_lq, d1, d2, dsim, dsim_eff, dtw_z, dtw_z_eff, n_dtw_eval, ri->seq[reg->creg[d_best].rid].name);
								funlockfile(stderr);
							}
							int allow_solo  = (is_adap && opt->rna_dtw_rt_solo > 0) || (!is_adap && opt->rna_dtw_full_mode >= 2);
							float eff_solo  = is_adap ? (opt->rna_dtw_min_dsim + 0.010f) : opt->rna_dtw_min_dsim;
							float eff_agree = (opt->rna_dtw_agree_dsim > 0.0f) ? (is_adap ? (opt->rna_dtw_agree_dsim + 0.010f) : opt->rna_dtw_agree_dsim) : 9.9f;
							int pass_z_solo  = (opt->rna_dtw_min_z <= 0.0f)   || (dtw_z_eff >= opt->rna_dtw_min_z);
							int pass_z_agree = (opt->rna_dtw_agree_z <= 0.0f) || (dtw_z_eff >= opt->rna_dtw_agree_z);
							int pass_solo  = allow_solo && (d1 >= opt->rna_dtw_min_sim && d2 > 0.30f && dsim_eff >= eff_solo && pass_z_solo);
							int pass_agree = (d_best == best_i && v1 >= 12.0f && d1 >= opt->rna_dtw_min_sim && d2 > 0.30f && dsim_eff >= eff_agree && pass_z_agree);
							if (d_best >= 0 && best_lq >= min_ov && (pass_solo || pass_agree)) {
								if (d_best != 0) reg->creg[0] = reg->creg[d_best];
								reg->creg[0].alignment_score = d1 * 100.0f;
								/* Calibrated MAPQ monotonic in pool z-score (fixes inverted top-2 margin MAPQ) */
								int mq = (int)(4.0f + 3.5f * (dtw_z_eff - 1.5f) + (pass_agree ? 6.0f : 0.0f));
								if (mq < 5) mq = 5;
								if (mq > 45) mq = 45;
								reg->creg[0].mapq = mq;
								reg->creg[0].parent = reg->creg[0].id;
								reg->creg[0].subsc = (int)(d2 * 100.0f);
								reg->n_cregs = 1;
								dp_accepted = 1;
								dp_rejected = 0;
								reg->verified_or_highmq = 1;
								reg->accept_path = pass_agree ? 4 : 5;
								if (reg->tied_genes) { free(reg->tied_genes); reg->tied_genes = NULL; reg->has_tied_creg = 0; }
							}
						}
					}
				}
			}
		}
	}
	if (!(opt->flag & RI_M_ALL_CHAINS) && !dp_accepted && !reg->grp_accepted)
		mm_select_sub(b->km, opt->pri_ratio, opt->best_n, 1, opt->max_target_gap_length * 0.8, &(reg->n_cregs), reg->creg);

	if(opt->flag&RI_M_DTW_EVALUATE_CHAINS){
		//this could be slightly more agressive and be set to opt->dtw_min_score immediately,
		//but starting with 0 if clearer
		float best_found_alignment = 0.0f;
		int32_t i, k;
		
		for(i = 0; i < reg->n_cregs; ++i){
			k = reg->creg[i].as;
			align_chain(&reg->creg[i], seed_hits + k, ri, reg->events, reg->offset+n_events, opt, false, best_found_alignment, NULL);

			if(reg->creg[i].alignment_score >= opt->dtw_min_score){
				if(reg->creg[i].alignment_score > best_found_alignment){
					best_found_alignment = reg->creg[i].alignment_score;
				}
			}
			else if(reg->creg[i].alignment_score < opt->dtw_min_score && reg->creg[i].alignment_score < 0)
				reg->creg[i].alignment_score = (opt->dtw_min_score > 0)?0:opt->dtw_min_score;
		}
	}

	{
		int64_t sum_sc_u = 0;
		for (int ui = 0; ui < reg->n_cregs; ++ui)
			if (reg->creg[ui].parent == reg->creg[ui].id) sum_sc_u += reg->creg[ui].score;
		reg->last_uniq_ratio = (sum_sc_u + rep_len > 0) ? ((float)sum_sc_u / (float)(sum_sc_u + rep_len)) : 0.0f;
	}
	//Set MAPQ TODO: integrate alignment score within mapq
	if (!dp_accepted) {
		mm_set_mapq(b->km, reg->n_cregs, reg->creg, opt->min_chaining_score, rep_len, (opt->flag&RI_M_DTW_EVALUATE_CHAINS)?1:0);
		if (dp_rejected) {
			for (int di = 0; di < reg->n_cregs; ++di) reg->creg[di].mapq = 0;
		}
	}

	/* --debug-read: print per-chunk event/seed/chain diagnostics */
	if (opt->debug_read && qname && strcmp(qname, opt->debug_read) == 0) {
		fprintf(stderr, "DEBUG_READ\t%s\tchunk_offset=%u\tn_events=%u\tn_seeds=%u\tn_seed_hits=%ld\tn_chains=%d\n",
			qname, reg->offset, n_events_before_sketch, n_seeds_generated, (long)n_seed_pos, reg->n_cregs);
		for (int di = 0; di < reg->n_cregs; ++di) {
			fprintf(stderr, "  chain[%d]\trid=%d\t%c\trs=%d\tre=%d\tscore=%d\tcnt=%d\tmapq=%d",
				di, reg->creg[di].rid, "+-"[reg->creg[di].rev],
				reg->creg[di].rs, reg->creg[di].re,
				reg->creg[di].score, reg->creg[di].cnt, reg->creg[di].mapq);
			if (opt->flag & RI_M_DTW_EVALUATE_CHAINS)
				fprintf(stderr, "\talign_score=%.2f", reg->creg[di].alignment_score);
			fprintf(stderr, "\n");
		}
	}

	if(seed_hits){ri_kfree(b->km, seed_hits); seed_hits = NULL;}
	if(u){ri_kfree(b->km, u); u = NULL;}

	#ifdef PROFILERH
	ri_chaintime += ri_realtime() - chain_t;
	#endif

	reg->offset += n_events;
}

/* ========================================================================
 * Extracted chunk-processing functions for both batch and live streaming.
 * ri_map_one_chunk(): process one signal chunk and check for mapping.
 * ri_map_finalize(): generate PAF tags and fill output maps.
 * ri_map_cleanup(): free per-read mapping state.
 * ======================================================================== */

/**
 * Process one signal chunk and check for mapping.
 *
 * This is the loop body extracted from map_worker_for(). It calls ri_map_frag()
 * with the chunk signal, then applies the mapping decision logic (single-chain
 * mapq check, weighted scoring).
 *
 * @return 1 if mapping found, 0 otherwise
 */
int ri_map_one_chunk(const ri_idx_t *ri, const ri_mapopt_t *opt,
                     const float *chunk_sig, uint32_t chunk_len,
                     ri_reg1_t *reg, ri_tbuf_t *b,
                     double *mean_sum, double *std_dev_sum,
                     uint32_t *n_events_sum, const char *qname)
{
	if(reg->creg){free(reg->creg); reg->creg = NULL; reg->n_cregs = 0;}

	uint32_t cur_chunk = ++reg->n_chunks_proc;
	reg->proc_samples += (uint64_t)chunk_len;
	ri_map_frag(ri, (const uint32_t)chunk_len, chunk_sig, reg, b, opt, qname,
	            mean_sum, std_dev_sum, n_events_sum, cur_chunk - 1);
	if (reg->early_abort) return 1;

	int n_chains = (opt->flag&RI_M_ALL_CHAINS || reg->n_cregs < 1)?reg->n_cregs:1;
	float cur_er = (reg->offset > 0) ? ((float)reg->proc_samples / (float)reg->offset) : 0.0f;
	int pass_er = !(ri->flag & RI_I_RNA) || (
	              ((opt->rna_min_spb <= 0.0f) || (reg->offset > 0 && cur_er >= opt->rna_min_spb)) &&
	              ((opt->rna_spb_max <= 0.0f) || (reg->offset > 0 && cur_er <= opt->rna_spb_max)));
	int strict_ok = 1;
	if ((opt->flag & RI_M_VERIFY_EXT_DP) && (ri->flag & RI_I_STORE_EXT) && (opt->flag & RI_M_RNA_STRICT_VERIFY) && !(opt->flag & RI_M_ALL_CHAINS))
		strict_ok = reg->verified_or_highmq;

	if (pass_er && reg->grp_accepted && reg->tied_genes && reg->n_cregs > 0) {
		if (reg->has_tied_creg) reg->creg[0] = reg->tied_creg;
		reg->creg[0].mapq = 0;
		reg->n_maps++;
		reg->maps = (ri_map_t*)ri_krealloc(0, reg->maps, reg->n_maps*sizeof(ri_map_t));
		reg->maps[reg->n_maps-1].c_id = 0;
		return 1;
	}
	if (pass_er && strict_ok && reg->n_cregs == 1 && ((reg->creg[0].mapq >= opt->min_mapq) || (opt->flag&RI_M_DTW_EVALUATE_CHAINS && reg->creg[0].alignment_score >= opt->dtw_min_score))) {
		reg->n_maps++;
		reg->maps = (ri_map_t*)ri_krealloc(0, reg->maps, reg->n_maps*sizeof(ri_map_t));
		reg->maps[reg->n_maps-1].c_id = 0;
		return 1;
	}

	//TODO make n_cregs a parameter of best n mappings
	float meanC = 0, meanQ = 0;
	for (int32_t c_ind = 0; c_ind < reg->n_cregs; ++c_ind){
		meanC += reg->creg[c_ind].score;
		meanQ += reg->creg[c_ind].mapq;
	}
	if(reg->n_cregs > 0){meanC /= reg->n_cregs; meanQ /= reg->n_cregs;}

	for(int ic = 0; ic < n_chains; ++ic){
		float r_bestma = 0.0f, r_bestmq = 0.0f, r_bestmc = 0.0f, r_bestq = 0.0f;
		float bestQ = 0.0f, bestC = 0.0f, bestA = 0.0f, weighted_sum = 0.0f;
		bestQ = reg->creg[ic].mapq;
		bestC = reg->creg[ic].score;

		if(!(opt->flag&RI_M_ALL_CHAINS)){
			if(opt->flag&RI_M_DTW_EVALUATE_CHAINS){
				bestA = reg->creg[ic].alignment_score;
				if(n_chains == 1){ //no all-vs-all overlap mod
					uint32_t best_ind = 0;
					for(int i = 1; i < reg->n_cregs; ++i){
						if(reg->creg[i].alignment_score > bestA){
							bestA = reg->creg[i].alignment_score;
							best_ind = i;
						}
					}
					ic = best_ind;
					bestQ = reg->creg[ic].mapq;
					bestC = reg->creg[ic].score;
				}
				if(bestA >= opt->dtw_min_score){
					r_bestma = (bestA > 0)?(bestA/50.0f):0.0f; if(r_bestma < 0) r_bestma = 0.0f;
					r_bestmq = (bestQ > 0)?(1.0f - (meanQ/bestQ)):0.0f; if(r_bestmq < 0) r_bestmq = 0.0f;
					if (opt->use_s2_ratio) {
						float s2 = (reg->creg[ic].subsc > opt->min_chaining_score) ? (float)reg->creg[ic].subsc : (float)opt->min_chaining_score;
						r_bestmc = (bestC > 0)?(1.0f - (s2/bestC)):0.0f;
					} else {
						r_bestmc = (bestC > 0)?(1.0f - (meanC/bestC)):0.0f;
					}
					if(r_bestmc < 0) r_bestmc = 0.0f;

					weighted_sum = opt->w_bestma*r_bestma + opt->w_bestmq*r_bestmq + opt->w_bestmc*r_bestmc;
				}
			}else{
				r_bestq = (bestQ > 0)?(bestQ/30.0f):0.0f; if(r_bestq > 1) r_bestq = 1.0f;
				r_bestmq = (bestQ > 0)?(1.0f - (meanQ/bestQ)):0.0f; if(r_bestmq < 0) r_bestmq = 0.0f;
				if (opt->use_s2_ratio) {
					float s2 = (reg->creg[ic].subsc > opt->min_chaining_score) ? (float)reg->creg[ic].subsc : (float)opt->min_chaining_score;
					r_bestmc = (bestC > 0)?(1.0f - (s2/bestC)):0.0f;
				} else {
					r_bestmc = (bestC > 0)?(1.0f - (meanC/bestC)):0.0f;
				}
				if(r_bestmc < 0) r_bestmc = 0.0f;

				weighted_sum = opt->w_bestq*r_bestq + opt->w_bestmq*r_bestmq + opt->w_bestmc*r_bestmc;
			}
		}

		/* --debug-read: print mapping decision details */
		if (opt->debug_read && qname && strcmp(qname, opt->debug_read) == 0) {
			fprintf(stderr, "DEBUG_DECISION\t%s\tchain=%d\tweighted_sum=%.4f\tthreshold=%.4f\t"
				"r_bestq=%.4f\tr_bestmq=%.4f\tr_bestmc=%.4f\tr_bestma=%.4f\t"
				"bestQ=%.1f\tbestC=%.1f\tbestA=%.1f\tmeanC=%.1f\tmeanQ=%.1f\n",
				qname, ic, weighted_sum, opt->w_threshold,
				r_bestq, r_bestmq, r_bestmc, r_bestma,
				bestQ, bestC, bestA, meanC, meanQ);
		}

		int mq_floor = (cur_chunk == 1) ? opt->mapq_floor_c1 : ((cur_chunk == 2) ? opt->mapq_floor_c2 : opt->mapq_floor_c3);
		// Compare the weighted sum against a threshold to make the decision
		if (pass_er && strict_ok && (!(opt->flag & RI_M_VERIFY_EXT_DP) || reg->creg[ic].mapq > 0) && ((weighted_sum >= opt->w_threshold && reg->creg[ic].mapq >= mq_floor) || (opt->flag&RI_M_ALL_CHAINS && reg->creg[ic].score >= opt->min_chaining_score2))) {
			reg->n_maps++;
			reg->maps = (ri_map_t*)ri_krealloc(0, reg->maps, reg->n_maps*sizeof(ri_map_t));
			reg->maps[reg->n_maps-1].c_id = ic;
		}
	}

	return (reg->n_maps > 0) ? 1 : 0;
}

/**
 * Finalize mapping results and generate PAF tags.
 *
 * Called after the chunk loop completes (either mapping found or max chunks reached).
 * Applies the fallback mapq check, generates PAF tags, and handles CIGAR re-alignment.
 *
 * @param ri            reference index
 * @param opt           mapping options
 * @param reg           per-read registration (populated by ri_map_one_chunk)
 * @param b             thread buffer
 * @param read_id       numeric read identifier
 * @param read_name     read name string
 * @param qlen          total signal length (samples)
 * @param c_count       0-indexed last chunk index (chunk_count - 1)
 * @param l_chunk       chunk size in samples
 * @param mapping_time  total mapping time in seconds
 */
void ri_map_finalize(const ri_idx_t *ri, const ri_mapopt_t *opt,
                     ri_reg1_t *reg, ri_tbuf_t *b,
                     uint32_t read_id, const char *read_name,
                     uint32_t qlen, uint32_t c_count, uint32_t l_chunk,
                     double mapping_time)
{
	float read_position_scale = (ri->flag & RI_I_PERSISTENCE)
		? ((reg->offset == 0) ? 0.0f : 1.0f)
		: ((reg->offset == 0)?0.0f:(opt->sample_per_base == 0)?0.0f:((float)(c_count+1)*l_chunk/reg->offset)/opt->sample_per_base);
	mm_reg1_t* chains = reg->creg;

	if(!chains) {reg->n_cregs = 0;}
	float mean_chain_score = 0.0f;
	if (reg->n_cregs > 0) {
		for (int ci = 0; ci < reg->n_cregs; ++ci) mean_chain_score += chains[ci].score;
		mean_chain_score /= reg->n_cregs;
	}

	/* --output-chains: log chain details to stderr for each read */
	if ((opt->flag & RI_M_OUTPUT_CHAINS) && read_name) {
		fprintf(stderr, "CHAINS\t%s\tn_chains=%d\tn_maps=%d\toffset=%u\n",
			read_name, reg->n_cregs, reg->n_maps, reg->offset);
		for (int ci = 0; ci < reg->n_cregs; ++ci) {
			fprintf(stderr, "  chain[%d]\trid=%d\t%c\trs=%d\tre=%d\tscore=%d\tcnt=%d\tmapq=%d",
				ci, chains[ci].rid, "+-"[chains[ci].rev],
				chains[ci].rs, chains[ci].re,
				chains[ci].score, chains[ci].cnt, chains[ci].mapq);
			if (opt->flag & RI_M_DTW_EVALUATE_CHAINS)
				fprintf(stderr, "\talign_score=%.2f", chains[ci].alignment_score);
			fprintf(stderr, "\n");
		}
	}

	float er_val = (reg->offset > 0) ? ((float)reg->proc_samples / (float)reg->offset) : 0.0f;
	reg->er_fin = er_val;
	int pass_er_fin = !(ri->flag & RI_I_RNA) || (
	                  ((opt->rna_min_spb <= 0.0f) || (er_val >= opt->rna_min_spb)) &&
	                  ((opt->rna_spb_max <= 0.0f) || (er_val <= opt->rna_spb_max)));
	reg->passed_er_fin = (uint8_t)(pass_er_fin ? 1 : 0);
	if (!pass_er_fin) { reg->n_maps = 0; }
	int strict_ok = 1;
	if ((opt->flag & RI_M_VERIFY_EXT_DP) && (ri->flag & RI_I_STORE_EXT) && (opt->flag & RI_M_RNA_STRICT_VERIFY) && !(opt->flag & RI_M_ALL_CHAINS))
		strict_ok = reg->verified_or_highmq;
	int pass_end_mq = strict_ok && ((opt->mapq_floor_end >= 0) ? (reg->creg && reg->creg[0].mapq >= opt->mapq_floor_end) : (reg->creg && reg->creg[0].mapq > opt->min_mapq));
	if(pass_er_fin && reg->n_maps == 0 && pass_end_mq){
		reg->n_maps++;
		reg->maps = (ri_map_t*)ri_krealloc(0, reg->maps, reg->n_maps*sizeof(ri_map_t));
		reg->maps[reg->n_maps-1].c_id = 0;
	} else if ((opt->flag & RI_M_RNA_GROUP_CALLS) && pass_er_fin && reg->n_maps == 0 && reg->tied_genes && reg->creg && reg->n_cregs > 0) {
		if (reg->has_tied_creg) reg->creg[0] = reg->tied_creg;
		reg->creg[0].mapq = 0;
		reg->n_maps++;
		reg->maps = (ri_map_t*)ri_krealloc(0, reg->maps, reg->n_maps*sizeof(ri_map_t));
		reg->maps[reg->n_maps-1].c_id = 0;
		reg->accept_path = 6;
	}

	/* Re-align mapped chains with traceback when CIGAR output is requested */
	dtw_result *cigar_results = NULL;
	if ((opt->flag & RI_M_DTW_OUTPUT_CIGAR) && (opt->flag & RI_M_DTW_EVALUATE_CHAINS)
	    && reg->n_maps > 0 && chains && reg->events) {
		cigar_results = (dtw_result *)calloc(reg->n_maps, sizeof(dtw_result));
		for (uint32_t m = 0; m < reg->n_maps; m++) {
			uint32_t c_id = reg->maps[m].c_id;
			align_chain(&chains[c_id], NULL, ri,
			            reg->events, reg->offset, opt,
			            true, -1e10f, &cigar_results[m]);
		}
	}

	if (reg->n_maps == 0){
		reg->maps = (ri_map_t*)ri_kcalloc(0, 1, sizeof(ri_map_t));
		char *tags = (char *)malloc(1024 * sizeof(char));
		tags[0] = '\0';
		char buffer[256];

		sprintf(buffer, "mt:f:%.6f", mapping_time * 1000); strcat(tags, buffer);
		sprintf(buffer, "\tci:i:%d", c_count + 1); strcat(tags, buffer);
		sprintf(buffer, "\tsl:i:%d", qlen); strcat(tags, buffer);
		if (reg->n_cregs >= 1) {
			sprintf(buffer, "\tcm:i:%d", chains[0].cnt); strcat(tags, buffer);
			sprintf(buffer, "\tnc:i:%d", reg->n_cregs); strcat(tags, buffer);
			sprintf(buffer, "\ts1:i:%d", chains[0].score); strcat(tags, buffer);
			sprintf(buffer, "\ts2:i:%d", chains[0].subsc); strcat(tags, buffer);
			sprintf(buffer, "\tsm:f:%.2f", mean_chain_score); strcat(tags, buffer);
			sprintf(buffer, "\tur:f:%.4f", reg->last_uniq_ratio); strcat(tags, buffer);
		}else {
			sprintf(buffer, "\tcm:i:0"); strcat(tags, buffer);
			sprintf(buffer, "\tnc:i:0"); strcat(tags, buffer);
			sprintf(buffer, "\ts1:i:0"); strcat(tags, buffer);
			sprintf(buffer, "\tsm:f:0"); strcat(tags, buffer);
		}
		if (opt->norm_mode > 0) {
			sprintf(buffer, "\trr:i:%u\tsc:i:%u", reg->n_norm_resets, reg->n_stall_chunks); strcat(tags, buffer);
		}
		if (ri->flag & RI_I_RNA) {
			unsigned long long causal_ps = (unsigned long long)(reg->polya_samples + reg->proc_samples);
			if ((opt->flag & RI_M_RNA_CAUSAL_POLYA) && (unsigned long long)reg->polya_scan_samples > causal_ps) causal_ps = (unsigned long long)reg->polya_scan_samples;
			sprintf(buffer, "\ter:f:%.2f\tpa:i:%u\tpf:i:%u\tps:i:%llu", er_val, reg->polya_samples, (unsigned)reg->polya_found, causal_ps); strcat(tags, buffer);
		}

		reg->read_id = read_id;
		reg->read_name = read_name;
		reg->maps[0].read_length = (ri->flag&RI_I_SIG_TARGET)?reg->offset:(uint32_t)(read_position_scale * reg->offset);
		reg->maps[0].c_id = 0;
		reg->maps[0].ref_id = 0;
		reg->maps[0].read_start_position = 0;
		reg->maps[0].read_end_position = 0;
		reg->maps[0].fragment_start_position = 0;
		reg->maps[0].fragment_length = 0;
		reg->maps[0].mapq = 0;
		reg->maps[0].rev = 0;
		reg->maps[0].mapped = 0;
		reg->maps[0].tags = tags;
	}else{
		for(uint32_t m = 0; m < reg->n_maps; ++m){
			char *tags = (char *)malloc(1024 * sizeof(char));
			uint32_t c_id = reg->maps[m].c_id;
			tags[0] = '\0';
			char buffer[256];
			sprintf(buffer, "mt:f:%.6f", mapping_time * 1000); strcat(tags, buffer);
			sprintf(buffer, "\tci:i:%d", c_count + 1); strcat(tags, buffer);
			sprintf(buffer, "\tsl:i:%d", qlen); strcat(tags, buffer);
			sprintf(buffer, "\tcm:i:%d", chains[c_id].cnt); strcat(tags, buffer);
			sprintf(buffer, "\tnc:i:%d", reg->n_cregs); strcat(tags, buffer);
			sprintf(buffer, "\ts1:i:%d", chains[c_id].score); strcat(tags, buffer);
			sprintf(buffer, "\ts2:i:%d", chains[c_id].subsc); strcat(tags, buffer);
			sprintf(buffer, "\tsm:f:%.2f", mean_chain_score); strcat(tags, buffer);
			sprintf(buffer, "\tur:f:%.4f", reg->last_uniq_ratio); strcat(tags, buffer);
			if (opt->norm_mode > 0) {
				sprintf(buffer, "\trr:i:%u\tsc:i:%u", reg->n_norm_resets, reg->n_stall_chunks); strcat(tags, buffer);
			}
			if (ri->flag & RI_I_RNA) {
				unsigned long long causal_ps = (unsigned long long)(reg->polya_samples + reg->proc_samples);
				if ((opt->flag & RI_M_RNA_CAUSAL_POLYA) && (unsigned long long)reg->polya_scan_samples > causal_ps) causal_ps = (unsigned long long)reg->polya_scan_samples;
				sprintf(buffer, "\ter:f:%.2f\tpa:i:%u\tpf:i:%u\tps:i:%llu", er_val, reg->polya_samples, (unsigned)reg->polya_found, causal_ps); strcat(tags, buffer);
				if ((opt->flag & RI_M_VERIFY_EXT_DP) && chains[c_id].alignment_score > 0.0f) {
					sprintf(buffer, "\tdp:f:%.1f", chains[c_id].alignment_score); strcat(tags, buffer);
				}
				{
					static const char *rp_names[7] = {"none", "ch", "sw", "sv", "dtw_a", "dtw_s", "grp"};
					const char *rpn = (reg->accept_path < 7) ? rp_names[reg->accept_path] : "none";
					sprintf(buffer, "\trp:Z:%s", rpn); strcat(tags, buffer);
				}
				if (reg->tied_genes && chains[c_id].mapq == 0) {
					size_t cl = strlen(tags), gl = strlen(reg->tied_genes);
					tags = (char*)realloc(tags, cl + gl + 16);
					strcat(tags, "\ttg:Z:"); strcat(tags, reg->tied_genes);
				}
			}

			/* Append DTW alignment tags when CIGAR output is enabled */
			if (cigar_results && cigar_results[m].alignment) {
				sprintf(buffer, "\talns:f:%.6f", chains[c_id].alignment_score); strcat(tags, buffer);
				char *aln_str = dtwresult_to_string(&cigar_results[m]);
				size_t cur_len = strlen(tags);
				size_t aln_len = strlen(aln_str);
				tags = (char *)realloc(tags, cur_len + aln_len + 16);
				strcat(tags, "\taln:s:");
				strcat(tags, aln_str);
				free(aln_str);
			}

			reg->read_id = read_id;
			reg->read_name = read_name;
			uint32_t q_len_out = (ri->flag&RI_I_SIG_TARGET)?reg->offset:(uint32_t)(read_position_scale*reg->offset);
			uint32_t q_s_out = (ri->flag&RI_I_SIG_TARGET)?(uint32_t)chains[c_id].qs:(uint32_t)(read_position_scale*chains[c_id].qs);
			uint32_t q_e_out = (ri->flag&RI_I_SIG_TARGET)?(uint32_t)chains[c_id].qe:(uint32_t)(read_position_scale*chains[c_id].qe);
			if (q_s_out > q_len_out) q_s_out = q_len_out;
			if (q_e_out > q_len_out) q_e_out = q_len_out;
			if (q_e_out < q_s_out) q_e_out = q_s_out;
			uint32_t t_len_out = (ri->flag&RI_I_SIG_TARGET)?ri->sig[chains[c_id].rid].l_sig:ri->seq[chains[c_id].rid].len;
			int t_is_rev_coord = (chains[c_id].rev != 0) || ((ri->flag & RI_I_RNA) && !(ri->flag & RI_I_SIG_TARGET));
			uint32_t t_s_out = t_is_rev_coord
				? ((t_len_out >= (uint32_t)chains[c_id].re) ? (t_len_out - (uint32_t)chains[c_id].re) : 0)
				: (uint32_t)chains[c_id].rs;
			if (t_s_out > t_len_out) t_s_out = t_len_out;
			uint32_t t_flen_out = (chains[c_id].re > chains[c_id].rs) ? (uint32_t)(chains[c_id].re - chains[c_id].rs) : 0;
			if (t_flen_out > t_len_out - t_s_out) t_flen_out = t_len_out - t_s_out;
			reg->maps[m].read_length = q_len_out;
			reg->maps[m].ref_id = chains[c_id].rid;
			reg->maps[m].read_start_position = q_s_out;
			reg->maps[m].read_end_position = q_e_out;
			reg->maps[m].fragment_start_position = t_s_out;
			reg->maps[m].fragment_length = t_flen_out;
			reg->maps[m].mapq = chains[c_id].mapq;
			reg->maps[m].rev = (chains[c_id].rev == 1)?1:0;
			reg->maps[m].mapped = 1;
			reg->maps[m].tags = tags;
		}
	}

	/* Free cigar alignment results */
	if (cigar_results) {
		for (uint32_t m = 0; m < reg->n_maps; m++) {
			free(cigar_results[m].alignment);
		}
		free(cigar_results);
	}
}

/**
 * Clean up per-read mapping state.
 * Call after finalization and PAF output, or when a read is abandoned.
 */
void ri_map_cleanup(ri_reg1_t *reg, ri_tbuf_t *b)
{
	if(reg->prev_anchors) {ri_kfree(b->km, reg->prev_anchors); reg->prev_anchors = NULL; reg->n_prev_anchors = 0;}
	if(reg->creg){free(reg->creg); reg->creg = NULL; reg->n_cregs = 0;}
	if(reg->events){ri_kfree(b->km, reg->events); reg->events = NULL; reg->offset = 0;}
	if(reg->tail_sig){free(reg->tail_sig); reg->tail_sig = NULL; reg->tail_len = 0; reg->tail_cap = 0;}
	if(reg->q_ext){free(reg->q_ext); reg->q_ext = NULL; reg->n_q_ext = 0; reg->m_q_ext = 0;}
	if (reg->tied_genes) { free(reg->tied_genes); reg->tied_genes = NULL; reg->has_tied_creg = 0; }
	reg->n_chunks_proc = 0; reg->n_norm_resets = 0; reg->n_stall_chunks = 0; reg->last_uniq_ratio = 0.0f;
	reg->cum_samples = 0; reg->cum_extrema = 0; reg->proc_samples = 0;

	if (b->km) {
		ri_km_stat_t kmst;
		ri_km_stat(b->km, &kmst);
		ri_km_destroy(b->km);
		b->km = ri_km_init();
	}
}

static void map_worker_for(void *_data,
						   long i,
						   int tid) // kt_for() callback
{
    step_mt *s = (step_mt*)_data; //s->sig and s->n_sig (signals read in this step and num of them)
	/* When indexed batch loading is active, step 0 has built per-batch khashes
	 * and stashed a shallow-copy opt with ext_peaks/events overridden onto s->batch_opt.
	 * Otherwise we use the pipeline-shared opt (legacy full-load or no ext data). */
	long idx_i = i + (long)s->worker_off;
	const ri_mapopt_t *opt = (s->use_batch_opt || s->batch_ext_peaks || s->batch_ext_events) ? &s->batch_opt : s->p->opt;
	ri_tbuf_t* b = s->buf[tid];
	ri_reg1_t* reg0 = s->reg[idx_i];
	reg0->prev_anchors = NULL, reg0->creg = NULL, reg0->events = NULL; reg0->tail_sig = NULL; reg0->tail_len = 0; reg0->q_ext = NULL; reg0->n_q_ext = 0; reg0->m_q_ext = 0; reg0->cum_samples = 0; reg0->cum_extrema = 0;
	reg0->offset = 0, reg0->n_prev_anchors = 0, reg0->n_cregs = 0; reg0->n_norm_resets = 0; reg0->n_stall_chunks = 0; reg0->proc_samples = 0;
	reg0->early_abort = 0; reg0->verified_or_highmq = 0; reg0->grp_accepted = 0; reg0->polya_found = 0; reg0->passed_er_fin = 0; reg0->accept_path = 0; reg0->rev_ctrl_tested = 0; reg0->rev_ctrl_called = 0;
	reg0->polya_samples = 0; reg0->polya_scan_samples = 0; reg0->tied_genes = NULL; reg0->tied_v1 = 0.0f; reg0->has_tied_creg = 0; reg0->er_fin = 0.0f;
	ri_sig_t* sig = s->sig[idx_i];
#ifndef NPOD5RH
	int fused_pod5 = (s->pod5_is_pend && s->pod5_is_pend[idx_i]) ? 1 : 0;
	if (fused_pod5) {
		ri_pod5_decode_buf(&s->pod5_pend[idx_i], sig, s->no_sig_filter, s->max_sig_len,
		                   &b->pod5_i16, &b->pod5_i16_cap, &b->pod5_f32, &b->pod5_f32_cap);
	}
#endif

	const float *base_sig = sig->sig;
	uint32_t qlen = sig->l_sig;
	if ((opt->flag & RI_M_RNA_CAUSAL_POLYA) && !opt->ext_events && !opt->ext_peaks) {
		uint32_t trim = ri_detect_rna_polya_causal(base_sig, qlen, 10000u, &reg0->polya_scan_samples, &reg0->polya_found);
		if (reg0->polya_found && trim > 0 && trim < qlen) { base_sig += trim; qlen -= trim; reg0->polya_samples = trim; }
	} else if ((opt->flag & RI_M_RNA_POLYA_TRIM) && !opt->ext_events && !opt->ext_peaks) {
		uint32_t trim = ri_detect_rna_polya_end(base_sig, qlen);
		if (trim > 0 && trim < qlen) { base_sig += trim; qlen -= trim; reg0->polya_samples = trim; reg0->polya_found = 1; }
	}

	/* When external peaks or events are provided for this read, force
	 * processing the entire signal in a single chunk so that external
	 * indices/values correspond to the full read. */
	const ri_ext_events_entry_t *ext_ev_e = opt->ext_events ? ri_lookup_ext_events(opt->ext_events, sig->name) : NULL;
	int has_ext_data = (ext_ev_e != NULL) ||
					   (opt->ext_peaks && ri_lookup_ext_peaks(opt->ext_peaks, sig->name));

	reg0->ext_chunked = 0; reg0->ext_s_qs = reg0->ext_s_qe = 0;
	if (ext_ev_e && opt->ext_events_pos) {
		const ri_ext_peaks_entry_t *pos_e = ri_lookup_ext_peaks(opt->ext_events_pos, sig->name);
		if (pos_e && pos_e->n_peaks == ext_ev_e->n_events && ext_ev_e->n_events > 0) {
			reg0->ext_chunked = 1;
			has_ext_data = 0;
			if (pos_e->peaks[pos_e->n_peaks-1] > qlen) qlen = pos_e->peaks[pos_e->n_peaks-1];
		} else if (pos_e) {
			fprintf(stderr, "[W::%s] read %s: %u positions vs %u events; using single chunk\n",
			        __func__, sig->name, pos_e->n_peaks, ext_ev_e->n_events);
		}
	}

	if ((s->p->ri->flag & RI_I_RNA) && (opt->flag & RI_M_NO_ADAPTIVE) &&
	    opt->rna_max_full_samples > 0 && qlen > opt->rna_max_full_samples && !has_ext_data) {
		qlen = opt->rna_max_full_samples;
	}
	uint32_t l_chunk = has_ext_data ? qlen :
		((opt->chunk_size > qlen || (opt->flag&RI_M_NO_ADAPTIVE)) ? qlen : opt->chunk_size);
	uint32_t max_chunk = has_ext_data ? 1u :
		((opt->flag&RI_M_NO_ADAPTIVE) ? 1u : ((opt->max_num_chunk == 0u) ? UINT32_MAX : opt->max_num_chunk));
	uint32_t s_qs, s_qe = l_chunk;

	uint32_t c_count = 0;
	reg0->n_maps = 0;

	double t = ri_realtime();

	double mean_sum = 0, std_dev_sum = 0;
	uint32_t n_events_sum = 0;

	for (s_qs = c_count = 0; s_qs < qlen && c_count < max_chunk; s_qs += l_chunk, ++c_count) {
		s_qe = s_qs + l_chunk;
		if(s_qe > qlen) s_qe = qlen;
		reg0->ext_s_qs = s_qs; reg0->ext_s_qe = s_qe;

		if (ri_map_one_chunk(s->p->ri, opt,
		                     reg0->ext_chunked ? (const float*)base_sig : (const float*)&(base_sig[s_qs]),
		                     reg0->ext_chunked ? 0u : (uint32_t)(s_qe - s_qs),
		                     reg0, b, &mean_sum, &std_dev_sum, &n_events_sum,
		                     sig->name)) {
			break;
		}
	} double mapping_time = ri_realtime() - t;

	#ifdef PROFILERH
	ri_maptime += mapping_time;
	#endif

	if (c_count > 0 && (s_qs >= qlen || c_count == max_chunk)) --c_count;

	ri_map_finalize(s->p->ri, opt, reg0, b,
	                sig->rid, sig->name, qlen,
	                c_count, l_chunk, mapping_time);

	ri_map_cleanup(reg0, b);

	/* Non-competing time-reversed signal control (5% subsample when stride=20):
	 * maps reversed post-trim signal body against the same decoy-free index without
	 * competing with any real gene or altering any PAF output. */
	int run_rev_ctrl = 0;
	if ((s->p->ri->flag & RI_I_RNA) && opt->rna_qc_rev_stride != 0 && !has_ext_data && !reg0->ext_chunked && qlen >= 400u) {
		if (opt->rna_qc_rev_stride < 0) {
			uint32_t st = (sig->rid < 20000u) ? 10u : 200u;
			run_rev_ctrl = ((sig->rid % st) == 0u);
		} else {
			run_rev_ctrl = ((sig->rid % (uint32_t)opt->rna_qc_rev_stride) == 0u);
		}
	}
	if (run_rev_ctrl) {
		float *rev_sig = (float*)malloc((size_t)qlen * sizeof(float));
		if (rev_sig) {
			for (uint32_t rj = 0; rj < qlen; ++rj) rev_sig[rj] = base_sig[qlen - 1u - rj];
			ri_reg1_t rreg;
			memset(&rreg, 0, sizeof(ri_reg1_t));
			double rm_sum = 0.0, rs_sum = 0.0;
			uint32_t rn_ev = 0, rcc = 0, rqs = 0, rqe = l_chunk;
			for (rqs = rcc = 0; rqs < qlen && rcc < max_chunk; rqs += l_chunk, ++rcc) {
				rqe = rqs + l_chunk;
				if (rqe > qlen) rqe = qlen;
				if (ri_map_one_chunk(s->p->ri, opt, (const float*)&rev_sig[rqs],
				                     (uint32_t)(rqe - rqs), &rreg, b,
				                     &rm_sum, &rs_sum, &rn_ev, NULL)) {
					break;
				}
			}
			if (rcc > 0 && (rqs >= qlen || rcc == max_chunk)) --rcc;
			ri_map_finalize(s->p->ri, opt, &rreg, b, sig->rid, NULL, qlen, rcc, l_chunk, 0.0);
			reg0->rev_ctrl_tested = 1;
			if (rreg.n_maps > 0 && rreg.maps && rreg.maps[0].mapped && rreg.maps[0].mapq > 0)
				reg0->rev_ctrl_called = 1;
			if (rreg.maps) {
				uint32_t rm_n = (rreg.n_maps > 0) ? rreg.n_maps : 1u;
				for (uint32_t rm = 0; rm < rm_n; ++rm)
					if (rreg.maps[rm].tags) free(rreg.maps[rm].tags);
				free(rreg.maps);
				rreg.maps = NULL;
			}
			ri_map_cleanup(&rreg, b);
			free(rev_sig);
		}
	}

#ifndef NPOD5RH
	if (fused_pod5) sig->sig = NULL;
#endif
}

/* Live streaming wrappers: expose static functions for rlive.cpp */
#ifndef NGRPCRH
void ri_map_worker_for(void *data, long i, int tid) { map_worker_for(data, i, tid); }
ri_tbuf_t *ri_tbuf_init_live(void) { return ri_tbuf_init(); }
void ri_tbuf_destroy_live(ri_tbuf_t *b) { ri_tbuf_destroy(b); }
#endif

#ifndef NPOD5RH
#define RI_POD5_MAX_OPEN_FILES 64

static void ri_step_free_pod5(step_mt *s)
{
	if (!s) return;
	for (size_t i = 0; i < s->pod5_done_batches.n; ++i)
		if (pod5_free_read_batch(s->pod5_done_batches.a[i]) != POD5_OK)
			fprintf(stderr, "[WARN] failed to release a pod5 read batch\n");
	free(s->pod5_done_batches.a);
	s->pod5_done_batches.a = NULL; s->pod5_done_batches.n = s->pod5_done_batches.m = 0;
	for (size_t i = 0; i < s->n_pod5_done_fp; ++i) ri_sig_close(s->pod5_done_fp[i]);
	free(s->pod5_done_fp);
	s->pod5_done_fp = NULL; s->n_pod5_done_fp = 0;
	free(s->pod5_pend); s->pod5_pend = NULL;
	free(s->pod5_is_pend); s->pod5_is_pend = NULL;
}
#endif

#ifndef NSLOW5RH
typedef struct {
	ri_slow5_pending_t *pend;
	ri_sig_t **sig;
	int no_sig_filter;
	uint32_t max_sig_len;
} ri_slow5_decode_job_t;

static void ri_slow5_decode_worker(void *data, long i, int tid)
{
	ri_slow5_decode_job_t *job = (ri_slow5_decode_job_t*)data;
	(void)tid;
	ri_slow5_decode_rec(&job->pend[i]);
}

static void ri_slow5_calibrate_worker(void *data, long i, int tid)
{
	ri_slow5_decode_job_t *job = (ri_slow5_decode_job_t*)data;
	(void)tid;
	ri_slow5_calibrate(&job->pend[i], job->sig[i], job->no_sig_filter, job->max_sig_len);
}

#define RI_SLOW5_MAX_OPEN_FILES 64

static void ri_slow5_flush(int n_threads, ri_slow5_pending_t *pend, ri_sig_t **pend_sig, size_t *n_pend,
                           ri_sig_file_t **done_fp, size_t *n_done_fp, int no_sig_filter, uint32_t max_sig_len)
{
	if (*n_pend > 0) {
		ri_slow5_decode_job_t job;
		job.pend = pend; job.sig = pend_sig; job.no_sig_filter = no_sig_filter; job.max_sig_len = max_sig_len;
		const int nt = n_threads > 0 ? n_threads : 1;
		kt_for(nt, ri_slow5_decode_worker, &job, (long)*n_pend);
		for (size_t i = 0; i < *n_pend; ++i) {
			ri_sig_t *s = pend_sig[i];
			s->name = strdup(pend[i].rec->read_id);
			s->sig = (float*)malloc((size_t)ri_slow5_sig_capacity(&pend[i], max_sig_len) * sizeof(float));
			if (!s->name || !s->sig) { fprintf(stderr, "[ERROR] failed to allocate signal of read %s\n", pend[i].rec->read_id); exit(EXIT_FAILURE); }
		}
		kt_for(nt, ri_slow5_calibrate_worker, &job, (long)*n_pend);
	}
	for (size_t i = 0; i < *n_done_fp; ++i) ri_sig_close(done_fp[i]);
	*n_pend = 0; *n_done_fp = 0;
}
#endif

static inline int64_t ri_file_size(const char *path)
{
	struct stat st;
	return (path && stat(path, &st) == 0 && st.st_size > 0) ? (int64_t)st.st_size : 0;
}

static int ri_pl_open_next(pipeline_mt *pl)
{
	/* Commit the completed file's on-disk byte count before advancing */
	pl->cur_file_base += pl->cur_file_size;
	pl->cur_file_size = 0;
	pl->cur_file_consumed = 0;
	__atomic_store_n(&pl->bytes_consumed, pl->cur_file_base, __ATOMIC_RELEASE);

	if (pl->cur_f < pl->n_f) {
		const char *path = pl->f[pl->cur_f++];
		pl->fp = open_sig_stream(path, pl->io_n_threads);
		if (pl->fp) {
			pl->cur_file_size = ri_file_size(path);
			__atomic_fetch_add(&pl->n_files_opened, 1, __ATOMIC_RELEASE);
			return 0;
		}
		return -1;
	}
	while (pl->cur_fp < pl->n_fp) {
		if (pl->f) {
			for (int i = 0; i < pl->n_f; ++i)
				if (pl->f[i]) { free(pl->f[i]); pl->f[i] = NULL; }
			free(pl->f); pl->f = NULL;
		}
		pl->n_f = 0; pl->cur_f = 0;
		ri_char_v fnames = {0,0,0};
		rh_kv_resize(char*, 0, fnames, 256);
		find_sfiles(pl->fn[pl->cur_fp++], &fnames);
		pl->f = fnames.a;
		pl->n_f = fnames.n;
		if (!fnames.n) { pl->fp = NULL; return -1; }
		const char *path = pl->f[pl->cur_f++];
		pl->fp = open_sig_stream(path, pl->io_n_threads);
		if (pl->fp) {
			pl->cur_file_size = ri_file_size(path);
			__atomic_fetch_add(&pl->n_files_opened, 1, __ATOMIC_RELEASE);
			return 0;
		}
		return -1;
	}
	pl->fp = NULL;
	return -1;
}

static ri_sig_t** ri_sig_read_frag_fused(pipeline_mt *pl,
										 int64_t chunk_size,
										 step_mt *st,
										 int *n_)
{
	*n_ = 0;
	if (pl->n_fp < 1) return 0;

	if (!pl->fp && ri_pl_open_next(pl) != 0) return 0;

	int64_t size = 0;
	rhsig_v rsigv = {0,0,0};
	rh_kv_resize(ri_sig_t*, 0, rsigv, 4000);

	const int no_sig_filter = ((pl->opt->ext_peaks || pl->opt->ext_events || pl->opt->ext_peaks_index || pl->opt->ext_events_index) && !pl->opt->ext_events_pos) ? 1 : 0;
	const uint32_t max_sig_len = 0u; /* always materialize full read length for exact PAF column 2 parity */
	st->no_sig_filter = no_sig_filter;
	st->max_sig_len = max_sig_len;

#ifndef NPOD5RH
	size_t m_pend = 0;
	ri_pod5_pending_t *pend = 0;
	uint8_t *is_pend = 0;
	ri_pod5_batch_v done_batches = {0,0,0};
	size_t n_done_fp = 0, m_done_fp = 0;
	ri_sig_file_t **done_fp = 0;
#endif
#ifndef NSLOW5RH
	size_t n_s5 = 0, m_s5 = 0;
	ri_slow5_pending_t *s5_pend = 0;
	ri_sig_t **s5_sig = 0;
	size_t n_s5_done = 0, m_s5_done = 0;
	ri_sig_file_t **s5_done = 0;
#endif

	while (pl->fp) {
		while (pl->fp && pl->fp->cur_read == pl->fp->num_read) {
#ifndef NPOD5RH
			if (pl->fp->pp) {
				if (n_done_fp == m_done_fp) {
					m_done_fp = m_done_fp ? m_done_fp << 1 : 8;
					done_fp = (ri_sig_file_t**)realloc(done_fp, m_done_fp * sizeof(ri_sig_file_t*));
				}
				done_fp[n_done_fp++] = pl->fp;
				pl->fp = NULL;
				/* Close large files (or every 64 small files) cleanly BEFORE opening the next file to bound RSS/FDs */
				if (rsigv.n > 0 && (n_done_fp >= RI_POD5_MAX_OPEN_FILES || size >= (chunk_size >> 1)))
					goto batch_done;
				if (rsigv.n == 0 && n_done_fp >= RI_POD5_MAX_OPEN_FILES) {
					for (size_t di = 0; di < done_batches.n; ++di) pod5_free_read_batch(done_batches.a[di]);
					done_batches.n = 0;
					for (size_t di = 0; di < n_done_fp; ++di) ri_sig_close(done_fp[di]);
					n_done_fp = 0;
				}
			} else
#endif
#ifndef NSLOW5RH
			if (pl->fp->sp && !pl->fp->slow5_batch) {
				if (n_s5_done == m_s5_done) {
					m_s5_done = m_s5_done ? m_s5_done << 1 : 8;
					s5_done = (ri_sig_file_t**)realloc(s5_done, m_s5_done * sizeof(ri_sig_file_t*));
				}
				s5_done[n_s5_done++] = pl->fp;
				pl->fp = NULL;
				if (n_s5_done >= RI_SLOW5_MAX_OPEN_FILES)
					ri_slow5_flush(pl->n_threads, s5_pend, s5_sig, &n_s5, s5_done, &n_s5_done, no_sig_filter, max_sig_len);
			} else
#endif
			{
				ri_sig_close(pl->fp);
				pl->fp = NULL;
			}
			if (ri_pl_open_next(pl) != 0) break;
		}

		if (!pl->fp || pl->fp->cur_read == pl->fp->num_read) break;

#ifndef NPOD5RH
		if (pl->fp->pp) {
			size_t idx = rsigv.n;
			if (idx >= m_pend) {
				size_t old_m = m_pend;
				while (idx >= m_pend) m_pend = m_pend ? m_pend << 1 : 4096;
				pend = (ri_pod5_pending_t*)realloc(pend, m_pend * sizeof(ri_pod5_pending_t));
				is_pend = (uint8_t*)realloc(is_pend, m_pend * sizeof(uint8_t));
				memset(is_pend + old_m, 0, m_pend - old_m);
			}
			if (ri_pod5_next_pending(pl->fp, &pend[idx], &done_batches) != 0) continue;
			uint64_t n_samp = pend[idx].num_samples;
			ri_sig_t *s = (ri_sig_t*)calloc(1, sizeof(ri_sig_t));
			s->name = strdup(pend[idx].read_id);
			s->sig = NULL; /* decoded in fused Step 1 into thread-local L2 buffer */
			is_pend[idx] = 1;
			rh_kv_push(ri_sig_t*, 0, rsigv, s);
			size += (int64_t)n_samp;
			if (pl->cur_file_size > 0 && pl->fp->num_read > 0) {
				double frac = ((double)pl->fp->cur_read +
				               (pl->fp->pod5_row_count ? (double)pl->fp->pod5_row / (double)pl->fp->pod5_row_count : 0.0))
				              / (double)pl->fp->num_read;
				if (frac > 1.0) frac = 1.0;
				__atomic_store_n(&pl->bytes_consumed, pl->cur_file_base + (int64_t)(frac * (double)pl->cur_file_size), __ATOMIC_RELEASE);
			}
			if (size >= chunk_size) break;
			continue;
		}
#endif
#ifndef NSLOW5RH
		if (pl->fp->sp && !pl->fp->slow5_batch) {
			if (n_s5 == m_s5) {
				m_s5 = m_s5 ? m_s5 << 1 : 4096;
				s5_pend = (ri_slow5_pending_t*)realloc(s5_pend, m_s5 * sizeof(ri_slow5_pending_t));
				s5_sig = (ri_sig_t**)realloc(s5_sig, m_s5 * sizeof(ri_sig_t*));
			}
			if (ri_slow5_next_pending(pl->fp, &s5_pend[n_s5]) != 0) continue;
			ri_sig_t *s = (ri_sig_t*)calloc(1, sizeof(ri_sig_t));
			int64_t rec_bytes = (int64_t)s5_pend[n_s5].bytes;
			size += rec_bytes;
			pl->cur_file_consumed += rec_bytes;
			if (pl->cur_file_size > 0 && pl->cur_file_consumed > pl->cur_file_size) pl->cur_file_consumed = pl->cur_file_size;
			__atomic_store_n(&pl->bytes_consumed, pl->cur_file_base + pl->cur_file_consumed, __ATOMIC_RELEASE);
			s5_sig[n_s5++] = s;
			rh_kv_push(ri_sig_t*, 0, rsigv, s);
			if (size >= chunk_size) break;
			continue;
		}
#endif
		ri_sig_t *s = (ri_sig_t*)calloc(1, sizeof(ri_sig_t));
		rh_kv_push(ri_sig_t*, 0, rsigv, s);
		ri_read_sig(pl->fp, s, 1, no_sig_filter);
		size += s->l_sig;
		if (pl->cur_file_size > 0 && pl->fp->num_read > 0) {
			double frac = (double)pl->fp->cur_read / (double)pl->fp->num_read;
			if (frac > 1.0) frac = 1.0;
			__atomic_store_n(&pl->bytes_consumed, pl->cur_file_base + (int64_t)(frac * (double)pl->cur_file_size), __ATOMIC_RELEASE);
		}

		if (size >= chunk_size) break;
	}

#ifndef NPOD5RH
batch_done:
	st->pod5_pend = pend;
	st->pod5_is_pend = is_pend;
	st->pod5_done_batches = done_batches;
	st->pod5_done_fp = done_fp;
	st->n_pod5_done_fp = n_done_fp;
#endif
#ifndef NSLOW5RH
	ri_slow5_flush(pl->n_threads, s5_pend, s5_sig, &n_s5, s5_done, &n_s5_done, no_sig_filter, max_sig_len);
	free(s5_done); free(s5_pend); free(s5_sig);
#endif

	ri_sig_t** a = 0;
	if (rsigv.n) a = rsigv.a;
	else rh_kv_destroy(rsigv);
	*n_ = rsigv.n;

	return a;
}

static void *map_worker_pipeline(void *shared,
								int step,
								void *in)
{
	int i, k;
    pipeline_mt *p = (pipeline_mt*)shared;
    if (step == 0) { // step 0: read sequences
		if (p->pf_on && __atomic_load_n(&p->pf_done, __ATOMIC_ACQUIRE)) {
			pthread_join(p->pf_tid, 0);
			p->pf_on = 0;
			p->n_threads = p->max_threads; /* reclaim prefetch core cleanly inside -t budget */
		}
		#ifdef PROFILERH
		double file_t = ri_realtime();
		#endif
        step_mt *s;
        s = (step_mt*)calloc(1, sizeof(step_mt));

		if (__atomic_load_n(&p->su_stopped, __ATOMIC_ACQUIRE)) {
			free(s);
			return 0;
		}

		s->sig = ri_sig_read_frag_fused(p, p->mini_batch_size, s, &s->n_sig);

		#ifdef PROFILERH
		ri_filereadtime += ri_realtime() - file_t;
		#endif

		if (s->n_sig && !__atomic_load_n(&p->su_stopped, __ATOMIC_ACQUIRE)) {
			s->p = p;
			s->su_cut = -1;
			for (i = 0; i < s->n_sig; ++i)
				(*(s->sig[i])).rid = p->n_processed++;
			s->buf = p->tbuf; /* persistent per-thread scratch buffers [0..max_threads-1] */
			s->reg = (ri_reg1_t**)calloc(s->n_sig, sizeof(ri_reg1_t*));
			for(i = 0; i < s->n_sig; ++i)
				s->reg[i] = (ri_reg1_t*)calloc(1, sizeof(ri_reg1_t));

			/* Indexed batch loading: collect this batch's read_ids and load only their
			 * external peaks/events from disk. The per-batch khashes are freed in step 2. */
			if (p->opt->ext_peaks_index || p->opt->ext_events_index) {
				char **rids = (char**)malloc(s->n_sig * sizeof(char*));
				for (i = 0; i < s->n_sig; i++) rids[i] = s->sig[i] ? s->sig[i]->name : NULL;
				if (p->opt->ext_peaks_index)
					s->batch_ext_peaks  = ri_batch_load_ext_peaks (p->opt->ext_peaks_index,  rids, s->n_sig);
				if (p->opt->ext_events_index)
					s->batch_ext_events = ri_batch_load_ext_events(p->opt->ext_events_index, rids, s->n_sig);
				free(rids);
				/* Build the shallow-copy opt with ext_peaks/events pointing at the batch caches. */
				s->batch_opt = *p->opt;
				s->batch_opt.ext_peaks  = s->batch_ext_peaks;
				s->batch_opt.ext_events = s->batch_ext_events;
			}

			return s;
		} else if(s){
			if(s->sig) {
				for (i = 0; i < s->n_sig; ++i) {
					ri_sig_t *curS = s->sig[i];
					if (!curS) continue;
					if (curS->sig) free(curS->sig);
					if (curS->name) free(curS->name);
					free(curS);
				}
				free(s->sig); s->sig = NULL;
			}
#ifndef NPOD5RH
			ri_step_free_pod5(s);
#endif
			free(s); s = NULL;
		}
    } else if (step == 1) { // step 1: map
		step_mt *s = (step_mt*)in;
		#ifdef PROFILERH
		double map_multit = ri_realtime();
		#endif
		if (__atomic_load_n(&p->su_stopped, __ATOMIC_ACQUIRE)) {
			s->su_cut = 0;
			return in;
		}
		if (p->opt->rna_er_adapt && (p->ri->flag & RI_I_RNA) && p->opt->rna_min_spb > 0.0f) {
			if (!s->batch_ext_peaks && !s->batch_ext_events) s->batch_opt = *p->opt;
			s->use_batch_opt = 1;
			if (!p->rna_er_cal_done) {
				uint32_t wu = (p->opt->rna_er_warmup > 0u) ? p->opt->rna_er_warmup : 2000u;
				uint32_t rem = (p->rna_cal_seen < wu) ? (wu - p->rna_cal_seen) : 0u;
				int n_warm = ((int)rem < s->n_sig) ? (int)rem : s->n_sig;
				float flr = (p->opt->rna_er_floor > 0.0f) ? p->opt->rna_er_floor : 18.0f;
				float brd_def = (p->opt->rna_border_spb > 0.0f) ? p->opt->rna_border_spb : 30.0f;
				s->batch_opt.rna_min_spb = flr;
				s->batch_opt.rna_border_spb = brd_def;
				s->worker_off = 0;
				if (n_warm > 0) kt_for(p->n_threads, map_worker_for, in, n_warm);
				for (int wi = 0; wi < n_warm; ++wi) {
					ri_reg1_t *rg = s->reg[wi];
					if (rg && rg->n_maps > 0 && rg->maps && rg->maps[0].mapped &&
					    (rg->maps[0].mapq >= 30 || (rg->maps[0].tags && strstr(rg->maps[0].tags, "\ttg:Z:") != NULL)) && rg->er_fin >= flr &&
					    (p->opt->rna_spb_max <= 0.0f || rg->er_fin <= p->opt->rna_spb_max)) {
						if (p->rna_cal_n >= p->rna_cal_cap) {
							p->rna_cal_cap = (p->rna_cal_cap == 0u) ? 2048u : (p->rna_cal_cap * 2u);
							p->rna_cal_ers = (float*)realloc(p->rna_cal_ers, (size_t)p->rna_cal_cap * sizeof(float));
						}
						p->rna_cal_ers[p->rna_cal_n++] = rg->er_fin;
					}
				}
				p->rna_cal_seen += (uint32_t)n_warm;
				if (p->rna_cal_seen >= wu) {
					if (p->rna_cal_n >= 100u) {
						for (uint32_t g = p->rna_cal_n / 2u; g > 0u; g /= 2u) {
							for (uint32_t ii = g; ii < p->rna_cal_n; ++ii) {
								float tmp = p->rna_cal_ers[ii];
								uint32_t jj = ii;
								while (jj >= g && p->rna_cal_ers[jj - g] > tmp) {
									p->rna_cal_ers[jj] = p->rna_cal_ers[jj - g];
									jj -= g;
								}
								p->rna_cal_ers[jj] = tmp;
							}
						}
						float med = p->rna_cal_ers[p->rna_cal_n / 2u];
						float frac = (p->opt->rna_er_frac > 0.0f && p->opt->rna_er_frac < 1.0f) ? p->opt->rna_er_frac : 0.72f;
						float g_new = frac * med;
						if (g_new < flr) g_new = flr;
						if (g_new > 30.0f) g_new = 30.0f;
						float b_ratio = (p->opt->rna_border_spb > p->opt->rna_min_spb) ? (p->opt->rna_border_spb / p->opt->rna_min_spb) : (30.0f / 27.0f);
						p->rna_eff_er_min = g_new;
						p->rna_eff_er_border = g_new * b_ratio;
						fprintf(stderr, "[M::rna_er_cal] calibrated after %u reads (%u confident, med_er=%.2f): er_min=%.2f er_border=%.2f (adaptive)\n",
						        p->rna_cal_seen, p->rna_cal_n, med, p->rna_eff_er_min, p->rna_eff_er_border);
					} else {
						p->rna_eff_er_min = p->opt->rna_min_spb;
						p->rna_eff_er_border = brd_def;
						fprintf(stderr, "[M::rna_er_cal] fallback after %u reads (%u confident < 100): er_min=%.2f er_border=%.2f (default)\n",
						        p->rna_cal_seen, p->rna_cal_n, p->rna_eff_er_min, p->rna_eff_er_border);
					}
					p->rna_er_cal_done = 1;
				}
				if (n_warm < s->n_sig) {
					s->batch_opt.rna_min_spb = p->rna_eff_er_min;
					s->batch_opt.rna_border_spb = p->rna_eff_er_border;
					s->worker_off = n_warm;
					kt_for(p->n_threads, map_worker_for, in, s->n_sig - n_warm);
					s->worker_off = 0;
				}
			} else {
				s->batch_opt.rna_min_spb = p->rna_eff_er_min;
				s->batch_opt.rna_border_spb = p->rna_eff_er_border;
				s->worker_off = 0;
				kt_for(p->n_threads, map_worker_for, in, s->n_sig);
			}
		} else {
			s->worker_off = 0;
			kt_for(p->n_threads, map_worker_for, in, s->n_sig);
		}
		#ifdef PROFILERH
		ri_maptime_multithread += ri_realtime() - map_multit;
		#endif

		if (p->su) {
			const ri_idx_t *ri = p->ri;
			for (k = 0; k < s->n_sig; ++k) {
				ri_reg1_t *reg0 = s->reg[k];
				int is_mapped = (reg0 && reg0->read_name && reg0->n_maps > 0 &&
				                 reg0->maps && reg0->maps[0].mapped &&
				                 reg0->maps[0].ref_id < ri->n_seq) ? 1 : 0;
				uint32_t ref_id = is_mapped ? reg0->maps[0].ref_id : 0;
				if (is_mapped && (ri->flag & RI_I_RNA)) {
					if (strncmp(ri->seq[ref_id].name, "DECOY_", 6) == 0 || reg0->maps[0].mapq == 0) is_mapped = 0;
				}
				uint32_t nsamp  = s->sig[k] ? s->sig[k]->l_sig : 0;
				if (ri_su_update(p->su, is_mapped, ref_id, nsamp)) {
					s->su_cut = k + 1;
					__atomic_store_n(&p->su_stopped, 1, __ATOMIC_RELEASE);
					__atomic_store_n(&p->pf_stop, 1, __ATOMIC_RELEASE);
					ri_su_print_summary(p->su, stderr);
					break;
				}
			}
		}
		return in;
    } else if (step == 2) { // step 2: output
		// void *km = 0;
        step_mt *s = (step_mt*)in;
		const ri_idx_t *ri = p->ri;
		int emit_n = (s->su_cut >= 0 && s->su_cut < s->n_sig) ? s->su_cut : s->n_sig;
		for (k = 0; k < s->n_sig; ++k) {
			if(s->reg[k]){
				ri_reg1_t* reg0 = s->reg[k];
				if(reg0->read_name){
					if(k < emit_n){
						if (ri->flag & RI_I_RNA) {
							p->rna_tot_reads++;
							if (reg0->passed_er_fin) p->rna_gate_pass++;
							if (reg0->rev_ctrl_tested) { p->rna_rev_tested++; if (reg0->rev_ctrl_called) p->rna_rev_called++; }
							if (reg0->n_maps > 0 && reg0->maps[0].ref_id < ri->n_seq) {
								const char *tn = ri->seq[reg0->maps[0].ref_id].name;
								if (strncmp(tn, "DECOY_", 6) == 0) p->rna_decoy_calls++;
								else if (reg0->maps[0].mapq == 0 && reg0->maps[0].tags && strstr(reg0->maps[0].tags, "\ttg:Z:")) p->rna_group_calls++;
								else p->rna_target_calls++;
							}
						}
						if(reg0->n_maps > 0){
							for(uint32_t m = 0; m < reg0->n_maps; ++m){
								if(reg0->maps[m].ref_id < ri->n_seq){
									uint32_t q_span = (reg0->maps[m].read_end_position > reg0->maps[m].read_start_position)
										? (reg0->maps[m].read_end_position - reg0->maps[m].read_start_position) : 0;
									uint32_t t_span = reg0->maps[m].fragment_length;
									uint32_t paf_ml = (q_span < t_span) ? q_span : t_span;
									uint32_t paf_bl = (q_span > t_span) ? q_span : t_span;
									fprintf(stdout, "%s\t%u\t%u\t%u\t%c\t%s\t%u\t%u\t%u\t%u\t%u\t%u\t%s\n",
										reg0->read_name,
										reg0->maps[m].read_length,
										reg0->maps[m].read_start_position,
										reg0->maps[m].read_end_position,
										reg0->maps[m].rev?'-':'+',
										(ri->flag&RI_I_SIG_TARGET)?ri->sig[reg0->maps[m].ref_id].name:ri->seq[reg0->maps[m].ref_id].name,
										(ri->flag&RI_I_SIG_TARGET)?ri->sig[reg0->maps[m].ref_id].l_sig:ri->seq[reg0->maps[m].ref_id].len,
										reg0->maps[m].fragment_start_position,
										reg0->maps[m].fragment_start_position + reg0->maps[m].fragment_length,
										paf_ml,
										paf_bl,
										reg0->maps[m].mapq,
										reg0->maps[m].tags);
								}
								if(reg0->maps[m].tags) {free(reg0->maps[m].tags); reg0->maps[m].tags = NULL;}
							}
						}else{
							fprintf(stdout, "%s\t%u\t*\t*\t*\t*\t*\t*\t*\t*\t*\t%u\t%s\n",
								reg0->read_name,
								reg0->maps[0].read_length,
								reg0->maps[0].mapq,
								reg0->maps[0].tags);
							if(reg0->maps[0].tags) {free(reg0->maps[0].tags); reg0->maps[0].tags = NULL;}
						}
					}else if(reg0->maps){
						/* Post-stop reads in the triggering batch: free cleanly without emitting PAF lines */
						uint32_t n_free = (reg0->n_maps > 0) ? reg0->n_maps : 1;
						for(uint32_t m = 0; m < n_free; ++m){
							if(reg0->maps[m].tags) {free(reg0->maps[m].tags); reg0->maps[m].tags = NULL;}
						}
					}
				}
				if(reg0->maps){free(reg0->maps); reg0->maps = NULL;}
				free(reg0); s->reg[k] = NULL;
			}
		}
		if (emit_n > 0) fflush(stdout);

		s->buf = NULL; /* persistent p->tbuf freed once in ri_map_file_frag */
		if(s->reg){free(s->reg); s->reg = NULL;}

		/* Free per-batch external segmentation caches (from step 0). */
		if (s->batch_ext_peaks)  { ri_destroy_ext_peaks (s->batch_ext_peaks);  s->batch_ext_peaks  = NULL; }
		if (s->batch_ext_events) { ri_destroy_ext_events(s->batch_ext_events); s->batch_ext_events = NULL; }

		for(int i = 0; i < s->n_sig; ++i){
			ri_sig_t *curS = s->sig[i];
			if(!curS) continue;
			if(curS->sig){free(curS->sig); curS->sig = NULL;}
			if(curS->name){free(curS->name); curS->name = NULL;}
			free(curS); s->sig[i] = NULL;
		}
		if(s->sig){free(s->sig); s->sig = NULL;}
#ifndef NPOD5RH
		ri_step_free_pod5(s);
#endif
		free(s); s = NULL;
	}
    return 0;
}

/* ---- input read-ahead ----------------------------------------------------------------------------------
 * pod5 files are read through mmap page faults, which on NFS can stall even with parallel decode workers,
 * while a plain sequential read() streams files into the OS page cache at full bandwidth. This single thread
 * walks input files in the reader's exact find_sfiles() order and read()s ahead within a bounded sliding
 * window (RI_PREFETCH_AHEAD_FILES and intra-file RI_PREFETCH_AHEAD_BYTES). Enabled only when -t >= 4 and
 * budgeted inside -t (1 prefetch + t-1 fused workers; core reclaimed via pthread_join once prefetch finishes)
 * so total active threads stay strictly <= -t. Output is bit-identical. */
#define RI_PREFETCH_AHEAD_FILES 64
#define RI_PREFETCH_AHEAD_BYTES (2LL << 30)

typedef struct {
	const char **fn;
	int n_fn;
	int64_t *n_opened;       /* &pipeline_mt::n_files_opened */
	int64_t *bytes_consumed; /* &pipeline_mt::bytes_consumed */
	int *stop;               /* &pipeline_mt::pf_stop (atomic) */
	int *done;               /* &pipeline_mt::pf_done (atomic) */
} ri_prefetch_t;

static void *ri_prefetch_worker(void *data)
{
	ri_prefetch_t *pf = (ri_prefetch_t*)data;
	const size_t buf_size = (size_t)4 << 20;
	char *buf = (char*)malloc(buf_size);
	if (buf) {
		int64_t idx = 0, pf_bytes = 0;
		for (int a = 0; a < pf->n_fn && !__atomic_load_n(pf->stop, __ATOMIC_ACQUIRE); ++a) {
			ri_char_v names = {0,0,0};
			find_sfiles(pf->fn[a], &names);
			for (size_t i = 0; i < names.n; ++i, ++idx) {
				int64_t f_len = ri_file_size(names.a[i]);
				for (;;) {
					if (__atomic_load_n(pf->stop, __ATOMIC_ACQUIRE)) break;
					int64_t opened = __atomic_load_n(pf->n_opened, __ATOMIC_ACQUIRE);
					if (idx < opened - 1 || idx < opened + RI_PREFETCH_AHEAD_FILES) break;
					usleep(10000);
				}
				if (__atomic_load_n(pf->stop, __ATOMIC_ACQUIRE)) break;
				if (idx < __atomic_load_n(pf->n_opened, __ATOMIC_ACQUIRE) - 1) {
					pf_bytes += f_len;
					continue;
				}
				int fd = open(names.a[i], O_RDONLY);
				if (fd >= 0) {
					int64_t file_read = 0;
					for (;;) {
						while (!__atomic_load_n(pf->stop, __ATOMIC_ACQUIRE) &&
						       idx >= __atomic_load_n(pf->n_opened, __ATOMIC_ACQUIRE) - 1 &&
						       (pf_bytes - __atomic_load_n(pf->bytes_consumed, __ATOMIC_ACQUIRE)) >= RI_PREFETCH_AHEAD_BYTES) {
							usleep(10000);
						}
						if (__atomic_load_n(pf->stop, __ATOMIC_ACQUIRE) ||
						    idx < __atomic_load_n(pf->n_opened, __ATOMIC_ACQUIRE) - 1) break;
						ssize_t r = read(fd, buf, buf_size);
						if (r <= 0) break;
						pf_bytes += r;
						file_read += r;
					}
					close(fd);
					if (f_len > file_read) pf_bytes += (f_len - file_read);
				} else {
					pf_bytes += f_len;
				}
			}
			for (size_t i = 0; i < names.n; ++i) free(names.a[i]);
			free(names.a);
		}
		free(buf);
	}
	__atomic_store_n(pf->done, 1, __ATOMIC_RELEASE);
	return 0;
}

int ri_map_file(const ri_idx_t *idx,
				const char *fn,
				const ri_mapopt_t *opt,
				int n_threads,
				int io_n_threads)
{
	return ri_map_file_frag(idx, 1, &fn, opt, n_threads, io_n_threads);
}

int ri_map_file_frag(const ri_idx_t *idx,
					int n_segs,
					const char **fn,
					const ri_mapopt_t *opt,
					int n_threads,
					int io_n_threads)
{
	int pl_threads;
	pipeline_mt pl;
	if (n_segs < 1) return -1;
	memset(&pl, 0, sizeof(pipeline_mt));
	pl.n_fp = n_segs;
	pl.n_f = 0; pl.cur_f = 0;
	ri_char_v fnames = {0,0,0};
	rh_kv_resize(char*, 0, fnames, 256);
	find_sfiles(fn[0], &fnames);
	pl.f =  fnames.a;
	pl.io_n_threads = io_n_threads > 1?io_n_threads:1;
	pl.max_threads = (n_threads > 1) ? n_threads : 1;
	pl.n_threads = pl.max_threads;
	pl.mini_batch_size = opt->mini_batch_size;
	pl_threads = 1; /* Fused Step 1: strictly <= n_threads total, zero oversubscription */
	if(!fnames.n || ((pl.fp = open_sig_stream(pl.f[0], pl.io_n_threads)) == 0)){
		for(size_t i = 0; i < fnames.n; ++i)
			if(fnames.a[i]) free(fnames.a[i]);
		rh_kv_destroy(fnames);
		return -1;
	}
	pl.fn = fn;
	pl.n_f = fnames.n;
	pl.cur_fp = 1;
	pl.cur_f = 1;
	pl.n_files_opened = 1; /* pl.f[0] is already open */
	pl.cur_file_base = 0;
	pl.cur_file_size = ri_file_size(pl.f[0]);
	pl.cur_file_consumed = 0;
	pl.bytes_consumed = 0;
	pl.opt = opt, pl.ri = idx;
	pl.su_stopped = 0;
	pl.su = NULL;
	pl.rna_tot_reads = pl.rna_gate_pass = pl.rna_target_calls = pl.rna_group_calls = pl.rna_decoy_calls = 0;

	if (opt->flag & RI_M_SEQUENCEUNTIL) {
		char **seq_names = (char**)calloc(idx->n_seq > 0 ? idx->n_seq : 1, sizeof(char*));
		for (uint32_t i = 0; i < idx->n_seq; ++i)
			seq_names[i] = (idx->flag & RI_I_SIG_TARGET) ? idx->sig[i].name : idx->seq[i].name;
		pl.su = ri_su_init_ex(idx->n_seq, seq_names, opt->su_taxon_map,
		                      opt->t_threshold, opt->su_min_abund, opt->su_alpha,
		                      opt->su_drift_alpha, opt->tmin_reads, opt->ttest_freq,
		                      opt->su_use_samples, (idx->flag & RI_I_RNA) ? 1 : 0);
		free(seq_names);
		if (!pl.su) {
			ri_sig_close(pl.fp);
			for (size_t i = 0; i < fnames.n; ++i) if (fnames.a[i]) free(fnames.a[i]);
			rh_kv_destroy(fnames);
			return -1;
		}
		ri_su_set_mode(pl.su, opt->su_mode, (double)opt->su_tv_tol);
		ri_su_set_drift_margin(pl.su, (double)opt->su_drift_margin);
	}

	pl.tbuf = (ri_tbuf_t**)calloc(pl.max_threads, sizeof(ri_tbuf_t*));
	for (int i = 0; i < pl.max_threads; ++i) pl.tbuf[i] = ri_tbuf_init();

	ri_prefetch_t pf;
	pl.pf_on = 0; pl.pf_stop = 0; pl.pf_done = 0;
	if (n_threads >= 4) {
		pf.fn = fn; pf.n_fn = n_segs;
		pf.n_opened = &pl.n_files_opened;
		pf.bytes_consumed = &pl.bytes_consumed;
		pf.stop = &pl.pf_stop;
		pf.done = &pl.pf_done;
		pl.pf_on = (pthread_create(&pl.pf_tid, 0, ri_prefetch_worker, &pf) == 0);
		if (pl.pf_on) pl.n_threads = n_threads - 1; /* strictly <= n_threads total: 1 prefetch + (t-1) fused workers */
	}

	kt_pipeline(pl_threads, map_worker_pipeline, &pl, 3);

	if (pl.pf_on) {
		__atomic_store_n(&pl.pf_stop, 1, __ATOMIC_RELEASE);
		pthread_join(pl.pf_tid, 0);
		pl.pf_on = 0;
	}
	if (pl.tbuf) {
		for (int i = 0; i < pl.max_threads; ++i) ri_tbuf_destroy(pl.tbuf[i]);
		free(pl.tbuf);
		pl.tbuf = NULL;
	}

	if (pl.rna_cal_ers) { free(pl.rna_cal_ers); pl.rna_cal_ers = NULL; }
	if (pl.su) {
		if (!pl.su->stopped) ri_su_print_summary(pl.su, stderr);
		ri_su_destroy(pl.su);
		pl.su = NULL;
	}
	if ((idx->flag & RI_I_RNA) && pl.rna_tot_reads > 0) {
		uint64_t t_bp = 0, d_bp = 0;
		for (uint32_t si = 0; si < idx->n_seq; ++si) {
			if (idx->seq[si].name && strncmp(idx->seq[si].name, "DECOY_", 6) == 0) d_bp += idx->seq[si].len;
			else t_bp += idx->seq[si].len;
		}
		double dec_ratio = (t_bp > 0) ? ((double)d_bp / (double)t_bp) : 0.0;
		double pass_pct = 100.0 * (double)pl.rna_gate_pass / (double)pl.rna_tot_reads;
		double cr_pass = (pl.rna_gate_pass > 0) ? (100.0 * (double)pl.rna_target_calls / (double)pl.rna_gate_pass) : 0.0;
		double cr_pass_all = (pl.rna_gate_pass > 0) ? (100.0 * (double)(pl.rna_target_calls + pl.rna_group_calls) / (double)pl.rna_gate_pass) : 0.0;
		double est_fdr = (dec_ratio > 0.0 && pl.rna_target_calls > 0) ? (100.0 * ((double)pl.rna_decoy_calls / dec_ratio) / (double)pl.rna_target_calls) : -1.0;
		double rev_rate = (pl.rna_rev_tested > 0) ? (100.0 * (double)pl.rna_rev_called / (double)pl.rna_rev_tested) : -1.0;
		double fwd_rate = (pl.rna_tot_reads > 0) ? (100.0 * (double)pl.rna_target_calls / (double)pl.rna_tot_reads) : 0.0;
		double rev_est_err = (rev_rate >= 0.0 && fwd_rate > 0.0) ? (100.0 * rev_rate / fwd_rate) : -1.0;
		if (rev_est_err > 100.0) rev_est_err = 100.0;
		double rev_lo_pct = 0.0;
		if (pl.rna_rev_tested > 0 && pl.rna_rev_called > 0) {
			double n_r = (double)pl.rna_rev_tested, p_r = (double)pl.rna_rev_called / n_r;
			double z2 = 1.95996398 * 1.95996398;
			double den = 1.0 + z2 / n_r;
			double mid = (p_r + z2 / (2.0 * n_r)) / den;
			double hw = (1.95996398 / den) * sqrt(p_r * (1.0 - p_r) / n_r + z2 / (4.0 * n_r * n_r));
			rev_lo_pct = 100.0 * ((mid - hw > 0.0) ? (mid - hw) : 0.0);
		}
		double rev_err_lo = (fwd_rate > 0.0) ? (100.0 * rev_lo_pct / fwd_rate) : 0.0;
		fprintf(stderr, "[M::rna_qc] total_reads=%llu gate_pass=%llu (%.2f%%) target_calls=%llu group_calls=%llu (call_rate_per_pass=%.2f%% all=%.2f%%) rev_ctrl=%llu/%llu (random_unrelated=%.2f%%, est_unrelated_err=%.2f%%, lb95=%.2f%%) decoy_calls=%llu est_fdr=%.2f%%\n",
		        (unsigned long long)pl.rna_tot_reads, (unsigned long long)pl.rna_gate_pass, pass_pct,
		        (unsigned long long)pl.rna_target_calls, (unsigned long long)pl.rna_group_calls,
		        cr_pass, cr_pass_all,
		        (unsigned long long)pl.rna_rev_called, (unsigned long long)pl.rna_rev_tested, rev_rate, rev_est_err, rev_err_lo,
		        (unsigned long long)pl.rna_decoy_calls, est_fdr);
		if (pl.rna_gate_pass >= 500 && cr_pass_all < 20.0) {
			fprintf(stderr, "[W::rna_qc] LOW CALL RATE: only %.1f%% of %llu gate-passing reads called (<20.0%%) — check library/reference match (e.g., degraded, rRNA/small-RNA, or wrong species)\n",
			        cr_pass_all, (unsigned long long)pl.rna_gate_pass);
		}
		if (pl.rna_rev_tested >= 100 && pl.rna_rev_called >= 5 && rev_err_lo >= 10.0) {
			fprintf(stderr, "[W::rna_qc] elevated random unrelated-signal hit rate (%.1f%% [95%% LB %.1f%%] from %llu/%llu reversed-signal controls; note: measures random unrelated hits, not paralog confusion)\n",
			        rev_est_err, rev_err_lo, (unsigned long long)pl.rna_rev_called, (unsigned long long)pl.rna_rev_tested);
		}
	}

	#ifdef PROFILERH
	fprintf(stderr, "\n[M::%s] File read: %.6f sec; Signal-to-event: %.6f sec; Sketching: %.6f sec; Seeding: %.6f sec (of which sorting: %6f sec); Chaining: %.6f sec (of which sorting: %6f sec); Mapping: %.6f sec; Mapping (multi-threaded): %.6f sec\n", __func__, ri_filereadtime, ri_signaltime, ri_sketchtime, ri_seedtime, ri_seedsorttime, ri_chaintime, ri_chainsorttime, ri_maptime, ri_maptime_multithread);
	#endif

	if (pl.fp) {
		ri_sig_close(pl.fp);
		pl.fp = NULL;
	}
	if (pl.f) {
		for (int i = 0; i < pl.n_f; ++i)
			if (pl.f[i]) free(pl.f[i]);
		free(pl.f);
		pl.f = NULL;
	}

	return 0;
}