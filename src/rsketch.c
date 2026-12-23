#include "rsketch.h"
#include <assert.h>
#include "rh_kvec.h"
#include <math.h>
#include <float.h>

static inline uint64_t hash64(uint64_t key, uint64_t mask){
    key = (~key + (key << 21)) & mask; // key = (key << 21) - key - 1;
    key = key ^ key >> 24;
    key = ((key + (key << 3)) + (key << 8)) & mask; // key * 265
    key = key ^ key >> 14;
    key = ((key + (key << 2)) + (key << 4)) & mask; // key * 21
    key = key ^ key >> 28;
    key = (key + (key << 31)) & mask;
    return key;
}

uint32_t dynamic_quantize(float signal,
                          float fine_min,
                          float fine_max,
                          float fine_range,
                          uint32_t n_buckets)
{
    if (n_buckets == 0) return 0;

    float nb_f = (float)n_buckets * fine_range + 0.5f;
    int32_t n_fine_i = (int32_t)nb_f;
    if (n_fine_i < 1) n_fine_i = 1;
    if ((uint32_t)n_fine_i > n_buckets) n_fine_i = (int32_t)n_buckets;
    uint32_t n_fine = (uint32_t)n_fine_i;
    uint32_t n_low  = (n_buckets - n_fine) / 2;
    uint32_t n_high = n_buckets - n_fine - n_low;

    float lo_in = -3.0f, hi_in = 3.0f;
    if (signal < fine_min) {
        if (n_low == 0) return 0;
        float denom = fine_min - lo_in;
        float t = (denom > 0.0f) ? (signal - lo_in) / denom : 0.0f;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
        uint32_t b = (uint32_t)(t * n_low);
        if (b >= n_low) b = n_low - 1;
        return b;
    } else if (signal <= fine_max) {
        float denom = fine_max - fine_min;
        float t = (denom > 0.0f) ? (signal - fine_min) / denom : 0.0f;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
        uint32_t b = (uint32_t)(t * n_fine);
        if (b >= n_fine) b = n_fine - 1;
        return n_low + b;
    } else {
        if (n_high == 0) return n_buckets - 1;
        float denom = hi_in - fine_max;
        float t = (denom > 0.0f) ? (signal - fine_max) / denom : 1.0f;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
        uint32_t b = (uint32_t)(t * n_high);
        if (b >= n_high) b = n_high - 1;
        return n_low + n_fine + b;
    }
}

void ri_sketch_min(void *km,
				   const float* s_values,
				   uint32_t id,
				   int strand,
				   uint32_t len,
				   int diff,
				   int w,
				   int e,
				   uint32_t quant_bit,
				   uint32_t n_buckets,
				   int k,
				   float fine_min,
				   float fine_max,
				   float fine_range,
				   mm128_v *p,
				   short out)
{
	assert(len > 0 && (w > 0 && w < 256) && e*quant_bit <= (64-RI_HASH_SHIFT));
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U<<quant_bit));

	int j, buf_pos, min_pos;
	mm128_t buf[256], min = { UINT64_MAX, UINT64_MAX };

	uint32_t span = k+e-1;

	const uint64_t id_shift = (uint64_t)id<<RI_ID_SHIFT, mask = (1ULL<<32)-1, mask_events = (1ULL<<(quant_bit*e))-1, mask_quant_bit = (1ULL<<quant_bit)-1;

	memset(buf, 0xff, w * 16);
	rh_kv_resize(mm128_t, km, *p, p->n + len/w);

	int sigBufFull = 0;
	uint32_t f_pos, l, sigBufPos = 0;
	uint32_t l_sigpos = 0; //last signal position
	uint32_t f_tmpQuantSignal = 0;
	uint64_t quantVal = 0;

	mm128_t sigBuf[e];
	memset(sigBuf, 0, e*sizeof(mm128_t));

	uint32_t prev_quant_for_diff = UINT32_MAX;

    for (f_pos = l = buf_pos = min_pos = 0; f_pos < len; ++f_pos) {
		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff=-1 disables filtering. */
		if(f_pos > 0 && diff >= 0) {
			int qdiff = (int)f_tmpQuantSignal - (int)prev_quant_for_diff;
			if(qdiff < 0) qdiff = -qdiff;
			if(qdiff <= diff) continue;
		}

		l++;
		mm128_t info = { UINT64_MAX, UINT64_MAX };
		l_sigpos = f_pos;
		prev_quant_for_diff = f_tmpQuantSignal;

		quantVal = (quantVal<<quant_bit|f_tmpQuantSignal)&mask_events;

		sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
		if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}
		sigBuf[sigBufPos].x = hash64(quantVal, mask)<<RI_HASH_SHIFT | span;

		if(!sigBufFull) continue;

		info.x = sigBuf[sigBufPos].x;
		info.y = sigBuf[sigBufPos].y;

		buf[buf_pos] = info; // need to do this here as appropriate buf_pos and buf[buf_pos] are needed below
		if (l == w + e - 1 && min.x != UINT64_MAX) { // special case for the first window - because identical k-mers are not stored yet
			for (j = buf_pos + 1; j < w; ++j)
				if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
			for (j = 0; j < buf_pos; ++j)
				if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
		}
		if (info.x <= min.x) { // a new minimum; then write the old min
			if (l >= w + e && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
			min = info, min_pos = buf_pos;
		} else if (buf_pos == min_pos) { // old min has moved outside the window
			if (l >= w + e - 1 && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
			for (j = buf_pos + 1, min.x = UINT64_MAX; j < w; ++j) // the two loops are necessary when there are identical k-mers
				if (min.x >= buf[j].x) min = buf[j], min_pos = j; // >= is important s.t. min is always the closest e-mer
			for (j = 0; j <= buf_pos; ++j)
				if (min.x >= buf[j].x) min = buf[j], min_pos = j;
			if (l >= w + e - 1 && min.x != UINT64_MAX) { // write identical k-mers
				for (j = buf_pos + 1; j < w; ++j) // these two loops make sure the output is sorted
					if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
				for (j = 0; j <= buf_pos; ++j)
					if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
			}
		}
		if (++buf_pos == w) buf_pos = 0;
    }
	if (min.x != UINT64_MAX)
		rh_kv_push(mm128_t, km, *p, min);
}

void ri_sketch_reg(void *km,
				   const float* s_values,
				   uint32_t id,
				   int strand,
				   uint32_t len,
				   int diff,
				   int e,
				   uint32_t quant_bit,
				   uint32_t n_buckets,
				   int k,
				   float fine_min,
				   float fine_max,
				   float fine_range,
				   mm128_v *p,
				   short out){

	assert(len > 0 && (uint32_t)e*quant_bit <= 64);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U<<quant_bit));

	uint32_t span = k+e-1;

	const uint64_t id_shift = (uint64_t)id<<RI_ID_SHIFT, mask = (1ULL<<32)-1, mask_events = (1ULL<<(quant_bit*e))-1, mask_quant_bit = (1ULL<<quant_bit)-1;

	int sigBufFull = 0;
	uint32_t f_pos = 0, sigBufPos = 0, l_sigpos = 0; //last signal position
	uint32_t f_tmpQuantSignal = 0;
	uint64_t quantVal = 0;

	if(!out && len > span + 1) rh_kv_resize(mm128_t, km, *p, p->n + len - span - 1);

	mm128_t sigBuf[e];
	memset(sigBuf, 0, e*sizeof(mm128_t));

	//First quantization is done here
	l_sigpos = f_pos;
	f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;
	uint32_t prev_quant_for_diff = f_tmpQuantSignal;
	if(out) fprintf(stdout, "%u", f_tmpQuantSignal);
	sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
	if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}
	quantVal = f_tmpQuantSignal&mask_events;
	sigBuf[sigBufPos].x = (hash64(quantVal, mask)<<RI_HASH_SHIFT) | span;
	if(sigBufFull && !out) rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);

    for (f_pos = 1; f_pos < len; ++f_pos) {
		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff=-1 disables filtering. */
		if(diff >= 0) {
			int qdiff = (int)f_tmpQuantSignal - (int)prev_quant_for_diff;
			if(qdiff < 0) qdiff = -qdiff;
			if(qdiff <= diff) continue;
		}

		l_sigpos = f_pos;
		prev_quant_for_diff = f_tmpQuantSignal;
		if(out) fprintf(stdout, ",%u", f_tmpQuantSignal);

		sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
		if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}

		quantVal = (quantVal<<quant_bit|f_tmpQuantSignal)&mask_events;
		sigBuf[sigBufPos].x = (hash64(quantVal, mask)<<RI_HASH_SHIFT) | span;

		if(!sigBufFull) continue;

		if(!out)rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);
    }
}

void ri_sketch_reg_rev(void *km,
					   const float* s_values,
					   uint32_t id,
					   int strand,
					   uint32_t len,
					   int diff,
					   int e,
					   uint32_t quant_bit,
					   uint32_t n_buckets,
					   int k,
					   float fine_min,
				   	   float fine_max,
				   	   float fine_range,
					   mm128_v *p,
					   short out)
{
	assert(len > 0 && (uint32_t)e*quant_bit <= 64-RI_HASH_SHIFT);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U<<quant_bit));

	uint32_t span = k+e-1;
	const uint64_t id_shift = (uint64_t)id<<RI_ID_SHIFT, mask = (1ULL<<32)-1, mask_events = (1ULL<<(quant_bit*e))-1, mask_quant_bit = (1ULL<<quant_bit)-1;

	int sigBufFull = 0, streak = 1;
	uint32_t f_pos = 0, r_pos = len-1, sigBufPos = 0, l_sigpos = 0; //last signal position
	uint32_t f_tmpQuantSignal = 0, r_tmpQuantSignal = 0;
	uint64_t quantVal = 0;

	if(!out && len > span + 1) rh_kv_resize(mm128_t, km, *p, p->n + len - span - 1);

	mm128_t sigBuf[e];
	memset(sigBuf, 0, e*sizeof(mm128_t));

	//First quantization is done here
	l_sigpos = f_pos;
	f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;
	if(out) fprintf(stdout, "%u", f_tmpQuantSignal);
	sigBuf[sigBufPos].y = id_shift | ((uint32_t)(len-f_pos-1))<<RI_POS_SHIFT | strand;
	if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}
	quantVal = f_tmpQuantSignal&mask_events;
	sigBuf[sigBufPos].x = quantVal;
	if(sigBufFull && !out && streak >= e) rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);

    for (f_pos = 1; f_pos < len; ++f_pos) {
		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff=-1 disables filtering. */
		if(diff >= 0) {
			uint32_t prev_q = dynamic_quantize(s_values[l_sigpos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;
			int qdiff = (int)f_tmpQuantSignal - (int)prev_q;
			if(qdiff < 0) qdiff = -qdiff;
			if(qdiff <= diff) {streak = 0; continue;}
		}

		l_sigpos = f_pos;
		if(out) fprintf(stdout, ",%u", f_tmpQuantSignal);

		// sigBuf[sigBufPos].y = id_shift | ((uint32_t)(len-f_pos-1))<<RI_POS_SHIFT | strand;
		sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
		if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}

		quantVal = (quantVal<<quant_bit|f_tmpQuantSignal)&mask_events;
		streak++;
		sigBuf[sigBufPos].x = quantVal;
		
		if(!sigBufFull) continue;

		if(!out && streak >= e)rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);
    }
	if(out) fprintf(stdout, "\n");
}

void ri_sketch(void *km,
               const float* s_values,
               uint32_t id,
               int strand,
               uint32_t len,
               int diff,
               int w,
               int e,
               int n,
               uint32_t quant_bit,
               uint32_t n_buckets,
               int k,
               float fine_min,
               float fine_max,
               float fine_range,
               mm128_v *p,
			   short out)
{
	if(w) ri_sketch_min(km, s_values, id, strand, len, diff, w, e, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, out);
	else ri_sketch_reg(km, s_values, id, strand, len, diff, e, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, out);
}

void ri_sketch_rev(void *km,
				   const float* s_values,
				   uint32_t id,
				   int strand,
				   uint32_t len,
				   int diff,
				   int w,
				   int e,
				   int n,
				   uint32_t quant_bit,
				   uint32_t n_buckets,
				   int k,
				   float fine_min,
               	   float fine_max,
               	   float fine_range,
				   mm128_v *p,
				   short out)
{
	// if(w) ri_sketch_min(km, s_values, id, strand, len, diff, w, e, q, lq, k, p, out);
	ri_sketch_reg_rev(km, s_values, id, strand, len, diff, e, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, out);
}
/* Compute exact piecewise-uniform quantization bucket edges matching dynamic_quantize().
 * Writes n_buckets + 1 edges covering [-3.0, 3.0]. */
static void compute_quant_edges(float fine_min,
                                float fine_max,
                                float fine_range,
                                uint32_t n_buckets,
                                float *edges)
{
	float nb_f = (float)n_buckets * fine_range + 0.5f;
	int32_t n_fine_i = (int32_t)nb_f;
	if (n_fine_i < 1) n_fine_i = 1;
	if ((uint32_t)n_fine_i > n_buckets) n_fine_i = (int32_t)n_buckets;
	uint32_t n_fine = (uint32_t)n_fine_i;
	uint32_t n_low  = (n_buckets - n_fine) / 2;
	uint32_t n_high = n_buckets - n_fine - n_low;

	float lo_in = -3.0f, hi_in = 3.0f;
	uint32_t idx = 0;
	edges[idx++] = lo_in;
	for (uint32_t i = 1; i <= n_low; ++i)
		edges[idx++] = lo_in + (fine_min - lo_in) * (float)i / (float)n_low;
	if (n_low == 0) edges[0] = fine_min;
	for (uint32_t i = 1; i <= n_fine; ++i)
		edges[idx++] = fine_min + (fine_max - fine_min) * (float)i / (float)n_fine;
	for (uint32_t i = 1; i <= n_high; ++i)
		edges[idx++] = fine_max + (hi_in - fine_max) * (float)i / (float)n_high;
}

static inline uint64_t pack_extrema_hash(uint64_t qval,
                                         uint32_t start_typ,
                                         int has_scale_bit,
                                         int scale_id,
                                         uint64_t mask58,
                                         uint32_t span)
{
	uint64_t key = (qval << 1) | (uint64_t)(start_typ & 1U);
	if (has_scale_bit) key = (key << 1) | (uint64_t)(scale_id & 1);
	return (hash64(key, mask58) << RI_HASH_SHIFT) | span;
}

typedef struct {
	float energy;
	uint8_t n_flips;
	uint8_t pos[3];
} probe_cand_t;

/* Ordered Reliability Bits GRAND (ORBGRAND / soft-energy GRAND):
 * Enumerate 1-flip, joint 2-flip, and (if budget >= 4) 3-flip boundary error patterns
 * ordered by exact noise energy sum(margin_j^2) <= tau^2, validating HPC on the full
 * perturbed e-mer (which unlocks correlated adjacent boundary shifts). */
static void emit_margin_probes(void *km,
                                 const uint32_t *q_arr,
                                 const uint32_t *alt_arr,
                                 const float *marg_arr,
                                 int e,
                                 int diff,
                                 uint32_t quant_bit,
                                 int use_extrema_hash,
                                 int8_t first_typ,
                                 int has_scale_bit,
                                 int scale_id,
                                 uint64_t hash_mask,
                                 uint32_t span,
                                 uint64_t info_y,
                                 int budget,
                                 float probe_margin,
                                 mm128_v *p)
{
	if (budget <= 0 || e <= 0 || e > 32) return;
	float tau2 = probe_margin * probe_margin;

	int fidx[32];
	float fmarg[32];
	int nf = 0;
	for (int j = 0; j < e; ++j) {
		if (alt_arr[j] != q_arr[j] && marg_arr[j] <= probe_margin) {
			fidx[nf] = j;
			fmarg[nf] = marg_arr[j];
			++nf;
		}
	}
	if (nf == 0) return;

	/* Insertion sort flippable coordinates by ascending margin */
	for (int i = 1; i < nf; ++i) {
		int ki = fidx[i];
		float km_v = fmarg[i];
		int j = i - 1;
		while (j >= 0 && fmarg[j] > km_v) {
			fidx[j + 1] = fidx[j];
			fmarg[j + 1] = fmarg[j];
			--j;
		}
		fidx[j + 1] = ki;
		fmarg[j + 1] = km_v;
	}

	/* Cap top-6 least reliable coordinates to keep candidate enumeration tiny */
	int top = (nf > 6) ? 6 : nf;
	probe_cand_t cands[64];
	int nc = 0;

	/* Weight-1 flips */
	for (int i = 0; i < top && nc < 64; ++i) {
		float e1 = fmarg[i] * fmarg[i];
		if (e1 <= tau2) {
			cands[nc].energy = e1;
			cands[nc].n_flips = 1;
			cands[nc].pos[0] = (uint8_t)fidx[i];
			++nc;
		}
	}
	/* Weight-2 joint flips */
	for (int i = 0; i < top; ++i) {
		float e1 = fmarg[i] * fmarg[i];
		for (int j = i + 1; j < top && nc < 64; ++j) {
			float e2 = e1 + fmarg[j] * fmarg[j];
			if (e2 <= tau2) {
				cands[nc].energy = e2;
				cands[nc].n_flips = 2;
				cands[nc].pos[0] = (uint8_t)fidx[i];
				cands[nc].pos[1] = (uint8_t)fidx[j];
				++nc;
			}
		}
	}
	/* Weight-3 joint flips when budget >= 4 */
	if (budget >= 4 && top >= 3) {
		for (int i = 0; i < top; ++i) {
			float e1 = fmarg[i] * fmarg[i];
			for (int j = i + 1; j < top; ++j) {
				float e2 = e1 + fmarg[j] * fmarg[j];
				if (e2 > tau2) continue;
				for (int l = j + 1; l < top && nc < 64; ++l) {
					float e3 = e2 + fmarg[l] * fmarg[l];
					if (e3 <= tau2) {
						cands[nc].energy = e3;
						cands[nc].n_flips = 3;
						cands[nc].pos[0] = (uint8_t)fidx[i];
						cands[nc].pos[1] = (uint8_t)fidx[j];
						cands[nc].pos[2] = (uint8_t)fidx[l];
						++nc;
					}
				}
			}
		}
	}

	/* Sort candidates by ascending noise energy */
	for (int i = 1; i < nc; ++i) {
		probe_cand_t cur = cands[i];
		int j = i - 1;
		while (j >= 0 && cands[j].energy > cur.energy) {
			cands[j + 1] = cands[j];
			--j;
		}
		cands[j + 1] = cur;
	}

	uint32_t tmp_q[32];
	int emitted = 0;
	for (int ci = 0; ci < nc && emitted < budget; ++ci) {
		for (int j = 0; j < e; ++j) tmp_q[j] = q_arr[j];
		for (int f = 0; f < cands[ci].n_flips; ++f) {
			uint8_t pj = cands[ci].pos[f];
			tmp_q[pj] = alt_arr[pj];
		}
		if (diff >= 0) {
			int ok = 1;
			for (int j = 1; j < e; ++j) {
				int dq = (int)tmp_q[j] - (int)tmp_q[j - 1];
				if (dq < 0) dq = -dq;
				if (dq <= diff) { ok = 0; break; }
			}
			if (!ok) continue;
		}
		uint64_t qv = 0;
		for (int j = 0; j < e; ++j) qv = (qv << quant_bit) | (uint64_t)tmp_q[j];
		mm128_t pinfo;
		if (use_extrema_hash) {
			pinfo.x = pack_extrema_hash(qv, first_typ, has_scale_bit, scale_id, hash_mask, span);
		} else {
			pinfo.x = (hash64(qv, hash_mask) << RI_HASH_SHIFT) | span;
		}
		uint64_t ptier = (cands[ci].n_flips <= 1) ? 1ULL : 2ULL;
		pinfo.y = info_y | (ptier << 56);
		rh_kv_push(mm128_t, km, *p, pinfo);
		++emitted;
	}
}

void ri_sketch_extrema(void *km,
                       const float *vals,
                       const uint32_t *positions,
                       const int8_t *types,
                       uint32_t id,
                       int strand,
                       uint32_t len,
                       int diff,
                       int w,
                       int e,
                       uint32_t quant_bit,
                       uint32_t n_buckets,
                       int k,
                       float fine_min,
                       float fine_max,
                       float fine_range,
                       int has_scale_bit,
                       int scale_id,
                       int probe_budget,
                       float probe_margin,
                       mm128_v *p)
{
	if (len < (uint32_t)e || e <= 0) return;
	uint32_t extra_bits = 1U + (has_scale_bit ? 1U : 0U);
	assert((uint32_t)e * quant_bit + extra_bits <= 64U - RI_HASH_SHIFT);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U << quant_bit));
	assert(w >= 0 && w < 256);

	uint32_t span = (uint32_t)(k + e - 1);
	if (span >= (1U << RI_HASH_SHIFT)) span = (1U << RI_HASH_SHIFT) - 1;

	const uint64_t id_shift = (uint64_t)id << RI_ID_SHIFT;
	const uint64_t mask58 = (1ULL << (64U - RI_HASH_SHIFT)) - 1ULL;
	const uint64_t mask_events = (e * quant_bit == 64) ? ~0ULL : ((1ULL << (quant_bit * e)) - 1ULL);
	const uint32_t mask_quant_bit = (1U << quant_bit) - 1U;

	/* Fast streaming path with zero extra heap buffers when probe_budget == 0 (indexing and non-probe queries). */
	if (probe_budget <= 0 || n_buckets <= 1) {
		size_t est = (w > 0) ? (len / (uint32_t)w + 4) : (len - (uint32_t)e + 2);
		rh_kv_resize(mm128_t, km, *p, p->n + est);

		uint32_t pos_ring[64];
		uint8_t  typ_ring[64];
		assert(e <= 64);

		mm128_t buf[256], min = { UINT64_MAX, UINT64_MAX };
		int buf_pos = 0, min_pos = 0;
		if (w > 0) memset(buf, 0xff, (size_t)w * sizeof(mm128_t));

		uint32_t ring_pos = 0, kept = 0, prev_q = UINT32_MAX;
		int ring_full = 0;
		uint64_t quantVal = 0;

		for (uint32_t i = 0; i < len; ++i) {
			uint32_t q = dynamic_quantize(vals[i], fine_min, fine_max, fine_range, n_buckets) & mask_quant_bit;
			if (kept > 0 && diff >= 0) {
				int qdiff = (int)q - (int)prev_q;
				if (qdiff < 0) qdiff = -qdiff;
				if (qdiff <= diff) continue;
			}
			prev_q = q;
			++kept;

			quantVal = ((quantVal << quant_bit) | (uint64_t)q) & mask_events;
			pos_ring[ring_pos] = positions[i];
			typ_ring[ring_pos] = (types[i] > 0) ? 1 : 0;
			if (++ring_pos == (uint32_t)e) { ring_full = 1; ring_pos = 0; }
			if (!ring_full) continue;

			uint32_t start_pos = pos_ring[ring_pos];
			uint32_t start_typ = typ_ring[ring_pos];
			mm128_t info;
			info.x = pack_extrema_hash(quantVal, start_typ, has_scale_bit, scale_id, mask58, span);
			info.y = id_shift | ((uint64_t)start_pos << RI_POS_SHIFT) | (uint64_t)strand;

			if (w == 0) {
				rh_kv_push(mm128_t, km, *p, info);
			} else {
				buf[buf_pos] = info;
				if (kept == (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
					for (int j = buf_pos + 1; j < w; ++j)
						if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
					for (int j = 0; j < buf_pos; ++j)
						if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
				}
				if (info.x <= min.x) {
					if (kept >= (uint32_t)(w + e) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
					min = info; min_pos = buf_pos;
				} else if (buf_pos == min_pos) {
					if (kept >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
					min.x = UINT64_MAX;
					for (int j = buf_pos + 1; j < w; ++j)
						if (min.x >= buf[j].x) { min = buf[j]; min_pos = j; }
					for (int j = 0; j <= buf_pos; ++j)
						if (min.x >= buf[j].x) { min = buf[j]; min_pos = j; }
					if (kept >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
						for (int j = buf_pos + 1; j < w; ++j)
							if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
						for (int j = 0; j <= buf_pos; ++j)
							if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
					}
				}
				if (++buf_pos == w) buf_pos = 0;
			}
		}
		if (w > 0 && min.x != UINT64_MAX)
			rh_kv_push(mm128_t, km, *p, min);
		return;
	}

	/* Query-side multi-probe path: emit standard seeds plus boundary-flip probes. */
	float edges[130];
	assert(n_buckets <= 128);
	compute_quant_edges(fine_min, fine_max, fine_range, n_buckets, edges);

	uint32_t *kq    = (uint32_t*)ri_kmalloc(km, (size_t)len * sizeof(uint32_t));
	uint32_t *kalt  = (uint32_t*)ri_kmalloc(km, (size_t)len * sizeof(uint32_t));
	float    *kmarg = (float*)ri_kmalloc(km, (size_t)len * sizeof(float));
	uint32_t *kpos  = (uint32_t*)ri_kmalloc(km, (size_t)len * sizeof(uint32_t));
	uint8_t  *ktyp  = (uint8_t*)ri_kmalloc(km, (size_t)len * sizeof(uint8_t));
	float    *kval  = (float*)ri_kmalloc(km, (size_t)len * sizeof(float));

	uint32_t m = 0, prev_q = UINT32_MAX;
	for (uint32_t i = 0; i < len; ++i) {
		uint32_t q = dynamic_quantize(vals[i], fine_min, fine_max, fine_range, n_buckets) & mask_quant_bit;
		if (m > 0 && diff >= 0) {
			int qdiff = (int)q - (int)prev_q;
			if (qdiff < 0) qdiff = -qdiff;
			if (qdiff <= diff) continue;
		}
		prev_q = q;
		kq[m] = q;
		kpos[m] = positions[i];
		ktyp[m] = (types[i] > 0) ? 1 : 0;
		kval[m] = vals[i];

		float d_lo = (q > 0) ? (vals[i] - edges[q]) : 1e9f;
		float d_hi = (q + 1 < n_buckets) ? (edges[q + 1] - vals[i]) : 1e9f;
		if (d_lo < 0.0f) d_lo = 0.0f;
		if (d_hi < 0.0f) d_hi = 0.0f;
		if (d_hi < d_lo && q + 1 < n_buckets) {
			kalt[m] = q + 1;
			kmarg[m] = d_hi;
		} else if (q > 0) {
			kalt[m] = q - 1;
			kmarg[m] = d_lo;
		} else {
			kalt[m] = q;
			kmarg[m] = 1e9f;
		}
		++m;
	}

	if (m < (uint32_t)e) {
		ri_kfree(km, kq); ri_kfree(km, kalt); ri_kfree(km, kmarg); ri_kfree(km, kpos); ri_kfree(km, ktyp); ri_kfree(km, kval);
		return;
	}

	uint32_t n_mers = m - (uint32_t)e + 1;
	int n_probes_est = (probe_budget > 0) ? probe_budget : 0;
	size_t est = (size_t)n_mers * (size_t)(1 + n_probes_est) + 4;
	rh_kv_resize(mm128_t, km, *p, p->n + est);

	mm128_t buf[256], min = { UINT64_MAX, UINT64_MAX };
	int buf_pos = 0, min_pos = 0;
	if (w > 0) memset(buf, 0xff, (size_t)w * sizeof(mm128_t));

	uint64_t quantVal = 0;
	for (uint32_t idx = 0; idx < m; ++idx) {
		quantVal = ((quantVal << quant_bit) | (uint64_t)kq[idx]) & mask_events;
		uint32_t kept = idx + 1;
		if (kept < (uint32_t)e) continue;

		uint32_t t = kept - (uint32_t)e;
		mm128_t info;
		info.x = pack_extrema_hash(quantVal, ktyp[t], has_scale_bit, scale_id, mask58, span);
		info.y = id_shift | ((uint64_t)kpos[t] << RI_POS_SHIFT) | (uint64_t)strand;

		/* Standard seed (or minimizer) emission */
		if (w == 0) {
			rh_kv_push(mm128_t, km, *p, info);
		} else {
			buf[buf_pos] = info;
			if (kept == (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
				for (int j = buf_pos + 1; j < w; ++j)
					if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
				for (int j = 0; j < buf_pos; ++j)
					if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
			}
			if (info.x <= min.x) {
				if (kept >= (uint32_t)(w + e) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
				min = info; min_pos = buf_pos;
			} else if (buf_pos == min_pos) {
				if (kept >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
				min.x = UINT64_MAX;
				for (int j = buf_pos + 1; j < w; ++j)
					if (min.x >= buf[j].x) { min = buf[j]; min_pos = j; }
				for (int j = 0; j <= buf_pos; ++j)
					if (min.x >= buf[j].x) { min = buf[j]; min_pos = j; }
				if (kept >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
					for (int j = buf_pos + 1; j < w; ++j)
						if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
					for (int j = 0; j <= buf_pos; ++j)
						if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
				}
			}
			if (++buf_pos == w) buf_pos = 0;
		}

		if (probe_budget > 0 && n_buckets > 1) {
			emit_margin_probes(km, kq + t, kalt + t, kmarg + t, e, diff, quant_bit,
			                   1, ktyp[t], has_scale_bit, scale_id, mask58, span,
			                   info.y, probe_budget, probe_margin, p);
		}
	}
	if (w > 0 && min.x != UINT64_MAX)
		rh_kv_push(mm128_t, km, *p, min);

	ri_kfree(km, kq); ri_kfree(km, kalt); ri_kfree(km, kmarg); ri_kfree(km, kpos); ri_kfree(km, ktyp); ri_kfree(km, kval);
}

/* Query-side multi-probe sketching for standard (t-test / external) event streams.
 * Uses the exact same 32-bit hash64 and minimizer rule as ri_sketch_min/ri_sketch_reg
 * so it directly queries unmodified standard .ind indices. */
void ri_sketch_mp(void *km,
                  const float *s_values,
                  uint32_t id,
                  int strand,
                  uint32_t len,
                  int diff,
                  int w,
                  int e,
                  uint32_t quant_bit,
                  uint32_t n_buckets,
                  int k,
                  float fine_min,
                  float fine_max,
                  float fine_range,
                  int probe_budget,
                  float probe_margin,
                  mm128_v *p)
{
	if (probe_budget <= 0) {
		ri_sketch(km, s_values, id, strand, len, diff, w, e, 0, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, 0);
		return;
	}
	if (len < (uint32_t)e || e <= 0) return;
	assert((uint32_t)e * quant_bit <= 64U - RI_HASH_SHIFT);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U << quant_bit) && n_buckets <= 128);
	assert(w >= 0 && w < 256);

	uint32_t span = (uint32_t)(k + e - 1);
	const uint64_t id_shift = (uint64_t)id << RI_ID_SHIFT;
	const uint64_t mask = (1ULL << 32) - 1ULL;
	const uint64_t mask_events = (e * quant_bit == 64) ? ~0ULL : ((1ULL << (quant_bit * e)) - 1ULL);
	const uint32_t mask_quant_bit = (1U << quant_bit) - 1U;

	float edges[130];
	compute_quant_edges(fine_min, fine_max, fine_range, n_buckets, edges);

	uint32_t *kq    = (uint32_t*)ri_kmalloc(km, (size_t)len * sizeof(uint32_t));
	uint32_t *kalt  = (uint32_t*)ri_kmalloc(km, (size_t)len * sizeof(uint32_t));
	float    *kmarg = (float*)ri_kmalloc(km, (size_t)len * sizeof(float));
	uint32_t *kpos  = (uint32_t*)ri_kmalloc(km, (size_t)len * sizeof(uint32_t));

	uint32_t m = 0, prev_q = UINT32_MAX;
	for (uint32_t f_pos = 0; f_pos < len; ++f_pos) {
		uint32_t q = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets) & mask_quant_bit;
		if (f_pos > 0 && diff >= 0) {
			int qdiff = (int)q - (int)prev_q;
			if (qdiff < 0) qdiff = -qdiff;
			if (qdiff <= diff) continue;
		}
		prev_q = q;
		kq[m] = q;
		kpos[m] = f_pos;

		float d_lo = (q > 0) ? (s_values[f_pos] - edges[q]) : 1e9f;
		float d_hi = (q + 1 < n_buckets) ? (edges[q + 1] - s_values[f_pos]) : 1e9f;
		if (d_lo < 0.0f) d_lo = 0.0f;
		if (d_hi < 0.0f) d_hi = 0.0f;
		if (d_hi < d_lo && q + 1 < n_buckets) {
			kalt[m] = q + 1;
			kmarg[m] = d_hi;
		} else if (q > 0) {
			kalt[m] = q - 1;
			kmarg[m] = d_lo;
		} else {
			kalt[m] = q;
			kmarg[m] = 1e9f;
		}
		++m;
	}

	if (m < (uint32_t)e) {
		ri_kfree(km, kq); ri_kfree(km, kalt); ri_kfree(km, kmarg); ri_kfree(km, kpos);
		return;
	}

	uint32_t n_mers = m - (uint32_t)e + 1;
	int n_probes_est = (probe_budget > 0) ? probe_budget : 0;
	size_t est = (size_t)n_mers * (size_t)(1 + n_probes_est) + 4;
	rh_kv_resize(mm128_t, km, *p, p->n + est);

	mm128_t buf[256], min = { UINT64_MAX, UINT64_MAX };
	int buf_pos = 0, min_pos = 0;
	if (w > 0) memset(buf, 0xff, (size_t)w * sizeof(mm128_t));

	uint64_t quantVal = 0;
	for (uint32_t idx = 0; idx < m; ++idx) {
		quantVal = ((quantVal << quant_bit) | (uint64_t)kq[idx]) & mask_events;
		uint32_t kept = idx + 1;
		if (kept < (uint32_t)e) continue;

		uint32_t t = kept - (uint32_t)e;
		mm128_t info;
		info.x = (hash64(quantVal, mask) << RI_HASH_SHIFT) | span;
		info.y = id_shift | ((uint64_t)kpos[t] << RI_POS_SHIFT) | (uint64_t)strand;

		if (w == 0) {
			rh_kv_push(mm128_t, km, *p, info);
		} else {
			buf[buf_pos] = info;
			if (kept == (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
				for (int j = buf_pos + 1; j < w; ++j)
					if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
				for (int j = 0; j < buf_pos; ++j)
					if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
			}
			if (info.x <= min.x) {
				if (kept >= (uint32_t)(w + e) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
				min = info; min_pos = buf_pos;
			} else if (buf_pos == min_pos) {
				if (kept >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
				min.x = UINT64_MAX;
				for (int j = buf_pos + 1; j < w; ++j)
					if (min.x >= buf[j].x) { min = buf[j]; min_pos = j; }
				for (int j = 0; j <= buf_pos; ++j)
					if (min.x >= buf[j].x) { min = buf[j]; min_pos = j; }
				if (kept >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
					for (int j = buf_pos + 1; j < w; ++j)
						if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
					for (int j = 0; j <= buf_pos; ++j)
						if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
				}
			}
			if (++buf_pos == w) buf_pos = 0;
		}

		if (probe_budget > 0 && n_buckets > 1) {
			emit_margin_probes(km, kq + t, kalt + t, kmarg + t, e, diff, quant_bit,
			                   0, 0, 0, 0, mask, span, info.y, probe_budget, probe_margin, p);
		}
	}
	if (w > 0 && min.x != UINT64_MAX)
		rh_kv_push(mm128_t, km, *p, min);

	ri_kfree(km, kq); ri_kfree(km, kalt); ri_kfree(km, kmarg); ri_kfree(km, kpos);
}

#include <pthread.h>

#define RI_MRISK_LUT_N 2048
#define RI_MRISK_LUT_MAX 1.5f
static float g_mrisk_lut[RI_MRISK_LUT_N + 1];
static pthread_once_t g_mrisk_lut_once = PTHREAD_ONCE_INIT;

static void init_mrisk_lut(void)
{
	const float inv_n = RI_MRISK_LUT_MAX / (float)RI_MRISK_LUT_N;
	for (int i = 0; i <= RI_MRISK_LUT_N; ++i) {
		float m = (float)i * inv_n;
		float p_ok = 0.5f * (1.0f + erff(m * 3.5355339f));
		if (p_ok < 0.5f) p_ok = 0.5f;
		g_mrisk_lut[i] = -logf(p_ok);
	}
}

static inline float lookup_mrisk(float m)
{
	if (m <= 0.0f) return g_mrisk_lut[0];
	if (m >= RI_MRISK_LUT_MAX) return 0.0f;
	float x = m * ((float)RI_MRISK_LUT_N / RI_MRISK_LUT_MAX);
	int idx = (int)x;
	if (idx >= RI_MRISK_LUT_N) return 0.0f;
	float frac = x - (float)idx;
	return g_mrisk_lut[idx] + frac * (g_mrisk_lut[idx + 1] - g_mrisk_lut[idx]);
}

static inline void quantize_with_margin(float v, const float *edges, float fine_min, float fine_max, float fine_range,
                                        uint32_t n_buckets, uint32_t mask_quant_bit,
                                        uint32_t *q_out, uint32_t *alt_out, float *marg_out)
{
	uint32_t q = dynamic_quantize(v, fine_min, fine_max, fine_range, n_buckets) & mask_quant_bit;
	*q_out = q;
	float d_lo = (q > 0) ? (v - edges[q]) : 1e9f;
	float d_hi = (q + 1 < n_buckets) ? (edges[q + 1] - v) : 1e9f;
	if (d_lo < 0.0f) d_lo = 0.0f;
	if (d_hi < 0.0f) d_hi = 0.0f;
	if (d_hi < d_lo && q + 1 < n_buckets) {
		*alt_out = q + 1; *marg_out = d_hi;
	} else if (q > 0) {
		*alt_out = q - 1; *marg_out = d_lo;
	} else {
		*alt_out = q; *marg_out = 1e9f;
	}
}

static inline void emit_with_key_minimizer(void *km, mm128_t info, uint64_t key, uint32_t kept, int w, int min_init_offset,
                                           mm128_t *buf, uint64_t *kbuf, int *buf_pos,
                                           mm128_t *min, uint64_t *min_k, int *min_pos, mm128_v *p)
{
	if (w == 0) { rh_kv_push(mm128_t, km, *p, info); return; }
	int bp = *buf_pos;
	buf[bp] = info; kbuf[bp] = key;
	if (kept == (uint32_t)(w + min_init_offset - 1) && *min_k != UINT64_MAX) {
		for (int j = bp + 1; j < w; ++j)
			if (*min_k == kbuf[j] && buf[j].y != min->y) rh_kv_push(mm128_t, km, *p, buf[j]);
		for (int j = 0; j < bp; ++j)
			if (*min_k == kbuf[j] && buf[j].y != min->y) rh_kv_push(mm128_t, km, *p, buf[j]);
	}
	if (key <= *min_k) {
		if (kept >= (uint32_t)(w + min_init_offset) && *min_k != UINT64_MAX) rh_kv_push(mm128_t, km, *p, *min);
		*min = info; *min_k = key; *min_pos = bp;
	} else if (bp == *min_pos) {
		if (kept >= (uint32_t)(w + min_init_offset - 1) && *min_k != UINT64_MAX) rh_kv_push(mm128_t, km, *p, *min);
		*min_k = UINT64_MAX; min->x = UINT64_MAX;
		for (int j = bp + 1; j < w; ++j)
			if (*min_k >= kbuf[j]) { *min = buf[j]; *min_k = kbuf[j]; *min_pos = j; }
		for (int j = 0; j <= bp; ++j)
			if (*min_k >= kbuf[j]) { *min = buf[j]; *min_k = kbuf[j]; *min_pos = j; }
		if (kept >= (uint32_t)(w + min_init_offset - 1) && *min_k != UINT64_MAX) {
			for (int j = bp + 1; j < w; ++j)
				if (*min_k == kbuf[j] && min->y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
			for (int j = 0; j <= bp; ++j)
				if (*min_k == kbuf[j] && min->y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
		}
	}
	if (++bp == w) bp = 0;
	*buf_pos = bp;
}

static inline void emit_with_minimizer(void *km, mm128_t info, uint32_t kept, int w, int min_init_offset,
                                       mm128_t *buf, int *buf_pos, mm128_t *min, int *min_pos, mm128_v *p)
{
	if (w == 0) {
		rh_kv_push(mm128_t, km, *p, info);
		return;
	}
	int bp = *buf_pos;
	buf[bp] = info;
	if (kept == (uint32_t)(w + min_init_offset - 1) && min->x != UINT64_MAX) {
		for (int j = bp + 1; j < w; ++j)
			if (min->x == buf[j].x && buf[j].y != min->y) rh_kv_push(mm128_t, km, *p, buf[j]);
		for (int j = 0; j < bp; ++j)
			if (min->x == buf[j].x && buf[j].y != min->y) rh_kv_push(mm128_t, km, *p, buf[j]);
	}
	if (info.x <= min->x) {
		if (kept >= (uint32_t)(w + min_init_offset) && min->x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, *min);
		*min = info; *min_pos = bp;
	} else if (bp == *min_pos) {
		if (kept >= (uint32_t)(w + min_init_offset - 1) && min->x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, *min);
		min->x = UINT64_MAX;
		for (int j = bp + 1; j < w; ++j)
			if (min->x >= buf[j].x) { *min = buf[j]; *min_pos = j; }
		for (int j = 0; j <= bp; ++j)
			if (min->x >= buf[j].x) { *min = buf[j]; *min_pos = j; }
		if (kept >= (uint32_t)(w + min_init_offset - 1) && min->x != UINT64_MAX) {
			for (int j = bp + 1; j < w; ++j)
				if (min->x == buf[j].x && min->y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
			for (int j = 0; j <= bp; ++j)
				if (min->x == buf[j].x && min->y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
		}
	}
	if (++bp == w) bp = 0;
	*buf_pos = bp;
}

void ri_sketch_extrema_ex(void *km,
                          const float *vals,
                          const uint32_t *positions,
                          const int8_t *types,
                          uint32_t id,
                          int strand,
                          uint32_t len,
                          int diff,
                          int w,
                          int e,
                          uint32_t quant_bit,
                          uint32_t n_buckets,
                          int k,
                          float fine_min,
                          float fine_max,
                          float fine_range,
                          int has_scale_bit,
                          int scale_id,
                          int hash_mode,
                          int tc_quant,
                          int ref_margin_sel,
                          int probe_budget,
                          float probe_margin,
                          const uint8_t *ext_rep,
                          mm128_v *p)
{
	(void)diff;
	/* Type-conditional peak/valley lookup tables calibrated on R10 window-centered extrema:
	 * tc_quant=1: B=4 straddle (minW=0.46, <0.10=31.6%)
	 * tc_quant=2: B=4 eqmass   (minW=0.30, H2=17.8b at e=10)
	 * tc_quant=3: B=5 straddle (minW=0.34, H2=18.3b at e=10)
	 * tc_quant=4: B=6 wider    (minW=0.36, H2=17.9b at e=9)
	 */
	static const float TC_P1[3] = { 0.32f, 0.78f, 1.28f };
	static const float TC_V1[3] = { -1.36f, -0.84f, -0.34f };
	static const float TC_P2[3] = { 0.582f, 0.992f, 1.352f };
	static const float TC_V2[3] = { -1.362f, -1.062f, -0.682f };
	static const float TC_P3[4] = { 0.32f, 0.76f, 1.22f, 1.66f };
	static const float TC_V3[4] = { -1.60f, -1.26f, -0.82f, -0.34f };
	static const float TC_P4[5] = { 0.16f, 0.56f, 0.96f, 1.36f, 1.76f };
	static const float TC_V4[5] = { -1.72f, -1.36f, -0.98f, -0.58f, -0.14f };
	/* RNA004-calibrated joint read+ref tables (Stage 6) */
	static const float TC_P5[3] = { 0.57f, 0.93f, 1.24f };
	static const float TC_V5[3] = { -1.16f, -0.94f, -0.68f };
	static const float TC_P6[4] = { 0.48f, 0.81f, 1.05f, 1.31f };
	static const float TC_V6[4] = { -1.21f, -1.02f, -0.85f, -0.61f };
	static const float TC_P7[3] = { 0.61f, 1.03f, 1.41f };
	static const float TC_V7[3] = { -1.33f, -1.04f, -0.73f };
	static const float TC_P8[4] = { 0.51f, 0.88f, 1.18f, 1.50f };
	static const float TC_V8[4] = { -1.40f, -1.15f, -0.92f, -0.64f };
	static const float TC_P9[3] = { 0.45f, 0.92f, 1.38f };
	static const float TC_V9[3] = { -1.30f, -0.92f, -0.54f };
	static const float TC_P10[4] = { 0.35f, 0.72f, 1.09f, 1.46f };
	static const float TC_V10[4] = { -1.38f, -1.07f, -0.76f, -0.45f };
	static const float TC_P11[3] = { 0.48f, 1.00f, 1.50f };
	static const float TC_V11[3] = { -1.52f, -1.04f, -0.56f };
	const float *tc_pe = NULL, *tc_ve = NULL;
	int tc_B = 0;
	if (tc_quant == 1)      { tc_pe = TC_P1; tc_ve = TC_V1; tc_B = 4; }
	else if (tc_quant == 2) { tc_pe = TC_P2; tc_ve = TC_V2; tc_B = 4; }
	else if (tc_quant == 3) { tc_pe = TC_P3; tc_ve = TC_V3; tc_B = 5; }
	else if (tc_quant == 4) { tc_pe = TC_P4; tc_ve = TC_V4; tc_B = 6; }
	else if (tc_quant == 5) { tc_pe = TC_P5; tc_ve = TC_V5; tc_B = 4; }
	else if (tc_quant == 6) { tc_pe = TC_P6; tc_ve = TC_V6; tc_B = 5; }
	else if (tc_quant == 7) { tc_pe = TC_P7; tc_ve = TC_V7; tc_B = 4; }
	else if (tc_quant == 8) { tc_pe = TC_P8; tc_ve = TC_V8; tc_B = 5; }
	else if (tc_quant == 9) { tc_pe = TC_P9; tc_ve = TC_V9; tc_B = 4; }
	else if (tc_quant == 10) { tc_pe = TC_P10; tc_ve = TC_V10; tc_B = 5; }
	else if (tc_quant == 11) { tc_pe = TC_P11; tc_ve = TC_V11; tc_B = 4; }
	const uint64_t id_shift = (uint64_t)id << RI_ID_SHIFT;
	const uint64_t mask58 = (1ULL << (64U - RI_HASH_SHIFT)) - 1ULL;
	const uint32_t mask_quant_bit = (1U << quant_bit) - 1U;
	float edges[130];
	assert(n_buckets <= 128);
	compute_quant_edges(fine_min, fine_max, fine_range, n_buckets, edges);

	{
		uint32_t need = (hash_mode == 3) ? (uint32_t)(e + 1) : (uint32_t)e;
		if (len < need || e <= 0 || e > 32) return;
		uint32_t span = (uint32_t)(k + e - 1);
		if (span >= (1U << RI_HASH_SHIFT)) span = (1U << RI_HASH_SHIFT) - 1;
		uint32_t n_mers = len - need + 1;

		mm128_t buf[256], min = { UINT64_MAX, UINT64_MAX };
		uint64_t kbuf[256], min_k = UINT64_MAX;
		int buf_pos = 0, min_pos = 0;
		mm128_t blk_best = { UINT64_MAX, UINT64_MAX };
		uint64_t blk_key = UINT64_MAX;
		int blk_cnt = 0;
		if (w > 0) { memset(buf, 0xff, (size_t)w * sizeof(mm128_t)); memset(kbuf, 0xff, (size_t)w * sizeof(uint64_t)); }

		if (ref_margin_sel > 0 && w > 1) pthread_once(&g_mrisk_lut_once, init_mrisk_lut);
		uint32_t wq[32], walt[32];
		float wmarg[32], wv[32];
		uint32_t seg_pos = 0;
		for (uint32_t t = 0; t < n_mers; ++t) {
			if (ext_rep) {
				int has_rep = 0;
				for (uint32_t j = 0; j < need; ++j) {
					if (ext_rep[t + j]) { has_rep = 1; break; }
				}
				if (has_rep) {
					if (ref_margin_sel == 2 && w > 1) {
						if (blk_cnt > 0 && blk_key != UINT64_MAX) rh_kv_push(mm128_t, km, *p, blk_best);
						blk_cnt = 0; blk_key = UINT64_MAX;
					} else if (w > 0 && min.x != UINT64_MAX) {
						rh_kv_push(mm128_t, km, *p, min);
						min.x = min.y = UINT64_MAX; min_k = UINT64_MAX; buf_pos = 0; min_pos = 0;
						memset(buf, 0xff, (size_t)w * sizeof(mm128_t));
						memset(kbuf, 0xff, (size_t)w * sizeof(uint64_t));
					}
					seg_pos = 0;
					continue;
				}
			}
			++seg_pos;
			if (hash_mode == 1 || hash_mode == 2) {
				float sum = 0.0f;
				for (int j = 0; j < e; ++j) sum += vals[t + (uint32_t)j];
				float mu = sum / (float)e;
				float inv_sd = 1.0f;
				if (hash_mode == 2) {
					float var = 0.0f;
					for (int j = 0; j < e; ++j) { float d = vals[t + (uint32_t)j] - mu; var += d * d; }
					inv_sd = 1.0f / sqrtf(var / (float)e + 1e-4f);
				}
				for (int j = 0; j < e; ++j) wv[j] = (vals[t + (uint32_t)j] - mu) * inv_sd;
			} else if (hash_mode == 3) {
				for (int j = 0; j < e; ++j) {
					float dj = vals[t + (uint32_t)j + 1] - vals[t + (uint32_t)j];
					if (dj < 0.0f) dj = -dj;
					wv[j] = dj - 1.8f;
				}
			} else {
				for (int j = 0; j < e; ++j) wv[j] = vals[t + (uint32_t)j];
			}
			uint64_t qv = 0;
			if (tc_B > 0) {
				for (int j = 0; j < e; ++j) {
					const float *te = (types[t + (uint32_t)j] > 0) ? tc_pe : tc_ve;
					int ne = tc_B - 1;
					uint32_t q = 0;
					while ((int)q < ne && wv[j] >= te[q]) ++q;
					wq[j] = q;
					float d_lo = (q > 0) ? (wv[j] - te[q - 1]) : 1e9f;
					float d_hi = ((int)q < ne) ? (te[q] - wv[j]) : 1e9f;
					if (d_lo < 0.0f) d_lo = 0.0f;
					if (d_hi < 0.0f) d_hi = 0.0f;
					if (d_hi < d_lo && (int)q < ne) { walt[j] = q + 1; wmarg[j] = d_hi; }
					else if (q > 0)                 { walt[j] = q - 1; wmarg[j] = d_lo; }
					else                            { walt[j] = q;     wmarg[j] = 1e9f; }
					qv = qv * (uint64_t)tc_B + (uint64_t)q;
				}
			} else {
				for (int j = 0; j < e; ++j) {
					quantize_with_margin(wv[j], edges, fine_min, fine_max, fine_range, n_buckets, mask_quant_bit,
					                     &wq[j], &walt[j], &wmarg[j]);
					qv = (qv << quant_bit) | (uint64_t)wq[j];
				}
			}
			uint8_t typ0 = (types[t] > 0) ? 1 : 0;
			mm128_t info;
			info.x = pack_extrema_hash(qv, typ0, has_scale_bit, scale_id, mask58, span);
			info.y = id_shift | ((uint64_t)positions[t] << RI_POS_SHIFT) | (uint64_t)strand;
			if (ref_margin_sel > 0 && w > 1) {
				float risk = 0.0f;
				for (int j = 0; j < e; ++j) {
					if (wmarg[j] < RI_MRISK_LUT_MAX) risk += lookup_mrisk(wmarg[j]);
				}
				uint32_t risk_u = (uint32_t)(fminf(risk, 100.0f) * 40000000.0f);
				uint64_t sel_key = ((uint64_t)risk_u << 32) | (info.x >> 32);
				if (ref_margin_sel == 2) {
					if (blk_cnt == 0 || sel_key < blk_key) { blk_key = sel_key; blk_best = info; }
					if (++blk_cnt == w) {
						rh_kv_push(mm128_t, km, *p, blk_best);
						blk_cnt = 0; blk_key = UINT64_MAX;
					}
				} else {
					emit_with_key_minimizer(km, info, sel_key, seg_pos, w, 1, buf, kbuf, &buf_pos, &min, &min_k, &min_pos, p);
				}
			} else {
				emit_with_minimizer(km, info, seg_pos, w, 1, buf, &buf_pos, &min, &min_pos, p);
			}
			if (probe_budget > 0 && (tc_B > 1 || n_buckets > 1)) {
				if (tc_B > 0) {
					/* Energy-ordered boundary-flip probing for type-conditional lookup table */
					float tau2 = probe_margin * probe_margin;
					int fidx[32], nf = 0; float fmarg[32];
					for (int j = 0; j < e; ++j) if (walt[j] != wq[j] && wmarg[j] <= probe_margin) { fidx[nf] = j; fmarg[nf] = wmarg[j]; ++nf; }
					for (int i = 1; i < nf; ++i) { int ki = fidx[i]; float kv = fmarg[i]; int j = i - 1; while (j >= 0 && fmarg[j] > kv) { fidx[j+1]=fidx[j]; fmarg[j+1]=fmarg[j]; --j; } fidx[j+1]=ki; fmarg[j+1]=kv; }
					int top = (nf > 6) ? 6 : nf; probe_cand_t cands[64]; int nc = 0;
					for (int i = 0; i < top && nc < 64; ++i) { float e1 = fmarg[i]*fmarg[i]; if (e1 <= tau2) { cands[nc].energy=e1; cands[nc].n_flips=1; cands[nc].pos[0]=(uint8_t)fidx[i]; ++nc; } }
					for (int i = 0; i < top; ++i) { float e1 = fmarg[i]*fmarg[i]; for (int j = i+1; j < top && nc < 64; ++j) { float e2 = e1 + fmarg[j]*fmarg[j]; if (e2 <= tau2) { cands[nc].energy=e2; cands[nc].n_flips=2; cands[nc].pos[0]=(uint8_t)fidx[i]; cands[nc].pos[1]=(uint8_t)fidx[j]; ++nc; } } }
					if (probe_budget >= 4 && top >= 3) {
						for (int i = 0; i < top; ++i) { float e1 = fmarg[i]*fmarg[i]; for (int j = i+1; j < top; ++j) { float e2 = e1 + fmarg[j]*fmarg[j]; if (e2 > tau2) continue; for (int l = j+1; l < top && nc < 64; ++l) { float e3 = e2 + fmarg[l]*fmarg[l]; if (e3 <= tau2) { cands[nc].energy=e3; cands[nc].n_flips=3; cands[nc].pos[0]=(uint8_t)fidx[i]; cands[nc].pos[1]=(uint8_t)fidx[j]; cands[nc].pos[2]=(uint8_t)fidx[l]; ++nc; } } } }
					}
					for (int i = 1; i < nc; ++i) { probe_cand_t cur = cands[i]; int j = i - 1; while (j >= 0 && cands[j].energy > cur.energy) { cands[j+1]=cands[j]; --j; } cands[j+1]=cur; }
					uint32_t tq[32]; int em = 0;
					for (int ci = 0; ci < nc && em < probe_budget; ++ci) {
						for (int j = 0; j < e; ++j) tq[j] = wq[j];
						for (int f = 0; f < cands[ci].n_flips; ++f) tq[cands[ci].pos[f]] = walt[cands[ci].pos[f]];
						uint64_t pqv = 0;
						for (int j = 0; j < e; ++j) pqv = pqv * (uint64_t)tc_B + (uint64_t)tq[j];
						uint64_t ptier = (cands[ci].n_flips <= 1) ? 1ULL : 2ULL;
						mm128_t pinfo; pinfo.x = pack_extrema_hash(pqv, typ0, has_scale_bit, scale_id, mask58, span); pinfo.y = info.y | (ptier << 56);
						rh_kv_push(mm128_t, km, *p, pinfo); ++em;
					}
				} else {
					emit_margin_probes(km, wq, walt, wmarg, e, -1, quant_bit,
					                     1, typ0, has_scale_bit, scale_id, mask58, span,
					                     info.y, probe_budget, probe_margin, p);
				}
			}
		}
		if (ref_margin_sel == 2 && w > 1) {
			if (blk_cnt > 0 && blk_key != UINT64_MAX) rh_kv_push(mm128_t, km, *p, blk_best);
		} else if (w > 0 && min.x != UINT64_MAX) {
			rh_kv_push(mm128_t, km, *p, min);
		}
	}
}

void ri_sketch_extrema_refskip(void *km, const float *vals, const uint32_t *positions,
                               const int8_t *types, uint32_t id, int strand, uint32_t len,
                               int e, uint32_t quant_bit, uint32_t n_buckets, int k,
                               float fine_min, float fine_max, float fine_range,
                               int has_scale_bit, int scale_id, int hash_mode, int tc_quant,
                               float max_swing, const uint8_t *ext_rep, mm128_v *p)
{
	if (e <= 2 || e > 30 || len < (uint32_t)(e + 2)) return;
	static const float TC_P1[3] = { 0.32f, 0.78f, 1.28f };
	static const float TC_V1[3] = { -1.36f, -0.84f, -0.34f };
	static const float TC_P2[3] = { 0.582f, 0.992f, 1.352f };
	static const float TC_V2[3] = { -1.362f, -1.062f, -0.682f };
	static const float TC_P3[4] = { 0.32f, 0.76f, 1.22f, 1.66f };
	static const float TC_V3[4] = { -1.60f, -1.26f, -0.82f, -0.34f };
	static const float TC_P4[5] = { 0.16f, 0.56f, 0.96f, 1.36f, 1.76f };
	static const float TC_V4[5] = { -1.72f, -1.36f, -0.98f, -0.58f, -0.14f };
	static const float TC_P5[3] = { 0.57f, 0.93f, 1.24f };
	static const float TC_V5[3] = { -1.16f, -0.94f, -0.68f };
	static const float TC_P6[4] = { 0.48f, 0.81f, 1.05f, 1.31f };
	static const float TC_V6[4] = { -1.21f, -1.02f, -0.85f, -0.61f };
	static const float TC_P7[3] = { 0.61f, 1.03f, 1.41f };
	static const float TC_V7[3] = { -1.33f, -1.04f, -0.73f };
	static const float TC_P8[4] = { 0.51f, 0.88f, 1.18f, 1.50f };
	static const float TC_V8[4] = { -1.40f, -1.15f, -0.92f, -0.64f };
	static const float TC_P9[3] = { 0.45f, 0.92f, 1.38f };
	static const float TC_V9[3] = { -1.30f, -0.92f, -0.54f };
	static const float TC_P10[4] = { 0.35f, 0.72f, 1.09f, 1.46f };
	static const float TC_V10[4] = { -1.38f, -1.07f, -0.76f, -0.45f };
	static const float TC_P11[3] = { 0.48f, 1.00f, 1.50f };
	static const float TC_V11[3] = { -1.52f, -1.04f, -0.56f };
	const float *tc_pe = NULL, *tc_ve = NULL;
	int tc_B = 0;
	if (tc_quant == 1)      { tc_pe = TC_P1; tc_ve = TC_V1; tc_B = 4; }
	else if (tc_quant == 2) { tc_pe = TC_P2; tc_ve = TC_V2; tc_B = 4; }
	else if (tc_quant == 3) { tc_pe = TC_P3; tc_ve = TC_V3; tc_B = 5; }
	else if (tc_quant == 4) { tc_pe = TC_P4; tc_ve = TC_V4; tc_B = 6; }
	else if (tc_quant == 5) { tc_pe = TC_P5; tc_ve = TC_V5; tc_B = 4; }
	else if (tc_quant == 6) { tc_pe = TC_P6; tc_ve = TC_V6; tc_B = 5; }
	else if (tc_quant == 7) { tc_pe = TC_P7; tc_ve = TC_V7; tc_B = 4; }
	else if (tc_quant == 8) { tc_pe = TC_P8; tc_ve = TC_V8; tc_B = 5; }
	else if (tc_quant == 9) { tc_pe = TC_P9; tc_ve = TC_V9; tc_B = 4; }
	else if (tc_quant == 10) { tc_pe = TC_P10; tc_ve = TC_V10; tc_B = 5; }
	else if (tc_quant == 11) { tc_pe = TC_P11; tc_ve = TC_V11; tc_B = 4; }
	const uint64_t id_shift = (uint64_t)id << RI_ID_SHIFT;
	const uint64_t mask58 = (1ULL << (64U - RI_HASH_SHIFT)) - 1ULL;
	const uint32_t mask_quant_bit = (1U << quant_bit) - 1U;
	float edges[130];
	compute_quant_edges(fine_min, fine_max, fine_range, n_buckets, edges);
	uint32_t span = (uint32_t)(k + e - 1);
	if (span >= (1U << RI_HASH_SHIFT)) span = (1U << RI_HASH_SHIFT) - 1;
	uint32_t n_win = len - (uint32_t)(e + 2) + 1;
	float sub_v[32], wv[32];
	int8_t sub_t[32];
	for (uint32_t t = 0; t < n_win; ++t) {
		if (ext_rep) {
			int has_rep = 0;
			for (int j = 0; j < e + 2; ++j) if (ext_rep[t + (uint32_t)j]) { has_rep = 1; break; }
			if (has_rep) continue;
		}
		/* Find interior adjacent pair (j, j+1) with smallest swing amplitude */
		int best_j = -1;
		float best_sw = 1e9f;
		for (int j = 1; j <= e - 1; ++j) {
			float sw = fabsf(vals[t + (uint32_t)j + 1] - vals[t + (uint32_t)j]);
			if (sw < best_sw) { best_sw = sw; best_j = j; }
		}
		if (best_j < 0 || best_sw > max_swing) continue;
		int out_i = 0;
		for (int j = 0; j < e + 2; ++j) {
			if (j == best_j || j == best_j + 1) continue;
			sub_v[out_i] = vals[t + (uint32_t)j];
			sub_t[out_i] = types[t + (uint32_t)j];
			++out_i;
		}
		if (hash_mode == 1 || hash_mode == 2) {
			float sum = 0.0f;
			for (int j = 0; j < e; ++j) sum += sub_v[j];
			float mu = sum / (float)e;
			float inv_sd = 1.0f;
			if (hash_mode == 2) {
				float var = 0.0f;
				for (int j = 0; j < e; ++j) { float d = sub_v[j] - mu; var += d * d; }
				inv_sd = 1.0f / sqrtf(var / (float)e + 1e-4f);
			}
			for (int j = 0; j < e; ++j) wv[j] = (sub_v[j] - mu) * inv_sd;
		} else {
			for (int j = 0; j < e; ++j) wv[j] = sub_v[j];
		}
		uint64_t qv = 0;
		if (tc_B > 0) {
			for (int j = 0; j < e; ++j) {
				const float *te = (sub_t[j] > 0) ? tc_pe : tc_ve;
				int ne = tc_B - 1;
				uint32_t q = 0;
				while ((int)q < ne && wv[j] >= te[q]) ++q;
				qv = qv * (uint64_t)tc_B + (uint64_t)q;
			}
		} else {
			for (int j = 0; j < e; ++j) {
				uint32_t q0, a0; float m0;
				quantize_with_margin(wv[j], edges, fine_min, fine_max, fine_range, n_buckets, mask_quant_bit, &q0, &a0, &m0);
				qv = (qv << quant_bit) | (uint64_t)q0;
			}
		}
		uint8_t typ0 = (sub_t[0] > 0) ? 1 : 0;
		mm128_t info;
		info.x = pack_extrema_hash(qv, typ0, has_scale_bit, scale_id, mask58, span);
		info.y = id_shift | ((uint64_t)positions[t] << RI_POS_SHIFT) | (uint64_t)strand;
		rh_kv_push(mm128_t, km, *p, info);
	}
}
