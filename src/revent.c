#include "revent.h"
#include "kalloc.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include "rutils.h"

//Some of the functions here are adopted from the Sigmap implementation (https://github.com/haowenz/sigmap/tree/c9a40483264c9514587a36555b5af48d3f054f6f). We have optimized the Sigmap implementation to work with the hash tables efficiently.

typedef struct ri_detect_s {
	int DEF_PEAK_POS;
	float DEF_PEAK_VAL;
	float *sig;
	uint32_t s_len;
	float threshold;
	uint32_t window_length;
	uint32_t masked_to;
	int peak_pos;
	float peak_value;
	int valid_peak;
} ri_detect_t;

static inline void comp_prefix_prefixsq(const float *sig,
										const uint32_t s_len,
										float* prefix_sum,
										float* prefix_sum_square)
{
	assert(s_len > 0);

	prefix_sum[0] = 0.0f;
	prefix_sum_square[0] = 0.0f;
	for (uint32_t i = 0; i < s_len; ++i) {
		prefix_sum[i+1] = prefix_sum[i] + sig[i];
		prefix_sum_square[i+1] = prefix_sum_square[i] + sig[i]*sig[i];
	}
}

static inline float* comp_tstat(void *km,
							 	const float *prefix_sum,
								const float *prefix_sum_square,
								const uint32_t s_len,
								const uint32_t w_len)
{
  	const float eta = FLT_MIN;
	float* tstat = (float*)ri_kcalloc(km, s_len+1, sizeof(float));
	if (s_len < 2*w_len || w_len < 2) return tstat;
	memset(tstat, 0, w_len*sizeof(float));
	
	for (uint32_t i = w_len; i <= s_len - w_len; ++i) {
		float sum1 = prefix_sum[i];
		float sumsq1 = prefix_sum_square[i];
		if (i > w_len) {
			sum1 -= prefix_sum[i - w_len];
			sumsq1 -= prefix_sum_square[i - w_len];
		}
		float sum2 = prefix_sum[i + w_len] - prefix_sum[i];
		float sumsq2 = prefix_sum_square[i + w_len] - prefix_sum_square[i];
		float mean1 = sum1 / w_len;
		float mean2 = sum2 / w_len;
		float combined_var = (sumsq1/w_len - mean1*mean1 + sumsq2/w_len - mean2*mean2)/w_len;
		// Prevent problem due to very small variances
		combined_var = fmaxf(combined_var, eta);
		// t-stat
		//  Formula is a simplified version of Student's t-statistic for the
		//  special case where there are two samples of equal size with
		//  differing variance
		const float delta_mean = mean2 - mean1;
		tstat[i] = fabs(delta_mean) / sqrt(combined_var);
	}
	// fudge boundaries
	memset(tstat+s_len-w_len+1, 0, (w_len)*sizeof(float));

	return tstat;
}

// static inline float calculate_adaptive_peak_height(const float *prefix_sum, const float *prefix_sum_square, uint32_t current_index, uint32_t window_length, float base_peak_height) {
//     // Ensure we don't go beyond signal bounds
//     uint32_t start_index = current_index > window_length ? current_index - window_length : 0;
//     uint32_t end_index = current_index + window_length;

//     float sum = prefix_sum[end_index] - prefix_sum[start_index];
//     float sumsq = prefix_sum_square[end_index] - prefix_sum_square[start_index];
//     float mean = sum / (end_index - start_index);
//     float variance = (sumsq / (end_index - start_index)) - (mean * mean);
//     float stddev = sqrtf(variance);

//     // Example adaptive strategy: Increase peak height in high-variance regions
//     return base_peak_height * (1 + stddev);
// }

static inline uint32_t gen_peaks(ri_detect_t **detectors,
								 const uint32_t n_detectors,
								 const float peak_height,
								 const float *prefix_sum,
								 const float *prefix_sum_square,
								 uint32_t* peaks) {

	uint32_t curInd = 0;
	for (uint32_t i = 0; i < detectors[0]->s_len; i++) {
		for (uint32_t k = 0; k < n_detectors; k++) {
			ri_detect_t *detector = detectors[k];
			if (detector->masked_to >= i) continue;

			float current_value = detector->sig[i];
			// float adaptive_peak_height = calculate_adaptive_peak_height(prefix_sum, prefix_sum_square, i, detector->window_length, peak_height);

			if (detector->peak_pos == detector->DEF_PEAK_POS) {
				// CASE 1: We've not yet recorded any maximum
				if (current_value < detector->peak_value) { // A deeper minimum:
					detector->peak_value = current_value;
				} else if (current_value - detector->peak_value > peak_height) {
					// ...or a qualifying maximum:
					detector->peak_value = current_value;
					detector->peak_pos = i;
					// otherwise, wait to rise high enough to be considered a peak
				}
			} else {
				// CASE 2: In an existing peak, waiting to see if it is good
				if (current_value > detector->peak_value) {
					// Update the peak
					detector->peak_value = current_value;
					detector->peak_pos = i;
				}
				// Tell other detectors no need to check for a peak until a certain point
				if (detector->peak_value > detector->threshold) {
					for(int n_d = k+1; n_d < n_detectors; n_d++){
						detectors[n_d]->masked_to = detector->peak_pos + detectors[0]->window_length;
						detectors[n_d]->peak_pos = detectors[n_d]->DEF_PEAK_POS;
						detectors[n_d]->peak_value = detectors[n_d]->DEF_PEAK_VAL;
						detectors[n_d]->valid_peak = 0;
					}
				}
				// There is a good peak
				if (detector->peak_value - current_value > peak_height && 
					detector->peak_value > detector->threshold) {
					detector->valid_peak = 1;
				}
				// Check if we are now further away from the current peak
				if (detector->valid_peak && (i - detector->peak_pos) > detector->window_length / 2) {
					peaks[curInd++] = detector->peak_pos;
					detector->peak_pos = detector->DEF_PEAK_POS;
					detector->peak_value = current_value;
					detector->valid_peak = 0;
				}
			}
		}
	}

	return curInd;
}

int compare_floats(const void* a, const void* b) {
    const float* da = (const float*) a;
    const float* db = (const float*) b;
    return (*da > *db) - (*da < *db);
}

float calculate_mean_of_filtered_segment(float* segment,
										 const uint32_t segment_length)
{
    // Calculate median and IQR
    qsort(segment, segment_length, sizeof(float), compare_floats); // Assuming compare_floats is already defined
    float q1 = segment[segment_length / 4];
    float q3 = segment[3 * segment_length / 4];
    float iqr = q3 - q1;
    float lower_bound = q1 - iqr;
    float upper_bound = q3 + iqr;

    float sum = 0.0;
    uint32_t count = 0;
    for (uint32_t i = 0; i < segment_length; i++) {
        if (segment[i] >= lower_bound && segment[i] <= upper_bound) {
            sum += segment[i];
            ++count;
        }
    }

    // Return the mean of the filtered segment
    return count > 0 ? sum / count : 0; // Ensure we don't divide by zero
}

/**
 * @brief Generates events from peaks, prefix sums and s_len.
 *
 * @param km Pointer to memory manager.
 * @param sig Pointer to normalized signal array.
 * @param peaks Array of peak positions.
 * @param peak_size Size of peaks array.
 * @param s_len Length of the signal.
 * @param min_seg_len Minimum segment length (skip shorter segments, 0 = no min filter).
 * @param max_seg_len Maximum segment length (skip longer segments).
 * @param n_events Pointer to the number of events generated.
 * @return float* Pointer to the array of generated events.
 */
static inline float* gen_events(void *km,
								float* sig,
								const uint32_t *peaks,
								const uint32_t peak_size,
								const uint32_t s_len,
								const uint32_t min_seg_len,
								const uint32_t max_seg_len,
								uint32_t* n_events)
{
	uint32_t n_ev = 0;

	for (uint32_t pi = 0; pi < peak_size; ++pi)
		if (peaks[pi] > 0 && peaks[pi] < s_len) n_ev++;

	float* events = (float*)ri_kmalloc(km, n_ev*sizeof(float));

	uint32_t start_idx = 0, segment_length = 0, n_written = 0;

	for (uint32_t pi = 0; pi < peak_size && n_written < n_ev; pi++){
		if (!(peaks[pi] > 0 && peaks[pi] < s_len)) continue;

    	segment_length = peaks[pi] - start_idx;
		if (segment_length >= min_seg_len && segment_length < max_seg_len)
			events[n_written++] = calculate_mean_of_filtered_segment(sig + start_idx, segment_length);
		start_idx = peaks[pi];
	}

	if (n_written == 0) {
		ri_kfree(km, events);
		events = NULL;
	} else if (n_written < n_ev) {
		events = (float*)ri_krealloc(km, events, n_written * sizeof(float));
	}

	(*n_events) = n_written;
	return events;
}

float* normalize_signal(void *km,
						const float* sig,
						const uint32_t s_len,
						double* mean_sum,
						double* std_dev_sum,
						uint32_t* n_events_sum,
						uint32_t* n_sig)
{
	double sum = (*mean_sum), sum2 = (*std_dev_sum);
	double mean = 0, std_dev = 0;
	float* events = (float*)ri_kcalloc(km, s_len, sizeof(float));

	for (uint32_t i = 0; i < s_len; ++i) {
		sum += sig[i];
		sum2 += sig[i]*sig[i];
	}

	(*n_events_sum) += s_len;
	(*mean_sum) = sum;
	(*std_dev_sum) = sum2;

	mean = sum/(*n_events_sum);
	double var = sum2/(*n_events_sum) - mean * mean;
	std_dev = var > 0.0 ? sqrt(var) : 0.0;

	float norm_val = 0;
	int k = 0;
	if (std_dev > 0.0) {
		for(uint32_t i = 0; i < s_len; ++i){
			norm_val = (sig[i]-mean)/std_dev;
			if(norm_val < 3 && norm_val > -3) events[k++] = norm_val;
		}
	}

	(*n_sig) = k;

	return events;
}

float* detect_events(void *km,
					 const uint32_t s_len,
					 const float* sig,
					 const uint32_t window_length1,
					 const uint32_t window_length2,
					 const float threshold1,
					 const float threshold2,
					 const float peak_height,
					 const uint32_t min_seg_len,
					 const uint32_t max_seg_len,
					 double* mean_sum,
					 double* std_dev_sum,
					 uint32_t* n_events_sum,
					 uint32_t* n_events)
{
	float* prefix_sum = (float*)ri_kcalloc(km, s_len+1, sizeof(float));
	float* prefix_sum_square = (float*)ri_kcalloc(km, s_len+1, sizeof(float));

	//Normalize the signal
	uint32_t n_signals = 0;
	(*n_events) = 0;
	float* norm_signals = normalize_signal(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum, &n_signals);

	//output the signal
	if(n_signals == 0) {
		ri_kfree(km, prefix_sum);
		ri_kfree(km, prefix_sum_square);
		ri_kfree(km, norm_signals);
		return 0;
	}
	comp_prefix_prefixsq(norm_signals, n_signals, prefix_sum, prefix_sum_square);
	
	float* tstat1 = comp_tstat(km, prefix_sum, prefix_sum_square, n_signals, window_length1);
	float* tstat2 = comp_tstat(km, prefix_sum, prefix_sum_square, n_signals, window_length2);
	ri_detect_t short_detector = {.DEF_PEAK_POS = -1,
								  .DEF_PEAK_VAL = FLT_MAX,
								  .sig = tstat1,
								  .s_len = n_signals,
								  .threshold = threshold1,
								  .window_length = window_length1,
								  .masked_to = 0,
								  .peak_pos = -1,
								  .peak_value = FLT_MAX,
								  .valid_peak = 0};

	ri_detect_t long_detector = {.DEF_PEAK_POS = -1,
								 .DEF_PEAK_VAL = FLT_MAX,
								 .sig = tstat2,
								 .s_len = n_signals,
								 .threshold = threshold2,
								 .window_length = window_length2,
								 .masked_to = 0,
								 .peak_pos = -1,
								 .peak_value = FLT_MAX,
								 .valid_peak = 0};

	uint32_t* peaks = (uint32_t*)ri_kmalloc(km, n_signals * sizeof(uint32_t));
	ri_detect_t *detectors[2] = {&short_detector, &long_detector};
	uint32_t n_peaks = gen_peaks(detectors, 2, peak_height, prefix_sum, prefix_sum_square, peaks);
	ri_kfree(km, tstat1); ri_kfree(km, tstat2); ri_kfree(km, prefix_sum); ri_kfree(km, prefix_sum_square);

	float* events = 0;
	if(n_peaks > 0) events = gen_events(km, norm_signals, peaks, n_peaks, n_signals, min_seg_len, max_seg_len, n_events);
	ri_kfree(km, norm_signals); ri_kfree(km, peaks);

	return events;
}

static float* normalize_signal_robust(void *km,
                                      const float *sig,
                                      const uint32_t s_len,
                                      int norm_mode,
                                      int is_full,
                                      double *mean_sum,
                                      double *std_dev_sum,
                                      uint32_t *n_events_sum,
                                      uint32_t *non_stall_samples_out,
                                      int *regime_reset_out,
                                      int *is_stall_chunk_out,
                                      uint8_t **stall_blk_out,
                                      uint32_t *nb_out,
                                      uint32_t *blk_sz_out);

float* detect_events_with_ext_peaks(void *km,
					 const uint32_t s_len,
					 const float* sig,
					 const uint32_t *ext_peaks,
					 const uint32_t n_ext_peaks,
					 const uint32_t min_seg_len,
					 const uint32_t max_seg_len,
					 double* mean_sum,
					 double* std_dev_sum,
					 uint32_t* n_events_sum,
					 uint32_t* n_events,
					 int norm_mode)
{
	(*n_events) = 0;
	if (n_ext_peaks == 0 || s_len == 0) return 0;

	if (norm_mode > 0) {
		uint32_t *valid = (uint32_t*)ri_kmalloc(km, n_ext_peaks * sizeof(uint32_t));
		uint32_t n_valid = 0;
		for (uint32_t i = 0; i < n_ext_peaks; ++i) {
			if (ext_peaks[i] < s_len) valid[n_valid++] = ext_peaks[i];
		}
		if (n_valid < 2 || valid[n_valid - 1] <= valid[0]) {
			ri_kfree(km, valid);
			return 0;
		}
		uint32_t p_first = valid[0];
		uint32_t p_last  = valid[n_valid - 1];
		uint32_t sub_len = p_last - p_first + 1;

		uint32_t ns_tmp = sub_len;
		int rr_tmp = 0, sc_tmp = 0;
		float *norm_sub = normalize_signal_robust(km, sig + p_first, sub_len, norm_mode, 1,
		                                          mean_sum, std_dev_sum, n_events_sum,
		                                          &ns_tmp, &rr_tmp, &sc_tmp, NULL, NULL, NULL);
		if (!norm_sub) { ri_kfree(km, valid); return 0; }

		uint32_t n_seg_pks = n_valid - 1;
		uint32_t *shifted = (uint32_t*)ri_kmalloc(km, n_seg_pks * sizeof(uint32_t));
		for (uint32_t i = 0; i < n_seg_pks; ++i) shifted[i] = valid[i + 1] - p_first;
		ri_kfree(km, valid);

		float *events = gen_events(km, norm_sub, shifted, n_seg_pks, sub_len, min_seg_len, max_seg_len, n_events);
		ri_kfree(km, norm_sub);
		ri_kfree(km, shifted);
		return events;
	}

	uint32_t n_signals = 0;
	float* norm_signals = normalize_signal(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum, &n_signals);
	if (n_signals == 0) {
		ri_kfree(km, norm_signals);
		return 0;
	}

	double mean = (*mean_sum) / (*n_events_sum);
	double var = (*std_dev_sum) / (*n_events_sum) - mean * mean;
	double std_dev = var > 0.0 ? sqrt(var) : 0.0;
	if (std_dev <= 0.0) {
		ri_kfree(km, norm_signals);
		return 0;
	}

	uint32_t *raw_to_norm = (uint32_t*)ri_kmalloc(km, s_len * sizeof(uint32_t));
	uint32_t k = 0;
	for (uint32_t i = 0; i < s_len; ++i) {
		float norm_val = (float)((sig[i] - mean) / std_dev);
		if (norm_val < 3 && norm_val > -3) {
			raw_to_norm[i] = k++;
		} else {
			raw_to_norm[i] = UINT32_MAX;
		}
	}

	uint32_t *remapped = (uint32_t*)ri_kmalloc(km, n_ext_peaks * sizeof(uint32_t));
	uint32_t n_valid = 0;
	for (uint32_t i = 0; i < n_ext_peaks; ++i) {
		if (ext_peaks[i] < s_len && raw_to_norm[ext_peaks[i]] != UINT32_MAX) {
			remapped[n_valid++] = raw_to_norm[ext_peaks[i]];
		}
	}
	ri_kfree(km, raw_to_norm);

	float* events = 0;
	if (n_valid > 0) events = gen_events(km, norm_signals, remapped, n_valid, n_signals, min_seg_len, max_seg_len, n_events);
	ri_kfree(km, norm_signals);
	ri_kfree(km, remapped);

	return events;
}

/* Iterative O(n) quickselect for float arrays (used for robust median/MAD gating). */
static float ri_quickselect_f(float *a, uint32_t n, uint32_t k)
{
	uint32_t lo = 0, hi = n - 1;
	while (lo < hi) {
		uint32_t mid = lo + ((hi - lo) >> 1);
		if (a[mid] < a[lo]) { float t = a[lo]; a[lo] = a[mid]; a[mid] = t; }
		if (a[hi] < a[lo])  { float t = a[lo]; a[lo] = a[hi];  a[hi]  = t; }
		if (a[mid] < a[hi]) { float t = a[mid]; a[mid] = a[hi]; a[hi] = t; }
		float pivot = a[hi];
		uint32_t i = lo;
		for (uint32_t j = lo; j < hi; ++j) {
			if (a[j] <= pivot) {
				float t = a[i]; a[i] = a[j]; a[j] = t;
				++i;
			}
		}
		float t = a[i]; a[i] = a[hi]; a[hi] = t;
		if (i == k) return a[i];
		else if (k < i) hi = (i > 0) ? (i - 1) : 0;
		else lo = i + 1;
	}
	return a[lo];
}

/* Exact Condat (2013) O(N) 1D total variation denoising. */
void ri_condat_tv1d(const float *input, float *output, uint32_t width, float lambda)
{
	if (width == 0) return;
	if (width == 1 || lambda <= 0.0f) {
		for (uint32_t i = 0; i < width; ++i) output[i] = input[i];
		return;
	}
	uint32_t k = 0, k0 = 0, kplus = 0, kminus = 0;
	double umin = (double)lambda, umax = -(double)lambda;
	double vmin = (double)input[0] - (double)lambda;
	double vmax = (double)input[0] + (double)lambda;
	double twolambda = 2.0 * (double)lambda;
	double minlambda = -(double)lambda;
	for (;;) {
		while (k >= width - 1) {
			if (umin < 0.0) {
				do output[k0++] = (float)vmin; while (k0 <= kminus && k0 < width);
				if (k0 >= width) return;
				k = kminus = kplus = k0;
				vmin = (double)input[k0];
				vmax = vmin + twolambda;
				umin = (double)lambda;
				umax = minlambda;
			} else if (umax > 0.0) {
				do output[k0++] = (float)vmax; while (k0 <= kplus && k0 < width);
				if (k0 >= width) return;
				k = kminus = kplus = k0;
				vmax = (double)input[k0];
				vmin = vmax - twolambda;
				umin = (double)lambda;
				umax = minlambda;
			} else {
				vmin += umin / (double)(k - k0 + 1);
				do output[k0++] = (float)vmin; while (k0 <= k && k0 < width);
				return;
			}
		}
		if ((umin += (double)input[k + 1] - vmin) < minlambda) {
			do output[k0++] = (float)vmin; while (k0 <= kminus);
			k = k0; kminus = kplus = k0;
			vmin = (double)input[k]; vmax = vmin + twolambda;
			umin = (double)lambda; umax = minlambda;
		} else if ((umax += (double)input[k + 1] - vmax) > (double)lambda) {
			do output[k0++] = (float)vmax; while (k0 <= kplus);
			k = k0; kminus = kplus = k0;
			vmax = (double)input[k]; vmin = vmax - twolambda;
			umin = (double)lambda; umax = minlambda;
		} else {
			++k;
			if (umin >= (double)lambda) {
				vmin += (umin - (double)lambda) / (double)((k - k0) + 1);
				umin = (double)lambda;
				kminus = k;
			}
			if (umax <= minlambda) {
				vmax += (umax + (double)lambda) / (double)((k - k0) + 1);
				umax = minlambda;
				kplus = k;
			}
		}
	}
}

/* Streaming O(N) 0D topological persistence extrema extraction.
 * Emits alternating peaks (+1) and valleys (-1) whose prominence >= delta. */
uint32_t ri_persistent_extrema(const float *y,
                               uint32_t n,
                               float delta,
                               uint32_t *pos_out,
                               float *val_out,
                               int8_t *type_out)
{
	if (n == 0) return 0;
	uint32_t cnt = 0;
	float last_min = y[0], last_max = y[0];
	uint32_t min_i = 0, max_i = 0;
	int dir = 0; /* 0 = undecided, +1 = climbing, -1 = falling */
	for (uint32_t i = 1; i < n; ++i) {
		float v = y[i];
		if (dir == 0) {
			if (v < last_min) { last_min = v; min_i = i; }
			if (v > last_max) { last_max = v; max_i = i; }
			if (v - last_min >= delta && min_i < i) {
				pos_out[cnt] = min_i; val_out[cnt] = last_min; type_out[cnt] = -1; ++cnt;
				dir = 1; last_max = v; max_i = i;
			} else if (last_max - v >= delta && max_i < i) {
				pos_out[cnt] = max_i; val_out[cnt] = last_max; type_out[cnt] = 1; ++cnt;
				dir = -1; last_min = v; min_i = i;
			}
		} else if (dir == 1) {
			if (v > last_max) {
				last_max = v; max_i = i;
			} else if (last_max - v >= delta) {
				pos_out[cnt] = max_i; val_out[cnt] = last_max; type_out[cnt] = 1; ++cnt;
				dir = -1; last_min = v; min_i = i;
			}
		} else {
			if (v < last_min) {
				last_min = v; min_i = i;
			} else if (v - last_min >= delta) {
				pos_out[cnt] = min_i; val_out[cnt] = last_min; type_out[cnt] = -1; ++cnt;
				dir = 1; last_max = v; max_i = i;
			}
		}
	}
	if (dir == 1) {
		pos_out[cnt] = max_i; val_out[cnt] = last_max; type_out[cnt] = 1; ++cnt;
	} else if (dir == -1) {
		pos_out[cnt] = min_i; val_out[cnt] = last_min; type_out[cnt] = -1; ++cnt;
	}
	return cnt;
}

/* Outlier-gated cumulative z-normalization preserving sample positions.
 * Uses median and MAD on a bounded subsample only to exclude extreme stalls/spikes
 * from the running mean/std accumulators, then clamps normalized values to [-3, 3]. */
float* normalize_signal_inlier(void *km,
                               const float *sig,
                               const uint32_t s_len,
                               double *mean_sum,
                               double *std_dev_sum,
                               uint32_t *n_events_sum)
{
	if (s_len == 0) return NULL;
	float *norm = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));

	/* Robust median/MAD gate on up to 4096 evenly-spaced samples from this chunk. */
	enum { SUB_MAX = 4096 };
	float sub[SUB_MAX];
	uint32_t m = 0;
	if (s_len <= SUB_MAX) {
		for (uint32_t i = 0; i < s_len; ++i) sub[i] = sig[i];
		m = s_len;
	} else {
		double step = (double)s_len / (double)SUB_MAX;
		for (uint32_t i = 0; i < SUB_MAX; ++i) {
			uint32_t idx = (uint32_t)(i * step);
			if (idx >= s_len) idx = s_len - 1;
			sub[i] = sig[idx];
		}
		m = SUB_MAX;
	}
	float med = ri_quickselect_f(sub, m, m >> 1);
	for (uint32_t i = 0; i < m; ++i) sub[i] = fabsf(sub[i] - med);
	float mad_sd = ri_quickselect_f(sub, m, m >> 1) * 1.4826f;

	double c_sum = 0.0, c_sum2 = 0.0;
	uint32_t c_n = 0;
	if (mad_sd > 1e-6f) {
		float gate = 3.0f * mad_sd;
		for (uint32_t i = 0; i < s_len; ++i) {
			if (fabsf(sig[i] - med) < gate) {
				double v = (double)sig[i];
				c_sum += v;
				c_sum2 += v * v;
				++c_n;
			}
		}
	}
	if (c_n < 16) {
		if (*n_events_sum == 0) {
			c_sum = 0.0; c_sum2 = 0.0;
			for (uint32_t i = 0; i < s_len; ++i) {
				double v = (double)sig[i];
				c_sum += v;
				c_sum2 += v * v;
			}
			c_n = s_len;
		} else {
			c_sum = 0.0; c_sum2 = 0.0; c_n = 0;
		}
	}

	(*mean_sum) += c_sum;
	(*std_dev_sum) += c_sum2;
	(*n_events_sum) += c_n;

	double mean = (*n_events_sum > 0) ? ((*mean_sum) / (double)(*n_events_sum)) : 0.0;
	double var = (*n_events_sum > 0) ? ((*std_dev_sum) / (double)(*n_events_sum) - mean * mean) : 0.0;
	double sd = (var > 1e-12) ? sqrt(var) : 1.0;

	for (uint32_t i = 0; i < s_len; ++i) {
		float z = (float)(((double)sig[i] - mean) / sd);
		if (z < -3.0f) z = -3.0f;
		else if (z > 3.0f) z = 3.0f;
		norm[i] = z;
	}
	return norm;
}

void detect_events_persistence(void *km,
                               const uint32_t s_len,
                               const float *sig,
                               const float tv_lambda,
                               const float delta,
                               const float delta2,
                               double *mean_sum,
                               double *std_dev_sum,
                               uint32_t *n_events_sum,
                               float **vals1_out,
                               uint32_t **pos1_out,
                               int8_t **typ1_out,
                               uint32_t *n1_out,
                               float **vals2_out,
                               uint32_t **pos2_out,
                               int8_t **typ2_out,
                               uint32_t *n2_out)
{
	*vals1_out = NULL; *pos1_out = NULL; *typ1_out = NULL; *n1_out = 0;
	if (vals2_out) *vals2_out = NULL;
	if (pos2_out)  *pos2_out  = NULL;
	if (typ2_out)  *typ2_out  = NULL;
	if (n2_out)    *n2_out    = 0;
	if (s_len == 0) return;

	float *norm = normalize_signal_inlier(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum);
	if (!norm) return;

	float *tv = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));
	ri_condat_tv1d(norm, tv, s_len, tv_lambda);
	ri_kfree(km, norm);

	float *v1 = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));
	uint32_t *p1 = (uint32_t*)ri_kmalloc(km, (size_t)s_len * sizeof(uint32_t));
	int8_t *t1 = (int8_t*)ri_kmalloc(km, (size_t)s_len * sizeof(int8_t));
	uint32_t n1 = ri_persistent_extrema(tv, s_len, delta, p1, v1, t1);
	if (n1 == 0) {
		ri_kfree(km, v1); ri_kfree(km, p1); ri_kfree(km, t1);
		v1 = NULL; p1 = NULL; t1 = NULL;
	}
	*vals1_out = v1; *pos1_out = p1; *typ1_out = t1; *n1_out = n1;

	if (delta2 > 0.0f && vals2_out && pos2_out && typ2_out && n2_out) {
		float *v2 = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));
		uint32_t *p2 = (uint32_t*)ri_kmalloc(km, (size_t)s_len * sizeof(uint32_t));
		int8_t *t2 = (int8_t*)ri_kmalloc(km, (size_t)s_len * sizeof(int8_t));
		uint32_t n2 = ri_persistent_extrema(tv, s_len, delta2, p2, v2, t2);
		if (n2 == 0) {
			ri_kfree(km, v2); ri_kfree(km, p2); ri_kfree(km, t2);
			v2 = NULL; p2 = NULL; t2 = NULL;
		}
		*vals2_out = v2; *pos2_out = p2; *typ2_out = t2; *n2_out = n2;
	}

	ri_kfree(km, tv);
}


static float* normalize_signal_robust(void *km,
                                      const float *sig,
                                      const uint32_t s_len,
                                      int norm_mode,
                                      int is_full,
                                      double *mean_sum,
                                      double *std_dev_sum,
                                      uint32_t *n_events_sum,
                                      uint32_t *non_stall_samples_out,
                                      int *regime_reset_out,
                                      int *is_stall_chunk_out,
                                      uint8_t **stall_blk_out,
                                      uint32_t *nb_out,
                                      uint32_t *blk_sz_out)
{
	(void)norm_mode;
	const uint32_t B = 250;
	const uint32_t MIN_STALL_RUN = 4;
	*non_stall_samples_out = s_len;
	*regime_reset_out = 0;
	*is_stall_chunk_out = 0;
	if (stall_blk_out) *stall_blk_out = NULL;
	if (nb_out) *nb_out = 0;
	if (blk_sz_out) *blk_sz_out = B;
	if (s_len == 0) return NULL;

	uint32_t nb = s_len / B;
	if (nb < 4) {
		if (!is_full && *n_events_sum > 0) {
			double mean = (*mean_sum) / (double)(*n_events_sum);
			double var  = (*std_dev_sum) / (double)(*n_events_sum) - mean * mean;
			double sd   = (var > 1e-12) ? sqrt(var) : 1.0;
			float *norm = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));
			for (uint32_t i = 0; i < s_len; ++i) {
				float z = (float)(((double)sig[i] - mean) / sd);
				if (z < -3.0f) z = -3.0f;
				else if (z > 3.0f) z = 3.0f;
				norm[i] = z;
			}
			return norm;
		}
		return normalize_signal_inlier(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum);
	}

	float *b_mean = (float*)ri_kmalloc(km, (size_t)nb * sizeof(float));
	float *b_sd   = (float*)ri_kmalloc(km, (size_t)nb * sizeof(float));
	float *tmp_sd = (float*)ri_kmalloc(km, (size_t)nb * sizeof(float));
	for (uint32_t b = 0; b < nb; ++b) {
		const float *p = sig + (size_t)b * B;
		double s1 = 0.0, s2 = 0.0;
		for (uint32_t j = 0; j < B; ++j) {
			double v = (double)p[j];
			s1 += v; s2 += v * v;
		}
		double m = s1 / (double)B;
		double v = s2 / (double)B - m * m;
		b_mean[b] = (float)m;
		b_sd[b]   = (v > 1e-12) ? (float)sqrt(v) : 0.0f;
		tmp_sd[b] = b_sd[b];
	}

	uint32_t q85_idx = (uint32_t)(0.85f * (float)(nb - 1));
	float s_ref = ri_quickselect_f(tmp_sd, nb, q85_idx);
	if (is_full && nb >= 20) {
		uint32_t q95_idx = (uint32_t)(0.95f * (float)(nb - 1));
		uint32_t q50_idx = (uint32_t)(0.50f * (float)(nb - 1));
		float p95 = ri_quickselect_f(tmp_sd, nb, q95_idx);
		float p50 = ri_quickselect_f(tmp_sd, nb, q50_idx);
		if (p95 > 2.2f * s_ref && p50 < 0.45f * p95 && p95 > 1e-6f) s_ref = p95;
	}
	ri_kfree(km, tmp_sd);

	if (s_ref <= 1e-6f) {
		ri_kfree(km, b_mean); ri_kfree(km, b_sd);
		return normalize_signal_inlier(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum);
	}

	uint8_t *act   = (uint8_t*)ri_kmalloc(km, (size_t)nb * sizeof(uint8_t));
	uint8_t *stall = (uint8_t*)ri_kcalloc(km, nb, sizeof(uint8_t));
	float lo_sd = 0.40f * s_ref;
	float hi_sd = 1.65f * s_ref;
	uint32_t n_act_blk = 0;
	for (uint32_t b = 0; b < nb; ++b) {
		if (b_sd[b] >= lo_sd && b_sd[b] <= hi_sd) {
			act[b] = 1; ++n_act_blk;
		} else {
			act[b] = 0;
		}
	}
	if (n_act_blk == 0) {
		memset(act, 1, nb);
		n_act_blk = nb;
	}

	uint32_t n_stall_blk = 0;
	{
		uint32_t run_start = 0;
		while (run_start < nb) {
			if (b_sd[run_start] < lo_sd) {
				uint32_t run_end = run_start + 1;
				while (run_end < nb && b_sd[run_end] < lo_sd) ++run_end;
				if (run_end - run_start >= MIN_STALL_RUN) {
					for (uint32_t r = run_start; r < run_end; ++r) { stall[r] = 1; ++n_stall_blk; }
				}
				run_start = run_end;
			} else {
				++run_start;
			}
		}
	}

	double *pref_sum  = (double*)ri_kmalloc(km, (size_t)(nb + 1) * sizeof(double));
	double *pref_sum2 = (double*)ri_kmalloc(km, (size_t)(nb + 1) * sizeof(double));
	uint32_t *pref_n  = (uint32_t*)ri_kmalloc(km, (size_t)(nb + 1) * sizeof(uint32_t));
	pref_sum[0] = 0.0; pref_sum2[0] = 0.0; pref_n[0] = 0;

	float spike_gate = 3.5f * s_ref;
	for (uint32_t b = 0; b < nb; ++b) {
		double bs1 = 0.0, bs2 = 0.0;
		uint32_t bn = 0;
		if (act[b]) {
			uint32_t i0 = b * B;
			uint32_t i1 = (b + 1 == nb) ? s_len : (b + 1) * B;
			float bm = b_mean[b];
			for (uint32_t i = i0; i < i1; ++i) {
				if (fabsf(sig[i] - bm) < spike_gate) {
					double v = (double)sig[i];
					bs1 += v; bs2 += v * v; ++bn;
				}
			}
		}
		pref_sum[b + 1]  = pref_sum[b]  + bs1;
		pref_sum2[b + 1] = pref_sum2[b] + bs2;
		pref_n[b + 1]    = pref_n[b]    + bn;
	}
	ri_kfree(km, b_mean); ri_kfree(km, b_sd); ri_kfree(km, act);

	double c_sum = pref_sum[nb], c_sum2 = pref_sum2[nb];
	uint32_t c_n = pref_n[nb];
	if (c_n < 16) {
		ri_kfree(km, stall); ri_kfree(km, pref_sum); ri_kfree(km, pref_sum2); ri_kfree(km, pref_n);
		return normalize_signal_inlier(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum);
	}

	double c_mean = c_sum / (double)c_n;
	double c_var  = c_sum2 / (double)c_n - c_mean * c_mean;
	double c_sd   = (c_var > 1e-12) ? sqrt(c_var) : 1.0;

	uint32_t stall_samp = n_stall_blk * B + (stall[nb - 1] ? (s_len - nb * B) : 0);
	uint32_t non_stall_samp = (s_len > stall_samp) ? (s_len - stall_samp) : 0;

	float *norm = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));

	if (is_full) {
		(*mean_sum) += c_sum;
		(*std_dev_sum) += c_sum2;
		(*n_events_sum) += c_n;
		const uint32_t R = 24; /* 49 blocks = 12,250 samples (~1 kb) */
		const int use_sliding = (nb > 32);
		for (uint32_t b = 0; b < nb; ++b) {
			double wm = c_mean, ws = c_sd;
			if (use_sliding) {
				uint32_t lo = (b > R) ? (b - R) : 0;
				uint32_t hi = (b + R + 1 < nb) ? (b + R + 1) : nb;
				uint32_t wn = pref_n[hi] - pref_n[lo];
				if (wn >= 2000) {
					wm = (pref_sum[hi] - pref_sum[lo]) / (double)wn;
					double wv = (pref_sum2[hi] - pref_sum2[lo]) / (double)wn - wm * wm;
					if (wv > 1e-12) ws = sqrt(wv);
				}
			}
			uint32_t i0 = b * B;
			uint32_t i1 = (b + 1 == nb) ? s_len : (b + 1) * B;
			for (uint32_t i = i0; i < i1; ++i) {
				float z = (float)(((double)sig[i] - wm) / ws);
				if (z < -3.0f) z = -3.0f;
				else if (z > 3.0f) z = 3.0f;
				norm[i] = z;
			}
		}
		*non_stall_samples_out = non_stall_samp;
		*regime_reset_out = 0;
	} else {
		int is_stall_chunk = 0;
		double use_mean = c_mean, use_sd = c_sd;
		if (*n_events_sum > 0) {
			double r_mean = (*mean_sum) / (double)(*n_events_sum);
			double r_var  = (*std_dev_sum) / (double)(*n_events_sum) - r_mean * r_mean;
			double r_sd   = (r_var > 1e-12) ? sqrt(r_var) : 1.0;
			double max_sd = (c_sd > r_sd) ? c_sd : r_sd;
			if (c_sd < 0.45 * r_sd) {
				is_stall_chunk = 1;
				use_mean = r_mean;
				use_sd = r_sd;
				memset(stall, 1, nb);
				*non_stall_samples_out = 0;
				*is_stall_chunk_out = 1;
			} else if (c_sd > 1.55 * r_sd || fabs(c_mean - r_mean) > 1.2 * max_sd) {
				*mean_sum = c_sum;
				*std_dev_sum = c_sum2;
				*n_events_sum = c_n;
				*regime_reset_out = 1;
				*non_stall_samples_out = non_stall_samp;
			} else {
				if (*n_events_sum > 8000) {
					double sc = 8000.0 / (double)(*n_events_sum);
					*mean_sum *= sc;
					*std_dev_sum *= sc;
					*n_events_sum = 8000;
				}
				*mean_sum += c_sum;
				*std_dev_sum += c_sum2;
				*n_events_sum += c_n;
				*non_stall_samples_out = non_stall_samp;
			}
		} else {
			*mean_sum = c_sum;
			*std_dev_sum = c_sum2;
			*n_events_sum = c_n;
			*non_stall_samples_out = non_stall_samp;
		}
		if (!is_stall_chunk) {
			use_mean = (*mean_sum) / (double)(*n_events_sum);
			double uvar = (*std_dev_sum) / (double)(*n_events_sum) - use_mean * use_mean;
			use_sd = (uvar > 1e-12) ? sqrt(uvar) : 1.0;
		}
		for (uint32_t i = 0; i < s_len; ++i) {
			float z = (float)(((double)sig[i] - use_mean) / use_sd);
			if (z < -3.0f) z = -3.0f;
			else if (z > 3.0f) z = 3.0f;
			norm[i] = z;
		}
	}

	ri_kfree(km, pref_sum); ri_kfree(km, pref_sum2); ri_kfree(km, pref_n);
	if (stall_blk_out && n_stall_blk > 0 && !(*is_stall_chunk_out)) {
		*stall_blk_out = stall;
		if (nb_out) *nb_out = nb;
	} else {
		ri_kfree(km, stall);
	}
	return norm;
}

static void ri_apply_raw_plateau_vals(const float *norm, const float *tv, uint32_t n_sig,
                                      const uint32_t *pos, float *vals, uint32_t n_ext)
{
	for (uint32_t i = 0; i < n_ext; ++i) {
		uint32_t p = pos[i];
		if (p >= n_sig) continue;
		float tv0 = tv[p];
		uint32_t l = p, r = p;
		while (l > 0 && fabsf(tv[l - 1] - tv0) < 1e-4f) --l;
		while (r + 1 < n_sig && fabsf(tv[r + 1] - tv0) < 1e-4f) ++r;
		double sum = 0.0;
		for (uint32_t j = l; j <= r; ++j) sum += (double)norm[j];
		vals[i] = (float)(sum / (double)(r - l + 1));
	}
}

static inline void remap_nonstall_pos(uint32_t *pos, uint32_t n_pos, uint32_t eff_tail,
                                      const uint8_t *stall_blk, const uint32_t *nonstall_pref,
                                      uint32_t nb, uint32_t B)
{
	for (uint32_t k = 0; k < n_pos; ++k) {
		uint32_t p = pos[k];
		if (p < eff_tail) continue;
		uint32_t raw = p - eff_tail;
		uint32_t b = raw / B;
		if (b >= nb) b = nb - 1;
		uint32_t rem = raw - b * B;
		pos[k] = eff_tail + nonstall_pref[b] + (stall_blk[b] ? 0 : rem);
	}
}

void detect_events_persistence_ex(void *km,
                                  const uint32_t s_len,
                                  const float *sig,
                                  const float *tail_sig,
                                  const uint32_t tail_len,
                                  const float tv_lambda,
                                  const float tv_speed_scale,
                                  const float tv_pivot,
                                  const float prev_spb,
                                  const float ref_ext_per_bp,
                                  const float delta,
                                  const float delta2,
                                  double *mean_sum,
                                  double *std_dev_sum,
                                  uint32_t *n_events_sum,
                                  float **vals1_out,
                                  uint32_t **pos1_out,
                                  int8_t **typ1_out,
                                  uint32_t *n1_out,
                                  float **vals2_out,
                                  uint32_t **pos2_out,
                                  int8_t **typ2_out,
                                  uint32_t *n2_out,
                                  int norm_mode,
                                  int is_full,
                                  uint32_t *non_stall_samples_out,
                                  int *regime_reset_out,
                                  int *is_stall_chunk_out,
                                  float **tv_chunk_out)
{
	*vals1_out = NULL; *pos1_out = NULL; *typ1_out = NULL; *n1_out = 0;
	if (vals2_out) *vals2_out = NULL;
	if (pos2_out)  *pos2_out  = NULL;
	if (typ2_out)  *typ2_out  = NULL;
	if (n2_out)    *n2_out    = 0;
	if (non_stall_samples_out) *non_stall_samples_out = s_len;
	if (regime_reset_out)      *regime_reset_out = 0;
	if (is_stall_chunk_out)    *is_stall_chunk_out = 0;
	if (tv_chunk_out) *tv_chunk_out = NULL;
	if (s_len == 0) return;

	uint32_t non_stall_samples = s_len;
	int regime_reset = 0, is_stall_chunk = 0;
	uint8_t *stall_blk = NULL;
	uint32_t nb = 0, blk_sz = 250;
	float *norm_new = NULL;
	int raw_plat = (norm_mode & 0x100) ? 1 : 0;
	int nm_base = norm_mode & 0xFF;
	if (nm_base > 0) {
		norm_new = normalize_signal_robust(km, sig, s_len, nm_base, is_full,
		                                   mean_sum, std_dev_sum, n_events_sum,
		                                   &non_stall_samples, &regime_reset, &is_stall_chunk,
		                                   &stall_blk, &nb, &blk_sz);
	} else {
		norm_new = normalize_signal_inlier(km, sig, s_len, mean_sum, std_dev_sum, n_events_sum);
	}
	if (!norm_new) { if (stall_blk) ri_kfree(km, stall_blk); return; }
	if (non_stall_samples_out) *non_stall_samples_out = non_stall_samples;
	if (regime_reset_out)      *regime_reset_out      = regime_reset;
	if (is_stall_chunk_out)    *is_stall_chunk_out    = is_stall_chunk;

	if (is_stall_chunk) {
		ri_kfree(km, norm_new);
		if (stall_blk) ri_kfree(km, stall_blk);
		return;
	}

	uint32_t eff_tail = (tail_len > 0 && tail_sig && !regime_reset) ? tail_len : 0;
	uint32_t tot_len = s_len + eff_tail;
	float *norm = norm_new;
	if (eff_tail > 0) {
		norm = (float*)ri_kmalloc(km, (size_t)tot_len * sizeof(float));
		double mean = (*n_events_sum > 0) ? ((*mean_sum) / (double)(*n_events_sum)) : 0.0;
		double var = (*n_events_sum > 0) ? ((*std_dev_sum) / (double)(*n_events_sum) - mean * mean) : 0.0;
		double sd = (var > 1e-12) ? sqrt(var) : 1.0;
		for (uint32_t i = 0; i < eff_tail; ++i) {
			float z = (float)(((double)tail_sig[i] - mean) / sd);
			if (z < -3.0f) z = -3.0f;
			else if (z > 3.0f) z = 3.0f;
			norm[i] = z;
		}
		memcpy(norm + eff_tail, norm_new, (size_t)s_len * sizeof(float));
		ri_kfree(km, norm_new);
	}

	float piv = (tv_pivot > 0.1f) ? tv_pivot : 15.0f;
	float tv_eff = tv_lambda;
	if (tv_speed_scale > 0.0f && !regime_reset && prev_spb > piv) {
		float ratio = prev_spb / piv;
		if (ratio > 2.20f) ratio = 2.20f;
		tv_eff = tv_lambda * powf(ratio, tv_speed_scale);
	}

	float *tv = (float*)ri_kmalloc(km, (size_t)tot_len * sizeof(float));
	ri_condat_tv1d(norm, tv, tot_len, tv_eff);

	float *v1 = (float*)ri_kmalloc(km, (size_t)tot_len * sizeof(float));
	uint32_t *p1 = (uint32_t*)ri_kmalloc(km, (size_t)tot_len * sizeof(uint32_t));
	int8_t *t1 = (int8_t*)ri_kmalloc(km, (size_t)tot_len * sizeof(int8_t));
	uint32_t n1 = ri_persistent_extrema(tv, tot_len, delta, p1, v1, t1);

	uint32_t spb_num = (nm_base > 0) ? (non_stall_samples + eff_tail) : tot_len;
	if (tv_speed_scale > 0.0f && (prev_spb <= 0.0f || regime_reset) && ref_ext_per_bp > 0.05f && n1 >= 8 && spb_num >= 200) {
		float spb0 = (float)spb_num / ((float)n1 / ref_ext_per_bp);
		if (spb0 > piv * 1.03f) {
			float ratio = spb0 / piv;
			if (ratio > 2.20f) ratio = 2.20f;
			float tv_eff2 = tv_lambda * powf(ratio, tv_speed_scale);
			ri_condat_tv1d(norm, tv, tot_len, tv_eff2);
			n1 = ri_persistent_extrema(tv, tot_len, delta, p1, v1, t1);
		}
	}
	if (raw_plat && n1 > 0) ri_apply_raw_plateau_vals(norm, tv, tot_len, p1, v1, n1);
	float *norm_saved = (raw_plat && delta2 > 0.0f && vals2_out) ? norm : NULL;
	if (!norm_saved) ri_kfree(km, norm);

	uint32_t *nonstall_pref = NULL;
	if (stall_blk && nb > 0) {
		nonstall_pref = (uint32_t*)ri_kmalloc(km, (size_t)(nb + 1) * sizeof(uint32_t));
		nonstall_pref[0] = 0;
		for (uint32_t b = 0; b < nb; ++b)
			nonstall_pref[b + 1] = nonstall_pref[b] + (stall_blk[b] ? 0 : blk_sz);
		if (n1 > 0) remap_nonstall_pos(p1, n1, eff_tail, stall_blk, nonstall_pref, nb, blk_sz);
	}

	if (n1 == 0) {
		ri_kfree(km, v1); ri_kfree(km, p1); ri_kfree(km, t1);
		v1 = NULL; p1 = NULL; t1 = NULL;
	}
	*vals1_out = v1; *pos1_out = p1; *typ1_out = t1; *n1_out = n1;

	if (delta2 > 0.0f && vals2_out && pos2_out && typ2_out && n2_out) {
		float *v2 = (float*)ri_kmalloc(km, (size_t)tot_len * sizeof(float));
		uint32_t *p2 = (uint32_t*)ri_kmalloc(km, (size_t)tot_len * sizeof(uint32_t));
		int8_t *t2 = (int8_t*)ri_kmalloc(km, (size_t)tot_len * sizeof(int8_t));
		uint32_t n2 = ri_persistent_extrema(tv, tot_len, delta2, p2, v2, t2);
		if (norm_saved && n2 > 0) ri_apply_raw_plateau_vals(norm_saved, tv, tot_len, p2, v2, n2);
		if (nonstall_pref && n2 > 0) remap_nonstall_pos(p2, n2, eff_tail, stall_blk, nonstall_pref, nb, blk_sz);
		if (n2 == 0) {
			ri_kfree(km, v2); ri_kfree(km, p2); ri_kfree(km, t2);
			v2 = NULL; p2 = NULL; t2 = NULL;
		}
		*vals2_out = v2; *pos2_out = p2; *typ2_out = t2; *n2_out = n2;
	}
	if (norm_saved)    ri_kfree(km, norm_saved);
	if (nonstall_pref) ri_kfree(km, nonstall_pref);
	if (stall_blk)     ri_kfree(km, stall_blk);
	if (tv_chunk_out && s_len > 0 && eff_tail + s_len <= tot_len) {
		float *tc = (float*)ri_kmalloc(km, (size_t)s_len * sizeof(float));
		memcpy(tc, tv + eff_tail, (size_t)s_len * sizeof(float));
		*tv_chunk_out = tc;
	}
	ri_kfree(km, tv);
}


static int rna_flt_cmp(const void *a, const void *b) {
    float fa = *(const float*)a, fb = *(const float*)b;
    return (fa > fb) - (fa < fb);
}

uint32_t ri_detect_rna_polya_end(const float *sig, uint32_t len) {
    const uint32_t bs = 200;
    /* Strictly causal streaming detector: evaluates 200-sample blocks online
     * without looking past block (bi + 2) or total read length. */
    if (!sig || len < 1200) return 0;
    uint32_t max_b = len / bs;
    if (max_b > 250) max_b = 250; /* cap scan at first 12.5 s (50k samples) */
    if (max_b < 6) return 0;
    int seen_flat = 0, body_run = 0;
    float tmp[200];
    for (uint32_t bi = 0; bi < max_b; ++bi) {
        memcpy(tmp, sig + bi * bs, bs * sizeof(float));
        qsort(tmp, bs, sizeof(float), rna_flt_cmp);
        float med = tmp[100];
        float iqr = tmp[150] - tmp[50];
        float rng = tmp[190] - tmp[10];
        int fl = (iqr < 6.0f && med > 55.0f && med < 170.0f) ? 1 : 0;
        int bd = (iqr >= 8.0f || rng >= 25.0f) ? 1 : 0;
        if (fl) ++seen_flat;
        if (bd) {
            ++body_run;
            if (seen_flat >= 2 && body_run >= 3) {
                return (bi - 2) * bs;
            }
        } else {
            body_run = 0;
        }
    }
    return 0;
}

uint32_t ri_detect_rna_polya_causal(const float *sig, uint32_t len, uint32_t no_flat_timeout,
                                    uint32_t *out_scan_samples, uint8_t *out_found) {
    const uint32_t bs = 200;
    if (out_found) *out_found = 0;
    if (!sig || len < 1200) {
        if (out_scan_samples) *out_scan_samples = len;
        return 0;
    }
    uint32_t max_b = len / bs;
    if (max_b > 250) max_b = 250;
    int seen_flat = 0, body_run = 0;
    float tmp[200];
    for (uint32_t bi = 0; bi < max_b; ++bi) {
        memcpy(tmp, sig + bi * bs, bs * sizeof(float));
        qsort(tmp, bs, sizeof(float), rna_flt_cmp);
        float med = tmp[100];
        float iqr = tmp[150] - tmp[50];
        float rng = tmp[190] - tmp[10];
        int fl = (iqr < 6.0f && med > 55.0f && med < 170.0f) ? 1 : 0;
        int bd = (iqr >= 8.0f || rng >= 25.0f) ? 1 : 0;
        if (fl) ++seen_flat;
        if (bd) {
            ++body_run;
            if (seen_flat >= 2 && body_run >= 3) {
                if (out_scan_samples) *out_scan_samples = (bi + 1) * bs;
                if (out_found) *out_found = 1;
                return (bi - 2) * bs;
            }
        } else {
            body_run = 0;
        }
        if (seen_flat == 0 && no_flat_timeout > 0 && (bi + 1) * bs >= no_flat_timeout) {
            if (out_scan_samples) *out_scan_samples = (bi + 1) * bs;
            return 0;
        }
    }
    if (out_scan_samples) *out_scan_samples = (len < 50000u) ? len : 50000u;
    return 0;
}

