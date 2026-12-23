#ifndef RSKETCH_H
#define RSKETCH_H

#include <string.h> //for memset
#include "rutils.h"

//To store sketches in vectors
#define RI_HASH_SHIFT 6
#define RI_ID_SHIFT 32
#define RI_POS_SHIFT 1

#ifdef __cplusplus
extern "C" {
#endif

uint32_t dynamic_quantize(float signal,
						  float fine_min,
						  float fine_max,
						  float fine_range,
						  uint32_t n_buckets);

/**
 * Generate sketches (hash values) by quantizing and concatanating normalized event values
 *
 * @param km       thread-local memory pool; using NULL falls back to malloc()
 * @param s_values normalized event values 
 * @param id       ID of the signals (e.g., ref ID or read ID); will be copied to the output $p array
 * @param strand   strand of signal values. Either 1 (forw) or 0 (reverse); will be copied to the output $p array
 * @param len      length of $s_values
 * @param w        if w>0, find a minimizer for every $w consecutive k-mers
 * @param e        number of packed events in a single 32/64-bit hash value
 * @param n        [Currently disabled] if n>0 Enables BLEND. Number of neighbors hash values to use with SimHash.
 * 				   Generates a single hash value from $n hash values; will be stored as a hash value if enabled.
 * 				   Please see the BLEND paper for details of this hash value calculation.
 * @param q        most significant Q bits of normalized event values to use in the quantization step
 * @param lq       least significant lq bits within the most significant Q bits extracted from the normalized event values.
 * 				   If you want to use n as described in the RawHash manuscript, calculate lq as follows: $lq = $Q - 2 - n
 * @param k        k-mer size that a single event represents (usually given in the k-mer model file)
 * @param p        vector of seeds/sketches
 *                 p->a[i].x = hash value<<RI_HASH_SHIFT | span
 *                 p->a[i].y = $id<<RI_ID_SHIFT | lastPos<<RI_POS_SHIFT | $strand
 *                 where lastPos is the position of the i-th signal,
 * 				   span indicates the region that the hash value covers ($k+$e-1),
 *                 and strand indicates whether the seed comes from the top or the bottom $strand.
 *                 Callers may want to set "p->n = 0"; otherwise results are appended to p
 */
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
                short out);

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
                   short out);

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
                       mm128_v *p);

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
                          mm128_v *p);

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
                  mm128_v *p);

void ri_sketch_extrema_refskip(void *km, const float *vals, const uint32_t *positions,
                               const int8_t *types, uint32_t id, int strand, uint32_t len,
                               int e, uint32_t quant_bit, uint32_t n_buckets, int k,
                               float fine_min, float fine_max, float fine_range,
                               int has_scale_bit, int scale_id, int hash_mode, int tc_quant,
                               float max_swing, const uint8_t *ext_rep, mm128_v *p);

#ifdef __cplusplus
}
#endif
#endif //RSKETCH_H