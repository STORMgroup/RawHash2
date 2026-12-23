#ifndef RINDEX_H
#define RINDEX_H

#include "rutils.h"
#include "roptions.h"
#include "rsig.h"

#define RI_IDX_MAGIC          "RI2"
#define RI_IDX_MAGIC_BYTE     3
#define RI_IDX_MAGIC_V25      "RH2p5"
#define RI_IDX_MAGIC_V25_BYTE 5
#define RI_IDX_FORMAT_VERSION 3u
#define RI_I_V25_HDR_FLAGS    (RI_I_PERSISTENCE | RI_I_HASHMODE | RI_I_REFSTAT | RI_I_RNA | RI_I_RAW_PLAT_VAL | RI_I_STORE_EXT | RI_I_RNA_REPMASK | RI_I_RNA_REFSKIP)
#define RI_I_KNOWN_FLAGS      (RI_I_NAIVE | RI_I_MIN | RI_I_BLEND | RI_I_SYNCMER | \
                               RI_I_STORE_SIG | RI_I_SIG_TARGET | RI_I_REV_QUERY | \
                               RI_I_OUT_QUANTIZE | RI_I_NO_EVENT_DETECTION | \
                               RI_I_PERSISTENCE | RI_I_HASHMODE | RI_I_REFSTAT | \
                               RI_I_MARGINSEL | RI_I_MARGINBLK | \
                               RI_I_RNA | RI_I_RAW_PLAT_VAL | RI_I_STORE_EXT | RI_I_RNA_REPMASK | RI_I_RNA_REFSKIP)

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ri_idx_bucket_s {
	mm128_v a;   // (seed, position) array
	int32_t n;   // size of the _p_ array
	uint64_t *p; // position array for seeds appearing >1 times
	void *h;     // hash table indexing _p_ and seeds appearing once
} ri_idx_bucket_t;

typedef struct ri_ref_ext_s {
	float val;
	uint32_t pos_type; /* bits 0..29 = bp pos, bit 30 = tandem-repeat mask, bit 31 = (type > 0 ? 1 : 0) */
} ri_ref_ext_t;

typedef struct ri_idx_seq_s{
	char *name;      // name of the db sequence
	uint64_t offset; // offset in ri_idx_t::S
	uint32_t len;    // length
	// uint32_t is_alt;
} ri_idx_seq_t;

typedef struct ri_idx_s{
	int32_t b, w, e, n, q, k, flag;
	int32_t n_buckets;  /* explicit bucket count; q is derived as ceil(log2(n_buckets)) */
	int32_t index;
	int diff;
	float fine_min, fine_max, fine_range;
	struct ri_idx_bucket_s *B; // index (hidden)
	struct ri_idx_bucket_s *P; // reverse pore values index (hidden)

	ri_pore_t* pore;

	void *km, *h;

	uint32_t window_length1;
	uint32_t window_length2;
	float threshold1;
	float threshold2;
	float peak_height;
	float tv_lambda;
	float pers_delta;
	float pers_delta2;
	int32_t hash_mode;
	int32_t tc_quant;
	float ref_ext_per_bp;
	uint64_t ref_ext_cnt;
	uint64_t ref_bp_cnt;

	float sample_per_base;
	uint32_t bp_per_sec;
	uint32_t sample_rate;

	uint32_t n_seq;
	ri_idx_seq_t *seq;
	ri_sig_t *sig;

	// uint32_t *S;
	float **F; //forward
	uint32_t *f_l_sig; //length of the signals (forward)
	float **R; //reverse
	uint32_t *r_l_sig; //length of the signals (reverse)

	ri_ref_ext_t *ref_ext;
	uint64_t *ref_ext_off;
	uint64_t n_ref_ext;
	uint64_t m_ref_ext;
	uint32_t m_ref_ext_seq;
	uint64_t rep_bp_masked;
	uint64_t rep_bp_total;
	int32_t rna_rep_max_p;

} ri_idx_t;

// index reader
typedef struct ri_idx_reader_s{
	int is_idx, n_parts, load_err;
	int64_t idx_size;
	ri_idxopt_t opt;
	FILE *fp_out;
	union {
		struct mm_bseq_file_s *seq;
		FILE *idx;
	} fp;

	int n_f, cur_f;
	ri_sig_file_t *sfp;
	char **sf;
} ri_idx_reader_t;

/**
 * Prints the statistics of the index (pore kmer size, concatanated events, quantization method, w, number of sequences in the reference genome) to stderr.
 *
 * @param ri	index
 * 
 */
void ri_idx_stat(const ri_idx_t *ri);

/**
 * Initialize an index reader
 *
 * @param fn         index or fasta/fastq file name (this function tests the file type)
 * @param ipt        indexing parameters
 * @param fn_out     if not NULL, write built index to this file
 *
 * @return an index reader on success; NULL if fail to open _fn_
 */
ri_idx_reader_t* ri_idx_reader_open(const char *fn, const ri_idxopt_t *ipt, const char *fn_out);

/**
 * Closes, deallocates, and destroys the index reader
 *
 * @param r		index reader
 */
void ri_idx_reader_close(ri_idx_reader_t* r);
int ri_idx_reader_eof(const ri_idx_reader_t* r);

/**
 * Checks whether the file contains a rindex index
 *
 * @param fn	file name
 *
 * @return the file size if fn is an index file; 0 if fn is not.
 */
int64_t ri_idx_is_idx(const char* fn);

/**
 * Initialize the index with its constant parameters such as window length $w, or number of events to concatanate $n
 *
 * @param b		defines the number of buckets to use in a hash table (2^b buckets). Usually this value is around 14.
 * @param w		window length. if w=0, the minimizer-based seeding is disabled
 * @param e		number of events to concatanate in a single hash value
 * @param n		[Currently disabled] number of items in a seed to generate a hash value for the seed using the BLEND mechanism.
 * @param q		Most significant Q bits to use in the quantization technique. See the RawHash manuscript for details.
 * @param lq    least significant lq bits within the most significant Q bits extracted from the normalized event values.
 * 				If you want to use n as described in the RawHash manuscript, calculate lq as follows: $lq = $Q - 2 - n
 * @param k     k-mer size that a single event represents (usually given in the k-mer model file)
 * 
 * @return		rindex (index)
 */
ri_idx_t* ri_idx_init(int diff, int b, int w, int e, int n, int q, int n_buckets, int k, float fine_min, float fine_max, float fine_range, int flag);

/**
 * Reads or constructs the index from file. If the file is not index, it should be a file containing sequences to generate the index for.
 *
 * @param r				opened index reader (see ri_idx_reader_open to open)
 * @param pore_vals		expected event values of each k-mer based on the nanopore model (usually provided as a k-mer model file)
 * @param n_threads		number of threads to use when constructing the index
 * 
 * @return				rindex (index)
 */
ri_idx_t *ri_idx_reader_read(ri_idx_reader_t *r, ri_pore_t* pore, int n_threads, int io_n_threads);

/**
 * Adds the values in an array to the index
 *
 * @param ri	index
 * @param n		number of items in the array $a
 * @param a		array of values to add into the index.
 * 				a[i].x>>RI_HASH_SHIFT is used as the hash value (key) in the hash table
 */
void ri_idx_add(ri_idx_t* ri, int n, const mm128_t* a);

/**
 * Writes the index to a file
 *
 * @param idx_file	path to the file to write the index $ri
 * @param ri		index
 * 
 */
void ri_idx_dump(FILE* idx_file, const ri_idx_t* ri);

/**
 * Reads the index from file
 *
 * @param fp	path to the index file
 * 
 * @return		rindex
 */
ri_idx_t* ri_idx_load(FILE* fp);

/**
 * Deallocates and destroys the entire index
 *
 * @param ri	index to destroy
 * 
 */
void ri_idx_destroy(ri_idx_t* ri);

/**
 * Queries the hash table to find the values (list of values) of a key (hash value)
 *
 * @param ri		index containing the hash table
 * @param hashval	hash value (key) to query the hash table
 * @param n			number of values that are stored using the same key
 * 
 * @return			pointer to the list of values that share the same key (hash value)
 */
const uint64_t *ri_idx_get(const ri_idx_t *ri, uint64_t hashval, int *n);

const uint64_t *ri_idx_rev_get(const ri_idx_t *ri, uint64_t hashval, int *n);

int32_t ri_idx_cal_max_occ(const ri_idx_t *ri, float f);

void ri_mapopt_update(ri_mapopt_t *opt, const ri_idx_t *ri);

#ifdef __cplusplus
}
#endif

#endif // RINDEX_H
