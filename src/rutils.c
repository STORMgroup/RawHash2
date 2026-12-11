#include "rutils.h"
#include <stdlib.h>
#include <string.h>
#include <locale.h>
#include <math.h>
#include <sys/time.h>
#include <sys/resource.h>

unsigned char seq_nt4_table[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 0, 4, 1, 4, 4, 4, 2,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};
	
double ri_realtime(void)
{
	struct timeval tp;
	gettimeofday(&tp, NULL);
	return tp.tv_sec + tp.tv_usec * 1e-6;
}

double ri_cputime(void)
{
	struct rusage r;
	getrusage(RUSAGE_SELF, &r);
	return r.ru_utime.tv_sec + r.ru_stime.tv_sec + 1e-6 * (r.ru_utime.tv_usec + r.ru_stime.tv_usec);
}

long ri_peakrss(void)
{
	struct rusage r;
	getrusage(RUSAGE_SELF, &r);
#ifdef __linux__
	return r.ru_maxrss * 1024;
#else
	return r.ru_maxrss;
#endif
}

#ifdef __linux__
#include <sys/resource.h>
#include <sys/time.h>
void liftrlimit()
{
	struct rlimit r;
	getrlimit(RLIMIT_AS, &r);
	r.rlim_cur = r.rlim_max;
	setrlimit(RLIMIT_AS, &r);
}
#else
void liftrlimit() {}
#endif

char* strsep(char** stringp, const char* delim) {
    char* start = *stringp;
    char* p;

    p = (start != NULL) ? strpbrk(start, delim) : NULL;

    if (p == NULL) {
        *stringp = NULL;
    } else {
        *p = '\0';
        *stringp = p + 1;
    }

    return start;
}

uint32_t rev_complement(uint32_t x, const short k) {
    uint32_t y = 0;
    for (short i = 0; i < k; i++) {
        y = (y<<2) | ((x&3)^3);
        x >>= 2;
    }
    return y;
}

int compare_value_index_pairs(const void* a, const void* b) {
    float diff = ((ri_porei_t*)a)->pore_val - ((ri_porei_t*)b)->pore_val;
    return (diff < 0)?-1:(diff > 0);
}

ri_porei_t* create_sorted_pairs(const ri_pore_t* pore) {
    double sum = 0, sum2 = 0, mean, std_dev;

    // First pass: Calculate mean and standard deviation
    for (uint32_t i = 0; i < pore->n_pore_vals; i++) {
        sum += pore->pore_vals[i];
        sum2 += pore->pore_vals[i] * pore->pore_vals[i];
    }
    mean = sum / pore->n_pore_vals;
    std_dev = sqrt(sum2 / pore->n_pore_vals - mean * mean);

    // Allocate memory for pairs
    ri_porei_t* pairs = (ri_porei_t*)malloc(pore->n_pore_vals * sizeof(ri_porei_t));

    // Second pass: Normalize values and create pairs
    for (uint32_t i = 0; i < pore->n_pore_vals; i++) {
        pairs[i].pore_val = (pore->pore_vals[i] - mean) / std_dev; // Normalization
        pairs[i].ind = i;
        pairs[i].rev_ind = rev_complement(i, pore->k);
    }

    // Sort pairs based on normalized pore_val
    qsort(pairs, pore->n_pore_vals, sizeof(ri_porei_t), compare_value_index_pairs);
    return pairs;
}

//Generate all possible k-mers given const short k (k-mer length) using 2-bit representation and store it in an array
uint32_t* generate_kmers(const short k) {
    mm128_t kmerVal;
    uint32_t* kmers = (uint32_t*)malloc((1U<<k) * sizeof(uint32_t));
    for (uint32_t i = 0; i < (1U<<k); i++) {
        uint32_t x = i;
        uint32_t y = 0;
        for (short j = 0; j < k; j++) {
            y = (y<<2) | (x&3);
            x >>= 2;
        }
        kmers[i] = y;
    }
    return kmers;
}

void load_pore(const char* fpore, const short k, const short lev_col, ri_pore_t* pore){
	FILE* fp = fopen(fpore, "r");
	if(fp == NULL){
		fprintf(stderr, "Error: cannot open file %s\n", fpore);
		return;
	}

	if (k <= 0 || k > 15) {
		fprintf(stderr, "Error: invalid pore k-mer size k=%d (must be in 1..15)\n", k);
		fclose(fp);
		return;
	}
	uint32_t expected = 1U << (2 * k);
	pore->pore_vals = (float*)malloc(sizeof(float) * expected);
	if (!pore->pore_vals) {
		fprintf(stderr, "Error: failed to allocate %u pore model entries\n", expected);
		fclose(fp);
		return;
	}
	char line[1024];
	char* token;
	uint32_t i = 0;
	double mean = 0, std_dev = 0, sum = 0, sum2 = 0;

	while(fgets(line, sizeof(line), fp) != NULL){
		if (line[0] == '\n' || line[0] == '\r' || line[0] == '\0') continue;
		if(!strncmp(line, "kmer", 4)) continue;
		if (i >= expected) {
			fprintf(stderr, "Error: pore model '%s' has more than %u entries expected for k=%d (check -k or preset)\n", fpore, expected, k);
			free(pore->pore_vals); pore->pore_vals = NULL;
			fclose(fp);
			return;
		}
		char* rest = line;
		int j = 0, found = 0;
		while((token = strsep(&rest, "\t")) != NULL){
			if(j++ == lev_col){
				float value;
				if (sscanf(token, "%f", &value) == 1) {
					pore->pore_vals[i] = value;
					sum += value;
					sum2 += (double)value * (double)value;
					found = 1;
				} else {
					fprintf(stderr, "Error: cannot convert '%s' to float\n", token);
					free(pore->pore_vals); pore->pore_vals = NULL;
					fclose(fp);
					return;
				}
				break;
			}
		}
		if (!found) {
			fprintf(stderr, "Error: column %d not found at entry %u in pore model '%s'\n", lev_col, i, fpore);
			free(pore->pore_vals); pore->pore_vals = NULL;
			fclose(fp);
			return;
		}
		i++;
	}
	fclose(fp);

	if (i != expected) {
		fprintf(stderr, "Error: pore model '%s' has %u entries, expected %u for k=%d (check -k or preset)\n", fpore, i, expected, k);
		free(pore->pore_vals); pore->pore_vals = NULL;
		return;
	}

	mean = sum / i;
	double var = sum2 / i - mean * mean;
	std_dev = var > 0.0 ? sqrt(var) : 1.0;

	for(uint32_t j = 0; j < i; ++j) pore->pore_vals[j] = (pore->pore_vals[j] - mean) / std_dev;

	pore->n_pore_vals = expected;
    pore->k = k;
    pore->pore_inds = create_sorted_pairs(pore);
}

#include "kalloc.h"

KSORT_INIT_GENERIC(uint32_t)
KSORT_INIT_GENERIC(uint64_t)

static inline void rh_ins_128x(mm128_t *beg, mm128_t *end) {
	for (mm128_t *i = beg + 1; i < end; ++i) {
		if (i->x < (i - 1)->x) {
			mm128_t *j, tmp = *i;
			for (j = i; j > beg && tmp.x < (j - 1)->x; --j) *j = *(j - 1);
			*j = tmp;
		}
	}
}

static void rh_qsort_128x(mm128_t *beg, mm128_t *end) {
	mm128_t *sl[64], *sr[64];
	int sp = 0;
	sl[0] = beg; sr[0] = end;
	while (sp >= 0) {
		mm128_t *lo = sl[sp], *hi = sr[sp--];
		while (hi - lo > 32) {
			mm128_t *mid = lo + ((hi - lo) >> 1), *last = hi - 1, tmp;
			if (mid->x < lo->x)   { tmp = *lo;  *lo  = *mid;  *mid  = tmp; }
			if (last->x < lo->x)  { tmp = *lo;  *lo  = *last; *last = tmp; }
			if (last->x < mid->x) { tmp = *mid; *mid = *last; *last = tmp; }
			uint64_t piv = mid->x;
			mm128_t *i = lo, *j = last;
			for (;;) {
				while (i->x < piv) ++i;
				while (piv < j->x) --j;
				if (i >= j) break;
				tmp = *i; *i = *j; *j = tmp;
				++i; --j;
			}
			if (j - lo < hi - (j + 1)) {
				sl[++sp] = j + 1; sr[sp] = hi;
				hi = j + 1;
			} else {
				sl[++sp] = lo; sr[sp] = j + 1;
				lo = j + 1;
			}
		}
		if (hi - lo > 1) rh_ins_128x(lo, hi);
	}
}

static inline void rh_ins_64(uint64_t *beg, uint64_t *end) {
	for (uint64_t *i = beg + 1; i < end; ++i) {
		if (*i < *(i - 1)) {
			uint64_t *j, tmp = *i;
			for (j = i; j > beg && tmp < *(j - 1); --j) *j = *(j - 1);
			*j = tmp;
		}
	}
}

static void rh_qsort_64(uint64_t *beg, uint64_t *end) {
	uint64_t *sl[64], *sr[64];
	int sp = 0;
	sl[0] = beg; sr[0] = end;
	while (sp >= 0) {
		uint64_t *lo = sl[sp], *hi = sr[sp--];
		while (hi - lo > 32) {
			uint64_t *mid = lo + ((hi - lo) >> 1), *last = hi - 1, tmp;
			if (*mid < *lo)   { tmp = *lo;  *lo  = *mid;  *mid  = tmp; }
			if (*last < *lo)  { tmp = *lo;  *lo  = *last; *last = tmp; }
			if (*last < *mid) { tmp = *mid; *mid = *last; *last = tmp; }
			uint64_t piv = *mid;
			uint64_t *i = lo, *j = last;
			for (;;) {
				while (*i < piv) ++i;
				while (piv < *j) --j;
				if (i >= j) break;
				tmp = *i; *i = *j; *j = tmp;
				++i; --j;
			}
			if (j - lo < hi - (j + 1)) {
				sl[++sp] = j + 1; sr[sp] = hi;
				hi = j + 1;
			} else {
				sl[++sp] = lo; sr[sp] = j + 1;
				lo = j + 1;
			}
		}
		if (hi - lo > 1) rh_ins_64(lo, hi);
	}
}

/* Sort mm128_t by lower 32 bits of .x (identical upper 32 bits), reusing caller tmp buffer */
void radix_sort_128x_32_buf(mm128_t *beg, mm128_t *end, mm128_t *tmp) {
	size_t n = (size_t)(end - beg);
	if (n <= 1) return;
	if (n <= 48) { rh_ins_128x(beg, end); return; }
	if (n <= 256 || !tmp) { rh_qsort_128x(beg, end); return; }

	size_t h[4][256];
	memset(h, 0, sizeof(h));
	for (size_t i = 0; i < n; ++i) {
		uint32_t x = (uint32_t)beg[i].x;
		++h[0][x & 0xffU];
		++h[1][(x >> 8) & 0xffU];
		++h[2][(x >> 16) & 0xffU];
		++h[3][(x >> 24) & 0xffU];
	}
	uint32_t x0 = (uint32_t)beg[0].x;
	mm128_t *src = beg, *dst = tmp;
	for (int p = 0; p < 4; ++p) {
		int sh = p << 3;
		if (h[p][(x0 >> sh) & 0xffU] == n) continue;
		size_t *off = h[p], sum = 0;
		for (int b = 0; b < 256; ++b) { size_t c = off[b]; off[b] = sum; sum += c; }
		for (size_t i = 0; i < n; ++i)
			dst[off[((uint32_t)src[i].x >> sh) & 0xffU]++] = src[i];
		mm128_t *sw = src; src = dst; dst = sw;
	}
	if (src != beg) memcpy(beg, src, n * sizeof(mm128_t));
}

void radix_sort_128x_km(void *km, mm128_t *beg, mm128_t *end) {
	size_t n = (size_t)(end - beg);
	if (n <= 1) return;
	if (n <= 48) { rh_ins_128x(beg, end); return; }
	if (n <= 256) { rh_qsort_128x(beg, end); return; }

	size_t h[8][256];
	memset(h, 0, sizeof(h));
	for (size_t i = 0; i < n; ++i) {
		uint64_t x = beg[i].x;
		++h[0][x & 0xffU];
		++h[1][(x >> 8) & 0xffU];
		++h[2][(x >> 16) & 0xffU];
		++h[3][(x >> 24) & 0xffU];
		++h[4][(x >> 32) & 0xffU];
		++h[5][(x >> 40) & 0xffU];
		++h[6][(x >> 48) & 0xffU];
		++h[7][(x >> 56) & 0xffU];
	}
	uint64_t x0 = beg[0].x;
	int active = 0;
	for (int p = 0; p < 8; ++p)
		if (h[p][(x0 >> (p << 3)) & 0xffU] != n) ++active;
	if (active == 0) return;

	mm128_t *tmp = km ? (mm128_t*)ri_kmalloc(km, n * sizeof(mm128_t))
	                  : (mm128_t*)malloc(n * sizeof(mm128_t));
	if (!tmp) { rh_qsort_128x(beg, end); return; }

	mm128_t *src = beg, *dst = tmp;
	for (int p = 0; p < 8; ++p) {
		int sh = p << 3;
		if (h[p][(x0 >> sh) & 0xffU] == n) continue;
		size_t *off = h[p], sum = 0;
		for (int b = 0; b < 256; ++b) { size_t c = off[b]; off[b] = sum; sum += c; }
		for (size_t i = 0; i < n; ++i)
			dst[off[(src[i].x >> sh) & 0xffU]++] = src[i];
		mm128_t *sw = src; src = dst; dst = sw;
	}
	if (src != beg) memcpy(beg, src, n * sizeof(mm128_t));
	if (km) ri_kfree(km, tmp); else free(tmp);
}

void radix_sort_128x(mm128_t *beg, mm128_t *end) {
	radix_sort_128x_km(NULL, beg, end);
}

void radix_sort_64_km(void *km, uint64_t *beg, uint64_t *end) {
	size_t n = (size_t)(end - beg);
	if (n <= 1) return;
	if (n <= 48) { rh_ins_64(beg, end); return; }
	if (n <= 256) { rh_qsort_64(beg, end); return; }

	size_t h[8][256];
	memset(h, 0, sizeof(h));
	for (size_t i = 0; i < n; ++i) {
		uint64_t x = beg[i];
		++h[0][x & 0xffU];
		++h[1][(x >> 8) & 0xffU];
		++h[2][(x >> 16) & 0xffU];
		++h[3][(x >> 24) & 0xffU];
		++h[4][(x >> 32) & 0xffU];
		++h[5][(x >> 40) & 0xffU];
		++h[6][(x >> 48) & 0xffU];
		++h[7][(x >> 56) & 0xffU];
	}
	uint64_t x0 = beg[0];
	int active = 0;
	for (int p = 0; p < 8; ++p)
		if (h[p][(x0 >> (p << 3)) & 0xffU] != n) ++active;
	if (active == 0) return;

	uint64_t *tmp = km ? (uint64_t*)ri_kmalloc(km, n * sizeof(uint64_t))
	                   : (uint64_t*)malloc(n * sizeof(uint64_t));
	if (!tmp) { rh_qsort_64(beg, end); return; }

	uint64_t *src = beg, *dst = tmp;
	for (int p = 0; p < 8; ++p) {
		int sh = p << 3;
		if (h[p][(x0 >> sh) & 0xffU] == n) continue;
		size_t *off = h[p], sum = 0;
		for (int b = 0; b < 256; ++b) { size_t c = off[b]; off[b] = sum; sum += c; }
		for (size_t i = 0; i < n; ++i)
			dst[off[(src[i] >> sh) & 0xffU]++] = src[i];
		uint64_t *sw = src; src = dst; dst = sw;
	}
	if (src != beg) memcpy(beg, src, n * sizeof(uint64_t));
	if (km) ri_kfree(km, tmp); else free(tmp);
}

void radix_sort_64(uint64_t *beg, uint64_t *end) {
	radix_sort_64_km(NULL, beg, end);
}

/* Sort uint64_t by upper 32 bits only (score<<32 | idx), skipping empty high bytes */
void radix_sort_64_hi32_km(void *km, uint64_t *beg, uint64_t *end) {
	size_t n = (size_t)(end - beg);
	if (n <= 1) return;
	if (n <= 48) { rh_ins_64(beg, end); return; }
	if (n <= 256) { rh_qsort_64(beg, end); return; }

	size_t h[4][256];
	memset(h, 0, sizeof(h));
	for (size_t i = 0; i < n; ++i) {
		uint32_t hi = (uint32_t)(beg[i] >> 32);
		++h[0][hi & 0xffU];
		++h[1][(hi >> 8) & 0xffU];
		++h[2][(hi >> 16) & 0xffU];
		++h[3][(hi >> 24) & 0xffU];
	}
	uint32_t hi0 = (uint32_t)(beg[0] >> 32);
	int active = 0;
	for (int p = 0; p < 4; ++p)
		if (h[p][(hi0 >> (p << 3)) & 0xffU] != n) ++active;
	if (active == 0) return;

	uint64_t *tmp = km ? (uint64_t*)ri_kmalloc(km, n * sizeof(uint64_t))
	                   : (uint64_t*)malloc(n * sizeof(uint64_t));
	if (!tmp) { rh_qsort_64(beg, end); return; }

	uint64_t *src = beg, *dst = tmp;
	for (int p = 0; p < 4; ++p) {
		int sh = (p + 4) << 3;
		if (h[p][(hi0 >> (p << 3)) & 0xffU] == n) continue;
		size_t *off = h[p], sum = 0;
		for (int b = 0; b < 256; ++b) { size_t c = off[b]; off[b] = sum; sum += c; }
		for (size_t i = 0; i < n; ++i)
			dst[off[(src[i] >> sh) & 0xffU]++] = src[i];
		uint64_t *sw = src; src = dst; dst = sw;
	}
	if (src != beg) memcpy(beg, src, n * sizeof(uint64_t));
	if (km) ri_kfree(km, tmp); else free(tmp);
}