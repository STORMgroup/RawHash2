#include "sequence_until.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Acklam's rational approximation to standard normal inverse CDF (accurate to ~1e-9). */
static double su_norm_ppf(double p)
{
	static const double a[6] = {
		-3.969683028665376e+01,  2.209460984245205e+02,
		-2.759285104469687e+02,  1.383577518672690e+02,
		-3.066479806614716e+01,  2.506628277459239e+00
	};
	static const double b[5] = {
		-5.447609879822406e+01,  1.615858368580409e+02,
		-1.556989798598866e+02,  6.680131188771972e+01,
		-1.328068155288572e+01
	};
	static const double c[6] = {
		-7.784894002430293e-03, -3.223964580411365e-01,
		-2.400758277161838e+00, -2.549732539343734e+00,
		 4.374664141464968e+00,  2.938163982698783e+00
	};
	static const double d[4] = {
		 7.784695709041462e-03,  3.224671290700398e-01,
		 2.445134137142996e+00,  3.754408661907416e+00
	};
	const double plow = 0.02425;
	const double phigh = 1.0 - plow;
	double q, r;

	if (p <= 0.0) return -1e9;
	if (p >= 1.0) return  1e9;
	if (p < plow) {
		q = sqrt(-2.0 * log(p));
		return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
		       ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
	}
	if (p > phigh) {
		q = sqrt(-2.0 * log(1.0 - p));
		return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
		        ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
	}
	q = p - 0.5;
	r = q * q;
	return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q /
	       (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0);
}

/* Upper-tail critical value of chi^2(df) at significance level alpha. */
static double su_chi2_upper_crit(int df, double alpha)
{
	if (df <= 0 || alpha <= 0.0) return 1e30;
	if (df == 1) {
		double z = su_norm_ppf(1.0 - alpha * 0.5);
		return z * z;
	}
	if (df == 2) {
		return -2.0 * log(alpha);
	}
	double z = su_norm_ppf(1.0 - alpha);
	double h = 2.0 / (9.0 * (double)df);
	double t = 1.0 - h + z * sqrt(h);
	return (t > 0.0) ? ((double)df * t * t * t) : 0.0;
}

static void su_wilson_ci(double c, double n, double z, double *lo, double *hi)
{
	if (n <= 0.0) {
		*lo = 0.0;
		*hi = 1.0;
		return;
	}
	double p = c / n;
	if (p < 0.0) p = 0.0;
	if (p > 1.0) p = 1.0;
	double z2 = z * z;
	double denom = 1.0 + z2 / n;
	double mid = (p + z2 / (2.0 * n)) / denom;
	double rad = p * (1.0 - p) / n + z2 / (4.0 * n * n);
	double hw = (z / denom) * sqrt(rad > 0.0 ? rad : 0.0);
	*lo = (mid - hw > 0.0) ? (mid - hw) : 0.0;
	*hi = (mid + hw < 1.0) ? (mid + hw) : 1.0;
}

/* Delta-method variance of weighted proportion p_k = W_k / S:
 *   Var(p_k) = [B_k * (1 - 2*p_k) + B * p_k^2] / S^2
 * where S = sum_i w_i, B = sum_i w_i^2, B_k = sum_{i in k} w_i^2.
 * Reduces identically to p_k*(1 - p_k)/N when all weights w_i == 1. */
static double su_weighted_prop_var(double w_k, double b_k, double s_tot, double b_tot)
{
	if (s_tot <= 0.0) return 0.0;
	double pk = w_k / s_tot;
	double num = b_k * (1.0 - 2.0 * pk) + b_tot * pk * pk;
	if (num <= 0.0) return 0.0;
	return num / (s_tot * s_tot);
}

static char *su_strdup_n(const char *s, size_t len)
{
	char *out = (char*)malloc(len + 1);
	if (!out) return NULL;
	if (len > 0) memcpy(out, s, len);
	out[len] = '\0';
	return out;
}

typedef struct { uint32_t *slots; size_t cap; } su_htab_t;
static uint64_t su_fnv1a(const char *s, size_t len) {
	uint64_t h = 1469598103934665603ULL;
	for (size_t i = 0; i < len; ++i) { h ^= (unsigned char)s[i]; h *= 1099511628211ULL; }
	return h;
}
static void su_htab_init(su_htab_t *ht, size_t cap) {
	ht->cap = cap; ht->slots = (uint32_t*)malloc(cap * sizeof(uint32_t));
	memset(ht->slots, 0xff, cap * sizeof(uint32_t));
}
static void su_htab_grow(su_htab_t *ht, const ri_su_t *su) {
	size_t ncap = ht->cap * 2, mask = ncap - 1;
	uint32_t *ns = (uint32_t*)malloc(ncap * sizeof(uint32_t));
	memset(ns, 0xff, ncap * sizeof(uint32_t));
	for (uint32_t id = 0; id < su->n_taxa; ++id) {
		size_t h = (size_t)su_fnv1a(su->taxon_names[id], strlen(su->taxon_names[id])) & mask;
		while (ns[h] != UINT32_MAX) h = (h + 1) & mask;
		ns[h] = id;
	}
	free(ht->slots); ht->slots = ns; ht->cap = ncap;
}
static uint32_t su_intern_taxon(ri_su_t *su, su_htab_t *ht, uint32_t *cap, const char *name, size_t len)
{
	if ((size_t)su->n_taxa * 2 >= ht->cap) su_htab_grow(ht, su);
	size_t mask = ht->cap - 1;
	size_t h = (size_t)su_fnv1a(name, len) & mask;
	while (ht->slots[h] != UINT32_MAX) {
		uint32_t id = ht->slots[h];
		if (strlen(su->taxon_names[id]) == len && memcmp(su->taxon_names[id], name, len) == 0)
			return id;
		h = (h + 1) & mask;
	}
	if (su->n_taxa >= *cap) {
		uint32_t ncap = (*cap == 0) ? 16 : (*cap * 2);
		char **nn = (char**)realloc(su->taxon_names, ncap * sizeof(char*));
		if (!nn) return 0;
		su->taxon_names = nn;
		*cap = ncap;
	}
	uint32_t id = su->n_taxa++;
	su->taxon_names[id] = su_strdup_n(name, len);
	ht->slots[h] = id;
	return id;
}

typedef struct {
	char *contig;
	char *taxon;
} su_tmap_entry_t;

static su_tmap_entry_t *su_load_taxon_map(const char *path, size_t *n_out)
{
	FILE *fp = fopen(path, "rt");
	if (!fp) {
		fprintf(stderr, "[ERROR] Cannot open --taxon-map file: %s\n", path);
		return NULL;
	}
	size_t n = 0, cap = 64;
	su_tmap_entry_t *arr = (su_tmap_entry_t*)malloc(cap * sizeof(su_tmap_entry_t));
	char line[4096];
	while (fgets(line, sizeof(line), fp)) {
		if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
		char *p = line;
		while (*p == ' ' || *p == '\t') ++p;
		char *c_start = p;
		while (*p && *p != '\t' && *p != ' ' && *p != '\n' && *p != '\r') ++p;
		size_t c_len = (size_t)(p - c_start);
		if (c_len == 0) continue;
		while (*p == '\t' || *p == ' ') ++p;
		char *t_start = p;
		while (*p && *p != '\t' && *p != '\n' && *p != '\r') ++p;
		while (p > t_start && (p[-1] == ' ' || p[-1] == '\t')) --p;
		size_t t_len = (size_t)(p - t_start);
		if (t_len == 0) continue;
		if (n >= cap) {
			cap *= 2;
			arr = (su_tmap_entry_t*)realloc(arr, cap * sizeof(su_tmap_entry_t));
		}
		arr[n].contig = su_strdup_n(c_start, c_len);
		arr[n].taxon  = su_strdup_n(t_start, t_len);
		n++;
	}
	fclose(fp);
	*n_out = n;
	return arr;
}

int ri_su_validate_opts(double rel_tol, double min_abund, double alpha, double drift_alpha,
                        uint32_t min_reads, uint32_t test_freq)
{
	if (!(rel_tol > 0.0 && rel_tol < 1.0)) {
		fprintf(stderr, "[ERROR] --su-rel-tol must be in (0, 1), got %g\n", rel_tol);
		return -1;
	}
	if (!(min_abund > 0.0 && min_abund < 1.0)) {
		fprintf(stderr, "[ERROR] --su-min-abund must be in (0, 1), got %g\n", min_abund);
		return -1;
	}
	if (!(alpha > 0.0 && alpha < 1.0)) {
		fprintf(stderr, "[ERROR] --su-alpha must be in (0, 1), got %g\n", alpha);
		return -1;
	}
	if (!(drift_alpha >= 0.0 && drift_alpha < 1.0)) {
		fprintf(stderr, "[ERROR] --su-drift-alpha must be in [0, 1), got %g\n", drift_alpha);
		return -1;
	}
	if (min_reads == 0) {
		fprintf(stderr, "[ERROR] --min-reads must be > 0\n");
		return -1;
	}
	if (test_freq == 0) {
		fprintf(stderr, "[ERROR] --test-frequency must be > 0\n");
		return -1;
	}
	return 0;
}

ri_su_t *ri_su_init(uint32_t n_seq, char *const *seq_names, const char *taxon_map_path,
                    double rel_tol, double min_abund, double alpha, double drift_alpha,
                    uint32_t min_reads, uint32_t test_freq, int use_samples)
{
	return ri_su_init_ex(n_seq, seq_names, taxon_map_path, rel_tol, min_abund, alpha,
	                     drift_alpha, min_reads, test_freq, use_samples, 0);
}

ri_su_t *ri_su_init_ex(uint32_t n_seq, char *const *seq_names, const char *taxon_map_path,
                       double rel_tol, double min_abund, double alpha, double drift_alpha,
                       uint32_t min_reads, uint32_t test_freq, int use_samples, int rna_gene_mode)
{
	if (ri_su_validate_opts(rel_tol, min_abund, alpha, drift_alpha, min_reads, test_freq) != 0)
		return NULL;

	ri_su_t *su = (ri_su_t*)calloc(1, sizeof(ri_su_t));
	if (!su) return NULL;

	su->n_seq = n_seq;
	su->rel_tol = rel_tol;
	su->min_abund = min_abund;
	su->alpha = alpha;
	su->drift_alpha = drift_alpha;
	su->min_reads = min_reads;
	su->test_freq = test_freq;
	su->use_samples = use_samples ? 1 : 0;
	su->mode = 0;
	su->tv_tol = 0.15;

	su->seq_to_taxon = (uint32_t*)calloc(n_seq > 0 ? n_seq : 1, sizeof(uint32_t));
	uint32_t tcap = 0;
	su_htab_t ht; su_htab_init(&ht, 1024);

	if (taxon_map_path && taxon_map_path[0] != '\0') {
		size_t n_map = 0;
		su_tmap_entry_t *tmap = su_load_taxon_map(taxon_map_path, &n_map);
		if (!tmap) {
			ri_su_destroy(su);
			return NULL;
		}
		for (uint32_t i = 0; i < n_seq; ++i) {
			const char *cname = (seq_names && seq_names[i]) ? seq_names[i] : "";
			const char *found = NULL;
			for (size_t j = 0; j < n_map; ++j) {
				if (strcmp(tmap[j].contig, cname) == 0) {
					found = tmap[j].taxon;
					break;
				}
			}
			if (found) {
				su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, found, strlen(found));
			} else {
				const char *bar = strchr(cname, '|');
				if (bar && bar > cname)
					su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, cname, (size_t)(bar - cname));
				else
					su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, cname, strlen(cname));
			}
		}
		for (size_t j = 0; j < n_map; ++j) {
			free(tmap[j].contig);
			free(tmap[j].taxon);
		}
		free(tmap);
	} else {
		/* Auto-detect TAXON|contig prefix convention */
		int has_pipe = 0;
		for (uint32_t i = 0; i < n_seq; ++i) {
			if (seq_names && seq_names[i] && strchr(seq_names[i], '|') != NULL) {
				has_pipe = 1;
				break;
			}
		}
		if (!has_pipe && n_seq > 1) {
			fprintf(stderr,
			        "[W::sequence_until] No --taxon-map or TAXON|contig prefix found; "
			        "treating each of %u contigs as a separate taxon\n", n_seq);
		}
		for (uint32_t i = 0; i < n_seq; ++i) {
			const char *cname = (seq_names && seq_names[i]) ? seq_names[i] : "";
			if (rna_gene_mode && strncmp(cname, "DECOY_", 6) == 0) {
				su->seq_to_taxon[i] = UINT32_MAX;
				continue;
			}
			if (has_pipe) {
				const char *bar = strchr(cname, '|');
				if (rna_gene_mode && bar) {
					const char *g0 = bar + 1;
					const char *bar2 = strchr(g0, '|');
					size_t gl = bar2 ? (size_t)(bar2 - g0) : strlen(g0);
					su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, g0, gl);
				} else if (bar && bar > cname) {
					su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, cname, (size_t)(bar - cname));
				} else {
					su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, cname, strlen(cname));
				}
			} else {
				su->seq_to_taxon[i] = su_intern_taxon(su, &ht, &tcap, cname, strlen(cname));
			}
		}
	}

	if (su->n_taxa == 0) {
		su_intern_taxon(su, &ht, &tcap, "unknown", 7);
	}
	free(ht.slots);

	su->taxon_w  = (double*)calloc(su->n_taxa, sizeof(double));
	su->taxon_w2 = (double*)calloc(su->n_taxa, sizeof(double));
	su->taxon_n  = (uint64_t*)calloc(su->n_taxa, sizeof(uint64_t));
	return su;
}

void ri_su_set_mode(ri_su_t *su, int mode, double tv_tol)
{
	if (!su) return;
	su->mode = (mode >= 0 && mode <= 2) ? mode : 0;
	su->tv_tol = (tv_tol > 0.0 && tv_tol < 1.0) ? tv_tol : 0.15;
	if (su->drift_margin <= 0.0) su->drift_margin = 0.05;
}

void ri_su_set_drift_margin(ri_su_t *su, double drift_margin)
{
	if (!su) return;
	su->drift_margin = (drift_margin >= 0.0) ? drift_margin : 0.05;
}

void ri_su_destroy(ri_su_t *su)
{
	if (!su) return;
	if (su->taxon_names) {
		for (uint32_t i = 0; i < su->n_taxa; ++i)
			free(su->taxon_names[i]);
		free(su->taxon_names);
	}
	free(su->seq_to_taxon);
	free(su->taxon_w);
	free(su->taxon_w2);
	free(su->taxon_n);
	free(su->snap_w);
	free(su->snap_w2);
	free(su->snap_n);
	free(su);
}

double ri_su_effective_n(const ri_su_t *su)
{
	if (!su || su->total_mapped_w <= 0.0 || su->total_mapped_w2 <= 0.0) return 0.0;
	if (!su->use_samples) return (double)su->mapped_reads;
	return (su->total_mapped_w * su->total_mapped_w) / su->total_mapped_w2;
}

double ri_su_taxon_effective_n(const ri_su_t *su, uint32_t tid)
{
	if (!su || tid >= su->n_taxa || su->total_mapped_w <= 0.0) return 0.0;
	if (!su->use_samples) return (double)su->mapped_reads;
	double n_kish = ri_su_effective_n(su);
	if (su->taxon_n[tid] == 0) return n_kish;
	double pk = su->taxon_w[tid] / su->total_mapped_w;
	if (pk <= 0.0 || pk >= 1.0) return n_kish;
	double var_k = su_weighted_prop_var(su->taxon_w[tid], su->taxon_w2[tid],
	                                    su->total_mapped_w, su->total_mapped_w2);
	if (var_k <= 0.0) return n_kish;
	double ne = (pk * (1.0 - pk)) / var_k;
	if (su->taxon_n[tid] < 2 && n_kish < ne) ne = n_kish;
	return ne;
}

static void su_push_snapshot(ri_su_t *su)
{
	size_t K = (size_t)su->n_taxa;
	if (su->n_snaps >= su->m_snaps) {
		size_t nm = (su->m_snaps == 0) ? 64 : (su->m_snaps * 2);
		su->snap_w  = (double*)realloc(su->snap_w,  nm * K * sizeof(double));
		su->snap_w2 = (double*)realloc(su->snap_w2, nm * K * sizeof(double));
		su->snap_n  = (uint64_t*)realloc(su->snap_n, nm * K * sizeof(uint64_t));
		su->m_snaps = nm;
	}
	double   *row_w  = su->snap_w  + su->n_snaps * K;
	double   *row_w2 = su->snap_w2 + su->n_snaps * K;
	uint64_t *row_n  = su->snap_n  + su->n_snaps * K;
	for (size_t i = 0; i < K; ++i) {
		row_w[i]  = su->taxon_w[i];
		row_w2[i] = su->taxon_w2[i];
		row_n[i]  = su->taxon_n[i];
	}
	su->n_snaps++;
}

/* Split-half stationarity test over MAPPED taxa only (unmapped share is tracked as a diagnostic
 * only, so drift in unmapped rate does not indefinitely block a stationary mapped composition).
 *   - reads mode   : exact 2 x K_active log-likelihood ratio G-test on mapped counts.
 *   - samples mode : Rao-Scott per-taxon delta-method variance two-sample chi^2 test
 *                    Q = sum_k (1 - p_bar_k) * (p_A,k - p_B,k)^2 / (Var_A(p_A,k) + Var_B(p_B,k)).
 * Returns 1 if significant drift is detected (hold stop), 0 otherwise. */
static int su_split_half_drift(ri_su_t *su)
{
	if (su->drift_alpha <= 0.0 || su->n_snaps < 2 || su->n_taxa < 2) return 0;

	size_t K = (size_t)su->n_taxa;
	size_t cur_idx  = su->n_snaps - 1;
	size_t half_idx = cur_idx / 2;
	const double   *w_cur   = su->snap_w  + cur_idx  * K;
	const double   *w2_cur  = su->snap_w2 + cur_idx  * K;
	const uint64_t *n_cur   = su->snap_n  + cur_idx  * K;
	const double   *w_half  = su->snap_w  + half_idx * K;
	const double   *w2_half = su->snap_w2 + half_idx * K;
	const uint64_t *n_half  = su->snap_n  + half_idx * K;

	double sa = 0.0, ba = 0.0, sb = 0.0, bb = 0.0;
	for (size_t i = 0; i < K; ++i) {
		double wa = w_half[i];
		double wb = w_cur[i] - w_half[i];
		double b2a = w2_half[i];
		double b2b = w2_cur[i] - w2_half[i];
		if (wa > 0.0) { sa += wa; ba += b2a; }
		if (wb > 0.0) { sb += wb; bb += b2b; }
	}
	if (sa <= 0.0 || sb <= 0.0) return 0;

	if (!su->use_samples) {
		double tot = sa + sb;
		double g = 0.0;
		int n_active = 0;
		double other_a = 0.0, other_b = 0.0;
		for (size_t i = 0; i < K; ++i) {
			double a = w_half[i];
			double b = w_cur[i] - w_half[i];
			if (a < 0.0) a = 0.0;
			if (b < 0.0) b = 0.0;
			double cs = a + b;
			double ea = sa * cs / tot;
			double eb = sb * cs / tot;
			if (ea < 5.0 || eb < 5.0) { other_a += a; other_b += b; continue; }
			n_active++;
			if (a > 0.0 && ea > 0.0) g += 2.0 * a * log(a / ea);
			if (b > 0.0 && eb > 0.0) g += 2.0 * b * log(b / eb);
		}
		double ocs = other_a + other_b;
		if (ocs > 0.0) {
			double oea = sa * ocs / tot, oeb = sb * ocs / tot;
			if (oea >= 5.0 && oeb >= 5.0) {
				n_active++;
				if (other_a > 0.0) g += 2.0 * other_a * log(other_a / oea);
				if (other_b > 0.0) g += 2.0 * other_b * log(other_b / oeb);
			}
		}
		if (n_active < 2) return 0;
		int sig = (g > su_chi2_upper_crit(n_active - 1, su->drift_alpha)) ? 1 : 0;
		if (su->mode > 0) {
			double tv_obs = 0.0, tv_exp = 0.0;
			double inv_n = (1.0 / sa) + (1.0 / sb);
			const double c_half = 0.7978845608028654; /* sqrt(2/pi) */
			for (size_t i = 0; i < K; ++i) {
				double a = w_half[i];
				double b = w_cur[i] - w_half[i];
				if (a < 0.0) a = 0.0;
				if (b < 0.0) b = 0.0;
				if (a + b <= 0.0) continue;
				double pa = a / sa, pb = b / sb;
				double pbar = (a + b) / tot;
				tv_obs += fabs(pa - pb);
				if (pbar > 0.0 && pbar < 1.0)
					tv_exp += c_half * sqrt(pbar * (1.0 - pbar) * inv_n);
			}
			tv_obs *= 0.5;
			tv_exp *= 0.5;
			su->last_tv_half_obs = tv_obs;
			su->last_tv_half_exp = tv_exp;
			double margin = (su->drift_margin > 0.0) ? su->drift_margin : 0.05;
			return (sig && (tv_obs - tv_exp > margin)) ? 1 : 0;
		}
		return sig;
	} else {
		double s_tot = sa + sb;
		double q_stat = 0.0;
		int n_active = 0;
		for (size_t i = 0; i < K; ++i) {
			uint64_t na = n_half[i];
			uint64_t nb = (n_cur[i] >= na) ? (n_cur[i] - na) : 0;
			if (na + nb < 5) continue;
			double wa = w_half[i];
			double wb = w_cur[i] - w_half[i];
			double b2a = w2_half[i];
			double b2b = w2_cur[i] - w2_half[i];
			if (wa < 0.0) wa = 0.0;
			if (wb < 0.0) wb = 0.0;
			if (b2a < 0.0) b2a = 0.0;
			if (b2b < 0.0) b2b = 0.0;
			double pa = wa / sa;
			double pb = wb / sb;
			double pbar = (wa + wb) / s_tot;
			double va = su_weighted_prop_var(wa, b2a, sa, ba);
			double vb = su_weighted_prop_var(wb, b2b, sb, bb);
			double vsum = va + vb;
			if (vsum <= 0.0) continue;
			n_active++;
			double diff = pa - pb;
			q_stat += (1.0 - pbar) * (diff * diff) / vsum;
		}
		if (n_active < 2) return 0;
		return (q_stat > su_chi2_upper_crit(n_active - 1, su->drift_alpha)) ? 1 : 0;
	}
}

int ri_su_update(ri_su_t *su, int mapped, uint32_t ref_id, uint32_t n_samples)
{
	if (!su) return 0;
	if (su->stopped) return 1;

	double w = su->use_samples ? ((n_samples > 0) ? (double)n_samples : 1.0) : 1.0;
	double w2 = w * w;

	su->total_reads++;
	if (mapped && ref_id < su->n_seq && su->seq_to_taxon[ref_id] < su->n_taxa) {
		uint32_t tid = su->seq_to_taxon[ref_id];
		su->mapped_reads++;
		su->taxon_n[tid]++;
		su->taxon_w[tid]  += w;
		su->taxon_w2[tid] += w2;
		su->total_mapped_w  += w;
		su->total_mapped_w2 += w2;
	} else {
		su->unmapped_reads++;
		su->unmapped_w  += w;
		su->unmapped_w2 += w2;
	}

	if ((su->total_reads % su->test_freq) != 0) return 0;
	su_push_snapshot(su);

	if (su->total_reads < (uint64_t)su->min_reads) return 0;
	if (su->mapped_reads < 100 || su->total_mapped_w <= 0.0) return 0;

	double n_eff_kish = ri_su_effective_n(su);
	if (n_eff_kish < 100.0) return 0;

	/* Simultaneous Bonferroni Wilson CI across all K = su->n_taxa taxa.
	 * For zero-count taxa (no per-taxon variance estimate), the exemption upper bound
	 * uses Kish n_eff; for observed taxa, both the exemption check and precision check
	 * use the per-taxon delta-method effective sample size (clamped conservatively by
	 * Kish n_eff when taxon_n < 2). In reads mode both equal mapped_reads identically. */
	if (su->mode == 1) {
		/* Mode 1 (rna-profile): plug-in expected TV error + 0.5 * Good-Turing missing mass <= tv_tol */
		double n_eff = su->use_samples ? n_eff_kish : (double)su->mapped_reads;
		uint64_t n1 = 0;
		double tv_plug = 0.0;
		for (uint32_t i = 0; i < su->n_taxa; ++i) {
			if (su->taxon_n[i] == 0) continue;
			if (su->taxon_n[i] == 1) ++n1;
			double p = su->taxon_w[i] / su->total_mapped_w;
			if (p > 0.0 && p < 1.0)
				tv_plug += sqrt(2.0 * p * (1.0 - p) / (3.14159265358979323846 * n_eff));
		}
		double est_tv = 0.5 * tv_plug + 0.5 * ((double)n1 / (double)su->mapped_reads);
		if (est_tv > su->tv_tol) return 0;
	} else if (su->mode == 2) {
		/* Mode 2 (rna-prop): >= 95% of observed genes above min_abund within +/-rel_tol at marginal (1-alpha) */
		double z = su_norm_ppf(1.0 - su->alpha * 0.5);
		uint64_t n_above = 0, n_ok = 0;
		for (uint32_t i = 0; i < su->n_taxa; ++i) {
			if (su->taxon_n[i] == 0) continue;
			double phat = su->taxon_w[i] / su->total_mapped_w;
			if (phat < su->min_abund) continue;
			++n_above;
			double n_eff_i = ri_su_taxon_effective_n(su, i);
			double lo = 0.0, hi = 1.0;
			su_wilson_ci(phat * n_eff_i, n_eff_i, z, &lo, &hi);
			double worst_half = (hi - phat > phat - lo) ? (hi - phat) : (phat - lo);
			if (worst_half <= su->rel_tol * phat) ++n_ok;
		}
		if (n_above < 3 || (double)n_ok < 0.95 * (double)n_above) return 0;
	} else {
		double z = su_norm_ppf(1.0 - su->alpha / (2.0 * (double)su->n_taxa));
		for (uint32_t i = 0; i < su->n_taxa; ++i) {
			double phat = su->taxon_w[i] / su->total_mapped_w;
			double n_eff_i = ri_su_taxon_effective_n(su, i);
			double lo = 0.0, hi = 1.0;
			su_wilson_ci(phat * n_eff_i, n_eff_i, z, &lo, &hi);
			if (hi < su->min_abund) continue;
			double worst_half = (hi - phat > phat - lo) ? (hi - phat) : (phat - lo);
			if (phat <= 0.0 || worst_half > su->rel_tol * phat)
				return 0;
		}
	}

	/* Precision met: apply mapped-taxa-only split-half stationarity guard */
	if (su_split_half_drift(su)) {
		su->drift_holds++;
		return 0;
	}

	su->stopped = 1;
	su->stop_total_reads = su->total_reads;
	su->stop_mapped_reads = su->mapped_reads;
	return 1;
}

void ri_su_print_summary(const ri_su_t *su, FILE *fp)
{
	if (!su || !fp) return;
	double n_eff_kish = ri_su_effective_n(su);
	double z = su_norm_ppf(1.0 - su->alpha / (2.0 * (double)su->n_taxa));
	double ci_pct = 100.0 * (1.0 - su->alpha);
	double unm_pct = (su->total_reads > 0) ? (100.0 * (double)su->unmapped_reads / (double)su->total_reads) : 0.0;
	static const char *mode_names[3] = {"bonferroni", "rna-profile", "rna-prop"};
	const char *mname = (su->mode >= 0 && su->mode <= 2) ? mode_names[su->mode] : "bonferroni";
	fprintf(fp,
	        "[M::sequence_until] %s after %llu total reads (%llu mapped, %llu unmapped [%.2f%%], "
	        "mode=%s, n_eff_kish=%.1f, unit=%s, K=%u taxa, rel_tol=%.3f, min_abund=%.4f, tv_tol=%.3f, alpha=%.3f, drift_holds=%llu)\n",
	        su->stopped ? "STOP triggered" : "Stream ended (criterion not reached)",
	        (unsigned long long)su->total_reads,
	        (unsigned long long)su->mapped_reads,
	        (unsigned long long)su->unmapped_reads,
	        unm_pct,
	        mname,
	        n_eff_kish,
	        su->use_samples ? "samples" : "reads",
	        su->n_taxa,
	        su->rel_tol,
	        su->min_abund,
	        su->tv_tol,
	        su->alpha,
	        (unsigned long long)su->drift_holds);
	if (su->mapped_reads > 0 && (su->n_taxa > 64 || su->mode > 0)) {
		uint64_t obs = 0, n1 = 0, n2 = 0;
		double n_eff = su->use_samples ? n_eff_kish : (double)su->mapped_reads;
		double tv_plug = 0.0;
		for (uint32_t i = 0; i < su->n_taxa; ++i) {
			if (su->taxon_n[i] == 0) continue;
			++obs;
			if (su->taxon_n[i] == 1) ++n1;
			else if (su->taxon_n[i] == 2) ++n2;
			double p = su->taxon_w[i] / su->total_mapped_w;
			if (p > 0.0 && p < 1.0 && n_eff > 0.0)
				tv_plug += sqrt(2.0 * p * (1.0 - p) / (3.14159265358979323846 * n_eff));
		}
		double chao1 = (double)obs + ((double)n1 * (double)n1) / (2.0 * (double)(n2 > 0 ? n2 : 1));
		double gt_cov = 1.0 - (double)n1 / (double)su->mapped_reads;
		double est_tv = 0.5 * tv_plug + 0.5 * ((double)n1 / (double)su->mapped_reads);
		fprintf(fp, "[M::sequence_until]   transcriptome profile: obs_genes=%llu, Chao1=%.0f, GT_cov=%.4f, est_TV=%.4f, split_TV_obs=%.4f, split_TV_exp=%.4f, split_TV_excess=%.4f\n",
		        (unsigned long long)obs, chao1, gt_cov, est_tv,
		        su->last_tv_half_obs, su->last_tv_half_exp, su->last_tv_half_obs - su->last_tv_half_exp);
	}
	if (su->total_mapped_w > 0.0 && su->n_taxa <= 64) {
		for (uint32_t i = 0; i < su->n_taxa; ++i) {
			double phat = su->taxon_w[i] / su->total_mapped_w;
			double n_eff_i = ri_su_taxon_effective_n(su, i);
			double lo = 0.0, hi = 1.0;
			su_wilson_ci(phat * n_eff_i, n_eff_i, z, &lo, &hi);
			fprintf(fp, "[M::sequence_until]   taxon %-24s : %.4f (%.2f%%, %.0f%% sim-CI [%.2f%%, %.2f%%], n=%llu, n_eff=%.1f)\n",
			        su->taxon_names[i], phat, 100.0 * phat, ci_pct, 100.0 * lo, 100.0 * hi,
			        (unsigned long long)su->taxon_n[i], n_eff_i);
		}
	}
}
