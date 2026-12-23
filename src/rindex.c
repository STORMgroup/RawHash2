#include "rindex.h"
#include <assert.h>
#include <fcntl.h>
#include "rsketch.h"
#include "bseq.h"
#include "khash.h"
#include "rh_kvec.h"
#include "kthread.h"
#include "revent.h"

#if defined(WIN32) || defined(_WIN32)
#include <io.h> // for open(2)
#else
#include <unistd.h>
#endif

#define idx_hash(a) ((a)>>1)
#define idx_eq(a, b) ((a)>>1 == (b)>>1)
KHASH_INIT(idx, uint64_t, uint64_t, 1, idx_hash, idx_eq)
KHASH_INIT(idx_rev, uint64_t, uint64_t, 1, idx_hash, idx_eq)
typedef khash_t(idx) idxhash_t;
typedef khash_t(idx_rev) idx_revhash_t;

KHASH_MAP_INIT_STR(str, uint32_t)

#define kroundup64(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, (x)|=(x)>>32, ++(x))
#define mm_seq4_set(s, i, c) ((s)[(i)>>3] |= (uint32_t)(c) << (((i)&7)<<2))

double ri_realtime0;
int ri_verbose = 1;

typedef struct {
	int mini_batch_size;
	uint64_t batch_size, sum_len;
	mm_bseq_file_t* fp;
	ri_idx_t* ri;

	int n_f, cur_f; //number of files, index of the current file (in sf)
	ri_sig_file_t *sfp; //pointer to the current fast5 file
	char **sf; //fast5 file names (multi if directory is given, single if single file is given)
	int n_threads;
	int norm_mode;
	float tv_speed_scale;
	float tv_pivot;
	float speed_inv;
	float rna_min_spb;
	float rna_spb_max;
	uint32_t *sig_lens;
	uint32_t sig_lens_cap;
} pipeline_t;

typedef struct {
    int n_seq;
	mm_bseq1_t* seq;
	ri_sig_t** sig;
	mm128_v a;
	uint32_t *rids;
	uint32_t *lens;
	int n_lens;
	uint32_t first_rid;
	ri_ref_ext_t **exts;
	uint32_t *ext_n;
	float **f_sigs;
	uint32_t *f_lens;
} step_t;

void ri_idx_stat(const ri_idx_t *ri)
{
	fprintf(stderr, "[M::%s] pore kmer size: %d; concatanated events: %d; n_buckets: %d (q=%d bits); w: %d; n: %d; #seq: %d", __func__, ri->k, ri->e, ri->n_buckets, ri->q, ri->w, ri->n, ri->n_seq);
	if (ri->flag & RI_I_PERSISTENCE) {
		fprintf(stderr, "; seg: persistence (delta=%.3f, delta2=%.3f, tv_lambda=%.3f)", ri->pers_delta, ri->pers_delta2, ri->tv_lambda);
		if (ri->flag & RI_I_HASHMODE)
			fprintf(stderr, "; seed_encoding=%d", ri->hash_mode);
		if (ri->flag & RI_I_REFSTAT)
			fprintf(stderr, "; peak_valley_quant=%d ref_ext_per_bp=%.4f", ri->tc_quant, ri->ref_ext_per_bp);
		if (ri->flag & RI_I_MARGINSEL)
			fprintf(stderr, "; robust_seeds=%d", (ri->flag & RI_I_MARGINBLK) ? 2 : 1);
	}
	fprintf(stderr, "\n");
}

ri_idx_t* ri_idx_init(int diff, int b, int w, int e, int n, int q, int n_buckets, int k, float fine_min, float fine_max, float fine_range, int flag){
	ri_idx_t* ri;
	ri = (ri_idx_t*)calloc(1, sizeof(ri_idx_t));
  	ri->b = b, ri->w = w; ri->e = e; ri->n = n; ri->q = q; ri->n_buckets = n_buckets; ri->k = k, ri->flag = flag;
	ri->diff = diff;
	ri->fine_min = fine_min, ri->fine_max = fine_max, ri->fine_range = fine_range;
	ri->tv_lambda = 0.20f; ri->pers_delta = 0.55f; ri->pers_delta2 = 0.0f;
	ri->hash_mode = 0; ri->tc_quant = 0; ri->ref_ext_per_bp = 0.0f; ri->ref_ext_cnt = 0; ri->ref_bp_cnt = 0;
	ri->seq = NULL; ri->sig = NULL; ri->F = NULL; ri->R = NULL; ri->f_l_sig = NULL; ri->r_l_sig = NULL; ri->pore = NULL; ri->h = NULL;
  	ri->B = (ri_idx_bucket_t*)calloc(1<<ri->b, sizeof(ri_idx_bucket_t));
	ri->P = (ri_idx_bucket_t*)calloc(1<<ri->b, sizeof(ri_idx_bucket_t));
  	ri->km = ri_km_init();

	return ri;
}

void ri_idx_destroy(ri_idx_t *ri){
	uint32_t i;
	if (!ri) return;
	if (ri->h) kh_destroy(str, (khash_t(str)*)ri->h);
	if (ri->B) {
		for (i = 0; i < 1U<<ri->b; ++i) {
			if(ri->B[i].p)free(ri->B[i].p);
			free(ri->B[i].a.a);
			kh_destroy(idx, (idxhash_t*)ri->B[i].h);
		}
	}
	if(ri->flag&RI_I_SIG_TARGET && ri->P){
		for (i = 0; i < 1U<<ri->b; ++i) {
			if(ri->P[i].p)free(ri->P[i].p);
			free(ri->P[i].a.a);
			kh_destroy(idx_rev, (idx_revhash_t*)ri->P[i].h);
		}
	}

	if(ri->ref_ext) free(ri->ref_ext);
	if(ri->ref_ext_off) free(ri->ref_ext_off);
	if(ri->km) ri_km_destroy(ri->km);
	if(ri->B)free(ri->B); if(ri->P)free(ri->P); free(ri);
}

void ri_idx_add(ri_idx_t *ri, int n, const mm128_t *a){
	int i, mask = (1<<ri->b) - 1;
	for (i = 0; i < n; ++i) {
		mm128_v *p = &ri->B[a[i].x>>RI_HASH_SHIFT&mask].a;
		rh_kv_push(mm128_t, 0, *p, a[i]);
	}
}

/* Sequence-only tandem-repeat mask: period 1..max_p nt, >=45/60 (75%) exact match ignoring N. */
static void compute_tandem_rep_mask(const char *seq, int len, uint8_t *mask, int max_p)
{
	if (!seq || len < 60) return;
	if (max_p < 1) max_p = 30;
	const int W = 60, TH = 45;
	uint8_t *u = (uint8_t*)malloc((size_t)len);
	for (int i = 0; i < len; ++i) {
		unsigned char c = (unsigned char)seq[i];
		if (c >= 'a' && c <= 'z') c = (unsigned char)(c - 32);
		if (c == 'U') c = 'T';
		u[i] = (c == 'A' || c == 'C' || c == 'G' || c == 'T') ? c : 0;
	}
	for (int p = 1; p <= max_p; ++p) {
		if (len < p + W) break;
		int cnt = 0, last_m = -1;
		for (int i = p; i < len; ++i) {
			if (u[i] && u[i] == u[i - p]) ++cnt;
			if (i >= p + W) {
				int j = i - W;
				if (u[j] && u[j] == u[j - p]) --cnt;
			}
			if (i >= p + W - 1 && cnt >= TH) {
				int s0 = i - W + 1;
				if (s0 <= last_m) s0 = last_m + 1;
				for (int j = s0; j <= i; ++j) mask[j] = 1;
				if (i > last_m) last_m = i;
			}
		}
	}
	free(u);
}

static void sketch_ref_signal(ri_idx_t *ri,
                              const float *s_values,
                              const uint8_t *sig_rep,
                              uint32_t s_len,
                              uint32_t rid,
                              int strand,
                              mm128_v *a,
                              ri_ref_ext_t **ext_out,
                              uint32_t *ext_n_out)
{
	if (s_len == 0) return;
	if (!(ri->flag & RI_I_PERSISTENCE)) {
		ri_sketch(0, s_values, rid, strand, s_len, ri->diff, ri->w, ri->e, ri->n, ri->q, ri->n_buckets, ri->k, ri->fine_min, ri->fine_max, ri->fine_range, a, 0);
		return;
	}
	uint32_t *pos = (uint32_t*)malloc((size_t)s_len * sizeof(uint32_t));
	float    *val = (float*)malloc((size_t)s_len * sizeof(float));
	int8_t   *typ = (int8_t*)malloc((size_t)s_len * sizeof(int8_t));
	int has_scale2 = (ri->pers_delta2 > 0.0f) ? 1 : 0;

	uint32_t n1 = ri_persistent_extrema(s_values, s_len, ri->pers_delta, pos, val, typ);
	uint8_t *ext_rep = NULL;
	if (sig_rep && n1 > 0) {
		ext_rep = (uint8_t*)malloc((size_t)n1);
		for (uint32_t ei = 0; ei < n1; ++ei) ext_rep[ei] = (pos[ei] < s_len && sig_rep[pos[ei]]) ? 1 : 0;
	}
	if (ext_out && ext_n_out && strand == 0 && (ri->flag & RI_I_STORE_EXT) && n1 > 0) {
		ri_ref_ext_t *ea = (ri_ref_ext_t*)malloc((size_t)n1 * sizeof(ri_ref_ext_t));
		for (uint32_t ei = 0; ei < n1; ++ei) {
			ea[ei].val = val[ei];
			uint32_t rbit = (ext_rep && ext_rep[ei]) ? 0x40000000u : 0u;
			ea[ei].pos_type = (pos[ei] & 0x3FFFFFFFu) | rbit | (typ[ei] > 0 ? 0x80000000u : 0u);
		}
		*ext_out = ea; *ext_n_out = n1;
	}
	__sync_fetch_and_add(&ri->ref_ext_cnt, (uint64_t)n1);
	__sync_fetch_and_add(&ri->ref_bp_cnt, (uint64_t)s_len);
	if (ri->flag & RI_I_HASHMODE) {
		int msel = (ri->flag & RI_I_MARGINBLK) ? 2 : ((ri->flag & RI_I_MARGINSEL) ? 1 : 0);
		ri_sketch_extrema_ex(0, val, pos, typ, rid, strand, n1,
		                     ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
		                     ri->fine_min, ri->fine_max, ri->fine_range,
		                     has_scale2, 0, ri->hash_mode, ri->tc_quant, msel, 0, 0.0f, ext_rep, a);
		if (ri->flag & RI_I_RNA_REFSKIP) {
			ri_sketch_extrema_refskip(0, val, pos, typ, rid, strand, n1,
			                          ri->e, ri->q, ri->n_buckets, ri->k,
			                          ri->fine_min, ri->fine_max, ri->fine_range,
			                          has_scale2, 0, ri->hash_mode, ri->tc_quant,
			                          ri->pers_delta + 0.45f, ext_rep, a);
		}
		if (has_scale2) {
			uint32_t n2 = ri_persistent_extrema(s_values, s_len, ri->pers_delta2, pos, val, typ);
			uint8_t *ext_rep2 = NULL;
			if (sig_rep && n2 > 0) {
				ext_rep2 = (uint8_t*)malloc((size_t)n2);
				for (uint32_t ei = 0; ei < n2; ++ei) ext_rep2[ei] = (pos[ei] < s_len && sig_rep[pos[ei]]) ? 1 : 0;
			}
			ri_sketch_extrema_ex(0, val, pos, typ, rid, strand, n2,
			                     ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
			                     ri->fine_min, ri->fine_max, ri->fine_range,
			                     1, 1, ri->hash_mode, ri->tc_quant, msel, 0, 0.0f, ext_rep2, a);
			if (ext_rep2) free(ext_rep2);
		}
	} else {
		if (n1 >= (uint32_t)ri->e) {
			ri_sketch_extrema(0, val, pos, typ, rid, strand, n1,
			                  ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
			                  ri->fine_min, ri->fine_max, ri->fine_range,
			                  has_scale2, 0, 0, 0.0f, a);
		}
		if (has_scale2) {
			uint32_t n2 = ri_persistent_extrema(s_values, s_len, ri->pers_delta2, pos, val, typ);
			if (n2 >= (uint32_t)ri->e) {
				ri_sketch_extrema(0, val, pos, typ, rid, strand, n2,
				                  ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
				                  ri->fine_min, ri->fine_max, ri->fine_range,
				                  1, 1, 0, 0.0f, a);
			}
		}
	}
	if (ext_rep) free(ext_rep);
	free(pos); free(val); free(typ);
}

typedef struct {
	ri_idx_t *ri;
	mm_bseq1_t *seq;
	mm128_v *outs;
	ri_ref_ext_t **exts;
	uint32_t *ext_n;
	float **f_sigs;
	uint32_t *f_lens;
} sketch_batch_t;

static void worker_sketch_contig(void *data, long idx, int tid)
{
	(void)tid;
	sketch_batch_t *b = (sketch_batch_t*)data;
	int i = (int)(idx >> 1);
	int strand = (int)(idx & 1);
	if ((b->ri->flag & RI_I_RNA) && strand == 1) return;
	mm_bseq1_t *t = &b->seq[i];
	if (t->l_seq <= 0) return;
	uint32_t s_len = 0;
	float *s_values = (float*)calloc((size_t)t->l_seq, sizeof(float));
	ri_seq_to_sig(t->seq, t->l_seq, b->ri->pore, b->ri->k, strand, &s_len, s_values);
	uint8_t *sig_rep = NULL;
	if ((b->ri->flag & RI_I_RNA) && (b->ri->flag & RI_I_RNA_REPMASK) && s_len > 0) {
		uint8_t *seq_rep = (uint8_t*)calloc((size_t)t->l_seq, 1);
		compute_tandem_rep_mask(t->seq, t->l_seq, seq_rep, b->ri->rna_rep_max_p > 0 ? b->ri->rna_rep_max_p : 30);
		uint64_t mc = 0;
		for (int bi = 0; bi < t->l_seq; ++bi) mc += seq_rep[bi];
		__sync_fetch_and_add(&b->ri->rep_bp_masked, mc);
		__sync_fetch_and_add(&b->ri->rep_bp_total, (uint64_t)t->l_seq);
		sig_rep = (uint8_t*)calloc((size_t)s_len, 1);
		int half_k = b->ri->k / 2;
		for (uint32_t x = 0; x < s_len; ++x) {
			int sp = (int)x + half_k;
			if (sp < t->l_seq) sig_rep[x] = seq_rep[sp];
		}
		free(seq_rep);
	}
	if (b->ri->flag & RI_I_RNA) {
		for (uint32_t rj = 0; rj < s_len / 2; ++rj) {
			float tmp = s_values[rj];
			s_values[rj] = s_values[s_len - 1 - rj];
			s_values[s_len - 1 - rj] = tmp;
			if (sig_rep) {
				uint8_t rtmp = sig_rep[rj];
				sig_rep[rj] = sig_rep[s_len - 1 - rj];
				sig_rep[s_len - 1 - rj] = rtmp;
			}
		}
	}
	sketch_ref_signal(b->ri, s_values, sig_rep, s_len, t->rid, strand, &b->outs[idx], (strand == 0 && b->exts) ? &b->exts[i] : NULL, (strand == 0 && b->ext_n) ? &b->ext_n[i] : NULL);
	if (sig_rep) free(sig_rep);
	if (strand == 0 && b->f_sigs && b->f_lens && s_len > 0) {
		b->f_sigs[i] = s_values;
		b->f_lens[i] = s_len;
	} else {
		free(s_values);
	}
}

static void *worker_pipeline(void *shared, int step, void *in)
{
	int i;
    pipeline_t *p = (pipeline_t*)shared;
    if (step == 0) { // step 0: read sequences
        step_t *s;
		if (p->sum_len > p->batch_size) return 0;
        s = (step_t*)calloc(1, sizeof(step_t));
		s->seq = mm_bseq_read(p->fp, p->mini_batch_size, 0, &s->n_seq); // read a mini-batch
		if (s->seq) {
			uint32_t old_m, m;
			assert((uint64_t)p->ri->n_seq + s->n_seq <= UINT32_MAX); // to prevent integer overflow
			// make room for p->ri->seq
			old_m = p->ri->n_seq, m = p->ri->n_seq + s->n_seq;
			kroundup32(m); kroundup32(old_m);
			if (old_m != m)
				p->ri->seq = (ri_idx_seq_t*)ri_krealloc(p->ri->km, p->ri->seq, m*sizeof(ri_idx_seq_t));
			for (i = 0; i < s->n_seq; ++i) {
				ri_idx_seq_t *seq = &p->ri->seq[p->ri->n_seq];
				seq->name = (char*)ri_kmalloc(p->ri->km, strlen(s->seq[i].name) + 1);
				strcpy(seq->name, s->seq[i].name);
				seq->len = s->seq[i].l_seq;
				seq->offset = p->sum_len;
				p->sum_len += seq->len;
				s->seq[i].rid = p->ri->n_seq++;
			}
			return s;
		} else free(s);
    } else if (step == 1) { // step 1: compute sketch
        step_t *s = (step_t*)in;

		int seq_c = s->seq[s->n_seq-1].rid + 1;

		if((p->ri->flag&RI_I_STORE_SIG) && !(p->ri->flag&RI_I_RNA)){
			p->ri->F = (float**)ri_krealloc(p->ri->km, p->ri->F,seq_c * sizeof(float*));
			p->ri->f_l_sig = (uint32_t*)ri_krealloc(p->ri->km, p->ri->f_l_sig,seq_c * sizeof(uint32_t));

			// if(!(p->ri->flag&RI_I_REV_QUERY)){
				p->ri->R = (float**)ri_krealloc(p->ri->km, p->ri->R,seq_c * sizeof(float*));
				p->ri->r_l_sig = (uint32_t*)ri_krealloc(p->ri->km, p->ri->r_l_sig,seq_c * sizeof(uint32_t));
			// }

			for (i = 0; i < s->n_seq; ++i) {
				mm_bseq1_t* t = &s->seq[i];
				if (t->l_seq > 0){
					uint32_t s_len;
					uint32_t r_id = s->seq[i].rid;
					p->ri->F[r_id] = (float*)ri_kcalloc(p->ri->km, t->l_seq, sizeof(float));
					float* s_values = p->ri->F[r_id];

					ri_seq_to_sig(t->seq, t->l_seq, p->ri->pore, p->ri->k, 0, &s_len, s_values);
					sketch_ref_signal(p->ri, s_values, NULL, s_len, t->rid, 0, &s->a, NULL, NULL);
					p->ri->f_l_sig[r_id] = s_len;

					// if(!(p->ri->flag&RI_I_REV_QUERY)){
						p->ri->R[r_id] = (float*)ri_kcalloc(p->ri->km, t->l_seq, sizeof(float));
						s_values = p->ri->R[r_id];
						ri_seq_to_sig(t->seq, t->l_seq, p->ri->pore, p->ri->k, 1, &s_len, s_values);
						sketch_ref_signal(p->ri, s_values, NULL, s_len, t->rid, 1, &s->a, NULL, NULL);
						p->ri->r_l_sig[r_id] = s_len;
					// }
				}
				free(t->seq); free(t->name);
			}
		} else if (p->n_threads > 1 && s->n_seq > 0) {
			int n_tasks = 2 * s->n_seq;
			int nt = (p->n_threads < n_tasks) ? p->n_threads : n_tasks;
			mm128_v *outs = (mm128_v*)calloc((size_t)n_tasks, sizeof(mm128_v));
			s->first_rid = s->seq[0].rid;
			if (p->ri->flag & RI_I_STORE_EXT) {
				s->exts  = (ri_ref_ext_t**)calloc((size_t)s->n_seq, sizeof(ri_ref_ext_t*));
				s->ext_n = (uint32_t*)calloc((size_t)s->n_seq, sizeof(uint32_t));
			}
			if ((p->ri->flag & RI_I_STORE_SIG) && (p->ri->flag & RI_I_RNA)) {
				s->f_sigs = (float**)calloc((size_t)s->n_seq, sizeof(float*));
				s->f_lens = (uint32_t*)calloc((size_t)s->n_seq, sizeof(uint32_t));
			}
			sketch_batch_t sb = { p->ri, s->seq, outs, s->exts, s->ext_n, s->f_sigs, s->f_lens };
			kt_for(nt, worker_sketch_contig, &sb, (long)n_tasks);
			size_t tot_n = 0;
			for (int k = 0; k < n_tasks; ++k) tot_n += outs[k].n;
			if (tot_n > 0) {
				rh_kv_resize(mm128_t, 0, s->a, s->a.n + tot_n);
				for (int k = 0; k < n_tasks; ++k) {
					if (outs[k].n > 0) {
						memcpy(s->a.a + s->a.n, outs[k].a, outs[k].n * sizeof(mm128_t));
						s->a.n += outs[k].n;
					}
				}
			}
			for (int k = 0; k < n_tasks; ++k) ri_kfree(0, outs[k].a);
			free(outs);
			for (i = 0; i < s->n_seq; ++i) {
				free(s->seq[i].seq); free(s->seq[i].name);
			}
		} else {
			if (s->n_seq > 0) {
				s->first_rid = s->seq[0].rid;
				if (p->ri->flag & RI_I_STORE_EXT) {
					s->exts  = (ri_ref_ext_t**)calloc((size_t)s->n_seq, sizeof(ri_ref_ext_t*));
					s->ext_n = (uint32_t*)calloc((size_t)s->n_seq, sizeof(uint32_t));
				}
			}
			for (i = 0; i < s->n_seq; ++i) {
				mm_bseq1_t* t = &s->seq[i];
				if (t->l_seq > 0){
					uint32_t s_len;
					float* s_values = (float*)calloc(t->l_seq, sizeof(float));

					ri_seq_to_sig(t->seq, t->l_seq, p->ri->pore, p->ri->k, 0, &s_len, s_values);
					if (p->ri->flag & RI_I_RNA) {
						for (uint32_t rj = 0; rj < s_len / 2; ++rj) {
							float tmp = s_values[rj]; s_values[rj] = s_values[s_len - 1 - rj]; s_values[s_len - 1 - rj] = tmp;
						}
					}
					sketch_ref_signal(p->ri, s_values, NULL, s_len, t->rid, 0, &s->a, s->exts ? &s->exts[i] : NULL, s->ext_n ? &s->ext_n[i] : NULL);

					if (!(p->ri->flag & RI_I_RNA)) {
						ri_seq_to_sig(t->seq, t->l_seq, p->ri->pore, p->ri->k, 1, &s_len, s_values);
						sketch_ref_signal(p->ri, s_values, NULL, s_len, t->rid, 1, &s->a, NULL, NULL);
					}

					free(s_values);
				}
				free(t->seq); free(t->name);
			}
		}
		free(s->seq); s->seq = 0;
		return s;
    } else if (step == 2) { // dispatch sketch to buckets
        step_t *s = (step_t*)in;
		ri_idx_add(p->ri, s->a.n, s->a.a);
		if (s->exts && (p->ri->flag & RI_I_STORE_EXT)) {
			uint32_t need_seq = s->first_rid + (uint32_t)s->n_seq + 1;
			if (need_seq > p->ri->m_ref_ext_seq) {
				uint32_t nm = p->ri->m_ref_ext_seq ? p->ri->m_ref_ext_seq : 1024;
				while (nm < need_seq) nm *= 2;
				p->ri->ref_ext_off = (uint64_t*)realloc(p->ri->ref_ext_off, (size_t)nm * sizeof(uint64_t));
				p->ri->m_ref_ext_seq = nm;
			}
			uint64_t add_n = 0;
			for (int k = 0; k < s->n_seq; ++k) add_n += s->ext_n[k];
			if (p->ri->n_ref_ext + add_n > p->ri->m_ref_ext) {
				uint64_t nm = p->ri->m_ref_ext ? p->ri->m_ref_ext : (1ULL << 20);
				while (nm < p->ri->n_ref_ext + add_n) nm *= 2;
				p->ri->ref_ext = (ri_ref_ext_t*)realloc(p->ri->ref_ext, (size_t)nm * sizeof(ri_ref_ext_t));
				p->ri->m_ref_ext = nm;
			}
			for (int k = 0; k < s->n_seq; ++k) {
				uint32_t rid = s->first_rid + (uint32_t)k;
				p->ri->ref_ext_off[rid] = p->ri->n_ref_ext;
				if (s->ext_n[k] > 0 && s->exts[k]) {
					memcpy(p->ri->ref_ext + p->ri->n_ref_ext, s->exts[k], (size_t)s->ext_n[k] * sizeof(ri_ref_ext_t));
					p->ri->n_ref_ext += s->ext_n[k];
				}
				p->ri->ref_ext_off[rid + 1] = p->ri->n_ref_ext;
				if (s->exts[k]) free(s->exts[k]);
			}
			free(s->exts); free(s->ext_n);
		}
		if (s->f_sigs && (p->ri->flag & RI_I_STORE_SIG) && (p->ri->flag & RI_I_RNA)) {
			uint32_t seq_c = s->first_rid + (uint32_t)s->n_seq;
			p->ri->F = (float**)ri_krealloc(p->ri->km, p->ri->F, (size_t)seq_c * sizeof(float*));
			p->ri->f_l_sig = (uint32_t*)ri_krealloc(p->ri->km, p->ri->f_l_sig, (size_t)seq_c * sizeof(uint32_t));
			p->ri->R = (float**)ri_krealloc(p->ri->km, p->ri->R, (size_t)seq_c * sizeof(float*));
			p->ri->r_l_sig = (uint32_t*)ri_krealloc(p->ri->km, p->ri->r_l_sig, (size_t)seq_c * sizeof(uint32_t));
			for (int k = 0; k < s->n_seq; ++k) {
				uint32_t rid = s->first_rid + (uint32_t)k;
				p->ri->f_l_sig[rid] = s->f_lens[k];
				if (s->f_lens[k] > 0 && s->f_sigs[k]) {
					p->ri->F[rid] = (float*)ri_kmalloc(p->ri->km, (size_t)s->f_lens[k] * sizeof(float));
					memcpy(p->ri->F[rid], s->f_sigs[k], (size_t)s->f_lens[k] * sizeof(float));
				} else { p->ri->F[rid] = NULL; }
				p->ri->R[rid] = NULL; p->ri->r_l_sig[rid] = 0;
				if (s->f_sigs[k]) free(s->f_sigs[k]);
			}
			free(s->f_sigs); free(s->f_lens);
		}
		ri_kfree(0, s->a.a); free(s);
	}
    return 0;
}

ri_sig_t** ri_sig_read(pipeline_t *pl,
					   int64_t chunk_size,
					   int *n_)
{
	int64_t size = 0;
	rhsig_v rsigv = {0,0,0};
	
	*n_ = 0;
	if (pl->n_f < 1) return 0;

	//Debugging for sweeping purposes
	// if(pl->su_nreads >= 2000) return 0;

	rh_kv_resize(ri_sig_t*, 0, rsigv, 4000);

	while (pl->sfp) {
		//Reading data in bulk if the buffer is emptied
		while(pl->sfp && pl->sfp->cur_read == pl->sfp->num_read){
			ri_sig_close(pl->sfp);
			if(pl->cur_f < pl->n_f){
				if((pl->sfp = open_sig(pl->sf[pl->cur_f++], 1)) == 0) break;
			}else {pl->sfp = 0; break;}
		}

		if(!pl->sfp || pl->sfp->cur_read == pl->sfp->num_read) break;
		
		ri_sig_t *s = (ri_sig_t*)calloc(1, sizeof(ri_sig_t));
		rh_kv_push(ri_sig_t*, 0, rsigv, s);
		ri_read_sig(pl->sfp, s, 1, 0);
		size += s->l_sig;

		if(size >= chunk_size) break;
		
		//Debugging for sweeping purposes
		// pl->su_nreads++;
		// if(pl->su_nreads >= 2000) break;
	}

	ri_sig_t** a = 0;
	if(rsigv.n) a = rsigv.a;
	else rh_kv_destroy(rsigv);
	*n_ = rsigv.n;

	return a;
}

static void sketch_one_sig(const pipeline_t *p, ri_sig_t *t, mm128_v *out_a, uint32_t *rid_out, uint32_t *len_out)
{
	if (!t || !t->name || !t->sig || t->l_sig == 0) return;
	*rid_out = t->rid;
	uint32_t s_len = 0;
	double s_sum = 0, s_std = 0;
	uint32_t n_events_sum = 0;
	const ri_idx_t *ri = p->ri;

	if (ri->flag & RI_I_PERSISTENCE) {
		float *v1 = NULL, *v2 = NULL;
		uint32_t *p1 = NULL, *p2 = NULL, n1 = 0, n2 = 0;
		int8_t *t1 = NULL, *t2 = NULL;
		float spb = (ri->sample_per_base > 0.0f) ? ri->sample_per_base : 1.0f;
		float rho_ref = (ri->ref_ext_per_bp > 0.05f) ? ri->ref_ext_per_bp : 0.48f;
		const float *sig_in = t->sig;
		uint32_t l_sig_in = t->l_sig;
		if (ri->flag & RI_I_RNA) {
			uint32_t trim = ri_detect_rna_polya_end(sig_in, l_sig_in);
			if (trim > 0 && trim + 2000 <= l_sig_in) { sig_in += trim; l_sig_in -= trim; }
		}
		uint32_t non_stall_samples = l_sig_in;
		int regime_reset = 0, is_stall_chunk = 0;
		int nm_ava = p->norm_mode | ((ri->flag & RI_I_RAW_PLAT_VAL) ? 0x100 : 0);
		if (p->tv_speed_scale > 0.0f || nm_ava > 0) {
			detect_events_persistence_ex(0, l_sig_in, sig_in, NULL, 0,
				ri->tv_lambda, p->tv_speed_scale, p->tv_pivot, 0.0f, rho_ref,
				ri->pers_delta, ri->pers_delta2,
				&s_sum, &s_std, &n_events_sum,
				&v1, &p1, &t1, &n1, &v2, &p2, &t2, &n2,
				nm_ava, /*is_full=*/1, &non_stall_samples, &regime_reset, &is_stall_chunk, NULL);
		} else {
			detect_events_persistence(0, l_sig_in, sig_in, ri->tv_lambda, ri->pers_delta, ri->pers_delta2,
				&s_sum, &s_std, &n_events_sum, &v1, &p1, &t1, &n1, &v2, &p2, &t2, &n2);
		}
		if (is_stall_chunk) {
			*len_out = 1;
			free(v1); free(p1); free(t1);
			free(v2); free(p2); free(t2);
			return;
		}
		uint32_t eff_s_len = (p->norm_mode > 0) ? non_stall_samples : l_sig_in;
		uint32_t n_read_bp = 1;
		if (p->speed_inv > 0.0f) {
			float rho = (p->speed_inv >= 0.99f && ri->ref_ext_per_bp > 0.05f) ? ri->ref_ext_per_bp : ((p->speed_inv >= 0.99f) ? 0.48f : p->speed_inv);
			float prior_bp = 20.0f;
			float spb_est = ((float)eff_s_len + prior_bp * spb) / ((float)n1 / rho + prior_bp);
			float spb_hi = (p->rna_spb_max > 5.0f) ? p->rna_spb_max : 40.0f;
			if (spb_est < 5.0f) spb_est = 5.0f;
			if (spb_est > spb_hi) spb_est = spb_hi;
			for (uint32_t j = 0; j < n1; ++j) p1[j] = (uint32_t)((float)p1[j] / spb_est + 0.5f);
			for (uint32_t j = 0; j < n2; ++j) p2[j] = (uint32_t)((float)p2[j] / spb_est + 0.5f);
			n_read_bp = (uint32_t)((float)eff_s_len / spb_est + 0.5f);
		} else {
			for (uint32_t j = 0; j < n1; ++j) p1[j] = (uint32_t)((float)p1[j] / spb + 0.5f);
			for (uint32_t j = 0; j < n2; ++j) p2[j] = (uint32_t)((float)p2[j] / spb + 0.5f);
			n_read_bp = (uint32_t)((float)t->l_sig / spb + 0.5f);
		}
		if (n_read_bp == 0) n_read_bp = 1;
		*len_out = n_read_bp;
		if (p->rna_min_spb > 0.0f && ((float)l_sig_in / (float)n_read_bp) < p->rna_min_spb) {
			free(v1); free(p1); free(t1);
			free(v2); free(p2); free(t2);
			return;
		}

		int has_scale2 = (ri->pers_delta2 > 0.0f) ? 1 : 0;
		uint32_t min_need = ((ri->flag & RI_I_HASHMODE) && ri->hash_mode == 3) ? (uint32_t)(ri->e + 1) : (uint32_t)ri->e;
		if (ri->flag & RI_I_HASHMODE) {
			int msel = (ri->flag & RI_I_MARGINBLK) ? 2 : ((ri->flag & RI_I_MARGINSEL) ? 1 : 0);
			if (n1 >= min_need)
				ri_sketch_extrema_ex(0, v1, p1, t1, t->rid, 0, n1, ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
					ri->fine_min, ri->fine_max, ri->fine_range, has_scale2, 0, ri->hash_mode, ri->tc_quant, msel, 0, 0.0f, NULL, out_a);
			if (has_scale2 && n2 >= min_need)
				ri_sketch_extrema_ex(0, v2, p2, t2, t->rid, 0, n2, ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
					ri->fine_min, ri->fine_max, ri->fine_range, 1, 1, ri->hash_mode, ri->tc_quant, msel, 0, 0.0f, NULL, out_a);
		} else {
			if (n1 >= (uint32_t)ri->e)
				ri_sketch_extrema(0, v1, p1, t1, t->rid, 0, n1, ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
					ri->fine_min, ri->fine_max, ri->fine_range, has_scale2, 0, 0, 0.0f, out_a);
			if (has_scale2 && n2 >= (uint32_t)ri->e)
				ri_sketch_extrema(0, v2, p2, t2, t->rid, 0, n2, ri->diff, ri->w, ri->e, ri->q, ri->n_buckets, ri->k,
					ri->fine_min, ri->fine_max, ri->fine_range, 1, 1, 0, 0.0f, out_a);
		}
		free(v1); free(p1); free(t1);
		free(v2); free(p2); free(t2);
	} else {
		float *s_values;
		if (!(ri->flag & RI_I_NO_EVENT_DETECTION))
			s_values = detect_events(0, t->l_sig, t->sig,
				ri->window_length1, ri->window_length2, ri->threshold1, ri->threshold2, ri->peak_height,
				0, 500, &s_sum, &s_std, &n_events_sum, &s_len);
		else s_values = normalize_signal(0, t->sig, t->l_sig, &s_sum, &s_std, &n_events_sum, &s_len);
		*len_out = (s_len > 0) ? s_len : 1;
		short out = (ri->flag & RI_I_OUT_QUANTIZE) ? 1 : 0;
		if (out) fprintf(stdout, "%s\n", t->name);
		if (s_len > 0 && s_values)
			ri_sketch(0, s_values, t->rid, 0, s_len, ri->diff, ri->w, ri->e, ri->n, ri->q, ri->n_buckets, ri->k,
				ri->fine_min, ri->fine_max, ri->fine_range, out_a, out);
		if (s_values) free(s_values);
	}
}

typedef struct {
	const pipeline_t *p;
	ri_sig_t **sig;
	mm128_v *outs;
	uint32_t *rids;
	uint32_t *lens;
} sig_sketch_batch_t;

static void worker_sketch_sig(void *data, long idx, int tid)
{
	(void)tid;
	sig_sketch_batch_t *b = (sig_sketch_batch_t*)data;
	sketch_one_sig(b->p, b->sig[idx], &b->outs[idx], &b->rids[idx], &b->lens[idx]);
}

static void *worker_sig_pipeline(void *shared, int step, void *in)
{
	int i;
    pipeline_t *p = (pipeline_t*)shared;
    if (step == 0) { // step 0: read sequences
        step_t *s;
		if (p->sum_len > p->batch_size) return 0;
        s = (step_t*)calloc(1, sizeof(step_t));

		s->sig = ri_sig_read(p, p->mini_batch_size, &s->n_seq); // read a mini-batch

		if (s->sig) {
			uint32_t old_m, m;
			assert((uint64_t)p->ri->n_seq + s->n_seq <= UINT32_MAX); // to prevent integer overflow
			// make room for p->ri->seq
			old_m = p->ri->n_seq, m = p->ri->n_seq + s->n_seq;
			kroundup32(m); kroundup32(old_m);
			if (old_m != m)
				p->ri->sig = (ri_sig_t*)ri_krealloc(p->ri->km, p->ri->sig, m*sizeof(ri_sig_t));
			for (i = 0; i < s->n_seq; ++i) {
				if(!(s->sig[i]) || 
				!((*(s->sig[i])).name) ||
				!((*(s->sig[i])).sig)) continue;
				ri_sig_t *sig = &p->ri->sig[p->ri->n_seq];
				sig->name = (char*)ri_kmalloc(p->ri->km, strlen((*(s->sig[i])).name) + 1);
				strcpy(sig->name, (*(s->sig[i])).name);
				sig->l_sig = (*(s->sig[i])).l_sig;
				sig->offset = p->sum_len;
				uint64_t est_bp = (p->ri->sample_per_base > 0.0f)
					? (uint64_t)((double)sig->l_sig / (double)p->ri->sample_per_base + 0.5)
					: (uint64_t)sig->l_sig;
				if (est_bp == 0 && sig->l_sig > 0) est_bp = 1;
				p->sum_len += est_bp;
				(*(s->sig[i])).rid = p->ri->n_seq++;
			}
		}else {
			free(s); s = 0;
		}
		return s;
    } else if (step == 1) { // step 1: compute sketch
        step_t *s = (step_t*)in;
        s->rids = (s->n_seq > 0) ? (uint32_t*)malloc((size_t)s->n_seq * sizeof(uint32_t)) : NULL;
        s->lens = (s->n_seq > 0) ? (uint32_t*)calloc((size_t)s->n_seq, sizeof(uint32_t)) : NULL;
        s->n_lens = s->n_seq;
        for (i = 0; i < s->n_seq; ++i) s->rids[i] = UINT32_MAX;

        if (!(p->ri->flag & RI_I_OUT_QUANTIZE) && p->n_threads > 1 && s->n_seq > 1) {
            int nt = (p->n_threads < s->n_seq) ? p->n_threads : s->n_seq;
            mm128_v *outs = (mm128_v*)calloc((size_t)s->n_seq, sizeof(mm128_v));
            sig_sketch_batch_t ssb = { p, s->sig, outs, s->rids, s->lens };
            kt_for(nt, worker_sketch_sig, &ssb, (long)s->n_seq);
            size_t tot_n = 0;
            for (i = 0; i < s->n_seq; ++i) tot_n += outs[i].n;
            if (tot_n > 0) {
                rh_kv_resize(mm128_t, 0, s->a, s->a.n + tot_n);
                for (i = 0; i < s->n_seq; ++i) {
                    if (outs[i].n > 0) {
                        memcpy(s->a.a + s->a.n, outs[i].a, outs[i].n * sizeof(mm128_t));
                        s->a.n += outs[i].n;
                    }
                }
            }
            for (i = 0; i < s->n_seq; ++i) ri_kfree(0, outs[i].a);
            free(outs);
        } else {
            for (i = 0; i < s->n_seq; ++i) {
                sketch_one_sig(p, s->sig[i], &s->a, &s->rids[i], &s->lens[i]);
            }
        }
        for (i = 0; i < s->n_seq; ++i) {
            if (s->sig[i]) { free(s->sig[i]->sig); free(s->sig[i]->name); free(s->sig[i]); }
        }
        free(s->sig); s->sig = 0;

        if (p->ri->flag & RI_I_OUT_QUANTIZE) {
            if (s->a.a) ri_kfree(0, s->a.a);
            free(s->rids); free(s->lens);
            free(s); s = 0;
        }
        return s;
    } else if (step == 2) { // dispatch sketch to buckets
        step_t *s = (step_t*)in;
        ri_idx_add(p->ri, s->a.n, s->a.a);
        if (s->rids && s->lens) {
            for (i = 0; i < s->n_lens; ++i) {
                uint32_t rid = s->rids[i];
                if (rid == UINT32_MAX || s->lens[i] == 0) continue;
                if (rid >= p->sig_lens_cap) {
                    uint32_t nc = p->sig_lens_cap ? p->sig_lens_cap : 1024;
                    while (nc <= rid) nc <<= 1;
                    p->sig_lens = (uint32_t*)realloc(p->sig_lens, (size_t)nc * sizeof(uint32_t));
                    memset(p->sig_lens + p->sig_lens_cap, 0, (size_t)(nc - p->sig_lens_cap) * sizeof(uint32_t));
                    p->sig_lens_cap = nc;
                }
                p->sig_lens[rid] = s->lens[i];
            }
        }
        free(s->rids); free(s->lens);
        ri_kfree(0, s->a.a); free(s);
    }
    return 0;
}

static void worker_post(void *g, long i, int tid){
	int n, n_keys;
	size_t j, start_a, start_p;
	idxhash_t *h = 0;
	ri_idx_t *ri = (ri_idx_t*)g;
	ri_idx_bucket_t *b = &ri->B[i];
	if (b->a.n == 0) return;

	// sort by hash values of sketches (e.g., minimizer hash value)
	radix_sort_128x(b->a.a, b->a.a + b->a.n);

	// count and preallocate
	for (j = 1, n = 1, n_keys = 0, b->n = 0; j <= b->a.n; ++j) {
		//canf: make sure to shift b->a.a[j].x accordingly if we store more data there
		if (j == b->a.n || b->a.a[j].x>>RI_HASH_SHIFT != b->a.a[j-1].x>>RI_HASH_SHIFT) {
			++n_keys;
			if (n > 1) b->n += n;
			n = 1;
		} else ++n;
	}
	h = kh_init(idx);
	kh_resize(idx, h, n_keys);
	b->p = (uint64_t*)calloc(b->n, 8);

	// create the hash table
	for (j = 1, n = 1, start_a = start_p = 0; j <= b->a.n; ++j) {
		if (j == b->a.n || b->a.a[j].x>>RI_HASH_SHIFT != b->a.a[j-1].x>>RI_HASH_SHIFT) {
			khint_t itr;
			int absent;
			mm128_t *p = &b->a.a[j-1];
			itr = kh_put(idx, h, p->x>>RI_HASH_SHIFT>>ri->b<<1, &absent);
			assert(absent && j == start_a + n);
			if (n == 1) {
				kh_key(h, itr) |= 1;
				kh_val(h, itr) = p->y;
			} else {
				int k;
				for (k = 0; k < n; ++k)
					b->p[start_p + k] = b->a.a[start_a + k].y;
				radix_sort_64(&b->p[start_p], &b->p[start_p + n]); // sort by position; needed as in-place radix_sort_128x() is not stable
				kh_val(h, itr) = (uint64_t)start_p<<32 | n;
				start_p += n;
			}
			start_a = j, n = 1;
		} else ++n;
	}
	b->h = h;
	assert(b->n == (int32_t)start_p);

	// deallocate and clear b->a
	ri_kfree(0, b->a.a);
	b->a.n = b->a.m = 0, b->a.a = 0;
}

// static void worker_post_P(void *g, long i, int tid){
// 	int n, n_keys;
// 	size_t j, start_a, start_p;
// 	idx_revhash_t *h = 0;
// 	ri_idx_t *ri = (ri_idx_t*)g;
// 	ri_idx_bucket_t *b = &ri->P[i];
// 	if (b->a.n == 0) return;

// 	// sort by hash values of reverse values
// 	radix_sort_128x(b->a.a, b->a.a + b->a.n);

// 	// count and preallocate
// 	for (j = 1, n = 1, n_keys = 0, b->n = 0; j <= b->a.n; ++j) {
// 		if (j == b->a.n || b->a.a[j].x != b->a.a[j-1].x) {
// 			if(n == 1)++n_keys;
// 			n = 1;
// 		} else ++n;
// 	}
// 	h = kh_init(idx_rev);
// 	kh_resize(idx_rev, h, n_keys);
// 	// b->p = (uint64_t*)calloc(b->n, 8);

// 	// create the hash table
// 	for (j = 1, n = 1, start_a = start_p = 0; j <= b->a.n; ++j) {
// 		if (j == b->a.n || b->a.a[j].x != b->a.a[j-1].x) {
// 			if(n == 1){
// 				khint_t itr;
// 				int absent;
// 				mm128_t *p = &b->a.a[j-1];
// 				itr = kh_put(idx_rev, h, p->x>>ri->b<<1, &absent);
// 				assert(absent);
// 				kh_key(h, itr) |= 1;
// 				kh_val(h, itr) = p->y;
// 			}
// 			n = 1;
// 		} else ++n;
// 	}
// 	b->h = h;

// 	// deallocate and clear b->a
// 	ri_kfree(0, b->a.a);
// 	b->a.n = b->a.m = 0, b->a.a = 0;
// }

static void worker_post_P(void *g, long i, int tid){
	int n, n_keys;
	size_t j, start_a, start_p;
	idx_revhash_t *h = 0;
	ri_idx_t *ri = (ri_idx_t*)g;
	ri_idx_bucket_t *b = &ri->P[i];
	if (b->a.n == 0) return;

	// sort by hash values of sketches (e.g., minimizer hash value)
	radix_sort_128x(b->a.a, b->a.a + b->a.n);

	// count and preallocate
	for (j = 1, n = 1, n_keys = 0, b->n = 0; j <= b->a.n; ++j) {
		//canf: make sure to shift b->a.a[j].x accordingly if we store more data there
		if (j == b->a.n || b->a.a[j].x != b->a.a[j-1].x) {
			++n_keys;
			if (n > 1) b->n += n;
			n = 1;
		} else ++n;
	}
	h = kh_init(idx_rev);
	kh_resize(idx_rev, h, n_keys);
	b->p = (uint64_t*)calloc(b->n, 8);

	// create the hash table
	for (j = 1, n = 1, start_a = start_p = 0; j <= b->a.n; ++j) {
		if (j == b->a.n || b->a.a[j].x != b->a.a[j-1].x) {
			khint_t itr;
			int absent;
			mm128_t *p = &b->a.a[j-1];
			itr = kh_put(idx_rev, h, p->x>>ri->b<<1, &absent);
			assert(absent && j == start_a + n);
			if (n == 1) {
				kh_key(h, itr) |= 1;
				kh_val(h, itr) = p->y;
			} else {
				int k;
				for (k = 0; k < n; ++k)
					b->p[start_p + k] = b->a.a[start_a + k].y;
				radix_sort_64(&b->p[start_p], &b->p[start_p + n]); // sort by position; needed as in-place radix_sort_128x() is not stable
				kh_val(h, itr) = (uint64_t)start_p<<32 | n;
				start_p += n;
			}
			start_a = j, n = 1;
		} else ++n;
	}
	b->h = h;
	assert(b->n == (int32_t)start_p);

	// deallocate and clear b->a
	ri_kfree(0, b->a.a);
	b->a.n = b->a.m = 0, b->a.a = 0;
}
 
static void ri_idx_post(ri_idx_t *ri, int n_threads){
	kt_for(n_threads, worker_post, ri, 1<<ri->b);
	// if(ri->flag&RI_I_REV_QUERY)
	// 	kt_for(n_threads, worker_post_P, ri, 1<<ri->b);

	// int* histogram = (int*)calloc(201, sizeof(int));

	// for(int i = 0; i < 1<<ri->b; ++i){
	// 	ri_idx_bucket_t *b = &ri->P[i];
	// 	khint_t k;
	// 	idx_revhash_t *h = (idx_revhash_t*)b->h;
	// 	uint32_t size = h? h->size : 0;
	// 	if (size == 0) continue;
	// 	for (k = 0; k < kh_end(h); ++k) {
	// 		uint32_t x;
	// 		if (!kh_exist(h, k)) continue;
	// 		x = (uint32_t)kh_val(h, k);
	// 		if(kh_key(h, k)&1) histogram[0]++;
	// 		else if(x < 201) histogram[x-1]++;
	// 		else histogram[200]++;
	// 	}
	// }

	// for(int i = 0; i < 201; i++){
	// 	fprintf(stderr, "histogram[%d]: %d\n", i, histogram[i]);
	// }

	// free(histogram);
}

void ri_idx_sort(ri_idx_t *ri, int n_threads){
	ri_idx_post(ri, n_threads);
}

const uint64_t *ri_idx_get(const ri_idx_t *ri, uint64_t hashval, int *n){

	int mask = (1<<ri->b) - 1;
	khint_t k;
	ri_idx_bucket_t *b = &ri->B[hashval&mask];
	idxhash_t *h = (idxhash_t*)b->h;
	*n = 0;
	if (h == 0) return 0;
	k = kh_get(idx, h, hashval>>ri->b<<1);
	if (k == kh_end(h)) return 0;
	if (kh_key(h, k)&1) { // special casing when there is only one k-mer
		*n = 1;
		return &kh_val(h, k);
	} else {
		*n = (uint32_t)kh_val(h, k);
		return &b->p[kh_val(h, k)>>32];
	}
}

// const uint64_t *ri_idx_rev_get(const ri_idx_t *ri, uint64_t hashval){
// 	uint64_t mask = (1ULL<<ri->b) - 1;
// 	khint_t k;
// 	ri_idx_bucket_t *b = &ri->P[hashval&mask];
// 	idx_revhash_t *h = (idx_revhash_t*)b->h;
// 	if (h == 0) return 0;
// 	k = kh_get(idx_rev, h, hashval>>ri->b<<1);
// 	if (k == kh_end(h)) return 0;
// 	return &kh_val(h, k);
// }

const uint64_t *ri_idx_rev_get(const ri_idx_t *ri, uint64_t hashval, int *n){
	int mask = (1<<ri->b) - 1;
	khint_t k;
	ri_idx_bucket_t *b = &ri->P[hashval&mask];
	idx_revhash_t *h = (idx_revhash_t*)b->h;
	*n = 0;
	if (h == 0) return 0;
	k = kh_get(idx_rev, h, hashval>>ri->b<<1);
	if (k == kh_end(h)) return 0;
	if (kh_key(h, k)&1) { // special casing when there is only one k-mer
		*n = 1;
		return &kh_val(h, k);
	} else {
		*n = (uint32_t)kh_val(h, k);
		return &b->p[kh_val(h, k)>>32];
	}
}

void ri_idx_dump(FILE* idx_file, const ri_idx_t* ri){

	uint32_t pars[7], i;

	pars[0] = ri->w, pars[1] = ri->e, pars[2] = ri->n, pars[3] = ri->q, pars[4] = ri->k, pars[5] = ri->n_seq, pars[6] = ri->flag;
	
	if (ri->flag & RI_I_V25_HDR_FLAGS) {
		uint32_t fmt_ver = (ri->flag & (RI_I_RNA | RI_I_RAW_PLAT_VAL | RI_I_STORE_EXT | RI_I_RNA_REPMASK | RI_I_RNA_REFSKIP))
			? ((ri->flag & RI_I_RNA_REPMASK) ? 3u : 2u) : 1u;
		fwrite(RI_IDX_MAGIC_V25, 1, RI_IDX_MAGIC_V25_BYTE, idx_file);
		fwrite(&fmt_ver, sizeof(uint32_t), 1, idx_file);
	} else {
		fwrite(RI_IDX_MAGIC, 1, RI_IDX_MAGIC_BYTE, idx_file);
	}
	fwrite(pars, sizeof(uint32_t), 7, idx_file);
	fwrite(&ri->diff, sizeof(int), 1, idx_file);
	fwrite(&ri->fine_min, sizeof(float), 1, idx_file);
	fwrite(&ri->fine_max, sizeof(float), 1, idx_file);
	fwrite(&ri->fine_range, sizeof(float), 1, idx_file);
	fwrite(&ri->n_buckets, sizeof(int32_t), 1, idx_file);
	if (ri->flag & RI_I_PERSISTENCE) {
		fwrite(&ri->tv_lambda, sizeof(float), 1, idx_file);
		fwrite(&ri->pers_delta, sizeof(float), 1, idx_file);
		fwrite(&ri->pers_delta2, sizeof(float), 1, idx_file);
	}
	if (ri->flag & RI_I_HASHMODE) {
		fwrite(&ri->hash_mode, sizeof(int32_t), 1, idx_file);
	}
	if (ri->flag & RI_I_REFSTAT) {
		fwrite(&ri->tc_quant, sizeof(int32_t), 1, idx_file);
		fwrite(&ri->ref_ext_per_bp, sizeof(float), 1, idx_file);
	}
	ri_pore_t pore_hdr;
	memset(&pore_hdr, 0, sizeof(ri_pore_t));
	pore_hdr.n_pore_vals = ri->pore->n_pore_vals;
	pore_hdr.k = ri->pore->k;
	pore_hdr.max_val = ri->pore->max_val;
	pore_hdr.min_val = ri->pore->min_val;
	fwrite(&pore_hdr, sizeof(ri_pore_t), 1, idx_file);
	fwrite(ri->pore->pore_vals, sizeof(float), ri->pore->n_pore_vals, idx_file);
	fwrite(ri->pore->pore_inds, sizeof(ri_porei_t), ri->pore->n_pore_vals, idx_file);

	for (i = 0; i < ri->n_seq; ++i) {
		if(ri->flag & RI_I_SIG_TARGET){
			if (ri->sig[i].name) {
				uint8_t l = strlen(ri->sig[i].name);
				fwrite(&l, 1, 1, idx_file);
				fwrite(ri->sig[i].name, 1, l, idx_file);
			} else {
				uint8_t l = 0;
				fwrite(&l, 1, 1, idx_file);
			}
			fwrite(&ri->sig[i].l_sig, 4, 1, idx_file);
		}else {
			if (ri->seq[i].name) {
				uint8_t l = strlen(ri->seq[i].name);
				fwrite(&l, 1, 1, idx_file);
				fwrite(ri->seq[i].name, 1, l, idx_file);
			} else {
				uint8_t l = 0;
				fwrite(&l, 1, 1, idx_file);
			}
			fwrite(&ri->seq[i].len, 4, 1, idx_file);
		}

		if(ri->flag & RI_I_STORE_SIG){
			fwrite(&(ri->f_l_sig[i]), 4, 1, idx_file);
			if (ri->f_l_sig[i] > 0 && ri->F[i]) fwrite(ri->F[i], 4, ri->f_l_sig[i], idx_file);
			fwrite(&(ri->r_l_sig[i]), 4, 1, idx_file);
			if (ri->r_l_sig[i] > 0 && ri->R[i]) fwrite(ri->R[i], 4, ri->r_l_sig[i], idx_file);
		}
	}

	for (i = 0; i < 1U<<ri->b; ++i) {
		ri_idx_bucket_t *b = &ri->B[i];
		khint_t k;
		idxhash_t *h = (idxhash_t*)b->h;
		uint32_t size = h? h->size : 0;
		fwrite(&b->n, 4, 1, idx_file);
		fwrite(b->p, 8, b->n, idx_file);
		fwrite(&size, 4, 1, idx_file);
		if (size == 0) continue;
		for (k = 0; k < kh_end(h); ++k) {
			uint64_t x[2];
			if (!kh_exist(h, k)) continue;
			x[0] = kh_key(h, k), x[1] = kh_val(h, k);
			fwrite(x, 8, 2, idx_file);
		}
	}
	if (ri->flag & RI_I_STORE_EXT) {
		fwrite(&ri->n_ref_ext, sizeof(uint64_t), 1, idx_file);
		fwrite(ri->ref_ext_off, sizeof(uint64_t), (size_t)ri->n_seq + 1, idx_file);
		if (ri->n_ref_ext > 0) fwrite(ri->ref_ext, sizeof(ri_ref_ext_t), (size_t)ri->n_ref_ext, idx_file);
	}

	// if(ri->flag&RI_I_REV_QUERY){
	// 	for (i = 0; i < 1U<<ri->b; ++i) {
	// 		ri_idx_bucket_t *b = &ri->P[i];
	// 		khint_t k;
	// 		idx_revhash_t *h = (idx_revhash_t*)b->h;
	// 		uint32_t size = h? h->size : 0;
	// 		fwrite(&b->n, 4, 1, idx_file);
	// 		fwrite(b->p, 8, b->n, idx_file);
	// 		fwrite(&size, 4, 1, idx_file);
	// 		if (size == 0) continue;
	// 		for (k = 0; k < kh_end(h); ++k) {
	// 			uint64_t x[2];
	// 			if (!kh_exist(h, k)) continue;
	// 			x[0] = kh_key(h, k), x[1] = kh_val(h, k);
	// 			fwrite(x, 8, 2, idx_file);
	// 		}
	// 	}
	// }

	fflush(idx_file);
}

ri_idx_t* ri_idx_load(FILE* idx_file){

	ri_idx_t* ri;
	uint64_t sum_len = 0;
	int64_t file_end = -1;
	{
#ifdef _WIN32
		int64_t cur_pos = _ftelli64(idx_file);
		if (cur_pos >= 0 && _fseeki64(idx_file, 0, SEEK_END) == 0) {
			file_end = _ftelli64(idx_file);
			_fseeki64(idx_file, cur_pos, SEEK_SET);
		}
#else
		long cur_pos = ftell(idx_file);
		if (cur_pos >= 0 && fseek(idx_file, 0, SEEK_END) == 0) {
			file_end = (int64_t)ftell(idx_file);
			fseek(idx_file, cur_pos, SEEK_SET);
		}
#endif
	}

	char magic[RI_IDX_MAGIC_V25_BYTE];
	uint32_t i;
	int pars[7];

	if (fread(magic, 1, RI_IDX_MAGIC_BYTE, idx_file) != RI_IDX_MAGIC_BYTE) return 0;
	if (strncmp(magic, RI_IDX_MAGIC, RI_IDX_MAGIC_BYTE) == 0) {
		if (fread(&pars[0], sizeof(int), 7, idx_file) != 7) return 0;
		if (pars[6] & RI_I_V25_HDR_FLAGS)
			fprintf(stderr, "[W::%s] loading pre-RH2p5 extended index (magic RI2); migrate with 'rawhash2 -d new.ind old.ind' or rebuild with v2.5\n", __func__);
	} else {
		uint32_t fmt_ver = 0;
		if (fread(magic + RI_IDX_MAGIC_BYTE, 1, RI_IDX_MAGIC_V25_BYTE - RI_IDX_MAGIC_BYTE, idx_file) != (RI_IDX_MAGIC_V25_BYTE - RI_IDX_MAGIC_BYTE)) return 0;
		if (strncmp(magic, RI_IDX_MAGIC_V25, RI_IDX_MAGIC_V25_BYTE) != 0) return 0;
		if (fread(&fmt_ver, sizeof(uint32_t), 1, idx_file) != 1) return 0;
		if (fmt_ver < 1u || fmt_ver > RI_IDX_FORMAT_VERSION) {
			fprintf(stderr, "[E::%s] unsupported RH2p5 index format version %u\n", __func__, fmt_ver);
			return 0;
		}
		if (fread(&pars[0], sizeof(int), 7, idx_file) != 7) return 0;
	}

	if ((uint32_t)pars[6] & ~(uint32_t)RI_I_KNOWN_FLAGS) {
		fprintf(stderr, "[E::%s] unsupported index flags 0x%x (unknown bits 0x%x); rebuild or use a newer RawHash2 binary\n",
		        __func__, (uint32_t)pars[6], (uint32_t)pars[6] & ~(uint32_t)RI_I_KNOWN_FLAGS);
		return 0;
	}

#define RI_FREAD_HDR(ptr, sz, cnt) do { \
	if (fread((ptr), (sz), (cnt), idx_file) != (size_t)(cnt)) { \
		fprintf(stderr, "[E::%s] truncated or unreadable index header\n", __func__); \
		return 0; \
	} \
} while (0)
#define RI_FREAD_BODY(ptr, sz, cnt) do { \
	if (fread((ptr), (sz), (cnt), idx_file) != (size_t)(cnt)) { \
		fprintf(stderr, "[E::%s] truncated or unreadable index body\n", __func__); \
		ri_idx_destroy(ri); \
		return 0; \
	} \
} while (0)
#ifdef _WIN32
#define RI_FTELL64(fp) ((int64_t)_ftelli64(fp))
#else
#define RI_FTELL64(fp) ((int64_t)ftell(fp))
#endif
#define RI_CHECK_REM_HDR(cnt, elem_sz) do { \
	if (file_end >= 0) { \
		int64_t _pos = RI_FTELL64(idx_file); \
		if (_pos < 0 || _pos > file_end || \
		    (uint64_t)(cnt) > (uint64_t)(file_end - _pos) / (uint64_t)(elem_sz)) { \
			fprintf(stderr, "[E::%s] corrupt or truncated index header (count exceeds remaining file size)\n", __func__); \
			return 0; \
		} \
	} \
} while (0)
#define RI_CHECK_REM(cnt, elem_sz) do { \
	if (file_end >= 0) { \
		int64_t _pos = RI_FTELL64(idx_file); \
		if (_pos < 0 || _pos > file_end || \
		    (uint64_t)(cnt) > (uint64_t)(file_end - _pos) / (uint64_t)(elem_sz)) { \
			fprintf(stderr, "[E::%s] corrupt or truncated index body (count exceeds remaining file size)\n", __func__); \
			ri_idx_destroy(ri); \
			return 0; \
		} \
	} \
} while (0)

	int diff;
	float fine_min, fine_max, fine_range;
	int32_t n_buckets;
	RI_FREAD_HDR(&diff, sizeof(int), 1);
	RI_FREAD_HDR(&fine_min, sizeof(float), 1);
	RI_FREAD_HDR(&fine_max, sizeof(float), 1);
	RI_FREAD_HDR(&fine_range, sizeof(float), 1);
	RI_FREAD_HDR(&n_buckets, sizeof(int32_t), 1);

	float tv_lambda = 0.20f, pers_delta = 0.55f, pers_delta2 = 0.0f;
	if (pars[6] & RI_I_PERSISTENCE) {
		RI_FREAD_HDR(&tv_lambda, sizeof(float), 1);
		RI_FREAD_HDR(&pers_delta, sizeof(float), 1);
		RI_FREAD_HDR(&pers_delta2, sizeof(float), 1);
	}
	int32_t hash_mode = 0;
	if (pars[6] & RI_I_HASHMODE) {
		RI_FREAD_HDR(&hash_mode, sizeof(int32_t), 1);
	}
	int32_t tc_quant = 0; float ref_ext_per_bp = 0.0f;
	if (pars[6] & RI_I_REFSTAT) {
		RI_FREAD_HDR(&tc_quant, sizeof(int32_t), 1);
		RI_FREAD_HDR(&ref_ext_per_bp, sizeof(float), 1);
	}
	RI_CHECK_REM_HDR((uint32_t)pars[5], 5);
	ri = ri_idx_init(diff, 14, pars[0], pars[1], pars[2], pars[3], n_buckets, pars[4], fine_min, fine_max, fine_range, pars[6]);
	ri->tv_lambda = tv_lambda;
	ri->pers_delta = pers_delta;
	ri->pers_delta2 = pers_delta2;
	ri->hash_mode = hash_mode;
	ri->tc_quant = tc_quant; ri->ref_ext_per_bp = ref_ext_per_bp;
	ri->n_seq = pars[5];
	if(ri->flag&RI_I_SIG_TARGET) ri->sig = (ri_sig_t*)ri_kcalloc(ri->km, ri->n_seq, sizeof(ri_sig_t));
	else ri->seq = (ri_idx_seq_t*)ri_kcalloc(ri->km, ri->n_seq, sizeof(ri_idx_seq_t));

	ri->pore = (ri_pore_t*)ri_kcalloc(ri->km, 1, sizeof(ri_pore_t));
	RI_FREAD_BODY(ri->pore, sizeof(ri_pore_t), 1);
	ri->pore->pore_vals = 0; ri->pore->pore_inds = 0;
	RI_CHECK_REM((uint64_t)ri->pore->n_pore_vals, sizeof(float) + sizeof(ri_porei_t));
	ri->pore->pore_vals = (float*)ri_kmalloc(ri->km, (size_t)ri->pore->n_pore_vals * sizeof(float));
	RI_FREAD_BODY(ri->pore->pore_vals, sizeof(float), ri->pore->n_pore_vals);
	ri->pore->pore_inds = (ri_porei_t*)ri_kmalloc(ri->km, (size_t)ri->pore->n_pore_vals * sizeof(ri_porei_t));
	RI_FREAD_BODY(ri->pore->pore_inds, sizeof(ri_porei_t), ri->pore->n_pore_vals);

	if(ri->flag & RI_I_STORE_SIG){
		ri->F = (float**)ri_kcalloc(ri->km, ri->n_seq, sizeof(float*));
		ri->f_l_sig = (uint32_t*)ri_kcalloc(ri->km, ri->n_seq, sizeof(uint32_t));
		// if(!(ri->flag&RI_I_REV_QUERY)){
			ri->R = (float**)ri_kcalloc(ri->km, ri->n_seq, sizeof(float*));
			ri->r_l_sig = (uint32_t*)ri_kcalloc(ri->km, ri->n_seq, sizeof(uint32_t));
		// }
	}

	for (i = 0; i < ri->n_seq; ++i) {
		uint8_t l = 0;
		if(ri->flag&RI_I_SIG_TARGET){
			ri_sig_t *s = &ri->sig[i];
			RI_FREAD_BODY(&l, 1, 1);
			if (l) {
				s->name = (char*)ri_kmalloc(ri->km, l + 1);
				RI_FREAD_BODY(s->name, 1, l);
				s->name[l] = 0;
			}
			RI_FREAD_BODY(&s->l_sig, 4, 1);
			s->offset = sum_len;
			sum_len += s->l_sig;
		}else {
			ri_idx_seq_t *s = &ri->seq[i];
			RI_FREAD_BODY(&l, 1, 1);
			if (l) {
				s->name = (char*)ri_kmalloc(ri->km, l + 1);
				RI_FREAD_BODY(s->name, 1, l);
				s->name[l] = 0;
			}
			RI_FREAD_BODY(&s->len, 4, 1);
			s->offset = sum_len;
			sum_len += s->len;
		}

		if(ri->flag & RI_I_STORE_SIG){
			RI_FREAD_BODY(&(ri->f_l_sig[i]), 4, 1);
			if (ri->f_l_sig[i] > 0) {
				RI_CHECK_REM((uint64_t)ri->f_l_sig[i], 4);
				ri->F[i] = (float*)ri_kmalloc(ri->km, (size_t)ri->f_l_sig[i] * sizeof(float));
				RI_FREAD_BODY(ri->F[i], 4, ri->f_l_sig[i]);
			} else { ri->F[i] = NULL; }
			RI_FREAD_BODY(&(ri->r_l_sig[i]), 4, 1);
			if (ri->r_l_sig[i] > 0) {
				RI_CHECK_REM((uint64_t)ri->r_l_sig[i], 4);
				ri->R[i] = (float*)ri_kmalloc(ri->km, (size_t)ri->r_l_sig[i] * sizeof(float));
				RI_FREAD_BODY(ri->R[i], 4, ri->r_l_sig[i]);
			} else { ri->R[i] = NULL; }
		}
	}
	
	for (i = 0; i < 1U<<ri->b; ++i) {
		ri_idx_bucket_t *b = &ri->B[i];
		uint32_t j, size = 0;
		khint_t k;
		idxhash_t *h;
		RI_FREAD_BODY(&b->n, 4, 1);
		if (b->n < 0) {
			fprintf(stderr, "[E::%s] corrupt negative bucket size in index file\n", __func__);
			ri_idx_destroy(ri);
			return 0;
		}
		if (b->n > 0) {
			RI_CHECK_REM((uint64_t)b->n, 8);
			b->p = (uint64_t*)malloc((size_t)b->n * 8);
			if (!b->p) { fprintf(stderr, "[E::%s] out of memory loading index bucket\n", __func__); ri_idx_destroy(ri); return 0; }
			RI_FREAD_BODY(b->p, 8, b->n);
		}
		RI_FREAD_BODY(&size, 4, 1);
		if (size == 0) continue;
		RI_CHECK_REM((uint64_t)size, 16);
		b->h = h = kh_init(idx);
		kh_resize(idx, h, size);
		for (j = 0; j < size; ++j) {
			uint64_t x[2];
			int absent;
			RI_FREAD_BODY(x, 8, 2);
			k = kh_put(idx, h, x[0], &absent);
			if (!absent) { fprintf(stderr, "[E::%s] corrupt hash table in index file\n", __func__); ri_idx_destroy(ri); return 0; }
			kh_val(h, k) = x[1];
		}
	}
	if (ri->flag & RI_I_STORE_EXT) {
		RI_FREAD_BODY(&ri->n_ref_ext, sizeof(uint64_t), 1);
		RI_CHECK_REM((uint64_t)ri->n_seq + 1, sizeof(uint64_t));
		ri->ref_ext_off = (uint64_t*)malloc(((size_t)ri->n_seq + 1) * sizeof(uint64_t));
		RI_FREAD_BODY(ri->ref_ext_off, sizeof(uint64_t), (size_t)ri->n_seq + 1);
		ri->m_ref_ext_seq = ri->n_seq + 1;
		if (ri->n_ref_ext > 0) {
			RI_CHECK_REM((uint64_t)ri->n_ref_ext, sizeof(ri_ref_ext_t));
			ri->ref_ext = (ri_ref_ext_t*)malloc((size_t)ri->n_ref_ext * sizeof(ri_ref_ext_t));
			RI_FREAD_BODY(ri->ref_ext, sizeof(ri_ref_ext_t), (size_t)ri->n_ref_ext);
			ri->m_ref_ext = ri->n_ref_ext;
		}
	}
#undef RI_FREAD_HDR
#undef RI_FREAD_BODY
#undef RI_FTELL64
#undef RI_CHECK_REM_HDR
#undef RI_CHECK_REM

	// if(ri->flag&RI_I_REV_QUERY){
	// 	for (i = 0; i < 1U<<ri->b; ++i) {
	// 		ri_idx_bucket_t *b = &ri->P[i];
	// 		uint32_t j, size;
	// 		khint_t k;
	// 		idx_revhash_t *h;
	// 		fread(&b->n, 4, 1, idx_file);
	// 		b->p = (uint64_t*)malloc(b->n * 8);
	// 		fread(b->p, 8, b->n, idx_file);
	// 		fread(&size, 4, 1, idx_file);
	// 		if (size == 0) continue;
	// 		b->h = h = kh_init(idx_rev);
	// 		kh_resize(idx_rev, h, size);
	// 		for (j = 0; j < size; ++j) {
	// 			uint64_t x[2];
	// 			int absent;
	// 			fread(x, 8, 2, idx_file);
	// 			k = kh_put(idx_rev, h, x[0], &absent);
	// 			assert(absent);
	// 			kh_val(h, k) = x[1];
	// 		}
	// 	}
	// }

	return ri;
}

ri_idx_reader_t* ri_idx_reader_open(const char *fn, const ri_idxopt_t *ipt, const char *fn_out)
{
	int64_t is_idx;
	ri_idx_reader_t *r;
	is_idx = ri_idx_is_idx(fn);
	if (is_idx < 0) return 0; // failed to open the index
	r = (ri_idx_reader_t*)calloc(1, sizeof(ri_idx_reader_t));
	r->is_idx = is_idx;
	if (ipt) r->opt = *ipt;
	else ri_idxopt_init(&r->opt);
	if (r->is_idx) {
		r->fp.idx = fopen(fn, "rb");
		r->idx_size = is_idx;
	} else if(r->opt.flag & RI_I_SIG_TARGET) {
		r->n_f = 0; r->cur_f = 0;
		ri_char_v fnames = {0,0,0};
		rh_kv_resize(char*, 0, fnames, 256);
		find_sfiles(fn, &fnames);
		r->sf =  fnames.a;
		if(!fnames.n || ((r->sfp = open_sig(r->sf[0], 1)) == 0)) return 0;
		if (r->sfp == 0) return 0;
		r->n_f = fnames.n;
		r->cur_f = 1;
	}
	else r->fp.seq = mm_bseq_open(fn);
	if (fn_out) r->fp_out = fopen(fn_out, "wb");
	return r;
}

void ri_idx_reader_close(ri_idx_reader_t* r){

	if (r->is_idx) fclose(r->fp.idx);
	else if (r->opt.flag & RI_I_SIG_TARGET) {
		if (r->sfp) ri_sig_close(r->sfp);
		if (r->sf) {
			for (int i = 0; i < r->n_f; ++i)
				if (r->sf[i]) free(r->sf[i]);
			free(r->sf);
		}
	}
	else if (r->fp.seq) mm_bseq_close(r->fp.seq);
	if (r->fp_out) fclose(r->fp_out);
	free(r);
}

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

// static void generate_kmers(ri_idx_t* ri) {
// 	short ext = 0;
// 	int32_t eL = ri->e + ext;
// 	const short span = eL + ri->k - 1;

// 	const uint64_t mask = (1ULL<<32)-1, mask_quant_bit = (1ULL<<ri->q)-1, maskQ = (1U << (2*ri->k))-1, mask_eventsL = (1ULL<<(ri->q*eL))-1, mask_events = (1ULL<<(ri->q*ri->e))-1, maskBucket = (1ULL<<ri->b) - 1;
	
// 	const uint32_t n_buckets = 1U<<ri->q;
// 	uint32_t f_tmpQuantSignal = 0, qmer = 0;
// 	uint64_t quantVal = 0, r_quantVal = 0;
// 	// int gen_count = 0;
	
// 	mm128_t kmerVal;
// 	float prev_val;
// 	int fail = 0;
//     for (uint64_t i = 0; i < (1UL<<2*span); i++) {
// 		qmer = (i >> (2 * (eL-1)))&maskQ;
// 		prev_val = ri->pore->pore_vals[qmer];
// 		f_tmpQuantSignal = dynamic_quantize(prev_val, ri->fine_min, ri->fine_max, ri->fine_range, n_buckets)&mask_quant_bit;
// 		quantVal = f_tmpQuantSignal&mask_eventsL;

// 		for (int j = 1; j < eL; j++) {
// 			qmer = (i >> (2 * (eL-1-j)))&maskQ;
// 			if((fabs(ri->pore->pore_vals[qmer] - prev_val) < ri->diff)) {fail = 1; break;};
// 			prev_val = ri->pore->pore_vals[qmer];

// 			f_tmpQuantSignal = dynamic_quantize(ri->pore->pore_vals[qmer], ri->fine_min, ri->fine_max, ri->fine_range, n_buckets)&mask_quant_bit;
// 			quantVal = (quantVal<<ri->q|f_tmpQuantSignal)&mask_eventsL;
//     	}

// 		if(fail == 0){
// 			//reverse complementing
// 			uint64_t x = i, y = 0;
// 			for (short j = 0; j < span - ext; j++) {
// 				y = (y<<2) | ((x&3)^3);
// 				x >>= 2;
// 			}

// 			r_quantVal = 0;

// 			qmer = (y >> (2 * (ri->e-1)))&maskQ;
// 			prev_val = ri->pore->pore_vals[qmer];
// 			f_tmpQuantSignal = dynamic_quantize(prev_val, ri->fine_min, ri->fine_max, ri->fine_range, n_buckets)&mask_quant_bit;
// 			r_quantVal = f_tmpQuantSignal&mask_events;
// 			for (int j = 1; j < ri->e; j++) {
// 				qmer = (y >> (2 * (ri->e-1-j)))&maskQ;
// 				if((fabs(ri->pore->pore_vals[qmer] - prev_val) < ri->diff)) {fail = 1; break;};
// 				prev_val = ri->pore->pore_vals[qmer];
// 				f_tmpQuantSignal = dynamic_quantize(ri->pore->pore_vals[qmer], ri->fine_min, ri->fine_max, ri->fine_range, n_buckets)&mask_quant_bit;
// 				r_quantVal = (r_quantVal<<ri->q|f_tmpQuantSignal)&mask_events;
// 			}

// 			if(fail == 0){
// 				kmerVal.x = quantVal;
// 				kmerVal.y = hash64(r_quantVal, mask);
// 				// fprintf(stderr, "qmer: %u, quantval: %lu, r_quantval: %lu, hash: %lu\n", i, kmerVal.x, r_quantVal, kmerVal.y);
// 				// kmerVal.y = quantVal;
// 				mm128_v *p = &ri->P[quantVal&maskBucket].a;
// 				rh_kv_push(mm128_t, 0, *p, kmerVal);
// 				// gen_count++;
// 			}
// 		}
// 		fail = 0;
//     }

// 	// fprintf(stderr, "Generated %d kmers\n", gen_count);
// 	// if(riv.a){ri_kfree(0, riv.a); riv.a = NULL; riv.n = riv.m = 0;}
// }

ri_idx_t* ri_idx_gen(mm_bseq_file_t* fp, ri_pore_t* pore, int diff, int b, int w, int e, int n, int q, int n_buckets, int k, float fine_min, float fine_max, float fine_range, float tv_lambda, float pers_delta, float pers_delta2, int hash_mode, int tc_quant, int rna_rep_max_p, int flag, int mini_batch_size, int n_threads, int io_n_threads, uint64_t batch_size)
{
	if(flag&RI_I_SIG_TARGET) return 0;

	pipeline_t pl;
	if (fp == 0 || mm_bseq_eof(fp) || !pore || !pore->pore_vals) return 0;
	memset(&pl, 0, sizeof(pipeline_t));
	pl.mini_batch_size = (uint64_t)mini_batch_size < batch_size? mini_batch_size : batch_size;
	pl.batch_size = batch_size;
	pl.fp = fp;
	pl.n_threads = n_threads;
	pl.ri = ri_idx_init(diff, b, w, e, n, q, n_buckets, k, fine_min, fine_max, fine_range, flag);
	pl.ri->tv_lambda = tv_lambda;
	pl.ri->pers_delta = pers_delta;
	pl.ri->pers_delta2 = pers_delta2;
	pl.ri->hash_mode = hash_mode;
	pl.ri->tc_quant = tc_quant;
	pl.ri->rna_rep_max_p = rna_rep_max_p;
	if (flag & RI_I_PERSISTENCE) pl.ri->flag |= RI_I_REFSTAT;
	
	pl.ri->pore = (ri_pore_t*)ri_kmalloc(pl.ri->km, sizeof(ri_pore_t));
	memcpy(pl.ri->pore, pore, sizeof(ri_pore_t));
	pl.ri->pore->pore_vals = (float*)ri_kmalloc(pl.ri->km, pore->n_pore_vals * sizeof(float));
	memcpy(pl.ri->pore->pore_vals, pore->pore_vals, pore->n_pore_vals * sizeof(float));
	pl.ri->pore->pore_inds = (ri_porei_t*)ri_kmalloc(pl.ri->km, pore->n_pore_vals * sizeof(ri_porei_t));
	memcpy(pl.ri->pore->pore_inds, pore->pore_inds, pore->n_pore_vals * sizeof(ri_porei_t));

	// if(pl.ri->flag&RI_I_REV_QUERY) generate_kmers(pl.ri);

	kt_pipeline(n_threads < 3? n_threads : 3, worker_pipeline, &pl, 3);
	if (pl.ri->ref_bp_cnt > 0) pl.ri->ref_ext_per_bp = (float)((double)pl.ri->ref_ext_cnt / (double)pl.ri->ref_bp_cnt);
	if (pl.ri->rep_bp_total > 0) {
		fprintf(stderr, "[M::ri_idx_gen] RNA tandem-repeat mask: %llu / %llu bases (%.3f%%)\n",
		        (unsigned long long)pl.ri->rep_bp_masked, (unsigned long long)pl.ri->rep_bp_total,
		        100.0 * (double)pl.ri->rep_bp_masked / (double)pl.ri->rep_bp_total);
	}
	ri_idx_post(pl.ri, n_threads);

	return pl.ri;
}

ri_idx_t* ri_idx_siggen(ri_sig_file_t** fp, char **f, int *cur_f, int n_f, ri_pore_t* pore, int diff, int b, int w, int e, int n, int q, int n_buckets, int k, float fine_min, float fine_max, float fine_range, uint32_t window_length1, uint32_t window_length2, float threshold1, float threshold2, float peak_height, float tv_lambda, float pers_delta, float pers_delta2, float sample_per_base, int hash_mode, int tc_quant, int norm_mode, float tv_speed_scale, float tv_pivot, float speed_inv, float rna_min_spb, float rna_spb_max, int flag, int mini_batch_size, int n_threads, int io_n_threads, uint64_t batch_size)
{
	if(!(flag&RI_I_SIG_TARGET)) return 0;

	pipeline_t pl;
	if (fp == 0 || *fp == 0 || n_f <= 0 || *cur_f > n_f || (*cur_f == n_f && (*fp)->cur_read >= (*fp)->num_read) || ((!pore || !pore->pore_vals) && !(flag&RI_I_OUT_QUANTIZE))) return 0;
	memset(&pl, 0, sizeof(pipeline_t));
	pl.mini_batch_size = (uint64_t)mini_batch_size < batch_size? mini_batch_size : batch_size;
	pl.batch_size = batch_size;
	pl.sfp = *fp;
	pl.sf = f;
	pl.n_f = n_f;
	pl.cur_f = *cur_f;
	pl.n_threads = n_threads;
	pl.norm_mode = norm_mode;
	pl.tv_speed_scale = tv_speed_scale;
	pl.tv_pivot = tv_pivot;
	pl.speed_inv = speed_inv;
	pl.rna_min_spb = rna_min_spb;
	pl.rna_spb_max = rna_spb_max;
	pl.ri = ri_idx_init(diff, b, w, e, n, q, n_buckets, k, fine_min, fine_max, fine_range, flag);

	if(!(pl.ri->flag&RI_I_OUT_QUANTIZE)){
		pl.ri->pore = (ri_pore_t*)ri_kmalloc(pl.ri->km, sizeof(ri_pore_t));
		memcpy(pl.ri->pore, pore, sizeof(ri_pore_t));
		pl.ri->pore->pore_vals = (float*)ri_kmalloc(pl.ri->km, pore->n_pore_vals * sizeof(float));
		memcpy(pl.ri->pore->pore_vals, pore->pore_vals, pore->n_pore_vals * sizeof(float));
		pl.ri->pore->pore_inds = (ri_porei_t*)ri_kmalloc(pl.ri->km, pore->n_pore_vals * sizeof(ri_porei_t));
		memcpy(pl.ri->pore->pore_inds, pore->pore_inds, pore->n_pore_vals * sizeof(ri_porei_t));
	}

	pl.ri->window_length1 = window_length1;
	pl.ri->window_length2 = window_length2;
	pl.ri->threshold1 = threshold1;
	pl.ri->threshold2 = threshold2;
	pl.ri->peak_height = peak_height;
	pl.ri->tv_lambda = tv_lambda;
	pl.ri->pers_delta = pers_delta;
	pl.ri->pers_delta2 = pers_delta2;
	pl.ri->sample_per_base = sample_per_base;
	pl.ri->hash_mode = hash_mode;
	pl.ri->tc_quant = tc_quant;
	if (flag & RI_I_PERSISTENCE) {
		pl.ri->flag |= RI_I_REFSTAT;
		pl.ri->ref_ext_per_bp = 0.48f;
	}

	int n_steps = (pl.ri->flag&RI_I_OUT_QUANTIZE)?2:3;
	kt_pipeline(n_threads < n_steps? n_threads : n_steps, worker_sig_pipeline, &pl, n_steps);

	if (pl.sig_lens) {
		uint64_t off = 0;
		for (uint32_t i = 0; i < pl.ri->n_seq; ++i) {
			if (i < pl.sig_lens_cap && pl.sig_lens[i] > 0)
				pl.ri->sig[i].l_sig = pl.sig_lens[i];
			pl.ri->sig[i].offset = off;
			off += pl.ri->sig[i].l_sig;
		}
		free(pl.sig_lens);
		pl.sig_lens = NULL;
	}

	*fp = pl.sfp;
	*cur_f = pl.cur_f;

	if(pl.ri->flag&RI_I_OUT_QUANTIZE) {ri_idx_destroy(pl.ri); pl.ri = 0;}
	else ri_idx_post(pl.ri, n_threads);

	return pl.ri;
}

ri_idx_t* ri_idx_reader_read(ri_idx_reader_t* r, ri_pore_t* pore, int n_threads, int io_n_threads){

	ri_idx_t *ri = 0;
	if (r->is_idx) {
		if (feof(r->fp.idx) || ftell(r->fp.idx) >= r->idx_size) return 0;
		ri = ri_idx_load(r->fp.idx);
		if (!ri) r->load_err = 1;
	} else if(r->opt.flag&RI_I_SIG_TARGET) {
		ri = ri_idx_siggen(&(r->sfp), r->sf, &r->cur_f, r->n_f, pore, r->opt.diff, r->opt.b, r->opt.w, r->opt.e, r->opt.n, r->opt.q, r->opt.n_buckets, r->opt.k, r->opt.fine_min, r->opt.fine_max, r->opt.fine_range, r->opt.window_length1, r->opt.window_length2, r->opt.threshold1, r->opt.threshold2, r->opt.peak_height, r->opt.tv_lambda, r->opt.pers_delta, r->opt.pers_delta2, r->opt.sample_per_base, r->opt.hash_mode, r->opt.tc_quant, r->opt.norm_mode, r->opt.tv_speed_scale, r->opt.tv_pivot, r->opt.speed_inv, r->opt.rna_min_spb, r->opt.rna_spb_max, r->opt.flag, r->opt.mini_batch_size, n_threads, io_n_threads, r->opt.batch_size);
	} else{
		ri = ri_idx_gen(r->fp.seq, pore, r->opt.diff, r->opt.b, r->opt.w, r->opt.e, r->opt.n, r->opt.q, r->opt.n_buckets, r->opt.k, r->opt.fine_min, r->opt.fine_max, r->opt.fine_range, r->opt.tv_lambda, r->opt.pers_delta, r->opt.pers_delta2, r->opt.hash_mode, r->opt.tc_quant, r->opt.rna_rep_max_p, r->opt.flag, r->opt.mini_batch_size, n_threads, io_n_threads, r->opt.batch_size);
	}

	if (ri) {
		if (r->fp_out) ri_idx_dump(r->fp_out, ri);
		ri->index = r->n_parts++;
	}

	return ri;
}

int ri_idx_reader_eof(const ri_idx_reader_t* r){
	return r->is_idx? (feof(r->fp.idx) || ftell(r->fp.idx) == r->idx_size) : mm_bseq_eof(r->fp.seq);
}

int64_t ri_idx_is_idx(const char* fn){

	int fd, is_idx = 0;
	int64_t ret, off_end;
	char magic[RI_IDX_MAGIC_V25_BYTE];

	if (strcmp(fn, "-") == 0) return 0; // read from pipe; not an index
	fd = open(fn, O_RDONLY);
	if (fd < 0) return -1; // error
#ifdef WIN32
	if ((off_end = _lseeki64(fd, 0, SEEK_END)) >= RI_IDX_MAGIC_BYTE) {
		_lseeki64(fd, 0, SEEK_SET);
#else
	if ((off_end = lseek(fd, 0, SEEK_END)) >= RI_IDX_MAGIC_BYTE) {
		lseek(fd, 0, SEEK_SET);
#endif // WIN32
		ret = read(fd, magic, RI_IDX_MAGIC_V25_BYTE);
		if ((ret == RI_IDX_MAGIC_V25_BYTE && strncmp(magic, RI_IDX_MAGIC_V25, RI_IDX_MAGIC_V25_BYTE) == 0) ||
		    (ret >= RI_IDX_MAGIC_BYTE && strncmp(magic, RI_IDX_MAGIC, RI_IDX_MAGIC_BYTE) == 0))
			is_idx = 1;
	}
	close(fd);
	return is_idx? off_end : 0;
}

int32_t ri_idx_cal_max_occ(const ri_idx_t *ri, float f)
{
	int i;
	size_t n = 0;
	uint32_t thres;
	khint_t *a, k;
	if (f <= 0.) return INT32_MAX;
	for (i = 0; i < 1<<ri->b; ++i)
		if (ri->B[i].h) n += kh_size((idxhash_t*)ri->B[i].h);
	if (n == 0) return INT32_MAX;
	a = (uint32_t*)malloc(n * 4);
	for (i = n = 0; i < 1<<ri->b; ++i) {
		idxhash_t *h = (idxhash_t*)ri->B[i].h;
		if (h == 0) continue;
		for (k = 0; k < kh_end(h); ++k) {
			if (!kh_exist(h, k)) continue;
			a[n++] = kh_key(h, k)&1? 1 : (uint32_t)kh_val(h, k);
		}
	}
	thres = ks_ksmall_uint32_t(n, a, (uint32_t)((1. - f) * n)) + 1;
	free(a);
	return thres;
}

void ri_mapopt_update(ri_mapopt_t *opt, const ri_idx_t *ri)
{
	if (opt->mid_occ <= 0) {
		opt->mid_occ = ri_idx_cal_max_occ(ri, opt->mid_occ_frac);
		if (opt->mid_occ < opt->min_mid_occ)
			opt->mid_occ = opt->min_mid_occ;
		if (opt->max_mid_occ > opt->min_mid_occ && opt->mid_occ > opt->max_mid_occ)
			opt->mid_occ = opt->max_mid_occ;

		fprintf(stderr, "[M::%s::%.6f] mid_occ = %d, min_mid_occ = %d, max_mid_occ = %d\n", __func__,
				opt->mid_occ_frac, opt->mid_occ, opt->min_mid_occ, opt->max_mid_occ);
	}
	if (opt->bw_long < opt->bw) opt->bw_long = opt->bw;
}