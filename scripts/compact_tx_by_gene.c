/* Pure ANSI C99 transcriptome compactor v3 for RawHash2 Direct RNA Stage 5:
 *  - Priority primary transcript selection (MANE_Select > Ensembl_canonical > appris_principal_1 > longest)
 *  - Within-gene novel k-mer fragment extraction with restored coordinates (>TID_f<i>_<a>..<b>|GID|GNAME)
 *    and minimum fragment length (--min-frag, default 60 nt)
 *  - Optional cross-gene mutual equivalence classes (--eq-classes): merges exact/near-identical
 *    cross-gene records (>=98% mutual K-mer identity) into >TID|EC:G1,G2,...|N1,N2,...
 *  - Optional length-stratified reversed-sequence decoys (--decoy-frac, --decoy-seed):
 *    reverses 5'->3' to 3'->5' (NOT reverse-complement!) for proteomics-style target-decoy FDR.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef struct {
    char *header;
    char *tid;
    char *gene;
    char *gname;
    char *seq;
    int len;
    int prio; /* 3=MANE_Select, 2=Ensembl_canonical, 1=appris_principal_1, 0=other */
} tx_t;

typedef struct {
    char *tid;
    char *gene;
    char *gname;
    char *seq;
    int len;
    int is_primary;
    uint64_t seq_hash;
    uint64_t min_kmer; /* representative minhash for fast near-duplicate candidate bucketing */
    int merged_into;   /* -1 if representative, else index of representative */
} rec_t;

static int cmp_tx(const void *a, const void *b) {
    const tx_t *x = (const tx_t*)a, *y = (const tx_t*)b;
    int c = strcmp(x->gene, y->gene);
    if (c != 0) return c;
    if (x->prio != y->prio) return (y->prio > x->prio) ? 1 : -1;
    if (x->len != y->len) return (y->len > x->len) ? 1 : -1;
    return strcmp(x->header, y->header);
}

typedef struct { char *k; int v; } pmap_ent_t;
static int cmp_pmap(const void *a, const void *b) {
    return strcmp(((const pmap_ent_t*)a)->k, ((const pmap_ent_t*)b)->k);
}
static int lookup_prio(const pmap_ent_t *pm, size_t n, const char *tid) {
    if (!pm || n == 0) return 0;
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        int c = strcmp(pm[mid].k, tid);
        if (c == 0) return pm[mid].v;
        if (c < 0) lo = mid + 1; else hi = mid;
    }
    return 0;
}

static inline int base2bit(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': case 'U': case 'u': return 3;
        default: return -1;
    }
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static uint64_t hash_seq_upper(const char *s, int len) {
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < len; ++i) {
        unsigned char c = (unsigned char)s[i];
        if (c >= 'a' && c <= 'z') c = (unsigned char)(c - 32);
        if (c == 'U') c = 'T';
        h ^= (uint64_t)c;
        h *= 1099511628211ULL;
    }
    return h;
}

typedef struct {
    uint64_t *keys;
    uint32_t *gen;
    uint32_t cur_gen;
    size_t cap, cnt;
} kset_t;

static void kset_init(kset_t *s, size_t cap) {
    s->cap = cap; s->cnt = 0; s->cur_gen = 1;
    s->keys = (uint64_t*)malloc(cap * sizeof(uint64_t));
    s->gen  = (uint32_t*)calloc(cap, sizeof(uint32_t));
}
static void kset_destroy(kset_t *s) {
    free(s->keys); free(s->gen);
}
static void kset_clear(kset_t *s) {
    s->cnt = 0;
    if (++s->cur_gen == 0) { memset(s->gen, 0, s->cap * sizeof(uint32_t)); s->cur_gen = 1; }
}
static void kset_grow(kset_t *s) {
    size_t ncap = s->cap * 2, mask = ncap - 1;
    uint64_t *nk = (uint64_t*)malloc(ncap * sizeof(uint64_t));
    uint32_t *ng = (uint32_t*)calloc(ncap, sizeof(uint32_t));
    for (size_t i = 0; i < s->cap; ++i) {
        if (s->gen[i] == s->cur_gen) {
            size_t h = (size_t)mix64(s->keys[i]) & mask;
            while (ng[h] == 1) h = (h + 1) & mask;
            nk[h] = s->keys[i]; ng[h] = 1;
        }
    }
    free(s->keys); free(s->gen); s->keys = nk; s->gen = ng; s->cap = ncap; s->cur_gen = 1;
}
static inline int kset_has(const kset_t *s, uint64_t k) {
    size_t mask = s->cap - 1, h = (size_t)mix64(k) & mask;
    while (s->gen[h] == s->cur_gen) { if (s->keys[h] == k) return 1; h = (h + 1) & mask; }
    return 0;
}
static inline void kset_add(kset_t *s, uint64_t k) {
    if (s->cnt * 2 >= s->cap) kset_grow(s);
    size_t mask = s->cap - 1, h = (size_t)mix64(k) & mask;
    while (s->gen[h] == s->cur_gen) { if (s->keys[h] == k) return; h = (h + 1) & mask; }
    s->keys[h] = k; s->gen[h] = s->cur_gen; s->cnt++;
}
static void add_kmers(kset_t *s, const char *seq, int a, int b, int K) {
    uint64_t mask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1ULL);
    uint64_t kmer = 0; int valid = 0;
    for (int i = a; i < b; ++i) {
        int b2 = base2bit(seq[i]);
        if (b2 < 0) { valid = 0; kmer = 0; continue; }
        kmer = ((kmer << 2) | (uint64_t)b2) & mask;
        if (++valid >= K) kset_add(s, kmer);
    }
}

static uint64_t compute_minhash(const char *seq, int len, int K) {
    uint64_t mask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1ULL);
    uint64_t kmer = 0, best = ~0ULL; int valid = 0;
    for (int i = 0; i < len; ++i) {
        int b2 = base2bit(seq[i]);
        if (b2 < 0) { valid = 0; kmer = 0; continue; }
        kmer = ((kmer << 2) | (uint64_t)b2) & mask;
        if (++valid >= K) {
            uint64_t h = mix64(kmer);
            if (h < best) best = h;
        }
    }
    return best;
}

/* Compute mutual K-mer overlap fraction between two sequences (min(A in B, B in A)) */
static double mutual_kmer_frac(kset_t *ks, const char *s1, int l1, const char *s2, int l2, int K) {
    if (l1 < K || l2 < K) return 0.0;
    kset_clear(ks);
    add_kmers(ks, s1, 0, l1, K);
    if (ks->cnt == 0) return 0.0;
    uint64_t mask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1ULL);
    uint64_t kmer = 0; int valid = 0;
    size_t tot2 = 0, hit2 = 0;
    for (int i = 0; i < l2; ++i) {
        int b2 = base2bit(s2[i]);
        if (b2 < 0) { valid = 0; kmer = 0; continue; }
        kmer = ((kmer << 2) | (uint64_t)b2) & mask;
        if (++valid >= K) {
            tot2++;
            if (kset_has(ks, kmer)) hit2++;
        }
    }
    if (tot2 == 0) return 0.0;
    double f2_in_1 = (double)hit2 / (double)tot2;
    if (f2_in_1 < 0.98) return f2_in_1;

    kset_clear(ks);
    add_kmers(ks, s2, 0, l2, K);
    kmer = 0; valid = 0;
    size_t tot1 = 0, hit1 = 0;
    for (int i = 0; i < l1; ++i) {
        int b2 = base2bit(s1[i]);
        if (b2 < 0) { valid = 0; kmer = 0; continue; }
        kmer = ((kmer << 2) | (uint64_t)b2) & mask;
        if (++valid >= K) {
            tot1++;
            if (kset_has(ks, kmer)) hit1++;
        }
    }
    if (tot1 == 0) return 0.0;
    double f1_in_2 = (double)hit1 / (double)tot1;
    return (f1_in_2 < f2_in_1) ? f1_in_2 : f2_in_1;
}

typedef struct {
    tx_t *txs;
    size_t n_tx;
    size_t cap_tx;
    const pmap_ent_t *pm;
    size_t pm_n;
} tx_vec_t;

static void flush_cur_tx(tx_vec_t *v, char **cur_hdr_p, const char *seq_buf, size_t s_len) {
    char *cur_hdr = *cur_hdr_p;
    if (!cur_hdr) return;
    if (v->n_tx == v->cap_tx) {
        v->cap_tx = v->cap_tx ? v->cap_tx * 2 : 300000;
        v->txs = (tx_t*)realloc(v->txs, v->cap_tx * sizeof(tx_t));
    }
    char *p1 = strchr(cur_hdr, '|');
    char *tid, *g, *gn;
    if (p1) {
        size_t tl = (size_t)(p1 - cur_hdr);
        tid = (char*)malloc(tl + 1); memcpy(tid, cur_hdr, tl); tid[tl] = 0;
        char *p2 = strchr(p1 + 1, '|');
        if (p2) {
            size_t gl = (size_t)(p2 - (p1 + 1));
            g = (char*)malloc(gl + 1); memcpy(g, p1 + 1, gl); g[gl] = 0;
            char *p3 = strchr(p2 + 1, '|');
            size_t gnl = p3 ? (size_t)(p3 - (p2 + 1)) : strlen(p2 + 1);
            gn = (char*)malloc(gnl + 1); memcpy(gn, p2 + 1, gnl); gn[gnl] = 0;
        } else {
            g = strdup(p1 + 1);
            gn = strdup(p1 + 1);
        }
    } else {
        tid = strdup(cur_hdr); g = strdup(cur_hdr); gn = strdup(cur_hdr);
    }
    tx_t *t = &v->txs[v->n_tx++];
    t->header = cur_hdr; t->tid = tid; t->gene = g; t->gname = gn;
    t->seq = (char*)malloc(s_len + 1);
    memcpy(t->seq, seq_buf, s_len); t->seq[s_len] = 0;
    t->len = (int)s_len;
    t->prio = lookup_prio(v->pm, v->pm_n, tid);
    *cur_hdr_p = NULL;
}

typedef struct {
    rec_t *recs;
    size_t n, cap;
} rec_vec_t;

static void push_rec(rec_vec_t *rv, const char *tid, const char *gene, const char *gname,
                     const char *seq, int len, int is_primary, int K) {
    if (rv->n == rv->cap) {
        rv->cap = rv->cap ? rv->cap * 2 : 131072;
        rv->recs = (rec_t*)realloc(rv->recs, rv->cap * sizeof(rec_t));
    }
    rec_t *r = &rv->recs[rv->n++];
    r->tid = strdup(tid);
    r->gene = strdup(gene);
    r->gname = strdup(gname);
    r->seq = (char*)malloc((size_t)len + 1);
    memcpy(r->seq, seq, (size_t)len);
    r->seq[len] = 0;
    r->len = len;
    r->is_primary = is_primary;
    r->seq_hash = hash_seq_upper(seq, len);
    r->min_kmer = compute_minhash(seq, len, K);
    r->merged_into = -1;
}

typedef struct { uint64_t key; size_t idx; } key_idx_t;
static int cmp_key_idx(const void *a, const void *b) {
    const key_idx_t *x = (const key_idx_t*)a, *y = (const key_idx_t*)b;
    if (x->key != y->key) return (x->key < y->key) ? -1 : 1;
    return (x->idx < y->idx) ? -1 : (x->idx > y->idx ? 1 : 0);
}
static int cmp_str_ptr(const void *a, const void *b) {
    return strcmp(*(const char* const*)a, *(const char* const*)b);
}
typedef struct { int len; size_t idx; } len_idx_t;
static int cmp_len_idx(const void *a, const void *b) {
    const len_idx_t *x = (const len_idx_t*)a, *y = (const len_idx_t*)b;
    if (x->len != y->len) return (x->len < y->len) ? -1 : 1;
    return (x->idx < y->idx) ? -1 : (x->idx > y->idx ? 1 : 0);
}

static int str_in_list(char **arr, int n, const char *s) {
    for (int i = 0; i < n; ++i) if (strcmp(arr[i], s) == 0) return 1;
    return 0;
}

static void append_gene_to_ec(rec_t *rep, const char *gene, const char *gname) {
    /* Parse existing gene list (strip EC: prefix if present), add new gene if absent, keep sorted */
    const char *cur = (strncmp(rep->gene, "EC:", 3) == 0) ? (rep->gene + 3) : rep->gene;
    char *copy = strdup(cur);
    char *glist[64]; int ng = 0;
    char *tok = strtok(copy, ",");
    while (tok && ng < 63) { glist[ng++] = strdup(tok); tok = strtok(NULL, ","); }
    free(copy);
    if (!str_in_list(glist, ng, gene) && ng < 63) glist[ng++] = strdup(gene);
    qsort(glist, (size_t)ng, sizeof(char*), cmp_str_ptr);
    size_t tot = 4;
    for (int i = 0; i < ng; ++i) tot += strlen(glist[i]) + 1;
    char *ngene = (char*)malloc(tot);
    strcpy(ngene, "EC:");
    for (int i = 0; i < ng; ++i) {
        if (i > 0) strcat(ngene, ",");
        strcat(ngene, glist[i]);
        free(glist[i]);
    }
    free(rep->gene); rep->gene = ngene;

    /* Also merge gnames (unique, sorted) */
    char *ncopy = strdup(rep->gname);
    char *nlist[64]; int nn = 0;
    tok = strtok(ncopy, ",");
    while (tok && nn < 63) { nlist[nn++] = strdup(tok); tok = strtok(NULL, ","); }
    free(ncopy);
    if (!str_in_list(nlist, nn, gname) && nn < 63) nlist[nn++] = strdup(gname);
    qsort(nlist, (size_t)nn, sizeof(char*), cmp_str_ptr);
    size_t ntot = 4;
    for (int i = 0; i < nn; ++i) ntot += strlen(nlist[i]) + 1;
    char *ngn = (char*)malloc(ntot); ngn[0] = 0;
    for (int i = 0; i < nn; ++i) {
        if (i > 0) strcat(ngn, ",");
        strcat(ngn, nlist[i]);
        free(nlist[i]);
    }
    free(rep->gname); rep->gname = ngn;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <in.fa> <out.fa> <flank_nt> [--k 25] [--min-frag 60] [--prio file.tsv] [--eq-classes] [--decoy-frac 0.10] [--decoy-seed 42]\n", argv[0]);
        return 1;
    }
    const char *in_fn = argv[1], *out_fn = argv[2];
    int flank = atoi(argv[3]);
    int K = 25, min_frag = 60, do_eq = 0;
    const char *prio_fn = NULL;
    double decoy_frac = 0.0;
    uint64_t decoy_seed = 42ULL;

    for (int i = 4; i < argc; ++i) {
        if (strcmp(argv[i], "--k") == 0 && i + 1 < argc) K = atoi(argv[++i]);
        else if (strcmp(argv[i], "--min-frag") == 0 && i + 1 < argc) min_frag = atoi(argv[++i]);
        else if (strcmp(argv[i], "--prio") == 0 && i + 1 < argc) prio_fn = argv[++i];
        else if (strcmp(argv[i], "--eq-classes") == 0) do_eq = 1;
        else if (strcmp(argv[i], "--decoy-frac") == 0 && i + 1 < argc) decoy_frac = atof(argv[++i]);
        else if (strcmp(argv[i], "--decoy-seed") == 0 && i + 1 < argc) decoy_seed = (uint64_t)strtoull(argv[++i], NULL, 10);
        else { fprintf(stderr, "[ERROR] unknown option: %s\n", argv[i]); return 1; }
    }

    pmap_ent_t *pm = NULL; size_t pm_n = 0, pm_cap = 0;
    if (prio_fn) {
        FILE *pf = fopen(prio_fn, "r");
        if (!pf) { perror("fopen prio"); return 1; }
        char buf[256];
        while (fgets(buf, sizeof(buf), pf)) {
            char *tab = strchr(buf, '\t');
            if (!tab) continue;
            *tab = 0;
            int pv = atoi(tab + 1);
            if (pm_n == pm_cap) { pm_cap = pm_cap ? pm_cap * 2 : 131072; pm = (pmap_ent_t*)realloc(pm, pm_cap * sizeof(pmap_ent_t)); }
            pm[pm_n].k = strdup(buf); pm[pm_n].v = pv; pm_n++;
        }
        fclose(pf);
        qsort(pm, pm_n, sizeof(pmap_ent_t), cmp_pmap);
        fprintf(stderr, "[compact_v3] loaded %zu priority transcripts from %s\n", pm_n, prio_fn);
    }

    FILE *fp = fopen(in_fn, "r");
    if (!fp) { perror("fopen in"); return 1; }
    tx_vec_t tv = { NULL, 0, 0, pm, pm_n };
    char *line = NULL; size_t lcap = 0; ssize_t llen;
    char *seq_buf = (char*)malloc(1 << 20); size_t s_cap = 1 << 20, s_len = 0;
    char *cur_hdr = NULL;

    while ((llen = getline(&line, &lcap, fp)) > 0) {
        while (llen > 0 && (line[llen-1] == '\n' || line[llen-1] == '\r')) line[--llen] = 0;
        if (llen == 0) continue;
        if (line[0] == '>') { flush_cur_tx(&tv, &cur_hdr, seq_buf, s_len); cur_hdr = strdup(line + 1); s_len = 0; }
        else {
            if (s_len + (size_t)llen + 1 > s_cap) { while (s_len + (size_t)llen + 1 > s_cap) s_cap *= 2; seq_buf = (char*)realloc(seq_buf, s_cap); }
            memcpy(seq_buf + s_len, line, (size_t)llen); s_len += (size_t)llen;
        }
    }
    flush_cur_tx(&tv, &cur_hdr, seq_buf, s_len);
    fclose(fp); free(line); free(seq_buf);

    qsort(tv.txs, tv.n_tx, sizeof(tx_t), cmp_tx);

    rec_vec_t rv = { NULL, 0, 0 };
    kset_t seen; kset_init(&seen, 1 << 16);
    uint64_t tot_in_bp = 0, n_genes = 0, n_mane = 0, n_canon = 0, n_short_skip = 0;
    uint64_t mask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1ULL);

    size_t gi = 0;
    while (gi < tv.n_tx) {
        size_t gj = gi + 1;
        while (gj < tv.n_tx && strcmp(tv.txs[gj].gene, tv.txs[gi].gene) == 0) gj++;
        n_genes++;
        kset_clear(&seen);
        tx_t *t0 = &tv.txs[gi];
        if (t0->prio == 3) n_mane++; else if (t0->prio == 2) n_canon++;
        tot_in_bp += (uint64_t)t0->len;
        push_rec(&rv, t0->tid, t0->gene, t0->gname, t0->seq, t0->len, 1, K);
        add_kmers(&seen, t0->seq, 0, t0->len, K);

        for (size_t ti = gi + 1; ti < gj; ++ti) {
            tx_t *t = &tv.txs[ti];
            tot_in_bp += (uint64_t)t->len;
            if (t->len < K || t->len < min_frag) { n_short_skip++; continue; }
            int iv_cap = 64, n_iv = 0;
            int *iv_s = (int*)malloc((size_t)iv_cap * sizeof(int));
            int *iv_e = (int*)malloc((size_t)iv_cap * sizeof(int));
            uint64_t kmer = 0; int valid = 0;
            for (int p = 0; p < t->len; ++p) {
                int b2 = base2bit(t->seq[p]);
                if (b2 < 0) { valid = 0; kmer = 0; continue; }
                kmer = ((kmer << 2) | (uint64_t)b2) & mask;
                if (++valid >= K) {
                    if (!kset_has(&seen, kmer)) {
                        int a = p - K + 1 - flank; if (a < 0) a = 0;
                        int b = p + 1 + flank;     if (b > t->len) b = t->len;
                        if (b - a < min_frag) {
                            int need = min_frag - (b - a);
                            a -= need / 2; b += need - need / 2;
                            if (a < 0) { b -= a; a = 0; }
                            if (b > t->len) { a -= (b - t->len); b = t->len; if (a < 0) a = 0; }
                        }
                        if (n_iv > 0 && a <= iv_e[n_iv - 1]) {
                            if (b > iv_e[n_iv - 1]) iv_e[n_iv - 1] = b;
                        } else {
                            if (n_iv == iv_cap) {
                                iv_cap *= 2;
                                iv_s = (int*)realloc(iv_s, (size_t)iv_cap * sizeof(int));
                                iv_e = (int*)realloc(iv_e, (size_t)iv_cap * sizeof(int));
                            }
                            iv_s[n_iv] = a; iv_e[n_iv] = b; n_iv++;
                        }
                    }
                }
            }
            for (int fi = 0; fi < n_iv; ++fi) {
                int a = iv_s[fi], b = iv_e[fi], fl = b - a;
                if (fl < min_frag) { n_short_skip++; continue; }
                char ftid[512];
                snprintf(ftid, sizeof(ftid), "%s_f%d_%d..%d", t->tid, fi, a, b);
                push_rec(&rv, ftid, t->gene, t->gname, t->seq + a, fl, 0, K);
                add_kmers(&seen, t->seq, a, b, K);
            }
            free(iv_s); free(iv_e);
        }
        gi = gj;
    }

    /* Optional index-time cross-gene mutual equivalence classes (>=98% mutual K-mer overlap) */
    uint64_t n_eq_merged = 0, n_eq_classes = 0;
    if (do_eq && rv.n > 1) {
        key_idx_t *ki = (key_idx_t*)malloc(rv.n * sizeof(key_idx_t));
        for (size_t i = 0; i < rv.n; ++i) { ki[i].key = rv.recs[i].min_kmer; ki[i].idx = i; }
        qsort(ki, rv.n, sizeof(key_idx_t), cmp_key_idx);
        size_t p = 0;
        while (p < rv.n) {
            size_t q = p + 1;
            while (q < rv.n && ki[q].key == ki[p].key) q++;
            if (q - p > 1 && ki[p].key != ~0ULL && q - p <= 128) {
                for (size_t a = p; a < q; ++a) {
                    size_t ia = ki[a].idx;
                    if (rv.recs[ia].merged_into >= 0) continue;
                    for (size_t b = a + 1; b < q; ++b) {
                        size_t ib = ki[b].idx;
                        if (rv.recs[ib].merged_into >= 0) continue;
                        if (strcmp(rv.recs[ia].gene, rv.recs[ib].gene) == 0) continue;
                        int la = rv.recs[ia].len, lb = rv.recs[ib].len;
                        int mn = (la < lb) ? la : lb, mx = (la > lb) ? la : lb;
                        if ((double)mn / (double)mx < 0.95) continue;
                        int same = 0;
                        if (la == lb && rv.recs[ia].seq_hash == rv.recs[ib].seq_hash &&
                            strcmp(rv.recs[ia].seq, rv.recs[ib].seq) == 0) {
                            same = 1;
                        } else if (mutual_kmer_frac(&seen, rv.recs[ia].seq, la, rv.recs[ib].seq, lb, K) >= 0.98) {
                            same = 1;
                        }
                        if (same) {
                            int was_ec = (strncmp(rv.recs[ia].gene, "EC:", 3) == 0);
                            append_gene_to_ec(&rv.recs[ia], rv.recs[ib].gene, rv.recs[ib].gname);
                            if (!was_ec) n_eq_classes++;
                            rv.recs[ib].merged_into = (int)ia;
                            n_eq_merged++;
                        }
                    }
                }
            }
            p = q;
        }
        free(ki);
    }

    FILE *out = fopen(out_fn, "w");
    if (!out) { perror("fopen out"); return 1; }
    uint64_t tot_out_bp = 0, n_out_rec = 0;
    size_t n_prim_alive = 0;
    len_idx_t *prim_idx = (len_idx_t*)malloc(rv.n * sizeof(len_idx_t));
    for (size_t i = 0; i < rv.n; ++i) {
        if (rv.recs[i].merged_into >= 0) continue;
        fprintf(out, ">%s|%s|%s\n%s\n", rv.recs[i].tid, rv.recs[i].gene, rv.recs[i].gname, rv.recs[i].seq);
        tot_out_bp += (uint64_t)rv.recs[i].len;
        n_out_rec++;
        if (rv.recs[i].len >= min_frag) {
            prim_idx[n_prim_alive].len = rv.recs[i].len;
            prim_idx[n_prim_alive].idx = i;
            n_prim_alive++;
        }
    }

    /* Optional length-stratified reversed-sequence decoys (5'->3' reversed, NOT revcomp!) */
    uint64_t n_decoys = 0, decoy_bp = 0;
    if (decoy_frac > 0.0 && n_prim_alive > 0) {
        qsort(prim_idx, n_prim_alive, sizeof(len_idx_t), cmp_len_idx);
        double step = 1.0 / decoy_frac;
        /* deterministic seeded phase in [0, step) */
        double phase = (double)(mix64(decoy_seed) % 1000000ULL) / 1000000.0 * step;
        char *rbuf = NULL; size_t rcap = 0;
        for (double pos = phase; pos < (double)n_prim_alive; pos += step) {
            size_t k = (size_t)pos;
            if (k >= n_prim_alive) break;
            const rec_t *r = &rv.recs[prim_idx[k].idx];
            if ((size_t)r->len + 1 > rcap) { rcap = (size_t)r->len + 1024; rbuf = (char*)realloc(rbuf, rcap); }
            for (int j = 0; j < r->len; ++j) rbuf[j] = r->seq[r->len - 1 - j];
            rbuf[r->len] = 0;
            fprintf(out, ">DECOY_%s|DECOY_%s|DECOY_%s\n%s\n", r->tid, r->gene, r->gname, rbuf);
            n_decoys++;
            decoy_bp += (uint64_t)r->len;
        }
        free(rbuf);
    }
    fclose(out);
    free(prim_idx);
    kset_destroy(&seen);

    fprintf(stderr, "[compact_v3] genes=%llu (MANE=%llu, Ensembl_canon=%llu) in_tx=%zu (%.2f Mb) -> out_target=%llu (%.2f Mb, %.2fx) | eq_classes=%llu (merged=%llu) | short_skip=%llu | decoys=%llu (%.2f Mb, bp_ratio=%.4f)\n",
            (unsigned long long)n_genes, (unsigned long long)n_mane, (unsigned long long)n_canon,
            tv.n_tx, tot_in_bp / 1e6, (unsigned long long)n_out_rec, tot_out_bp / 1e6,
            (double)tot_in_bp / (double)(tot_out_bp ? tot_out_bp : 1),
            (unsigned long long)n_eq_classes, (unsigned long long)n_eq_merged,
            (unsigned long long)n_short_skip,
            (unsigned long long)n_decoys, decoy_bp / 1e6,
            (double)decoy_bp / (double)(tot_out_bp ? tot_out_bp : 1));
    return 0;
}
