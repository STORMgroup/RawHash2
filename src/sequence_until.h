#ifndef SEQUENCE_UNTIL_H
#define SEQUENCE_UNTIL_H

#include <stdint.h>
#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ri_su_s {
	uint32_t n_seq;             /* number of reference contigs */
	uint32_t n_taxa;            /* number of grouped taxa (1..n_seq) */
	uint32_t *seq_to_taxon;     /* length n_seq: ref_id -> taxon_id */
	char **taxon_names;         /* length n_taxa: owned taxon labels */

	/* Configuration */
	double rel_tol;             /* max relative CI half-width (delta, default 0.20) */
	double min_abund;           /* abundance floor (p_min, default 0.01); taxa with upper CI < p_min are exempt */
	double alpha;               /* simultaneous CI family-wise error rate across K taxa (default 0.05) */
	double drift_alpha;         /* split-half stationarity test alpha (default 0.01; 0 disables) */
	uint32_t min_reads;         /* min total processed reads before first check (default 1000) */
	uint32_t test_freq;         /* evaluate stopping rule every test_freq processed reads (default 500) */
	int use_samples;            /* 0 = read counts (unit weight), 1 = raw signal samples (per-taxon delta-method var) */
	int mode;                   /* 0 = simultaneous Bonferroni Wilson (DNA/metagenomics), 1 = RNA whole-profile TV+GT, 2 = RNA marginal 95% prop-of-genes */
	double tv_tol;              /* max plug-in TV + 0.5*Good-Turing missing mass for mode 1 (default 0.15) */
	double drift_margin;        /* min split-half TV excess over null expectation for mode > 0 (default 0.05) */
	double last_tv_half_obs;
	double last_tv_half_exp;

	/* Cumulative state (64-bit / double, overflow-safe) */
	uint64_t total_reads;
	uint64_t mapped_reads;
	uint64_t unmapped_reads;
	double *taxon_w;            /* length n_taxa: cumulative weight per taxon */
	double *taxon_w2;           /* length n_taxa: cumulative squared weight per taxon */
	uint64_t *taxon_n;          /* length n_taxa: cumulative mapped read count per taxon */
	double total_mapped_w;
	double total_mapped_w2;
	double unmapped_w;
	double unmapped_w2;

	/* Checkpoint history for split-half stationarity test over MAPPED taxa only (one row per test_freq reads) */
	size_t n_snaps, m_snaps;
	double *snap_w;             /* n_snaps * n_taxa: mapped taxon_w[0..K-1] */
	double *snap_w2;            /* n_snaps * n_taxa: mapped taxon_w2[0..K-1] */
	uint64_t *snap_n;           /* n_snaps * n_taxa: mapped read count per taxon */

	/* Decision state */
	int stopped;
	uint64_t stop_total_reads;
	uint64_t stop_mapped_reads;
	uint64_t drift_holds;
} ri_su_t;

/**
 * Validate Sequence Until options. Prints an [ERROR] message to stderr and returns -1 on invalid input, 0 if valid.
 */
int ri_su_validate_opts(double rel_tol, double min_abund, double alpha, double drift_alpha,
                        uint32_t min_reads, uint32_t test_freq);

/**
 * Initialize a Sequence Until controller for a reference index.
 *
 * Taxon grouping:
 *   - If taxon_map_path is non-NULL, loads 2-column TSV (contig<TAB>taxon) mapping.
 *   - Otherwise, if any contig name contains '|', groups contigs by prefix before '|'.
 *   - Otherwise, each contig is its own taxon (emits a warning when n_seq > 1).
 * Returns NULL on invalid options or I/O error.
 */
ri_su_t *ri_su_init(uint32_t n_seq, char *const *seq_names, const char *taxon_map_path,
                    double rel_tol, double min_abund, double alpha, double drift_alpha,
                    uint32_t min_reads, uint32_t test_freq, int use_samples);
ri_su_t *ri_su_init_ex(uint32_t n_seq, char *const *seq_names, const char *taxon_map_path,
                       double rel_tol, double min_abund, double alpha, double drift_alpha,
                       uint32_t min_reads, uint32_t test_freq, int use_samples, int rna_gene_mode);

/** Free all memory associated with a Sequence Until controller. */
void ri_su_set_mode(ri_su_t *su, int mode, double tv_tol);
void ri_su_set_drift_margin(ri_su_t *su, double drift_margin);

void ri_su_destroy(ri_su_t *su);

/**
 * Feed one processed read outcome (in exact stream order).
 *   mapped    : 1 if mapped to a valid ref_id < n_seq, 0 if unmapped
 *   ref_id    : reference contig index (used only when mapped != 0)
 *   n_samples : raw signal length in samples (used when use_samples != 0)
 *
 * Returns 1 if the stopping criterion was met on this read (and sets su->stopped = 1),
 * or 0 otherwise. Calling after su->stopped == 1 returns 1 immediately without mutating state.
 */
int ri_su_update(ri_su_t *su, int mapped, uint32_t ref_id, uint32_t n_samples);

/** Compute global Kish effective sample size for mapped reads (equals mapped_reads when use_samples == 0). */
double ri_su_effective_n(const ri_su_t *su);

/** Compute per-taxon effective sample size using delta-method variance when use_samples != 0. */
double ri_su_taxon_effective_n(const ri_su_t *su, uint32_t tid);

/** Print a concise summary of Sequence Until status and per-taxon abundance estimates to fp. */
void ri_su_print_summary(const ri_su_t *su, FILE *fp);

#ifdef __cplusplus
}
#endif

#endif /* SEQUENCE_UNTIL_H */
