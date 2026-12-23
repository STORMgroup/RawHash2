/*
 * rlive.cpp — Live MinKNOW / Icarust gRPC streaming client for RawHash2.
 *
 * Stage 8 upgrades:
 * 1. Drains ALL complete opt->chunk_size chunks per response per channel.
 * 2. Parallelizes poly(A) trimming, multi-chunk mapping, old-read tail-drain,
 *    and ri_map_finalize() inside kt_for() workers (main thread only does gRPC I/O & PAF).
 * 3. Uses km=NULL ri_tbuf_t (immediate free of transient chaining arenas, cutting
 *    3,000-channel RSS from ~37 GB to ~5-6 GB) and reuses per-channel signal buffers.
 * 4. Sends stop_further_data for decided-and-kept reads and supports --live-eject-list
 *    for targeted depletion; batches all per-response actions into one gRPC Write.
 * 5. Runs the same causal per-run adaptive er calibration and QC summary as file mode.
 * 6. Clean EOF handshake on 0-channel server sentinel + per-response / decision-to-action
 *    latency reporting (% responses <= 1000 ms).
 */

#ifndef NGRPCRH

#include "rlive.h"
#include "rmap.h"
#include "rutils.h"
#include "kthread.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <fstream>
#include <string>
#include <unordered_set>
#include <vector>
#include <memory>
#include <chrono>

#include <grpcpp/grpcpp.h>
#include "minknow_api/data.grpc.pb.h"
#include "minknow_api/device.grpc.pb.h"

using minknow_api::data::DataService;
using minknow_api::data::GetLiveReadsRequest;
using minknow_api::data::GetLiveReadsResponse;
using minknow_api::device::DeviceService;
using minknow_api::device::GetCalibrationRequest;
using minknow_api::device::GetCalibrationResponse;

static const float ICARUST_R10_OFFSET = -240.0f;
static const float ICARUST_R10_SCALE  = 0.175f;

typedef struct ri_channel_cal_s {
	float offset;
	float scale;
	int valid;
} ri_channel_cal_t;

struct LiveEjectList {
	bool enabled = false;
	std::unordered_set<std::string> exact;
	std::vector<std::string> prefixes;

	bool load(const char *path) {
		if (!path || !path[0]) return true;
		std::ifstream f(path);
		if (!f) {
			fprintf(stderr, "[E::%s] Failed to open --live-eject-list '%s'\n", __func__, path);
			return false;
		}
		std::string line;
		while (std::getline(f, line)) {
			while (!line.empty() && (line.back() == '\r' || line.back() == '\n' || line.back() == ' ' || line.back() == '\t'))
				line.pop_back();
			size_t s = 0;
			while (s < line.size() && (line[s] == ' ' || line[s] == '\t')) s++;
			if (s >= line.size() || line[s] == '#') continue;
			std::string tok = line.substr(s);
			if (!tok.empty() && tok.back() == '*') {
				prefixes.push_back(tok.substr(0, tok.size() - 1));
			} else {
				exact.insert(tok);
			}
		}
		enabled = true;
		fprintf(stderr, "[M::ri_map_live] Loaded --live-eject-list '%s': %zu exact, %zu prefix patterns\n",
		        path, exact.size(), prefixes.size());
		return true;
	}

	bool match_token(const std::string &tok) const {
		if (tok.empty()) return false;
		if (exact.count(tok)) return true;
		size_t dot = tok.find('.');
		if (dot != std::string::npos && exact.count(tok.substr(0, dot))) return true;
		for (const auto &p : prefixes) {
			if (tok.size() >= p.size() && tok.compare(0, p.size(), p) == 0) return true;
		}
		return false;
	}

	bool matches_target(const char *tname) const {
		if (!tname || !tname[0]) return false;
		std::string s(tname);
		if (match_token(s)) return true;
		size_t pos = 0;
		while (pos <= s.size()) {
			size_t bar = s.find('|', pos);
			std::string part = (bar == std::string::npos) ? s.substr(pos) : s.substr(pos, bar - pos);
			if (part.size() > 3 && part.compare(0, 3, "EC:") == 0) {
				size_t cp = 3;
				while (cp <= part.size()) {
					size_t cm = part.find(',', cp);
					std::string g = (cm == std::string::npos) ? part.substr(cp) : part.substr(cp, cm - cp);
					if (match_token(g)) return true;
					if (cm == std::string::npos) break;
					cp = cm + 1;
				}
			} else if (match_token(part)) {
				return true;
			}
			if (bar == std::string::npos) break;
			pos = bar + 1;
		}
		return false;
	}
};

typedef struct ri_channel_state_s {
	uint32_t channel_id;
	char *read_id;
	uint8_t read_active;
	uint8_t mapping_done;

	float *rx_buf;
	uint32_t rx_len;
	uint32_t rx_cap;

	float *polya_buf;
	uint32_t polya_len;
	uint32_t polya_cap;
	uint32_t polya_blocks_scanned;
	int polya_seen_flat;
	int polya_body_run;
	uint8_t polya_done;

	float *pend_buf;
	uint32_t pend_off;
	uint32_t pend_len;
	uint32_t pend_cap;

	ri_reg1_t *reg;
	double mean_sum;
	double std_dev_sum;
	uint32_t n_events_sum;
	uint32_t chunk_count;
	double t_start;
	uint32_t read_rid;
	uint32_t total_samples;
} ri_channel_state_t;

typedef struct live_old_read_s {
	uint32_t channel_id;
	char *read_id;
	ri_reg1_t *reg;
	float *polya_buf;
	uint32_t polya_len;
	uint32_t polya_blocks_scanned;
	int polya_seen_flat;
	int polya_body_run;
	uint8_t polya_done;
	float *pend_buf;
	uint32_t pend_off;
	uint32_t pend_len;
	double mean_sum;
	double std_dev_sum;
	uint32_t n_events_sum;
	uint32_t chunk_count;
	double t_start;
	uint32_t read_rid;
	uint32_t total_samples;
} live_old_read_t;

typedef struct live_work_item_s {
	int is_old_finalize;
	ri_channel_state_t *ch;
	live_old_read_t *old_r;
	const ri_idx_t *idx;
	const ri_mapopt_t *opt;
	uint32_t max_chunk;
	int is_rna_causal;
	int finalized;
	double t_decided;
} live_work_item_t;

typedef struct live_kt_data_s {
	live_work_item_t *items;
	int n_items;
} live_kt_data_t;

static int rlive_flt_cmp(const void *a, const void *b)
{
	float fa = *(const float *)a, fb = *(const float *)b;
	return (fa > fb) - (fa < fb);
}

static void live_buf_append(float **buf, uint32_t *len, uint32_t *cap, const float *src, uint32_t n)
{
	if (n == 0) return;
	if (*len + n > *cap) {
		uint32_t nc = (*cap) ? (*cap * 2u) : 16384u;
		while (nc < *len + n) nc *= 2u;
		*buf = (float *)realloc(*buf, (size_t)nc * sizeof(float));
		*cap = nc;
	}
	memcpy(*buf + *len, src, (size_t)n * sizeof(float));
	*len += n;
}

static void live_rna_polya_feed_raw(
    ri_reg1_t *reg,
    float **polya_buf, uint32_t *polya_len, uint32_t *polya_cap,
    uint32_t *polya_blocks_scanned, int *polya_seen_flat, int *polya_body_run, uint8_t *polya_done,
    float **pend_buf, uint32_t *pend_len, uint32_t *pend_cap,
    const float *src, uint32_t n)
{
	if (n > 0) live_buf_append(polya_buf, polya_len, polya_cap, src, n);
	const uint32_t bs = 200u;
	uint32_t avail_b = *polya_len / bs;
	if (avail_b > 250u) avail_b = 250u;
	float tmp[200];
	while (*polya_blocks_scanned < avail_b && !(*polya_done)) {
		uint32_t bi = (*polya_blocks_scanned)++;
		memcpy(tmp, (*polya_buf) + bi * bs, bs * sizeof(float));
		qsort(tmp, bs, sizeof(float), rlive_flt_cmp);
		float med = tmp[100];
		float iqr = tmp[150] - tmp[50];
		float rng = tmp[190] - tmp[10];
		int fl = (iqr < 6.0f && med > 55.0f && med < 170.0f) ? 1 : 0;
		int bd = (iqr >= 8.0f || rng >= 25.0f) ? 1 : 0;
		if (fl) ++(*polya_seen_flat);
		if (bd) {
			++(*polya_body_run);
			if (*polya_seen_flat >= 2 && *polya_body_run >= 3) {
				uint32_t trim = (bi - 2u) * bs;
				reg->polya_samples = trim;
				reg->polya_found = 1;
				reg->polya_scan_samples = (bi + 1u) * bs;
				*polya_done = 1;
				if (trim < *polya_len)
					live_buf_append(pend_buf, pend_len, pend_cap, (*polya_buf) + trim, *polya_len - trim);
				*polya_len = 0;
				return;
			}
		} else {
			*polya_body_run = 0;
		}
		if (*polya_seen_flat == 0 && (bi + 1u) * bs >= 10000u) {
			reg->polya_samples = 0;
			reg->polya_found = 0;
			reg->polya_scan_samples = (bi + 1u) * bs;
			*polya_done = 1;
			live_buf_append(pend_buf, pend_len, pend_cap, *polya_buf, *polya_len);
			*polya_len = 0;
			return;
		}
		if (bi + 1u >= 250u) {
			reg->polya_samples = 0;
			reg->polya_found = 0;
			reg->polya_scan_samples = (bi + 1u) * bs;
			*polya_done = 1;
			live_buf_append(pend_buf, pend_len, pend_cap, *polya_buf, *polya_len);
			*polya_len = 0;
			return;
		}
	}
}

static void live_drain_and_finalize_raw(
    const ri_idx_t *idx, const ri_mapopt_t *opt, uint32_t max_chunk, int is_rna_causal,
    ri_reg1_t *reg, const char *read_id, uint32_t read_rid,
    float **polya_buf, uint32_t *polya_len, uint32_t *polya_cap, uint8_t *polya_done,
    float **pend_buf, uint32_t *pend_off, uint32_t *pend_len, uint32_t *pend_cap,
    double *mean_sum, double *std_dev_sum, uint32_t *n_events_sum,
    uint32_t *chunk_count, uint32_t total_samples, double t_start)
{
	ri_tbuf_t tbuf;
	memset(&tbuf, 0, sizeof(tbuf));

	if (is_rna_causal && reg && !reg->early_abort) {
		if (!(*polya_done)) {
			reg->polya_samples = 0;
			reg->polya_found = 0;
			reg->polya_scan_samples = *polya_len;
			*polya_done = 1;
			if (*polya_len > 0) {
				live_buf_append(pend_buf, pend_len, pend_cap, *polya_buf, *polya_len);
				*polya_len = 0;
			}
		}
		uint32_t off = *pend_off;
		while (off < *pend_len && *chunk_count < max_chunk) {
			uint32_t rem = *pend_len - off;
			uint32_t take = (rem > opt->chunk_size) ? opt->chunk_size : rem;
			int done = ri_map_one_chunk(idx, opt, (*pend_buf) + off, take,
			                            reg, &tbuf, mean_sum, std_dev_sum,
			                            n_events_sum, read_id);
			(*chunk_count)++;
			off += take;
			if (done) break;
		}
		*pend_off = 0;
		*pend_len = 0;
	}

	double mapping_time = ri_realtime() - t_start;
	uint32_t c_count = (*chunk_count > 0) ? (*chunk_count - 1u) : 0u;
	uint32_t body_s = (total_samples > reg->polya_samples)
	    ? (total_samples - reg->polya_samples) : total_samples;
	ri_map_finalize(idx, opt, reg, &tbuf, read_rid, read_id, body_s, c_count,
	                opt->chunk_size, mapping_time);
	ri_map_cleanup(reg, &tbuf);
}

static void init_channel_new_read(ri_channel_state_t *ch, const std::string &rid_str, uint32_t rid_num)
{
	if (ch->read_id) { free(ch->read_id); ch->read_id = NULL; }
	ch->read_id = strdup(rid_str.c_str());
	ch->read_active = 1;
	ch->mapping_done = 0;
	ch->reg = (ri_reg1_t *)calloc(1, sizeof(ri_reg1_t));
	ch->mean_sum = 0.0;
	ch->std_dev_sum = 0.0;
	ch->n_events_sum = 0;
	ch->chunk_count = 0;
	ch->t_start = ri_realtime();
	ch->read_rid = rid_num;
	ch->total_samples = 0;
	ch->rx_len = 0;
	ch->polya_len = 0;
	ch->polya_blocks_scanned = 0;
	ch->polya_seen_flat = 0;
	ch->polya_body_run = 0;
	ch->polya_done = 0;
	ch->pend_off = 0;
	ch->pend_len = 0;
	if (ch->pend_cap > 1048576u) { free(ch->pend_buf); ch->pend_buf = NULL; ch->pend_cap = 0; }
	if (ch->polya_cap > 262144u) { free(ch->polya_buf); ch->polya_buf = NULL; ch->polya_cap = 0; }
	if (ch->rx_cap > 262144u)    { free(ch->rx_buf);    ch->rx_buf = NULL;    ch->rx_cap = 0; }
}

static live_old_read_t *detach_channel_old_read(ri_channel_state_t *ch)
{
	live_old_read_t *o = (live_old_read_t *)calloc(1, sizeof(live_old_read_t));
	o->channel_id = ch->channel_id;
	o->read_id = ch->read_id; ch->read_id = NULL;
	o->reg = ch->reg; ch->reg = NULL;
	if (ch->polya_len > 0 && ch->polya_buf) {
		o->polya_buf = (float *)malloc((size_t)ch->polya_len * sizeof(float));
		memcpy(o->polya_buf, ch->polya_buf, (size_t)ch->polya_len * sizeof(float));
		o->polya_len = ch->polya_len;
	}
	o->polya_blocks_scanned = ch->polya_blocks_scanned;
	o->polya_seen_flat = ch->polya_seen_flat;
	o->polya_body_run = ch->polya_body_run;
	o->polya_done = ch->polya_done;
	uint32_t prem = (ch->pend_len > ch->pend_off) ? (ch->pend_len - ch->pend_off) : 0u;
	if (prem > 0 && ch->pend_buf) {
		o->pend_buf = (float *)malloc((size_t)prem * sizeof(float));
		memcpy(o->pend_buf, ch->pend_buf + ch->pend_off, (size_t)prem * sizeof(float));
		o->pend_off = 0;
		o->pend_len = prem;
	}
	o->mean_sum = ch->mean_sum;
	o->std_dev_sum = ch->std_dev_sum;
	o->n_events_sum = ch->n_events_sum;
	o->chunk_count = ch->chunk_count;
	o->t_start = ch->t_start;
	o->read_rid = ch->read_rid;
	o->total_samples = ch->total_samples;
	ch->read_active = 0;
	ch->mapping_done = 0;
	ch->polya_len = 0;
	ch->pend_off = 0;
	ch->pend_len = 0;
	return o;
}

static void free_reg_after_paf(ri_reg1_t **regp)
{
	if (!regp || !(*regp)) return;
	ri_reg1_t *reg = *regp;
	ri_tbuf_t tbuf;
	memset(&tbuf, 0, sizeof(tbuf));
	ri_map_cleanup(reg, &tbuf);
	if (reg->maps) {
		uint32_t n_m = (reg->n_maps > 0) ? reg->n_maps : 1u;
		for (uint32_t m = 0; m < n_m; ++m) {
			if (reg->maps[m].tags) { free(reg->maps[m].tags); reg->maps[m].tags = NULL; }
		}
		free(reg->maps);
		reg->maps = NULL;
	}
	free(reg);
	*regp = NULL;
}

static void free_old_read(live_old_read_t *o)
{
	if (!o) return;
	free_reg_after_paf(&o->reg);
	if (o->read_id) free(o->read_id);
	if (o->polya_buf) free(o->polya_buf);
	if (o->pend_buf) free(o->pend_buf);
	free(o);
}

static void output_paf(const ri_idx_t *idx, ri_reg1_t *reg)
{
	if (!reg || !reg->read_name) return;

	if (reg->n_maps > 0 && reg->maps && reg->maps[0].mapped) {
		for (uint32_t m = 0; m < reg->n_maps; ++m) {
			if (reg->maps[m].ref_id < idx->n_seq) {
				uint32_t q_span = (reg->maps[m].read_end_position > reg->maps[m].read_start_position)
				    ? (reg->maps[m].read_end_position - reg->maps[m].read_start_position) : 0;
				uint32_t t_span = reg->maps[m].fragment_length;
				uint32_t paf_ml = (q_span < t_span) ? q_span : t_span;
				uint32_t paf_bl = (q_span > t_span) ? q_span : t_span;
				fprintf(stdout,
				        "%s\t%u\t%u\t%u\t%c\t%s\t%u\t%u\t%u\t%u\t%u\t%u\t%s\n",
				        reg->read_name,
				        reg->maps[m].read_length,
				        reg->maps[m].read_start_position,
				        reg->maps[m].read_end_position,
				        reg->maps[m].rev ? '-' : '+',
				        (idx->flag & RI_I_SIG_TARGET)
				            ? idx->sig[reg->maps[m].ref_id].name
				            : idx->seq[reg->maps[m].ref_id].name,
				        (idx->flag & RI_I_SIG_TARGET)
				            ? idx->sig[reg->maps[m].ref_id].l_sig
				            : idx->seq[reg->maps[m].ref_id].len,
				        reg->maps[m].fragment_start_position,
				        reg->maps[m].fragment_start_position + reg->maps[m].fragment_length,
				        paf_ml,
				        paf_bl,
				        reg->maps[m].mapq,
				        reg->maps[m].tags ? reg->maps[m].tags : "");
			}
			if (reg->maps[m].tags) { free(reg->maps[m].tags); reg->maps[m].tags = NULL; }
		}
	} else if (reg->maps) {
		fprintf(stdout, "%s\t%u\t*\t*\t*\t*\t*\t*\t*\t*\t*\t%u\t%s\n",
		        reg->read_name,
		        reg->maps[0].read_length,
		        reg->maps[0].mapq,
		        reg->maps[0].tags ? reg->maps[0].tags : "");
		if (reg->maps[0].tags) { free(reg->maps[0].tags); reg->maps[0].tags = NULL; }
	}
}

extern "C" {
static void live_map_worker(void *data, long i, int tid)
{
	(void)tid;
	live_kt_data_t *ctx = (live_kt_data_t *)data;
	live_work_item_t *w = &ctx->items[i];

	if (w->is_old_finalize) {
		live_old_read_t *o = w->old_r;
		uint32_t pcap = o->polya_len, dcap = o->pend_len;
		live_drain_and_finalize_raw(
			w->idx, w->opt, w->max_chunk, w->is_rna_causal,
			o->reg, o->read_id, o->read_rid,
			&o->polya_buf, &o->polya_len, &pcap, &o->polya_done,
			&o->pend_buf, &o->pend_off, &o->pend_len, &dcap,
			&o->mean_sum, &o->std_dev_sum, &o->n_events_sum,
			&o->chunk_count, o->total_samples, o->t_start);
		w->finalized = 1;
		w->t_decided = ri_realtime();
		return;
	}

	ri_channel_state_t *ch = w->ch;
	ri_tbuf_t tbuf;
	memset(&tbuf, 0, sizeof(tbuf));

	int decided = 0;
	if (w->is_rna_causal) {
		if (!ch->polya_done) {
			live_rna_polya_feed_raw(
				ch->reg,
				&ch->polya_buf, &ch->polya_len, &ch->polya_cap,
				&ch->polya_blocks_scanned, &ch->polya_seen_flat, &ch->polya_body_run, &ch->polya_done,
				&ch->pend_buf, &ch->pend_len, &ch->pend_cap,
				ch->rx_buf, ch->rx_len);
		} else {
			live_buf_append(&ch->pend_buf, &ch->pend_len, &ch->pend_cap, ch->rx_buf, ch->rx_len);
		}
		ch->rx_len = 0;
		while (ch->polya_done && !decided && ch->chunk_count < w->max_chunk &&
		       (ch->pend_len - ch->pend_off) >= w->opt->chunk_size) {
			decided = ri_map_one_chunk(
				w->idx, w->opt,
				ch->pend_buf + ch->pend_off, w->opt->chunk_size,
				ch->reg, &tbuf,
				&ch->mean_sum, &ch->std_dev_sum,
				&ch->n_events_sum, ch->read_id);
			ch->pend_off += w->opt->chunk_size;
			ch->chunk_count++;
		}
		if (ch->pend_off > 0) {
			uint32_t rem = ch->pend_len - ch->pend_off;
			if (rem > 0) memmove(ch->pend_buf, ch->pend_buf + ch->pend_off, (size_t)rem * sizeof(float));
			ch->pend_len = rem;
			ch->pend_off = 0;
		}
	} else {
		if (ch->rx_len > 0 && ch->chunk_count < w->max_chunk) {
			decided = ri_map_one_chunk(
				w->idx, w->opt,
				ch->rx_buf, ch->rx_len,
				ch->reg, &tbuf,
				&ch->mean_sum, &ch->std_dev_sum,
				&ch->n_events_sum, ch->read_id);
			ch->chunk_count++;
		}
		ch->rx_len = 0;
	}

	if (decided || ch->chunk_count >= w->max_chunk) {
		double mapping_time = ri_realtime() - ch->t_start;
		uint32_t c_count = (ch->chunk_count > 0) ? (ch->chunk_count - 1u) : 0u;
		uint32_t body_s = (ch->total_samples > ch->reg->polya_samples)
		    ? (ch->total_samples - ch->reg->polya_samples) : ch->total_samples;
		ri_map_finalize(w->idx, w->opt, ch->reg, &tbuf,
		                ch->read_rid, ch->read_id,
		                body_s, c_count,
		                w->opt->chunk_size, mapping_time);
		ri_map_cleanup(ch->reg, &tbuf);
		ch->mapping_done = 1;
		ch->polya_len = 0;
		ch->pend_off = 0;
		ch->pend_len = 0;
		w->finalized = 1;
		w->t_decided = ri_realtime();
	}
}
} /* extern "C" */

class MinKNOWClient {
public:
	MinKNOWClient(const ri_live_opt_t *live_opt) : live_opt_(live_opt) {}

	bool connect() {
		std::string target = std::string(live_opt_->host) + ":" + std::to_string(live_opt_->port);
		grpc::ChannelArguments ch_args;
		ch_args.SetMaxReceiveMessageSize(256 * 1024 * 1024);
		if (live_opt_->use_tls) {
			grpc::SslCredentialsOptions ssl_opts;
			if (live_opt_->tls_cert_path) {
				std::ifstream cert_file(live_opt_->tls_cert_path);
				if (!cert_file.is_open()) {
					fprintf(stderr, "[E::%s] Failed to open TLS certificate: %s\n", __func__, live_opt_->tls_cert_path);
					return false;
				}
				ssl_opts.pem_root_certs = std::string((std::istreambuf_iterator<char>(cert_file)), std::istreambuf_iterator<char>());
			}
			channel_ = grpc::CreateCustomChannel(target, grpc::SslCredentials(ssl_opts), ch_args);
		} else {
			channel_ = grpc::CreateCustomChannel(target, grpc::InsecureChannelCredentials(), ch_args);
		}
		fprintf(stderr, "[M::%s] Connecting to %s ...\n", __func__, target.c_str());
		auto deadline = std::chrono::system_clock::now() + std::chrono::seconds(10);
		if (!channel_->WaitForConnected(deadline)) {
			fprintf(stderr, "[E::%s] Connection to %s timed out\n", __func__, target.c_str());
			return false;
		}
		data_stub_ = DataService::NewStub(channel_);
		stream_ = data_stub_->get_live_reads(&context_);
		if (!stream_) {
			fprintf(stderr, "[E::%s] Failed to open get_live_reads stream\n", __func__);
			return false;
		}
		fprintf(stderr, "[M::%s] Connected to %s\n", __func__, target.c_str());
		return true;
	}

	bool send_setup(uint32_t first_ch, uint32_t last_ch, uint64_t min_chunk_size, bool uncalibrated) {
		GetLiveReadsRequest request;
		auto *setup = request.mutable_setup();
		setup->set_first_channel(first_ch);
		setup->set_last_channel(last_ch);
		setup->set_raw_data_type(uncalibrated ? GetLiveReadsRequest::UNCALIBRATED : GetLiveReadsRequest::CALIBRATED);
		setup->set_sample_minimum_chunk_size(min_chunk_size);
		if (!stream_->Write(request)) {
			fprintf(stderr, "[E::%s] Failed to send StreamSetup\n", __func__);
			return false;
		}
		fprintf(stderr, "[M::%s] StreamSetup sent: channels %u-%u, %s, min_chunk=%lu\n",
		        __func__, first_ch, last_ch, uncalibrated ? "UNCALIBRATED" : "CALIBRATED", (unsigned long)min_chunk_size);
		return true;
	}

	bool fetch_calibration(uint32_t first_ch, uint32_t last_ch, ri_channel_cal_t *cal, uint32_t n_channels) {
		auto device_stub = DeviceService::NewStub(channel_);
		if (!device_stub) return false;
		GetCalibrationRequest req;
		req.set_first_channel(first_ch);
		req.set_last_channel(last_ch);
		GetCalibrationResponse resp;
		grpc::ClientContext ctx;
		ctx.set_deadline(std::chrono::system_clock::now() + std::chrono::seconds(5));
		grpc::Status status = device_stub->get_calibration(&ctx, req, &resp);
		if (!status.ok()) {
			fprintf(stderr, "[W::%s] DeviceService.get_calibration() failed: %s\n", __func__, status.error_message().c_str());
			return false;
		}
		uint32_t digitisation = resp.digitisation();
		if (digitisation == 0) digitisation = 1;
		for (uint32_t i = 0; i < n_channels; ++i) {
			if ((int)i < resp.offsets_size() && (int)i < resp.pa_ranges_size()) {
				cal[i].offset = resp.offsets(i);
				cal[i].scale = resp.pa_ranges(i) / (float)digitisation;
				cal[i].valid = 1;
			} else {
				cal[i].valid = 0;
			}
		}
		fprintf(stderr, "[M::%s] Calibration fetched: digitisation=%u, %d channels\n", __func__, digitisation, resp.offsets_size());
		return true;
	}

	bool read_response(GetLiveReadsResponse *response) { return stream_->Read(response); }
	grpc::ClientReaderWriter<GetLiveReadsRequest, GetLiveReadsResponse> *get_stream() { return stream_.get(); }

	void shutdown() {
		if (stream_) {
			stream_->WritesDone();
			grpc::Status status = stream_->Finish();
			if (!status.ok() && status.error_code() != grpc::StatusCode::CANCELLED) {
				fprintf(stderr, "[W::%s] Stream finished with error: %s\n", __func__, status.error_message().c_str());
			}
			stream_.reset();
		}
	}

private:
	const ri_live_opt_t *live_opt_;
	std::shared_ptr<grpc::Channel> channel_;
	std::unique_ptr<DataService::Stub> data_stub_;
	grpc::ClientContext context_;
	std::unique_ptr<grpc::ClientReaderWriter<GetLiveReadsRequest, GetLiveReadsResponse>> stream_;
};

extern "C" void ri_live_opt_init(ri_live_opt_t *opt)
{
	memset(opt, 0, sizeof(ri_live_opt_t));
	opt->host = (char *)"localhost";
	opt->port = 10001;
	opt->first_channel = 1;
	opt->last_channel = 512;
	opt->use_tls = 0;
	opt->tls_cert_path = NULL;
	opt->duration_seconds = 0;
	opt->debug = 0;
	opt->no_sig_filter = 0;
	opt->uncalibrated = 0;
	opt->eject_list_path = NULL;
}

extern "C" int ri_map_live(const ri_idx_t *idx,
                           const ri_mapopt_t *opt,
                           const ri_live_opt_t *live_opt,
                           int n_threads)
{
	if (!idx || !opt || !live_opt) return -1;
	if (live_opt->first_channel < 1 || live_opt->last_channel < live_opt->first_channel) {
		fprintf(stderr, "[E::%s] Invalid channel range: %u-%u\n", __func__, live_opt->first_channel, live_opt->last_channel);
		return -1;
	}

	LiveEjectList eject_list;
	if (!eject_list.load(live_opt->eject_list_path)) return -1;

	uint32_t n_channels = live_opt->last_channel - live_opt->first_channel + 1;
	if (n_threads < 1) n_threads = 1;

	MinKNOWClient client(live_opt);
	if (!client.connect()) return -1;

	ri_channel_cal_t *cal = NULL;
	bool has_device_cal = false;
	if (live_opt->uncalibrated) {
		cal = (ri_channel_cal_t *)calloc(n_channels, sizeof(ri_channel_cal_t));
		has_device_cal = client.fetch_calibration(live_opt->first_channel, live_opt->last_channel, cal, n_channels);
		if (!has_device_cal) {
			fprintf(stderr, "[W::%s] Using hardcoded R10.4.1 fallback calibration (offset=%.1f, scale=%.4f)\n",
			        __func__, ICARUST_R10_OFFSET, ICARUST_R10_SCALE);
		}
	}

	if (!client.send_setup(live_opt->first_channel, live_opt->last_channel, opt->chunk_size, live_opt->uncalibrated != 0)) {
		if (cal) free(cal);
		return -1;
	}

	ri_channel_state_t *channels = (ri_channel_state_t *)calloc(n_channels, sizeof(ri_channel_state_t));
	for (uint32_t i = 0; i < n_channels; ++i) channels[i].channel_id = live_opt->first_channel + i;

	ri_mapopt_t eff_opt = *opt;
	int er_adapt = (opt->rna_er_adapt && (idx->flag & RI_I_RNA) && opt->rna_min_spb > 0.0f) ? 1 : 0;
	int er_cal_done = 0;
	uint32_t er_cal_seen = 0;
	std::vector<float> er_cal_ers;
	if (er_adapt) {
		eff_opt.rna_min_spb = (opt->rna_er_floor > 0.0f) ? opt->rna_er_floor : 18.0f;
		eff_opt.rna_border_spb = (opt->rna_border_spb > 0.0f) ? opt->rna_border_spb : 30.0f;
		er_cal_ers.reserve(2048);
	}

	uint32_t n_processed = 0;
	uint64_t total_responses = 0, total_reads_mapped = 0, total_reads_unmapped = 0;
	uint64_t total_actions_unblock = 0, total_actions_stop_data = 0, total_samples_rx = 0;
	uint64_t rna_tot_reads = 0, rna_gate_pass = 0, rna_target_calls = 0, rna_group_calls = 0;
	uint32_t max_chunk = (opt->max_num_chunk == 0u) ? UINT32_MAX : opt->max_num_chunk;
	int is_rna_causal = ((idx->flag & RI_I_RNA) && (opt->flag & (RI_M_RNA_CAUSAL_POLYA | RI_M_RNA_POLYA_TRIM))) ? 1 : 0;

	std::vector<double> batch_ms_vec;
	std::vector<double> dec_act_ms_vec;
	batch_ms_vec.reserve(4096);
	dec_act_ms_vec.reserve(16384);
	std::vector<live_work_item_t> work_items;
	work_items.reserve(n_channels * 2);

	double t_start = ri_realtime();
	double cpu_start = ri_cputime();

	GetLiveReadsResponse response;
	while (client.read_response(&response)) {
		if (response.channels_size() == 0) break;

		double t_resp0 = ri_realtime();
		total_responses++;
		work_items.clear();

		for (const auto &kv : response.channels()) {
			uint32_t ch_id = kv.first;
			const auto &read_data = kv.second;
			if (ch_id < live_opt->first_channel || ch_id > live_opt->last_channel) continue;
			uint32_t ch_idx = ch_id - live_opt->first_channel;
			ri_channel_state_t *ch = &channels[ch_idx];
			const std::string &read_id_str = read_data.id();

			if (live_opt->debug) {
				fprintf(stderr, "[DEBUG] ch=%u read_num=%u id=%s chunk_start=%lu chunk_len=%lu raw_bytes=%zu\n",
				        ch_id, read_data.number(), read_id_str.c_str(),
				        (unsigned long)read_data.chunk_start_sample(),
				        (unsigned long)read_data.chunk_length(), read_data.raw_data().size());
				continue;
			}

			if (ch->read_active && ch->read_id && strcmp(ch->read_id, read_id_str.c_str()) != 0) {
				if (!ch->mapping_done && ch->reg) {
					live_old_read_t *old_r = detach_channel_old_read(ch);
					live_work_item_t ow;
					memset(&ow, 0, sizeof(ow));
					ow.is_old_finalize = 1;
					ow.old_r = old_r;
					ow.idx = idx;
					ow.opt = &eff_opt;
					ow.max_chunk = max_chunk;
					ow.is_rna_causal = is_rna_causal;
					work_items.push_back(ow);
				} else {
					free_reg_after_paf(&ch->reg);
					if (ch->read_id) { free(ch->read_id); ch->read_id = NULL; }
					ch->read_active = 0;
					ch->mapping_done = 0;
				}
			}

			if (!ch->read_active) init_channel_new_read(ch, read_id_str, n_processed++);
			if (ch->mapping_done) continue;

			const std::string &raw = read_data.raw_data();
			uint64_t chunk_len = read_data.chunk_length();
			if (raw.empty() || chunk_len == 0) continue;

			bool is_i16 = (raw.size() == chunk_len * sizeof(int16_t));
			uint32_t n_new = is_i16 ? (uint32_t)(raw.size() / sizeof(int16_t)) : (uint32_t)(raw.size() / sizeof(float));
			if (n_new == 0) continue;

			if (n_new > ch->rx_cap) {
				uint32_t nc = ch->rx_cap ? ch->rx_cap * 2u : 16384u;
				while (nc < n_new) nc *= 2u;
				ch->rx_buf = (float *)realloc(ch->rx_buf, (size_t)nc * sizeof(float));
				ch->rx_cap = nc;
			}
			if (is_i16) {
				const int16_t *raw_i16 = reinterpret_cast<const int16_t *>(raw.data());
				float cal_off = (live_opt->uncalibrated && has_device_cal && cal[ch_idx].valid) ? cal[ch_idx].offset : ICARUST_R10_OFFSET;
				float cal_scl = (live_opt->uncalibrated && has_device_cal && cal[ch_idx].valid) ? cal[ch_idx].scale  : ICARUST_R10_SCALE;
				for (uint32_t s = 0; s < n_new; ++s) ch->rx_buf[s] = ((float)raw_i16[s] + cal_off) * cal_scl;
			} else {
				memcpy(ch->rx_buf, raw.data(), (size_t)n_new * sizeof(float));
			}

			if (!live_opt->no_sig_filter) {
				uint32_t flt = 0;
				for (uint32_t s = 0; s < n_new; ++s) {
					float pa = ch->rx_buf[s];
					if (pa > 30.0f && pa < 200.0f) ch->rx_buf[flt++] = pa;
				}
				n_new = flt;
			}
			if (n_new == 0) continue;

			ch->rx_len = n_new;
			ch->total_samples += n_new;
			total_samples_rx += n_new;

			live_work_item_t w;
			memset(&w, 0, sizeof(w));
			w.is_old_finalize = 0;
			w.ch = ch;
			w.idx = idx;
			w.opt = &eff_opt;
			w.max_chunk = max_chunk;
			w.is_rna_causal = is_rna_causal;
			work_items.push_back(w);
		}

		if (!work_items.empty()) {
			live_kt_data_t kt_data = { work_items.data(), (int)work_items.size() };
			kt_for(n_threads, live_map_worker, &kt_data, (long)work_items.size());
		}

		GetLiveReadsRequest batch_act_req;
		auto *act_list = batch_act_req.mutable_actions();
		std::vector<double> act_dec_ts;
		int n_acts_batch = 0;

		for (auto &w : work_items) {
			if (!w.finalized) continue;
			ri_reg1_t *reg = w.is_old_finalize ? w.old_r->reg : w.ch->reg;
			int is_mapped = (reg && reg->n_maps > 0 && reg->maps && reg->maps[0].mapped) ? 1 : 0;
			int is_group = (is_mapped && reg->maps[0].mapq == 0 && reg->maps[0].tags && strstr(reg->maps[0].tags, "\ttg:Z:")) ? 1 : 0;
			const char *tname = (is_mapped && reg->maps[0].ref_id < idx->n_seq)
			    ? ((idx->flag & RI_I_SIG_TARGET) ? idx->sig[reg->maps[0].ref_id].name : idx->seq[reg->maps[0].ref_id].name)
			    : NULL;

			if (idx->flag & RI_I_RNA) {
				rna_tot_reads++;
				if (reg->passed_er_fin) rna_gate_pass++;
				if (is_mapped) {
					if (is_group) rna_group_calls++;
					else rna_target_calls++;
				}
				if (er_adapt && !er_cal_done) {
					float flr = (opt->rna_er_floor > 0.0f) ? opt->rna_er_floor : 18.0f;
					if (is_mapped && (reg->maps[0].mapq >= 30 || is_group) && reg->er_fin >= flr &&
					    (opt->rna_spb_max <= 0.0f || reg->er_fin <= opt->rna_spb_max)) {
						er_cal_ers.push_back(reg->er_fin);
					}
					er_cal_seen++;
					uint32_t wu = (opt->rna_er_warmup > 0u) ? opt->rna_er_warmup : 2000u;
					if (er_cal_seen >= wu) {
						if (er_cal_ers.size() >= 100u) {
							std::sort(er_cal_ers.begin(), er_cal_ers.end());
							float med = er_cal_ers[er_cal_ers.size() / 2u];
							float frac = (opt->rna_er_frac > 0.0f && opt->rna_er_frac < 1.0f) ? opt->rna_er_frac : 0.72f;
							float g_new = std::max(flr, std::min(30.0f, frac * med));
							float b_ratio = (opt->rna_border_spb > opt->rna_min_spb) ? (opt->rna_border_spb / opt->rna_min_spb) : (30.0f / 27.0f);
							eff_opt.rna_min_spb = g_new;
							eff_opt.rna_border_spb = g_new * b_ratio;
							fprintf(stderr, "[M::rna_er_cal] live calibrated after %u reads (%zu confident, med_er=%.2f): er_min=%.2f er_border=%.2f (adaptive)\n",
							        er_cal_seen, er_cal_ers.size(), med, eff_opt.rna_min_spb, eff_opt.rna_border_spb);
						} else {
							eff_opt.rna_min_spb = opt->rna_min_spb;
							eff_opt.rna_border_spb = (opt->rna_border_spb > 0.0f) ? opt->rna_border_spb : 30.0f;
							fprintf(stderr, "[M::rna_er_cal] live fallback after %u reads (%zu confident < 100): er_min=%.2f er_border=%.2f (default)\n",
							        er_cal_seen, er_cal_ers.size(), eff_opt.rna_min_spb, eff_opt.rna_border_spb);
						}
						er_cal_done = 1;
					}
				}
			}

			output_paf(idx, reg);
			if (is_mapped) total_reads_mapped++;
			else total_reads_unmapped++;

			if (!w.is_old_finalize) {
				bool do_eject = eject_list.enabled ? (is_mapped && eject_list.matches_target(tname)) : (is_mapped != 0);
				auto *action = act_list->add_actions();
				action->set_channel(w.ch->channel_id);
				action->set_id(w.ch->read_id);
				if (do_eject) {
					action->set_action_id("rh2_eject_" + std::string(w.ch->read_id));
					action->mutable_unblock()->set_duration(0.1);
					total_actions_unblock++;
				} else {
					action->set_action_id("rh2_keep_" + std::string(w.ch->read_id));
					action->mutable_stop_further_data();
					total_actions_stop_data++;
				}
				act_dec_ts.push_back(w.t_decided);
				n_acts_batch++;
				free_reg_after_paf(&w.ch->reg);
			} else {
				free_old_read(w.old_r);
				w.old_r = NULL;
			}
		}

		if (n_acts_batch > 0 && client.get_stream()) {
			client.get_stream()->Write(batch_act_req);
			double t_sent = ri_realtime();
			for (double td : act_dec_ts) dec_act_ms_vec.push_back((t_sent - td) * 1000.0);
		}
		if (!work_items.empty()) batch_ms_vec.push_back((ri_realtime() - t_resp0) * 1000.0);

		if (live_opt->duration_seconds > 0 && (ri_realtime() - t_start) >= live_opt->duration_seconds) {
			fprintf(stderr, "[M::%s] Duration limit reached (%.1f sec)\n", __func__, ri_realtime() - t_start);
			break;
		}
	}

	work_items.clear();
	for (uint32_t i = 0; i < n_channels; ++i) {
		ri_channel_state_t *ch = &channels[i];
		if (ch->read_active && !ch->mapping_done && ch->reg) {
			live_old_read_t *old_r = detach_channel_old_read(ch);
			live_work_item_t ow;
			memset(&ow, 0, sizeof(ow));
			ow.is_old_finalize = 1;
			ow.old_r = old_r;
			ow.idx = idx;
			ow.opt = &eff_opt;
			ow.max_chunk = max_chunk;
			ow.is_rna_causal = is_rna_causal;
			work_items.push_back(ow);
		}
	}
	if (!work_items.empty()) {
		live_kt_data_t kt_data = { work_items.data(), (int)work_items.size() };
		kt_for(n_threads, live_map_worker, &kt_data, (long)work_items.size());
		for (auto &w : work_items) {
			ri_reg1_t *reg = w.old_r->reg;
			int is_mapped = (reg && reg->n_maps > 0 && reg->maps && reg->maps[0].mapped) ? 1 : 0;
			int is_group = (is_mapped && reg->maps[0].mapq == 0 && reg->maps[0].tags && strstr(reg->maps[0].tags, "\ttg:Z:")) ? 1 : 0;
			if (idx->flag & RI_I_RNA) {
				rna_tot_reads++;
				if (reg->passed_er_fin) rna_gate_pass++;
				if (is_mapped) { if (is_group) rna_group_calls++; else rna_target_calls++; }
			}
			output_paf(idx, reg);
			if (is_mapped) total_reads_mapped++;
			else total_reads_unmapped++;
			free_old_read(w.old_r);
		}
	}
	fflush(stdout);

	client.shutdown();
	for (uint32_t i = 0; i < n_channels; ++i) {
		free_reg_after_paf(&channels[i].reg);
		if (channels[i].rx_buf) free(channels[i].rx_buf);
		if (channels[i].polya_buf) free(channels[i].polya_buf);
		if (channels[i].pend_buf) free(channels[i].pend_buf);
		if (channels[i].read_id) free(channels[i].read_id);
	}
	free(channels);
	if (cal) free(cal);

	double total_time = ri_realtime() - t_start;
	double total_cpu = ri_cputime() - cpu_start;
	double p50 = 0.0, p95 = 0.0, p99 = 0.0, pmax = 0.0, pct_lt1s = 0.0;
	if (!batch_ms_vec.empty()) {
		size_t lt1s = 0;
		for (double v : batch_ms_vec) if (v <= 1000.0) lt1s++;
		pct_lt1s = 100.0 * (double)lt1s / (double)batch_ms_vec.size();
		std::sort(batch_ms_vec.begin(), batch_ms_vec.end());
		size_t nb = batch_ms_vec.size();
		p50 = batch_ms_vec[(size_t)(0.50 * (nb - 1))];
		p95 = batch_ms_vec[(size_t)(0.95 * (nb - 1))];
		p99 = batch_ms_vec[(size_t)(0.99 * (nb - 1))];
		pmax = batch_ms_vec[nb - 1];
	}
	double da_p50 = 0.0, da_p95 = 0.0, da_max = 0.0;
	if (!dec_act_ms_vec.empty()) {
		std::sort(dec_act_ms_vec.begin(), dec_act_ms_vec.end());
		size_t nd = dec_act_ms_vec.size();
		da_p50 = dec_act_ms_vec[(size_t)(0.50 * (nd - 1))];
		da_p95 = dec_act_ms_vec[(size_t)(0.95 * (nd - 1))];
		da_max = dec_act_ms_vec[nd - 1];
	}
	if ((idx->flag & RI_I_RNA) && rna_tot_reads > 0) {
		double cr_all = (rna_gate_pass > 0) ? (100.0 * (double)(rna_target_calls + rna_group_calls) / (double)rna_gate_pass) : 0.0;
		fprintf(stderr, "[M::rna_qc] live total_reads=%llu gate_pass=%llu (%.2f%%) target_calls=%llu group_calls=%llu (call_rate_per_pass_all=%.2f%%)\n",
		        (unsigned long long)rna_tot_reads, (unsigned long long)rna_gate_pass,
		        100.0 * (double)rna_gate_pass / (double)rna_tot_reads,
		        (unsigned long long)rna_target_calls, (unsigned long long)rna_group_calls, cr_all);
	}
	double eff_ch_4k = (total_time > 0.0) ? ((double)total_samples_rx / 4000.0 / total_time) : 0.0;
	fprintf(stderr, "[M::%s] Live streaming finished: %.3f sec (CPU: %.3f sec), "
	        "%lu responses, %lu mapped, %lu unmapped, %lu unblock, %lu stop_data, %u total reads, "
	        "%llu samples (%.1f eff_ch@4kHz), resp_le_1s=%.2f%%, batch_ms p50=%.2f p95=%.2f p99=%.2f max=%.2f, "
	        "dec_to_act_ms p50=%.2f p95=%.2f max=%.2f\n",
	        __func__, total_time, total_cpu,
	        (unsigned long)total_responses,
	        (unsigned long)total_reads_mapped,
	        (unsigned long)total_reads_unmapped,
	        (unsigned long)total_actions_unblock,
	        (unsigned long)total_actions_stop_data,
	        n_processed,
	        (unsigned long long)total_samples_rx, eff_ch_4k,
	        pct_lt1s, p50, p95, p99, pmax,
	        da_p50, da_p95, da_max);

	return 0;
}

#endif /* NGRPCRH */
