#if !defined(__cplusplus) && !defined(_POSIX_C_SOURCE) && !defined(_GNU_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#include "rsig.h"
#include "rh_kvec.h"
#include <math.h>
#ifndef NHDF5RH
#include <cstring>
#include <cassert>
#endif
#include <errno.h>
#include <assert.h>
#include <sys/stat.h>
#include <dirent.h>

static inline uint32_t ri_sig_materialization_cap(uint32_t max_sig_len, uint64_t raw_len)
{
	if (max_sig_len == 0 || (uint64_t)max_sig_len > raw_len) return (uint32_t)raw_len;
	return max_sig_len;
}

void ri_seq_to_sig(const char *str,
				   int len,
				   const ri_pore_t* pore,
				   const int k,
				   const int strand, 
				   uint32_t* s_len,
				   float* s_values){

	int i, j, l, pos, n = 0;
	uint64_t mask = (1ULL<<2*k) - 1, kmer = 0;

	for (i = l = j = n = 0; i < len; ++i) {
		if(strand) pos = len-i-1;
		else pos = i;
		int c = seq_nt4_table[(uint8_t)str[pos]];
		if (c < 4) { // not an ambiguous base
			if(!strand) kmer = (kmer << 2 | c) & mask;    // forward k-mer
			// else kmer = (kmer >> 2) | (3ULL^c) << shift1; // reverse k-mer
			else kmer = ((kmer << 2) | (3ULL^c)) & mask; // reverse k-mer
		}

		if(i+1 < k) continue;

		s_values[j++] = pore->pore_vals[kmer];;
	}

	*s_len = j;
}

#ifndef NHDF5RH
static inline ri_sig_file_t *ri_sig_open_fast5(const char *fn)
{
	ri_sig_file_t *fp;

	hdf5_tools::File* fast5_file = new hdf5_tools::File();
	fast5_file->open(std::string(fn));
	// gzFile f;
	// f = fn && strcmp(fn, "-")? gzopen(fn, "r") : gzdopen(0, "r");
	if (!fast5_file->is_open()) { delete fast5_file; return 0; }

	fp = (ri_sig_file_t*)calloc(1, sizeof(ri_sig_file_t));
	#ifndef NPOD5RH
	fp->pp = NULL;
	#endif

	#ifndef NSLOW5RH
	fp->sp = NULL;
	#endif

	fp->fp = fast5_file;

	bool is_single = false;
	std::vector<std::string> fast5_file_groups = fast5_file->list_group("/");
	fp->num_read = fast5_file_groups.size();
	fp->ch_path = (char**)calloc(fp->num_read, sizeof(char*));
	fp->raw_path = (char**)calloc(fp->num_read, sizeof(char*));

	for (std::string &group : fast5_file_groups) {
		if (group == "Raw") {
			is_single = true;
			break;
		}
	}

	std::string raw_path;
	std::string ch_path;
	int i = 0;

	if (is_single) {
		ch_path = "/UniqueGlobalKey/channel_id";
		for (std::string &read : fast5_file->list_group("/Raw/Reads")) {
			raw_path = "/Raw/Reads/" + read;
			if(i == fp->num_read){
				fprintf(stderr, "ERROR: More reads than previously predicted (%d). Stopped reading the reads here.\n", fp->num_read);
				break;
			}
			fp->ch_path[i] = strdup(ch_path.c_str());
			fp->raw_path[i++] = strdup(raw_path.c_str());
		}
	} else {
		for (std::string &read : fast5_file_groups) {
			raw_path = "/" + read + "/Raw";
			ch_path = "/" + read + "/channel_id";
			fp->ch_path[i] = strdup(ch_path.c_str());
			fp->raw_path[i++] = strdup(raw_path.c_str());
		}
	}

	fp->num_read = i;
	fp->cur_read = 0;
	return fp;
}
#endif

#ifndef NPOD5RH
static inline ri_sig_file_t *ri_sig_open_pod5(const char *fn){
	pod5_init();

	ri_sig_file_t *fp;

    // Open the file ready for walking:
    Pod5FileReader_t* pod5_file = pod5_open_file(fn);

	if (!pod5_file) {
		fprintf(stderr, "ERROR: Failed to open file (%s) %s\n", fn, pod5_get_error_string());
		return 0;
    }

	size_t batch_count = 0;
    if (pod5_get_read_batch_count(&batch_count, pod5_file) != POD5_OK) {
        fprintf(stderr, "Failed to query batch count: %s\n", pod5_get_error_string());
		pod5_close_and_free_reader(pod5_file);
		return 0;
    }

	fp = (ri_sig_file_t*)calloc(1, sizeof(ri_sig_file_t));
	fp->pp = pod5_file;

	#ifndef NHDF5RH
	fp->fp = NULL;
	#endif

	#ifndef NSLOW5RH
	fp->sp = NULL;
	#endif

	fp->num_read = batch_count; //num_read is the number of batches for pod5
	fp->cur_read = 0; //cur_read is cur_batch for pod5

	if (batch_count == 0) {
		fp->batch = NULL;
		fp->pod5_row_count = 0;
		fp->pod5_row = 0;
		return fp;
	}

	Pod5ReadRecordBatch_t* batch = NULL;
	if(pod5_get_read_batch(&batch, pod5_file, fp->cur_read) != POD5_OK){
		fprintf(stderr, "Failed to get batch: %s\n", pod5_get_error_string());
		pod5_close_and_free_reader(pod5_file);
		free(fp);
		return 0;
	}

	size_t batch_row_count = 0;
	if(pod5_get_read_batch_row_count(&batch_row_count, batch) != POD5_OK) {
		fprintf(stderr, "Failed to get batch row count\n");
		pod5_free_read_batch(batch);
		pod5_close_and_free_reader(pod5_file);
		free(fp);
		return 0;
	}

	fp->pod5_row_count = batch_row_count;
	fp->pod5_row = 0;
	
	fp->batch = batch;
	fp->num_read = batch_count;

	return fp;
}
#endif

#ifndef NSLOW5RH
static inline ri_sig_file_t *ri_sig_open_slow5(const char *fn, int io_n_threads){
	
	ri_sig_file_t *fp;

	//open the SLOW5 file
	slow5_file_t *sp = slow5_open(fn, "r");
	if(sp==NULL){
       fprintf(stderr, "ERROR: Failed to open file %s\n", fn);
	   return 0;
    }

	fp = (ri_sig_file_t*)calloc(1, sizeof(ri_sig_file_t));

	#ifndef NHDF5RH
	fp->fp = NULL;
	#endif

	#ifndef NPOD5RH
	fp->pp = NULL;
	#endif
	
	fp->sp = sp;
	fp->slow5_mt = slow5_init_mt(io_n_threads, fp->sp); //TODO: make it multi-threaded if user requests
	fp->slow5_batch = slow5_init_batch(4096); //TODO make batch size a variable?
	fp->num_read = slow5_get_next_batch(fp->slow5_mt, fp->slow5_batch, 4096);
	fp->cur_read = 0;

	if(fp->num_read <= 0){
		fp->num_read = 0;
		fprintf(stderr, "ERROR: Failed to read the first batch of reads from %s\n", fn);
		slow5_free_batch(fp->slow5_batch);
		slow5_free_mt(fp->slow5_mt);
		slow5_close(fp->sp);
		free(fp);
		return 0;
	}

	return fp;
}
#endif

ri_sig_file_t *ri_sig_open(const char *fn, int io_n_threads){
	if (strstr(fn, ".fast5")) {
		#ifndef NHDF5RH
		return ri_sig_open_fast5(fn);
		#endif
	} else if (strstr(fn, ".pod5") || strstr(fn, ".pod")) {
		#ifndef NPOD5RH
		return ri_sig_open_pod5(fn);
		#endif
	} else if (strstr(fn, ".slow5") || strstr(fn, ".blow5")) {
		#ifndef NSLOW5RH
		return ri_sig_open_slow5(fn, io_n_threads);
		#endif
	}

	return 0;
}

void ri_sig_close(ri_sig_file_t *fp)
{
	if(!fp) return;
	// gzclose(fp->fp);

	#ifndef NHDF5RH
	if(fp->fp){
		fp->fp->close();
		for(int i = 0; i < fp->num_read; ++i){
			if(fp->ch_path[i])free(fp->ch_path[i]);
			if(fp->raw_path[i])free(fp->raw_path[i]);
		}
		free(fp->ch_path);
		free(fp->raw_path);
		delete fp->fp;
	}
	#endif
	#ifndef NPOD5RH
	if(fp->batch){
		pod5_free_read_batch(fp->batch);
		fp->batch = NULL;
	}
	if(fp->pp){
		pod5_close_and_free_reader(fp->pp);
	}
	#endif

	#ifndef NSLOW5RH
	if(fp->sp){
		if (fp->slow5_batch) slow5_free_batch(fp->slow5_batch);
		if (fp->slow5_mt) slow5_free_mt(fp->slow5_mt);
		slow5_close(fp->sp);
	}
	#endif

	free(fp);
}

ri_sig_file_t *open_sig(const char *fn, int io_n_threads)
{
	ri_sig_file_t *fp = ri_sig_open(fn, io_n_threads);
	if (fp == 0) {
		fprintf(stderr, "ERROR: failed to open file '%s': %s\n", fn, strerror(errno));
		return 0;
	}
	return fp;
}

ri_sig_file_t *open_sig_stream(const char *fn, int io_n_threads)
{
#ifndef NSLOW5RH
	if (!strstr(fn, ".fast5") && !strstr(fn, ".pod5") && !strstr(fn, ".pod") && (strstr(fn, ".slow5") || strstr(fn, ".blow5"))) {
		slow5_file_t *sp = slow5_open(fn, "r");
		if (sp == NULL) {
			fprintf(stderr, "ERROR: failed to open file '%s': %s\n", fn, strerror(errno));
			return 0;
		}
		ri_sig_file_t *fp = (ri_sig_file_t*)calloc(1, sizeof(ri_sig_file_t));
		fp->sp = sp;
		fp->num_read = 1; fp->cur_read = 0;
		return fp;
	}
#endif
	return open_sig(fn, io_n_threads);
}

ri_sig_file_t **open_sigs(int n, const char **fn, int io_n_threads)
{
	ri_sig_file_t **fp;
	int i, j;
	fp = (ri_sig_file_t**)calloc(n, sizeof(ri_sig_file_t*));
	for (i = 0; i < n; ++i) {
		if ((fp[i] = ri_sig_open(fn[i], io_n_threads)) == 0) {
			fprintf(stderr, "ERROR: failed to open file '%s': %s\n", fn[i], strerror(errno));
			for (j = 0; j < i; ++j) ri_sig_close(fp[j]);
			free(fp);
			return 0;
		}
	}
	return fp;
}

//Check if the input const char* A is a directory
//Generated by GitHub Copilot
int is_dir(const char *A)
{
	struct stat st;
	if (stat(A, &st) == -1) return 0;
	return S_ISDIR(st.st_mode);
}

//Recursively find all files that ends with "fast5", "pod5", or "s/blow5" under input directory const char *A
//Generated by GitHub Copilot
/* Natural sort comparator: compares digit runs numerically (batch2.pod5 < batch10.pod5)
 * with deterministic tie-breaking on run length for equal numeric values. */
static int ri_strnatcmp(const char *a, const char *b)
{
	const unsigned char *pa = (const unsigned char *)a;
	const unsigned char *pb = (const unsigned char *)b;
	while (*pa && *pb) {
		if ((*pa >= '0' && *pa <= '9') && (*pb >= '0' && *pb <= '9')) {
			const unsigned char *sa = pa, *sb = pb;
			while (*pa == '0') ++pa;
			while (*pb == '0') ++pb;
			const unsigned char *da = pa, *db = pb;
			while (*pa >= '0' && *pa <= '9') ++pa;
			while (*pb >= '0' && *pb <= '9') ++pb;
			size_t la = (size_t)(pa - da), lb = (size_t)(pb - db);
			if (la != lb) return (la < lb) ? -1 : 1;
			for (size_t k = 0; k < la; ++k) {
				if (da[k] != db[k]) return (da[k] < db[k]) ? -1 : 1;
			}
			size_t ra = (size_t)(pa - sa), rb = (size_t)(pb - sb);
			if (ra != rb) return (ra < rb) ? -1 : 1;
		} else {
			if (*pa != *pb) return (*pa < *pb) ? -1 : 1;
			++pa; ++pb;
		}
	}
	return (*pa < *pb) ? -1 : ((*pa > *pb) ? 1 : 0);
}

static int ri_cmp_cstr_ptr(const void *a, const void *b)
{
	const char *sa = *(const char * const *)a;
	const char *sb = *(const char * const *)b;
	return ri_strnatcmp(sa, sb);
}

void find_sfiles(const char *A, ri_char_v *fnames)
{
	if (!is_dir(A)) {
		if (strstr(A, ".fast5") || strstr(A, ".pod5") || strstr(A, ".pod") || strstr(A, ".slow5") || strstr(A, ".blow5")) {
			char** cur_fname;
			rh_kv_pushp(char*, 0, *fnames, &cur_fname);
			(*cur_fname) = strdup(A);
		}
		return;
	}

	size_t start_n = fnames->n;
	DIR *dir;
	struct dirent *ent;
	if ((dir = opendir(A)) != NULL) {
		while ((ent = readdir(dir)) != NULL) {
			char *tmp = (char*)malloc(strlen(A) + strlen(ent->d_name) + 2);
			sprintf(tmp, "%s/%s", A, ent->d_name);
			if (is_dir(tmp)) {
				if (strcmp(ent->d_name, ".") && strcmp(ent->d_name, ".."))
					find_sfiles(tmp, fnames);
			} else {
				if (strstr(ent->d_name, ".fast5") || strstr(ent->d_name, ".pod5") || strstr(ent->d_name, ".pod") || strstr(ent->d_name, ".slow5") || strstr(ent->d_name, ".blow5")) {
					char** cur_fname;
					rh_kv_pushp(char*, 0, *fnames, &cur_fname);
					(*cur_fname) = strdup(tmp);
				}
			}
			free(tmp);
		}
		closedir(dir);
		if (fnames->n > start_n + 1)
			qsort(fnames->a + start_n, fnames->n - start_n, sizeof(char*), ri_cmp_cstr_ptr);
	}
}

#ifndef NHDF5RH
static inline void ri_read_sig_fast5(ri_sig_file_t* fp, ri_sig_t* s, int no_sig_filter){

	if(fp->cur_read >= fp->num_read) return;
	
	s->name = 0;
	for (auto a : fp->fp->get_attr_map(fp->raw_path[fp->cur_read])) {
		if (a.first == "read_id") {
			s->name = strdup(a.second.c_str());
		}
	}

	assert(s->name);

	float dig = 0, ran = 0, offset = 0;

	// float digitisation = 0, range = 0, offset = 0;
	for (auto a : fp->fp->get_attr_map(fp->ch_path[fp->cur_read])) {
		if (a.first == "channel_number") {
		// channel_idx = atoi(a.second.c_str()) - 1;
		} else if (a.first == "digitisation") {
			dig = atof(a.second.c_str());
		} else if (a.first == "range") {
			ran = atof(a.second.c_str());
		} else if (a.first == "offset") {
			offset = atof(a.second.c_str());
		}
	}

	std::string sig_path = std::string(fp->raw_path[fp->cur_read]) + "/Signal";
	std::vector<int16_t> sig;
	fp->fp->read(sig_path, sig);
	// convert to pA (preserve float precision, matching POD5/SLOW5)
	uint32_t l_sig = 0;
	float scale = ran/dig;
	float pa = 0.0f;
	float *sigF = sig.empty() ? NULL : (float*)malloc(sig.size() * sizeof(float));
	for (size_t i = 0; i < sig.size(); i++) {
		pa = (sig[i]+offset)*scale;
		if (no_sig_filter || (pa > 30.0f && pa < 200.0f)) {
			sigF[l_sig++] = pa;
		}
	}

	s->sig = (float*)calloc(l_sig, sizeof(float));
	s->l_sig = l_sig;
	if (l_sig > 0) memcpy(s->sig, sigF, l_sig * sizeof(float));
	free(sigF);
	fp->cur_read++;
}
#endif

#ifndef NPOD5RH
static inline void ri_pod5_advance(ri_sig_file_t* fp)
{
	fp->pod5_row++;
	if (fp->pod5_row >= fp->pod5_row_count) {
		if (fp->batch) {
			if (pod5_free_read_batch(fp->batch) != POD5_OK) {
				fprintf(stderr, "Failed to release batch\n");
				fp->batch = NULL;
				fp->cur_read = fp->num_read;
				fp->pod5_row = 0;
				fp->pod5_row_count = 0;
				return;
			}
			fp->batch = NULL;
		}

		while (++fp->cur_read < fp->num_read) {
			Pod5ReadRecordBatch_t* batch = NULL;
			if (pod5_get_read_batch(&batch, fp->pp, fp->cur_read) != POD5_OK) {
				fprintf(stderr, "Failed to get batch: %s\n", pod5_get_error_string());
				fp->cur_read = fp->num_read;
				fp->pod5_row = 0;
				fp->pod5_row_count = 0;
				return;
			}

			size_t batch_row_count = 0;
			if (pod5_get_read_batch_row_count(&batch_row_count, batch) != POD5_OK) {
				fprintf(stderr, "Failed to get batch row count\n");
				pod5_free_read_batch(batch);
				fp->cur_read = fp->num_read;
				fp->pod5_row = 0;
				fp->pod5_row_count = 0;
				return;
			}

			if (batch_row_count == 0) {
				pod5_free_read_batch(batch);
				continue;
			}

			fp->pod5_row_count = batch_row_count;
			fp->pod5_row = 0;
			fp->batch = batch;
			return;
		}

		fp->pod5_row = 0;
		fp->pod5_row_count = 0;
	}
}

static inline void ri_read_sig_pod5(ri_sig_file_t* fp, ri_sig_t* s, int no_sig_filter){

	if(fp->cur_read >= fp->num_read) return;
	if(fp->pod5_row >= fp->pod5_row_count || !fp->batch) {
		fp->cur_read = fp->num_read;
		return;
	}

	Pod5FileReader_t* pod5_file = fp->pp;
	if (!pod5_file) {
		fprintf(stderr, "Failed to open file %s\n", pod5_get_error_string());
		fp->cur_read = fp->num_read;
		return;
	}

	uint16_t read_table_version = 0;
	ReadBatchRowInfo_t read_data;
	if (pod5_get_read_batch_row_info_data(fp->batch, fp->pod5_row, READ_BATCH_ROW_INFO_VERSION, &read_data, &read_table_version) != POD5_OK) {
		fprintf(stderr, "Failed to get read %lu\n", (unsigned long)fp->pod5_row);
		ri_pod5_advance(fp);
		return;
	}

	int16_t *sig = (int16_t*)malloc(read_data.num_samples * sizeof(int16_t));
	float *sigF = (float*)malloc(read_data.num_samples * sizeof(float));

	if (pod5_get_read_complete_signal(pod5_file, fp->batch, fp->pod5_row, read_data.num_samples, sig) != POD5_OK) {
		fprintf(stderr, "Failed to get read %lu signal: %s\n", (unsigned long)fp->pod5_row, pod5_get_error_string());
		if(sig) free(sig);
		if(sigF) free(sigF);
		ri_pod5_advance(fp);
		return;
	}

	char read_id_tmp[37];
	pod5_format_read_id(read_data.read_id, read_id_tmp);

	uint32_t l_sig = 0;
	float pa = 0.0f;
	for(uint64_t i = 0; i < read_data.num_samples; i++){
		pa = (sig[i]+read_data.calibration_offset)*read_data.calibration_scale;
		if (no_sig_filter || (pa > 30 && pa < 200)) {
			sigF[l_sig++] = pa;
		}
	}

	free(sig);
	s->sig = (float*)calloc(l_sig, sizeof(float));
	s->l_sig = l_sig;
	if (l_sig > 0) memcpy(s->sig, sigF, l_sig*sizeof(float));
	s->name = strdup(read_id_tmp);
	free(sigF);

	ri_pod5_advance(fp);
}

static void ri_pod5_next_batch(ri_sig_file_t *fp, ri_pod5_batch_v *done)
{
	if (fp->batch) {
		if (done->n == done->m) {
			done->m = done->m ? done->m << 1 : 16;
			done->a = (Pod5ReadRecordBatch_t**)realloc(done->a, done->m * sizeof(Pod5ReadRecordBatch_t*));
		}
		done->a[done->n++] = fp->batch;
		fp->batch = NULL;
	}
	fp->pod5_row = fp->pod5_row_count = 0;
	while (++fp->cur_read < fp->num_read) {
		Pod5ReadRecordBatch_t *batch = NULL;
		size_t batch_row_count = 0;
		if (pod5_get_read_batch(&batch, fp->pp, fp->cur_read) != POD5_OK) {
			fprintf(stderr, "[ERROR] failed to get pod5 read batch %d: %s -- skipping the rest of the file\n", fp->cur_read, pod5_get_error_string());
			fp->cur_read = fp->num_read;
			return;
		}
		if (pod5_get_read_batch_row_count(&batch_row_count, batch) != POD5_OK) {
			fprintf(stderr, "[ERROR] failed to get the row count of pod5 read batch %d -- batch skipped\n", fp->cur_read);
			pod5_free_read_batch(batch);
			continue;
		}
		if (batch_row_count == 0) {
			pod5_free_read_batch(batch);
			continue;
		}
		fp->batch = batch;
		fp->pod5_row_count = batch_row_count;
		return;
	}
}

int ri_pod5_next_pending(ri_sig_file_t *fp, ri_pod5_pending_t *d, ri_pod5_batch_v *done)
{
	int got = 0;
	while (!got && fp->cur_read < fp->num_read) {
		if (fp->pod5_row < fp->pod5_row_count && fp->batch) {
			uint16_t read_table_version = 0;
			ReadBatchRowInfo_t read_data;
			size_t row = fp->pod5_row++;
			if (pod5_get_read_batch_row_info_data(fp->batch, row, READ_BATCH_ROW_INFO_VERSION, &read_data, &read_table_version) != POD5_OK) {
				fprintf(stderr, "[WARN] failed to get pod5 read row %zu: %s -- read skipped\n", row, pod5_get_error_string());
			} else {
				d->reader = fp->pp;
				d->batch = fp->batch;
				d->row = row;
				d->num_samples = read_data.num_samples;
				d->calibration_offset = read_data.calibration_offset;
				d->calibration_scale = read_data.calibration_scale;
				pod5_format_read_id(read_data.read_id, d->read_id);
				got = 1;
			}
		}
		if (fp->pod5_row >= fp->pod5_row_count) ri_pod5_next_batch(fp, done);
	}
	return got ? 0 : -1;
}

void ri_pod5_decode_buf(const ri_pod5_pending_t *d, ri_sig_t *s, int no_sig_filter, uint32_t max_sig_len,
                        int16_t **i16_buf, size_t *i16_cap, float **f32_buf, size_t *f32_cap)
{
	uint32_t max_out = ri_sig_materialization_cap(max_sig_len, d->num_samples);
	size_t need_i16 = (size_t)(d->num_samples ? d->num_samples : 1);
	size_t need_f32 = (size_t)(max_out ? max_out : 1);
	if (need_i16 > *i16_cap) {
		size_t nc = *i16_cap ? *i16_cap : 65536;
		while (nc < need_i16) nc <<= 1;
		*i16_buf = (int16_t*)realloc(*i16_buf, nc * sizeof(int16_t));
		if (!*i16_buf) { fprintf(stderr, "[ERROR] failed to grow thread-local int16 buffer\n"); exit(EXIT_FAILURE); }
		*i16_cap = nc;
	}
	if (need_f32 > *f32_cap) {
		size_t nc = *f32_cap ? *f32_cap : 65536;
		while (nc < need_f32) nc <<= 1;
		*f32_buf = (float*)realloc(*f32_buf, nc * sizeof(float));
		if (!*f32_buf) { fprintf(stderr, "[ERROR] failed to grow thread-local float buffer\n"); exit(EXIT_FAILURE); }
		*f32_cap = nc;
	}
	int16_t *sig = *i16_buf;
	float *sigF = *f32_buf;
	uint32_t l_sig = 0;
	if (pod5_get_read_complete_signal(d->reader, d->batch, d->row, d->num_samples, sig) != POD5_OK) {
		fprintf(stderr, "[WARN] failed to decode the signal of read %s: %s -- read kept with an empty signal\n",
		        d->read_id, pod5_get_error_string());
	} else {
		float pa = 0.0f;
		for (uint64_t i = 0; i < d->num_samples; i++) {
			pa = (sig[i] + d->calibration_offset) * d->calibration_scale;
			if (no_sig_filter || (pa > 30 && pa < 200)) {
				sigF[l_sig++] = pa;
				if (l_sig >= max_out) break;
			}
		}
	}
	s->sig = sigF;
	s->l_sig = l_sig;
}
#endif

#ifndef NSLOW5RH
static inline void ri_read_sig_slow5(ri_sig_file_t* fp, ri_sig_t* s, int no_sig_filter){
	
	if(fp->cur_read >= fp->num_read) return;

	slow5_file_t *sp = fp->sp;
	slow5_rec_t *rec = NULL;
	// int ret = 0;
	// if ((ret = slow5_get_next(&rec, sp)) < 0) {
	// 	fp->cur_read = fp->num_read;
	// 	return;
	// }

	rec = (fp->slow5_batch->slow5_rec)[fp->cur_read];

	s->name = strdup(rec->read_id);
	float *sigF = (float*)malloc(rec->len_raw_signal * sizeof(float));
	uint32_t l_sig = 0;
	float pa = 0.0f;
	float scale = rec->range/rec->digitisation;
	
	for(int i = 0; i < rec->len_raw_signal; ++i){
		pa = (rec->raw_signal[i]+rec->offset)*scale;
		if (no_sig_filter || (pa > 30.0f && pa < 200.0f)) {
			sigF[l_sig++] = pa;
		}
	}

	fp->cur_read++;

	// if(ret != SLOW5_ERR_EOF){  //check if proper end of file has been reached
	// 	fp->num_read++;
    // }else{
	// 	fp->cur_read = fp->num_read;
	// }

	if((fp->cur_read >= fp->num_read) && !(fp->num_read < 4096)){

		fp->num_read = slow5_get_next_batch(fp->slow5_mt, fp->slow5_batch, 4096);
		fp->cur_read = 0;

		if(fp->num_read <= 0){
			fp->num_read = 0;
			// fprintf(stderr, "ERROR: Failed to read the next batch of reads\n");
			// slow5_rec_free(rec);
			// return;
		}
	}


	s->sig = (float*)calloc(l_sig, sizeof(float));
	s->l_sig = l_sig;
	memcpy(s->sig, sigF, l_sig*sizeof(float));
	free(sigF);
	// slow5_rec_free(rec);
}
#endif

#ifndef NSLOW5RH
int ri_slow5_next_pending(ri_sig_file_t *fp, ri_slow5_pending_t *d)
{
	if (fp->cur_read >= fp->num_read) return -1;
	char *mem = NULL;
	size_t bytes = 0;
	if (slow5_get_next_bytes(&mem, &bytes, fp->sp) != 0) {
		if (slow5_errno != SLOW5_ERR_EOF) {
			fprintf(stderr, "[ERROR] failed to read the next record of %s (slow5lib error %d)\n", fp->sp->meta.pathname, slow5_errno);
			exit(EXIT_FAILURE);
		}
		fp->cur_read = fp->num_read;
		return -1;
	}
	d->mem = mem; d->bytes = bytes; d->sp = fp->sp; d->rec = NULL;
	return 0;
}

void ri_slow5_decode_rec(ri_slow5_pending_t *d)
{
	d->rec = NULL;
	if (slow5_decode(&d->mem, &d->bytes, &d->rec, d->sp) != 0) {
		fprintf(stderr, "[ERROR] failed to decode a record of %s (slow5lib error %d)\n", d->sp->meta.pathname, slow5_errno);
		exit(EXIT_FAILURE);
	}
	free(d->mem);
	d->mem = NULL;
}

uint32_t ri_slow5_sig_capacity(const ri_slow5_pending_t *d, uint32_t max_sig_len)
{
	uint32_t c = ri_sig_materialization_cap(max_sig_len, d->rec->len_raw_signal);
	return c ? c : 1;
}

void ri_slow5_calibrate(ri_slow5_pending_t *d, ri_sig_t *s, int no_sig_filter, uint32_t max_sig_len)
{
	slow5_rec_t *rec = d->rec;
	uint32_t max_out = ri_sig_materialization_cap(max_sig_len, rec->len_raw_signal);
	float *sigF = s->sig;
	uint32_t l_sig = 0;
	float pa = 0.0f;
	float scale = rec->range / rec->digitisation;
	for (uint64_t i = 0; i < rec->len_raw_signal; ++i) {
		pa = (rec->raw_signal[i] + rec->offset) * scale;
		if (no_sig_filter || (pa > 30.0f && pa < 200.0f)) {
			sigF[l_sig++] = pa;
			if (l_sig >= max_out) break;
		}
	}
	s->l_sig = l_sig;
	slow5_rec_free(rec);
	d->rec = NULL;
}
#endif

void ri_read_sig(ri_sig_file_t* fp, ri_sig_t* s, int io_n_threads, int no_sig_filter){

	assert(fp->cur_read < fp->num_read);

	#ifndef NHDF5RH
	if(fp->fp) ri_read_sig_fast5(fp, s, no_sig_filter);
	#endif
	#ifndef NPOD5RH
	if(fp->pp) ri_read_sig_pod5(fp, s, no_sig_filter);
	#endif
	#ifndef NSLOW5RH
	if(fp->sp) ri_read_sig_slow5(fp, s, no_sig_filter);
	#endif
}