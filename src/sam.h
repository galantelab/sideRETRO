/*
 * sideRETRO - A pipeline for detecting Somatic Insertion of DE novo RETROcopies
 * Copyright (C) 2019-2026 Thiago L. A. Miller <tmiller@mochsl.org.br>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef SAM_H
#define SAM_H

#include <htslib/sam.h>

/*
 * sam_check_format: The file is a CRAM
 */
#define SAM_CHECK_CRAM 2

int sam_to_bam_fp (FILE *fp, const char *output_file);
int sam_to_bam    (const char *input_file, const char *output_file);
int sam_test_sorted_order (bam_hdr_t *hdr, const char *value);
int sam_check_format (const char *path);
const char * sam_strerror (const char *path, int errnum);
hts_idx_t * sam_load_index (samFile *fp, const char *path);
int sam_index_found (samFile *fp, const char *path);
samFile * sam_open_header (const char *path, const char *cram_reference,
		int threads, bam_hdr_t **hdr);
int sam_cram_reference_found (bam_hdr_t *hdr, const char *cram_reference);
char * sam_header_md5 (bam_hdr_t *hdr);
void sam_set_cram_reference (samFile *fp, const char *path,
		const char *cram_reference);
const char * sam_read_error (samFile *fp);
void sam_set_retry_defaults (void);
void sam_log_retry (void);
int sam_is_s3 (const char *path);
void sam_warn_s3 (int n);
char * sam_check_cram_reference (const char *path);
void sam_warn_cram_reference_index (const char *cram_reference);

#endif /* sam.h */
