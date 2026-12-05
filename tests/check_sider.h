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

#ifndef CHECK_SIDER_H
#define CHECK_SIDER_H

#include <sqlite3.h>

Suite * make_list_suite           (void);
Suite * make_hash_suite           (void);
Suite * make_array_suite          (void);
Suite * make_utils_suite          (void);
Suite * make_sam_suite            (void);
Suite * make_bitree_suite         (void);
Suite * make_ibitree_suite        (void);
Suite * make_str_suite            (void);
Suite * make_db_suite             (void);
Suite * make_chr_suite            (void);
Suite * make_exon_suite           (void);
Suite * make_intron_suite         (void);
Suite * make_abnormal_suite       (void);
Suite * make_gff_suite            (void);
Suite * make_io_suite             (void);
Suite * make_process_sample_suite (void);
Suite * make_dbscan_suite         (void);
Suite * make_cluster_suite        (void);
Suite * make_wrapper_suite        (void);
Suite * make_version_suite        (void);
Suite * make_db_merge_suite       (void);
Suite * make_set_suite            (void);
Suite * make_summary_suite        (void);
Suite * make_tandem_suite         (void);
Suite * make_fault_suite          (void);

/*
 * CRAM files for the tests (check_sider_sam.c): A FASTA
 * reference for the contigs of an alignment file, and
 * the alignment file as a CRAM against it
 */
void write_cram_reference (const char *in, const char *ref, int len, unsigned seed);
void write_cram           (const char *in, const char *cram, const char *ref, int len);

/*
 * The clustering columns merge-call fills from the
 * alignments (check_sider_cluster.c), for the clustering
 * rows written by hand
 */
void fill_clustering (sqlite3 *db);

#ifdef HAVE_LD_WRAP
/*
 * Fault injection (check_sider_fault.c): The next
 * call of the function fails - or the call after
 * 'calls' calls
 */
enum _Fault
{
	FAULT_MALLOC,
	FAULT_CALLOC,
	FAULT_REALLOC,
	FAULT_STRDUP,
	FAULT_POPEN,
	FAULT_PCLOSE,
	FAULT_REGCOMP,
	FAULT_PTHREAD_MUTEX_INIT,
	FAULT_GZCLOSE,
	FAULT_BAM_INIT1,
	FAULT_BAM_DUP1,
	FAULT_BAM_COPY1,
	FAULT_HTS_CLOSE,
	FAULT_SAM_ITR_QUERYI,
	FAULT_HTS_SET_THREADS,
	FAULT_SAM_HDR_WRITE,
	FAULT_HDOPEN,
	FAULT_HTS_HOPEN,
	FAULT_SAM_READ1,
	FAULT_HTS_TEST_FEATURE,
	FAULT_NUM
};

typedef enum _Fault Fault;

void fault_inject       (Fault f);
void fault_inject_after (Fault f, int calls);
#endif
Suite * make_correlation_suite    (void);
Suite * make_bed_suite            (void);
Suite * make_blacklist_suite      (void);
Suite * make_retrocopy_suite      (void);
Suite * make_dedup_suite          (void);
Suite * make_genotype_suite       (void);
Suite * make_fasta_suite          (void);
Suite * make_vcf_suite            (void);
Suite * make_gz_suite             (void);
Suite * make_cigar_suite          (void);

#endif /* check_sider.h */
