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

#ifndef DB_H
#define DB_H

#include <stdlib.h>
#include <stdint.h>
#include <sqlite3.h>

/* Database schema version */
#define DB_SCHEMA_MAJOR_VERSION 0
#define DB_SCHEMA_MINOR_VERSION 22

#define DB_DEFAULT_CACHE_SIZE 2000

/*
 * How long to wait for a locked database before giving
 * up, in milliseconds. It can be changed by the
 * environment variable SIDER_BUSY_TIMEOUT
 */
#define DB_DEFAULT_BUSY_TIMEOUT 60000
#define DB_BUSY_TIMEOUT_ENV     "SIDER_BUSY_TIMEOUT"

/* Low-level functions */

sqlite3 *      db_open (const char *path, int flags);
int            db_is_sider (const char *path);
int            db_busy_timeout (void);
void           db_close (sqlite3 *db);

void           db_exec (sqlite3 *db, const char *sql);
sqlite3_stmt * db_prepare (sqlite3 *db, const char *sql);

int            db_step (sqlite3_stmt *stmt);
void           db_finalize (sqlite3_stmt *stmt);

void           db_reset (sqlite3_stmt *stmt);
void           db_clear_bindings (sqlite3_stmt *stmt);

void           db_bind_int (sqlite3_stmt *stmt, int i, int value);
void           db_bind_int64 (sqlite3_stmt *stmt, int i, int64_t value);
void           db_bind_double (sqlite3_stmt *stmt, int i, double value);
void           db_bind_text (sqlite3_stmt *stmt, int i, const char *value);
void           db_bind_null (sqlite3_stmt *stmt, int i);

int            db_column_int (sqlite3_stmt *stmt, int i);
int64_t        db_column_int64 (sqlite3_stmt *stmt, int i);
double         db_column_double (sqlite3_stmt *stmt, int i);
const char   * db_column_text (sqlite3_stmt *stmt, int i);

/* database interface  */

sqlite3 * db_create            (const char *path);
sqlite3 * db_connect           (const char *path);
void      db_cache_size        (sqlite3 *db, size_t size);
void      db_begin_transaction (sqlite3 *db);
void      db_end_transaction   (sqlite3 *db);

sqlite3_stmt * db_prepare_exon_stmt (sqlite3 *db);
void db_insert_exon (sqlite3_stmt *stmt, int id, const char *gene_name,
		const char *chr, long start, long end, const char *strand, const char *ensg,
		const char *ense);

sqlite3_stmt *db_prepare_batch_stmt (sqlite3 *db);
void db_insert_batch (sqlite3_stmt *stmt, int id,
		const char *timestamp);

sqlite3_stmt * db_prepare_source_stmt (sqlite3 *db);
void db_insert_source (sqlite3_stmt *stmt, int id,
		int batch_id, const char *path, const char *header_md5);

sqlite3_stmt * db_prepare_alignment_stmt (sqlite3 *db);
void db_insert_alignment (sqlite3_stmt *stmt, int id, const char *name,
		int flag, const char *chr, long pos, int mapq, const char *cigar, int qlen,
		int rlen, const char *chr_next, long pos_next, int type, int source_id,
		const char *seq, const char *qual);

sqlite3_stmt * db_prepare_overlapping_stmt (sqlite3 *db);
void db_insert_overlapping (sqlite3_stmt *stmt, int exon_id,
	int alignment_id, long pos, long len);

sqlite3_stmt * db_prepare_clustering_stmt (sqlite3 *db);
void db_insert_clustering (sqlite3_stmt *stmt, int cluster_id, int cluster_sid,
		int alignment_id, int label, int neighbors, int source_id,
		const char *qname, int mapq, int pgmate, long start, long end);

sqlite3_stmt * db_prepare_cluster_stmt (sqlite3 *db);
void db_insert_cluster (sqlite3_stmt *stmt, int id, int sid, const char *chr,
		long start, long end, const char *gene_name, int filter);

sqlite3_stmt * db_prepare_blacklist_stmt (sqlite3 *db);
void db_insert_blacklist (sqlite3_stmt *stmt, int id, const char *name,
		const char *chr, long start, long end);

sqlite3_stmt * db_prepare_overlapping_blacklist_stmt (sqlite3 *db);
void db_insert_overlapping_blacklist (sqlite3_stmt *stmt, int blacklist_id,
	int cluster_id, int cluster_sid, long pos, long len);

sqlite3_stmt * db_prepare_cluster_merging_stmt (sqlite3 *db);
void db_insert_cluster_merging (sqlite3_stmt *stmt, int retrocopy_id,
		int cluster_id, int cluster_sid);

sqlite3_stmt * db_prepare_retrocopy_stmt (sqlite3 *db);
void db_insert_retrocopy (sqlite3_stmt *stmt, int id, const char *chr, long window_start,
		long window_end, const char *parental_gene_name, int level, long insertion_point,
		int insertion_point_type, double orientation_rho, double orientation_p_value,
		long breakpoint_left, int breakpoint_left_sr, long breakpoint_right,
		int breakpoint_right_sr, int polya_len, int polya_lower_bound,
		const char *polya_strand, int polya_sr);

sqlite3_stmt * db_prepare_junction_stmt (sqlite3 *db);
void db_insert_junction (sqlite3_stmt *stmt, int retrocopy_id,
		int exon_id1, int exon_id2, int reads);

sqlite3_stmt * db_prepare_insertion_stmt (sqlite3 *db);
void db_insert_insertion (sqlite3_stmt *stmt, int retrocopy_id,
		long five_prime_pos, int five_prime_exon_id, int five_prime_sr,
		long three_prime_pos, int three_prime_exon_id, int three_prime_sr,
		int len, const char *seq, const char *left_seq, const char *right_seq);

sqlite3_stmt * db_prepare_evidence_stmt (sqlite3 *db);
void db_insert_evidence (sqlite3_stmt *stmt, int retrocopy_id,
		int alignment_id, int role);

sqlite3_stmt * db_prepare_intron_retention_stmt (sqlite3 *db);
void db_insert_intron_retention (sqlite3_stmt *stmt, int retrocopy_id,
		int source_id, const char *gene_name, const char *chr, long start,
		long end, int exon_id_left, int exon_id_right, int reads);

sqlite3_stmt * db_prepare_genotype_stmt (sqlite3 *db);
void db_insert_genotype (sqlite3_stmt *stmt, int source_id, int retrocopy_id, int reference_depth,
		int alternate_depth, double ho_ref_likelihood, double he_likelihood, double ho_alt_likelihood);

#endif /* db.h */
