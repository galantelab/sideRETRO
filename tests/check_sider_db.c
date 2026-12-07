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

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <time.h>
#include <pthread.h>
#include <check.h>
#include "check_sider.h"

#include "../src/utils.h"
#include "../src/wrapper.h"
#include "../src/db.h"

static sqlite3 *
create_db (char *path)
{
	int fd = xmkstemp (path);
	close (fd);
	return db_open (path,
			SQLITE_OPEN_CREATE|SQLITE_OPEN_READWRITE);
}

START_TEST (test_db_open)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db = create_db (db_path);
	db_close (db);

	db = db_open (db_path, SQLITE_OPEN_READWRITE);
	ck_assert (db != NULL);
	db_close (db);

	xunlink (db_path);
}
END_TEST

START_TEST (test_db_open_abort)
{
	db_open ("it-must-not-exist", SQLITE_OPEN_READWRITE);
}
END_TEST

START_TEST (test_db_close_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READONLY);
	db_prepare (db, "HEY, CREATE PLEASE TABLE ponga (id INTEGER)");
	db_close (db);
}
END_TEST

START_TEST (test_db_exec)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db = create_db (db_path);

	db_exec (db, "CREATE TABLE ponga (id INTEGER)");

	db_close (db);
	xunlink (db_path);
}
END_TEST

START_TEST (test_db_exec_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READONLY);
	db_exec (db, "HEY, CREATE PLEASE TABLE ponga (id INTEGER)");
}
END_TEST

START_TEST (test_db_prepare)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db = create_db (db_path);

	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");

	db_step (stmt);

	db_finalize (stmt);
	db_close (db);
	xunlink (db_path);
}
END_TEST

START_TEST (test_db_prepare_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READONLY);
	db_prepare (db, "HEY, CREATE PLEASE TABLE ponga (id INTEGER)");
}
END_TEST

START_TEST (test_db_step_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");
	db_step (stmt);
	db_step (stmt);
}
END_TEST

START_TEST (test_db_reset_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");
	db_step (stmt);
	sqlite3_step (stmt);
	db_reset (stmt);
}
END_TEST

START_TEST (test_db_bind_int_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");
	db_bind_int (stmt, 10, 66);
}
END_TEST

START_TEST (test_db_bind_int64_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");
	db_bind_int64 (stmt, 10, 666666666666);
}
END_TEST

START_TEST (test_db_bind_double_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");
	db_bind_double (stmt, 10, 66.66);
}
END_TEST

START_TEST (test_db_bind_text_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	sqlite3_stmt *stmt = db_prepare (db,
			"CREATE TABLE ponga (id INTEGER)");
	db_bind_text (stmt, 10, "It must fail");
}
END_TEST

START_TEST (test_db_column_int_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	db_exec (db, "CREATE TABLE ponga (i INTEGER, t TEXT, d REAL)");
	db_exec (db, "INSERT INTO ponga (i,t,d) VALUES (1, \"ponga\", 66.66)");
	sqlite3_stmt *stmt = db_prepare (db,
			"SELECT * FROM ponga");
	db_step (stmt);
	db_column_int (stmt, 1);
}
END_TEST

START_TEST (test_db_column_int64_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	db_exec (db, "CREATE TABLE ponga (i INTEGER, t TEXT, d REAL)");
	db_exec (db, "INSERT INTO ponga (i,t,d) VALUES (1, \"ponga\", 66.66)");
	sqlite3_stmt *stmt = db_prepare (db,
			"SELECT * FROM ponga");
	db_step (stmt);
	db_column_int64 (stmt, 1);
}
END_TEST

START_TEST (test_db_column_double_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	db_exec (db, "CREATE TABLE ponga (i INTEGER, t TEXT, d REAL)");
	db_exec (db, "INSERT INTO ponga (i,t,d) VALUES (1, \"ponga\", 66.66)");
	sqlite3_stmt *stmt = db_prepare (db,
			"SELECT * FROM ponga");
	db_step (stmt);
	db_column_double (stmt, 1);
}
END_TEST

START_TEST (test_db_column_text_abort)
{
	sqlite3 *db = db_open (":memory:", SQLITE_OPEN_READWRITE);
	db_exec (db, "CREATE TABLE ponga (i INTEGER, t TEXT, d REAL)");
	db_exec (db, "INSERT INTO ponga (i,t,d) VALUES (1, \"ponga\", 66.66)");
	sqlite3_stmt *stmt = db_prepare (db,
			"SELECT * FROM ponga");
	db_step (stmt);
	db_column_text (stmt, 0);
}
END_TEST

START_TEST (test_db_schema)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db = create_db (db_path);
	db_close (db);

	db = db_create (db_path);

	sqlite3_stmt *batch_stmt = db_prepare_batch_stmt (db);
	sqlite3_stmt *source_stmt = db_prepare_source_stmt (db);
	sqlite3_stmt *exon_stmt = db_prepare_exon_stmt (db);
	sqlite3_stmt *alignment_stmt = db_prepare_alignment_stmt (db);
	sqlite3_stmt *overlapping_stmt = db_prepare_overlapping_stmt (db);
	sqlite3_stmt *clustering_stmt = db_prepare_clustering_stmt (db);
	sqlite3_stmt *cluster_stmt = db_prepare_cluster_stmt (db);
	sqlite3_stmt *overlapping_blacklist_stmt =
		db_prepare_overlapping_blacklist_stmt (db);
	sqlite3_stmt *blacklist_stmt = db_prepare_blacklist_stmt (db);
	sqlite3_stmt *cluster_merge_stmt = db_prepare_cluster_merging_stmt (db);
	sqlite3_stmt *retrocopy_stmt = db_prepare_retrocopy_stmt (db);
	sqlite3_stmt *genotype_stmt = db_prepare_genotype_stmt (db);

	db_cache_size (db, DB_DEFAULT_CACHE_SIZE - 1);
	db_begin_transaction (db);

	db_insert_batch (batch_stmt, 1, "2019-02-31");
	db_insert_source (source_stmt, 1, 1, "ponga.bam", "d41d8cd98f00b204e9800998ecf8427e");
	db_insert_exon (exon_stmt, 1, "PONGA", "chr1", 1, 200, "+",
			"ENSG000666", "ENSE000666");
	db_insert_alignment (alignment_stmt, 1, "run1", 99, "chr1", 1, 20,
			"101M", 101, 101, "chr1", 200, 0, 1, "*", "*");
	db_insert_overlapping (overlapping_stmt, 1, 1, 1, 101);
	db_insert_clustering (clustering_stmt, 1, 1, 1, 0, 1, 1, "run1", 20, 0, 1, 101);
	db_insert_cluster (cluster_stmt, 1, 1, "chr1", 1, 101, "PONGA", 1);
	db_insert_blacklist (blacklist_stmt, 1, "blackponga", "chr1", 1, 200);
	db_insert_overlapping_blacklist (overlapping_blacklist_stmt, 1, 1, 1, 1, 101);
	db_insert_cluster_merging (cluster_merge_stmt, 1, 1, 1);
	db_insert_retrocopy (retrocopy_stmt, 1, "chr1", 1, 200, "ponga1/ponga2",
			12, 100, 1, -0.87, 0.00001, 109, 3, 100, 2, 25, 0, "+", 4);
	db_insert_genotype (genotype_stmt, 1, 1, 10, 10, -533.23, -23.67, -123.49);

	db_end_transaction (db);

	db_finalize (batch_stmt);
	db_finalize (source_stmt);
	db_finalize (exon_stmt);
	db_finalize (alignment_stmt);
	db_finalize (overlapping_stmt);
	db_finalize (clustering_stmt);
	db_finalize (cluster_stmt);
	db_finalize (blacklist_stmt);
	db_finalize (overlapping_blacklist_stmt);
	db_finalize (cluster_merge_stmt);
	db_finalize (retrocopy_stmt);
	db_finalize (genotype_stmt);
	db_close (db);
	xunlink (db_path);
}
END_TEST

START_TEST (test_db_busy_timeout_env)
{
	unsetenv (DB_BUSY_TIMEOUT_ENV);
	ck_assert_int_eq (db_busy_timeout (), DB_DEFAULT_BUSY_TIMEOUT);

	setenv (DB_BUSY_TIMEOUT_ENV, "500", 1);
	ck_assert_int_eq (db_busy_timeout (), 500);

	setenv (DB_BUSY_TIMEOUT_ENV, "0", 1);
	ck_assert_int_eq (db_busy_timeout (), 0);

	// Invalid values fall back to the default
	setenv (DB_BUSY_TIMEOUT_ENV, "ponga", 1);
	ck_assert_int_eq (db_busy_timeout (), DB_DEFAULT_BUSY_TIMEOUT);

	setenv (DB_BUSY_TIMEOUT_ENV, "-1", 1);
	ck_assert_int_eq (db_busy_timeout (), DB_DEFAULT_BUSY_TIMEOUT);

	setenv (DB_BUSY_TIMEOUT_ENV, "10s", 1);
	ck_assert_int_eq (db_busy_timeout (), DB_DEFAULT_BUSY_TIMEOUT);

	unsetenv (DB_BUSY_TIMEOUT_ENV);
}
END_TEST

static void *
release_lock (void *db)
{
	// Hold the lock for a while, then release it
	struct timespec t = {.tv_sec = 0, .tv_nsec = 300000000};
	nanosleep (&t, NULL);

	db_end_transaction (db);
	return NULL;
}

static double
elapsed_ms (const struct timespec *start)
{
	struct timespec end = {};
	clock_gettime (CLOCK_MONOTONIC, &end);
	return (end.tv_sec - start->tv_sec) * 1000.0
		+ (end.tv_nsec - start->tv_nsec) / 1e6;
}

START_TEST (test_db_busy_wait)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db1 = NULL;
	sqlite3 *db2 = NULL;
	pthread_t thread;
	struct timespec start = {};

	// A writer holds the lock: The second one must wait
	// until it is released, instead of failing at once
	setenv (DB_BUSY_TIMEOUT_ENV, "10000", 1);

	db1 = create_db (db_path);
	db2 = db_open (db_path, SQLITE_OPEN_READWRITE);

	db_exec (db1, "CREATE TABLE ponga (id INTEGER)");

	db_begin_transaction (db1);
	db_exec (db1, "INSERT INTO ponga VALUES (1)");

	pthread_create (&thread, NULL, release_lock, db1);

	clock_gettime (CLOCK_MONOTONIC, &start);
	db_begin_transaction (db2);
	ck_assert (elapsed_ms (&start) >= 200);

	db_exec (db2, "INSERT INTO ponga VALUES (2)");
	db_end_transaction (db2);

	pthread_join (thread, NULL);

	db_close (db1);
	db_close (db2);
	xunlink (db_path);
	unsetenv (DB_BUSY_TIMEOUT_ENV);
}
END_TEST

START_TEST (test_db_busy_abort)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db1 = NULL;
	sqlite3 *db2 = NULL;

	// The lock is never released: Give up after the timeout
	setenv (DB_BUSY_TIMEOUT_ENV, "100", 1);

	db1 = create_db (db_path);
	db2 = db_open (db_path, SQLITE_OPEN_READWRITE);

	db_begin_transaction (db1);
	db_begin_transaction (db2);
}
END_TEST

static void
connect_with_schema (const char *update)
{
	char db_path[] = "/tmp/ponga.db.XXXXXX";
	int fd = xmkstemp (db_path);
	sqlite3 *db = NULL;

	close (fd);

	// A database whose schema version differs from
	// the current one must not be used
	db = db_create (db_path);
	db_exec (db, update);
	db_close (db);

	db_connect (db_path);
}

START_TEST (test_db_schema_older_abort)
{
	connect_with_schema ("UPDATE schema SET major_version = 0, minor_version = 1");
}
END_TEST

START_TEST (test_db_schema_newer_abort)
{
	connect_with_schema ("UPDATE schema SET major_version = 99");
}
END_TEST

START_TEST (test_db_schema_missing_abort)
{
	connect_with_schema ("DELETE FROM schema");
}
END_TEST

START_TEST (test_db_is_sider)
{
	char sider_path[] = "/tmp/ponga.db.XXXXXX";
	char other_path[] = "/tmp/ponga.db.XXXXXX";
	char text_path[] = "/tmp/ponga.db.XXXXXX";
	char empty_path[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db = NULL;
	FILE *fp = NULL;

	// A sideRETRO database
	close (xmkstemp (sider_path));
	db = db_create (sider_path);
	db_close (db);
	ck_assert_int_eq (db_is_sider (sider_path), 1);

	// Another SQLite3 database
	db = create_db (other_path);
	db_exec (db, "CREATE TABLE ponga (id INTEGER)");
	db_close (db);
	ck_assert_int_eq (db_is_sider (other_path), 0);

	// Not a database, and an empty file
	fp = xfdopen (xmkstemp (text_path), "w");
	xfprintf (fp, "PONGA\n");
	xfclose (fp);
	ck_assert_int_eq (db_is_sider (text_path), 0);

	close (xmkstemp (empty_path));
	ck_assert_int_eq (db_is_sider (empty_path), 0);

	xunlink (sider_path);
	xunlink (other_path);
	xunlink (text_path);
	xunlink (empty_path);
}
END_TEST

Suite *
make_db_suite (void)
{
	Suite *s;
	TCase *tc_core;
	TCase *tc_abort;

	s = suite_create ("DB");

	/* Core test case */
	tc_core = tcase_create ("Core");

	/* Abort test case */
	tc_abort = tcase_create ("Abort");
	/*tcase_set_tags (tc_abort, "no-valgrind");*/

	tcase_add_test (tc_core, test_db_is_sider);
	tcase_add_test (tc_core, test_db_open);
	tcase_add_test (tc_core, test_db_exec);
	tcase_add_test (tc_core, test_db_prepare);
	tcase_add_test (tc_core, test_db_schema);
	tcase_add_test (tc_core, test_db_busy_timeout_env);
	tcase_add_test (tc_core, test_db_busy_wait);

	tcase_add_exit_test (tc_abort, test_db_open_abort,          EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_close_abort,         EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_exec_abort,          EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_prepare_abort,       EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_step_abort,          EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_reset_abort,         EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_bind_int_abort,      EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_bind_int64_abort,    EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_bind_double_abort,   EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_bind_text_abort,     EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_column_int_abort,    EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_column_int64_abort,  EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_column_double_abort, EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_column_text_abort,   EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_busy_abort,          EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_schema_older_abort,  EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_schema_newer_abort,  EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_db_schema_missing_abort, EXIT_FAILURE);

	suite_add_tcase (s, tc_core);
	suite_add_tcase (s, tc_abort);

	return s;
}
