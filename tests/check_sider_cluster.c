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
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <check.h>
#include "check_sider.h"

#include "../src/abnormal.h"
#include "../src/wrapper.h"
#include "../src/utils.h"
#include "../src/set.h"
#include "../src/db.h"
#include "../src/cluster.h"

#define QUERY_COLUMNS 5

/*
 * What merge-call keeps from each clustered alignment, for
 * the tests whose clustering rows are written by hand: An
 * alignment is a parental gene mate when it and its mate at
 * the cluster gene are both primary, the two reads of the
 * pair, and the mate is not clipped
 */
void
fill_clustering (sqlite3 *db)
{
	const char sql[] =
		"UPDATE clustering SET\n"
		"	source_id = (SELECT source_id FROM alignment WHERE id = alignment_id),\n"
		"	qname = (SELECT qname FROM alignment WHERE id = alignment_id),\n"
		"	mapq = (SELECT mapq FROM alignment WHERE id = alignment_id),\n"
		"	start = (SELECT pos FROM alignment WHERE id = alignment_id),\n"
		"	end = (\n"
		"		SELECT CASE WHEN rlen <= 0 THEN pos ELSE pos + rlen - 1 END\n"
		"		FROM alignment WHERE id = alignment_id),\n"
		"	pgmate = EXISTS (\n"
		"		SELECT 1\n"
		"		FROM alignment AS a\n"
		"		INNER JOIN cluster AS cl\n"
		"			ON cl.id = clustering.cluster_id\n"
		"				AND cl.sid = clustering.cluster_sid\n"
		"		INNER JOIN alignment AS m\n"
		"			ON m.qname = a.qname AND m.source_id = a.source_id\n"
		"		INNER JOIN overlapping AS o\n"
		"			ON o.alignment_id = m.id\n"
		"		INNER JOIN exon AS e\n"
		"			ON e.id = o.exon_id AND e.gene_name = cl.gene_name\n"
		"		WHERE a.id = clustering.alignment_id\n"
		"			AND m.id != a.id\n"
		"			AND (a.flag & 0x900) = 0\n"
		"			AND (m.flag & 0xC0) != (a.flag & 0xC0)\n"
		"			AND (m.flag & 0x900) = 0\n"
		"			AND m.cigar NOT GLOB '*[SH]*')\n"
		"WHERE EXISTS (SELECT 1 FROM alignment WHERE id = alignment_id)";

	db_exec (db, sql);
}

static sqlite3 *
create_db (char *db_path)
{
	int fd;

	fd = xmkstemp (db_path);
	close (fd);

	return db_create (db_path);
}

static void
populate_db (sqlite3 *db)
{
	// Database dump
	static const char schema[] =
		"BEGIN TRANSACTION;\n"
		"INSERT INTO exon VALUES (1,'gene1','chr11',1,3000,'+','eg1','ee1');\n"
		"INSERT INTO exon VALUES (2,'gene2','chr12',1,3000,'-','eg2','ee2');\n"
		"INSERT INTO alignment VALUES(1,'id1',66,'chr11',1000,60,'100M',101,101,'chr1',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(2,'id1',66,'chr1',1000,60,'100M',101,101,'chr1',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(3,'id2',66,'chr11',1050,60,'100M',101,101,'chr1',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(4,'id2',66,'chr1',1050,60,'100M',101,101,'chr1',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(5,'id3',66,'chr11',1300,60,'100M',101,101,'chr1',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(6,'id3',66,'chr1',1300,60,'100M',101,101,'chr1',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(7,'id4',66,'chr11',2000,60,'100M',101,101,'chr1',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(8,'id4',66,'chr1',2000,60,'100M',101,101,'chr1',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(9,'id5',66,'chr11',2500,60,'100M',101,101,'chr1',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(10,'id5',66,'chr1',2500,60,'100M',101,101,'chr1',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(11,'id6',66,'chr11',2560,60,'100M',101,101,'chr1',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(12,'id6',66,'chr1',2560,60,'100M',101,101,'chr1',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(13,'id7',66,'chr12',1000,60,'100M',101,101,'chr2',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(14,'id7',66,'chr2',1000,60,'100M',101,101,'chr2',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(15,'id8',66,'chr12',1050,60,'100M',101,101,'chr2',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(16,'id8',66,'chr2',1050,60,'100M',101,101,'chr2',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(17,'id9',66,'chr12',1300,60,'100M',101,101,'chr2',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(18,'id9',66,'chr2',1300,60,'100M',101,101,'chr2',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(19,'id10',66,'chr12',2000,60,'100M',101,101,'chr2',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(20,'id10',66,'chr2',2000,60,'100M',101,101,'chr2',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(21,'id11',66,'chr12',2500,60,'100M',101,101,'chr2',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(22,'id11',66,'chr2',2500,60,'100M',101,101,'chr2',1,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES(23,'id12',66,'chr12',2560,60,'100M',101,101,'chr2',1,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES(24,'id12',66,'chr2',2560,60,'100M',101,101,'chr2',1,2,1,'*','*');\n"
		"INSERT INTO overlapping VALUES(1,1,1,100);\n"
		"INSERT INTO overlapping VALUES(1,3,1,100);\n"
		"INSERT INTO overlapping VALUES(1,5,1,100);\n"
		"INSERT INTO overlapping VALUES(1,7,1,100);\n"
		"INSERT INTO overlapping VALUES(1,9,1,100);\n"
		"INSERT INTO overlapping VALUES(1,11,1,100);\n"
		"INSERT INTO overlapping VALUES(2,13,1,100);\n"
		"INSERT INTO overlapping VALUES(2,15,1,100);\n"
		"INSERT INTO overlapping VALUES(2,17,1,100);\n"
		"INSERT INTO overlapping VALUES(2,19,1,100);\n"
		"INSERT INTO overlapping VALUES(2,21,1,100);\n"
		"INSERT INTO overlapping VALUES(2,23,1,100);\n"
		"COMMIT;";

	db_exec (db, schema);
}

static sqlite3_stmt *
prepare_query_stmt (sqlite3 *db)
{
	const char sql[] =
		"SELECT cluster_id, cluster_sid, alignment_id, label, neighbors\n"
		"FROM clustering ORDER BY cluster_id ASC";
	return db_prepare (db, sql);
}

static void
test_cluster (int (*true_positive)[QUERY_COLUMNS], int support)
{
	char db_file[] = "/tmp/ponga.db.XXXXXX";

	sqlite3 *db = NULL;
	sqlite3_stmt *cluster_stmt = NULL;
	sqlite3_stmt *clustering_stmt = NULL;
	sqlite3_stmt *blacklist_stmt = NULL;
	sqlite3_stmt *overlapping_blacklist_stmt = NULL;
	sqlite3_stmt *search_stmt = NULL;

	Blacklist *blacklist = NULL;
	ChrStd *cs = NULL;

	Set *blacklist_chr = set_new (NULL);

	int eps = 500;
	int min_pts = 3;
	int distance = 10000;
	int padding = 0;
	int i = 0;
	int j = 0;

	db = create_db (db_file);
	cluster_stmt = db_prepare_cluster_stmt (db);
	clustering_stmt = db_prepare_clustering_stmt (db);
	blacklist_stmt = db_prepare_blacklist_stmt (db);
	overlapping_blacklist_stmt =
		db_prepare_overlapping_blacklist_stmt (db);

	cs = chr_std_new ();
	blacklist = blacklist_new (blacklist_stmt,
			overlapping_blacklist_stmt, cs);

	// Populate database
	populate_db (db);

	// RUN
	cluster (cluster_stmt, clustering_stmt, eps, min_pts, distance,
			support, blacklist_chr, blacklist, padding);

	// Let's get the clustering table values
	search_stmt = prepare_query_stmt (db);

	/* TIME TO TEST */
	for (i = 0; db_step (search_stmt) == SQLITE_ROW; i++)
		for (j = 0; j < QUERY_COLUMNS; j++)
			ck_assert_int_eq (db_column_int (search_stmt, j),
					true_positive[i][j]);

	db_finalize (cluster_stmt);
	db_finalize (clustering_stmt);
	db_finalize (blacklist_stmt);
	db_finalize (overlapping_blacklist_stmt);
	db_finalize (search_stmt);
	db_close (db);

	set_free (blacklist_chr);
	chr_std_free (cs);
	blacklist_free (blacklist);

	xunlink (db_file);
}

START_TEST (test_cluster_without_genotype_support)
{
	// True positive
	int true_positive[][QUERY_COLUMNS] = {
		{1, 1, 2, 3, 3},
		{1, 1, 4, 3, 3},
		{1, 1, 6, 3, 3},
		{2, 1, 8, 2, 2},
		{2, 1, 10, 3, 3},
		{2, 1, 12, 2, 2},
		{3, 1, 14, 3, 3},
		{3, 1, 16, 3, 3},
		{3, 1, 18, 3, 3},
		{4, 1, 20, 2, 2},
		{4, 1, 22, 3, 3},
		{4, 1, 24, 2, 2}
	};

	int support = 1;

	test_cluster (true_positive, support);
}
END_TEST

START_TEST (test_cluster_with_genotype_support)
{
	// True positive
	int true_positive[][QUERY_COLUMNS] = {
		{1, 1, 2, 3, 3},
		{1, 1, 4, 3, 3},
		{1, 1, 6, 3, 3},
		{1, 2, 2, 3, 3},
		{1, 2, 4, 3, 3},
		{1, 2, 6, 3, 3},
		{2, 1, 8, 2, 2},
		{2, 1, 10, 3, 3},
		{2, 1, 12, 2, 2},
		{2, 2, 8, 2, 2},
		{2, 2, 10, 3, 3},
		{2, 2, 12, 2, 2},
		{3, 1, 14, 3, 3},
		{3, 1, 16, 3, 3},
		{3, 1, 18, 3, 3},
		{3, 2, 14, 3, 3},
		{3, 2, 16, 3, 3},
		{3, 2, 18, 3, 3},
		{4, 1, 20, 2, 2},
		{4, 1, 22, 3, 3},
		{4, 1, 24, 2, 2},
		{4, 2, 20, 2, 2},
		{4, 2, 22, 3, 3},
		{4, 2, 24, 2, 2}
	};

	int support = 2;

	test_cluster (true_positive, support);
}
END_TEST

static int
run_cluster_count (int populate, const char *sql, int support,
		const char **black_chr, const char *count_sql, int *count)
{
	char db_file[] = "/tmp/ponga.db.XXXXXX";
	sqlite3 *db = create_db (db_file);
	sqlite3_stmt *cluster_stmt = db_prepare_cluster_stmt (db);
	sqlite3_stmt *clustering_stmt = db_prepare_clustering_stmt (db);
	sqlite3_stmt *blacklist_stmt = db_prepare_blacklist_stmt (db);
	sqlite3_stmt *overlapping_blacklist_stmt =
		db_prepare_overlapping_blacklist_stmt (db);
	ChrStd *cs = chr_std_new ();
	Blacklist *blacklist = blacklist_new (blacklist_stmt,
			overlapping_blacklist_stmt, cs);
	Set *blacklist_chr = set_new_full (str_hash, str_equal, NULL);
	int num = 0;

	if (populate)
		populate_db (db);

	if (sql != NULL)
		db_exec (db, sql);

	for (; black_chr != NULL && *black_chr != NULL; black_chr++)
		set_insert (blacklist_chr, *black_chr);

	num = cluster (cluster_stmt, clustering_stmt, 500, 3, 10000,
			support, blacklist_chr, blacklist, 0);

	// A count over the result
	if (count_sql != NULL)
		{
			sqlite3_stmt *count_stmt = db_prepare (db, count_sql);
			ck_assert_int_eq (db_step (count_stmt), SQLITE_ROW);
			*count = db_column_int (count_stmt, 0);
			db_finalize (count_stmt);
		}

	db_finalize (cluster_stmt);
	db_finalize (clustering_stmt);
	db_finalize (blacklist_stmt);
	db_finalize (overlapping_blacklist_stmt);
	db_close (db);
	set_free (blacklist_chr);
	chr_std_free (cs);
	blacklist_free (blacklist);
	xunlink (db_file);

	return num;
}

static int
run_cluster (int populate, const char *sql, int support, const char **black_chr)
{
	return run_cluster_count (populate, sql, support, black_chr, NULL, NULL);
}

START_TEST (test_cluster_overlapped_genes)
{
	/*
	* gene3 overlaps gene1, at the other strand, and every
	* alignment at gene1 overlaps its exon too. Each gene is
	* clustered apart, so the two clusters of gene1 at chr1
	* have their twins for gene3 - and each cluster must keep
	* the name of the gene it was clustered for
	*/
	const char sql[] =
		"INSERT INTO exon VALUES (3,'gene3','chr11',500,4000,'-','eg3','ee3');\n"
		"INSERT INTO overlapping\n"
		"	SELECT 3, alignment_id, pos, len\n"
		"	FROM overlapping\n"
		"	WHERE exon_id = 1";

	const char *genes[] = {"gene1", "gene2", "gene3"};
	char *count_sql = NULL;
	int count = 0;
	int i = 0;

	for (i = 0; i < 3; i++)
		{
			xasprintf (&count_sql,
					"SELECT COUNT(*) FROM cluster WHERE gene_name = '%s'",
					genes[i]);

			ck_assert_int_eq (run_cluster_count (1, sql, 1, NULL,
						count_sql, &count), 6);
			ck_assert_int_eq (count, 2);

			xfree (count_sql);
		}
}
END_TEST

START_TEST (test_cluster_kept_values)
{
	/*
	* Reads at chr1 and their mates at the exons of 'gene1'
	* (chr5). Only q1 and q7 - at another sample - count as
	* parental gene mates (pgmate):
	* - q2: the mate is clipped;
	* - q3: a supplementary alignment of the mate;
	* - q4: the mate is outside the exons: Not clustered;
	* - q5: the mate is at another gene: Not clustered for 'gene1';
	* - q6: the other piece of the same read, a split read;
	* - q8: the read at chr1 is a supplementary piece
	* The reclustering by the genotype support (2) leaves q7
	* out, and must keep the values of the others
	*/
	const char sql[] =
		"INSERT INTO exon VALUES (1,'gene1','chr5',100,300,'+','eg1','ee1');\n"
		"INSERT INTO exon VALUES (2,'gene1','chr5',500,700,'+','eg1','ee2');\n"
		"INSERT INTO exon VALUES (3,'gene2','chr5',2000,2300,'+','eg2','ee3');\n"
		"INSERT INTO alignment VALUES (1,'q1',97,'chr1',50,30,'100M',100,100,'chr5',150,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (2,'q1',145,'chr5',150,60,'100M',100,100,'chr1',50,10,1,'*','*');\n"
		"INSERT INTO alignment VALUES (3,'q2',97,'chr1',55,60,'100M',100,100,'chr5',150,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (4,'q2',145,'chr5',150,60,'90M10S',100,90,'chr1',55,10,1,'*','*');\n"
		"INSERT INTO alignment VALUES (5,'q3',97,'chr1',60,60,'100M',100,100,'chr5',150,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (6,'q3',2193,'chr5',150,60,'100M',100,100,'chr1',60,14,1,'*','*');\n"
		"INSERT INTO alignment VALUES (7,'q4',97,'chr1',65,60,'100M',100,100,'chr5',350,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (8,'q4',145,'chr5',350,60,'100M',100,100,'chr1',65,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (9,'q5',97,'chr1',70,60,'100M',100,100,'chr5',2100,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (10,'q5',145,'chr5',2100,60,'100M',100,100,'chr1',70,10,1,'*','*');\n"
		"INSERT INTO alignment VALUES (11,'q6',97,'chr1',75,60,'76M24S',100,76,'chr1',400,2,1,'*','*');\n"
		"INSERT INTO alignment VALUES (12,'q6',2145,'chr5',150,60,'76H24M',24,24,'chr1',400,14,1,'*','*');\n"
		"INSERT INTO alignment VALUES (13,'q7',97,'chr1',80,60,'100M',100,100,'chr5',550,2,2,'*','*');\n"
		"INSERT INTO alignment VALUES (14,'q7',145,'chr5',550,60,'100M',100,100,'chr1',80,10,2,'*','*');\n"
		"INSERT INTO alignment VALUES (15,'q8',2147,'chr1',85,60,'76H24M',24,24,'chr5',600,6,1,'*','*');\n"
		"INSERT INTO alignment VALUES (16,'q8',99,'chr5',520,60,'76M24S',100,76,'chr5',600,8,1,'*','*');\n"
		"INSERT INTO alignment VALUES (17,'q8',147,'chr5',600,60,'100M',100,100,'chr5',520,8,1,'*','*');\n"
		"INSERT INTO overlapping VALUES (1,2,150,100);\n"
		"INSERT INTO overlapping VALUES (1,4,150,90);\n"
		"INSERT INTO overlapping VALUES (1,6,150,100);\n"
		"INSERT INTO overlapping VALUES (3,10,2100,100);\n"
		"INSERT INTO overlapping VALUES (1,12,150,24);\n"
		"INSERT INTO overlapping VALUES (2,14,550,100);\n"
		"INSERT INTO overlapping VALUES (2,16,520,76);\n"
		"INSERT INTO overlapping VALUES (2,17,600,100);";

	/*
	* alignment_id, source_id, qname, mapq, pgmate, start
	* and end of the clustered reads
	*/
	const char count_fmt[] =
		"SELECT group_concat(v, ' ') = %s\n"
		"FROM (\n"
		"	SELECT alignment_id || ',' || source_id || ',' || qname || ','\n"
		"		|| mapq || ',' || pgmate || ',' || start || ',' || end AS v\n"
		"	FROM clustering\n"
		"	WHERE cluster_sid = %d\n"
		"	ORDER BY alignment_id)";

	const char expected_sid1[] =
		"'1,1,q1,30,1,50,149 3,1,q2,60,0,55,154 5,1,q3,60,0,60,159 "
		"11,1,q6,60,0,75,150 13,2,q7,60,1,80,179 15,1,q8,60,0,85,108'";

	const char expected_sid2[] =
		"'1,1,q1,30,1,50,149 3,1,q2,60,0,55,154 5,1,q3,60,0,60,159 "
		"11,1,q6,60,0,75,150 15,1,q8,60,0,85,108'";

	char *query = NULL;
	int count = 0;

	// Clustering
	xasprintf (&query, count_fmt, expected_sid1, 1);
	ck_assert_int_eq (run_cluster_count (0, sql, 2, NULL, query, &count), 1);
	ck_assert_int_eq (count, 1);
	xfree (query);

	// Reclustering
	xasprintf (&query, count_fmt, expected_sid2, 2);
	ck_assert_int_eq (run_cluster_count (0, sql, 2, NULL, query, &count), 1);
	ck_assert_int_eq (count, 1);
	xfree (query);
}
END_TEST

START_TEST (test_cluster_none)
{
	// No abnormal alignment: No cluster
	ck_assert_int_eq (run_cluster (0, NULL, 1, NULL), 0);

	// No source reaches the genotype support
	ck_assert_int_eq (run_cluster (1, NULL, 100, NULL), 0);

	// All clusters at blacklisted chromosomes
	const char *black_chr[] = {"chr1", "chr2", NULL};
	ck_assert_int_eq (run_cluster (1, NULL, 1, black_chr), 0);

	// All passing filters: Two clusters at chr1 and two at chr2
	ck_assert_int_eq (run_cluster (1, NULL, 1, NULL), 4);

	// The parental genes moved to chr1: The clusters there are
	// closer than the minimum distance, only the chr2 ones pass
	ck_assert_int_eq (run_cluster (1, "UPDATE exon SET chr = 'chr1'", 1, NULL), 2);
}
END_TEST

Suite *
make_cluster_suite (void)
{
	Suite *s;
	TCase *tc_core;

	s = suite_create ("Cluster");

	/* Core test case */
	tc_core = tcase_create ("Core");

	tcase_add_test (tc_core, test_cluster_without_genotype_support);
	tcase_add_test (tc_core, test_cluster_with_genotype_support);
	tcase_add_test (tc_core, test_cluster_none);
	tcase_add_test (tc_core, test_cluster_overlapped_genes);
	tcase_add_test (tc_core, test_cluster_kept_values);
	suite_add_tcase (s, tc_core);

	return s;
}
