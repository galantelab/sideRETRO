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

#include <check.h>
#include <string.h>
#include "check_sider.h"

#include "../src/tandem.h"

static int
find (const char *seq, long from, long to, TandemRepeat *tr)
{
	return tandem_repeat_find (seq, strlen (seq), from, to, tr);
}

START_TEST (test_tandem_dinucleotide)
{
	TandemRepeat tr = {};

	// AC x 8 (16 bases) at offset 4
	const char *seq = "GTTGACACACACACACACACGTTGAGT";

	ck_assert_int_eq (find (seq, 10, 10, &tr), 1);
	ck_assert_int_eq (tr.start, 4);
	ck_assert_int_eq (tr.span, 16);
	ck_assert_int_eq (tr.unit_len, 2);
	ck_assert_str_eq (tr.unit, "AC");

	// It must overlap the range: Before and after it
	ck_assert_int_eq (find (seq, 0, 3, &tr), 0);
	ck_assert_int_eq (find (seq, 20, 26, &tr), 0);

	// The range may cover it only by its edges
	ck_assert_int_eq (find (seq, 0, 4, &tr), 1);
	ck_assert_int_eq (find (seq, 19, 26, &tr), 1);
}
END_TEST

START_TEST (test_tandem_homopolymer)
{
	TandemRepeat tr = {};

	// A run of 12 'A': The unit is 'A', not 'AA' or 'AAA'
	const char *seq = "GCTGAAAAAAAAAAAACGTC";

	ck_assert_int_eq (find (seq, 0, 19, &tr), 1);
	ck_assert_int_eq (tr.start, 4);
	ck_assert_int_eq (tr.span, 12);
	ck_assert_int_eq (tr.unit_len, 1);
	ck_assert_str_eq (tr.unit, "A");
}
END_TEST

START_TEST (test_tandem_min_copies)
{
	TandemRepeat tr = {};

	// TTTTC with 2.6 copies (13 bases): Long enough, but
	// too few copies. Its runs of 'T' are short too
	ck_assert_int_eq (find ("GACGTTTTCTTTTCTTTGCAG", 0, 20, &tr), 0);

	// GCC with 3.67 copies (11 bases): A repeat
	ck_assert_int_eq (find ("ATGGCCGCCGCCGCATGT", 0, 17, &tr), 1);
	ck_assert_int_eq (tr.span, 11);
	ck_assert_str_eq (tr.unit, "GCC");
}
END_TEST

START_TEST (test_tandem_min_span)
{
	TandemRepeat tr = {};

	// TA x 4.5 (9 bases): Enough copies, too short
	ck_assert_int_eq (find ("GCGTATATATATGCG", 0, 14, &tr), 0);

	// TA x 5 (10 bases): A repeat
	ck_assert_int_eq (find ("GCGTATATATATAGCG", 0, 15, &tr), 1);
	ck_assert_int_eq (tr.span, 10);
	ck_assert_str_eq (tr.unit, "TA");
}
END_TEST

START_TEST (test_tandem_longest)
{
	TandemRepeat tr = {};

	// TTCA x 5 (20 bases) and a run of 10 'G': The longest
	// wins, whatever its unit
	const char *seq = "GGGGGGGGGGTTCATTCATTCATTCATTCAC";

	ck_assert_int_eq (find (seq, 0, 30, &tr), 1);
	ck_assert_int_eq (tr.start, 10);
	ck_assert_int_eq (tr.span, 20);
	ck_assert_str_eq (tr.unit, "TTCA");

	// Only the run of 'G' overlaps
	ck_assert_int_eq (find (seq, 0, 5, &tr), 1);
	ck_assert_int_eq (tr.span, 10);
	ck_assert_str_eq (tr.unit, "G");

	// A hexanucleotide: AAGGGT x 3 (18 bases)
	ck_assert_int_eq (find ("CAAGGGTAAGGGTAAGGGTC", 0, 19, &tr), 1);
	ck_assert_int_eq (tr.span, 18);
	ck_assert_str_eq (tr.unit, "AAGGGT");
}
END_TEST

START_TEST (test_tandem_edges)
{
	TandemRepeat tr = {};

	// At the start and at the end of the sequence
	ck_assert_int_eq (find ("CACACACACACAGTTG", 0, 15, &tr), 1);
	ck_assert_int_eq (tr.start, 0);
	ck_assert_int_eq (tr.span, 12);

	ck_assert_int_eq (find ("GTTGCACACACACACA", 0, 15, &tr), 1);
	ck_assert_int_eq (tr.start, 4);
	ck_assert_int_eq (tr.span, 12);

	// A sequence shorter than any repeat, and an empty one
	ck_assert_int_eq (find ("ACGT", 0, 3, &tr), 0);
	ck_assert_int_eq (find ("", 0, 0, &tr), 0);
}
END_TEST

START_TEST (test_tandem_unknown)
{
	TandemRepeat tr = {};

	// Unknown bases are not a repeat, and break one
	ck_assert_int_eq (find ("ACNNNNNNNNNNNNACGT", 0, 17, &tr), 0);
	ck_assert_int_eq (find ("GCACACANCACACAGT", 0, 15, &tr), 0);

	// Neither without repeats at all
	ck_assert_int_eq (find ("ACGTTGCAAGTCCTAGGATC", 0, 19, &tr), 0);
}
END_TEST

START_TEST (test_tandem_unit_copy)
{
	TandemRepeat tr = {};

	// ACGTTGCA at 4, its copy right after it
	const char *after = "TTTTACGTTGCAACGTTGCAGGGG";

	ck_assert_int_eq (tandem_unit_copy (after, strlen (after), 4, 8, 0, 0, &tr), 1);
	ck_assert_int_eq (tr.start, 4);
	ck_assert_int_eq (tr.span, 16);
	ck_assert_int_eq (tr.unit_len, 8);
	ck_assert_str_eq (tr.unit, "ACGTTGCA");

	// The same, from the copy: It is found before
	ck_assert_int_eq (tandem_unit_copy (after, strlen (after), 12, 8, 0, 0, &tr), 1);
	ck_assert_int_eq (tr.start, 4);
	ck_assert_int_eq (tr.span, 16);

	// A gap of 2 bases: The period is 10
	const char *gap = "TTTTACGTTGCAGGACGTTGCATTTT";

	ck_assert_int_eq (tandem_unit_copy (gap, strlen (gap), 4, 8, 1, 0, &tr), 0);
	ck_assert_int_eq (tandem_unit_copy (gap, strlen (gap), 4, 8, 2, 0, &tr), 1);
	ck_assert_int_eq (tr.span, 18);
	ck_assert_int_eq (tr.unit_len, 10);
	ck_assert_str_eq (tr.unit, "ACGTTGCAGG");

	// Overlapped: The unit is shorter than the site
	// (ACGTTGC x 2 and A), period 7
	const char *over = "TTTTACGTTGCACGTTGCATTTT";

	ck_assert_int_eq (tandem_unit_copy (over, strlen (over), 4, 8, 1, 0, &tr), 1);
	ck_assert_int_eq (tr.span, 15);
	ck_assert_int_eq (tr.unit_len, 7);
	ck_assert_str_eq (tr.unit, "ACGTTGC");
}
END_TEST

START_TEST (test_tandem_unit_copy_mismatches)
{
	TandemRepeat tr = {};

	// The copy differs at 1 base, then at 2
	const char *one = "TTTTACGTTGCAACGTAGCAGGGG";
	const char *two = "TTTTACGTTGCAACCTAGCAGGGG";

	ck_assert_int_eq (tandem_unit_copy (one, strlen (one), 4, 8, 0, 0, &tr), 0);
	ck_assert_int_eq (tandem_unit_copy (one, strlen (one), 4, 8, 0, 1, &tr), 1);
	ck_assert_int_eq (tandem_unit_copy (two, strlen (two), 4, 8, 0, 1, &tr), 0);

	// An unknown base always differs, even with itself
	const char *unknown = "TTTTACGTNGCAACGTNGCAGGGG";

	ck_assert_int_eq (tandem_unit_copy (unknown, strlen (unknown), 4, 8, 0, 0, &tr), 0);
	ck_assert_int_eq (tandem_unit_copy (unknown, strlen (unknown), 4, 8, 0, 1, &tr), 1);

	// The fewest mismatches win over the nearest period:
	// 1 mismatch after it (period 8), none before it
	// (period 9)
	const char *best = "ACGTTGCAGACGTTGCAACGTAGCA";

	ck_assert_int_eq (tandem_unit_copy (best, strlen (best), 9, 8, 1, 1, &tr), 1);
	ck_assert_int_eq (tr.start, 0);
	ck_assert_int_eq (tr.unit_len, 9);
	ck_assert_str_eq (tr.unit, "ACGTTGCAG");
}
END_TEST

START_TEST (test_tandem_unit_copy_edges)
{
	TandemRepeat tr = {};

	// No room for a copy at either side
	ck_assert_int_eq (tandem_unit_copy ("ACGTTGCA", 8, 0, 8, 3, 0, &tr), 0);

	// The copy at the very edges
	ck_assert_int_eq (tandem_unit_copy ("ACGTACGT", 8, 0, 4, 0, 0, &tr), 1);
	ck_assert_int_eq (tandem_unit_copy ("ACGTACGT", 8, 4, 4, 0, 0, &tr), 1);

	// A unit of 1 base: Periods below 1 are skipped
	ck_assert_int_eq (tandem_unit_copy ("GAC", 3, 1, 1, 3, 0, &tr), 0);
	ck_assert_int_eq (tandem_unit_copy ("GAAC", 4, 1, 1, 3, 0, &tr), 1);
	ck_assert_int_eq (tr.unit_len, 1);
}
END_TEST

Suite *
make_tandem_suite (void)
{
	Suite *s;
	TCase *tc_core;

	s = suite_create ("Tandem");

	/* Core test case */
	tc_core = tcase_create ("Core");

	tcase_add_test (tc_core, test_tandem_dinucleotide);
	tcase_add_test (tc_core, test_tandem_homopolymer);
	tcase_add_test (tc_core, test_tandem_min_copies);
	tcase_add_test (tc_core, test_tandem_min_span);
	tcase_add_test (tc_core, test_tandem_longest);
	tcase_add_test (tc_core, test_tandem_edges);
	tcase_add_test (tc_core, test_tandem_unknown);
	tcase_add_test (tc_core, test_tandem_unit_copy);
	tcase_add_test (tc_core, test_tandem_unit_copy_mismatches);
	tcase_add_test (tc_core, test_tandem_unit_copy_edges);
	suite_add_tcase (s, tc_core);

	return s;
}
