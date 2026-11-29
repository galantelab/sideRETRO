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

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <check.h>
#include "htslib/hts.h"
#include "check_sider.h"

#include "../src/wrapper.h"
#include "../src/version.h"

START_TEST (test_version_cmp)
{
	ck_assert_int_eq (version_cmp ("1.25", "1.25"), 0);
	ck_assert_int_eq (version_cmp ("1.25", "1.25.0"), 0);

	// A git build of htslib
	ck_assert_int_eq (version_cmp ("1.25-12-gabc1234", "1.25"), 0);

	// By the numbers, not by the characters
	ck_assert_int_lt (version_cmp ("1.9", "1.10"), 0);
	ck_assert_int_gt (version_cmp ("1.10", "1.9"), 0);

	ck_assert_int_lt (version_cmp ("1.22", "1.25"), 0);
	ck_assert_int_gt (version_cmp ("3.54.1", "3.54"), 0);
	ck_assert_int_lt (version_cmp ("1.3.1", "1.3.2"), 0);
	ck_assert_int_gt (version_cmp ("2.0", "1.99.99"), 0);
	ck_assert_int_lt (version_cmp ("", "1"), 0);
}
END_TEST

START_TEST (test_version_shared_object)
{
	// Not in any shared object
	ck_assert_ptr_null (version_shared_object ("ponga_no_such_symbol"));

	// Linked into the executable, which exports it (see
	// tests/meson.build)
	ck_assert_ptr_null (version_shared_object ("version_shared_object"));

#ifdef __GLIBC__
	const char *so = version_shared_object ("gnu_get_libc_version");
	ck_assert_ptr_nonnull (so);
	ck_assert_ptr_nonnull (strstr (so, "libc.so"));
#endif
}
END_TEST

static char *
library_line (const char *run, const char *built, int wrap, const char *so)
{
	FILE *fp = NULL;
	char *buf = NULL;
	size_t size = 0;

	fp = open_memstream (&buf, &size);
	ck_assert_ptr_nonnull (fp);

	version_print_library (fp, "htslib", run, built, wrap, so);
	xfclose (fp);

	return buf;
}

START_TEST (test_version_print_library)
{
	const char *so = "/usr/lib/libhts.so.3";
	char *line = NULL;

	line = library_line ("1.25", "1.25", 1, NULL);
	ck_assert_str_eq (line, "htslib 1.25 (static, wrap)\n");
	free (line);

	line = library_line ("1.25", "1.25", 0, NULL);
	ck_assert_str_eq (line, "htslib 1.25 (static)\n");
	free (line);

	line = library_line ("1.25", "1.25", 0, so);
	ck_assert_str_eq (line, "htslib 1.25 (shared: /usr/lib/libhts.so.3)\n");
	free (line);

	// The shared object is not the one of the headers
	line = library_line ("1.22", "1.25", 0, so);
	ck_assert_str_eq (line, "htslib 1.22 (shared: /usr/lib/libhts.so.3; "
			"built with 1.25, older at run time)\n");
	free (line);

	line = library_line ("1.26", "1.25", 0, so);
	ck_assert_str_eq (line, "htslib 1.26 (shared: /usr/lib/libhts.so.3; "
			"built with 1.25, newer at run time)\n");
	free (line);
}
END_TEST

START_TEST (test_version_print)
{
	FILE *fp = NULL;
	char *buf = NULL;
	size_t size = 0;
	char *line = NULL;

	fp = open_memstream (&buf, &size);
	ck_assert_ptr_nonnull (fp);

	version_print (fp);
	xfclose (fp);

	// The first line is the package, as ever
	line = strchr (buf, '\n');
	ck_assert_ptr_nonnull (line);
	ck_assert_int_eq (line - buf, strlen (PACKAGE_STRING));
	ck_assert_int_eq (strncmp (buf, PACKAGE_STRING, line - buf), 0);

	ck_assert_ptr_nonnull (strstr (buf, "\nBuilt with " SIDER_CC " (" SIDER_LD ")"));
	ck_assert_ptr_nonnull (strstr (buf, "\nhtslib "));
	ck_assert_ptr_nonnull (strstr (buf, hts_version ()));
	ck_assert_ptr_nonnull (strstr (buf, "\nSQLite "));
	ck_assert_ptr_nonnull (strstr (buf, "\nzlib   "));

	// The headers are the ones of the libraries
	// linked to the tests
	ck_assert_ptr_null (strstr (buf, "at run time"));

	free (buf);
}
END_TEST

Suite *
make_version_suite (void)
{
	Suite *s;
	TCase *tc_core;

	s = suite_create ("Version");

	/* Core test case */
	tc_core = tcase_create ("Core");

	tcase_add_test (tc_core, test_version_cmp);
	tcase_add_test (tc_core, test_version_shared_object);
	tcase_add_test (tc_core, test_version_print_library);
	tcase_add_test (tc_core, test_version_print);
	suite_add_tcase (s, tc_core);

	return s;
}
