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

/*
 * The version of sideRETRO, how it was built and the
 * libraries it runs with: For each library, the version
 * at run time, whether it is static or shared, and the
 * version of the headers it was built with when they
 * differ - a shared library may be older or newer
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <assert.h>
#include <dlfcn.h>
#include <sqlite3.h>
#include <zlib.h>
#include "htslib/hts.h"

#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif

#include "version.h"

#define VERSION_PARTS 4

/*
 * Compare the versions 'a' and 'b' by their numbers
 * (major.minor.patch...), as strcmp. The numbers end
 * at the first character that is not a digit or a dot,
 * so '1.25-12-gabc' is 1.25
 */
int
version_cmp (const char *a, const char *b)
{
	assert (a != NULL && b != NULL);

	long va = 0;
	long vb = 0;
	char *end = NULL;
	int i = 0;

	for (i = 0; i < VERSION_PARTS; i++)
		{
			va = vb = 0;

			if (isdigit ((unsigned char) *a))
				{
					va = strtol (a, &end, 10);
					a = end;
				}

			if (isdigit ((unsigned char) *b))
				{
					vb = strtol (b, &end, 10);
					b = end;
				}

			if (va != vb)
				return va < vb ? -1 : 1;

			// The next number follows a dot
			a = *a == '.' ? a + 1 : "";
			b = *b == '.' ? b + 1 : "";
		}

	return 0;
}

/*
 * The path of the shared object that provides 'symbol',
 * or NULL when it is linked into sider - static. The
 * address comes from dlsym, not from '&symbol', which
 * for a non-PIE executable may be its own PLT entry
 */
const char *
version_shared_object (const char *symbol)
{
	assert (symbol != NULL);

	Dl_info info;
	Dl_info self;
	void *addr = NULL;

	// Not in any shared object, nor exported by sider
	addr = dlsym (RTLD_DEFAULT, symbol);
	if (addr == NULL || dladdr (addr, &info) == 0 || info.dli_fname == NULL)
		return NULL;

	// The executable itself, if it exports the symbol
	if (dladdr ((const void *) version_shared_object, &self) != 0
			&& info.dli_fbase == self.dli_fbase)
		return NULL;

	return info.dli_fname;
}

/*
 * The line of a library: Its version 'run' at run time,
 * static (from its 'wrap' or not) or shared (the object
 * 'so'), and the version 'built' of its headers
 */
void
version_print_library (FILE *fp, const char *name, const char *run,
		const char *built, int wrap, const char *so)
{
	assert (fp != NULL && name != NULL && run != NULL && built != NULL);

	int cmp = 0;

	fprintf (fp, "%-6s %s (", name, run);

	if (so != NULL)
		fprintf (fp, "shared: %s", so);
	else
		fprintf (fp, "%s", wrap ? "static, wrap" : "static");

	cmp = version_cmp (run, built);
	if (cmp != 0)
		fprintf (fp, "; built with %s, %s at run time",
				built, cmp < 0 ? "older" : "newer");

	fprintf (fp, ")\n");
}

static void
print_library (FILE *fp, const char *name, const char *run,
		const char *built, int wrap, const char *symbol)
{
	// A wrap (subprojects/) is always linked static
	version_print_library (fp, name, run, built, wrap,
			wrap ? NULL : version_shared_object (symbol));
}

static void
print_htslib_features (FILE *fp)
{
	const char *features = hts_feature_string ();
	const char *build = "build=";

	// How htslib itself was built (configure, Makefile)
	// says nothing about a meson wrap
	if (!strncmp (features, build, strlen (build)))
		{
			features = strchr (features, ' ');
			features = features != NULL ? features + 1 : "";
		}

	fprintf (fp, "%-6s %s\n", "", features);
}

void
version_print (FILE *fp)
{
	assert (fp != NULL);

	char htslib_built[32];

	/*
	 * HTS_VERSION is XYYYZZ for X.Y.Z. A ZZ from 90 marks
	 * a git build after X.Y, whose hts_version () is
	 * 'X.Y-N-gHASH': Leave ZZ out, so they compare equal
	 */
	snprintf (htslib_built, sizeof (htslib_built), "%d.%d",
			HTS_VERSION / 100000, HTS_VERSION / 100 % 1000);

	if (HTS_VERSION % 100 > 0 && HTS_VERSION % 100 < 90)
		snprintf (htslib_built, sizeof (htslib_built), "%d.%d.%d",
				HTS_VERSION / 100000, HTS_VERSION / 100 % 1000,
				HTS_VERSION % 100);

	fprintf (fp, "%s\n", PACKAGE_STRING);

	fprintf (fp, "Built with %s (%s), buildtype %s, %s\n",
			SIDER_CC, SIDER_LD, SIDER_BUILDTYPE, SIDER_HOST);

	print_library (fp, "htslib", hts_version (), htslib_built,
			SIDER_HTSLIB_WRAP, "hts_version");
	print_htslib_features (fp);

	print_library (fp, "SQLite", sqlite3_libversion (), SQLITE_VERSION,
			SIDER_SQLITE_WRAP, "sqlite3_libversion");

	print_library (fp, "zlib", zlibVersion (), ZLIB_VERSION,
			SIDER_ZLIB_WRAP, "zlibVersion");

#ifdef __GLIBC__
	{
		char glibc_built[32];

		snprintf (glibc_built, sizeof (glibc_built), "%d.%d",
				__GLIBC__, __GLIBC_MINOR__);

		print_library (fp, "glibc", gnu_get_libc_version (), glibc_built,
				0, "gnu_get_libc_version");
	}
#endif
}
