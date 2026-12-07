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
#include <assert.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdarg.h>
#include <libgen.h>
#include <string.h>
#include <ctype.h>
#include <signal.h>
#include <float.h>
#include <math.h>
#include "wrapper.h"
#include "utils.h"

int
fequal (const double a, const double b)
{
	return fabs (a - b) < DBL_EPSILON;
}

int
equalstring (const void *a, const void *b)
{
	return !strcmp (a, b);
}

int
casequalstring (const void *a, const void *b)
{
	return !strcasecmp (a, b);
}

int
cmpstringp (const void *p1, const void *p2)
{
	return strcmp (* (char * const *) p1, * (char * const *) p2);
}

int
casecmpstringp (const void *p1, const void *p2)
{
	return strcasecmp (* (char * const *) p1, * (char * const *) p2);
}

char *
chomp (char *str)
{
	if (str == NULL)
		return NULL;

	size_t len = strlen (str);

	if (len && str[len - 1] == '\n')
		str[len - 1] = '\0';

	return str;
}

char *
trimc (char *str, int c)
{
	if (str == NULL)
		return NULL;

	size_t start, end;
	size_t len = strlen (str);

	// Empty string
	if (len == 0)
		return str;

	// Leading chars 'c'
	for (start = 0; start < len && str[start] == c; start++)
		;

	// All 'c' characters
	if (start == len)
		{
			str[0] = '\0';
			return str;
		}

	// Trailing chars 'c'
	for (end = len - 1; end >= start && str[end] == c; end--)
		;

	memmove (str, str + start, sizeof (char) * (end - start + 1));
	str[end - start + 1] = '\0';

	return str;
}

char *
trim (char *str)
{
	return trimc (str, ' ');
}

char *
upper (char *s)
{
	int i = 0;
	while (s[i])
		{
			if (s[i] >= 'a' && s[i] <= 'z')
				s[i] -= 32;
			i++;
		}
	return s;
}

char *
revcomp (char *seq, const int len)
{
	char c = 0;
	int i = 0;
	int j = 0;

	for (i = 0, j = len - 1; i <= j; i++, j--)
		{
			c = seq[i];
			seq[i] = seq[j];
			seq[j] = c;
		}

	for (i = 0; i < len; i++)
		{
			switch (seq[i])
				{
				case 'A': {seq[i] = 'T'; break;}
				case 'C': {seq[i] = 'G'; break;}
				case 'G': {seq[i] = 'C'; break;}
				case 'T': {seq[i] = 'A'; break;}
				}
		}

	return seq;
}

char *
lower (char *s)
{
	int i = 0;
	while (s[i])
		{
			if (s[i] >= 'A' && s[i] <= 'Z')
				s[i] += 32;
			i++;
		}
	return s;
}

char *
path_dir (const char *path)
{
	if (path == NULL)
		return NULL;

	char *dir = NULL;
	char *path_copy = NULL;

	path_copy = xstrdup (path);
	dir = xstrdup (dirname (path_copy));

	xfree (path_copy);
	return dir;
}

char *
path_file (const char *path, int rm_ext)
{
	if (path == NULL)
		return NULL;

	char *file = NULL;
	char *path_copy = NULL;

	path_copy = xstrdup (path);
	file = xstrdup (basename (path_copy));

	if (rm_ext)
		{
			char *dot = strrchr (file, '.');
			if (dot != NULL && dot != file)
				*dot = '\0';
		}

	xfree (path_copy);
	return file;
}

/*
 * An alignment file with its index given as
 * 'data##idx##index' - HTS_IDX_DELIM of htslib
 */
#define PATH_IDX_DELIM "##idx##"

/*
 * The alignment file of 'path', without its index
 */
char *
path_data (const char *path)
{
	if (path == NULL)
		return NULL;

	const char *delim = strstr (path, PATH_IDX_DELIM);
	char *data = NULL;

	if (delim == NULL)
		return xstrdup (path);

	data = xcalloc (delim - path + 1, sizeof (char));
	memcpy (data, path, delim - path);

	return data;
}

/*
 * The file name of the alignment file 'path', as the
 * name of its sample: Without its index ('##idx##'),
 * and without the query or fragment of a URL - as the
 * signature of a signed URL. An S3 key may have '#',
 * as for htslib
 */
char *
path_sample_name (const char *path, int rm_ext)
{
	if (path == NULL)
		return NULL;

	char *data = NULL;
	char *name = NULL;

	data = path_data (path);

	if (is_url (data))
		data[strcspn (data, strncmp (data, "s3", 2) ? "?#" : "?")] = '\0';

	name = path_file (data, rm_ext);
	xfree (data);

	return name;
}

/*
 * The directories and the file name of the alignment file
 * 'path', as path_sample_name sees them: The last one is the
 * file name without its extension
 */
static char **
path_sample_components (const char *path, int *num)
{
	char **comps = NULL;
	char *data = NULL;
	char *start = NULL;
	char *tok = NULL;
	char *save = NULL;
	char *dot = NULL;
	int n = 0;

	data = path_data (path);

	if (is_url (data))
		{
			data[strcspn (data, strncmp (data, "s3", 2) ? "?#" : "?")] = '\0';
			start = strstr (data, "://") + 3;
		}
	else
		start = data;

	comps = xcalloc (strlen (start) + 1, sizeof (char *));

	for (tok = strtok_r (start, "/", &save); tok != NULL;
			tok = strtok_r (NULL, "/", &save))
		{
			// 'a/./x.bam' is 'a/x.bam'
			if (strcmp (tok, "."))
				comps[n++] = xstrdup (tok);
		}

	// As path_file for a path without any name: '/'
	if (n == 0)
		comps[n++] = path_sample_name (path, 0);

	dot = strrchr (comps[n - 1], '.');
	if (dot != NULL && dot != comps[n - 1])
		*dot = '\0';

	xfree (data);

	*num = n;
	return comps;
}

/*
 * The last 'k' components joined by '/'
 */
static char *
path_sample_join (char **comps, int num, int k)
{
	char *name = NULL;
	int i = 0;

	for (i = num - k; i < num; i++)
		{
			if (name != NULL)
				name = xstrdup_concat (name, "/");
			name = xstrdup_concat (name, comps[i]);
		}

	return name;
}

/*
 * The names of the samples of all the alignment files, for
 * the VCF: Their file names, without the extension, as with
 * path_sample_name. Samples with the same file name are told
 * apart by their parent directories, as 'run1/final' and
 * 'run2/final': Only the colliding ones get the directories,
 * one at a time, until all names differ. Returns NULL when
 * two paths cannot be told apart, even with all their
 * directories - as '/a/x.bam' and 'a/x.bam', or the same file
 * with another index - with their indexes at 'i1' and 'i2'
 */
char **
path_sample_names (char * const *paths, int num, int *i1, int *i2)
{
	char ***comps = NULL;
	char **names = NULL;
	int *num_comps = NULL;
	int *depth = NULL;
	int *grow = NULL;
	int collision = 0;
	int stuck = 0;
	int i = 0;
	int j = 0;

	assert (paths != NULL && num >= 0);

	comps = xcalloc (num + 1, sizeof (char **));
	names = xcalloc (num + 1, sizeof (char *));
	num_comps = xcalloc (num + 1, sizeof (int));
	depth = xcalloc (num + 1, sizeof (int));
	grow = xcalloc (num + 1, sizeof (int));

	for (i = 0; i < num; i++)
		{
			comps[i] = path_sample_components (paths[i], &num_comps[i]);
			depth[i] = 1;
			names[i] = path_sample_join (comps[i], num_comps[i], 1);
		}

	do
		{
			collision = 0;
			memset (grow, 0, num * sizeof (int));

			for (i = 0; i < num; i++)
				for (j = i + 1; j < num; j++)
					{
						if (strcmp (names[i], names[j]))
							continue;

						// Neither has a parent directory left
						if (depth[i] == num_comps[i] && depth[j] == num_comps[j])
							{
								stuck = 1;
								*i1 = i;
								*i2 = j;
								goto RET;
							}

						collision = 1;
						grow[i] = grow[j] = 1;
					}

			for (i = 0; i < num; i++)
				{
					if (!grow[i] || depth[i] == num_comps[i])
						continue;

					depth[i]++;
					xfree (names[i]);
					names[i] = path_sample_join (comps[i], num_comps[i], depth[i]);
				}
		}
	while (collision);

RET:
	for (i = 0; i < num; i++)
		{
			for (j = 0; j < num_comps[i]; j++)
				xfree (comps[i][j]);
			xfree (comps[i]);
		}

	xfree (comps);
	xfree (num_comps);
	xfree (depth);
	xfree (grow);

	if (stuck)
		{
			for (i = 0; i < num; i++)
				xfree (names[i]);
			xfree (names);
			return NULL;
		}

	return names;
}

char *
xstrdup_concat (char *dest, const char *src)
{
	size_t len_dest = 0;
	size_t len_src = 0;

	len_src = strlen (src);
	if (dest != NULL)
		len_dest = strlen (dest);

	dest = xrealloc (dest, sizeof (char) * (len_dest + len_src + 1));

	memcpy (dest + len_dest, src, sizeof (char) * len_src);
	dest[len_dest + len_src] = '\0';

	return dest;
}

int
xasprintf_concat (char **strp, const char *fmt, ...)
{
	if (strp == NULL)
		return 0;

	char *tmp_str1 = NULL;
	char *tmp_str2 = NULL;
	int ret = 0;
	va_list ap;

	va_start (ap, fmt);
	tmp_str1 = *strp;

	ret = xvasprintf (strp, fmt, ap);

	if (tmp_str1 != NULL)
		{
			tmp_str2 = *strp;
			ret = xasprintf (strp, "%s%s", tmp_str1, tmp_str2);
		}

	xfree (tmp_str1);
	xfree (tmp_str2);
	va_end (ap);

	return ret;
}

int
which (const char *cmd)
{
	char *paths = NULL;
	char *path = NULL;
	char *scratch = NULL;
	char paths_copy[BUFSIZ];
	char exec[BUFSIZ];
	int found = 0;

	paths = secure_getenv ("PATH");
	if (paths == NULL)
		return found;

	strncpy (paths_copy, paths, BUFSIZ);
	paths_copy[BUFSIZ - 1] = '\0';

	path = strtok_r (paths_copy, ":", &scratch);

	while (path != NULL)
		{
			struct stat sb;
			snprintf (exec, BUFSIZ, "%s/%s", path, cmd);

			if (stat (exec, &sb) == 0 && sb.st_mode & S_IXUSR)
				{
					found = 1;
					break;
				}

			path = strtok_r (NULL, ":", &scratch);
		}

	return found;
}

int
exists (const char *file)
{
	struct stat sb;
	return stat (file, &sb) == 0 && sb.st_mode & S_IFREG;
}

/*
 * 'path' starts with a scheme as 'scheme://' - as
 * 's3://', 'https://' or 'ftp://'. The scheme has
 * at least two characters, as for htslib: 'C:/' is
 * a Windows drive
 */
int
is_url (const char *path)
{
	int i = 0;

	if (path == NULL)
		return 0;

	for (; isalnum ((unsigned char) path[i]) || path[i] == '+' || path[i] == '-'
			|| path[i] == '.'; i++)
		;

	return i >= 2 && strncmp (path + i, "://", 3) == 0;
}

void
mkdir_p (const char *path)
{
	/* Adapted from http://stackoverflow.com/a/2336245/119527 */
	char path_copy[BUFSIZ];
	char *p;

	strncpy (path_copy, path, BUFSIZ);
	path_copy[BUFSIZ - 1] = '\0';

	/* Iterate the string */
	for (p = path_copy + 1; *p; p++)
		{
			if (*p == '/')
				{
					/* Temporarily truncate */
					*p = '\0';

					xmkdir (path_copy, S_IRWXU);

					*p = '/';
				}
		}

	xmkdir (path_copy, S_IRWXU);
}

void
setup_signal (int sig, void (*handler)(int))
{
	struct sigaction action;

	action.sa_handler = handler;
	sigemptyset (&action.sa_mask);
	action.sa_flags = 0;

	xsigaction (sig, &action, NULL);
}

size_t
buf_expand (void **buf, size_t size,
		size_t old_nmemb, size_t length)
{
	size_t final_nmemb = nearest_pow (old_nmemb + length);
	*buf = xrealloc (*buf, size * final_nmemb);
	memset (*buf + old_nmemb * size, 0,
			size * (final_nmemb - old_nmemb));
	return final_nmemb;
}

size_t
entry_set (char **buf, size_t buf_size, const char *entry)
{
	size_t entry_size = strlen (entry);

	if (entry_size >= buf_size)
		buf_size = buf_expand ((void **) buf, sizeof (char),
				buf_size, entry_size - buf_size + 1);

	memcpy (*buf, entry, sizeof (char) * entry_size);
	(*buf)[entry_size] = '\0';

	return buf_size;
}
