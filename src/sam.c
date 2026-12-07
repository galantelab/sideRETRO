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

#include <htslib/hts.h>
#include <htslib/hfile.h>
#include <htslib/kstring.h>
#include <fcntl.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <assert.h>
#include "wrapper.h"
#include "utils.h"
#include "log.h"
#include "sam.h"

/*
 * htslib recognizes 'path' as a SAM, BAM or CRAM file:
 * SAM_CHECK_CRAM (2) for a CRAM, 1 for a SAM or BAM,
 * 0 if not an alignment file and -1 if it cannot open 'path',
 * with errno set - EPROTONOSUPPORT for a URL whose
 * scheme htslib does not support. errno may be 0:
 * htslib gives no reason for some remote failures.
 * Not by hts_open: It opens other formats too, as
 * FASTA or FASTQ
 */
int
sam_check_format (const char *path)
{
	assert (path != NULL);

	hFILE *fp = NULL;
	htsFormat fmt = {};
	int rc = 0;

	// Not a stale errno from before
	errno = 0;
	fp = hopen (path, "r");

	if (fp == NULL)
		return -1;

	if (hts_detect_format (fp, &fmt) == 0)
		rc = fmt.format == cram
			? SAM_CHECK_CRAM
			: fmt.format == sam || fmt.format == bam;

	hclose_abruptly (fp);

	return rc;
}

/*
 * The reason why sam_check_format could not open
 * 'path', from errno: htslib maps the failure of
 * libcurl to resolve a host to EDESTADDRREQ
 */
const char *
sam_strerror (const char *path, int errnum)
{
	assert (path != NULL);

	if (errnum == 0)
		return "Failed to open";

	if (errnum == EDESTADDRREQ && is_url (path))
		return "Could not resolve the host";

	// A system htslib may lack the remote access
	if (errnum == EPROTONOSUPPORT && is_url (path))
		{
			if (hts_test_feature (HTS_FEATURE_LIBCURL) == NULL)
				return "Protocol not supported (htslib was built without libcurl)";

			if (!strncmp (path, "s3", 2)
					&& hts_test_feature (HTS_FEATURE_S3) == NULL)
				return "Protocol not supported (htslib was built without S3)";

			if (!strncmp (path, "gs", 2)
					&& hts_test_feature (HTS_FEATURE_GCS) == NULL)
				return "Protocol not supported (htslib was built without GCS)";
		}

	return strerror (errnum);
}

/*
 * A missing remote file: 404 or 410 (ENOENT) - or 401, 403
 * (EPERM, EACCES), as S3 answers for a missing key when
 * the bucket cannot be listed
 */
static int
is_missing (int errnum)
{
	return errnum == ENOENT || errnum == EACCES || errnum == EPERM;
}

/*
 * The remote index 'fnidx' of 'path', given to htslib as
 * 'fnidx_arg'. NULL with errno ENOENT, if missing - or
 * another errno, if it failed to be read. A busy server
 * or a dropped connection is tried again by htslib (see
 * HTS_RETRY_MAX and HTS_RETRY_DELAY)
 */
static hts_idx_t *
load_remote_index (samFile *fp, const char *path, const char *fnidx,
		const char *fnidx_arg)
{
	hts_idx_t *idx = NULL;
	hFILE *probe = NULL;
	int errnum = 0;

	// Quietly: htslib logs an error for a missing
	// CRAM index
	probe = hopen (fnidx, "r");

	if (probe == NULL)
		{
			errnum = errno;
			errno = is_missing (errnum) ? ENOENT : errnum;
			return NULL;
		}

	hclose_abruptly (probe);
	idx = sam_index_load3 (fp, path, fnidx_arg, HTS_IDX_SILENT_FAIL);

	// It exists: Not a missing file anymore
	if (idx == NULL)
		errno = errno && !is_missing (errno) ? errno : EIO;

	return idx;
}

/*
 * The index of the alignment file 'path', into memory.
 * For a URL, htslib saves the index at the working dir
 * by its file name - and it uses any file there with
 * that name, as the index of another sample with the
 * same file name. So give htslib the URL of the index,
 * with the names it would look for - the extension
 * before the query of the URL. A signed URL needs its
 * own index URL, as 'data##idx##index'. NULL with errno
 * ENOENT without index, or another errno if the remote
 * index exists and failed to be read
 */
hts_idx_t *
sam_load_index (samFile *fp, const char *path)
{
	assert (fp != NULL && path != NULL);

	static const char *cram_ext[] = {".crai", NULL};
	static const char *bam_ext[] = {".csi", ".bai", NULL};

	kstring_t fnidx = KS_INITIALIZE;
	kstring_t prev = KS_INITIALIZE;
	hts_idx_t *idx = NULL;
	const char **ext = NULL;
	const char *delim = NULL;
	int errnum = ENOENT;
	int replace = 0;

	// A local file - its index is beside it
	if (!is_url (path))
		{
			idx = sam_index_load3 (fp, path, NULL, HTS_IDX_SILENT_FAIL);

			if (idx == NULL)
				errno = ENOENT;

			return idx;
		}

	// The index given by the user
	delim = strstr (path, HTS_IDX_DELIM);
	if (delim != NULL)
		return load_remote_index (fp, path, delim + strlen (HTS_IDX_DELIM), NULL);

	ext = fp->format.format == cram ? cram_ext : bam_ext;

	// The next name only if this one is missing
	for (; *ext != NULL && idx == NULL && errnum == ENOENT; ext++)
		for (replace = 0; replace <= 1 && idx == NULL && errnum == ENOENT; replace++)
			{
				// 'x.bam.bai', then 'x.bai'
				if (haddextension (&fnidx, path, replace, *ext) == NULL)
					log_errno_fatal ("Failed to name the index of '%s'", path);

				// Without extension, both are the same
				if (prev.s != NULL && !strcmp (prev.s, fnidx.s))
					continue;

				kputs (fnidx.s, ks_clear (&prev));
				idx = load_remote_index (fp, path, fnidx.s, fnidx.s);

				if (idx == NULL)
					errnum = errno;
			}

	ks_free (&fnidx);
	ks_free (&prev);

	errno = errnum;
	return idx;
}

/*
 * The index of 'path' can be read: 1, or 0 without index
 * - or -1 when the file or its existing index failed to
 * be read, with errno
 */
int
sam_index_found (const char *path)
{
	assert (path != NULL);

	samFile *fp = NULL;
	hts_idx_t *idx = NULL;
	int errnum = 0;
	int rc = -1;

	fp = sam_open (path, "r");
	if (fp == NULL)
		return -1;

	idx = sam_load_index (fp, path);
	errnum = errno;

	if (idx != NULL)
		rc = 1;
	else if (errnum == ENOENT)
		rc = 0;

	hts_idx_destroy (idx);
	sam_close (fp);

	errno = errnum;
	return rc;
}

/*
 * htslib can find the reference of the CRAM 'path': Given
 * by the user (--cram-reference), by REF_PATH or REF_CACHE,
 * or by the tag 'UR' of every @SQ - a local file. Since
 * htslib 1.22, it does not download it from EBI anymore.
 * An @SQ without 'M5' has no reference to look up: Its
 * CRAM keeps the sequences (no_ref), or htslib embedded
 * the reference - or the reading fails, with the hint
 * of sam_read_error
 */
int
sam_cram_reference_found (const char *path, const char *cram_reference)
{
	assert (path != NULL);

	kstring_t ur = KS_INITIALIZE;
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	const char *env = NULL;
	const char *file = NULL;
	int found = 1;
	int i = 0;

	if (cram_reference != NULL)
		return 1;

	if (((env = getenv ("REF_PATH")) != NULL && *env != '\0')
			|| ((env = getenv ("REF_CACHE")) != NULL && *env != '\0'))
		return 1;

	fp = sam_open (path, "r");
	if (fp == NULL)
		return 0;

	hdr = sam_hdr_read (fp);
	if (hdr == NULL)
		found = 0;

	for (i = 0; found && i < sam_hdr_nref (hdr); i++)
		{
			if (sam_hdr_find_tag_pos (hdr, "SQ", i, "M5", &ur) < 0)
				continue;

			if (sam_hdr_find_tag_pos (hdr, "SQ", i, "UR", &ur) < 0)
				{
					found = 0;
					break;
				}

			// As htslib: 'file:' is dropped, and a remote
			// file is not taken
			file = strncmp (ur.s, "file:", 5) ? ur.s : ur.s + 5;

			if (file == ur.s && strstr (ur.s, "://") != NULL)
				found = 0;
			else
				found = access (file, R_OK) == 0;
		}

	ks_free (&ur);
	bam_hdr_destroy (hdr);
	sam_close (fp);

	return found;
}

/*
 * A digest of what defines the alignments of 'path': The
 * names and lengths of the references (@SQ), in order, and
 * the read groups (@RG). Not the whole header: A conversion
 * between BAM and CRAM, or a new header, adds @PG lines and
 * changes UR or M5 tags, with the same alignments. Returns
 * the MD5 as hexadecimal, or NULL when the header cannot be
 * read
 */
char *
sam_header_md5 (const char *path)
{
	assert (path != NULL);

	kstring_t line = KS_INITIALIZE;
	hts_md5_context *ctx = NULL;
	unsigned char digest[16] = {};
	char hex[33] = {};
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	char *len = NULL;
	int i = 0;

	fp = sam_open (path, "r");
	if (fp == NULL)
		return NULL;

	hdr = sam_hdr_read (fp);
	if (hdr == NULL)
		{
			sam_close (fp);
			return NULL;
		}

	ctx = hts_md5_init ();
	if (ctx == NULL)
		log_fatal ("Failed to compute the MD5 of '%s'", path); // LCOV_EXCL_LINE: out of memory

	for (i = 0; i < sam_hdr_nref (hdr); i++)
		{
			xasprintf (&len, "%" PRIhts_pos, sam_hdr_tid2len (hdr, i));

			hts_md5_update (ctx, "@SQ\t", 4);
			hts_md5_update (ctx, sam_hdr_tid2name (hdr, i),
					strlen (sam_hdr_tid2name (hdr, i)));
			hts_md5_update (ctx, "\t", 1);
			hts_md5_update (ctx, len, strlen (len));
			hts_md5_update (ctx, "\n", 1);

			xfree (len);
		}

	for (i = 0; sam_hdr_find_line_pos (hdr, "RG", i, &line) == 0; i++)
		{
			hts_md5_update (ctx, line.s, line.l);
			hts_md5_update (ctx, "\n", 1);
		}

	hts_md5_final (digest, ctx);
	hts_md5_hex (hex, digest);

	hts_md5_destroy (ctx);
	ks_free (&line);
	bam_hdr_destroy (hdr);
	sam_close (fp);

	return xstrdup (hex);
}

/*
 * Decode the CRAM 'fp' with the reference 'cram_reference',
 * if given. A SAM or BAM needs none: It is left untouched
 */
void
sam_set_cram_reference (samFile *fp, const char *path,
		const char *cram_reference)
{
	assert (fp != NULL && path != NULL);

	if (cram_reference == NULL || hts_get_format (fp)->format != cram)
		return;

	if (hts_set_opt (fp, CRAM_OPT_REFERENCE, cram_reference) < 0)
		log_fatal ("Failed to load the CRAM reference '%s' for '%s'",
				cram_reference, path);
}

/*
 * Without its index '.fai', htslib creates it beside
 * the FASTA: It fails without write access there
 */
void
sam_warn_cram_reference_index (const char *cram_reference)
{
	char *fai = NULL;

	if (cram_reference == NULL || is_url (cram_reference))
		return;

	xasprintf (&fai, "%s.fai", cram_reference);

	if (!exists (fai))
		log_warn ("--cram-reference '%s' has no index '%s': htslib creates it "
				"beside the FASTA, which needs write access there", cram_reference, fai);

	xfree (fai);
}

/*
 * Why reading an alignment from 'fp' failed: A CRAM
 * may also have no reference, or another one
 */
const char *
sam_read_error (samFile *fp)
{
	assert (fp != NULL);

	return hts_get_format (fp)->format == cram
		? "The file is corrupt or truncated, or the CRAM reference "
			"is not the one of its alignments (--cram-reference, "
			"REF_PATH/REF_CACHE)"
		: "The file is corrupt or truncated";
}

int
sam_to_bam_fp (FILE *fp, const char *output_file)
{
	log_trace ("inside '%s'", __func__);
	assert (fp != NULL && output_file != NULL);

	hFILE *hfile = NULL;
	samFile *in = NULL;
	samFile *out = NULL;
	bam_hdr_t *hdr = NULL;
	bam1_t *align = NULL;
	int success = 1;
	int rc;
	int fd_copy;

	// Copy the fd in order to cleanup
	// the memory associated with both
	// filehandles
	fd_copy = fcntl (fileno (fp), F_DUPFD, 0);
	if (fd_copy < 0)
		log_errno_fatal ("Failed to duplicate fd");

	// Create a hFILE* from the copied fd
	hfile = hdopen (fd_copy, "rb");
	if (hfile == NULL)
		log_errno_fatal ("Failed to create hFILE");

	// Finally, create a samFile* from
	// a opened hFILE*
	in = hts_hopen (hfile, "", "rb");
	if (in == NULL)
		log_errno_fatal ("Failed to create samFile");

	// Output BAM file
	out = sam_open (output_file, "wb");
	if (out == NULL)
		log_errno_fatal ("Failed to open '%s' for writing",
				output_file);

	// Get the sam header
	hdr = sam_hdr_read (in);
	if (hdr == NULL)
		{
			log_error ("Failed to read sam header");
			success = 0; goto Exit;
		}

	// Write the header from input
	if (sam_hdr_write (out, hdr) < 0)
		{
			log_error ("Failed to write sam header");
			success = 0; goto Exit;
		}

	align = bam_init1 ();
	if (align == NULL)
		log_errno_fatal ("Failed to create bam_init1");

	while (1)
		{
			// Returns -1 or < -1 in case of
			// error
			rc = sam_read1 (in, hdr, align);
			if (rc < 0)
				break;

			// Returns -1 in case of error
			if (sam_write1 (out, hdr, align) < 0)
				{
					log_error ("Failed to write sam alignment");
					success = 0; goto Exit;
				}
		}

	// Catch if it ocurred an error
	// in reading from input
	if (rc < -1)
		{
			log_error ("Failed to read sam alignment");
			success = 0; goto Exit;
		}

Exit:

	if (hdr != NULL)
		bam_hdr_destroy (hdr);

	if (align != NULL)
		bam_destroy1 (align);

	if (in != NULL)
		{
			if (sam_close (in) < 0)
				{
					log_errno_error ("Failed to close input stream");
					success = 0;
				}
		}

	if (out != NULL)
		{
			if (sam_close (out) < 0)
				{
					log_errno_error ("Failed to close output stream");
					success = 0;
				}
		}

	return success;
}

int
sam_to_bam (const char *input_file, const char *output_file)
{
	log_trace ("inside '%s'", __func__);
	assert (input_file != NULL);

	int success = 1;
	FILE *fp = NULL;

	fp = xfopen (input_file, "r");
	success = sam_to_bam_fp (fp, output_file);

	xfclose (fp);
	return success;
}

int
sam_test_sorted_order (bam_hdr_t *hdr, const char *value)
{
	assert (hdr != NULL && value != NULL);

	kstring_t sorted_by = KS_INITIALIZE;
	int success = 0;

	// The tag SO of the line @HD, at any place
	if (sam_hdr_find_tag_hd (hdr, "SO", &sorted_by) == 0)
		success = !strcmp (sorted_by.s, value);

	ks_free (&sorted_by);
	return success;
}
