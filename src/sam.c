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
#include <htslib/bgzf.h>
#include <htslib/cram.h>
#include <htslib/kstring.h>
#include <fcntl.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <errno.h>
#include <time.h>
#include <assert.h>
#include "wrapper.h"
#include "utils.h"
#include "log.h"
#include "sam.h"

#define SAM_RETRY_MAX     2
#define SAM_RETRY_DELAY   2000

// The retries of htslib: About 5 min of a dropped connection
#define SAM_HTS_RETRY_MAX         "10"
#define SAM_HTS_RETRY_DELAY       "1000"
#define SAM_HTS_RETRY_MAX_DELAY   "60000"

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
 * A failure that does not go away by trying again: An
 * unsupported scheme, a bad URL (EINVAL), a method or
 * feature not supported by the server (ENOSYS, EROFS),
 * too many redirections (ELOOP)
 */
static int
is_permanent (int errnum)
{
	return errnum == EPROTONOSUPPORT || errnum == EINVAL
		|| errnum == ENOSYS || errnum == EROFS || errnum == ELOOP;
}

static long
retry_env (const char *name, long value)
{
	const char *env = getenv (name);
	char *end = NULL;
	long v = 0;

	if (env == NULL || *env == '\0')
		return value;

	v = strtol (env, &end, 10);

	return *end == '\0' && v >= 0 ? v : value;
}

static void
retry_default (const char *name, const char *value)
{
	const char *env = getenv (name);

	if ((env == NULL || *env == '\0') && setenv (name, value, 1) < 0)
		log_errno_fatal ("Failed to set '%s'", name); // LCOV_EXCL_LINE: Out of memory
}

/*
 * The retries of htslib (hfile_libcurl): Read from the
 * environment at each remote file opened - no function
 * sets them. Its defaults (3 times within 3.5s) do not
 * outlast a connection dropped for a few minutes: 10
 * times, waiting 1s, 2s, 4s ... up to 60s. The ones set
 * by the user are kept
 */
void
sam_set_retry_defaults (void)
{
	retry_default ("HTS_RETRY_MAX", SAM_HTS_RETRY_MAX);
	retry_default ("HTS_RETRY_DELAY", SAM_HTS_RETRY_DELAY);
	retry_default ("HTS_RETRY_MAX_DELAY", SAM_HTS_RETRY_MAX_DELAY);
}

/*
 * The retries of remote files, by htslib and sideRETRO
 */
void
sam_log_retry (void)
{
	const char *names[] = {"HTS_RETRY_MAX", "HTS_RETRY_DELAY", "HTS_RETRY_MAX_DELAY"};
	const char *values[3] = {0};
	int i = 0;

	for (i = 0; i < 3; i++)
		{
			values[i] = getenv (names[i]);
			if (values[i] == NULL || *values[i] == '\0')
				values[i] = "default";
		}

	log_debug ("Retries of remote files: htslib %s times (HTS_RETRY_MAX), "
			"first wait %s ms (HTS_RETRY_DELAY), longest wait %s ms "
			"(HTS_RETRY_MAX_DELAY) - then sideRETRO %ld times (SIDER_RETRY_MAX), "
			"first wait %ld ms (SIDER_RETRY_DELAY)", values[0], values[1], values[2],
			retry_env ("SIDER_RETRY_MAX", SAM_RETRY_MAX),
			retry_env ("SIDER_RETRY_DELAY", SAM_RETRY_DELAY));
}

/*
 * A file read by the S3 plugin of htslib: s3://,
 * s3+http:// or s3+https://
 */
int
sam_is_s3 (const char *path)
{
	if (!is_url (path))
		return 0;

	return strncasecmp (path, "s3://", 5) == 0
		|| strncasecmp (path, "s3+", 3) == 0;
}

/*
 * The S3 plugin of htslib reads the file in parts,
 * without the retries and the timeout of a stalled
 * transfer (HTS_RETRY_*, HTS_LOW_SPEED_*) - which the
 * https:// of a public bucket has
 */
void
sam_warn_s3 (int n)
{
	if (n <= 0)
		return;

	log_warn ("%d alignment file%s read by s3://: htslib does not try s3:// "
			"again after a dropped connection, nor stops a stalled transfer - "
			"the run may fail or hang. For a public bucket, prefer "
			"https://BUCKET.s3.amazonaws.com/KEY", n, n > 1 ? "s" : "");
}

/*
 * The remote 'path' failed by 'errnum' at the 'attempt':
 * Wait and return 1 to try again - a busy server or a
 * dropped connection, beyond the retries of htslib. Not
 * a local or missing file, nor a permanent failure.
 * SIDER_RETRY_MAX attempts, the first one after
 * SIDER_RETRY_DELAY ms, doubled each time. errno is kept
 */
static int
retry_remote (const char *path, int attempt, int errnum)
{
	struct timespec ts = {};
	long delay = 0;
	int i = 0;

	if (!is_url (path) || is_missing (errnum) || is_permanent (errnum)
			|| attempt >= retry_env ("SIDER_RETRY_MAX", SAM_RETRY_MAX))
		{
			errno = errnum;
			return 0;
		}

	delay = retry_env ("SIDER_RETRY_DELAY", SAM_RETRY_DELAY);
	for (i = 0; i < attempt; i++)
		delay *= 2;

	log_warn ("Failed to read '%s': %s: Try again in %.1fs (%d/%ld)",
			path, errnum ? strerror (errnum) : "No reason given", delay / 1000.0,
			attempt + 1, retry_env ("SIDER_RETRY_MAX", SAM_RETRY_MAX));

	ts.tv_sec = delay / 1000;
	ts.tv_nsec = (delay % 1000) * 1000000L;
	nanosleep (&ts, NULL);

	errno = errnum;
	return 1;
}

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
	int attempt = 0;
	int rc = 0;

	do
		{
			// Not a stale errno from before
			errno = 0;
			fp = hopen (path, "r");
		}
	while (fp == NULL && retry_remote (path, attempt++, errno));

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
 * The remote index 'fnidx' of 'path', given to htslib as
 * 'fnidx_arg'. NULL with errno ENOENT, if missing - or
 * another errno, if it failed to be read even after the
 * retries
 */
static hts_idx_t *
load_remote_index (samFile *fp, const char *path, const char *fnidx,
		const char *fnidx_arg)
{
	hts_idx_t *idx = NULL;
	hFILE *probe = NULL;
	int errnum = 0;
	int attempt = 0;

	do
		{
			// Quietly: htslib logs an error for a missing
			// CRAM index
			errno = 0;
			probe = hopen (fnidx, "r");

			if (probe == NULL)
				{
					errnum = errno;
					continue;
				}

			hclose_abruptly (probe);
			idx = sam_index_load3 (fp, path, fnidx_arg, HTS_IDX_SILENT_FAIL);

			// It exists: Not a missing file anymore
			if (idx == NULL)
				errnum = errno && !is_missing (errno) ? errno : EIO;
		}
	while (idx == NULL && retry_remote (fnidx, attempt++, errnum));

	if (idx == NULL)
		errno = is_missing (errnum) ? ENOENT : errnum;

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
 * The index of 'path', opened as 'fp', can be read: 1, or
 * 0 without index - or -1 when an existing index failed
 * to be read, with errno
 */
int
sam_index_found (samFile *fp, const char *path)
{
	assert (fp != NULL && path != NULL);

	hts_idx_t *idx = NULL;
	int errnum = 0;
	int rc = -1;

	idx = sam_load_index (fp, path);
	errnum = errno;

	if (idx != NULL)
		rc = 1;
	else if (errnum == ENOENT)
		rc = 0;

	hts_idx_destroy (idx);

	errno = errnum;
	return rc;
}

/*
 * Open 'path' and read its header at 'hdr': A remote file
 * is tried again after a busy server or a dropped
 * connection. The CRAM reference and the decompression
 * threads (if any) before the header, as htslib needs.
 * NULL with errno, if it failed
 */
samFile *
sam_open_header (const char *path, const char *cram_reference,
		int threads, bam_hdr_t **hdr)
{
	assert (path != NULL && hdr != NULL);

	samFile *fp = NULL;
	int errnum = 0;
	int attempt = 0;

	*hdr = NULL;

	do
		{
			errno = 0;
			fp = sam_open (path, "r");

			if (fp == NULL)
				{
					errnum = errno;
					continue;
				}

			sam_set_cram_reference (fp, path, cram_reference);

			if (threads > 0 && hts_set_threads (fp, threads) < 0)
				log_error ("Failed to set %d decompression threads for '%s'",
						threads, path);

			*hdr = sam_hdr_read (fp);

			if (*hdr != NULL)
				return fp;

			// It was opened: Not a missing file anymore
			errnum = errno && !is_missing (errno) ? errno : EIO;
			sam_close (fp);
			fp = NULL;
		}
	while (retry_remote (path, attempt++, errnum));

	errno = errnum;
	return NULL;
}

/*
 * htslib can find the reference of the CRAM 'path': Given
 * by the user (--cram-reference), by REF_PATH or REF_CACHE,
 * or by the tag 'UR' of every @SQ - a local file. Since
 * htslib 1.22, it does not download it from EBI anymore.
 * An @SQ without 'M5' has no reference to look up: Its
 * CRAM keeps the sequences (no_ref), or htslib embedded
 * the reference - or the reading fails, with the hint
 * of sam_read_error. By the header 'hdr' of the CRAM
 */
int
sam_cram_reference_found (bam_hdr_t *hdr, const char *cram_reference)
{
	assert (hdr != NULL);

	kstring_t ur = KS_INITIALIZE;
	const char *env = NULL;
	const char *file = NULL;
	int found = 1;
	int i = 0;

	if (cram_reference != NULL)
		return 1;

	if (((env = getenv ("REF_PATH")) != NULL && *env != '\0')
			|| ((env = getenv ("REF_CACHE")) != NULL && *env != '\0'))
		return 1;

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

	return found;
}

/*
 * A digest of what defines the alignments: The
 * names and lengths of the references (@SQ), in order, and
 * the read groups (@RG). Not the whole header: A conversion
 * between BAM and CRAM, or a new header, adds @PG lines and
 * changes UR or M5 tags, with the same alignments. Returns
 * the MD5 of the header 'hdr' as hexadecimal
 */
char *
sam_header_md5 (bam_hdr_t *hdr)
{
	assert (hdr != NULL);

	kstring_t line = KS_INITIALIZE;
	hts_md5_context *ctx = NULL;
	unsigned char digest[16] = {};
	char hex[33] = {};
	char *len = NULL;
	int i = 0;

	ctx = hts_md5_init ();
	if (ctx == NULL)
		log_fatal ("Failed to compute the MD5 of the header"); // LCOV_EXCL_LINE: out of memory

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
 * The format of the CRAM reference 'path' into 'fmt',
 * tried again as a remote file: 0 - or -1 with errno
 */
static int
detect_reference (const char *path, htsFormat *fmt)
{
	hFILE *fp = NULL;
	int attempt = 0;
	int errnum = 0;
	int rc = 0;

	do
		{
			errno = 0;
			fp = hopen (path, "r");
		}
	while (fp == NULL && retry_remote (path, attempt++, errno));

	if (fp == NULL)
		return -1;

	rc = hts_detect_format2 (fp, path, fmt);
	errnum = errno ? errno : EIO;

	hclose_abruptly (fp);

	if (rc < 0)
		{
			errno = errnum;
			return -1;
		}

	return 0;
}

/*
 * The remote 'path' exists: 1, 0 if missing - or -1
 * with errno, if it failed to be read
 */
static int
remote_exists (const char *path)
{
	hFILE *fp = NULL;
	int attempt = 0;

	do
		{
			errno = 0;
			fp = hopen (path, "r");
		}
	while (fp == NULL && retry_remote (path, attempt++, errno));

	if (fp != NULL)
		{
			hclose_abruptly (fp);
			return 1;
		}

	return is_missing (errno) ? 0 : -1;
}

/*
 * htslib reads the CRAM reference 'path' by parts: A
 * FASTA, plain or compressed by bgzip - and not by gzip,
 * which cannot be read by parts. A remote one needs its
 * index '.fai' beside it - and '.gzi', if compressed:
 * htslib cannot create them there. NULL - or why it
 * fails, to be freed
 */
char *
sam_check_cram_reference (const char *path)
{
	assert (path != NULL);

	htsFormat fmt = {0};
	char *reason = NULL;
	char *index = NULL;
	const char *exts[] = {".fai", ".gzi"};
	int found = 0;
	int i = 0;

	if (detect_reference (path, &fmt) < 0)
		{
			xasprintf (&reason, "Failed to read it: %s", strerror (errno));
			goto RET;
		}

	if (fmt.compression == gzip)
		{
			xasprintf (&reason, "Compressed by gzip: htslib needs it "
					"compressed by bgzip, or not compressed");
			goto RET;
		}

	// A local FASTA was checked by fasta_check_format
	if (!is_url (path))
		goto RET;

	if (fmt.format != fasta_format)
		{
			xasprintf (&reason, "Not a FASTA file");
			goto RET;
		}

	for (i = 0; i < (fmt.compression == bgzf ? 2 : 1); i++)
		{
			xasprintf (&index, "%s%s", path, exts[i]);
			found = remote_exists (index);

			if (found == 0)
				xasprintf (&reason, "No index '%s': htslib cannot create "
						"it beside a remote FASTA", index);
			else if (found < 0)
				xasprintf (&reason, "Failed to read its index '%s': %s",
						index, strerror (errno));

			xfree (index);

			if (reason != NULL)
				break;
		}

RET:
	return reason;
}

/*
 * Without its index '.fai' - and '.gzi', if compressed
 * by bgzip - htslib creates it beside the FASTA: It
 * fails without write access there
 */
void
sam_warn_cram_reference_index (const char *cram_reference)
{
	htsFormat fmt = {0};
	char *index = NULL;
	const char *exts[] = {".fai", ".gzi"};
	int n = 1;
	int i = 0;

	if (cram_reference == NULL || is_url (cram_reference))
		return;

	if (detect_reference (cram_reference, &fmt) == 0 && fmt.compression == bgzf)
		n = 2;

	for (i = 0; i < n; i++)
		{
			xasprintf (&index, "%s%s", cram_reference, exts[i]);

			if (!exists (index))
				log_warn ("--cram-reference '%s' has no index '%s': htslib creates it "
						"beside the FASTA, which needs write access there", cram_reference, index);

			xfree (index);
		}
}

/*
 * The stream under the samFile 'fp': BGZF for a BAM or a
 * compressed SAM, cram_fd for a CRAM - as hts_hfile of
 * htslib, which is not exported
 */
static hFILE *
sam_hfile (samFile *fp)
{
	switch (hts_get_format (fp)->format)
		{
		case cram:
			return cram_fd_get_fp (fp->fp.cram);
		case bam:
			return fp->fp.bgzf->fp;
		case sam:
			return hts_get_format (fp)->compression != no_compression
				? fp->fp.bgzf->fp
				: fp->fp.hfile;
		default: // LCOV_EXCL_LINE: Only SAM, BAM and CRAM are opened
			return NULL; // LCOV_EXCL_LINE
		}
}

/*
 * Why reading an alignment from 'fp' failed: The stream
 * failed - as a remote file whose connection dropped,
 * even after the retries of htslib - or the file is
 * corrupt. A CRAM may also have no reference, or
 * another one
 */
const char *
sam_read_error (samFile *fp)
{
	assert (fp != NULL);

	hFILE *hfp = NULL;

	hfp = sam_hfile (fp);
	if (hfp != NULL && herrno (hfp))
		return strerror (herrno (hfp));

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
