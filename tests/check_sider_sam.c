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
#include <errno.h>
#include <string.h>
#include <check.h>
#include "check_sider.h"
#include <sys/resource.h>
#include <signal.h>
#include <unistd.h>
#include <dirent.h>
#include <sys/stat.h>
#include <sys/wait.h>

#include "../src/utils.h"
#include "../src/wrapper.h"
#include "../src/sam.h"
#include "../src/str.h"
#include <htslib/faidx.h>
#include <htslib/bgzf.h>
#include <zlib.h>
#include <htslib/bgzf.h>

static const char *sam_str =
	"@SQ\tSN:PONGA\tLN:520052\n"
	"@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188	CL:bwa mem -t 1 ponga/ponga.fa ponga.fastq\n"
	"ponga1\t0\tPONGA\t35361\t0\t10M\t*\t0\t0\tATCGATCGAT\t!!!!!!!!!!\tNM:i:0\tMD:Z:52\tAS:i:52\tXS:i:52\n"
	"ponga2\t4\t*\t0\t0\t*\t*\t0\t0\tATCGATCGAA\t!!!!!!!!!!\tAS:i:0\tXS:i:0\n"
	"ponga3\t4\t*\t0\t0\t*\t*\t0\t0\tATCGATCGAA\t!!!!!!!!!!\tAS:i:0\tXS:i:0\n"
	"ponga4\t4\t*\t0\t0\t*\t*\t0\t0\tATCGATCGAA\t!!!!!!!!!!\tAS:i:0\tXS:i:0\n"
	"ponga5\t4\t*\t0\t0\t*\t*\t0\t0\tATCGATCGAA\t!!!!!!!!!!\tAS:i:0\tXS:i:0\n"
	"ponga6\t4\t*\t0\t0\t*\t*\t0\t0\tATCGATCGAA\t!!!!!!!!!!\tAS:i:0\tXS:i:0\n"
	"ponga7\t4\t*\t0\t0\t*\t*\t0\t0\tATCGATCGAA\t!!!!!!!!!!\tAS:i:0\tXS:i:0\n";

static void
create_sam_fd (int fd)
{
	FILE *fp = xfdopen (fd, "w");
	fprintf (fp, sam_str, "");
	xfclose (fp);
}

START_TEST (test_sam_to_bam)
{
	char sam_file1[] = "/tmp/ponga_sam-XXXXXX";
	char sam_file2[] = "/tmp/ponga_sam-XXXXXX";
	char bam_file[]  = "/tmp/ponga_bam-XXXXXX";

	int sam_fd1 = xmkstemp (sam_file1);
	create_sam_fd (sam_fd1);

	xmkstemp (sam_file2);
	xmkstemp (bam_file);

	ck_assert_int_eq (sam_to_bam (sam_file1, bam_file), 1);

	if (which ("samtools"))
		{
			char *cmd1 = NULL;
			char *cmd2 = NULL;

			xasprintf (&cmd1, "samtools view -h %s -o %s 2> /dev/null",
					bam_file, sam_file2);
			xasprintf (&cmd2, "diff -q %s %s 2>&1 > /dev/null",
					sam_file1, sam_file2);

			ck_assert_int_eq (system (cmd1), 0);
			ck_assert_int_eq (system (cmd2), 0);

			xfree (cmd1);
			xfree (cmd2);
		}

	xunlink (sam_file1);
	xunlink (sam_file2);
	xunlink (bam_file);
}
END_TEST

START_TEST (test_sam_to_bam_fp)
{
	char sam_file[] = "/tmp/ponga_sam-XXXXXX";
	char bam_file[] = "/tmp/ponga_bam-XXXXXX";

	int sam_fd = xmkstemp (sam_file);
	create_sam_fd (sam_fd);

	xmkstemp (bam_file);

	FILE *fp = xfopen (sam_file, "r");
	ck_assert_int_eq (sam_to_bam_fp (fp, bam_file), 1);

	xfclose (fp);

	xunlink (sam_file);
	xunlink (bam_file);
}
END_TEST

START_TEST (test_sam_test_sorted_order)
{
	const char *queryname = "@HD\tVN:1.0\tSO:queryname\n";
	const char *coordinate = "@HD\tVN:1.6\tSO:coordinate\n";
	const char *swapped = "@HD\tSO:queryname\tGO:query\tVN:1.6\n";
	const char *unsorted = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n";
	const char *no_hd = "@SQ\tSN:chr1\tLN:100\n";

	bam_hdr_t *hdr = NULL;

	hdr = sam_hdr_parse (strlen (queryname), queryname);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "queryname"), 1);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "coordinate"), 0);
	bam_hdr_destroy (hdr);

	hdr = sam_hdr_parse (strlen (coordinate), coordinate);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "coordinate"), 1);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "queryname"), 0);
	bam_hdr_destroy (hdr);

	// The tag SO at any place of @HD
	hdr = sam_hdr_parse (strlen (swapped), swapped);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "queryname"), 1);
	bam_hdr_destroy (hdr);

	// Without SO, or without @HD at all
	hdr = sam_hdr_parse (strlen (unsorted), unsorted);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "queryname"), 0);
	bam_hdr_destroy (hdr);

	hdr = sam_hdr_parse (strlen (no_hd), no_hd);
	ck_assert_int_eq (sam_test_sorted_order (hdr, "queryname"), 0);
	bam_hdr_destroy (hdr);
}
END_TEST

START_TEST (test_sam_strerror)
{
	ck_assert_str_eq (sam_strerror ("ponga.bam", 0), "Failed to open");
	ck_assert_str_eq (sam_strerror ("ponga.bam", ENOENT), strerror (ENOENT));
	ck_assert_str_eq (sam_strerror ("https://ponga.invalid/ponga.bam", EDESTADDRREQ),
			"Could not resolve the host");

	// Only a URL has a host
	ck_assert_str_eq (sam_strerror ("ponga.bam", EDESTADDRREQ),
			strerror (EDESTADDRREQ));

	// An htslib with remote access has no hint to give,
	// and a local file has no protocol to support
	if (hts_test_feature (HTS_FEATURE_LIBCURL) != NULL
			&& hts_test_feature (HTS_FEATURE_S3) != NULL)
		ck_assert_str_eq (sam_strerror ("s3://ponga/ponga.bam", EPROTONOSUPPORT),
				strerror (EPROTONOSUPPORT));

	ck_assert_str_eq (sam_strerror ("ponga.bam", EPROTONOSUPPORT),
			strerror (EPROTONOSUPPORT));
}
END_TEST

static void
write_file (char *path, const char *body)
{
	int fd = xmkstemp (path);
	FILE *fp = xfdopen (fd, "w");
	xfprintf (fp, "%s", body);
	xfclose (fp);
}

START_TEST (test_sam_to_bam_fp_closed_fatal)
{
	// The fd under the stream is closed: It cannot be duplicated
	char sam[] = "/tmp/ponga.sam.XXXXXX";
	FILE *fp = NULL;

	write_file (sam, sam_str);
	fp = xfopen (sam, "r");
	close (fileno (fp));

	sam_to_bam_fp (fp, "/tmp/ponga.bam");
}
END_TEST

START_TEST (test_sam_to_bam_output_fatal)
{
	char sam[] = "/tmp/ponga.sam.XXXXXX";

	write_file (sam, sam_str);
	sam_to_bam (sam, "/it-must-not-exist/ponga.bam");
}
END_TEST

START_TEST (test_sam_to_bam_faults)
{
	char sam[] = "/tmp/ponga.sam.XXXXXX";
	char bam[] = "/tmp/ponga.bam.XXXXXX";
	char bad[] = "/tmp/ponga.bad.XXXXXX";
	char out[] = "/tmp/ponga.out.XXXXXX";
	int fd = 0;

	write_file (sam, sam_str);

	// Truncated BAM as input: The header cannot be read
	fd = xmkstemp (bam);
	close (fd);
	ck_assert_int_eq (sam_to_bam (sam, bam), 1);
	ck_assert_int_eq (truncate (bam, 20), 0);

	fd = xmkstemp (out);
	close (fd);
	ck_assert_int_eq (sam_to_bam (bam, out), 0);

	// A broken record
	write_file (bad,
		"@SQ\tSN:PONGA\tLN:520052\n"
		"ponga1\tponga\tPONGA\t35361\t0\t10M\t*\t0\t0\tATCGATCGAT\t!!!!!!!!!!\n");
	ck_assert_int_eq (sam_to_bam (bad, out), 0);

	xunlink (sam);
	xunlink (bam);
	xunlink (bad);
	xunlink (out);
}
END_TEST

START_TEST (test_sam_to_bam_full)
{
	char sam[] = "/tmp/ponga.sam.XXXXXX";

	// /dev/full as output: The header cannot be written,
	// neither the output stream closed
	write_file (sam, sam_str);
	ck_assert_int_eq (sam_to_bam (sam, "/dev/full"), 0);
	xunlink (sam);
}
END_TEST

START_TEST (test_sam_to_bam_write_fail)
{
	char sam[] = "/tmp/ponga.sam.XXXXXX";
	char out[] = "/tmp/ponga.out.XXXXXX";
	struct rlimit limit = {.rlim_cur = 4096, .rlim_max = RLIM_INFINITY};
	FILE *fp = NULL;
	int fd = 0;
	int i = 0;

	// Many records, so the BGZF blocks are flushed while
	// writing them, after the header
	fd = xmkstemp (sam);
	fp = xfdopen (fd, "w");
	xfprintf (fp, "@SQ\tSN:PONGA\tLN:520052\n");
	for (i = 0; i < 20000; i++)
		xfprintf (fp, "ponga%d\t0\tPONGA\t%d\t60\t10M\t*\t0\t0\tATCGATCGAT\t!!!!!!!!!!\n",
				i, i + 1);
	xfclose (fp);

	fd = xmkstemp (out);
	close (fd);

	// The output file cannot grow beyond 4KiB: The header fits,
	// the records do not (EFBIG instead of SIGXFSZ)
	signal (SIGXFSZ, SIG_IGN);
	ck_assert_int_eq (setrlimit (RLIMIT_FSIZE, &limit), 0);

	ck_assert_int_eq (sam_to_bam (sam, out), 0);

	xunlink (sam);
	xunlink (out);
}
END_TEST

static int
check_format_of (int (*check) (const char *), const char *content)
{
	char path[] = "/tmp/ponga_check-XXXXXX";
	FILE *fp = NULL;
	int rc = 0;

	fp = xfdopen (xmkstemp (path), "w");
	xfprintf (fp, "%s", content);
	xfclose (fp);

	rc = check (path);
	xunlink (path);

	return rc;
}

START_TEST (test_sam_check_format)
{
	char sam_file[] = "/tmp/ponga_sam-XXXXXX";
	char bam_file[] = "/tmp/ponga_bam-XXXXXX";

	// SAM with header, and without it: An alignment
	ck_assert_int_eq (check_format_of (sam_check_format, sam_str), 1);
	ck_assert_int_eq (check_format_of (sam_check_format,
				"ponga1\t0\tPONGA\t35361\t0\t10M\t*\t0\t0\tATCGATCGAT\t!!!!!!!!!!\n"), 1);

	// BAM
	create_sam_fd (xmkstemp (sam_file));
	xmkstemp (bam_file);
	ck_assert_int_eq (sam_to_bam (sam_file, bam_file), 1);
	ck_assert_int_eq (sam_check_format (bam_file), 1);

	// htslib takes any text for SAM: Not FASTA, GTF, nothing
	ck_assert_int_eq (check_format_of (sam_check_format,
				">chr1\nACGT\n"), 0);
	ck_assert_int_eq (check_format_of (sam_check_format,
				"chr1\tHAVANA\texon\t11869\t12227\t.\t+\t.\tgene_name \"DDX11L1\";\n"), 0);
	ck_assert_int_eq (check_format_of (sam_check_format, ""), 0);

	// It cannot open them: errno tells why
	errno = 0;
	ck_assert_int_eq (sam_check_format ("/tmp/pongatrongaflofa.bam"), -1);
	ck_assert_int_eq (errno, ENOENT);

	errno = 0;
	ck_assert_int_eq (sam_check_format ("ponga://x/ponga.bam"), -1);
	ck_assert_int_eq (errno, EPROTONOSUPPORT);

	xunlink (sam_file);
	xunlink (bam_file);
}
END_TEST

/*
 * A HTTP server at localhost with ranges - as htslib
 * reads a remote file - serving the files at 'dir'.
 * Its port at 'port'. Python's http.server has no ranges.
 * A file 'x.status' with 'code n' answers 'code' to the
 * next n requests of 'x' (n = -1: always). A file 'x.drop'
 * with 'n k' drops the connection of the k-th request of
 * 'x' after n bytes - a while after, as a real one - and
 * answers 503 to the next ones
 */
static const char http_server_py[] =
		"import http.server, os, re, time\n"
		"class H(http.server.SimpleHTTPRequestHandler):\n"
		"    def log_message(self, *args):\n"
		"        pass\n"
		"    def send_head(self):\n"
		"        path = self.translate_path(self.path)\n"
		"        status = path + '.status'\n"
		"        if os.path.isfile(status):\n"
		"            code, n = open(status).read().split()\n"
		"            if n != '0':\n"
		"                if n != '-1':\n"
		"                    open(status, 'w').write('%s %d' % (code, int(n) - 1))\n"
		"                self.send_error(int(code))\n"
		"                return None\n"
		"        if not os.path.isfile(path):\n"
		"            self.send_error(404)\n"
		"            return None\n"
		"        if os.path.isfile(path + '.drop') and open(path + '.drop').read().split()[1] == '0':\n"
		"            self.send_error(503)\n"
		"            return None\n"
		"        f = open(path, 'rb')\n"
		"        size = os.fstat(f.fileno()).st_size\n"
		"        m = re.match(r'bytes=(\\d+)-(\\d*)$', self.headers.get('Range', ''))\n"
		"        start, end = 0, size - 1\n"
		"        if m:\n"
		"            start = int(m.group(1))\n"
		"            if m.group(2):\n"
		"                end = min(int(m.group(2)), size - 1)\n"
		"            if start >= size:\n"
		"                f.close()\n"
		"                self.send_response(416)\n"
		"                self.send_header('Content-Range', 'bytes */%d' % size)\n"
		"                self.end_headers()\n"
		"                return None\n"
		"            self.send_response(206)\n"
		"            self.send_header('Content-Range', 'bytes %d-%d/%d' % (start, end, size))\n"
		"        else:\n"
		"            self.send_response(200)\n"
		"        self.send_header('Content-Length', str(end - start + 1))\n"
		"        self.send_header('Accept-Ranges', 'bytes')\n"
		"        self.end_headers()\n"
		"        f.seek(start)\n"
		"        self.remaining = end - start + 1\n"
		"        return f\n"
		"    def copyfile(self, src, dst):\n"
		"        drop = self.translate_path(self.path) + '.drop'\n"
		"        if os.path.isfile(drop):\n"
		"            n, k = open(drop).read().split()\n"
		"            if k == '1':\n"
		"                open(drop, 'w').write('%s 0' % n)\n"
		"                dst.write(src.read(min(self.remaining, int(n))))\n"
		"                dst.flush()\n"
		"                time.sleep(0.5)\n"
		"                self.close_connection = True\n"
		"                return\n"
		"            open(drop, 'w').write('%s %d' % (n, int(k) - 1))\n"
		"        dst.write(src.read(self.remaining))\n"
		"server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), H)\n"
		"print(server.server_address[1], flush=True)\n"
		"server.serve_forever()\n";

static pid_t
start_http_server (const char *dir, int *port)
{
	int fd[2];
	pid_t pid;
	FILE *fp = NULL;

	ck_assert_int_eq (pipe (fd), 0);

	pid = fork ();
	ck_assert_int_ge (pid, 0);

	if (pid == 0)
		{
			dup2 (fd[1], STDOUT_FILENO);
			close (fd[0]);
			close (fd[1]);

			if (chdir (dir) == 0)
				execlp ("python3", "python3", "-c", http_server_py, (char *) NULL);

			_exit (127);
		}

	close (fd[1]);
	fp = xfdopen (fd[0], "r");
	ck_assert_int_eq (fscanf (fp, "%d", port), 1);
	xfclose (fp);

	return pid;
}

static void
write_alignments (const char *sam_text, const char *path, const char *mode)
{
	char sam_file[] = "/tmp/ponga_idx_sam-XXXXXX";
	samFile *in = NULL;
	samFile *out = NULL;
	bam_hdr_t *hdr = NULL;
	bam1_t *align = NULL;
	FILE *fp = NULL;

	fp = xfdopen (xmkstemp (sam_file), "w");
	xfprintf (fp, "%s", sam_text);
	xfclose (fp);

	in = sam_open (sam_file, "r");
	out = sam_open (path, mode);
	ck_assert_ptr_nonnull (in);
	ck_assert_ptr_nonnull (out);

	// A CRAM without reference: It keeps the bases
	if (!strcmp (mode, "wc"))
		ck_assert_int_eq (hts_set_opt (out, CRAM_OPT_NO_REF, 1), 0);

	hdr = sam_hdr_read (in);
	ck_assert_int_eq (sam_hdr_write (out, hdr), 0);

	align = bam_init1 ();
	while (sam_read1 (in, hdr, align) >= 0)
		ck_assert_int_ge (sam_write1 (out, hdr, align), 0);

	bam_destroy1 (align);
	bam_hdr_destroy (hdr);
	sam_close (in);
	sam_close (out);
	xunlink (sam_file);
}

/*
 * Reads at tid:beg-end of 'url' through its index
 * from sam_load_index - or -1 without index
 */
static int
count_by_index (const char *url, int tid, int beg, int end)
{
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	hts_idx_t *idx = NULL;
	hts_itr_t *itr = NULL;
	bam1_t *align = NULL;
	int n = 0;

	fp = sam_open (url, "r");
	ck_assert_ptr_nonnull (fp);
	hdr = sam_hdr_read (fp);
	ck_assert_ptr_nonnull (hdr);

	idx = sam_load_index (fp, url);

	if (idx == NULL)
		{
			n = -1;
			goto Exit;
		}

	itr = sam_itr_queryi (idx, tid, beg - 1, end);
	ck_assert_ptr_nonnull (itr);

	align = bam_init1 ();
	while (sam_itr_next (fp, itr, align) >= 0)
		n++;

	bam_destroy1 (align);
	sam_itr_destroy (itr);
	hts_idx_destroy (idx);

Exit:
	bam_hdr_destroy (hdr);
	sam_close (fp);
	return n;
}

static int
count_files (const char *dir)
{
	DIR *d = opendir (dir);
	struct dirent *e = NULL;
	int n = 0;

	ck_assert_ptr_nonnull (d);

	while ((e = readdir (d)) != NULL)
		if (strcmp (e->d_name, ".") && strcmp (e->d_name, ".."))
			n++;

	closedir (d);
	return n;
}

/*
 * A FASTA reference for the contigs of the alignment
 * file 'in' (its @SQ), with 'len' bases each from
 * 'seed', and its index '.fai'
 */
void
write_cram_reference (const char *in, const char *ref, int len, unsigned seed)
{
	const char bases[] = "ACGT";
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	FILE *out = NULL;
	int i = 0;
	int j = 0;

	fp = sam_open (in, "r");
	ck_assert_ptr_nonnull (fp);
	hdr = sam_hdr_read (fp);
	ck_assert_ptr_nonnull (hdr);

	out = xfopen (ref, "w");

	for (i = 0; i < sam_hdr_nref (hdr); i++)
		{
			xfprintf (out, ">%s\n", sam_hdr_tid2name (hdr, i));

			for (j = 0; j < len; j++)
				{
					seed = seed * 1103515245 + 12345;
					fputc (bases[(seed >> 16) & 3], out);

					if ((j + 1) % 60 == 0 || j == len - 1)
						fputc ('\n', out);
				}
		}

	xfclose (out);
	bam_hdr_destroy (hdr);
	sam_close (fp);

	ck_assert_int_eq (fai_build (ref), 0);
}

/*
 * The alignment file 'in' as the CRAM 'cram', against
 * the reference 'ref' (write_cram_reference): Its @SQ
 * lengths are the ones of the reference
 */
void
write_cram (const char *in, const char *cram, const char *ref, int len)
{
	samFile *fp = NULL;
	samFile *out = NULL;
	bam_hdr_t *hdr = NULL;
	bam1_t *align = NULL;
	char ln[32];
	int i = 0;

	fp = sam_open (in, "r");
	out = sam_open (cram, "wc");
	ck_assert_ptr_nonnull (fp);
	ck_assert_ptr_nonnull (out);

	ck_assert_int_eq (hts_set_opt (out, CRAM_OPT_REFERENCE, ref), 0);

	hdr = sam_hdr_read (fp);
	ck_assert_ptr_nonnull (hdr);

	snprintf (ln, sizeof (ln), "%d", len);
	for (i = 0; i < sam_hdr_nref (hdr); i++)
		ck_assert_int_eq (sam_hdr_update_line (hdr, "SQ", "SN",
					sam_hdr_tid2name (hdr, i), "LN", ln, NULL), 0);

	ck_assert_int_eq (sam_hdr_write (out, hdr), 0);

	align = bam_init1 ();
	while (sam_read1 (fp, hdr, align) >= 0)
		ck_assert_int_ge (sam_write1 (out, hdr, align), 0);

	bam_destroy1 (align);
	bam_hdr_destroy (hdr);
	sam_close (fp);
	ck_assert_int_eq (sam_close (out), 0);
}

static int
read_all (samFile *fp, bam_hdr_t *hdr, int *rc)
{
	bam1_t *align = bam_init1 ();
	int n = 0;

	while ((*rc = sam_read1 (fp, hdr, align)) >= 0)
		n++;

	bam_destroy1 (align);
	return n;
}

/*
 * Reads of the CRAM 'cram' with the reference 'ref' (or
 * none): The last return of sam_read1 at 'rc'
 */
static int
read_cram (const char *cram, const char *ref, int *rc)
{
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	int n = 0;

	fp = sam_open (cram, "r");
	ck_assert_ptr_nonnull (fp);

	sam_set_cram_reference (fp, cram, ref);

	hdr = sam_hdr_read (fp);
	ck_assert_ptr_nonnull (hdr);

	n = read_all (fp, hdr, rc);

	if (*rc < -1)
		ck_assert_ptr_nonnull (strstr (sam_read_error (fp), "CRAM reference"));

	bam_hdr_destroy (hdr);
	sam_close (fp);
	return n;
}

// The header MD5 of 'path', or NULL if its header fails
static char *
header_md5 (const char *path)
{
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	char *md5 = NULL;

	fp = sam_open_header (path, NULL, 0, &hdr);
	if (fp == NULL)
		return NULL;

	md5 = sam_header_md5 (hdr);

	bam_hdr_destroy (hdr);
	sam_close (fp);

	return md5;
}

// The reference of the CRAM 'path' is found - 0 if its header fails
static int
cram_reference_found (const char *path, const char *cram_reference)
{
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	int found = 0;

	fp = sam_open_header (path, NULL, 0, &hdr);
	if (fp == NULL)
		return 0;

	found = sam_cram_reference_found (hdr, cram_reference);

	bam_hdr_destroy (hdr);
	sam_close (fp);

	return found;
}

/*
 * The file opens, but its header cannot be read: A BAM
 * cut inside its header text - htslib reads the header
 * of a CRAM at the opening
 */
START_TEST (test_sam_cram_reference_bad_header)
{
	char bam[] = "/tmp/ponga_bad_header.bam-XXXXXX";
	const char magic[] = "BAM\1";
	int32_t l_text = 100;
	BGZF *fp = NULL;
	bam_hdr_t *hdr = NULL;

	unsetenv ("REF_PATH");
	unsetenv ("REF_CACHE");

	close (xmkstemp (bam));
	fp = bgzf_open (bam, "w");
	ck_assert_ptr_nonnull (fp);

	ck_assert_int_eq (bgzf_write (fp, magic, 4), 4);
	ck_assert_int_eq (bgzf_write (fp, &l_text, 4), 4);
	ck_assert_int_eq (bgzf_write (fp, "@HD", 3), 3);
	ck_assert_int_eq (bgzf_close (fp), 0);

	ck_assert_int_eq (sam_check_format (bam), 1);
	ck_assert_int_eq (cram_reference_found (bam, NULL), 0);

	// A local file: Not tried again
	errno = 0;
	ck_assert_ptr_null (sam_open_header (bam, NULL, 0, &hdr));
	ck_assert_ptr_null (hdr);
	ck_assert_int_eq (errno, EIO);

	xunlink (bam);
}
END_TEST

START_TEST (test_sam_header_md5)
{
	char sam1[] = "/tmp/ponga_md5_1.sam-XXXXXX";
	char sam2[] = "/tmp/ponga_md5_2.sam-XXXXXX";
	char sam3[] = "/tmp/ponga_md5_3.sam-XXXXXX";
	char sam4[] = "/tmp/ponga_md5_4.sam-XXXXXX";
	char bam[] = "/tmp/ponga_md5.bam-XXXXXX";
	char bad[] = "/tmp/ponga_md5_bad.bam-XXXXXX";
	const char magic[] = "BAM\1";
	int32_t l_text = 100;
	BGZF *fp = NULL;
	char *md5 = NULL;
	char *md5_other = NULL;

	// @SQ names and lengths, and @RG lines
	write_file (sam1,
			"@HD\tVN:1.6\tSO:coordinate\n"
			"@SQ\tSN:chr1\tLN:1000\tM5:0123456789abcdef0123456789abcdef\n"
			"@RG\tID:r1\tSM:s1\n"
			"@PG\tID:bwa\tPN:bwa\n");

	md5 = header_md5 (sam1);
	ck_assert_ptr_nonnull (md5);
	ck_assert_str_eq (md5, "09f7c716ec6d87de712b215f9d573abc");

	// Another @HD, @PG and no M5: The same alignments
	write_file (sam2,
			"@HD\tVN:1.4\n"
			"@SQ\tSN:chr1\tLN:1000\n"
			"@RG\tID:r1\tSM:s1\n"
			"@PG\tID:samtools\tPN:samtools\n");

	md5_other = header_md5 (sam2);
	ck_assert_str_eq (md5_other, md5);
	xfree (md5_other);

	// The same as BAM
	close (xmkstemp (bam));
	write_alignments (
			"@SQ\tSN:chr1\tLN:1000\n"
			"@RG\tID:r1\tSM:s1\n", bam, "wb");

	md5_other = header_md5 (bam);
	ck_assert_str_eq (md5_other, md5);
	xfree (md5_other);

	// Another reference length, or another read group
	write_file (sam3,
			"@SQ\tSN:chr1\tLN:999\n"
			"@RG\tID:r1\tSM:s1\n");

	md5_other = header_md5 (sam3);
	ck_assert_str_ne (md5_other, md5);
	xfree (md5_other);

	write_file (sam4,
			"@SQ\tSN:chr1\tLN:1000\n"
			"@RG\tID:r1\tSM:s2\n");

	md5_other = header_md5 (sam4);
	ck_assert_str_ne (md5_other, md5);
	xfree (md5_other);

	// No file, or a header cut short
	ck_assert_ptr_null (header_md5 ("/tmp/ponga_md5_none.bam"));

	close (xmkstemp (bad));
	fp = bgzf_open (bad, "w");
	ck_assert_ptr_nonnull (fp);
	ck_assert_int_eq (bgzf_write (fp, magic, 4), 4);
	ck_assert_int_eq (bgzf_write (fp, &l_text, 4), 4);
	ck_assert_int_eq (bgzf_write (fp, "@HD", 3), 3);
	ck_assert_int_eq (bgzf_close (fp), 0);

	ck_assert_ptr_null (header_md5 (bad));

	xfree (md5);
	xunlink (sam1);
	xunlink (sam2);
	xunlink (sam3);
	xunlink (sam4);
	xunlink (bam);
	xunlink (bad);
}
END_TEST

START_TEST (test_sam_cram_reference)
{
	const char *sam_text =
		"@HD\tVN:1.6\tSO:coordinate\n"
		"@SQ\tSN:chr1\tLN:1000\n"
		"@SQ\tSN:chr2\tLN:1000\n"
		"r1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n"
		"r2\t0\tchr1\t200\t60\t10M\t*\t0\t0\tTTGCAAGCTA\t~~~~~~~~~~\n"
		"r3\t0\tchr2\t300\t60\t10M\t*\t0\t0\tGGCATCAGTC\t~~~~~~~~~~\n";

	char sam_file[] = "/tmp/ponga_cram_sam-XXXXXX";
	char root[] = "/tmp/ponga_cram-XXXXXX";
	char *ref = NULL;
	char *moved = NULL;
	char *wrong = NULL;
	char *cram = NULL;
	char *bam = NULL;
	char *fai = NULL;
	char *moved_fai = NULL;
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	FILE *out = NULL;
	int rc = 0;

	unsetenv ("REF_PATH");
	unsetenv ("REF_CACHE");

	// No file, no header to look at
	ck_assert_int_eq (cram_reference_found ("/it-must-not-exist/ponga.cram", NULL), 0);

	ck_assert_ptr_nonnull (mkdtemp (root));
	xasprintf (&ref, "%s/ref.fa", root);
	xasprintf (&moved, "%s/moved.fa", root);
	xasprintf (&wrong, "%s/wrong.fa", root);
	xasprintf (&cram, "%s/x.cram", root);
	xasprintf (&bam, "%s/x.bam", root);
	xasprintf (&fai, "%s/ref.fa.fai", root);
	xasprintf (&moved_fai, "%s/moved.fa.fai", root);

	out = xfdopen (xmkstemp (sam_file), "w");
	xfprintf (out, "%s", sam_text);
	xfclose (out);

	// The same contigs and lengths, other bases
	write_cram_reference (sam_file, ref, 1000, 7);
	write_cram_reference (sam_file, wrong, 1000, 11);
	write_cram (sam_file, cram, ref, 1000);
	ck_assert_int_eq (sam_to_bam (sam_file, bam), 1);

	// A CRAM, and not a SAM or BAM
	ck_assert_int_eq (sam_check_format (cram), SAM_CHECK_CRAM);
	ck_assert_int_eq (sam_check_format (bam), 1);

	// Its header points to the reference (UR): A local file
	ck_assert_int_eq (cram_reference_found (cram, NULL), 1);
	ck_assert_int_eq (read_cram (cram, NULL, &rc), 3);
	ck_assert_int_eq (rc, -1);

	// The reference is gone: Only by the option or the
	// environment
	ck_assert_int_eq (rename (ref, moved), 0);
	ck_assert_int_eq (rename (fai, moved_fai), 0);

	ck_assert_int_eq (cram_reference_found (cram, NULL), 0);
	ck_assert_int_eq (cram_reference_found (cram, moved), 1);

	setenv ("REF_PATH", "/ponga/%s", 1);
	ck_assert_int_eq (cram_reference_found (cram, NULL), 1);
	unsetenv ("REF_PATH");

	setenv ("REF_CACHE", "/ponga/%2s/%s", 1);
	ck_assert_int_eq (cram_reference_found (cram, NULL), 1);
	unsetenv ("REF_CACHE");

	// An empty variable is not set
	setenv ("REF_PATH", "", 1);
	ck_assert_int_eq (cram_reference_found (cram, NULL), 0);
	unsetenv ("REF_PATH");

	// Read with the option, without any reference, and
	// with the wrong one: Its MD5 does not match
	ck_assert_int_eq (read_cram (cram, moved, &rc), 3);
	ck_assert_int_eq (rc, -1);

	read_cram (cram, NULL, &rc);
	ck_assert_int_lt (rc, -1);

	read_cram (cram, wrong, &rc);
	ck_assert_int_lt (rc, -1);

	// A BAM is left untouched by the option
	fp = sam_open (bam, "r");
	sam_set_cram_reference (fp, bam, wrong);
	hdr = sam_hdr_read (fp);
	ck_assert_int_eq (read_all (fp, hdr, &rc), 3);
	ck_assert_int_eq (rc, -1);
	ck_assert_str_eq (sam_read_error (fp), "The file is corrupt or truncated");
	bam_hdr_destroy (hdr);
	sam_close (fp);

	xunlink (sam_file);
	xfree (fai);
	xasprintf (&fai, "rm -rf %s", root);
	ck_assert_int_eq (system (fai), 0);

	xfree (ref);
	xfree (moved);
	xfree (wrong);
	xfree (cram);
	xfree (bam);
	xfree (fai);
	xfree (moved_fai);
}
END_TEST

START_TEST (test_sam_set_cram_reference_fail)
{
	char sam_file[] = "/tmp/ponga_cram_sam-XXXXXX";
	char cram[] = "/tmp/ponga_cram-XXXXXX";
	char ref[] = "/tmp/ponga_ref-XXXXXX";
	samFile *fp = NULL;
	FILE *out = NULL;

	out = xfdopen (xmkstemp (sam_file), "w");
	xfprintf (out, "@SQ\tSN:chr1\tLN:100\n");
	xfclose (out);

	close (xmkstemp (ref));
	write_cram_reference (sam_file, ref, 100, 7);

	close (xmkstemp (cram));
	write_cram (sam_file, cram, ref, 100);

	xunlink (sam_file);
	xunlink (ref);

	// No such reference
	fp = sam_open (cram, "r");
	xunlink (cram);
	sam_set_cram_reference (fp, cram, "/ponga/ponga.fa");
}
END_TEST

START_TEST (test_sam_load_index)
{
	// Same file names, at different dirs: Each one
	// with its own index, none at the working dir
	// The index of 'a' has no chr1: For 'b', no read
	const char *sam_a =
		"@HD\tVN:1.6\tSO:coordinate\n"
		"@SQ\tSN:chr1\tLN:1000\n"
		"@SQ\tSN:chr2\tLN:1000\n"
		"a1\t0\tchr2\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n"
		"a2\t0\tchr2\t110\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n";
	const char *sam_b =
		"@HD\tVN:1.6\tSO:coordinate\n"
		"@SQ\tSN:chr1\tLN:1000\n"
		"@SQ\tSN:chr2\tLN:1000\n"
		"b1\t0\tchr1\t500\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n"
		"b2\t0\tchr1\t510\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n"
		"b3\t0\tchr1\t520\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n";

	const struct
	{
		const char *dir;
		const char *sam;
		const char *mode;
		const char *file;
	} f[] = {
		{"a",  sam_a, "wb", "final.bam"},
		{"b",  sam_b, "wb", "final.bam"},
		{"ca", sam_a, "wc", "final.cram"},
		{"cb", sam_b, "wc", "final.cram"},
		{"c",  sam_b, "wb", "final.bam"},
		{"d",  sam_b, "wb", "final.bam"},
		{"e",  sam_b, "wb", "final.bam"}
	};

	const char *dirs[] = {"a", "b", "ca", "cb", "c", "d", "e", "w"};
	char root[] = "/tmp/ponga_idx-XXXXXX";
	char *path = NULL;
	char *url = NULL;
	char *cwd = NULL;
	pid_t pid;
	int port = 0;
	int i = 0;

	if (!which ("python3"))
		return;

	ck_assert_ptr_nonnull (mkdtemp (root));

	for (i = 0; i < (int) (sizeof (dirs) / sizeof (dirs[0])); i++)
		{
			xasprintf (&path, "%s/%s", root, dirs[i]);
			ck_assert_int_eq (mkdir (path, 0700), 0);
			xfree (path);
		}

	// BAM with 'final.bam.bai' (a, b), CRAM (ca, cb),
	// 'final.bai' (c), an index of another name (d)
	// and none (e)
	for (i = 0; i < (int) (sizeof (f) / sizeof (f[0])); i++)
		{
			xasprintf (&path, "%s/%s/%s", root, f[i].dir, f[i].file);
			write_alignments (f[i].sam, path, f[i].mode);

			if (strcmp (f[i].dir, "e"))
				ck_assert_int_eq (sam_index_build (path, 0), 0);

			xfree (path);
		}

	xasprintf (&path, "%s/c/final.bam.bai", root);
	xasprintf (&url, "%s/c/final.bai", root);
	ck_assert_int_eq (rename (path, url), 0);
	xfree (path); path = NULL;
	xfree (url); url = NULL;

	xasprintf (&path, "%s/d/final.bam.bai", root);
	xasprintf (&url, "%s/d/ponga.index", root);
	ck_assert_int_eq (rename (path, url), 0);
	xfree (path); path = NULL;
	xfree (url); url = NULL;

	pid = start_http_server (root, &port);

	// The working dir: htslib would save the indexes here
	cwd = getcwd (NULL, 0);
	xasprintf (&path, "%s/w", root);
	ck_assert_int_eq (chdir (path), 0);

#define URL(fmt) (xfree (url), xasprintf (&url, "http://127.0.0.1:%d/" fmt, port), url)

	ck_assert_int_eq (count_by_index (URL ("a/final.bam"), 1, 1, 300), 2);
	ck_assert_int_eq (count_by_index (URL ("b/final.bam"), 0, 400, 600), 3);
	ck_assert_int_eq (count_by_index (URL ("b/final.bam"), 0, 1, 300), 0);

	ck_assert_int_eq (count_by_index (URL ("ca/final.cram"), 1, 1, 300), 2);
	ck_assert_int_eq (count_by_index (URL ("cb/final.cram"), 0, 400, 600), 3);

	// The extension before the query of the URL
	ck_assert_int_eq (count_by_index (URL ("a/final.bam?ponga=1"), 1, 1, 300), 2);

	// 'final.bai' in place of 'final.bam.bai'
	ck_assert_int_eq (count_by_index (URL ("c/final.bam"), 0, 400, 600), 3);

	// The index given as 'data##idx##index'
	xfree (url);
	xasprintf (&url, "http://127.0.0.1:%d/d/final.bam##idx##http://127.0.0.1:%d/d/ponga.index",
			port, port);
	ck_assert_int_eq (count_by_index (url, 0, 400, 600), 3);

	// No index
	ck_assert_int_eq (count_by_index (URL ("e/final.bam"), 0, 400, 600), -1);

#undef URL

	// Nothing saved at the working dir
	ck_assert_int_eq (count_files ("."), 0);

	ck_assert_int_eq (chdir (cwd), 0);
	kill (pid, SIGTERM);
	waitpid (pid, NULL, 0);

	xfree (url);
	xasprintf (&url, "rm -rf %s", root);
	ck_assert_int_eq (system (url), 0);

	free (cwd);
	xfree (path);
	xfree (url);
}
END_TEST

static void
write_status (const char *root, const char *file, const char *status)
{
	char *path = NULL;
	FILE *fp = NULL;

	xasprintf (&path, "%s/%s.status", root, file);
	fp = xfopen (path, "w");
	xfprintf (fp, "%s", status);
	xfclose (fp);
	xfree (path);
}

// The index of 'path' is found: As sam_index_found, -2 if its header fails
static int
index_found (const char *path)
{
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	int errnum = 0;
	int found = 0;

	fp = sam_open_header (path, NULL, 0, &hdr);
	if (fp == NULL)
		return -2;

	found = sam_index_found (fp, path);
	errnum = errno;

	bam_hdr_destroy (hdr);
	sam_close (fp);

	errno = errnum;
	return found;
}

/*
 * A remote file - or its index - tried again after a busy
 * server: Without the retries of htslib, only ours. An
 * index that exists, but failed to be read, is an error
 * (not ENOENT) - a missing one is not
 */
START_TEST (test_sam_open_header_retry)
{
	const char *sam =
		"@HD\tVN:1.6\tSO:coordinate\n"
		"@SQ\tSN:chr1\tLN:1000\n"
		"b1\t0\tchr1\t500\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n"
		"b2\t0\tchr1\t510\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n"
		"b3\t0\tchr1\t520\t60\t10M\t*\t0\t0\tACGTACGTAC\t~~~~~~~~~~\n";

	const char *dirs[] = {"busy", "always", "denied", "bad", "given", "none",
		"data", "data_always", "once"};
	char root[] = "/tmp/ponga_retry-XXXXXX";
	char *path = NULL;
	char *url = NULL;
	FILE *fp = NULL;
	samFile *in = NULL;
	bam_hdr_t *hdr = NULL;
	pid_t pid;
	int port = 0;
	int i = 0;

	if (!which ("python3"))
		return;

	// Only our retries, without waiting
	setenv ("HTS_RETRY_MAX", "0", 1);
	setenv ("SIDER_RETRY_DELAY", "10", 1);
	unsetenv ("SIDER_RETRY_MAX");

	ck_assert_ptr_nonnull (mkdtemp (root));

	for (i = 0; i < (int) (sizeof (dirs) / sizeof (dirs[0])); i++)
		{
			xasprintf (&path, "%s/%s", root, dirs[i]);
			ck_assert_int_eq (mkdir (path, 0700), 0);
			xfree (path);

			xasprintf (&path, "%s/%s/final.bam", root, dirs[i]);
			write_alignments (sam, path, "wb");

			if (strcmp (dirs[i], "none"))
				ck_assert_int_eq (sam_index_build (path, 0), 0);

			xfree (path);
		}

	// The index busy 3 times, then served
	write_status (root, "busy/final.bam.bai", "503 2");

	// Always busy
	write_status (root, "always/final.bam.bai", "503 -1");

	// Forbidden: As S3 answers for a missing key
	write_status (root, "denied/final.bam.bai", "403 -1");

	// Served, but not an index
	xasprintf (&path, "%s/bad/final.bam.bai", root);
	fp = xfopen (path, "w");
	xfprintf (fp, "ponga");
	xfclose (fp);
	xfree (path);

	// Given as 'data##idx##index', busy once
	xasprintf (&path, "%s/given/final.bam.bai", root);
	xasprintf (&url, "%s/given/ponga.index", root);
	ck_assert_int_eq (rename (path, url), 0);
	xfree (path); path = NULL;
	xfree (url); url = NULL;
	write_status (root, "given/ponga.index", "503 1");

	// The alignment file busy 2 times (all the retries),
	// always, or once
	write_status (root, "data/final.bam", "503 2");
	write_status (root, "data_always/final.bam", "502 -1");
	write_status (root, "once/final.bam", "503 1");

	pid = start_http_server (root, &port);

#define URL(fmt) (xfree (url), xasprintf (&url, "http://127.0.0.1:%d/" fmt, port), url)

	ck_assert_int_eq (index_found (URL ("busy/final.bam")), 1);
	ck_assert_int_eq (count_by_index (url, 0, 400, 600), 3);

	errno = 0;
	ck_assert_int_eq (index_found (URL ("always/final.bam")), -1);
	ck_assert_int_eq (errno, EBUSY);

	errno = 0;
	ck_assert_int_eq (index_found (URL ("denied/final.bam")), 0);
	ck_assert_int_eq (errno, ENOENT);

	errno = 0;
	ck_assert_int_eq (index_found (URL ("bad/final.bam")), -1);
	ck_assert_int_ne (errno, ENOENT);
	ck_assert_int_ne (errno, 0);

	xfree (url);
	xasprintf (&url, "http://127.0.0.1:%d/given/final.bam##idx##http://127.0.0.1:%d/given/ponga.index",
			port, port);
	ck_assert_int_eq (count_by_index (url, 0, 400, 600), 3);

	errno = 0;
	ck_assert_int_eq (index_found (URL ("none/final.bam")), 0);
	ck_assert_int_eq (errno, ENOENT);

	// The alignment file: Its format and header
	ck_assert_int_eq (sam_check_format (URL ("data/final.bam")), 1);
	write_status (root, "data/final.bam", "503 2");
	in = sam_open_header (url, NULL, 0, &hdr);
	ck_assert_ptr_nonnull (in);
	ck_assert_int_eq (sam_hdr_nref (hdr), 1);
	bam_hdr_destroy (hdr);
	sam_close (in);

	errno = 0;
	ck_assert_int_eq (sam_check_format (URL ("data_always/final.bam")), -1);
	ck_assert_int_eq (errno, EIO);

	errno = 0;
	ck_assert_ptr_null (sam_open_header (url, NULL, 0, &hdr));
	ck_assert_ptr_null (hdr);
	ck_assert_int_eq (errno, EIO);

	// Missing: Not tried again
	errno = 0;
	ck_assert_ptr_null (sam_open_header (URL ("ponga.bam"), NULL, 0, &hdr));
	ck_assert_int_eq (errno, ENOENT);

	// No retries, or a wrong number: The default ones
	setenv ("SIDER_RETRY_MAX", "0", 1);
	ck_assert_int_eq (sam_check_format (URL ("once/final.bam")), -1);
	ck_assert_int_eq (errno, EBUSY);

	write_status (root, "once/final.bam", "503 1");
	setenv ("SIDER_RETRY_MAX", "ponga", 1);
	ck_assert_int_eq (sam_check_format (URL ("once/final.bam")), 1);

	write_status (root, "once/final.bam", "503 1");
	setenv ("SIDER_RETRY_MAX", "", 1);
	ck_assert_int_eq (sam_check_format (URL ("once/final.bam")), 1);
	unsetenv ("SIDER_RETRY_MAX");

#undef URL

	kill (pid, SIGTERM);
	waitpid (pid, NULL, 0);

	// Local files: Beside it, or none
	xasprintf (&path, "%s/busy/final.bam", root);
	ck_assert_int_eq (index_found (path), 1);
	xfree (path);

	xasprintf (&path, "%s/none/final.bam", root);
	errno = 0;
	ck_assert_int_eq (index_found (path), 0);
	ck_assert_int_eq (errno, ENOENT);
	xfree (path);

	unsetenv ("HTS_RETRY_MAX");
	unsetenv ("SIDER_RETRY_DELAY");

	xfree (url);
	xasprintf (&url, "rm -rf %s", root);
	ck_assert_int_eq (system (url), 0);
	xfree (url);
}
END_TEST

/*
 * A copy of the file 'in' at 'out', compressed by bgzip
 * - or by gzip
 */
static void
compress_file (const char *in, const char *out, int is_bgzf)
{
	char buf[BUFSIZ];
	FILE *fp = NULL;
	BGZF *bgzf = NULL;
	gzFile gz = NULL;
	size_t n = 0;

	fp = xfopen (in, "r");

	if (is_bgzf)
		{
			bgzf = bgzf_open (out, "w");
			ck_assert_ptr_nonnull (bgzf);
		}
	else
		{
			gz = gzopen (out, "w");
			ck_assert_ptr_nonnull (gz);
		}

	while ((n = fread (buf, 1, sizeof (buf), fp)) > 0)
		{
			if (is_bgzf)
				ck_assert_int_eq (bgzf_write (bgzf, buf, n), n);
			else
				ck_assert_int_eq (gzwrite (gz, buf, n), n);
		}

	xfclose (fp);

	if (is_bgzf)
		ck_assert_int_eq (bgzf_close (bgzf), 0);
	else
		ck_assert_int_eq (gzclose (gz), Z_OK);
}

// The reason of sam_check_cram_reference starts with 'prefix' - or NULL
static void
assert_reference_reason (const char *path, const char *prefix)
{
	char *reason = NULL;

	reason = sam_check_cram_reference (path);

	if (prefix == NULL)
		ck_assert_msg (reason == NULL, "'%s': %s", path, reason);
	else
		ck_assert_msg (reason != NULL && strncmp (reason, prefix, strlen (prefix)) == 0,
				"'%s': '%s' does not start with '%s'", path, reason, prefix);

	xfree (reason);
}

/*
 * The CRAM reference as htslib reads it: Plain or
 * compressed by bgzip, and not by gzip. A remote one
 * needs its indexes beside it, tried again after a
 * busy server
 */
START_TEST (test_sam_check_cram_reference)
{
	const char *sam_text =
		"@SQ\tSN:chr1\tLN:1000\n"
		"@SQ\tSN:chr2\tLN:1000\n";

	char sam_file[] = "/tmp/ponga_ref_sam-XXXXXX";
	char root[] = "/tmp/ponga_ref-XXXXXX";
	const char *dirs[] = {"noidx", "nogzi", "busy", "always"};
	char *ref = NULL;
	char *path = NULL;
	char *url = NULL;
	FILE *out = NULL;
	pid_t pid = 0;
	int port = 0;
	int i = 0;

	setenv ("HTS_RETRY_MAX", "0", 1);
	setenv ("SIDER_RETRY_DELAY", "10", 1);

	ck_assert_ptr_nonnull (mkdtemp (root));

	out = xfdopen (xmkstemp (sam_file), "w");
	xfprintf (out, "%s", sam_text);
	xfclose (out);

#define PATH(fmt) (xfree (path), xasprintf (&path, "%s/" fmt, root), path)

	// ref.fa, bgz.fa.gz and gz.fa.gz: All with their indexes
	xasprintf (&ref, "%s/ref.fa", root);
	write_cram_reference (sam_file, ref, 1000, 7);
	compress_file (ref, PATH ("bgz.fa.gz"), 1);
	ck_assert_int_eq (fai_build (path), 0);
	compress_file (ref, PATH ("gz.fa.gz"), 0);

	for (i = 0; i < 4; i++)
		{
			xfree (url);
			xasprintf (&url, "%s/%s", root, dirs[i]);
			mkdir_p (url);
		}

	// Without the index '.fai' - or '.gzi'
	write_cram_reference (sam_file, PATH ("noidx/ref.fa"), 1000, 7);
	xunlink (PATH ("noidx/ref.fa.fai"));
	compress_file (ref, PATH ("nogzi/bgz.fa.gz"), 1);
	ck_assert_int_eq (fai_build (path), 0);
	xunlink (PATH ("nogzi/bgz.fa.gz.gzi"));

	// The reference and its index busy once - or always
	write_cram_reference (sam_file, PATH ("busy/ref.fa"), 1000, 7);
	write_status (root, "busy/ref.fa", "503 1");
	write_status (root, "busy/ref.fa.fai", "503 1");
	write_cram_reference (sam_file, PATH ("always/ref.fa"), 1000, 7);
	write_status (root, "always/ref.fa.fai", "503 -1");

	// Local: The indexes are created by htslib, if missing
	assert_reference_reason (ref, NULL);
	assert_reference_reason (PATH ("bgz.fa.gz"), NULL);
	assert_reference_reason (PATH ("noidx/ref.fa"), NULL);
	assert_reference_reason (PATH ("nogzi/bgz.fa.gz"), NULL);
	assert_reference_reason (PATH ("gz.fa.gz"), "Compressed by gzip");
	assert_reference_reason (PATH ("ponga.fa"), "Failed to read it");

	// Opened, but not read: A directory
	assert_reference_reason (root, "Failed to read it: Is a directory");

	// Warned, and not created
	sam_warn_cram_reference_index (PATH ("nogzi/bgz.fa.gz"));
	sam_warn_cram_reference_index (PATH ("noidx/ref.fa"));
	sam_warn_cram_reference_index (PATH ("ponga.fa"));
	sam_warn_cram_reference_index (NULL);
	ck_assert_int_eq (exists (PATH ("nogzi/bgz.fa.gz.gzi")), 0);
	ck_assert_int_eq (exists (PATH ("noidx/ref.fa.fai")), 0);

	pid = start_http_server (root, &port);

#define URL(fmt) (xfree (url), xasprintf (&url, "http://127.0.0.1:%d/" fmt, port), url)

	assert_reference_reason (URL ("ref.fa"), NULL);
	assert_reference_reason (URL ("bgz.fa.gz"), NULL);
	assert_reference_reason (URL ("busy/ref.fa"), NULL);
	assert_reference_reason (URL ("gz.fa.gz"), "Compressed by gzip");
	assert_reference_reason (URL ("ref.fa.fai"), "Not a FASTA file");
	assert_reference_reason (URL ("ponga.fa"), "Failed to read it");
	assert_reference_reason (URL ("noidx/ref.fa"), "No index");
	assert_reference_reason (URL ("nogzi/bgz.fa.gz"), "No index");
	assert_reference_reason (URL ("always/ref.fa"), "Failed to read its index");

	// A remote reference is not warned
	sam_warn_cram_reference_index (URL ("noidx/ref.fa"));

	kill (pid, SIGTERM);
	waitpid (pid, NULL, 0);

#undef URL
#undef PATH

	unsetenv ("HTS_RETRY_MAX");
	unsetenv ("SIDER_RETRY_DELAY");

	xunlink (sam_file);
	xfree (ref);
	xfree (path);
	xasprintf (&path, "rm -rf %s", root);
	ck_assert_int_eq (system (path), 0);
	xfree (path);
	xfree (url);
}
END_TEST

/*
 * A remote file whose connection drops in the middle of
 * the alignments, without the retries of htslib: The
 * reason is the failure of the stream - and not a CRAM
 * reference
 */
START_TEST (test_sam_read_error_dropped)
{
	const char bases[] = "ACGT";
	const char *modes[] = {"w", "wb", "wc", "wz"};
	const char *names[] = {"x.sam", "x.bam", "x.cram", "x.sam.gz"};
	// The request that reads the alignments: A BAM is
	// read again after its EOF block is checked
	const int requests[] = {1, 3, 1, 1};
	char root[] = "/tmp/ponga_drop-XXXXXX";
	char seq[101];
	String *sam_text = NULL;
	char *path = NULL;
	char *url = NULL;
	samFile *fp = NULL;
	bam_hdr_t *hdr = NULL;
	FILE *out = NULL;
	struct stat st;
	unsigned seed = 7;
	pid_t pid = 0;
	int port = 0;
	int rc = 0;
	int i = 0;
	int j = 0;

	/*
	* One retry of htslib, which fails: Without any, htslib
	* drops the data read, but not yet returned, when the
	* transfer fails
	*/
	setenv ("HTS_RETRY_MAX", "1", 1);
	setenv ("HTS_RETRY_DELAY", "10", 1);
	setenv ("SIDER_RETRY_DELAY", "10", 1);

	ck_assert_ptr_nonnull (mkdtemp (root));

	// Random bases: Hardly compressed
	sam_text = string_new ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n");
	for (i = 0; i < 3000; i++)
		{
			for (j = 0; j < 100; j++)
				{
					seed = seed * 1103515245 + 12345;
					seq[j] = bases[(seed >> 16) & 3];
				}
			seq[100] = '\0';
			string_concat_printf (sam_text, "r%d\t0\tchr1\t%d\t60\t100M\t*\t0\t0\t%s\t*\n",
					i, i * 30 + 1, seq);
		}

	// Each one drops after 80% of its bytes - past the first
	// BGZF block, read to open it: Except the
	// compressed SAM, which htslib reads ahead to open
	for (i = 0; i < 4; i++)
		{
			xasprintf (&path, "%s/%s", root, names[i]);
			write_alignments (sam_text->str, path, modes[i]);
			ck_assert_int_eq (stat (path, &st), 0);
			xfree (path);

			xasprintf (&path, "%s/%s.drop", root, names[i]);
			out = xfopen (path, "w");
			xfprintf (out, "%ld %d", (long) st.st_size * 4 / 5, requests[i]);
			xfclose (out);
			xfree (path);
		}

	pid = start_http_server (root, &port);

	for (i = 0; i < 3; i++)
		{
			xasprintf (&url, "http://127.0.0.1:%d/%s", port, names[i]);

			fp = sam_open_header (url, NULL, 0, &hdr);
			ck_assert_msg (fp != NULL, "'%s': %s", url, strerror (errno));

			ck_assert_int_lt (read_all (fp, hdr, &rc), 3000);
			ck_assert_msg (rc < -1, "'%s': rc %d", url, rc);
			ck_assert_msg (strcmp (sam_read_error (fp), strerror (EIO)) == 0,
					"'%s': %s", url, sam_read_error (fp));

			bam_hdr_destroy (hdr);
			sam_close (fp);
			xfree (url);
		}

	kill (pid, SIGTERM);
	waitpid (pid, NULL, 0);

	/*
	* A local compressed SAM, truncated: Nothing failed at
	* the stream - the file is corrupt
	*/
	xasprintf (&path, "%s/x.sam.gz", root);
	ck_assert_int_eq (truncate (path, st.st_size * 4 / 5), 0);
	fp = sam_open_header (path, NULL, 0, &hdr);
	ck_assert_ptr_nonnull (fp);
	read_all (fp, hdr, &rc);
	ck_assert_int_lt (rc, -1);
	ck_assert_str_eq (sam_read_error (fp), "The file is corrupt or truncated");
	bam_hdr_destroy (hdr);
	sam_close (fp);
	xfree (path);

	unsetenv ("HTS_RETRY_MAX");
	unsetenv ("HTS_RETRY_DELAY");
	unsetenv ("SIDER_RETRY_DELAY");

	string_free (sam_text, 1);
	xasprintf (&path, "rm -rf %s", root);
	ck_assert_int_eq (system (path), 0);
	xfree (path);
}
END_TEST

/*
 * The retries of htslib: Set if not set by the user - an
 * empty one is not set
 */
START_TEST (test_sam_set_retry_defaults)
{
	unsetenv ("HTS_RETRY_MAX");
	setenv ("HTS_RETRY_DELAY", "", 1);
	setenv ("HTS_RETRY_MAX_DELAY", "5000", 1);

	sam_set_retry_defaults ();

	ck_assert_str_eq (getenv ("HTS_RETRY_MAX"), "10");
	ck_assert_str_eq (getenv ("HTS_RETRY_DELAY"), "1000");
	ck_assert_str_eq (getenv ("HTS_RETRY_MAX_DELAY"), "5000");

	sam_log_retry ();

	unsetenv ("HTS_RETRY_MAX");
	unsetenv ("HTS_RETRY_DELAY");
	unsetenv ("HTS_RETRY_MAX_DELAY");

	// htslib defaults
	sam_log_retry ();
}
END_TEST

START_TEST (test_sam_is_s3)
{
	ck_assert_int_eq (sam_is_s3 ("s3://ponga/ponga.cram"), 1);
	ck_assert_int_eq (sam_is_s3 ("S3://ponga/ponga.cram"), 1);
	ck_assert_int_eq (sam_is_s3 ("s3+https://ponga/ponga.cram"), 1);
	ck_assert_int_eq (sam_is_s3 ("s3://ponga/ponga.cram##idx##s3://ponga/ponga.crai"), 1);
	ck_assert_int_eq (sam_is_s3 ("https://ponga.s3.amazonaws.com/ponga.cram"), 0);
	ck_assert_int_eq (sam_is_s3 ("gs://ponga/ponga.cram"), 0);
	ck_assert_int_eq (sam_is_s3 ("s3/ponga.cram"), 0);
	ck_assert_int_eq (sam_is_s3 ("s3+ponga.cram"), 0);
	ck_assert_int_eq (sam_is_s3 (NULL), 0);

	sam_warn_s3 (0);
	sam_warn_s3 (1);
	sam_warn_s3 (2);
}
END_TEST

Suite *
make_sam_suite (void)
{
	Suite *s;
	TCase *tc_core;
	TCase *tc_write;
	TCase *tc_retry;
	TCase *tc_dropped;
	TCase *tc_abort;
	TCase *tc_abort_ref;

	s = suite_create ("SAM");

	/* Core test case */
	tc_core = tcase_create ("Core");

	tcase_add_test (tc_core, test_sam_check_format);
	tcase_add_test (tc_core, test_sam_set_retry_defaults);
	tcase_add_test (tc_core, test_sam_is_s3);
	tcase_add_test (tc_core, test_sam_header_md5);
	tcase_add_test (tc_core, test_sam_strerror);
	tcase_add_test (tc_core, test_sam_load_index);
	tcase_add_test (tc_core, test_sam_cram_reference);
	tcase_add_test (tc_core, test_sam_cram_reference_bad_header);
	tcase_add_test (tc_core, test_sam_to_bam);
	tcase_add_test (tc_core, test_sam_to_bam_fp);
	tcase_add_test (tc_core, test_sam_test_sorted_order);
	tcase_add_test (tc_core, test_sam_to_bam_faults);
	suite_add_tcase (s, tc_core);

	/*
	* A busy server: The retries wait (ms) each time
	*/
	tc_retry = tcase_create ("Retry");
	tcase_set_timeout (tc_retry, 60);

	tcase_add_test (tc_retry, test_sam_open_header_retry);
	tcase_add_test (tc_retry, test_sam_check_cram_reference);
	suite_add_tcase (s, tc_retry);

	/*
	* A dropped connection: htslib (bgzf_close, 1.25) does not
	* release the input stream when hclose reports the failure
	* - a leak that is not ours (CK_EXCLUDE_TAGS=htslib-leak)
	*/
	tc_dropped = tcase_create ("Dropped");
	tcase_set_timeout (tc_dropped, 60);
	tcase_set_tags (tc_dropped, "htslib-leak");

	tcase_add_test (tc_dropped, test_sam_read_error_dropped);
	suite_add_tcase (s, tc_dropped);

	/*
	* Write failures: htslib (bgzf_close, 1.9 to 1.25) does not release
	* the output stream when its last flush fails - a leak that
	* is not ours. Skip them under valgrind or AddressSanitizer
	* (CK_EXCLUDE_TAGS=htslib-leak)
	*/
	tc_write = tcase_create ("Write");
	tcase_set_tags (tc_write, "htslib-leak");

	tcase_add_test (tc_write, test_sam_to_bam_full);
	tcase_add_test (tc_write, test_sam_to_bam_write_fail);
	suite_add_tcase (s, tc_write);

	/* Abort test case */
	tc_abort = tcase_create ("Abort");

	tcase_add_exit_test (tc_abort, test_sam_to_bam_output_fatal,   EXIT_FAILURE);
	tcase_add_exit_test (tc_abort, test_sam_to_bam_fp_closed_fatal, EXIT_FAILURE);
	suite_add_tcase (s, tc_abort);

	/*
	* A CRAM reference that fails to load: htslib (cram_load_reference,
	* 1.25) loses the references of the file - a leak that is not ours
	* (CK_EXCLUDE_TAGS=htslib-leak)
	*/
	tc_abort_ref = tcase_create ("Abort reference");
	tcase_set_tags (tc_abort_ref, "htslib-leak");

	tcase_add_exit_test (tc_abort_ref, test_sam_set_cram_reference_fail, EXIT_FAILURE);
	suite_add_tcase (s, tc_abort_ref);

	return s;
}
