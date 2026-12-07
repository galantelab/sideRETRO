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
#include <string.h>
#include <time.h>
#include <assert.h>
#include <regex.h>
#include "wrapper.h"
#include "utils.h"
#include "list.h"
#include "array.h"
#include "hash.h"
#include "log.h"
#include "str.h"
#include "retrocopy.h"
#include "fasta.h"
#include "tandem.h"
#include "vcf.h"

#include <math.h>

// QUAL is capped, as the genotype likelihoods
// may be very low
#define VCF_MAX_QUAL 999.0

struct _VCFFilterDef
{
	VCFFilter   flag;
	const char *id;
	const char *description;
};

typedef struct _VCFFilterDef VCFFilterDef;

static const VCFFilterDef filter_defs[] =
{
	{VCF_FILTER_LOW_QUAL,           "LowQual",
		"QUAL below the threshold (make-vcf --min-qual)"},
	{VCF_FILTER_LOW_MAPQ,           "LowMAPQ",
		"Mean mapping quality of the supporting reads below the threshold (make-vcf --min-mapq)"},
	{VCF_FILTER_AMBIGUOUS_PARENTAL, "AmbiguousParental",
		"The parental gene is ambiguous: Overlapped (none chosen, no PGALT) or near parental genes, or hotspot"},
	{VCF_FILTER_LOW_SR,             "LowSR",
		"Number of split reads at the breakpoints (SR) below the threshold (make-vcf --min-sr)"},
	{VCF_FILTER_NO_BREAKPOINT,      "NoBreakpoint",
		"No breakpoint found: The insertion point is imprecise"},
	{VCF_FILTER_ONE_BREAKPOINT,     "OneBreakpoint",
		"Only one breakpoint found: The target site is not described"},
	{VCF_FILTER_TSD_OUTLIER,        "TSDOutlier",
		"Target site duplication longer than the threshold (make-vcf --max-tsd)"},
	{VCF_FILTER_NO_HALLMARK,        "NoHallmark",
		"No hallmark of retrotransposition (HALLMARKS): No exon-exon junction, no poly-A tail"
		" and no target site duplication outside a tandem repeat"},
	{VCF_FILTER_NON_PRIMARY,        "NonPrimary",
		"Not at a primary chromosome: An alt, decoy, unplaced or HLA contig (make-vcf --primary-chr)"},
	{VCF_FILTER_NO_PARENTAL_MATE,   "NoParentalMate",
		"Fewer mates aligned end to end inside the parental exons (PGMATES) than the threshold"
		" (make-vcf --min-pgmates): No copy longer than a read"},
	{0, NULL, NULL}
};

int
vcf_filter_lookup (const char *id)
{
	assert (id != NULL);

	int i = 0;

	for (i = 0; filter_defs[i].id != NULL; i++)
		if (!strcmp (filter_defs[i].id, id))
			return filter_defs[i].flag;

	return 0;
}

#define VCF_VERSION "VCFv4.2"

// Do not print the TSD sequence if its length is
// greater than this value - the breakpoints are
// probably inconsistent
#define VCF_MAX_TSD_LEN 100

// Tandem repeat at the target site (TSITETR): The bases
// of the reference read at each side of the site, and
// the margin around it that a repeat must touch
#define VCF_TSITE_FLANK  50
#define VCF_TSITE_MARGIN 3

// A target site duplication as one unit of a longer
// repeat: From VCF_TSD_UNIT_MIN bases - shorter units are
// the tandem repeats above - with a copy beside it, up to
// VCF_TSD_UNIT_SHIFT bases nearer or farther than its
// length, and one mismatch for each VCF_TSD_UNIT_DIFF bases
#define VCF_TSD_UNIT_MIN   7
#define VCF_TSD_UNIT_SHIFT 3
#define VCF_TSD_UNIT_DIFF  10

// Retrocopy ID at the VCF, rnames and FASTA files
#define VCF_ID_FMT "RTC%06d"

// FASTA line width
#define VCF_FASTA_WIDTH 60

struct _VCFHeader
{
	int         id;
	const char *name;
};

typedef struct _VCFHeader VCFHeader;

struct _VCFBody
{
	// Retrocopy ID
	int         id;

	// Contig
	const char *chr;

	// Confidence interval for
	// IMPRECISE
	long        window_start;
	long        window_end;

	// Parental gene
	const char *parental_gene_name;
	const char *parental_others;
	const char *parental_strand;
	int         level;

	// Pos
	long        insertion_point;
	int         insertion_point_type;

	// Orientation/Strand
	double      orientation_rho;
	double      orientation_p_value;

	// Depth
	int         acm;
	int         sr_acm;

	// Breakpoints
	long        breakpoint_left;
	int         breakpoint_left_sr;
	long        breakpoint_right;
	int         breakpoint_right_sr;

	// Poly-A
	int         polya_len;
	int         polya_lower_bound;
	const char *polya_strand;
	int         polya_sr;

	// Exons of the parental genes and
	// exon-exon junctions
	const char *pg_exons;
	int         eej;
	const char *eej_list;

	// Intron retention
	int         ir;
	const char *ir_list;
	int         pgmates;

	// Retrocopy ends into the parental gene,
	// predicted sequence and observed junctions
	long        five_prime_pos;
	const char *five_prime_exon;
	int         five_prime_sr;
	long        three_prime_pos;
	const char *three_prime_exon;
	int         three_prime_sr;
	int         ins_len;
	const char *ins_seq;
	const char *left_seq;
	const char *right_seq;

	// Filters
	double      mapq_mean;

	// Host and Near genes
	const char *exonic;
	const char *intragenic;
	const char *near;
};

typedef struct _VCFBody VCFBody;

struct _VCFGenotype
{
	int    reference_depth;
	int    alternate_depth;
	double ho_ref_likelihood;
	double he_likelihood;
	double ho_alt_likelihood;
};

typedef struct _VCFGenotype VCFGenotype;

static VCFHeader *
vcf_header_new (const int id, const char *name)
{
	VCFHeader *h = xcalloc (1, sizeof (VCFHeader));

	*h = (VCFHeader) {
		.id   = id, .name = name
	};

	return h;
}

static void
vcf_header_free (VCFHeader *h)
{
	if (h == NULL)
		return; // LCOV_EXCL_LINE: static: never NULL

	xfree ((void *) h->name);
	xfree (h);
}

/*
 * The samples by their names - unique, see
 * path_sample_names: Not by their paths, which differ for
 * the same samples read from another place - as a URL
 */
static int
vcf_header_cmp (const void *p1, const void *p2)
{
	const VCFHeader *h1 = * (VCFHeader * const *) p1;
	const VCFHeader *h2 = * (VCFHeader * const *) p2;

	return strcmp (h1->name, h2->name);
}

static List *
vcf_get_header_line (sqlite3 *db)
{
	log_trace ("Inside %s", __func__);

	sqlite3_stmt *stmt = NULL;
	VCFHeader *h = NULL;
	Array *headers = NULL;
	Array *paths = NULL;
	List *hl = NULL;

	char **names = NULL;
	int i1 = 0;
	int i2 = 0;
	int i = 0;

	const char sql[] =
		"SELECT id, path\n"
		"FROM source\n"
		"ORDER BY id ASC";

	headers = array_new (NULL);
	paths = array_new (xfree);
	hl = list_new ((DestroyNotify) vcf_header_free);

	log_debug ("Query schema:\n%s", sql);
	stmt = db_prepare (db, sql);

	while (db_step (stmt) == SQLITE_ROW)
		{
			array_add (headers, vcf_header_new (db_column_int (stmt, 0), NULL));
			array_add (paths, xstrdup (db_column_text (stmt, 1)));
		}

	db_finalize (stmt);

	// The samples with the same file name get their directories
	names = path_sample_names ((char **) array_data (paths),
			array_len (paths), &i1, &i2);

	if (names == NULL)
		log_fatal ("The samples '%s' and '%s' have the same name at the VCF, "
				"even with their directories: Pass each sample only once",
				(char *) array_get (paths, i1), (char *) array_get (paths, i2));

	for (i = 0; i < array_len (headers); i++)
		{
			h = array_get (headers, i);
			h->name = names[i];
		}

	xfree (names);
	array_free (paths, 1);

	array_sort (headers, vcf_header_cmp);

	for (i = 0; i < array_len (headers); i++)
		list_append (hl, array_get (headers, i));

	array_free (headers, 1);
	return hl;
}

static void
vcf_print_header (const List *hl, Hash *contig_len,
		FILE *fp, VCFOption *opt)
{
	log_trace ("Inside %s", __func__);

	const VCFHeader *h = NULL;
	const ListElmt *cur = NULL;

	Array *contigs = NULL;
	const char *contig = NULL;
	const long *len = NULL;
	int i = 0;

	char timestamp[32] = {};
	time_t t = 0;
	struct tm *lt = NULL;

	// Get current local datetome as timestamp
	t = time (NULL);
	lt = localtime (&t);
	timestamp[strftime (timestamp, sizeof (timestamp),
			"%Y-%m-%d %H:%M:%S", lt)] = '\0';

	xfprintf (fp,
		"##fileformat=%s\n"
		"##fileDate=%s\n"
		"##source=%sv%s\n",
		VCF_VERSION, timestamp, PACKAGE_NAME, PACKAGE_VERSION);

	xfprintf (fp,
		"##reference=file://%s\n",
		opt->fasta_file);

	contigs = hash_get_keys_as_array (contig_len);
	array_sort (contigs, cmpstringp);

	for (i = 0; i < contigs->len; i++)
		{
			contig = array_get (contigs, i);
			len = hash_lookup (contig_len, contig);

			assert (len != NULL);

			xfprintf (fp,
				"##contig=<ID=%s,length=%li>\n",
				contig, *len);
		}

	// IMPRECISE = No one SR at breakpoint
	xfprintf (fp,
		"##INFO=<ID=CIPOS,Number=2,Type=Integer,Description=\"Confidence interval around POS for imprecise variants\">\n"
		"##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth of segment containing breakpoint\">\n"
		"##INFO=<ID=EEJ,Number=1,Type=Integer,Description=\"Number of exon-exon junctions of the parental gene spanned by split reads:"
		" Evidence of a processed transcript\">\n"
		"##INFO=<ID=EEJLIST,Number=.,Type=String,Description=\"Exon-exon junctions spanned by split reads as 'exon_id1-exon_id2'\">\n"
		"##INFO=<ID=EXONIC,Number=.,Type=String,Description=\"Host gene IDs for a retrocopy inserted into an exon\">\n"
		"##INFO=<ID=HALLMARKS,Number=.,Type=String,Description=\"Retrocopy hallmarks observed: TSD (target site duplication,"
		" TSITE=DUP, not at a tandem repeat other than a run of A or T), POLYA (poly-A tail) and EEJ (exon-exon"
		" junctions spanned by split reads)\">\n"
		"##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise structural variation\">\n"
		"##INFO=<ID=INTRONIC,Number=.,Type=String,Description=\"Host gene IDs for a retrocopy inserted into an intron\">\n"
		"##INFO=<ID=IR,Number=1,Type=Integer,Description=\"Intron retention: Number of reads at the insertion whose mate is"
		" inside an intron of the parental gene, summed over the introns at IRLIST\">\n"
		"##INFO=<ID=IRLIST,Number=.,Type=String,Description=\"Introns of the parental gene retained as 'exon_id_left-exon_id_right:reads':"
		" The exons at the left and right of the intron, and its reads. An intron needs"
		" a sample with enough reads (make-vcf --min-ir)\">\n"
		"##INFO=<ID=LEFT_SVINSSEQ,Number=1,Type=String,Description=\"Observed sequence of the insertion at the left junction:"
		" Consensus of the reads clipped at LBKP (N where the reads tie)\">\n"
		"##INFO=<ID=LBKP,Number=1,Type=Integer,Description=\"Left breakpoint: Last reference base of the left flank, from split reads clipped at the right\">\n"
		"##INFO=<ID=LSR,Number=1,Type=Integer,Description=\"Number of split reads supporting LBKP\">\n"
		"##INFO=<ID=NEAR,Number=.,Type=String,Description=\"Near gene IDs for intergenic retrocopy\">\n"
		"##INFO=<ID=ORHO,Number=1,Type=Float,Description=\"Spearman's rho to detect the polarity\">\n"
		"##INFO=<ID=PG,Number=.,Type=String,Description=\"Parental gene IDs\">\n"
		"##INFO=<ID=PGALT,Number=.,Type=String,Description=\"Gene IDs overlapping the parental gene:"
		" PG was chosen among them by the fragments explained by it alone and by the strand given by the poly-A\">\n"
		"##INFO=<ID=PGEXONS,Number=.,Type=String,Description=\"Number of exons of each parental gene as 'gene:n'."
		" A single exon gene has no exon-exon junction\">\n"
		"##INFO=<ID=PGMATES,Number=1,Type=Integer,Description=\"Fragments with a read at the insertion site and its mate"
		" aligned end to end, unclipped, inside the exons of the parental gene - both primary alignments: Evidence of a copy"
		" longer than a read\">\n"
		"##INFO=<ID=PG5P,Number=1,Type=String,Description=\"5' end of the retrocopy into the parental gene as 'exon_id:position:reads',"
		" where position is at the reference genome\">\n"
		"##INFO=<ID=PG3P,Number=1,Type=String,Description=\"3' end of the retrocopy into the parental gene, before the poly-A,"
		" as 'exon_id:position:reads'\">\n"
		"##INFO=<ID=PGTYPE,Number=1,Type=String,Description=\"Provides information about parental gene:"
		" 1 = Single parental gene; 2 = Overlapped parental genes (see PGALT); 4 = Near parental genes;"
		" 8 = Hotspot - Multiple parental genes with retrocopy at the same segment\">\n"
		"##INFO=<ID=POLARITY,Number=1,Type=Character,Description=\"Mobile element polarity (+/-):"
		" The orientation of the event, from ORHO\">\n"
		"##INFO=<ID=POLYA,Number=1,Type=Integer,Description=\"Poly-A tail length observed in the reads crossing its junction\">\n"
		"##INFO=<ID=POLYAMIN,Number=0,Type=Flag,Description=\"POLYA is a lower bound: The poly-A extends beyond the longest clipped read\">\n"
		"##INFO=<ID=POLYASR,Number=1,Type=Integer,Description=\"Number of reads supporting POLYA\">\n"
		"##INFO=<ID=POLYASTRAND,Number=1,Type=Character,Description=\"Strand of the retrocopy given by the poly-A junction (+/-):"
		" The tail is at the right junction for '+' and, reverse complemented, at the left junction for '-'\">\n"
		"##INFO=<ID=RBKP,Number=1,Type=Integer,Description=\"Right breakpoint: First reference base of the right flank, from split reads clipped at the left\">\n"
		"##INFO=<ID=RIGHT_SVINSSEQ,Number=1,Type=String,Description=\"Observed sequence of the insertion at the right junction:"
		" Consensus of the reads clipped at RBKP (N where the reads tie)\">\n"
		"##INFO=<ID=RSR,Number=1,Type=Integer,Description=\"Number of split reads supporting RBKP\">\n"
		"##INFO=<ID=SR,Number=1,Type=Integer,Description=\"Total number of SRs at the estimated breakpoints for this site\">\n"
		"##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Predicted length of the inserted retrocopy: The reference exon bases"
		" between its ends plus the poly-A. The 3' end is assumed at the end of the last exon when not observed\">\n"
		"##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n"
		"##INFO=<ID=TSD,Number=1,Type=String,Description=\"Target site duplication sequence: Reference bases from RBKP to LBKP\">\n"
		"##INFO=<ID=TSDLEN,Number=1,Type=Integer,Description=\"Target site duplication length (LBKP - RBKP + 1):"
		" Positive when the breakpoints overlap, zero when they meet and negative for target site deletion of -TSDLEN bases."
		" TSITE tells the target site\">\n"
		"##INFO=<ID=TSITE,Number=1,Type=String,Description=\"Target site of the insertion, given by both breakpoints:"
		" DUP (duplication of at least %d bases), BLUNT (blunt insertion: TSDLEN from 0 to %d, within the"
		" microhomology at the junctions) or DEL (deletion) (make-vcf --min-tsd)\">\n"
		"##INFO=<ID=TSITEMERGED,Number=0,Type=Flag,Description=\"Deletion at the target site longer than the cluster window:"
		" The insertion was merged from the retrocopies at its two flanks (merge-call --max-tsd-del)\">\n"
		"##INFO=<ID=TSITETR,Number=1,Type=String,Description=\"Tandem repeat at the target site, as UNIT:SPAN:"
		" A unit of 1 to 6 bases repeated at least 3 times, side by side, along at least 10 bases of the"
		" reference, touching the breakpoints or the bases between them; or else the target site duplication of"
		" at least %d bases as one unit of a longer repeat, with a copy beside it (period within %d bases"
		" of its length, one mismatch per %d bases) at the reference or at the clipped sequences. The"
		" breakpoints may slide along it, so TSITE and TSDLEN are unreliable\">\n"
		"##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
		opt->min_tsd, opt->min_tsd - 1, VCF_TSD_UNIT_MIN, VCF_TSD_UNIT_SHIFT,
		VCF_TSD_UNIT_DIFF);

	for (i = 0; filter_defs[i].id != NULL; i++)
		if (!(opt->disabled_filters & filter_defs[i].flag))
			xfprintf (fp, "##FILTER=<ID=%s,Description=\"%s\">\n",
					filter_defs[i].id, filter_defs[i].description);

	xfprintf (fp,
		"##ALT=<ID=INS:ME:RTC,Description=\"Insertion of a Retrocopy\">\n"
		"##FORMAT=<ID=DP2,Number=2,Type=Integer,Description=\"Read depth at this position for this sample separated by comma:"
		" The former is reference depth and the last is alternate depth\">\n"
		"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
		"##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"Genotype likelihood\">\n"
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");

	for (cur = list_head (hl); cur != NULL; cur = list_next (cur))
		{
			h = list_data (cur);
			xfprintf (fp, "\t%s", h->name);
		}

	xfprintf (fp, "\n");

	array_free (contigs, 1);
}

static sqlite3_stmt *
prepare_retrocopy_query_stmt (sqlite3 *db, const long near_gene_dist,
		const int min_ir)
{
	log_trace ("Inside %s", __func__);

	sqlite3_stmt *stmt = NULL;

	const char sql[] =
		"WITH\n"
		"	gene (gene_name, strand, chr, start, end) AS (\n"
		"		SELECT gene_name, strand, chr, MIN(start), MAX(end)\n"
		"		FROM exon\n"
		"		GROUP BY gene_name\n"
		"	),\n"
		"	intragenic (rid, host) AS (\n"
		"		SELECT DISTINCT r.id, g.gene_name\n"
		"		FROM retrocopy AS r\n"
		"		CROSS JOIN gene AS g\n"
		"		WHERE r.chr = g.chr\n"
		"			AND r.insertion_point BETWEEN g.start AND g.end\n"
		"	),\n"
		"	intragenic_g (rid, host) AS (\n"
		"		SELECT rid, GROUP_CONCAT(host, ',')\n"
		"		FROM intragenic\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	exonic (rid, host) AS (\n"
		"		SELECT DISTINCT r.id, e.gene_name\n"
		"		FROM retrocopy AS r\n"
		"		CROSS JOIN exon AS e\n"
		"		WHERE r.chr = e.chr\n"
		"			AND r.insertion_point BETWEEN e.start AND e.end\n"
		"	),\n"
		"	exonic_g (rid, host) AS (\n"
		"		SELECT rid, GROUP_CONCAT(host, ',')\n"
		"		FROM exonic\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	near (rid, gene) AS (\n"
		"		SELECT DISTINCT r.id, g.gene_name\n"
		"		FROM retrocopy AS r\n"
		"		CROSS JOIN gene AS g\n"
		"		WHERE r.chr = g.chr\n"
		"			AND ((r.insertion_point BETWEEN g.start - $DIST\n"
		"					AND g.start - 1)\n"
		"				OR (r.insertion_point BETWEEN g.end + 1\n"
		"					AND g.end + $DIST))\n"
		"	),\n"
		"	near_g (rid, gene) AS (\n"
		"		SELECT rid, GROUP_CONCAT(gene, ',')\n"
		"		FROM near\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	gene_exons (gene_name, n) AS (\n"
		"		SELECT gene_name, COUNT(*)\n"
		"		FROM exon\n"
		"		GROUP BY gene_name\n"
		"	),\n"
		"	pg_exons (rid, txt) AS (\n"
		"		SELECT rid, GROUP_CONCAT(gene_name || ':' || n, ',')\n"
		"		FROM (\n"
		"			SELECT DISTINCT cm.retrocopy_id AS rid, cl.gene_name\n"
		"			FROM cluster_merging AS cm\n"
		"			INNER JOIN cluster AS cl\n"
		"				ON cl.id = cm.cluster_id AND cl.sid = cm.cluster_sid\n"
		"			ORDER BY cm.retrocopy_id, cl.gene_name\n"
		"		)\n"
		"		INNER JOIN gene_exons\n"
		"			USING (gene_name)\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	junction_g (rid, eej, txt) AS (\n"
		"		SELECT rid, COUNT(*), GROUP_CONCAT(ense1 || '-' || ense2, ',')\n"
		"		FROM (\n"
		"			SELECT j.retrocopy_id AS rid, j.reads, e1.ense AS ense1, e2.ense AS ense2\n"
		"			FROM junction AS j\n"
		"			INNER JOIN exon AS e1\n"
		"				ON e1.id = j.exon_id1\n"
		"			INNER JOIN exon AS e2\n"
		"				ON e2.id = j.exon_id2\n"
		"			ORDER BY j.retrocopy_id, e1.start, e2.start\n"
		"		)\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	intron_g (rid, ir, txt) AS (\n"
		"		SELECT rid, SUM(reads), GROUP_CONCAT(ense1 || '-' || ense2 || ':' || reads, ',')\n"
		"		FROM (\n"
		"			SELECT i.retrocopy_id AS rid, SUM(i.reads) AS reads,\n"
		"				e1.ense AS ense1, e2.ense AS ense2\n"
		"			FROM intron_retention AS i\n"
		"			INNER JOIN exon AS e1\n"
		"				ON e1.id = i.exon_id_left\n"
		"			INNER JOIN exon AS e2\n"
		"				ON e2.id = i.exon_id_right\n"
		"			GROUP BY i.retrocopy_id, i.exon_id_left, i.exon_id_right\n"
		"			HAVING MAX(i.reads) >= $MINIR\n"
		"			ORDER BY i.retrocopy_id, i.chr, i.start\n"
		"		)\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	mapq (rid, mean) AS (\n"
		"		SELECT cm.retrocopy_id, AVG(c.mapq)\n"
		"		FROM cluster_merging AS cm\n"
		"		INNER JOIN clustering AS c\n"
		"			ON c.cluster_id = cm.cluster_id\n"
		"				AND c.cluster_sid = cm.cluster_sid\n"
		"		GROUP BY cm.retrocopy_id\n"
		"	),\n"
		"	pgmates (rid, n) AS (\n"
		"		SELECT rid, COUNT(*)\n"
		"		FROM (\n"
		"			SELECT DISTINCT cm.retrocopy_id AS rid, c.source_id, c.qname\n"
		"			FROM cluster_merging AS cm\n"
		"			INNER JOIN clustering AS c\n"
		"				ON c.cluster_id = cm.cluster_id\n"
		"					AND c.cluster_sid = cm.cluster_sid\n"
		"			WHERE c.pgmate\n"
		"		)\n"
		"		GROUP BY rid\n"
		"	),\n"
		"	genotype (retrocopy_id, acm) AS (\n"
		"		SELECT retrocopy_id, COUNT(*)\n"
		"		FROM (\n"
		"			SELECT DISTINCT retrocopy_id, source_id, alignment_id\n"
		"			FROM retrocopy AS r\n"
		"			INNER JOIN cluster_merging AS cm\n"
		"				ON r.id = cm.retrocopy_id\n"
		"			INNER JOIN clustering AS c\n"
		"				USING (cluster_id, cluster_sid)\n"
		"		)\n"
		"		GROUP BY retrocopy_id\n"
		"	)\n"
		"SELECT r.id, r.chr, window_start, window_end,\n"
		"	REPLACE(r.pg, '/', ','),\n"
		"	CASE\n"
		"		WHEN g.strand IS NOT NULL\n"
		"			THEN g.strand\n"
		"		ELSE '?'\n"
		"	END,\n"
		"	level,\n"
		"	insertion_point, insertion_point_type,\n"
		"	CASE\n"
		"		WHEN orientation_rho IS NOT NULL\n"
		"			THEN orientation_rho\n"
		"		ELSE 0.00\n"
		"	END,\n"
		"	orientation_p_value,\n"
		"	acm,\n"
		"	breakpoint_left_sr + breakpoint_right_sr,\n"
		"	CASE\n"
		"		WHEN e.host IS NOT NULL\n"
		"			THEN e.host\n"
		"		ELSE '?'\n"
		"	END,\n"
		"	CASE\n"
		"		WHEN i.host IS NOT NULL\n"
		"			THEN i.host\n"
		"		ELSE '?'\n"
		"	END,\n"
		"	CASE\n"
		"		WHEN n.gene IS NOT NULL\n"
		"			THEN n.gene\n"
		"		ELSE '?'\n"
		"	END,\n"
		"	COALESCE(breakpoint_left, 0), breakpoint_left_sr,\n"
		"	COALESCE(breakpoint_right, 0), breakpoint_right_sr,\n"
		"	COALESCE(polya_len, 0), polya_lower_bound,\n"
		"	COALESCE(polya_strand, '?'), polya_sr,\n"
		"	COALESCE(p.txt, '?'), COALESCE(j.eej, 0), COALESCE(j.txt, '?'),\n"
		"	COALESCE(ins.five_prime_pos, 0), COALESCE(e5.ense, '?'),\n"
		"	COALESCE(ins.five_prime_sr, 0),\n"
		"	COALESCE(ins.three_prime_pos, 0), COALESCE(e3.ense, '?'),\n"
		"	COALESCE(ins.three_prime_sr, 0), COALESCE(ins.len, 0),\n"
		"	COALESCE(ins.seq, '?'), COALESCE(ins.left_seq, '?'),\n"
		"	COALESCE(ins.right_seq, '?'),\n"
		"	COALESCE(m.mean, 0), REPLACE(r.pgalt, '/', ','),\n"
		"	COALESCE(ir.ir, 0), COALESCE(ir.txt, '?'),\n"
		"	COALESCE(pm.n, 0)\n"
		"FROM (\n"
		"	SELECT *,\n"
		"		CASE\n"
		"			WHEN level & $CHOSEN\n"
		"				THEN SUBSTR(parental_gene_name, 1,\n"
		"					INSTR(parental_gene_name, '/') - 1)\n"
		"			ELSE parental_gene_name\n"
		"		END AS pg,\n"
		"		CASE\n"
		"			WHEN level & $CHOSEN\n"
		"				THEN SUBSTR(parental_gene_name,\n"
		"					INSTR(parental_gene_name, '/') + 1)\n"
		"			ELSE '?'\n"
		"		END AS pgalt\n"
		"	FROM retrocopy\n"
		"	) AS r\n"

		"LEFT JOIN pg_exons AS p\n"
		"	ON r.id = p.rid\n"
		"LEFT JOIN junction_g AS j\n"
		"	ON r.id = j.rid\n"
		"LEFT JOIN intron_g AS ir\n"
		"	ON r.id = ir.rid\n"
		"LEFT JOIN pgmates AS pm\n"
		"	ON r.id = pm.rid\n"
		"LEFT JOIN insertion AS ins\n"
		"	ON r.id = ins.retrocopy_id\n"
		"LEFT JOIN exon AS e5\n"
		"	ON e5.id = ins.five_prime_exon_id\n"
		"LEFT JOIN exon AS e3\n"
		"	ON e3.id = ins.three_prime_exon_id\n"
		"LEFT JOIN mapq AS m\n"
		"	ON r.id = m.rid\n"
		"LEFT JOIN gene AS g\n"
		"	ON r.pg = g.gene_name\n"
		"INNER JOIN genotype AS gn\n"
		"	ON r.id = gn.retrocopy_id\n"
		"LEFT JOIN near_g AS n\n"
		"	ON r.id = n.rid\n"
		"LEFT JOIN intragenic_g AS i\n"
		"	ON r.id = i.rid\n"
		"LEFT JOIN exonic_g AS e\n"
		"	ON r.id = e.rid\n"
		"ORDER BY r.chr ASC, insertion_point ASC";

	log_debug ("Query schema:\n%s", sql);
	stmt = db_prepare (db, sql);

	db_bind_int64 (stmt,
			sqlite3_bind_parameter_index (stmt, "$DIST"),
			near_gene_dist);

	db_bind_int (stmt,
			sqlite3_bind_parameter_index (stmt, "$CHOSEN"),
			RETROCOPY_PARENTAL_CHOSEN);

	db_bind_int (stmt,
			sqlite3_bind_parameter_index (stmt, "$MINIR"),
			min_ir);

	return stmt;
}

static sqlite3_stmt *
prepare_genotype_query_stmt (sqlite3 *db)
{
	log_trace ("Inside %s", __func__);

	const char sql[] =
		"SELECT source_id,\n"
		"	reference_depth,\n"
		"	alternate_depth,\n"
		"	ho_ref_likelihood,\n"
		"	he_likelihood,\n"
		"	ho_alt_likelihood\n"
		"FROM genotype\n"
		"WHERE retrocopy_id = ?1";

	log_debug ("Query schema:\n%s", sql);
	return db_prepare (db, sql);
}

static Hash *
vcf_index_genotype (sqlite3_stmt *stmt, const int retrocopy_id)
{
	log_trace ("Inside %s", __func__);

	Hash *gi = NULL;
	VCFGenotype *g = NULL;

	int source_id = 0;
	int reference_depth = 0;
	int alternate_depth = 0;
	double ho_ref_likelihood = 0.0;
	double he_likelihood = 0.0;
	double ho_alt_likelihood = 0.0;

	int *source_id_alloc = NULL;

	db_reset (stmt);
	db_clear_bindings (stmt);
	db_bind_int (stmt, 1, retrocopy_id);

	gi = hash_new_full (int_hash, int_equal, xfree, xfree);

	while (db_step (stmt) == SQLITE_ROW)
		{
			source_id          = db_column_int    (stmt, 0);
			reference_depth    = db_column_int    (stmt, 1);
			alternate_depth    = db_column_int    (stmt, 2);
			ho_ref_likelihood  = db_column_double (stmt, 3);
			he_likelihood      = db_column_double (stmt, 4);
			ho_alt_likelihood  = db_column_double (stmt, 5);

			source_id_alloc = xcalloc (1, sizeof (int));
			*source_id_alloc = source_id;

			g = xcalloc (1, sizeof (VCFGenotype));
			*g = (VCFGenotype) {
				.reference_depth   = reference_depth,
				.alternate_depth   = alternate_depth,
				.ho_ref_likelihood = ho_ref_likelihood,
				.he_likelihood     = he_likelihood,
				.ho_alt_likelihood = ho_alt_likelihood
			};

			hash_insert (gi, source_id_alloc, g);
		}

	return gi;
}

static void
vcf_get_body_line (sqlite3_stmt *stmt, VCFBody *b)
{
	b->id                   = db_column_int    (stmt, 0);
	b->chr                  = db_column_text   (stmt, 1);
	b->window_start         = db_column_int64  (stmt, 2);
	b->window_end           = db_column_int64  (stmt, 3);
	b->parental_gene_name   = db_column_text   (stmt, 4);
	b->parental_strand      = db_column_text   (stmt, 5);
	b->level                = db_column_int    (stmt, 6);
	b->insertion_point      = db_column_int64  (stmt, 7);
	b->insertion_point_type = db_column_int    (stmt, 8);
	b->orientation_rho      = db_column_double (stmt, 9);
	b->orientation_p_value  = db_column_double (stmt, 10);
	b->acm                  = db_column_int    (stmt, 11);
	b->sr_acm               = db_column_int    (stmt, 12);
	b->exonic               = db_column_text   (stmt, 13);
	b->intragenic           = db_column_text   (stmt, 14);
	b->near                 = db_column_text   (stmt, 15);
	b->breakpoint_left      = db_column_int64  (stmt, 16);
	b->breakpoint_left_sr   = db_column_int    (stmt, 17);
	b->breakpoint_right     = db_column_int64  (stmt, 18);
	b->breakpoint_right_sr  = db_column_int    (stmt, 19);
	b->polya_len            = db_column_int    (stmt, 20);
	b->polya_lower_bound    = db_column_int    (stmt, 21);
	b->polya_strand         = db_column_text   (stmt, 22);
	b->polya_sr             = db_column_int    (stmt, 23);
	b->pg_exons             = db_column_text   (stmt, 24);
	b->eej                  = db_column_int    (stmt, 25);
	b->eej_list             = db_column_text   (stmt, 26);
	b->five_prime_pos       = db_column_int64  (stmt, 27);
	b->five_prime_exon      = db_column_text   (stmt, 28);
	b->five_prime_sr        = db_column_int    (stmt, 29);
	b->three_prime_pos      = db_column_int64  (stmt, 30);
	b->three_prime_exon     = db_column_text   (stmt, 31);
	b->three_prime_sr       = db_column_int    (stmt, 32);
	b->ins_len              = db_column_int    (stmt, 33);
	b->ins_seq              = db_column_text   (stmt, 34);
	b->left_seq             = db_column_text   (stmt, 35);
	b->right_seq            = db_column_text   (stmt, 36);
	b->mapq_mean            = db_column_double (stmt, 37);
	b->parental_others      = db_column_text   (stmt, 38);
	b->ir                   = db_column_int    (stmt, 39);
	b->ir_list              = db_column_text   (stmt, 40);
	b->pgmates              = db_column_int    (stmt, 41);
}

static double
vcf_qual (Hash *gi, const List *hl)
{
	const ListElmt *cur = NULL;
	const VCFHeader *h = NULL;
	const VCFGenotype *g = NULL;
	double max = 0.0;
	double sum = 0.0;
	double qual = 0.0;
	int informative = 0;

	/*
	* QUAL = -10 log10 P(site is not variant). With a flat
	* prior, a sample is homozygous reference with probability
	* L(0/0) / (L(0/0) + L(0/1) + L(1/1)) and the site is not
	* variant if all samples are 0/0. The likelihoods are log10,
	* so normalize them in log space. Samples without reads are
	* not informative
	*/
	for (cur = list_head (hl); cur != NULL; cur = list_next (cur))
		{
			h = list_data (cur);
			g = hash_lookup (gi, &h->id);

			if (g == NULL || (g->reference_depth + g->alternate_depth) == 0)
				continue;

			max = fmax (g->ho_ref_likelihood,
					fmax (g->he_likelihood, g->ho_alt_likelihood));

			sum = pow (10.0, g->ho_ref_likelihood - max)
				+ pow (10.0, g->he_likelihood - max)
				+ pow (10.0, g->ho_alt_likelihood - max);

			// -10 log10 P(0/0)
			qual += -10.0 * (g->ho_ref_likelihood - max - log10 (sum));
			informative++;
		}

	if (!informative)
		return -1.0;

	return qual > VCF_MAX_QUAL ? VCF_MAX_QUAL : qual;
}

static const char *
genotype_likelihood (const double ho_ref, const double he, const double ho_alt)
{
	return
		((ho_ref > he || fequal (ho_ref, he)) && (ho_ref > ho_alt))
		|| ((ho_ref > ho_alt || fequal (ho_ref, ho_alt)) && (ho_ref > he))
		? "0/0"
		: (!fequal (ho_ref, 0) && fequal (ho_ref, he) && fequal (ho_ref, ho_alt))
			|| (he > ho_ref && (he > ho_alt || fequal (he, ho_alt)))
			? "0/1"
			: ho_alt > ho_ref && ho_alt > he
				? "1/1"
				: "./.";
}

/*
 * Sequences for primer design. Ranges of the reference,
 * with 'flank' bases at each side:
 * - left: The flank ending at the left breakpoint;
 * - right: The flank starting at the right breakpoint;
 * - empty: The allele without the insertion - the flanks
 *   and, between them, the target site duplication (or
 *   the bases between the breakpoints). 'junction' is the
 *   number of bases before it. Return 0 when there is no
 *   breakpoint, or they are inconsistent;
 * - junction: The end of the first exon and the start of
 *   the second one, never beyond the exon
 */
static void
vcf_primer_left_range (const long left, const int flank,
		long *start, long *end)
{
	*start = left > flank ? left - flank + 1 : 1;
	*end = left;
}

static void
vcf_primer_right_range (const long right, const int flank,
		long *start, long *end)
{
	*start = right;
	*end = right + flank - 1;
}

static int
vcf_primer_empty_range (const long left, const int left_sr,
		const long right, const int right_sr, const int flank,
		long *start, long *end, long *junction)
{
	long lo = 0;
	long hi = 0;

	if (left_sr > 0 && right_sr > 0)
		{
			if (labs (left - right + 1) > VCF_MAX_TSD_LEN)
				return 0;

			lo = left >= right ? right : left + 1;
			hi = left >= right ? left : right - 1;
		}
	else if (left_sr > 0)
		{
			lo = left + 1;
			hi = left;
		}
	else if (right_sr > 0)
		{
			lo = right;
			hi = right - 1;
		}
	else
		return 0;

	*start = lo > flank ? lo - flank : 1;
	*end = hi + flank;
	*junction = lo - *start;

	return 1;
}

/*
 * The target site, where a tandem repeat is searched: The
 * bases from one breakpoint to the other, both included,
 * or the single breakpoint. A deletion longer than
 * VCF_MAX_TSD_LEN gives a site at each breakpoint. Fill
 * 'site' with the [start, end] of each one and return how
 * many: 0 without a breakpoint
 */
static int
vcf_tsite_sites (const long left, const int left_sr,
		const long right, const int right_sr, long site[2][2])
{
	if (left_sr > 0 && right_sr > 0)
		{
			site[0][0] = left >= right ? right : left;
			site[0][1] = left >= right ? left : right;

			if (site[0][1] - site[0][0] + 1 <= VCF_MAX_TSD_LEN)
				return 1;

			site[0][0] = site[0][1] = left;
			site[1][0] = site[1][1] = right;
			return 2;
		}

	if (left_sr > 0 || right_sr > 0)
		{
			site[0][0] = site[0][1] = left_sr > 0 ? left : right;
			return 1;
		}

	return 0;
}

static void
vcf_tsite_range (const long site[2], long *start, long *end)
{
	*start = site[0] > VCF_TSITE_FLANK ? site[0] - VCF_TSITE_FLANK : 1;
	*end = site[1] + VCF_TSITE_FLANK;
}

static void
vcf_primer_junction_range (const long start1, const long end1,
		const long start2, const long end2, const int flank,
		long *start, long *end)
{
	*start = end1 - flank + 1 > start1 ? end1 - flank + 1 : start1;
	*end = start2 + flank - 1 < end2 ? start2 + flank - 1 : end2;
}

static sqlite3_stmt *
prepare_primer_junction_stmt (sqlite3 *db)
{
	log_trace ("Inside %s", __func__);

	/*
	* The exon-exon junctions of a retrocopy - or of all of
	* them for ?1 = 0. Each junction is stored once, with the
	* exons of one transcript, but exons of other transcripts
	* share the same boundaries: Take the longest of them for
	* the flanks
	*/
	const char sql[] =
		"SELECT e1.chr, MIN(x1.start), e1.end,\n"
		"	e2.start, MAX(x2.end), e1.strand, j.reads\n"
		"FROM junction AS j\n"
		"INNER JOIN exon AS e1\n"
		"	ON e1.id = j.exon_id1\n"
		"INNER JOIN exon AS e2\n"
		"	ON e2.id = j.exon_id2\n"
		"INNER JOIN exon AS x1\n"
		"	ON x1.gene_name = e1.gene_name\n"
		"		AND x1.chr = e1.chr\n"
		"		AND x1.end = e1.end\n"
		"INNER JOIN exon AS x2\n"
		"	ON x2.gene_name = e2.gene_name\n"
		"		AND x2.chr = e2.chr\n"
		"		AND x2.start = e2.start\n"
		"WHERE ?1 = 0 OR j.retrocopy_id = ?1\n"
		"GROUP BY j.retrocopy_id, j.exon_id1, j.exon_id2\n"
		"ORDER BY j.retrocopy_id ASC, e1.end ASC, e2.start ASC";

	log_debug ("Query schema:\n%s", sql);
	return db_prepare (db, sql);
}

static Hash *
vcf_index_regions (sqlite3 *db, const VCFOption *opt, Hash **contig_len)
{
	log_trace ("Inside %s", __func__);

	sqlite3_stmt *stmt = NULL;
	List *regions = NULL;
	Hash *fidx = NULL;

	const char *fasta_file = opt->fasta_file;
	const int flank = opt->primer_flank;
	const char *chr = NULL;
	long ip = 0;
	long left = 0;
	long right = 0;
	long pos = 0;
	long start = 0;
	long end = 0;
	long junction = 0;
	int left_sr = 0;
	int right_sr = 0;
	long site[2][2] = {};
	int n_sites = 0;
	int i = 0;

	// The only regions needed: The base before the
	// insertion (REF), the TSD and the target site
	const char sql[] =
		"SELECT chr, insertion_point,\n"
		"	COALESCE(breakpoint_left, 0), breakpoint_left_sr,\n"
		"	COALESCE(breakpoint_right, 0), breakpoint_right_sr\n"
		"FROM retrocopy";

	regions = list_new ((DestroyNotify) fasta_region_free);

	log_debug ("Query schema:\n%s", sql);
	stmt = db_prepare (db, sql);

	while (db_step (stmt) == SQLITE_ROW)
		{
			chr      = db_column_text  (stmt, 0);
			ip       = db_column_int64 (stmt, 1);
			left     = db_column_int64 (stmt, 2);
			left_sr  = db_column_int   (stmt, 3);
			right    = db_column_int64 (stmt, 4);
			right_sr = db_column_int   (stmt, 5);

			pos = ip == 1 ? ip : ip - 1;
			list_append (regions, fasta_region_new (chr, pos, pos));

			if (left_sr > 0 && right_sr > 0
					&& left >= right && (left - right + 1) <= VCF_MAX_TSD_LEN)
				list_append (regions, fasta_region_new (chr, right, left));

			// The target site and its flanks, for the
			// tandem repeats
			n_sites = vcf_tsite_sites (left, left_sr, right, right_sr, site);
			for (i = 0; i < n_sites; i++)
				{
					vcf_tsite_range (site[i], &start, &end);
					list_append (regions, fasta_region_new (chr, start, end));
				}

			if (opt->primer_file == NULL)
				continue;

			// The flanks of the breakpoints and the
			// allele without the insertion
			if (left_sr > 0)
				{
					vcf_primer_left_range (left, flank, &start, &end);
					list_append (regions, fasta_region_new (chr, start, end));
				}

			if (right_sr > 0)
				{
					vcf_primer_right_range (right, flank, &start, &end);
					list_append (regions, fasta_region_new (chr, start, end));
				}

			if (vcf_primer_empty_range (left, left_sr, right, right_sr,
						flank, &start, &end, &junction))
				list_append (regions, fasta_region_new (chr, start, end));
		}

	// The exons at each side of the junctions
	if (opt->primer_file != NULL)
		{
			db_finalize (stmt);
			stmt = prepare_primer_junction_stmt (db);
			db_bind_int (stmt, 1, 0);

			while (db_step (stmt) == SQLITE_ROW)
				{
					chr = db_column_text (stmt, 0);

					vcf_primer_junction_range (db_column_int64 (stmt, 1),
							db_column_int64 (stmt, 2), db_column_int64 (stmt, 3),
							db_column_int64 (stmt, 4), flank, &start, &end);

					list_append (regions, fasta_region_new (chr, start,
								db_column_int64 (stmt, 2)));
					list_append (regions, fasta_region_new (chr,
								db_column_int64 (stmt, 3), end));
				}
		}

	log_info ("Extract %zu regions from '%s'", list_size (regions), fasta_file);
	fidx = fasta_index_regions (fasta_file, regions, contig_len);

	list_free (regions);
	db_finalize (stmt);

	return fidx;
}

/*
 * The chromosomes of the retrocopies must be at the
 * reference. None of them: It is not the reference of
 * the alignments. Some of them: Their REF is 'N'
 */
static void
vcf_check_reference (sqlite3 *db, Hash *contig_len, const char *fasta_file)
{
	log_trace ("Inside %s", __func__);

	sqlite3_stmt *stmt = NULL;
	char *missing = NULL;
	const char *chr = NULL;
	int num_chr = 0;
	int num_missing = 0;
	int num_records = 0;

	const char sql[] =
		"SELECT chr, COUNT(*)\n"
		"FROM retrocopy\n"
		"GROUP BY chr\n"
		"ORDER BY chr";

	log_debug ("Query schema:\n%s", sql);
	stmt = db_prepare (db, sql);

	while (db_step (stmt) == SQLITE_ROW)
		{
			chr = db_column_text (stmt, 0);
			num_chr++;

			if (hash_contains (contig_len, chr))
				continue;

			if (missing == NULL)
				missing = xstrdup (chr);

			num_missing++;
			num_records += db_column_int (stmt, 1);
		}

	db_finalize (stmt);

	if (num_missing > 0 && num_missing == num_chr)
		log_fatal ("None of the %d chromosomes of the retrocopies (as '%s') "
				"is at the reference '%s': Is it the reference genome of the "
				"alignments?", num_chr, missing, fasta_file);

	if (num_missing > 0)
		log_warn ("%d of the %d chromosomes of the retrocopies (as '%s') "
				"are not at the reference '%s': REF is 'N' for their %d "
				"retrocopies", num_missing, num_chr, missing, fasta_file,
				num_records);

	xfree (missing);
}

static const char *
vcf_region_lookup (Hash *fidx, const char *chr, long start, long end)
{
	const char *seq = NULL;
	char *key = NULL;

	key = fasta_region_key (chr, start, end);
	seq = hash_lookup (fidx, key);
	xfree (key);

	return seq;
}

/*
 * The target site duplication of 'b' - its 'k' bases at
 * 'seq + offset', the reference - as one unit of a longer
 * repeat, with a copy beside it: At the reference, as a
 * minisatellite, or at the clipped sequences of the
 * breakpoints, when the sample has the stretch once more
 * than the reference. The clips of the right breakpoint
 * come before the target site, and the ones of the left
 * breakpoint after it. Return 1 and fill 'tr' with the
 * longest one, or 0
 */
static int
vcf_tsd_unit (const VCFBody *b, const char *seq, long len, long offset,
		int k, TandemRepeat *tr)
{
	TandemRepeat cur = {};
	char *buf = NULL;
	long right_len = 0;
	long left_len = 0;
	int max = k + VCF_TSD_UNIT_SHIFT;
	int mismatches = k / VCF_TSD_UNIT_DIFF;

	memset (tr, 0, sizeof (TandemRepeat));

	if (tandem_unit_copy (seq, len, offset, k, VCF_TSD_UNIT_SHIFT,
				mismatches, &cur))
		*tr = cur;

	// Up to 'max' bases of each clip, next to the site
	if (strcmp (b->right_seq, "?"))
		right_len = strlen (b->right_seq);
	if (right_len > max)
		right_len = max;

	if (strcmp (b->left_seq, "?"))
		left_len = strlen (b->left_seq);
	if (left_len > max)
		left_len = max;

	if (right_len + left_len == 0)
		return tr->span > 0;

	buf = xcalloc (right_len + k + left_len + 1, sizeof (char));

	memcpy (buf, b->right_seq + strlen (b->right_seq) - right_len, right_len);
	memcpy (buf + right_len, seq + offset, k);
	memcpy (buf + right_len + k, b->left_seq, left_len);

	if (tandem_unit_copy (buf, right_len + k + left_len, right_len, k,
				VCF_TSD_UNIT_SHIFT, mismatches, &cur)
			&& cur.span > tr->span)
		*tr = cur;

	xfree (buf);
	return tr->span > 0;
}

/*
 * The longest tandem repeat at the target site of 'b',
 * if any: A short unit repeated at the reference, or else
 * the target site duplication as one unit of a longer
 * repeat.
 * Return 1 and fill 'tr', or 0
 */
static int
vcf_tsite_repeat (Hash *fidx, const VCFBody *b, TandemRepeat *tr)
{
	TandemRepeat cur = {};
	long site[2][2] = {};
	const char *seq = NULL;
	long start = 0;
	long end = 0;
	long k = 0;
	int n = 0;
	int i = 0;

	memset (tr, 0, sizeof (TandemRepeat));

	n = vcf_tsite_sites (b->breakpoint_left, b->breakpoint_left_sr,
			b->breakpoint_right, b->breakpoint_right_sr, site);

	for (i = 0; i < n; i++)
		{
			vcf_tsite_range (site[i], &start, &end);
			seq = vcf_region_lookup (fidx, b->chr, start, end);

			// Not at the reference: The contig is missing, or
			// shorter than the site
			if (seq == NULL)
				continue;

			// The flank may be cut at the end of the contig
			end = start + strlen (seq) - 1;

			if (tandem_repeat_find (seq, end - start + 1,
						site[i][0] - VCF_TSITE_MARGIN - start,
						site[i][1] + VCF_TSITE_MARGIN - start, &cur)
					&& cur.span > tr->span)
				*tr = cur;

			/*
			* A duplication: Both breakpoints, at one site. Only
			* when there is no short unit - a duplication within
			* a microsatellite has always a copy beside it, and
			* the short unit tells more: A run of A or T keeps
			* the TSD as a hallmark
			*/
			k = site[i][1] - site[i][0] + 1;
			if (tr->span == 0 && n == 1
					&& b->breakpoint_left_sr > 0 && b->breakpoint_right_sr > 0
					&& b->breakpoint_left >= b->breakpoint_right
					&& k >= VCF_TSD_UNIT_MIN
					&& vcf_tsd_unit (b, seq, end - start + 1, site[i][0] - start,
						k, &cur))
				*tr = cur;
		}

	return tr->span > 0;
}

/*
 * The rank of each sample at the VCF header ('hl'), for
 * the read names to follow it
 */
static void
vcf_rank_samples (sqlite3 *db, const List *hl)
{
	log_trace ("Inside %s", __func__);

	sqlite3_stmt *stmt = NULL;
	const VCFHeader *h = NULL;
	const ListElmt *cur = NULL;
	int rank = 0;

	db_exec (db,
			"DROP TABLE IF EXISTS temp.sample_rank;\n"
			"CREATE TEMP TABLE sample_rank (\n"
			"	source_id INTEGER PRIMARY KEY,\n"
			"	rank INTEGER NOT NULL)");

	stmt = db_prepare (db, "INSERT INTO temp.sample_rank VALUES (?1,?2)");

	for (cur = list_head (hl); cur != NULL; cur = list_next (cur))
		{
			h = list_data (cur);

			db_reset (stmt);
			db_clear_bindings (stmt);
			db_bind_int (stmt, 1, h->id);
			db_bind_int (stmt, 2, rank++);
			db_step (stmt);
		}

	db_finalize (stmt);
}

static sqlite3_stmt *
prepare_rnames_query_stmt (sqlite3 *db)
{
	log_trace ("Inside %s", __func__);

	/*
	* Reads used to detect the retrocopy by source, with
	* their roles in the evidence: The roles are flags,
	* so their distinct sum is a bitwise OR. The clustered
	* reads carry their names; only the evidence outside
	* the clusters is read from the alignments
	*/
	const char sql[] =
		"WITH\n"
		"	cread (alignment_id, source_id, qname) AS (\n"
		"		SELECT DISTINCT c.alignment_id, c.source_id, c.qname\n"
		"		FROM cluster_merging AS cm\n"
		"		INNER JOIN clustering AS c\n"
		"			ON c.cluster_id = cm.cluster_id\n"
		"				AND c.cluster_sid = cm.cluster_sid\n"
		"		WHERE cm.retrocopy_id = ?1\n"
		"	),\n"
		"	role (source_id, qname, role) AS (\n"
		"		SELECT COALESCE(r.source_id, a.source_id),\n"
		"			COALESCE(r.qname, a.qname),\n"
		"			SUM(DISTINCT e.role)\n"
		"		FROM evidence AS e\n"
		"		LEFT JOIN cread AS r\n"
		"			ON r.alignment_id = e.alignment_id\n"
		"		LEFT JOIN alignment AS a\n"
		"			ON r.alignment_id IS NULL\n"
		"				AND a.id = e.alignment_id\n"
		"		WHERE e.retrocopy_id = ?1\n"
		"		GROUP BY 1, 2\n"
		"	),\n"
		"	read (source_id, qname) AS (\n"
		"		SELECT DISTINCT source_id, qname\n"
		"		FROM cread\n"
		"	)\n"
		"SELECT r.source_id, r.qname, COALESCE(o.role, 0)\n"
		"FROM read AS r\n"
		"INNER JOIN temp.sample_rank AS k\n"
		"	USING (source_id)\n"
		"LEFT JOIN role AS o\n"
		"	USING (source_id, qname)\n"
		"ORDER BY k.rank ASC, r.qname ASC";

	log_debug ("Query schema:\n%s", sql);
	return db_prepare (db, sql);
}

static const char *
vcf_evidence_roles (const int role, char *buf, const size_t size)
{
	buf[0] = '\0';

	// No role: A discordant read
	if (role == 0)
		{
			snprintf (buf, size, "discordant");
			return buf;
		}

	snprintf (buf, size, "%s%s%s%s",
			role & RETROCOPY_EVIDENCE_SPLIT_LEFT  ? ",split_left"  : "",
			role & RETROCOPY_EVIDENCE_SPLIT_RIGHT ? ",split_right" : "",
			role & RETROCOPY_EVIDENCE_POLYA       ? ",polya"       : "",
			role & RETROCOPY_EVIDENCE_JUNCTION    ? ",junction"    : "");

	// Skip the leading comma
	memmove (buf, buf + 1, strlen (buf));
	return buf;
}

static void
vcf_print_rnames (sqlite3_stmt *stmt, const List *hl, FILE *fp,
		const int retrocopy_id)
{
	const VCFHeader *h = NULL;
	const ListElmt *cur = NULL;
	int source_id = 0;
	int source_id_prev = 0;

	db_reset (stmt);
	db_clear_bindings (stmt);
	db_bind_int (stmt, 1, retrocopy_id);

	char roles[64] = {};

	/*
	* One read per line: retrocopy id, sample, read name and
	* its roles, separated by tab. A read name (QNAME) never
	* has tab, so it can be written as it is - e.g. Illumina
	* names with colons
	*/
	while (db_step (stmt) == SQLITE_ROW)
		{
			source_id = db_column_int (stmt, 0);

			// Look for the sample name only when it changes
			if (source_id != source_id_prev)
				{
					for (cur = list_head (hl); cur != NULL; cur = list_next (cur))
						{
							h = list_data (cur);
							if (h->id == source_id)
								break;
						}

					assert (cur != NULL);
					source_id_prev = source_id;
				}

			xfprintf (fp, VCF_ID_FMT "\t%s\t%s\t%s\n", retrocopy_id,
					h->name, db_column_text (stmt, 1),
					vcf_evidence_roles (db_column_int (stmt, 2),
						roles, sizeof (roles)));
		}
}

static void
vcf_print_seq (FILE *fp, const char *seq)
{
	size_t len = strlen (seq);
	size_t i = 0;

	for (i = 0; i < len; i += VCF_FASTA_WIDTH)
		xfprintf (fp, "%.*s\n", VCF_FASTA_WIDTH, seq + i);
}

static void
vcf_print_insertion (FILE *fp, const VCFBody *b, const long pos)
{
	xfprintf (fp, ">" VCF_ID_FMT " %s:%li PG=%s SVLEN=%d predicted\n",
			b->id, b->chr, pos, b->parental_gene_name, b->ins_len);

	vcf_print_seq (fp, b->ins_seq);
}

static int
vcf_print_primer (FILE *fp, sqlite3_stmt *stmt, Hash *fidx,
		const VCFBody *b, const char *filter, const int flank)
{
	const char *seq = NULL;
	const char *seq2 = NULL;
	const char *chr = NULL;
	String *s = NULL;
	long start = 0;
	long end = 0;
	long start2 = 0;
	long end2 = 0;
	long junction = 0;
	int minus = 0;
	int n = 0;
	int i = 0;

	// At least one breakpoint
	if (b->breakpoint_left_sr == 0 && b->breakpoint_right_sr == 0)
		return 0;

	s = string_sized_new (BUFSIZ);

	/*
	* All the sequences are at the forward strand of the
	* reference, but the exon-exon junctions: They are at
	* the strand of the parental gene. 'junction' is the
	* number of bases before the junction
	*/

	// Allele without the insertion
	if (vcf_primer_empty_range (b->breakpoint_left, b->breakpoint_left_sr,
				b->breakpoint_right, b->breakpoint_right_sr, flank,
				&start, &end, &junction))
		{
			seq = vcf_region_lookup (fidx, b->chr, start, end);

			if (seq != NULL)
				{
					// The flank may be cut at the end of the contig
					end = start + strlen (seq) - 1;

					xfprintf (fp, ">" VCF_ID_FMT "_empty %s:%li-%li PG=%s "
							"FILTER=%s junction=%li\n",
							b->id, b->chr, start, end,
							b->parental_gene_name, filter, junction);

					vcf_print_seq (fp, seq);
					n++;
				}
		}

	// Left flank and the observed start of the insertion
	if (b->breakpoint_left_sr > 0 && strcmp (b->left_seq, "?"))
		{
			vcf_primer_left_range (b->breakpoint_left, flank, &start, &end);
			seq = vcf_region_lookup (fidx, b->chr, start, end);

			if (seq != NULL)
				{
					xfprintf (fp, ">" VCF_ID_FMT "_left %s:%li-%li PG=%s "
							"FILTER=%s junction=%li\n",
							b->id, b->chr, start, end,
							b->parental_gene_name, filter, end - start + 1);

					string_printf (s, "%s%s", seq, b->left_seq);
					vcf_print_seq (fp, s->str);
					n++;
				}
		}

	// Observed end of the insertion and the right flank
	if (b->breakpoint_right_sr > 0 && strcmp (b->right_seq, "?"))
		{
			vcf_primer_right_range (b->breakpoint_right, flank, &start, &end);
			seq = vcf_region_lookup (fidx, b->chr, start, end);

			if (seq != NULL)
				{
					// The flank may be cut at the end of the contig
					end = start + strlen (seq) - 1;

					xfprintf (fp, ">" VCF_ID_FMT "_right %s:%li-%li PG=%s "
							"FILTER=%s junction=%zu\n",
							b->id, b->chr, start, end,
							b->parental_gene_name, filter, strlen (b->right_seq));

					string_printf (s, "%s%s", b->right_seq, seq);
					vcf_print_seq (fp, s->str);
					n++;
				}
		}

	// Exon-exon junctions
	db_reset (stmt);
	db_clear_bindings (stmt);
	db_bind_int (stmt, 1, b->id);

	while (db_step (stmt) == SQLITE_ROW)
		{
			chr    = db_column_text  (stmt, 0);
			end    = db_column_int64 (stmt, 2);
			start2 = db_column_int64 (stmt, 3);
			minus  = !strcmp (db_column_text (stmt, 5), "-");

			vcf_primer_junction_range (db_column_int64 (stmt, 1), end,
					start2, db_column_int64 (stmt, 4), flank, &start, &end2);

			seq  = vcf_region_lookup (fidx, chr, start, end);
			seq2 = vcf_region_lookup (fidx, chr, start2, end2);

			if (seq == NULL || seq2 == NULL)
				continue;

			string_printf (s, "%s%s", seq, seq2);

			if (minus)
				revcomp (s->str, s->len);

			xfprintf (fp, ">" VCF_ID_FMT "_eej%d %s:%li-%li,%li-%li PG=%s "
					"FILTER=%s junction=%li strand=%c reads=%d\n",
					b->id, ++i, chr, start, end, start2, end2,
					b->parental_gene_name, filter,
					minus ? end2 - start2 + 1 : end - start + 1,
					minus ? '-' : '+', db_column_int (stmt, 6));

			vcf_print_seq (fp, s->str);
			n++;
		}

	string_free (s, 1);
	return n;
}

static void
vcf_print_body (sqlite3 *db, const List *hl, Hash *fidx, FILE *fp,
		FILE *rnames_fp, FILE *ins_fp, FILE *primer_fp, const regex_t *primary,
		VCFOption *opt)
{
	log_trace ("Inside %s", __func__);

	sqlite3_stmt *retrocopy_stmt = NULL;
	sqlite3_stmt *genotype_stmt = NULL;

	ListElmt *cur = NULL;
	VCFHeader *h = NULL;
	Hash *gi = NULL;

	VCFGenotype *g = NULL;
	VCFBody b = {};

	long pos = 0;
	char base = 0;

	long tsd_len = 0;
	int tsd = 0;
	TandemRepeat tr = {};
	int has_tr = 0;
	char orho_polarity = 0;
	double qual = 0.0;
	int num_breakpoints = 0;
	int single_parental = 0;
	int both_breakpoints = 0;
	int failed = 0;
	int i = 0;
	String *filter = string_sized_new (128);

	sqlite3_stmt *rnames_stmt = NULL;
	sqlite3_stmt *primer_stmt = NULL;
	const char *ref = NULL;

	// Prepare retrocopy query
	retrocopy_stmt = prepare_retrocopy_query_stmt (db,
			opt->near_gene_dist, opt->min_ir);

	// Prepare genotype query
	genotype_stmt = prepare_genotype_query_stmt (db);

	// Prepare read names query, in the order of the
	// samples at the header
	vcf_rank_samples (db, hl);
	rnames_stmt = prepare_rnames_query_stmt (db);

	// Prepare exon-exon junctions query
	if (primer_fp != NULL)
		primer_stmt = prepare_primer_junction_stmt (db);

	while (db_step (retrocopy_stmt) == SQLITE_ROW)
		{
			vcf_get_body_line (retrocopy_stmt, &b);
			gi = vcf_index_genotype (genotype_stmt, b.id);

			// Pos is 1 position before the insertion
			pos = b.insertion_point == 1
				? b.insertion_point
				: b.insertion_point - 1;

			base = 'N';
			ref = vcf_region_lookup (fidx, b.chr, pos, pos);

			if (ref == NULL)
				log_debug ("Retrocopy at %s:%li not found at the reference '%s': REF is 'N'",
						b.chr, b.insertion_point, opt->fasta_file);
			else
				base = ref[0];

			// A tandem repeat at the target site: The
			// breakpoints may slide along it
			has_tr = vcf_tsite_repeat (fidx, &b, &tr);

			/*
			* Filters: A PASS retrocopy has its insertion point
			* well defined - a target for validation - and at
			* least one hallmark of retrotransposition.
			* Duplication, blunt insertion and deletion are all
			* valid target sites
			*/
			qual = vcf_qual (gi, hl);
			num_breakpoints = (b.breakpoint_left_sr > 0) + (b.breakpoint_right_sr > 0);
			both_breakpoints = num_breakpoints == 2;
			tsd_len = b.breakpoint_left - b.breakpoint_right + 1;

			/*
			* The TSD is a hallmark when the target site is a
			* duplication, but not at a tandem repeat: A repeat
			* that slipped looks like one. A run of A or T is
			* the exception - LINE-1 cuts at T-rich sites
			*/
			tsd = both_breakpoints && tsd_len >= opt->min_tsd
				&& (!has_tr || (tr.unit_len == 1
							&& (tr.unit[0] == 'A' || tr.unit[0] == 'T')));

			// A single parental gene, or one chosen
			// among overlapped parental genes
			single_parental = (b.level & ~RETROCOPY_TSITE_MERGED) == RETROCOPY_PASS
				|| (b.level & RETROCOPY_PARENTAL_CHOSEN);

			orho_polarity = '?';
			if (single_parental
					&& b.orientation_p_value <= opt->orientation_error)
				orho_polarity = b.orientation_rho >= 0.0
					? !strcmp (b.parental_strand, "+") ? '+' : '-'
					: !strcmp (b.parental_strand, "+") ? '-' : '+';

			failed = 0;

			if (qual >= 0.0 && qual < opt->min_qual)
				failed |= VCF_FILTER_LOW_QUAL;

			if (b.mapq_mean < opt->min_mapq)
				failed |= VCF_FILTER_LOW_MAPQ;

			if (!single_parental)
				failed |= VCF_FILTER_AMBIGUOUS_PARENTAL;

			// All the split reads, whatever their side
			if (b.sr_acm < opt->min_sr)
				failed |= VCF_FILTER_LOW_SR;

			// The target site needs the left and the
			// right breakpoints
			if (num_breakpoints == 0)
				failed |= VCF_FILTER_NO_BREAKPOINT;
			else if (num_breakpoints == 1)
				failed |= VCF_FILTER_ONE_BREAKPOINT;

			// A duplication too long: The breakpoints come
			// from unrelated reads, not from the same event.
			// A deletion is bounded by the cluster window
			if (both_breakpoints && tsd_len > opt->max_tsd)
				failed |= VCF_FILTER_TSD_OUTLIER;

			// No evidence that it is a retrocopy
			if (!tsd && b.polya_sr == 0 && b.eej == 0)
				failed |= VCF_FILTER_NO_HALLMARK;

			/*
			* Is there a copy longer than a read? Its reads at
			* the insertion site have mates inside the parental
			* exons. A short piece of an exon copied to the site
			* - shorter than a read - has none: Only the pieces
			* of the split reads reach the parental gene. Nor a
			* stretch shared by the site and an exon: Its reads
			* are pairs of the parental gene, with a supplementary
			* piece at the site - not primary there
			*/
			if (b.pgmates < opt->min_pgmates)
				failed |= VCF_FILTER_NO_PARENTAL_MATE;

			// An alt, decoy, unplaced or HLA contig: It
			// copies part of a primary chromosome, or it is
			// a piece of sequence too short for both flanks
			if (regexec (primary, b.chr, 0, NULL, 0) != 0)
				failed |= VCF_FILTER_NON_PRIMARY;

			failed &= ~opt->disabled_filters;

			string_clear (filter);
			for (i = 0; filter_defs[i].id != NULL; i++)
				if (failed & filter_defs[i].flag)
					string_concat_printf (filter, "%s%s",
							filter->len ? ";" : "", filter_defs[i].id);

			if (!failed)
				{
					string_set (filter, "PASS");
					opt->num_pass++;
				}

			xfprintf (fp, "%s\t%li\t" VCF_ID_FMT "\t%c\t<INS:ME:RTC>\t",
					b.chr, pos, b.id, base);

			if (qual >= 0.0)
				xfprintf (fp, "%.1f", qual);
			else
				xfprintf (fp, ".");

			xfprintf (fp, "\t%s\tSVTYPE=INS", filter->str);

			// Imprecise retrocopies
			if (b.insertion_point_type == RETROCOPY_INSERTION_POINT_WINDOW_MEAN)
				{
					xfprintf (fp,
						";IMPRECISE;CIPOS=%li,%li",
						b.window_start - b.insertion_point,
						b.window_end - b.insertion_point);
				}

			/*
			* Polarity: The orientation of the event, from the
			* orientation correlation. The strand given by the
			* poly-A junction is reported apart (POLYASTRAND)
			*/
			if (orho_polarity != '?')
				xfprintf (fp, ";ORHO=%f;POLARITY=%c",
						b.orientation_rho, orho_polarity);

			// Parental gene. PGTYPE has no flag for the choice:
			// PGALT tells that PG was chosen among overlapped ones
			xfprintf (fp,
				";PG=%s;PGTYPE=%d",
				b.parental_gene_name,
				b.level & ~(RETROCOPY_PARENTAL_CHOSEN | RETROCOPY_TSITE_MERGED));

			if (strcmp (b.parental_others, "?"))
				xfprintf (fp, ";PGALT=%s", b.parental_others);

			if (strcmp (b.pg_exons, "?"))
				xfprintf (fp, ";PGEXONS=%s", b.pg_exons);

			if (b.pgmates > 0)
				xfprintf (fp, ";PGMATES=%d", b.pgmates);

			// Hallmarks observed
			if (tsd || b.polya_sr > 0 || b.eej > 0)
				xfprintf (fp, ";HALLMARKS=%s%s%s%s%s",
						tsd ? "TSD" : "",
						tsd && (b.polya_sr > 0 || b.eej > 0) ? "," : "",
						b.polya_sr > 0 ? "POLYA" : "",
						b.polya_sr > 0 && b.eej > 0 ? "," : "",
						b.eej > 0 ? "EEJ" : "");

			// Exon-exon junctions
			if (b.eej > 0)
				xfprintf (fp, ";EEJ=%d;EEJLIST=%s", b.eej, b.eej_list);

			// Intron retention: Mates inside the
			// introns of the parental gene
			if (b.ir > 0)
				xfprintf (fp, ";IR=%d;IRLIST=%s", b.ir, b.ir_list);

			// Retrocopy ends into the parental gene
			if (b.five_prime_sr > 0)
				xfprintf (fp, ";PG5P=%s:%li:%d", b.five_prime_exon,
						b.five_prime_pos, b.five_prime_sr);

			if (b.three_prime_sr > 0)
				xfprintf (fp, ";PG3P=%s:%li:%d", b.three_prime_exon,
						b.three_prime_pos, b.three_prime_sr);

			if (b.ins_len > 0)
				xfprintf (fp, ";SVLEN=%d", b.ins_len);

			// Observed sequences at the junctions
			if (strcmp (b.left_seq, "?"))
				xfprintf (fp, ";LEFT_SVINSSEQ=%s", b.left_seq);

			if (strcmp (b.right_seq, "?"))
				xfprintf (fp, ";RIGHT_SVINSSEQ=%s", b.right_seq);

			// Print HOST and NEAR genes
			if (strcmp (b.intragenic, "?"))
				{
					// Exonic
					if (strcmp (b.exonic, "?"))
						xfprintf (fp, ";EXONIC=%s", b.exonic);

					// If not exonic, but intragenic - or
					// exonic different than intragenic, then
					// it is intronic
					if (strcmp (b.exonic, b.intragenic))
						xfprintf (fp, ";INTRONIC=%s", b.intragenic);
				}
			// If not intragenic, it may be near
			// some gene
			else if (strcmp (b.near, "?"))
				xfprintf (fp, ";NEAR=%s", b.near);

			// Depth
			xfprintf (fp, ";DP=%d", b.acm);

			// Splitted reads for precise retrocopies
			if (b.insertion_point_type
					== RETROCOPY_INSERTION_POINT_SUPPLEMENTARY_MODE)
				{
					xfprintf (fp, ";SR=%d", b.sr_acm);
				}

			// Breakpoints
			if (b.breakpoint_left_sr > 0)
				xfprintf (fp, ";LBKP=%li;LSR=%d",
						b.breakpoint_left, b.breakpoint_left_sr);

			if (b.breakpoint_right_sr > 0)
				xfprintf (fp, ";RBKP=%li;RSR=%d",
						b.breakpoint_right, b.breakpoint_right_sr);

			// Target site: Duplication, blunt insertion or
			// deletion. The TSD is the reference bases
			// between the two breakpoints
			if (b.breakpoint_left_sr > 0 && b.breakpoint_right_sr > 0)
				{
					tsd_len = b.breakpoint_left - b.breakpoint_right + 1;
					xfprintf (fp, ";TSDLEN=%li;TSITE=%s", tsd_len,
							tsd_len >= opt->min_tsd ? "DUP" : tsd_len >= 0 ? "BLUNT" : "DEL");

					if (b.level & RETROCOPY_TSITE_MERGED)
						xfprintf (fp, ";TSITEMERGED");

					if (tsd_len > 0 && tsd_len <= VCF_MAX_TSD_LEN)
						{
							ref = vcf_region_lookup (fidx, b.chr,
									b.breakpoint_right, b.breakpoint_left);

							if (ref != NULL)
								xfprintf (fp, ";TSD=%s", ref);
						}
				}

			if (has_tr)
				xfprintf (fp, ";TSITETR=%s:%li", tr.unit, tr.span);

			// Poly-A
			if (b.polya_sr > 0)
				{
					xfprintf (fp, ";POLYA=%d", b.polya_len);

					if (b.polya_lower_bound)
						xfprintf (fp, ";POLYAMIN");

					xfprintf (fp, ";POLYASR=%d;POLYASTRAND=%c",
							b.polya_sr, b.polya_strand[0]);
				}

			// FORMAT
			xfprintf (fp, "\tGT:DP2:GL");

			// Print genotype
			for (cur = list_head (hl); cur != NULL; cur = list_next (cur))
				{
					h = list_data (cur);

					g = hash_lookup (gi, &h->id);

					// The genotypes are the last step of merge-call
					if (g == NULL)
						log_fatal ("Retrocopy " VCF_ID_FMT " has no genotype for "
								"the sample '%s': 'merge-call' did not finish at "
								"this database. Run it again", b.id, h->name);

					// Print diploid chromosomes
					xfprintf (fp,
						"\t%s:%d,%d:%g,%g,%g",
						genotype_likelihood (g->ho_ref_likelihood,
							g->he_likelihood, g->ho_alt_likelihood),
						g->reference_depth,
						g->alternate_depth,
						g->ho_ref_likelihood,
						g->he_likelihood,
						g->ho_alt_likelihood);
				}

			xfprintf (fp, "\n");

			// Reads used to detect this retrocopy
			if (rnames_fp != NULL)
				vcf_print_rnames (rnames_stmt, hl, rnames_fp, b.id);

			// Predicted inserted sequence
			if (ins_fp != NULL && strcmp (b.ins_seq, "?"))
				{
					vcf_print_insertion (ins_fp, &b, pos);
					opt->num_insertions++;
				}

			// Sequences for primer design
			if (primer_fp != NULL)
				opt->num_primers += vcf_print_primer (primer_fp, primer_stmt,
						fidx, &b, filter->str, opt->primer_flank);

			opt->num_records++;

			hash_free (gi);
			gi = NULL;
		}

	db_finalize (retrocopy_stmt);
	db_finalize (genotype_stmt);
	db_finalize (rnames_stmt);

	if (primer_stmt != NULL)
		db_finalize (primer_stmt);

	string_free (filter, 1);
}

void
vcf (sqlite3 *db, const char *output_file, VCFOption *opt)
{
	assert (db != NULL && opt != NULL && opt->fasta_file != NULL
			&& opt->min_tsd >= 1);
	log_trace ("Inside %s", __func__);

	FILE *fp = NULL;
	FILE *rnames_fp = NULL;
	FILE *ins_fp = NULL;
	FILE *primer_fp = NULL;
	List *hl = NULL;
	Hash *fidx = NULL;
	Hash *contig_len = NULL;
	regex_t primary;

	const char *primary_chr = opt->primary_chr != NULL
		? opt->primary_chr
		: VCF_DEFAULT_PRIMARY_CHR;

	if (regcomp (&primary, primary_chr, REG_EXTENDED|REG_NOSUB) != 0)
		log_fatal ("Invalid regular expression for the primary chromosomes: '%s'",
				primary_chr);

	log_info ("Write the VCF '%s'", output_file);
	fp = xfopen (output_file, "w");

	if (opt->rnames_file != NULL)
		{
			log_debug ("Create the read names file '%s'", opt->rnames_file);
			rnames_fp = xfopen (opt->rnames_file, "w");
			xfprintf (rnames_fp, "#retrocopy_id\tsample\tread_name\trole\n");
		}

	if (opt->insertion_file != NULL)
		{
			log_debug ("Create the predicted insertions file '%s'", opt->insertion_file);
			ins_fp = xfopen (opt->insertion_file, "w");
		}

	if (opt->primer_file != NULL)
		{
			log_debug ("Create the primer file '%s'", opt->primer_file);
			primer_fp = xfopen (opt->primer_file, "w");
		}

	fidx = vcf_index_regions (db, opt, &contig_len);
	vcf_check_reference (db, contig_len, opt->fasta_file);

	log_debug ("Get the VCF header line");
	hl = vcf_get_header_line (db);

	log_debug ("Write the VCF header");
	vcf_print_header (hl, contig_len, fp, opt);

	log_debug ("Write the VCF body");
	vcf_print_body (db, hl, fidx, fp, rnames_fp, ins_fp, primer_fp,
			&primary, opt);

	xfclose (fp);

	if (rnames_fp != NULL)
		xfclose (rnames_fp);

	if (ins_fp != NULL)
		xfclose (ins_fp);

	if (primer_fp != NULL)
		xfclose (primer_fp);

	list_free (hl);
	hash_free (fidx);
	hash_free (contig_len);
	regfree (&primary);
}
