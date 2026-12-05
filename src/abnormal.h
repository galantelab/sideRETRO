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

#ifndef ABNORMAL_H
#define ABNORMAL_H

#include <htslib/sam.h>
#include "db.h"
#include "chr.h"
#include "exon.h"

enum _AbnormalType
{
	ABNORMAL_NONE          = 0,
	ABNORMAL_DISTANCE      = 1,
	ABNORMAL_CHROMOSOME    = 2,
	ABNORMAL_SUPPLEMENTARY = 4,
	ABNORMAL_EXONIC        = 8
};

typedef enum _AbnormalType AbnormalType;

/*
 * Counts returned by 'abnormal_filter' for each file
 */
struct _AbnormalStat
{
	long           alignments;
	long           abnormal;
	long           exonic;
	long           stored;
	int            sorted;
};

typedef struct _AbnormalStat AbnormalStat;

struct _AbnormalArg
{
	int            tid;
	int            inc_step;
	const char    *sam_file;
	ExonTree      *exon_tree;
	ChrStd        *cs;
	sqlite3_stmt  *alignment_stmt;
	int            phred_quality;
	int            queryname_sorted;
	int            max_distance;
	double         max_base_freq;
	int            either;
	double         exon_frac;
	double         alignment_frac;
	int            hts_threads;
	AbnormalStat  *stat;
	const char    *cram_reference;
};

typedef struct _AbnormalArg AbnormalArg;

void abnormal_filter (AbnormalArg *arg);

/*
 * Quality control of an alignment to be taken as abnormal:
 * Paired-end, mapped with its mate mapped, not a duplication,
 * with the mapping quality and without a base overly frequent.
 * The same test for every step looking for abnormal reads
 */
#define ABNORMAL_DEFAULT_MAX_BASE_FREQ 0.75

int abnormal_quality_control (const bam1_t *align, int phred_quality,
		double max_base_freq);

#endif /* abnormal.h */
