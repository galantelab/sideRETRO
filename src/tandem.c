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

#include <string.h>
#include <assert.h>
#include "tandem.h"

/*
 * The run of the unit of 'k' bases starting at 'i': It
 * goes on while each base repeats the one 'k' bases
 * before. An unknown base (N) breaks it. Return the end
 * of the run (one past the last base)
 */
static long
tandem_run_end (const char *seq, long len, long i, int k)
{
	long j = 0;

	for (j = i; j < i + k; j++)
		if (j >= len || seq[j] == 'N')
			return j;

	while (j < len && seq[j] != 'N' && seq[j] == seq[j - k])
		j++;

	return j;
}

/*
 * Find the longest perfect tandem repeat at 'seq' (upper
 * case, 'len' bases) that overlaps the bases from 'from'
 * to 'to' (offsets, inclusive). Between two of the same
 * length, the one of the shortest unit wins: 'AAAAAAAAAA'
 * is a run of 'A', not of 'AA'. Return 1 and fill 'tr' if
 * found, or 0
 */
int
tandem_repeat_find (const char *seq, long len, long from, long to,
		TandemRepeat *tr)
{
	assert (seq != NULL && tr != NULL);

	long i = 0;
	long j = 0;
	long span = 0;
	int k = 0;
	int found = 0;

	memset (tr, 0, sizeof (TandemRepeat));

	for (k = 1; k <= TANDEM_MAX_UNIT; k++)
		{
			i = 0;

			while (i < len)
				{
					j = tandem_run_end (seq, len, i, k);
					span = j - i;

					if (span >= TANDEM_MIN_COPIES * k
							&& span >= TANDEM_MIN_SPAN
							&& i <= to && (j - 1) >= from
							&& span > tr->span)
						{
							tr->start = i;
							tr->span = span;
							tr->unit_len = k;
							memcpy (tr->unit, seq + i, k);
							tr->unit[k] = '\0';
							found = 1;
						}

					/*
					* A run longer than its unit: The runs starting
					* inside it, but at its last unit, end at the
					* same base and are shorter
					*/
					i = span > k ? j - k + 1 : i + 1;
				}
		}

	return found;
}

/*
 * The bases that differ between the 'k' bases at 'a' and
 * at 'b': An unknown base (N) always differs
 */
static int
tandem_mismatches (const char *a, const char *b, int k)
{
	int n = 0;
	int i = 0;

	for (i = 0; i < k; i++)
		if (a[i] != b[i] || a[i] == 'N')
			n++;

	return n;
}

/*
 * The 'k' bases at 'seq + start' (of 'len' bases, upper
 * case) as a unit with a copy beside it: The copy starts
 * 'p' bases before or after, with 'p' from k - 'shift' to
 * k + 'shift' - the copies may overlap or have a gap of a
 * few bases. It may have up to 'mismatches' different
 * bases. Among the copies found, the one with the fewest
 * mismatches wins, then the nearest period to 'k'. The
 * repeat starts at the first copy, its unit is the 'p'
 * bases from there and it spans both copies. Return 1 and
 * fill 'tr' if found, or 0
 */
int
tandem_unit_copy (const char *seq, long len, long start, int k,
		int shift, int mismatches, TandemRepeat *tr)
{
	assert (seq != NULL && tr != NULL);
	assert (k > 0 && shift >= 0 && k + shift <= TANDEM_MAX_COPY_UNIT);
	assert (start >= 0 && start + k <= len);

	long copy = 0;
	long first = 0;
	int best = mismatches + 1;
	int found = 0;
	int n = 0;
	int d = 0;
	int p = 0;
	int side = 0;

	memset (tr, 0, sizeof (TandemRepeat));

	for (d = 0; d <= shift; d++)
		for (p = k - d; p <= k + d; p += d > 0 ? 2 * d : 1)
			for (side = -1; side <= 1; side += 2)
				{
					if (p <= 0)
						continue;

					copy = start + side * p;
					if (copy < 0 || copy + k > len)
						continue;

					n = tandem_mismatches (seq + start, seq + copy, k);
					if (n >= best)
						continue;

					best = n;
					first = side < 0 ? copy : start;

					tr->start = first;
					tr->span = p + k;
					tr->unit_len = p;
					memcpy (tr->unit, seq + first, p);
					tr->unit[p] = '\0';
					found = 1;
				}

	return found;
}
