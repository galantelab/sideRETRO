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

#include <assert.h>
#include <limits.h>
#include "wrapper.h"
#include "ibitree.h"
#include "log.h"

#define ibitree_left(node)  ((IBiTreeNode *)bitree_data (bitree_left ((node))))
#define ibitree_right(node) ((IBiTreeNode *)bitree_data (bitree_right ((node))))
#define ibitree_data(node)  ((IBiTreeNode *)bitree_data (node))

#define _MAX(a,b) ((a) > (b) ? (a) : (b))
#define _MIN(a,b) ((a) > (b) ? (b) : (a))

// A negative fraction: Any overlap, at least one base
#define DEFAULT_NODE_OVERLAP_FRAC      0.0
#define DEFAULT_INTERVAL_OVERLAP_FRAC  0.0

/*
 * A decimal fraction is not exact as double: 0.07 * 100 is
 * 7.000000000000001, and 7% of 100 bases would need 8
 * bases without a slack
 */
#define FRAC_EPSILON 1e-6

enum _IBiTreePos
{
	ROOT = 0,
	LEFT,
	RIGHT
};

typedef enum _IBiTreePos IBiTreePos;

static void
ibitree_rem_node (IBiTree *tree, BiTreeNode *node, IBiTreePos pos)
{
	if (tree == NULL || tree->size == 0)
		return;

	BiTreeNode **position = node == NULL
		? &bitree_root (tree)
		: pos == LEFT
			? &bitree_left (node)
			: &bitree_right (node);

	if (*position != NULL)
		{
			ibitree_rem_node (tree, *position, LEFT);
			ibitree_rem_node (tree, *position, RIGHT);

			if (tree->destroy_fun != NULL)
				tree->destroy_fun (ibitree_data (*position)->data);

			xfree (ibitree_data (*position));
			xfree (*position);
			tree->size--;
		}
}

void
ibitree_free (IBiTree *tree)
{
	ibitree_rem_node (tree, NULL, ROOT);
	xfree (tree);
}

IBiTree *
ibitree_new (DestroyNotify destroy_fun)
{
	BiTree *tree = bitree_new (destroy_fun);
	return tree;
}

static inline IBiTreeNode *
ibitree_node_new (long low, long high, const void *data)
{
	IBiTreeNode *idata = xcalloc (1, sizeof (IBiTreeNode));

	idata->data = (void *) data;
	idata->low = low;
	idata->high = high;
	idata->max = high;
	idata->height = 1;

	return idata;
}

static inline int
height (const BiTreeNode *node)
{
	return bitree_is_eob (node)
		? 0
		: ibitree_data (node)->height;
}

static inline int
balance_factor (const BiTreeNode *node)
{
	if (node == NULL)
		return 0; // LCOV_EXCL_LINE: static: never NULL
	return height (bitree_left (node)) - height (bitree_right (node));
}

static inline long
max_high (const BiTreeNode *node)
{
	return bitree_is_eob (node)
		? LONG_MIN
		: ibitree_data (node)->max;
}

static void
left_rotate (BiTreeNode **node)
{
	BiTreeNode *right = bitree_right (*node);

	// Perform rotation
	bitree_right (*node) = bitree_left (right);
	bitree_left (right) = *node;

	//  Update heights
	ibitree_data (*node)->height = 1 + _MAX (height (bitree_left (*node)),
			height (bitree_right (*node)));
	ibitree_data (right)->height = 1 + _MAX (height (bitree_left (right)),
			height (bitree_right (right)));

	// Update max
	ibitree_data (right)->max = ibitree_data (*node)->max;
	ibitree_data (*node)->max = _MAX (ibitree_data (*node)->high,
			_MAX (max_high (bitree_left (*node)), max_high (bitree_right (*node))));

	// Update root
	*node = right;
}

static void
right_rotate (BiTreeNode **node)
{
	BiTreeNode *left = bitree_left (*node);

	// Perform rotation
	bitree_left (*node) = bitree_right (left);
	bitree_right (left) = *node;

	//  Update heights
	ibitree_data (*node)->height = 1 + _MAX (height (bitree_left (*node)),
			height (bitree_right (*node)));
	ibitree_data (left)->height = 1 + _MAX (height (bitree_left (left)),
			height (bitree_right (left)));

	// Update max
	ibitree_data (left)->max = ibitree_data (*node)->max;
	ibitree_data (*node)->max = _MAX (ibitree_data (*node)->high,
			_MAX (max_high (bitree_left (*node)), max_high (bitree_right (*node))));

	// Update root
	*node = left;
}

static void
insert (IBiTree *tree, BiTreeNode **node, IBiTreeNode *idata)
{
	// Handle insertion into an empty tree
	if (bitree_is_eob (*node))
		{
			bitree_ins_left (tree, *node, idata);
			return;
		}

	// Handle insertion into a tree that is not empty
	if (idata->low < ibitree_data (*node)->low)
		{
			if (bitree_is_eob (bitree_left (*node)))
				bitree_ins_left (tree, *node, idata);
			else
				insert (tree, &bitree_left (*node), idata);
		}
	else
		{
			if (bitree_is_eob (bitree_right (*node)))
				bitree_ins_right (tree, *node, idata);
			else
				insert (tree, &bitree_right (*node), idata);
		}

	//  Update max of this ancestor node
	if (ibitree_data (*node)->max < idata->high)
		ibitree_data (*node)->max = idata->high;

	//  Update height of this ancestor node
	ibitree_data (*node)->height = 1 + _MAX (height (bitree_left (*node)),
			height (bitree_right (*node)));

	/*
	* Get the balance factor of this ancestor
	* node to check whether this node became
	* unbalance
	*/
	int balance = balance_factor (*node);

	if ((balance > 1) && (idata->low < ibitree_left (*node)->low))
		{
			// Left left case
			right_rotate (node);
		}
	else if ((balance < -1) && (idata->low >= ibitree_right (*node)->low))
		{
			// right right case
			left_rotate (node);
		}
	else if ((balance > 1) && (idata->low >= ibitree_left (*node)->low))
		{
			// Left right case
			left_rotate (&bitree_left (*node));
			right_rotate (node);
		}
	else if ((balance < -1) && (idata->low < ibitree_right (*node)->low))
		{
			// Right left case
			right_rotate (&bitree_right (*node));
			left_rotate (node);
		}
}

void
ibitree_insert (IBiTree *tree, long low, long high, const void *data)
{
	assert (tree != NULL && (high >= low));
	IBiTreeNode *idata = ibitree_node_new (low, high, data);
	insert (tree, &bitree_root (tree), idata);
}

/*
 * The overlap covers at least the fraction 'frac' of an
 * interval of 'len' bases
 */
static inline int
covers (long overlap_len, long len, double frac)
{
	return (double) overlap_len >= frac * (double) len
		- FRAC_EPSILON * (double) len;
}

static int
do_overlap (BiTreeNode *node, long low, long high,
		double node_overlap_frac, double interval_overlap_frac,
		int either, IBiTreeLookupData *ldata)
{
	IBiTreeNode *n = ibitree_data (node);
	long overlap_len = 0;
	long node_len = 0;
	long interval_len = 0;
	int node_ok = 0;
	int interval_ok = 0;

	// The intervals are closed: [low, high]
	overlap_len = _MIN (n->high, high) - _MAX (n->low, low) + 1;

	if (overlap_len <= 0)
		return 0;

	node_len = n->high - n->low + 1;
	interval_len = high - low + 1;

	/*
	* Test if the overlap covers at least those fractions
	* of the node and of the interval
	*/
	node_ok = covers (overlap_len, node_len, node_overlap_frac);
	interval_ok = covers (overlap_len, interval_len, interval_overlap_frac);

	if (either ? !(node_ok || interval_ok) : !(node_ok && interval_ok))
		return 0;

	*ldata = (IBiTreeLookupData) {
		.node_low      = n->low,
		.node_high     = n->high,
		.interval_low  = low,
		.interval_high = high,
		.overlap_pos   = _MAX (n->low, low),
		.overlap_len   = overlap_len,
		.data          = n->data
	};

	return 1;
}

static void
lookup (BiTreeNode *node, long low, long high, double node_overlap_frac,
		double interval_overlap_frac, int either, IBiTreeLookupFunc func,
		void *user_data, int *acm)
{
	/*
	* No interval of this subtree ends at or after 'low':
	* None of them can overlap the given interval
	*/
	if (bitree_is_eob (node) || ibitree_data (node)->max < low)
		return;

	// The interval may overlap the left subtree
	lookup (bitree_left (node), low, high, node_overlap_frac,
			interval_overlap_frac, either, func, user_data, acm);

	/*
	* The nodes are sorted by their low: If the node begins
	* after the given interval, neither the node nor its right
	* subtree can overlap it
	*/
	if (ibitree_data (node)->low > high)
		return;

	// Alloc the overlap struct
	IBiTreeLookupData ldata = {};

	// If given interval overlaps with node
	if (do_overlap (node, low, high, node_overlap_frac,
				interval_overlap_frac, either, &ldata))
		{
			func (&ldata, user_data);
			(*acm)++;
		}

	// The interval may still overlap the right subtree
	lookup (bitree_right (node), low, high, node_overlap_frac,
			interval_overlap_frac, either, func, user_data, acm);
}

int
ibitree_lookup (IBiTree *tree, long low, long high, double node_overlap_frac,
		double interval_overlap_frac, int either, IBiTreeLookupFunc func, void *user_data)
{
	assert (tree != NULL && high >= low && func != NULL);

	if (node_overlap_frac < 0)
		node_overlap_frac = DEFAULT_NODE_OVERLAP_FRAC;

	if (interval_overlap_frac < 0)
		interval_overlap_frac = DEFAULT_INTERVAL_OVERLAP_FRAC;

	int acm = 0;

	lookup (bitree_root (tree), low, high, node_overlap_frac,
			interval_overlap_frac, either, func, user_data, &acm);

	return acm;
}
