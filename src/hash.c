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
#include "wrapper.h"
#include "hash.h"

/*
 * Extendible hashing: The directory has 2^global_depth
 * slots, indexed by the low bits of the hash. A bucket of
 * local depth d owns every slot whose low d bits are its
 * pattern, so it appears 2^(global_depth - d) times. Its
 * canonical slot is the lowest one - the pattern itself,
 * the only slot below 2^d -, and walking the canonical
 * slots visits each bucket once
 */
#define GLOBAL_DEPTH     3
#define MAX_GLOBAL_DEPTH 24
#define BUCKET_SIZE      20
#define MERGE_SIZE       (BUCKET_SIZE / 2)

#define BIT(n) ((size_t) 1 << (n))

struct _Record
{
	void     *key;
	void     *value;
	uint32_t  hash;
};

typedef struct _Record Record;

struct _Bucket
{
	uint32_t  depth;
	uint32_t  size;
	uint32_t  capacity;
	Record    records[];
};

typedef struct _Bucket Bucket;

struct _Hash
{
	size_t          version;
	size_t          size;

	HashFunc        hash_fun;
	EqualFun        match_fun;
	DestroyNotify   destroy_key_fun;
	DestroyNotify   destroy_value_fun;

	// 2^global_depth slots
	size_t          global_depth;
	size_t          buckets;

	// Buckets whose depth is the global depth
	size_t          full_depth;

	Bucket        **directory;
};

struct _RealIter
{
	size_t  version;
	size_t  bucket;
	size_t  record;
	Hash   *hash;
};

typedef struct _RealIter RealIter;

/*
 * MurmurHash3 finalizer: Every bit of the input changes
 * every bit of the output
 */
static inline uint32_t
fmix32 (uint32_t h)
{
	h ^= h >> 16;
	h *= 0x85ebca6b;
	h ^= h >> 13;
	h *= 0xc2b2ae35;
	h ^= h >> 16;
	return h;
}

uint32_t
str_hash (const void *key)
{
	/*
	* copyright (c) 2014 joseph werle <joseph.werle@gmail.com>
	*/
	const uint8_t *data = (const uint8_t *) key;
	const uint8_t *tail = NULL;
	const uint32_t c1 = 0xcc9e2d51;
	const uint32_t c2 = 0x1b873593;
	size_t len = strlen ((const char *) key);
	size_t nblocks = len / 4;
	uint32_t h = 0;
	uint32_t k = 0;
	size_t i = 0;

	// Each 4 bytes block, copied to avoid unaligned reads
	for (; i < nblocks; i++)
		{
			memcpy (&k, data + i * 4, sizeof (k));
			k *= c1;
			k = (k << 15) | (k >> 17);
			k *= c2;
			h ^= k;
			h = (h << 13) | (h >> 19);
			h = h * 5 + 0xe6546b64;
		}

	// The remainder
	tail = data + nblocks * 4;
	k = 0;

	switch (len & 3)
		{
		case 3: k ^= (uint32_t) tail[2] << 16; /* fall through */
		case 2: k ^= (uint32_t) tail[1] << 8;  /* fall through */
		case 1:
			k ^= tail[0];
			k *= c1;
			k = (k << 15) | (k >> 17);
			k *= c2;
			h ^= k;
		}

	h ^= (uint32_t) len;
	return fmix32 (h);
}

int
str_equal (const void *key1, const void *key2)
{
	return !strcmp ((const char *) key1, (const char *) key2);
}

uint32_t
int_hash (const void *key)
{
	return (uint32_t) * (const int *) key;
}

int
int_equal (const void *key1, const void *key2)
{
	return * ((const int *) key1) == * ((const int *) key2);
}

uint32_t
direct_hash (const void *key)
{
	// Fold the high half of a 64-bit pointer
	uint64_t p = (uint64_t) (uintptr_t) key;
	return (uint32_t) (p ^ (p >> 32));
}

int
direct_equal (const void *key1, const void *key2)
{
	return key1 == key2;
}

static inline void
hash_record_destroy (Hash *hash, Record *record)
{
	if (hash->destroy_key_fun != NULL)
		hash->destroy_key_fun (record->key);
	if (hash->destroy_value_fun != NULL)
		hash->destroy_value_fun (record->value);
}

static Bucket *
hash_bucket_new (uint32_t depth, uint32_t capacity)
{
	Bucket *bucket = NULL;

	// The records come in the same allocation
	bucket = xcalloc (1, sizeof (Bucket) + capacity * sizeof (Record));
	bucket->depth = depth;
	bucket->capacity = capacity;

	return bucket;
}

static void
hash_bucket_free (Hash *hash, Bucket *bucket)
{
	uint32_t i = 0;

	for (; i < bucket->size; i++)
		hash_record_destroy (hash, &bucket->records[i]);

	xfree (bucket);
}

static inline int
hash_is_canonical (size_t slot, const Bucket *bucket)
{
	return slot < BIT (bucket->depth);
}

// Point every slot of the pattern at 'bucket'
static inline void
hash_directory_set (Hash *hash, uint32_t pattern, uint32_t depth,
		Bucket *bucket)
{
	size_t step = BIT (depth);
	size_t i = pattern & (step - 1);

	for (; i < hash->buckets; i += step)
		hash->directory[i] = bucket;
}

Hash *
hash_new_full (HashFunc hash_fun, EqualFun match_fun,
		DestroyNotify destroy_key_fun, DestroyNotify destroy_value_fun)
{
	assert (hash_fun != NULL && match_fun != NULL);

	Hash *hash = NULL;
	size_t buckets = BIT (GLOBAL_DEPTH);
	size_t i = 0;

	hash = xcalloc (1, sizeof (Hash));
	hash->directory = xcalloc (buckets, sizeof (Bucket *));

	for (; i < buckets; i++)
		hash->directory[i] = hash_bucket_new (GLOBAL_DEPTH, BUCKET_SIZE + 1);

	hash->buckets = buckets;
	hash->global_depth = GLOBAL_DEPTH;
	hash->full_depth = buckets;

	hash->hash_fun = hash_fun;
	hash->match_fun = match_fun;
	hash->destroy_key_fun = destroy_key_fun;
	hash->destroy_value_fun = destroy_value_fun;

	return hash;
}

Hash *
hash_new (DestroyNotify destroy_key_fun, DestroyNotify destroy_value_fun)
{
	return hash_new_full (str_hash, str_equal,
			destroy_key_fun, destroy_value_fun);
}

size_t
hash_size (Hash *hash)
{
	return hash->size;
}

void
hash_free (Hash *hash)
{
	if (hash == NULL)
		return;

	size_t i = hash->buckets;

	/*
	* From the last slot: A bucket is freed at its canonical
	* slot, the lowest one, after all its other slots
	*/
	while (i-- > 0)
		if (hash_is_canonical (i, hash->directory[i]))
			hash_bucket_free (hash, hash->directory[i]);

	xfree (hash->directory);
	xfree (hash);
}

/*
 * The directory takes the low bits of the hash, so they
 * must be well mixed: int_hash is the identity, and the
 * pointers of direct_hash have their low bits zero
 */
static inline uint32_t
hash_probing_func (Hash *hash, const void *key)
{
	return fmix32 (hash->hash_fun (key));
}

static inline Bucket *
hash_get_bucket (Hash *hash, const void *key, uint32_t *hash_key)
{
	*hash_key = hash_probing_func (hash, key);
	return hash->directory[*hash_key & (hash->buckets - 1)];
}

static inline Record *
hash_fetch_bucket_record (Hash *hash, Bucket *bucket,
		const void *key, uint32_t hash_key)
{
	Record *records = bucket->records;
	uint32_t i = 0;

	for (; i < bucket->size; i++)
		if (records[i].hash == hash_key
				&& hash->match_fun (records[i].key, key))
			return &records[i];

	return NULL;
}

static void
hash_double_directory (Hash *hash)
{
	size_t old = hash->buckets;

	hash->buckets *= 2;
	hash->directory = xrealloc (hash->directory,
			sizeof (Bucket *) * hash->buckets);
	memcpy (hash->directory + old, hash->directory,
			sizeof (Bucket *) * old);

	hash->global_depth++;
	hash->full_depth = 0;
}

/*
 * A split needs a bit above the local depth to tell the
 * records apart: Records with the same hash can never be
 * split, and the directory cannot grow past
 * MAX_GLOBAL_DEPTH. Then the bucket grows instead
 */
static int
hash_bucket_can_split (Hash *hash, const Bucket *bucket)
{
	uint32_t i = 1;

	if (bucket->depth >= MAX_GLOBAL_DEPTH)
		return 0; // LCOV_EXCL_LINE: 2^24 slots, too big for a test

	for (; i < bucket->size; i++)
		if (bucket->records[i].hash != bucket->records[0].hash)
			return 1;

	return 0;
}

static void
hash_maybe_split (Hash *hash, Bucket *bucket)
{
	Bucket *b0 = NULL;
	Bucket *b1 = NULL;
	Bucket *dst = NULL;
	uint32_t pattern = 0;
	uint32_t depth = 0;
	uint32_t bit = 0;
	uint32_t n0 = 0;
	uint32_t n1 = 0;
	uint32_t i = 0;

	if (bucket->size <= BUCKET_SIZE || !hash_bucket_can_split (hash, bucket))
		return;

	// The low bits of any record give the pattern
	pattern = bucket->records[0].hash;
	depth = bucket->depth;
	bit = (uint32_t) 1 << depth;

	if (depth == hash->global_depth)
		hash_double_directory (hash);

	for (i = 0; i < bucket->size; i++)
		n1 += (bucket->records[i].hash & bit) != 0;

	n0 = bucket->size - n1;

	// A grown bucket may give more than BUCKET_SIZE records
	// to one side
	b0 = hash_bucket_new (depth + 1,
			n0 > BUCKET_SIZE ? n0 + 1 : BUCKET_SIZE + 1);
	b1 = hash_bucket_new (depth + 1,
			n1 > BUCKET_SIZE ? n1 + 1 : BUCKET_SIZE + 1);

	for (i = 0; i < bucket->size; i++)
		{
			dst = bucket->records[i].hash & bit ? b1 : b0;
			dst->records[dst->size++] = bucket->records[i];
		}

	hash_directory_set (hash, pattern & (bit - 1), depth + 1, b0);
	hash_directory_set (hash, (pattern & (bit - 1)) | bit, depth + 1, b1);

	if (depth + 1 == hash->global_depth)
		hash->full_depth += 2;

	// The records were moved, not destroyed
	xfree (bucket);

	hash_maybe_split (hash, b0);
	hash_maybe_split (hash, b1);
}

int
hash_insert (Hash *hash, const void *key, const void *value)
{
	assert (hash != NULL && key != NULL);

	Bucket *bucket = NULL;
	Record *record = NULL;
	uint32_t hash_key = 0;

	bucket = hash_get_bucket (hash, key, &hash_key);
	record = hash_fetch_bucket_record (hash, bucket, key, hash_key);

	// Replace, but keep what is given back again
	if (record != NULL)
		{
			if (hash->destroy_key_fun != NULL && record->key != key)
				hash->destroy_key_fun (record->key);
			if (hash->destroy_value_fun != NULL && record->value != value)
				hash->destroy_value_fun (record->value);

			record->key = (void *) key;
			record->value = (void *) value;
			return 0;
		}

	// Only a bucket that cannot be split is full
	if (bucket->size == bucket->capacity)
		{
			bucket = xrealloc (bucket, sizeof (Bucket)
					+ 2 * (size_t) bucket->capacity * sizeof (Record));
			bucket->capacity *= 2;
			hash_directory_set (hash, hash_key, bucket->depth, bucket);
		}

	record = &bucket->records[bucket->size++];
	record->key = (void *) key;
	record->value = (void *) value;
	record->hash = hash_key;

	hash_maybe_split (hash, bucket);

	hash->size++;
	hash->version++;
	return 1;
}

void *
hash_lookup (Hash *hash, const void *key)
{
	assert (hash != NULL && key != NULL);

	Bucket *bucket = NULL;
	Record *record = NULL;
	uint32_t hash_key = 0;

	bucket = hash_get_bucket (hash, key, &hash_key);
	record = hash_fetch_bucket_record (hash, bucket, key, hash_key);

	return record != NULL ? record->value : NULL;
}

int
hash_contains (Hash *hash, const void *key)
{
	assert (hash != NULL && key != NULL);

	Bucket *bucket = NULL;
	uint32_t hash_key = 0;

	// A key may have a NULL value
	bucket = hash_get_bucket (hash, key, &hash_key);
	return hash_fetch_bucket_record (hash, bucket, key, hash_key) != NULL;
}

// Halve the directory while no bucket needs its top bit
static void
hash_maybe_shrink_directory (Hash *hash)
{
	size_t i = 0;

	while (hash->full_depth == 0 && hash->global_depth > GLOBAL_DEPTH)
		{
			hash->buckets /= 2;
			hash->global_depth--;
			hash->directory = xrealloc (hash->directory,
					sizeof (Bucket *) * hash->buckets);

			for (i = 0; i < hash->buckets; i++)
				if (hash_is_canonical (i, hash->directory[i])
						&& hash->directory[i]->depth == hash->global_depth)
					hash->full_depth++;
		}
}

// Merge the bucket with its buddy while both are small
static void
hash_maybe_merge (Hash *hash, Bucket *bucket, uint32_t hash_key)
{
	Bucket *buddy = NULL;
	uint32_t depth = 0;
	uint32_t half = 0;
	uint32_t pattern = 0;

	while (bucket->depth > GLOBAL_DEPTH)
		{
			depth = bucket->depth;
			half = (uint32_t) 1 << (depth - 1);
			pattern = hash_key & (half - 1);
			buddy = hash->directory[(hash_key & (2 * half - 1)) ^ half];

			if (buddy->depth != depth
					|| bucket->size + buddy->size > MERGE_SIZE)
				break;

			// MERGE_SIZE is below the capacity of any bucket
			memcpy (bucket->records + bucket->size, buddy->records,
					buddy->size * sizeof (Record));
			bucket->size += buddy->size;
			bucket->depth = depth - 1;

			hash_directory_set (hash, pattern, depth - 1, bucket);

			if (depth == hash->global_depth)
				hash->full_depth -= 2;

			xfree (buddy);
		}

	hash_maybe_shrink_directory (hash);
}

int
hash_remove (Hash *hash, const void *key)
{
	assert (hash != NULL && key != NULL);

	Bucket *bucket = NULL;
	Record *record = NULL;
	uint32_t hash_key = 0;

	bucket = hash_get_bucket (hash, key, &hash_key);
	record = hash_fetch_bucket_record (hash, bucket, key, hash_key);

	if (record == NULL)
		return 0;

	hash_record_destroy (hash, record);

	// The order does not matter: The last record fills the hole
	*record = bucket->records[--bucket->size];

	hash_maybe_merge (hash, bucket, hash_key);

	hash->size--;
	hash->version++;
	return 1;
}

void
hash_foreach (Hash *hash, HFunc func, void *user_data)
{
	assert (hash != NULL && func != NULL);

	Bucket *bucket = NULL;
	size_t i = 0;
	uint32_t j = 0;

	for (; i < hash->buckets; i++)
		{
			bucket = hash->directory[i];

			if (!hash_is_canonical (i, bucket))
				continue;

			for (j = 0; j < bucket->size; j++)
				func (bucket->records[j].key, bucket->records[j].value,
						user_data);
		}
}

void
hash_iter_init (HashIter *iter, Hash *hash)
{
	assert (iter != NULL && hash != NULL);
	assert (sizeof (RealIter) <= sizeof (HashIter));

	RealIter *ri = (RealIter *) iter;

	ri->bucket = 0;
	ri->record = 0;
	ri->version = hash->version;
	ri->hash = hash;
}

int
hash_iter_next (HashIter *iter, void **key, void **value)
{
	assert (iter != NULL);

	RealIter *ri = (RealIter *) iter;
	assert (ri->version == ri->hash->version);

	Hash *hash = NULL;
	Bucket *bucket = NULL;
	size_t i = 0;
	size_t j = 0;

	hash = ri->hash;

	i = ri->bucket;
	j = ri->record;

	for (; i < hash->buckets; i++, j = 0)
		{
			bucket = hash->directory[i];

			if (!hash_is_canonical (i, bucket) || j >= bucket->size)
				continue;

			if (key != NULL)
				*key = bucket->records[j].key;

			if (value != NULL)
				*value = bucket->records[j].value;

			ri->bucket = i;
			ri->record = j + 1;
			return 1;
		}

	ri->bucket = i;
	ri->record = 0;
	return 0;
}

List *
hash_get_keys_as_list (Hash *hash)
{
	assert (hash != NULL);

	HashIter iter;
	List *keys = NULL;
	void *key = NULL;

	keys = list_new (NULL);
	hash_iter_init (&iter, hash);

	while (hash_iter_next (&iter, &key, NULL))
		list_append (keys, key);

	return keys;
}

List *
hash_get_values_as_list (Hash *hash)
{
	assert (hash != NULL);

	HashIter iter;
	List *values = NULL;
	void *value = NULL;

	values = list_new (NULL);
	hash_iter_init (&iter, hash);

	while (hash_iter_next (&iter, NULL, &value))
		list_append (values, value);

	return values;
}

Array *
hash_get_keys_as_array (Hash *hash)
{
	assert (hash != NULL);

	HashIter iter;
	Array *keys = NULL;
	void *key = NULL;

	keys = array_new (NULL);
	hash_iter_init (&iter, hash);

	while (hash_iter_next (&iter, &key, NULL))
		array_add (keys, key);

	return keys;
}

Array *
hash_get_values_as_array (Hash *hash)
{
	assert (hash != NULL);

	HashIter iter;
	Array *values = NULL;
	void *value = NULL;

	values = array_new (NULL);
	hash_iter_init (&iter, hash);

	while (hash_iter_next (&iter, NULL, &value))
		array_add (values, value);

	return values;
}
