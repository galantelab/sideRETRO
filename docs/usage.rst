.. _chap_usage:

***************
Using sideRETRO
***************

General Syntax
==============

**sideRETRO** compiles to an executable called ``sider``, with three commands
run one after the other:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Command
     - What it does
   * - ``process-sample`` (``ps``)
     - Reads the **SAM/BAM/CRAM** files and stores their abnormal alignments
       at a SQLite3 database
   * - ``merge-call`` (``mc``)
     - Merges the databases, clusters the abnormal alignments, annotates the
       retrocopy insertions and genotypes them at each sample
   * - ``make-vcf`` (``vcf``)
     - Writes the retrocopies to a **VCF** and to its companion files: The
       supporting reads, the predicted sequences and the sequences for primer
       design

Called without any argument, ``sider`` shows its usage, and so does each
command. ``sider -V`` shows the installed version, how it was built and the
libraries it runs with - worth pasting into a bug report::

  $ sider -V
  sideRETRO 1.15.0
  Built with gcc 16.2.1 (ld.bfd), buildtype release, x86_64-linux
  htslib 1.25 (static, wrap)
         libcurl=yes S3=yes GCS=yes libdeflate=yes lzma=yes bzip2=yes plugins=no htscodecs=1.6.7
  SQLite 3.54.1 (static, wrap)
  zlib   1.3.2 (shared: /usr/lib/libz.so.1)
  glibc  2.44 (shared: /usr/lib/libc.so.6)

The first line is the version alone. Each library is **static** - linked into
``sider``, from its meson wrap (``wrap``) or from the system - or **shared**,
with the file loaded at run time. A shared library may not be the one ``sider``
was built with; then its line tells both versions, as::

  htslib 1.22 (shared: /usr/lib/libhts.so.3; built with 1.25, older at run time)

An older library at run time may lack what ``sider`` needs. The line under
htslib tells its features: Without ``libcurl=yes`` (and ``S3=yes``,
``GCS=yes``), ``sider`` cannot read the :ref:`remote alignment files
<remote>`.

The full help is also at the `readthedocs page <https://sideretro.readthedocs.io>`_
and at ``sider --help`` or ``sider <command> --help``. See :ref:`A Practical
Workflow <pract_wf>` and :ref:`Running with Docker <run_dck>` for complete
examples.

.. _common_options:

Common options
--------------

The three commands share these options:

.. list-table::
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-h``, ``--help``
     - Show the help options
     -
   * - ``-q``, ``--quiet``, ``--silent``
     - Print only the errors - or nothing at the terminal, when a log file
       is given
     -
   * - ``-d``, ``--debug``
     - Increase the verbosity to the debug level
     -
   * - ``-l``, ``--log-file``
     - Print the log messages to a file as well
     -
   * - ``-o``, ``--output-dir``
     - Output directory, created if it does not exist
     - ``.``
   * - ``-p``, ``--prefix``
     - Prefix of the output files
     - ``out``

Each command ends with a **summary** of what it did - at the terminal and at the
log file (``-l``), unless ``-q`` is passed - and the command to run next. For
example, ``merge-call`` reports how many retrocopies were found and how many of
them have each hallmark::

  ======================== merge-call summary ========================

   Input
     Databases                1
     Samples                  1
     Abnormal alignments      98
     Clusters                 1 (after all filters)

   Retrocopies
     Total                    1
     Single parental gene     1 (100.0%)
     Precise                  1 (100.0%)
     Both breakpoints         1 (100.0%)
     Target site duplication  1 (100.0%)
     Poly-A tail              1 (100.0%)
     Exon-exon junctions      1 (100.0%)
     Predicted sequence       1 (100.0%)

   Retrocopies by sample (with alternate reads)
     sim                      1

   Output
     Database                 out/merged.db
     Next step                sider make-vcf -r ref.fa out/merged.db

     Elapsed time             1s
  ====================================================================

``process-sample`` reports the exons indexed and, for each alignment file, the
alignments read, the abnormal ones and how many of them overlap exons; and
``make-vcf`` reports the records written, how many of them ``PASS``, and the
output files.


Command ``process-sample``
==========================

``process-sample`` (``ps``) is the first step: It reads one or more alignment
files and keeps, at a SQLite3 database, the **abnormal** fragments with an
alignment at an **exon** of the annotation - the evidence that the next steps
work on. See the :ref:`methodology <chap_methodology>` for what makes a fragment
abnormal.

Its arguments are the alignment files, in SAM/BAM/CRAM format - local files or
URLs (see :ref:`Remote alignment files <remote>`). Besides the
:ref:`common options <common_options>`:

.. list-table:: Mandatory options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-a``, ``--annotation-file``
     - Exons of the protein coding genes, in GTF/GFF3 or BED6 format. See
       :ref:`Annotation formats <annotation>`
     -
   * - ``-i``, ``--input-file``
     - File with a newline separated list of alignment files. Not needed if
       the files are passed as arguments; if both are given, their union is
       used
     -

.. list-table:: Annotation options (GTF/GFF3 only)
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-T``, ``--gff-feature``
     - The feature (3rd column) of the exons
     - ``exon``
   * - ``-A``, ``--gff-attribute``
     - An attribute (9th column) to filter in, as ``key=value``.
       Alternatives separated by ``|`` must match any (OR); when passed
       multiple times, all of them must match (AND). Values match exactly
     - ``transcript_type=protein_coding``
   * - ``-N``, ``--gff-gene-name``
     - The attribute with the gene name. If missing, ``gene_id`` is used
     - ``gene_name``
   * - ``-E``, ``--gff-exon-id``
     - The attribute with the exon id. If missing, the exon is named
       ``chr:start_end``
     - ``exon_id``

.. list-table:: CRAM options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-R``, ``--cram-reference``
     - FASTA file of the reference genome of the CRAM files, with its index
       (``.fai``) - plain or compressed by bgzip (and ``.gzi``), local or
       remote. SAM and BAM files do not need it. See
       :ref:`Dealing with CRAM format <cram>`
     - none

.. list-table:: Read quality options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-Q``, ``--phred-quality``
     - Minimum mapping quality (MAPQ) of the reads. A failing alignment drops
       its fragment, but a supplementary alignment below it is only left out
     - 20
   * - ``-M``, ``--max-base-freq``
     - Maximum frequency of a single base in a read: Above it, a read is of
       low complexity, such as poly-A
     - 0.75
   * - ``-D``, ``--deduplicate``
     - Remove the duplicated fragments: Reads and mates sharing the same 5'
       positions
     -

.. list-table:: Processing options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-s``, ``--sorted``
     - Assume the reads are grouped by read name, even without the header tag
       ``SO:queryname``. Grouped files are read once, the others twice
     -
   * - ``-t``, ``--threads``
     - Number of threads. Each file uses one, and the spare ones decompress
       BAM/CRAM
     - 1
   * - ``-m``, ``--max-distance``
     - Maximum distance between the reads of a pair. Farther pairs are
       abnormal
     - 10000
   * - ``-F``, ``--alignment-frac``
     - Minimum overlap between an alignment and an exon, as a fraction of the
       **alignment**
     - 0.5
   * - ``-f``, ``--exon-frac``
     - Minimum overlap between an alignment and an exon, as a fraction of the
       **exon**. Beware: An exon longer than the read length divided by it
       loses all its reads, as the last exons with long 3' UTRs. A warning is
       given when it is set; prefer ``-F``
     - 1 base
   * - ``-e``, ``--either``
     - Either ``-f`` or ``-F`` must be satisfied. Without it, both must be
     -
   * - ``-r``, ``--reciprocal``
     - The overlap must be reciprocal: ``-F`` takes the value of ``-f``
     -
   * - ``-c``, ``--cache-size``
     - SQLite3 cache size in KiB
     - 200000

So, with three files - *f1.bam*, *f2.bam* and *f3.sam* - type::

  $ sider process-sample -a annotation_file.gtf f1.bam f2.bam f3.sam

or give them at a list (e.g. *my_files_list.txt*) with ``-i``::

  $ sider process-sample -a annotation_file.gtf -i my_files_list.txt

Both write a single database, *out.db* (the prefix changes with ``-p``): The
abnormal reads of all the files go to one table, **with their sequences**, which
are needed to annotate the junctions later. For one database per file, run one
``process-sample`` per file - ``merge-call`` merges them afterwards.

.. note::
   The alignment files do not need to be sorted. When they are **not**
   grouped by read name (``SO:queryname``), each file is read **twice**
   in order to catch all the alignments of each abnormal fragment. If
   there are more threads (``-t``) than files, the spare ones are used to
   decompress the BAM/CRAM.

A fuller example, with the short name of the command::

  $ sider ps \
      -i my_files_list.txt \
      -a annotation_file.gtf \
      -o output_dir \
      -p my_reads_database \
      -l my_log_file.log \
      -c 2000000 \
      -F 0.9 \
      -t 3

It writes *output_dir/my_reads_database.db* and the log to *my_log_file.log*,
with a cache of 2 GB, 3 threads to process the files in parallel and a stricter
overlap with the exons: 90% of each alignment (``-F``) instead of half.

To see ``process-sample`` chained in a real workflow, see :ref:`A Practical
Workflow <pract_wf>`.

.. _annotation:

Annotation formats
------------------

**sideRETRO** needs to know the **exons** of the protein coding genes: Their
coordinates, their **strand** and the **gene** they belong to. The exon ids are
optional, they only name the exons at the VCF (``EEJLIST``, ``PG5P``, ``PG3P``).
By default, it expects a `GENCODE <https://www.gencodegenes.org/>`_ annotation:
Lines with the feature ``exon``, the attribute ``transcript_type=protein_coding``,
the gene name at ``gene_name`` and the exon id at ``exon_id``. Each of them can
be changed:

* ``-T``: The feature (third column).
* ``-A``: The attributes to filter in. Alternatives inside one option are
  separated by ``|`` and **any** of them must match; when the option is passed
  more than once, **all** of them must match. Values match **exactly** - and,
  in GFF3, a value packed with commas (``tag=basic,CCDS``) matches each one of
  its parts.
* ``-N``: The attribute with the gene name. If it is missing at an exon,
  ``gene_id`` is used.
* ``-E``: The attribute with the exon id. If it is missing, the exon is named
  after its coordinates, ``chr:start_end``.

For example, an `Ensembl <https://www.ensembl.org/>`_ GTF names the biotype
``transcript_biotype``::

  $ sider ps -a Homo_sapiens.GRCh38.gtf.gz \
      -A transcript_biotype=protein_coding \
      -i my_files_list.txt

while protein coding *and* lncRNA transcripts tagged as ``basic`` would be::

  $ sider ps -a gencode.gtf \
      -A 'transcript_type=protein_coding|lncRNA' \
      -A tag=basic \
      -i my_files_list.txt

Any other annotation can be given as a **BED6** file of exons, with the gene name
at the 4th column and the strand at the 6th one - the file name must end in
``.bed`` or ``.bed.gz``. The exons are named after their coordinates::

  $ head -2 exons.bed
  chr1	65418	65433	OR4F5	0	+
  chr1	65519	65573	OR4F5	0	+

  $ sider ps -a exons.bed -i my_files_list.txt

If no exon passes the filter, ``process-sample`` stops at once and says so.

.. note::
   GTF/GFF3 is read as a flat file: Each exon line must carry its own gene
   name. Annotations that link the exons to their genes only through the
   ``Parent`` attribute (as Ensembl GFF3) must be flattened before - for
   example, converted to GTF with `gffread
   <https://github.com/gpertea/gffread>`_ - or given as BED6.

Command ``merge-call``
======================

``merge-call`` (``mc``) is the second step: It merges the databases of
``process-sample``, clusters the abnormal alignments into retrocopy insertions
and annotates them - parental gene, breakpoints, target site, poly-A tail,
exon-exon junctions, retrocopy ends and predicted sequence - and genotypes each
one at every sample, reading the alignment files again at the insertion site.
Before any work, it checks that each alignment file is still the one
``process-sample`` read: Its references (``@SQ`` names and lengths) and read
groups (``@RG``) must match. Another file at the same path - realigned, or of
another sample - stops the run, instead of being genotyped. A conversion
between BAM and CRAM, or a new ``@PG`` line, keeps the same alignments and
passes.

Its arguments are the SQLite3 databases from ``process-sample``. Besides the
:ref:`common options <common_options>`:

.. list-table:: Mandatory options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-r``, ``--reference-file``
     - FASTA file of the reference genome. The clipped reads at the junctions
       are searched into the parental exons, for the retrocopy ends and its
       predicted sequence. Only the exons are read, so it costs little
     -
   * - ``-i``, ``--input-file``
     - File with a newline separated list of databases. Not needed if the
       databases are passed as arguments; if both are given, their union is
       used
     -

.. list-table:: Output options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-I``, ``--in-place``
     - Merge all the databases into the first one, instead of creating a new
       database
     -
   * - ``-c``, ``--cache-size``
     - SQLite3 cache size in KiB
     - 200000

.. list-table:: Clustering options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-e``, ``--epsilon``
     - DBSCAN: Maximum distance between two alignments inside a cluster
     - 300
   * - ``-m``, ``--min-pts``
     - DBSCAN: Minimum number of alignments to form a dense region
     - 10

.. list-table:: Blacklist options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-b``, ``--blacklist-chr``
     - Do not cluster from or to this chromosome. It may be passed multiple
       times
     - ``chrM``
   * - ``-B``, ``--blacklist-region``
     - Regions where the clusters are discarded, in GTF/GFF3 or BED format. A
       GTF/GFF3 file is filtered by ``-T`` and ``-A``
     -
   * - ``-P``, ``--blacklist-padding``
     - Extend the blacklisted regions by N bases at both sides
     - 0
   * - ``-T``, ``--gff-feature``
     - The feature (3rd column) of the blacklisted regions
     - ``gene``
   * - ``-A``, ``--gff-attribute``
     - An attribute (9th column) to filter in, as ``key=value``, with the
       same rules of ``process-sample``
     - ``gene_type=processed_pseudogene|tag=retrogene``
   * - ``-N``, ``--gff-gene-name``
     - The attribute naming the blacklisted regions
     - ``gene_name``

.. list-table:: Annotation options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-x``, ``--parental-distance``
     - Minimum distance between a cluster and its parental gene. Closer
       clusters are discarded
     - 1000000
   * - ``-g``, ``--genotype-support``
     - Minimum number of reads from a single sample to keep a cluster
     - 1
   * - ``-n``, ``--near-gene-distance``
     - Maximum distance, in number of genes, between the parental genes of
       overlapping clusters to merge them as near parental genes
     - 3
   * - ``-D``, ``--max-tsd-del``
     - Maximum length of a deletion at the target site to merge the
       retrocopies at its two flanks, each with a single breakpoint. 0 merges
       none
     - 50000

.. list-table:: Genotyping options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-t``, ``--threads``
     - Number of threads
     - 1
   * - ``-Q``, ``--phred-quality``
     - Minimum mapping quality (MAPQ) of the reads supporting the reference
       allele
     - 20
   * - ``-R``, ``--cram-reference``
     - FASTA file of the reference genome of the CRAM files: The same one of
       ``process-sample``, as the genotyping reads the alignment files again.
       See :ref:`Dealing with CRAM format <cram>`
     - none
   * - ``-s``, ``--source-path``
     - File with the alignment files to genotype, when they are not at the
       paths given to ``process-sample``: One sample per line, its path at
       ``process-sample`` (or its file name) and the new path or URL,
       separated by a tab. See :ref:`Moved alignment files <source_path>`
     - none

The databases can be given directly or at a list::

  $ sider merge-call -r my_reference_genome.fa -I database1.db database2.db
  $ sider merge-call -r my_reference_genome.fa -I -i my_databases_list.txt

.. note::
   Without ``-I``, ``merge-call`` copies all the databases into a new one,
   *out.db* (the prefix changes with ``-p``). With ``-I``, it merges them into
   the **first** database, which is overwritten - faster and with no copy, but
   keep a backup if you need the original. Do not give the new database the
   name of an input one.

A fuller example, with the short name of the command::

  $ sider mc \
      -i my_databases_list.txt \
      -r my_reference_genome.fa \
      -o output_dir \
      -p my_database \
      -l my_log_file.log \
      -c 2000000 \
      -B my_black_list.bed \
      -g 5 \
      -t 3

Here a cluster needs at least 5 reads from a single sample (``-g``), and the
regions at *my_black_list.bed* are not clustered (``-B``) - for example, the
centromeres, or regions known for false insertions. The genotypes are computed
with 3 threads.

To see ``merge-call`` chained in a real workflow, see :ref:`A Practical
Workflow <pract_wf>`.

Command ``make-vcf``
====================

``make-vcf`` (``vcf``) is the last step: It writes the retrocopies annotated by
``merge-call`` to a **VCF**, with their genotypes and filters, and to the
companion files - a **TSV** with the reads supporting each retrocopy, a
**FASTA** with the predicted sequences and another **FASTA** with the sequences
for primer design. All of them are described at :ref:`Output <chap_output>`.

Its argument is the database processed by ``merge-call``. It reads only the
bases around the insertion sites from the reference genome. Besides the
:ref:`common options <common_options>`:

.. list-table:: Mandatory options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-r``, ``--reference-file``
     - FASTA file of the reference genome, for the REF column, the contigs,
       the target site and the primer file
     -

.. list-table:: Annotation options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-n``, ``--near-gene-dist``
     - Maximum distance between an intergenic insertion and a gene to report
       it as near (``NEAR``)
     - 10000
   * - ``-e``, ``--orientation-error``
     - Maximum p-value of the Spearman's rho to report the orientation
       (``ORHO``)
     - 0.05
   * - ``-i``, ``--min-ir``
     - Minimum number of reads of a sample, with the mate inside an intron of
       the parental gene, to report the intron as retained (``IR``,
       ``IRLIST``)
     - 2
   * - ``-t``, ``--min-tsd``
     - Minimum length of a target site duplication (``TSITE=DUP``). A shorter
       overlap of the breakpoints is a blunt insertion (``BLUNT``): The
       microhomology at the junctions makes it ambiguous
     - 5
   * - ``-f``, ``--primer-flank``
     - Number of bases of the reference at each side of a junction at the
       primer file
     - 200

The ``FILTER`` column lists the checks that failed, or ``PASS``: A retrocopy
with its insertion point well defined, a hallmark of retrotransposition, a copy
longer than a read and at a primary chromosome. The filters are described at :ref:`FILTER <filter>`;
these options set their thresholds:

.. list-table:: Filter options
   :header-rows: 1
   :widths: 25 60 15

   * - Option
     - Description
     - Default
   * - ``-L``, ``--min-qual``
     - ``LowQual``: Minimum ``QUAL``
     - 20
   * - ``-Q``, ``--min-mapq``
     - ``LowMAPQ``: Minimum mean mapping quality of the supporting reads
     - 20
   * - ``-S``, ``--min-sr``
     - ``LowSR``: Minimum number of split reads at the breakpoints, whatever
       their side
     - 3
   * - ``-T``, ``--max-tsd``
     - ``TSDOutlier``: Maximum length of the target site duplication. It must
       not be shorter than ``--min-tsd``
     - 25
   * - ``-P``, ``--primary-chr``
     - ``NonPrimary``: Extended regular expression of the primary chromosomes.
       Any other one is an alt, decoy, unplaced or HLA contig
     - ``^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$``
   * - ``-m``, ``--min-pgmates``
     - ``NoParentalMate``: Minimum number of fragments with the mate aligned
       end to end inside the parental exons (``PGMATES``). Is there a copy
       longer than a read?
     - 1
   * - ``-x``, ``--no-filter``
     - Disable a filter: ``LowQual``, ``LowMAPQ``, ``AmbiguousParental``,
       ``LowSR``, ``NoBreakpoint``, ``OneBreakpoint``, ``TSDOutlier``,
       ``NoHallmark``, ``NonPrimary`` or ``NoParentalMate``. It may be passed
       multiple times
     -

So, for a database like *my_database.db*, type::

  $ sider make-vcf -r my_reference_genome.fa my_database.db

It writes *out.vcf*, *out.rnames.tsv*, *out.insertions.fa* and *out.primer.fa*.
With more options, and the short name of the command::

  $ sider vcf my_database.db \
      -r my_reference_genome.fa \
      -o output_dir \
      -p my_retrocopies \
      -l my_log_file.log \
      -n 50000 \
      -x NonPrimary

Here an intergenic insertion is reported near the genes up to 50 kb away
(``-n``), and the retrocopies at alt, decoy or HLA contigs may ``PASS``
(``-x NonPrimary``). The filters can be changed without running ``merge-call``
again.

.. _sim_test:

A quick test with simulated data
================================

**sideRETRO** ships a **simulator** of retrocopy insertions, which is used by
its own test suite. It builds a small random genome, inserts a retrocopy of a
three exon gene - with a TSD, a poly-A tail and, if you like, a 5' truncation -
and writes the alignments an aligner would produce, with no aligner needed. So
the whole pipeline can be exercised in seconds::

  $ tests/sim/retrocopy_sim.py --seed 11 --output-dir sim
  $ sider process-sample -s -a sim/genes.gtf -o sim sim/sim.sam
  $ sider merge-call -r sim/ref.fa -o sim -p merged sim/out.db
  $ sider make-vcf -r sim/ref.fa -o sim -p merged sim/merged.db
  $ tests/sim/retrocopy_sim.py --check sim/merged.vcf sim/truth.tsv
  OK: sim/merged.vcf matches sim/truth.tsv

The file *sim/truth.tsv* has the expected values and ``--check`` compares the
VCF with them. Run ``tests/sim/retrocopy_sim.py --help`` for the simulation
parameters: TSD length, poly-A length, number of discordant and split reads
etc. The resulting VCF line is dissected at :ref:`Output <chap_output>`.

.. _sqlite:

The SQLite3 databases
=====================

The results of each step are kept at a `SQLite3 <https://www.sqlite.org>`_
database. A few practical notes:

Locks
  SQLite3 locks the database while writing. If another process holds the lock -
  another **sideRETRO** on the same database, a backup, a ``sqlite3`` session -
  **sideRETRO** waits and tries again for up to **60 seconds** before giving up.
  The waiting time, in milliseconds, can be changed with the environment variable
  ``SIDER_BUSY_TIMEOUT``::

    $ SIDER_BUSY_TIMEOUT=600000 sider merge-call -I -r hg38.fa out.db

Storage
  Prefer a **local disk** for the databases. Network filesystems (NFS, Lustre,
  GPFS) have unreliable locks and may fail to write. Input/output errors are
  **not** retried: SQLite3 has already rolled back the work in progress, and
  going on could leave an incomplete database. **sideRETRO** stops and says why,
  so the step can be run again.

Errors
  When something goes wrong, the message names the operation, the database, the
  SQLite3 error and what to do about it::

    FATAL db.c:77: Preparing failed at database 'out.db': database is locked (SQLite error 5)
    SELECT major_version,minor_version FROM schema LIMIT 1
    The database is in use by another process. Wait for it to finish, or raise
    the waiting time with the environment variable SIDER_BUSY_TIMEOUT (in milliseconds)

.. _cram:

Dealing with CRAM format
========================

A CRAM file keeps only the differences between the reads and the reference
genome they were aligned to: Reading it needs **that same reference**. SAM and
BAM files do not. **sideRETRO** looks for the reference of a CRAM in this order:

1. The option ``-R``, ``--cram-reference``, of ``process-sample`` and
   ``merge-call``: A FASTA file with its index (``.fai``). It is used only for
   the CRAM files, so SAM, BAM and CRAM files can be mixed in a run, as long as
   all the CRAM files have the same reference.

2. The environment variables :file:`REF_PATH` and :file:`REF_CACHE` of
   `htslib <https://www.htslib.org/doc/reference_seqs.html>`_: A local cache of
   the reference sequences, found by their MD5 checksums.

3. The tag ``UR`` of the CRAM header (``@SQ``): The path of the reference when
   the CRAM was written, if it is a local file that still exists.

If none of them gives the reference, **sideRETRO** stops before running::

  sider: alignment file 'file.cram': A CRAM needs its reference: Pass --cram-reference, or set REF_PATH/REF_CACHE

A CRAM whose ``@SQ`` lines have no MD5 checksum (``M5``) has no reference to
look up - as one written with ``no_ref``, that keeps the sequences of its reads:
**sideRETRO** reads it as it is.

.. note::
   Since version 1.22, **htslib** does not download the reference from the
   `CRAM Reference Registry <https://www.ebi.ac.uk/ena/cram/>`_ of EBI anymore.
   Without one of the ways above, a downloaded CRAM cannot be read.

A wrong reference does not go unnoticed: **htslib** checks the MD5 checksum of
each block of reads, and **sideRETRO** stops with::

  FATAL Failed to read an alignment from 'file.cram': The file is corrupt or truncated, or the CRAM reference is not the one of its alignments (--cram-reference, REF_PATH/REF_CACHE)

With the option
---------------

Index the reference genome and pass it to both steps - ``merge-call`` reads the
alignment files again to genotype the retrocopies:

.. code-block:: sh

   # Index of the reference genome: hg38.fa.fai
   samtools faidx hg38.fa

   sider ps -a annot.gff3.gz -R hg38.fa -o result file.cram
   sider mc -r hg38.fa -R hg38.fa result/out.db

Here ``-r`` (``merge-call``) and ``-R`` are the same file, but they may differ:
``-r`` is the genome to annotate the retrocopies, ``-R`` the one the CRAM files
were aligned to - with all its contigs, as the decoys and the alternative ones.

Without the index :file:`.fai`, **htslib** creates it beside the FASTA - which
needs write access there, as a warning reminds.

The reference may be compressed by **bgzip**, and not by **gzip**: **htslib**
reads only the parts of the reference it needs, which a file compressed by
**gzip** does not allow - **sideRETRO** stops before running. A FASTA
compressed by **bgzip** has two indexes, :file:`.fai` and :file:`.gzi`:

.. code-block:: sh

   # A FASTA compressed by gzip: Compress it again by bgzip
   gunzip -c hg38.fa.gz | bgzip > hg38.bgz.fa.gz

   # Its indexes: hg38.bgz.fa.gz.fai and hg38.bgz.fa.gz.gzi
   samtools faidx hg38.bgz.fa.gz

The reference may also be remote, as a URL - with its indexes beside it, since
**htslib** cannot create them there: **sideRETRO** checks them before running.

With a cache
------------

A cache of the reference sequences serves any CRAM aligned to them, with no
option at all. Build it once with the script :file:`seq_cache_populate.pl` -
from the **samtools** sources, or from
`seq_cache_populate.pl
<https://github.com/deweylab/RSEM/blob/master/samtools-1.3/misc/seq_cache_populate.pl>`_:

.. code-block:: sh

   # Create the cache
   mkdir -p /my/cache
   perl seq_cache_populate.pl -root /my/cache hg38.fa

   # Before running sider, set the environment variables
   export REF_PATH=/my/cache/%2s/%2s/%s
   export REF_CACHE=/my/cache/%2s/%2s/%s

   sider ps -a annot.gff3.gz -o result file.cram

For more information, see `Samtools Workflow <https://www.htslib.org/workflow/>`_.

.. _remote:

Remote alignment files
======================

The alignment files can be URLs: ``s3://``, ``gs://``, ``https://``,
``http://`` and ``ftp://``, as supported by **htslib** with **libcurl** - as
the **sideRETRO** built with its own dependencies (``--wrap-mode=forcefallback``).
For example, the 1000 Genomes CRAM files at Amazon S3:

.. code-block:: sh

   sider ps -a annot.gff3.gz -R GRCh38_full_analysis_set_plus_decoy_hla.fa \
     https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/ERR3239334/NA12878.final.cram

``process-sample`` reads the whole file. ``merge-call`` reads only the
regions of the retrocopies through the **index** of each file (``.crai``,
``.bai`` or ``.csi`` beside it), kept in memory - nothing is saved at the
working directory. The URLs are kept at the database, so ``merge-call`` must
be able to reach them as well.

A remote request may fail now and then - a busy server, a dropped
connection - and with many samples, it happens. So a failed request is tried
again by **htslib**: 10 times, waiting 1s, 2s, 4s ... up to 60s - about 5
minutes - with a warning each time. A connection dropped in the middle of the
reading is taken up again where it stopped. A failed opening of a remote
file, of its header or of its index is then tried again by **sideRETRO**, 2
times, waiting 2s and 4s - also when the name of the server fails to be
resolved, which **htslib** does not try again. A missing file (404, or 403 as
S3 answers for a missing key) is not tried again.

Both are set by environment variables: ``HTS_RETRY_MAX``, ``HTS_RETRY_DELAY``
(the first wait, in milliseconds) and ``HTS_RETRY_MAX_DELAY`` (the longest
wait) for **htslib**, ``SIDER_RETRY_MAX`` and ``SIDER_RETRY_DELAY`` for
**sideRETRO**. Without them, **sideRETRO** sets the ones of **htslib** above,
instead of its defaults (3 times within 3.5s). The option ``--debug`` shows
the values in use::

  $ HTS_RETRY_MAX=20 SIDER_RETRY_MAX=4 sider merge-call ...

If a remote file still fails in the middle of the reading, the run stops
with the reason - as ``Input/output error`` - and may be run again.

``s3://`` URLs are the exception: **htslib** reads them in parts of 1MB,
without trying again after a dropped connection, nor stopping a stalled
transfer - ``HTS_RETRY_*`` does not apply. With many samples, a run may then
fail, or hang for hours. So **sideRETRO** warns about them, and a public
bucket is better read by ``https://``, as
``https://BUCKET.s3.amazonaws.com/KEY`` for ``s3://BUCKET/KEY``. ``gs://``
URLs are read by ``https://`` already, with the retries.

A remote file without index is read whole by ``merge-call``, with a warning.
But an index that exists and still fails to be read is an error, checked
before the work starts: Reading the whole remote file would take hours.

Public buckets need no credentials. For private ones, read by ``s3://``,
**htslib** takes the AWS credentials from the environment variables
``AWS_ACCESS_KEY_ID``, ``AWS_SECRET_ACCESS_KEY`` and ``AWS_SESSION_TOKEN``,
or from :file:`~/.aws/credentials`. Signed URLs - below - read a private
bucket by ``https://``, with the retries.

.. _source_path:

Moved alignment files
  ``merge-call`` reads the alignment files from the paths given to
  ``process-sample``. When they moved - or ``process-sample`` read a local copy
  of a remote file, deleted after it - ``--source-path`` gives the new path of
  each sample, for this run only: The database keeps the old paths, and the
  VCF the sample names. One sample per line, separated by a tab: Its path at
  ``process-sample``, or just its file name, and its new path or URL. Lines
  starting with ``#`` are comments::

    # sample        new path
    NA12878.final.cram  https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/ERR3239334/NA12878.final.cram
    /scratch/tmp/HG00096.final.cram  https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/ERR3240114/HG00096.final.cram

  A file name shared by two samples needs the full path. Each new file must
  have the references (``@SQ``) and read groups (``@RG``) of the one read by
  ``process-sample``: The same alignments, as BAM or CRAM.

Signed URLs
  A signed URL (e.g. ``?X-Amz-Signature=...``) is valid for its own file only:
  Its index needs another signed URL, given after ``##idx##``::

    'https://bucket.s3.amazonaws.com/x.cram?X-Amz-Signature=A##idx##https://bucket.s3.amazonaws.com/x.cram.crai?X-Amz-Signature=B'

  The sample is named by the file, without the signature (*x*). Beware: The
  signature is kept at the database and at the logs, as given - and it may
  expire before ``merge-call`` runs.

Certificates
  **libcurl** checks the certificates of the servers against the bundle
  :file:`/etc/ssl/certs/ca-certificates.crt`, or the file at the environment
  variable ``CURL_CA_BUNDLE``. A minimal container image needs the package
  ``ca-certificates``: Without it, the error is::

    sider: alignment file 'https://...': Input/output error

.. _pract_wf:

A Practical Workflow
====================

Now, let's do an interesting exercise, with real experimental data from the
`1000 Genomes Project <https://www.internationalgenome.org/>`_. (Warning: This example requires 16GB of RAM)

In order to run **sideRETRO** searching for retrocopies, we will download 2
whole-genome sequenced CRAM files, both aligned on the **gencode**'s
`hg38 <ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/GRCh38.primary_assembly.genome.fa.gz>`_
genome:
`NA12878 <ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram>`_
and
`NA12778 <ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239484/NA12778.final.cram>`_.

At the beginning of a run, the files listed below must be at the same directory where
the user is running **sideRETRO** or their correct paths must be supplied at the
correspondent option. Files are:

1. A GTF gene annotation file from gencode project
   (here :file:`gencode.v32.annotation.gtf`).

2. A FASTA file with the gencode's Human reference genome, version 38
   (here :file:`GRCh38_full_analysis_set_plus_decoy_hla.fa`).

3. A custom perl script, :code:`analyser.pl`, to do the final analysis over the VCF file
   and produce the TSV file in a tabular format. The :code:`analyser.pl` script can be
   downloaded :download:`here <data/analyser.pl>`.

The CRAM files are read with their reference genome, the same FASTA, passed
with ``-R`` - more information at :ref:`Dealing with CRAM format<cram>`.

See the complete command sequence below for the whole analysis.

Tip: Copy and paste line by line in your terminal.

Tip 2: If you are running line by line in your terminal don't paste the "$" character. It is already in your terminal.

.. code-block:: sh

  # Do things inside a clean directory.
  # Average time: irrelevant
  $ mkdir -p sider_test
  $ cd sider_test

  # Download annotation from gencode
  wget ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz

  # Download the reference genome from 1000 genomes
  wget ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa

  # Index the reference genome: Needed to read the CRAM files
  samtools faidx GRCh38_full_analysis_set_plus_decoy_hla.fa

  # Create a download list (WGS.list) containing all files of interest.
  # Average time: irrelevant
  $ echo "ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram" > WGS_download.list
  $ echo "ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239484/NA12778.final.cram" >> WGS_download.list

  # Download all files: NA12878 and NA12778.
  # Average time: network dependent
  $ wget -c -i WGS_download.list

  # Create the list of BAM files.
  # Average time: irrelevant
  $ ls *.cram > WGS_genomes.list

  # First sideRETRO step: process-sample
  # Input file: WGS_genomes.list
  # Output file: 1000_genomes.db
  # Average time: 62m34.541
  $ sider process-sample \
      -i WGS_genomes.list \
      -a gencode.v32.annotation.gtf.gz \
      -R GRCh38_full_analysis_set_plus_decoy_hla.fa \
      -p 1000_genomes \
      -c 2000000 \
      -F 0.9 \
      -t 2

  # Second sideRETRO step: merge-call
  # Input file: 1000_genomes.db
  # Output file: 1000_genomes.db (same file)
  # Average time: 62m34.541
  $ sider merge-call 1000_genomes.db \
      -c 2000000 \
      -x 1000000 \
      -g 5 \
      -r GRCh38_full_analysis_set_plus_decoy_hla.fa \
      -R GRCh38_full_analysis_set_plus_decoy_hla.fa \
      -I \
      -t 2

  # Third sideRETRO step: make-vcf
  # Input file: 1000_genomes.db
  # Output files: 1000_genomes.vcf, 1000_genomes.rnames.tsv,
  #               1000_genomes.insertions.fa and 1000_genomes.primer.fa
  # Average time: 62m34.541
  $ sider make-vcf 1000_genomes.db \
      -p 1000_genomes \
      -r GRCh38_full_analysis_set_plus_decoy_hla.fa

  # Some analysis over the final VCF file.
  # Input file: 1000_genomes.vcf
  # Output file: 1000_genomes.tsv
  # Average time: 62m34.541
  $ perl analyser.pl 1000_genomes.vcf > 1000_genomes.tsv

This was a simple but complete pipeline to obtain a final TSV file with all
the relevant results in a tabular format ready to import in a R or Python script
and plot some graphics.

.. _run_dck:

Running with Docker
===================

Notwithstanding **sideRETRO**'s native run, user can happily run it from a
**Docker** image just prepending **Docker**'s directives to any example shown.
That is, with *Docker* installed and the image *galantelab/sider:latest* pulled
from `DockerHub <https://hub.docker.com/r/galantelab/sider>`_, replace the
ordinary ``sider`` command by
``docker run --rm -ti -v $(pwd):/home/sider -w /home/sider galantelab/sider``
- the image runs ``sider`` itself - like::

  $ docker run --rm -ti -v $(pwd):/home/sider -w /home/sider galantelab/sider \
    ps \
        -i my_files_list.txt \
        -a annotation_file.gtf \
        -o output_dir \
        -p my_reads_database \
        -l my_log_file.log \
        -c 2000000 \
        -F 0.9 \
        -t 3
