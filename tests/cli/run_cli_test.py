#!/usr/bin/env python3
#
# sideRETRO - A pipeline for detecting Somatic Insertion of DE novo RETROcopies
# Copyright (C) 2019-2026 Thiago L. A. Miller <tmiller@mochsl.org.br>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

"""
Test the command line of sider: Help, version, citation, invalid
options and full runs with the options. Used by 'meson test':

  $ run_cli_test.py SIDER RETROCOPY_SIM

Each case runs sider with some arguments and checks the exit code
and that some texts are present at its output (stdout and stderr).
"""

import gzip
import http.server
import os
import re
import shutil
import signal
import sqlite3
import subprocess
import sys
import tempfile
import struct
import threading
import zlib

OK = 0
FAIL = 1
ABORT = -signal.SIGABRT


class Runner:
    def __init__(self, sider, d):
        self.sider = sider
        self.d = d
        self.failed = []
        self.n = 0

    def path(self, name):
        return os.path.join(self.d, name)

    def run(self, name, args, rc=OK, expect=(), absent=(), env=None):
        self.n += 1
        e = dict(os.environ)
        e.update(env or {})
        p = subprocess.run([self.sider] + args, capture_output=True,
                           text=True, cwd=self.d, env=e)
        out = p.stdout + p.stderr
        errors = []

        if p.returncode != rc:
            errors.append('exit code %d, expected %d' % (p.returncode, rc))
        for text in expect:
            if text not in out:
                errors.append('missing %r' % text)
        for text in absent:
            if text in out:
                errors.append('unexpected %r' % text)

        print('%-50s %s' % (name, 'ok' if not errors else 'FAIL'))
        if errors:
            self.failed.append(name)
            print('    $ sider ' + ' '.join(args))
            for err in errors:
                print('    ' + err)
            print('    ' + out[-600:].replace('\n', '\n    '))

        return out


class RangeHandler(http.server.SimpleHTTPRequestHandler):
    """Serve files with ranges, as htslib reads a remote file. A file
    'x.status' with 'code n' answers 'code' to the next n requests of
    'x' (n = -1: always)"""

    def log_message(self, *args):
        pass

    def send_head(self):
        path = self.translate_path(self.path)
        status = path + '.status'
        if os.path.isfile(status):
            with open(status) as fp:
                code, n = fp.read().split()
            if n != '0':
                if n != '-1':
                    with open(status, 'w') as fp:
                        fp.write('%s %d' % (code, int(n) - 1))
                self.send_error(int(code))
                return None
        if not os.path.isfile(path):
            self.send_error(404)
            return None
        f = open(path, 'rb')
        size = os.fstat(f.fileno()).st_size
        m = re.match(r'bytes=(\d+)-(\d*)$', self.headers.get('Range', ''))
        start, end = 0, size - 1
        if m:
            start = int(m.group(1))
            if m.group(2):
                end = min(int(m.group(2)), size - 1)
            if start >= size:
                f.close()
                self.send_response(416)
                self.send_header('Content-Range', 'bytes */%d' % size)
                self.end_headers()
                return None
            self.send_response(206)
            self.send_header('Content-Range',
                             'bytes %d-%d/%d' % (start, end, size))
        else:
            self.send_response(200)
        self.send_header('Content-Length', str(end - start + 1))
        self.send_header('Accept-Ranges', 'bytes')
        self.end_headers()
        f.seek(start)
        self.remaining = end - start + 1
        return f

    def copyfile(self, src, dst):
        dst.write(src.read(self.remaining))


def db_with_source(src, dst, path):
    """A copy of the database 'src', its alignment file at 'path'"""
    shutil.copy(src, dst)
    con = sqlite3.connect(dst)
    con.execute('UPDATE source SET path = ?', (path,))
    con.commit()
    con.close()
    return dst


def itf8(v):
    """CRAM ITF-8 integer: up to 5 bytes, -1 as 0xffffffff"""
    v &= 0xffffffff
    if v < 0x80:
        return bytes([v])
    if v < 0x4000:
        return bytes([0x80 | v >> 8, v & 0xff])
    if v < 0x200000:
        return bytes([0xc0 | v >> 16, v >> 8 & 0xff, v & 0xff])
    if v < 0x10000000:
        return bytes([0xe0 | v >> 24, v >> 16 & 0xff, v >> 8 & 0xff, v & 0xff])
    return bytes([0xf0 | v >> 28, v >> 20 & 0xff, v >> 12 & 0xff,
                  v >> 4 & 0xff, v & 0x0f])


def crc(data):
    return data + struct.pack('<I', zlib.crc32(data))


# The EOF container of CRAM 3.0, as htslib writes it
CRAM_EOF = bytes.fromhex('0f000000ffffffff0fe0454f4600000000010005bdd94f'
                         '00010006060100010001'
                         '00ee63014b')


def write_cram(path, header):
    """A CRAM 3.0 with the SAM 'header' and no alignment"""
    text = header.encode()
    data = struct.pack('<i', len(text)) + text
    # Raw block of the file header: method, content type, content id
    block = crc(bytes([0, 0]) + itf8(0) + itf8(len(data)) + itf8(len(data)) + data)
    # Container: length, ref id, start, span, records, record counter
    # and bases (LTF-8, here as ITF-8 of small numbers), blocks, landmarks
    head = crc(struct.pack('<i', len(block)) + itf8(0) + itf8(0) + itf8(0)
               + itf8(0) + itf8(0) + itf8(0) + itf8(1) + itf8(0))
    with open(path, 'wb') as fp:
        fp.write(b'CRAM' + bytes([3, 0]) + b'ponga'.ljust(20, b'\0'))
        fp.write(head + block + CRAM_EOF)
    return path


def start_http_server(d):
    """A HTTP server at localhost for the files at 'd': (server, port)"""
    handler = lambda *args: RangeHandler(*args, directory=d)
    server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, server.server_address[1]


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2

    sider = os.path.abspath(sys.argv[1])
    sim = os.path.abspath(sys.argv[2])
    d = tempfile.mkdtemp(prefix='sider_cli_')
    t = Runner(sider, d)

    try:
        cases(t, sim)
    finally:
        shutil.rmtree(d)

    if t.failed:
        print('\n%d of %d cases failed' % (len(t.failed), t.n))
        return 1

    print('\nAll %d cases passed' % t.n)
    return 0


def cases(t, sim):
    P = t.path

    # Data: a simulated retrocopy
    subprocess.run([sim, '-o', t.d], check=True, capture_output=True)
    with open(P('list.txt'), 'w') as fp:
        fp.write(P('sim.sam') + '\n\n')
    with open(P('black.bed'), 'w') as fp:
        fp.write('chr1\t0\t100\tblack\n')
    with open(P('genes.gtf')) as gtf, open(P('genes.bed'), 'w') as bed:
        for line in gtf:
            f = line.rstrip('\n').split('\t')
            gene = f[8].split('gene_name "')[1].split('"')[0]
            bed.write('%s\t%d\t%s\t%s\t0\t%s\n'
                      % (f[0], int(f[3]) - 1, f[4], gene, f[6]))
    with open(P('black.gtf'), 'w') as fp:
        fp.write('chr1\t.\tgene\t1\t100\t.\t+\t.\tgene_name "black"; '
                 'gene_type "processed_pseudogene";\n')
    with open(P('notbed.bed'), 'w') as fp:
        fp.write('chr1\t0\n')
    with open(P('notgtf.gtf'), 'w') as fp:
        fp.write('>chr1\nACGT\n')
    with open(P('other.fa'), 'w') as fp:
        fp.write('>ponga\nACGTACGTACGT\n')

    # ================= sider
    t.run('sider: usage', [], expect=['Usage: sider [-hV]', 'Commands:'])
    t.run('sider: help', ['--help'], expect=['Commands:'])
    t.run('sider: version', ['-V'],
          expect=['sideRETRO', '\nBuilt with ', '\nhtslib ', 'libcurl=',
                  '\nSQLite ', '\nzlib '])
    t.run('sider: version, long', ['--version'], expect=['sideRETRO'])
    t.run('sider: -v is not an option', ['-v'], rc=FAIL, expect=['--help'])
    t.run('sider: citation', ['--cite'], expect=['@article', 'btaa689'])
    t.run('sider: invalid option', ['--ponga'], rc=FAIL, expect=['--help'])
    t.run('sider: no option', ['--'], expect=['Commands:'])
    t.run('sider: invalid command', ['ponga'], rc=FAIL,
          expect=["'ponga' is not a valid command"])

    # ================= process-sample
    ps = ['process-sample']
    ann = ['-a', P('genes.gtf')]
    sam = [P('sim.sam')]

    t.run('ps: usage', ps, expect=['Usage: sider process-sample'])
    t.run('ps: help', ps + ['-h'], expect=['Annotation Options:'])
    t.run('ps: invalid option', ps + ['--ponga'], rc=FAIL)
    t.run('ps: no alignment file', ps + ann, rc=FAIL,
          expect=['Missing alignment files'])
    t.run('ps: alignment file not found', ps + ann + ['ponga.bam'], rc=FAIL,
          expect=["alignment file 'ponga.bam': No such file"])
    t.run('ps: no annotation', ps + sam, rc=FAIL,
          expect=['Missing annotation file'])
    t.run('ps: annotation not found', ps + ['-a', 'ponga.gtf'] + sam, rc=FAIL,
          expect=["annotation file 'ponga.gtf': No such file"])
    t.run('ps: alignment file not SAM', ps + ann + [P('ref.fa')], rc=FAIL,
          expect=["alignment file '%s': Not a SAM/BAM/CRAM file" % P('ref.fa')])
    t.run('ps: alignment URL scheme not supported', ps + ann + ['ponga://x/sim.bam'],
          rc=FAIL, expect=["alignment file 'ponga://x/sim.bam': Protocol not supported"])
    t.run('ps: the same file by two paths', ps + ann + sam
          + [os.path.join(t.d, '.', 'sim.sam')], rc=FAIL,
          expect=['The same name at the VCF', 'Pass each sample only once'])
    t.run('ps: annotation not GTF', ps + ['-a', P('ref.fa')] + sam, rc=FAIL,
          expect=["annotation file '%s': Not a GTF/GFF3 file" % P('ref.fa')])
    t.run('ps: annotation not BED', ps + ['-a', P('notbed.bed')] + sam, rc=FAIL,
          expect=["annotation file '%s': Not a BED file" % P('notbed.bed')])
    t.run('ps: cram-reference not found', ps + ann + ['-R', 'ponga.fa'] + sam,
          rc=FAIL, expect=["--cram-reference 'ponga.fa': No such file"])
    t.run('ps: cram-reference not FASTA', ps + ann + ['-R', P('genes.gtf')] + sam,
          rc=FAIL, expect=["--cram-reference '%s': Not a FASTA file" % P('genes.gtf')])
    # htslib reads the reference by parts: bgzip, and not gzip
    with open(P('ref.fa'), 'rb') as fi, gzip.open(P('gzip.fa.gz'), 'wb') as fo:
        fo.write(fi.read())
    t.run('ps: cram-reference compressed by gzip', ps + ann + ['-R', P('gzip.fa.gz')] + sam,
          rc=FAIL, expect=["--cram-reference '%s': Compressed by gzip: htslib needs it "
                           "compressed by bgzip, or not compressed" % P('gzip.fa.gz')])
    # Header-only CRAM files: Their @SQ tell where the reference is
    noref = {'REF_PATH': '', 'REF_CACHE': ''}
    sq = '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000'
    m5 = '\tM5:' + '0' * 32
    write_cram(P('ur_gone.cram'), sq + m5 + '\tUR:/it-must-not-exist/ref.fa\n')
    write_cram(P('ur_none.cram'), sq + m5 + '\n')
    write_cram(P('ur_url.cram'), sq + m5 + '\tUR:https://ponga.invalid/ref.fa\n')
    write_cram(P('no_m5.cram'), sq + '\n')
    for name, why in (('ur_gone', 'UR is gone'), ('ur_none', 'no UR'),
                      ('ur_url', 'UR is remote')):
        t.run('ps: CRAM without reference, ' + why,
              ps + ann + ['-o', P('ps_' + name), P(name + '.cram')], rc=FAIL, env=noref,
              expect=["alignment file '%s': A CRAM needs its reference: Pass "
                      "--cram-reference, or set REF_PATH/REF_CACHE" % P(name + '.cram')])
    t.run('ps: CRAM with reference by REF_PATH',
          ps + ann + ['-o', P('ps_ref_path'), P('ur_gone.cram')],
          env={'REF_PATH': P('cache') + '/%s'}, expect=['process-sample summary'])
    t.run('ps: CRAM without M5 needs no reference',
          ps + ann + ['-o', P('ps_no_m5'), P('no_m5.cram')], env=noref,
          expect=['process-sample summary'])
    t.run('ps: help, CRAM options', ps + ['-h'],
          expect=['CRAM Options:', '-R, --cram-reference'])
    t.run('ps: reciprocal with -F', ps + ann + ['-r', '-F', '0.5'] + sam,
          rc=FAIL, expect=['--reciprocal must be set solely with'])
    t.run('ps: exon-frac', ps + ann + ['-f', '0'] + sam, rc=FAIL,
          expect=['--exon-frac must be in the interval'])
    t.run('ps: alignment-frac', ps + ann + ['-F', '2'] + sam, rc=FAIL,
          expect=['--alignment-frac must be in the interval'])
    t.run('ps: threads', ps + ann + ['-t', '0'] + sam, rc=FAIL,
          expect=['--threads must be greater or equal to 1'])
    t.run('ps: cache-size', ps + ann + ['-c', '1'] + sam, rc=FAIL,
          expect=['--cache-size must be greater or equal to'])
    t.run('ps: max-distance', ps + ann + ['-m', '-1'] + sam, rc=FAIL,
          expect=['--max-distance must be'])
    t.run('ps: max-base-freq', ps + ann + ['-M', '0.1'] + sam, rc=FAIL,
          expect=['--max-base-freq must be in the range'])
    t.run('ps: phred-quality', ps + ann + ['-Q', '-1'] + sam, rc=FAIL,
          expect=['--phred-quality must be'])
    t.run('ps: gff-attribute', ps + ann + ['-A', 'ponga'] + sam, rc=FAIL,
          expect=["--gff-attribute 'ponga'"])

    t.run('ps: run with options',
          ps + ['--annotation-file', P('genes.gtf'), '-i', P('list.txt'),
                '-o', P('ps'), '-p', 'sim', '-l', P('ps.log'), '-d', '-s',
                '-D', '-t', '2', '-c', '300000', '-Q', '1', '-M', '0.9',
                '-m', '9000', '-f', '0.1', '-e', '-T', 'exon',
                '-A', 'transcript_type=protein_coding', '-N', 'gene_name',
                '-E', 'exon_id', P('sim.sam')],
          expect=['process-sample summary', 'After deduplication',
                  '--gff-attribute=', '--log-file=', '--deduplicate',
                  '--sorted', '--either'])
    # Another sample (merge-call refuses the same sample twice)
    shutil.copy(P('sim.sam'), P('sim_b.sam'))
    t.run('ps: run with -r', ps + ann + ['-o', P('ps2'), '-f', '0.5', '-r', P('sim_b.sam')],
          expect=['--exon-frac=5.000000e-01', '--alignment-frac=5.000000e-01',
                  '--exon-frac is a fraction of the exon'])
    t.run('ps: run quiet with log', ps + ann + ['-o', P('ps3'), '-q',
          '-l', P('ps3.log')] + sam, absent=['summary'])
    t.run('ps: run BED annotation', ps + ['-a', P('genes.bed'), '-o', P('ps4')] + sam,
          expect=['Exons indexed            3', 'merge-call -r <genome.fa> '],
          absent=['--gff-feature', '--exon-frac is a fraction of the exon'])

    # A SAM needs no reference: Left untouched by -R
    t.run('ps: run SAM with --cram-reference',
          ps + ann + ['-o', P('ps_cr'), '-R', P('ref.fa'), P('sim.sam')],
          expect=['process-sample summary', "--cram-reference='%s'" % P('ref.fa'),
                  "has no index '%s.fai'" % P('ref.fa')])

    # A BAM cut inside its header: No header MD5
    gz = zlib.compressobj(wbits=31)
    with open(P('badhdr_ps.bam'), 'wb') as fp:
        fp.write(gz.compress(b'BAM\1' + struct.pack('<i', 100) + b'@HD') + gz.flush())
    t.run('ps: alignment file header unreadable',
          ps + ann + ['-o', P('ps_badhdr'), P('badhdr_ps.bam')], rc=FAIL,
          expect=["alignment file '%s': Failed to read its header" % P('badhdr_ps.bam')])

    # A CRAM cut after its file definition: No header to
    # look for its reference
    with open(P('badhdr_ps.cram'), 'wb') as fp:
        fp.write(b'CRAM' + bytes([3, 0]) + b'ponga'.ljust(20, b'\0'))
    t.run('ps: CRAM header unreadable',
          ps + ann + ['-o', P('ps_badcram'), P('badhdr_ps.cram')], rc=FAIL,
          expect=["alignment file '%s': Failed to read its header" % P('badhdr_ps.cram')])

    # A sample whose alignment file is gone
    shutil.copy(P('sim.sam'), P('sim_gone.sam'))
    t.run('ps: run sample to remove', ps + ann + ['-o', P('ps5'), '-q',
          P('sim_gone.sam')])
    os.remove(P('sim_gone.sam'))

    # ================= merge-call
    mc = ['merge-call']
    ref = ['-r', P('ref.fa')]
    db = ref + [P('ps/sim.db')]

    t.run('mc: usage', mc, expect=['Usage: sider merge-call'])
    t.run('mc: help', mc + ['-h'], expect=['Blacklist Options:'])
    t.run('mc: invalid option', mc + ['--ponga'], rc=FAIL)
    t.run('mc: no database', mc + ['-o', P('x')], rc=FAIL,
          expect=['Missing SQLite3 databases'])
    t.run('mc: database not found', mc + ['ponga.db'], rc=FAIL,
          expect=["SQLite3 database 'ponga.db': No such file"])
    t.run('mc: blacklist not found', mc + ['-B', 'ponga.bed'] + db, rc=FAIL,
          expect=["--blacklist-region 'ponga.bed': No such file"])
    t.run('mc: not a sideRETRO database', mc + ref + [P('genes.gtf')], rc=FAIL,
          expect=["SQLite3 database '%s': Not a sideRETRO database" % P('genes.gtf')])
    t.run('mc: alignment file not found', mc + ref + [P('ps/sim.db'), P('ps5/out.db')],
          rc=FAIL, expect=['Merge Call step', 'Check the alignment files of the 2 databases',
                           "alignment file '%s' of the database '%s': No such file"
                           % (P('sim_gone.sam'), P('ps5/out.db'))],
          absent=['Checked'])
    t.run('mc: alignment URL of an unknown scheme',
          mc + ref + [db_with_source(P('ps/sim.db'), P('scheme.db'), 'ponga://x/sim.sam')],
          rc=FAIL, expect=["alignment file 'ponga://x/sim.sam' of the database '%s': "
                           "Protocol not supported" % P('scheme.db')])
    t.run('mc: alignment file not SAM/BAM/CRAM',
          mc + ref + [db_with_source(P('ps/sim.db'), P('notsam.db'), P('ref.fa'))],
          rc=FAIL, expect=["alignment file '%s' of the database '%s': Not a SAM/BAM/CRAM file"
                           % (P('ref.fa'), P('notsam.db'))])
    # Another file at the sample path: Its header differs
    with open(P('sim.sam')) as fi, open(P('sim_other.sam'), 'w') as fo:
        fo.write(re.sub(r'(@SQ\t[^\n]*LN:)(\d+)',
                        lambda m: m.group(1) + str(int(m.group(2)) + 1),
                        fi.read(), count=1))
    t.run('mc: alignment file other than the processed one',
          mc + ref + [db_with_source(P('ps/sim.db'), P('md5.db'), P('sim_other.sam'))],
          rc=FAIL, expect=["alignment file '%s' of the database '%s': Not the file "
                           "read by process-sample" % (P('sim_other.sam'), P('md5.db'))])
    # A BAM cut inside its header
    gz = zlib.compressobj(wbits=31)
    with open(P('badhdr.bam'), 'wb') as fp:
        fp.write(gz.compress(b'BAM\1' + struct.pack('<i', 100) + b'@HD') + gz.flush())
    t.run('mc: alignment file header unreadable',
          mc + ref + [db_with_source(P('ps/sim.db'), P('badhdr.db'), P('badhdr.bam'))],
          rc=FAIL, expect=["alignment file '%s' of the database '%s': Failed to read "
                           "its header" % (P('badhdr.bam'), P('badhdr.db'))])
    # --source-path: The alignment file of ps5 is gone, moved
    os.makedirs(P('moved'), exist_ok=True)
    shutil.copy(P('sim.sam'), P('moved/sim_gone.sam'))
    gone = [P('ps/sim.db'), P('ps5/out.db')]

    def source_path(name, text):
        with open(P(name), 'w') as fp:
            fp.write(text)
        return ['-s', P(name)]

    t.run('mc: source-path not found', mc + ref + ['-s', 'ponga.tsv'] + gone,
          rc=FAIL, expect=["--source-path 'ponga.tsv': No such file"])
    t.run('mc: source-path line without a tab',
          mc + ref + source_path('sp1.tsv', 'sim_gone.sam\n') + gone, rc=FAIL,
          expect=['line 1: Expected a sample and its new path, separated by a tab'])
    t.run('mc: source-path of no sample',
          mc + ref + source_path('sp2.tsv', '# no sample\nponga.sam\t/x.sam\n') + gone,
          rc=FAIL, expect=["line 2: 'ponga.sam' is no sample of the databases"])
    for d in ('b', 'c', 'd'):
        os.makedirs(P('sp/' + d), exist_ok=True)
        shutil.copy(P('sim.sam'), P('sp/%s/ponga1.sam' % d))
    t.run('mc: source-path file name of three samples',
          mc + ref + source_path('sp3.tsv', 'ponga1.sam\t/x.sam\n')
          + [db_with_source(P('ps/sim.db'), P('sp_%s.db' % d), P('sp/%s/ponga1.sam' % d))
             for d in ('b', 'c', 'd')],
          rc=FAIL,
          expect=["line 1: 'ponga1.sam' is the file of", 'Give the path at process-sample'])
    t.run('mc: source-path sample twice',
          mc + ref + source_path('sp4.tsv', 'sim_gone.sam\t/x.sam\n%s\t/y.sam\n'
                                 % P('sim_gone.sam')) + gone, rc=FAIL,
          expect=["line 2: The sample '%s' is given twice" % P('sim_gone.sam')])
    t.run('mc: source-path two samples, one file',
          mc + ref + source_path('sp5.tsv', 'sim.sam\t%s\nsim_gone.sam\t%s\n'
                                 % (P('moved/sim_gone.sam'), P('moved/sim_gone.sam')))
          + gone, rc=FAIL, expect=['would read the same file'])
    t.run('mc: source-path to another file',
          mc + ref + source_path('sp6.tsv', 'sim_gone.sam\t%s\n' % P('sim_other.sam'))
          + gone, rc=FAIL,
          expect=["alignment file '%s' (sample '%s') of the database '%s': Not the file "
                  "read by process-sample" % (P('sim_other.sam'), P('sim_gone.sam'),
                                              P('ps5/out.db'))])
    t.run('mc: source-path',
          mc + ['-o', P('mc_sp')] + ref
          + source_path('sp7.tsv', '# moved\n\nsim_gone.sam\t%s\r\n'
                        % P('moved/sim_gone.sam')) + gone,
          expect=["--source-path='%s'" % P('sp7.tsv'),
                  "Genotype '%s' from '%s'" % (P('sim_gone.sam'), P('moved/sim_gone.sam')),
                  'merge-call summary'])
    t.run('mc: CRAM without reference',
          mc + ref + [db_with_source(P('ps/sim.db'), P('cram.db'), P('ur_gone.cram'))],
          rc=FAIL, env=noref,
          expect=["alignment file '%s' of the database '%s': A CRAM needs its reference"
                  % (P('ur_gone.cram'), P('cram.db'))])
    t.run('mc: blacklist not BED', mc + ['-B', P('notbed.bed')] + db, rc=FAIL,
          expect=["--blacklist-region '%s': Not a BED file" % P('notbed.bed')])
    t.run('mc: blacklist not GTF', mc + ['-B', P('notgtf.gtf')] + db, rc=FAIL,
          expect=["--blacklist-region '%s': Not a GTF/GFF3 file" % P('notgtf.gtf')])
    t.run('mc: reference not FASTA', mc + ['-r', P('genes.gtf'), P('ps/sim.db')],
          rc=FAIL, expect=["--reference-file '%s': Not a FASTA file" % P('genes.gtf')])
    t.run('mc: cram-reference not found', mc + ['-R', 'ponga.fa'] + db, rc=FAIL,
          expect=["--cram-reference 'ponga.fa': No such file"])
    t.run('mc: cram-reference not FASTA', mc + ['-R', P('genes.gtf')] + db, rc=FAIL,
          expect=["--cram-reference '%s': Not a FASTA file" % P('genes.gtf')])
    t.run('mc: cram-reference compressed by gzip', mc + ['-R', P('gzip.fa.gz')] + db,
          rc=FAIL, expect=["--cram-reference '%s': Compressed by gzip" % P('gzip.fa.gz')])
    t.run('mc: help, cram-reference', mc + ['-h'], expect=['-R, --cram-reference'])
    t.run('mc: cache-size', mc + ['-c', '1'] + db, rc=FAIL,
          expect=['--cache-size must be'])
    t.run('mc: epsilon', mc + ['-e', '-1'] + db, rc=FAIL,
          expect=['--epsilon must be'])
    t.run('mc: min-pts', mc + ['-m', '2'] + db, rc=FAIL,
          expect=['--min-pts must be greater than 2'])
    t.run('mc: parental-distance', mc + ['-x', '-1'] + db, rc=FAIL,
          expect=['--parental-distance must be'])
    t.run('mc: genotype-support', mc + ['-g', '-1'] + db, rc=FAIL,
          expect=['--genotype-support must be'])
    t.run('mc: blacklist-padding', mc + ['-P', '-1'] + db, rc=FAIL,
          expect=['--blacklist-padding must be'])
    t.run('mc: near-gene-distance', mc + ['-n', '0'] + db, rc=FAIL,
          expect=['--near-gene-distance must be'])
    t.run('mc: max-tsd-del', mc + ['-D', '-1'] + db, rc=FAIL,
          expect=['--max-tsd-del must be'])
    t.run('mc: no reference', mc + [P('ps/sim.db')], rc=FAIL,
          expect=['Missing reference genome (--reference-file)'])
    t.run('mc: reference not found', mc + ['-r', 'ponga.fa', P('ps/sim.db')], rc=FAIL,
          expect=["--reference-file 'ponga.fa': No such file"])
    t.run('mc: phred-quality', mc + ['-Q', '-1'] + db, rc=FAIL,
          expect=['--phred-quality must be'])
    t.run('mc: threads', mc + ['-t', '0'] + db, rc=FAIL,
          expect=['--threads must be'])
    t.run('mc: gff-attribute', mc + ['-A', '=ponga'] + db, rc=FAIL,
          expect=["--gff-attribute '=ponga'"])

    t.run('mc: run with GFF blacklist and options',
          mc + ['-o', P('mc'), '-p', 'merged', '-l', P('mc.log'), '-d',
                '-c', '300000', '-e', '300', '-m', '3', '-b', 'chrM',
                '-b', 'chrY', '-B', P('black.gtf'), '-P', '10', '-T', 'gene',
                '-A', 'gene_type=processed_pseudogene', '-N', 'gene_name',
                '-x', '100000', '-g', '1', '--near-gene-distance=3', '-D', '20000',
                '-t', '2', '-Q', '1'] + db,
          expect=['merge-call summary', '--blacklist-region=', '--max-tsd-del=20000',
                  '--near-gene-distance=3',
                  '--gff-attribute=', '--reference-file=', 'Predicted sequence'])
    t.run('mc: run with --cram-reference',
          mc + ['-o', P('mc_cr'), '-R', P('ref.fa')] + db,
          expect=['merge-call summary', "--cram-reference='%s'" % P('ref.fa')])
    t.run('mc: run with BED blacklist, two databases',
          mc + ['-o', P('mc2'), '-B', P('black.bed')] + db + [P('ps2/out.db')],
          expect=['Databases                2', 'Check the alignment files of the 2 databases',
                  'Checked 2 alignment files in'])
    # The samples by name, not by path nor by database.
    # Two 'ponga1', from other directories, are told apart
    # by them: 'b/ponga1' and 'c/ponga1'
    for d in ('a', 'b', 'c'):
        os.makedirs(P('order/' + d), exist_ok=True)
    shutil.copy(P('sim.sam'), P('order/a/ponga2.sam'))
    shutil.copy(P('sim.sam'), P('order/b/ponga1.sam'))
    shutil.copy(P('sim.sam'), P('order/c/ponga1.sam'))
    t.run('mc: samples sorted by name at the summary',
          mc + ['-o', P('mc_order')] + ref
          + [db_with_source(P('ps/sim.db'), P('order_a.db'), P('order/a/ponga2.sam')),
             db_with_source(P('ps/sim.db'), P('order_c.db'), P('order/c/ponga1.sam')),
             db_with_source(P('ps/sim.db'), P('order_b.db'), P('order/b/ponga1.sam'))],
          expect=['   b/ponga1                 1\n   c/ponga1                 1\n'
                  '   ponga2                   1\n',
                  "'%s' at the VCF" % 'b/ponga1'])
    shutil.copy(P('ps/sim.db'), P('inplace.db'))
    with open(P('dbs.txt'), 'w') as fp:
        fp.write(P('inplace.db') + '\n')
    t.run('mc: run in place from a list, quiet',
          mc + ['-I', '-q', '-l', P('mc3.log'), '-i', P('dbs.txt')] + ref,
          absent=['summary'])
    shutil.copy(P('ps/sim.db'), P('inplace1.db'))
    t.run('mc: run in place, one database',
          mc + ['-I', P('inplace1.db')] + ref,
          expect=['Databases                1'])
    shutil.copy(P('ps/sim.db'), P('inplace2.db'))
    t.run('mc: run in place, two databases',
          mc + ['-I', P('inplace2.db'), P('ps2/out.db')] + ref,
          expect=['Databases                2', 'Check the alignment files of the 2 databases',
                  'Checked 2 alignment files in'])
    # The output database of --in-place: Its alignment files checked too
    t.run('mc: run in place, alignment file of the output not found',
          mc + ['-I', db_with_source(P('ps/sim.db'), P('inplace_gone.db'), P('sim_gone.sam')),
                P('ps2/out.db')] + ref,
          rc=FAIL, expect=["alignment file '%s' of the database '%s': No such file"
                           % (P('sim_gone.sam'), P('inplace_gone.db'))])
    t.run('mc: the same sample twice', mc + ['-o', P('mc5')] + db
          + [P('ps3/out.db')], rc=-6,
          expect=['is in both', 'Merge each sample only once'])
    t.run('mc: the same database by two paths',
          mc + ['-o', P('mc6')] + db + [os.path.join(t.d, '.', 'ps', 'sim.db'),
                P('ps2/out.db')],
          expect=['Merge it only once', 'Databases                2'])
    t.run('mc: no cluster', mc + ['-o', P('mc4'), '-m', '1000'] + db,
          expect=['No cluster found'])

    # ================= make-vcf
    vcf = ['make-vcf']
    mdb = ref + [P('mc/merged.db')]

    t.run('vcf: usage', vcf, expect=['Usage: sider make-vcf'])
    t.run('vcf: help', vcf + ['-h'], expect=['Filter Options:'])
    t.run('vcf: invalid option', vcf + ['--ponga'], rc=FAIL)
    t.run('vcf: database not found', vcf + ['ponga.db'], rc=FAIL,
          expect=["SQLite3 database file 'ponga.db': No such file"])
    t.run('vcf: no reference', vcf + [P('mc/merged.db')], rc=FAIL,
          expect=['Missing reference genome (--reference-file)'])
    t.run('vcf: reference not found', vcf + ['-r', 'ponga.fa', P('mc/merged.db')],
          rc=FAIL, expect=["--reference-file 'ponga.fa': No such file"])
    t.run('vcf: no database', vcf + ref, rc=FAIL,
          expect=['Missing SQLite3 database', 'make-vcf --help'])
    t.run('vcf: two databases', vcf + mdb + [P('ps/sim.db')], rc=FAIL,
          expect=['Too many arguments: Pass only one SQLite3 database'])
    t.run('vcf: not a sideRETRO database', vcf + ref + [P('genes.gtf')], rc=FAIL,
          expect=["SQLite3 database file '%s': Not a sideRETRO database" % P('genes.gtf')])
    t.run('vcf: reference not FASTA', vcf + ['-r', P('genes.gtf'), P('mc/merged.db')],
          rc=FAIL, expect=["--reference-file '%s': Not a FASTA file" % P('genes.gtf')])
    t.run('vcf: reference of another genome',
          vcf + ['-o', P('vcf3'), '-r', P('other.fa'), P('mc/merged.db')], rc=ABORT,
          expect=['None of the 1 chromosomes of the retrocopies',
                  'Is it the reference genome of the alignments?'])
    t.run('vcf: database from process-sample',
          vcf + ref + ['-o', P('vcf4'), P('ps/sim.db')],
          expect=["No retrocopy at the database '%s'" % P('ps/sim.db'),
                  "run 'merge-call' on it first"])
    t.run('vcf: near-gene-dist', vcf + ['-n', '-1'] + mdb, rc=FAIL,
          expect=['--near-gene-dist must be'])
    t.run('vcf: orientation-error', vcf + ['-e', '-1'] + mdb, rc=FAIL,
          expect=['--orientation-error must be'])
    t.run('vcf: min-qual', vcf + ['-L', '-1'] + mdb, rc=FAIL,
          expect=['--min-qual must be'])
    t.run('vcf: min-mapq', vcf + ['-Q', '-1'] + mdb, rc=FAIL,
          expect=['--min-mapq must be'])
    t.run('vcf: min-sr', vcf + ['-S', '-1'] + mdb, rc=FAIL,
          expect=['--min-sr must be'])
    t.run('vcf: max-tsd', vcf + ['-T', '0'] + mdb, rc=FAIL,
          expect=['--max-tsd must be greater or equal to --min-tsd'])
    t.run('vcf: min-tsd', vcf + ['-t', '0'] + mdb, rc=FAIL,
          expect=['--min-tsd must be greater or equal to 1'])
    t.run('vcf: min-tsd above max-tsd', vcf + ['-t', '30'] + mdb, rc=FAIL,
          expect=['--max-tsd must be greater or equal to --min-tsd'])
    t.run('vcf: removed min-breakpoints', vcf + ['--min-breakpoints=1'] + mdb,
          rc=FAIL)
    t.run('vcf: primer-flank', vcf + ['-f', '0'] + mdb, rc=FAIL,
          expect=['--primer-flank must be'])
    t.run('vcf: min-ir', vcf + ['-i', '0'] + mdb, rc=FAIL,
          expect=['--min-ir must be'])
    t.run('vcf: min-pgmates', vcf + ['-m', '-1'] + mdb, rc=FAIL,
          expect=['--min-pgmates must be greater or equal to 0'])
    t.run('vcf: primary-chr', vcf + ['-P', '(chr'] + mdb, rc=FAIL,
          expect=["--primary-chr '(chr': Invalid regular expression"])
    t.run('vcf: unknown filter', vcf + ['-x', 'Ponga'] + mdb, rc=FAIL,
          expect=["--no-filter 'Ponga': Unknown filter"])

    t.run('vcf: run with options',
          vcf + ['-o', P('vcf'), '-p', 'sim', '-l', P('vcf.log'), '-d',
                 '-n', '5000', '-e', '0.1', '-L', '10',
                 '-Q', '10', '-S', '2', '-t', '4', '-T', '30', '-x', 'TSDOutlier',
                 '-x', 'LowQual', '-x', 'OneBreakpoint', '-x', 'NoHallmark',
                 '-P', '^chr', '-m', '2', '-f', '50', '-i', '3'] + mdb,
          expect=['make-vcf summary', 'PASS', '--no-filter=TSDOutlier',
                  '--no-filter=OneBreakpoint', '--no-filter=NoHallmark',
                  '--min-sr=2', '--min-tsd=4', "--primary-chr='^chr'",
                  '--min-pgmates=2',
                  '--max-tsd=30',
                  '--primer-flank=50', '--min-ir=3', '--reference-file=',
                  'sim.primer.fa'])
    t.run('vcf: run quiet with log',
          vcf + ['-o', P('vcf2'), '-q', '-l', P('vcf2.log')] + mdb,
          absent=['summary'])

    with open(P('normal.sam'), 'w') as fp:
        fp.write('@SQ\tSN:chr1\tLN:20000\n'
                 'N1\t99\tchr1\t1\t60\t10M\t=\t20\t29\tATCGATCGAT\t~~~~~~~~~~\n'
                 'N1\t147\tchr1\t20\t60\t10M\t=\t1\t-29\tAAAGGGCCCT\t~~~~~~~~~~\n')
    t.run('ps: two files', ps + ann + ['-o', P('ps6'), P('sim.sam'), P('normal.sam')],
          expect=['Total', 'No abnormal alignment found out of 2'])
    t.run('ps: no abnormal alignment', ps + ann + ['-o', P('ps7'), P('normal.sam')],
          expect=['No abnormal alignment was found: No retrocopy can be called'])
    with open(P('intergenic.sam'), 'w') as fp:
        fp.write('@SQ\tSN:chr1\tLN:20000\n@SQ\tSN:chr2\tLN:10000\n'
                 'X1\t97\tchr1\t500\t60\t10M\tchr2\t9000\t0\tATCGATCGAT\t~~~~~~~~~~\n'
                 'X1\t145\tchr2\t9000\t60\t10M\tchr1\t500\t0\tAAAGGGCCCT\t~~~~~~~~~~\n')
    t.run('ps: abnormal, but no exon', ps + ann + ['-o', P('ps8'), P('intergenic.sam')],
          expect=['Stored                   0 alignments',
                  'No abnormal fragment overlaps an exon: No retrocopy can be called'])

    # ================= remote alignment file (a local HTTP server)
    www = P('www')
    os.makedirs(www)
    shutil.copy(P('sim.sam'), os.path.join(www, 'remote.sam'))
    shutil.copy(P('sim.sam'), os.path.join(www, 'plain'))
    server, port = start_http_server(www)
    url = 'http://127.0.0.1:%d/remote.sam' % port
    before = set(os.listdir(t.d))

    try:
        # As a signed URL: The sample is named without the query
        t.run('remote: process-sample, signed URL',
              ps + ann + ['-o', P('ps_url'), url + '?X-Amz-Signature=ponga'],
              expect=['process-sample summary', '  remote.sam            '])
        t.run('remote: merge-call, signed URL without index',
              mc + ref + ['-o', P('mc_url'), P('ps_url/out.db')],
              expect=['merge-call summary',
                      "A signed URL needs the URL of its index, as 'data##idx##index'"])
        t.run('remote: make-vcf, sample name',
              vcf + ref + ['-o', P('vcf_url'), P('mc_url/out.db')],
              expect=['make-vcf summary'])
        with open(P('vcf_url/out.vcf')) as fp:
            chrom = [l for l in fp if l.startswith('#CHROM')][0]
        t.run('remote: VCF sample column', ['-V'],
              expect=['sideRETRO'] if chrom.rstrip('\n').endswith('\tremote')
              else ['sample column %r' % chrom])
        # No extension: Both names of the index are the same
        t.run('remote: process-sample, no extension',
              ps + ann + ['-o', P('ps_url3'), url.replace('remote.sam', 'plain')],
              expect=['process-sample summary'])
        t.run('remote: merge-call, no index',
              mc + ref + ['-o', P('mc_url3'), P('ps_url3/out.db')],
              expect=['merge-call summary', 'Read the whole remote file (much slower)'],
              absent=['A signed URL'])
        # Only the retries of sideRETRO, without waiting
        retry_fast = {'HTS_RETRY_MAX': '0', 'SIDER_RETRY_DELAY': '100'}

        # An index that exists, but the server is always busy: At
        # the validation, not hours reading the whole file
        shutil.copy(P('sim.sam'), os.path.join(www, 'busy.sam'))
        open(os.path.join(www, 'busy.sam.csi'), 'w').close()
        with open(os.path.join(www, 'busy.sam.csi.status'), 'w') as fp:
            fp.write('503 -1')
        busy = url.replace('remote.sam', 'busy.sam')
        t.run('remote: merge-call, index failed to be read',
              mc + ref + ['-o', P('mc_busy'),
                          db_with_source(P('ps_url3/out.db'), P('busy.db'), busy)],
              rc=FAIL, env=retry_fast,
              expect=["alignment file '%s' of the database '%s': Failed to read its "
                      "index: Device or resource busy" % (busy, P('busy.db')),
                      "Failed to read '%s.csi': Device or resource busy: Try again "
                      "in 0.2s (2/2)" % busy])
        # A remote reference: htslib cannot create its index there
        shutil.copy(P('ref.fa'), os.path.join(www, 'ref.fa'))
        ref_url = url.replace('remote.sam', 'ref.fa')
        t.run('remote: merge-call, cram-reference without index',
              mc + ['-o', P('mc_ref_url'), '-R', ref_url, P('ps_url3/out.db')],
              rc=FAIL, expect=["--cram-reference '%s': No index '%s.fai': htslib "
                               "cannot create it beside a remote FASTA" % (ref_url, ref_url)])
        t.run('remote: alignment URL not found',
              ps + ann + ['-o', P('ps_url2'), url + '.missing'], rc=FAIL,
              expect=["alignment file '%s.missing': No such file or directory" % url])
    finally:
        server.shutdown()
        server.server_close()

    # htslib saves no index at the working dir
    t.run('remote: nothing at the working dir', ['-V'],
          expect=['sideRETRO'] if set(os.listdir(t.d)) - before
          <= {'ps_url', 'mc_url', 'vcf_url', 'ps_url3', 'mc_url3', 'busy.db', 'mc_busy'}
          else ['new files %r' % (set(os.listdir(t.d)) - before)])

    # The index given as 'data##idx##index': The data part
    # is checked, and names the sample
    t.run('ps: alignment with ##idx##',
          ps + ann + ['-o', P('ps_idx'), P('sim.sam') + '##idx##' + P('ponga.bai')],
          expect=['process-sample summary', '  sim.sam               '])

    # ================= quiet without log: --silent
    t.run('ps: silent', ps + ann + ['-o', P('ps5'), '--silent'] + sam,
          absent=['INFO'])


if __name__ == '__main__':
    sys.exit(main())
