#!/usr/bin/env python3
"""Download selected INPHARED genome files from a public CLIMB S3 bucket.

Anonymous S3 GetObject only (no credentials or ListBucket permission needed).
By default, merge downloaded records into one *local* file per format.
Use --individual to save one file per accession and format instead.

Supported logical formats: fna, ffn, faa, gbf (also searches .gbk), gff.
For each accession and format, search for <accession>.<extension> then .gz.

GFF merger writes a single ##gff-version 3 header, retains feature lines,
comments and other directives, but skips embedded ##FASTA sections. GFF
sequence-region directives are kept; repeated GFF headers are removed.
"""
import argparse
import csv
import gzip
import io
import os
import shutil
import tempfile
from pathlib import Path

import boto3
from Bio import SeqIO
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import ClientError
from tqdm import tqdm

FORMATS = ('fna', 'ffn', 'faa', 'gbf', 'gff')
EXTENSIONS = {'fna': ('.fna',), 'ffn': ('.ffn',), 'faa': ('.faa',),
              'gbf': ('.gbf', '.gbk'), 'gff': ('.gff', '.gff3')}


def read_accessions(filename, column):
    with open(filename, encoding='utf-8-sig', newline='') as f:
        first = f.readline()
        f.seek(0)
        sep = '\t' if '\t' in first else (',' if ',' in first else None)
        if sep:
            reader = csv.DictReader(f, delimiter=sep)
            if not reader.fieldnames or column not in reader.fieldnames:
                raise ValueError(f'Column {column!r} not found in {filename}')
            accs = [(row.get(column) or '').strip() for row in reader]
        else:
            accs = [line.strip() for line in f if line.strip() != column]
    for accession in accs:
        if accession and ('/' in accession or '\\' in accession or accession in ('.', '..')):
            raise ValueError(f'Invalid accession: {accession!r}')
    return list(dict.fromkeys(a for a in accs if a))


def parse_s3_path(uri):
    if not uri.startswith('s3://'):
        raise ValueError('--s3-path must start with s3://')
    bucket, _, prefix = uri[5:].partition('/')
    if not bucket:
        raise ValueError('No bucket in --s3-path')
    return bucket, prefix.rstrip('/') + '/' if prefix else ''


def is_not_found(exc):
    err = exc.response.get('Error', {})
    return (str(err.get('Code')) in ('404', 'NoSuchKey', 'NotFound')
            or exc.response.get('ResponseMetadata', {}).get('HTTPStatusCode') == 404)


def candidate_keys(prefix, accession, fmt):
    # Look for uncompressed files first, then compressed equivalents.
    for suffix in EXTENSIONS[fmt]:
        for compression in ('', '.gz'):
            yield f'{prefix}{accession}{suffix}{compression}'


def parse_gff(src, dest):
    """Write features/directives from one GFF, omitting per-file version and FASTA.

    Returns the count of data feature lines. Requires a non-empty source.
    """
    n = 0
    seen = False
    for line in src:
        if not line.strip():
            continue
        seen = True
        if line.startswith('##FASTA'):
            break
        if line.startswith('##gff-version'):
            continue
        dest.write(line if line.endswith('\n') else line + '\n')
        if not line.startswith('#'):
            n += 1
    if not seen:
        raise ValueError('GFF file is empty')
    return n


def write_parsed_stream(body, key, fmt, dest):
    raw = gzip.GzipFile(fileobj=body) if key.endswith('.gz') else body
    with io.TextIOWrapper(raw, encoding='utf-8') as src:
        if fmt == 'gff':
            return parse_gff(src, dest)
        if fmt == 'gbf':
            count = 0
            for record in SeqIO.parse(src, 'genbank'):
                SeqIO.write(record, dest, 'genbank')
                count += 1
        else:
            count = 0
            for record in SeqIO.parse(src, 'fasta'):
                SeqIO.write(record, dest, 'fasta')
                count += 1
    if count == 0:
        raise ValueError('No sequence records found')
    return count


def retrieve_one(s3, bucket, prefix, accession, fmt, max_memory_mb=32):
    """Retrieve and parse one accession into a spooled temp file.

    Returns (buffer, record_count, key) or (None, None, None) for absent objects.
    Caller owns the returned buffer and must close it. Keeping each accession
    in a buffer ensures failed downloads cannot contaminate merged output.
    """
    for key in candidate_keys(prefix, accession, fmt):
        try:
            body = s3.get_object(Bucket=bucket, Key=key)['Body']
        except ClientError as exc:
            if is_not_found(exc):
                continue
            raise RuntimeError(f'Cannot read s3://{bucket}/{key}: {exc}') from exc
        tmp = tempfile.SpooledTemporaryFile(mode='w+t', max_size=max_memory_mb * 1024 * 1024,
                                            encoding='utf-8', newline='')
        try:
            with body:
                count = write_parsed_stream(body, key, fmt, tmp)
            tmp.seek(0)
            return tmp, count, key
        except Exception:
            tmp.close()
            raise
    return None, None, None


def main():
    parser = argparse.ArgumentParser(
        description='Download selected genome files anonymously from public CLIMB S3. '
                    'Default: merge into a separate LOCAL output per format. '
                    'Use --individual for accession-specific files.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-i', '--input', required=True,
                        help='TSV/CSV with Accession column, or one accession per line')
    parser.add_argument('-s', '--s3-path', default='s3://millardlab-inphared/GenomesDB/',
                        help='Bucket and flat object prefix')
    parser.add_argument('--endpoint-url', default=os.environ.get('AWS_ENDPOINT_URL_S3',
                        'https://s3.climb.ac.uk'), help='S3-compatible endpoint')
    parser.add_argument('--column', default='Accession', help='Name of accession column')
    parser.add_argument('-f', '--formats', nargs='+', choices=FORMATS, default=['fna'],
                        help='One or more file formats; gbf also finds gbk; for all: -f fna ffn faa gbf gff')
    parser.add_argument('--individual', action='store_true',
                        help='Save accession-specific files instead of merging per format')
    parser.add_argument('-o', '--output-dir', default='.',
                        help='Directory for all LOCAL output and reports')
    parser.add_argument('--prefix', default='INPHARED_merged',
                        help='Prefix for merged output filenames, e.g. INPHARED_merged.fna')
    parser.add_argument('--missing-output', default='missing_accessions.tsv',
                        help='Report basename with missing accession/format combinations')
    parser.add_argument('--failed-output', default='failed_accessions.tsv',
                        help='Report basename for failures')
    args = parser.parse_args()

    bucket, key_prefix = parse_s3_path(args.s3_path)
    formats = list(dict.fromkeys(args.formats))
    accessions = read_accessions(args.input, args.column)
    output_dir = Path(args.output_dir).expanduser()
    output_dir.mkdir(parents=True, exist_ok=True)
    s3 = boto3.client('s3', endpoint_url=args.endpoint_url,
                      config=Config(signature_version=UNSIGNED,
                                    retries={'max_attempts': 10, 'mode': 'standard'},
                                    s3={'addressing_style': 'path'}))

    print(f'Accessions requested: {len(accessions)}')
    print(f'Formats: {", ".join(formats)}')
    print(f'Mode: {"individual" if args.individual else "merged by format"}')
    print(f'Anonymous S3 GET: {args.s3_path} via {args.endpoint_url}')
    print(f'Local output directory: {output_dir.resolve()}')

    # Create each merged file once; outputs for different formats remain separate.
    merged = {}
    missing, failed = [], []
    counts = {f: 0 for f in formats}
    entries = {f: 0 for f in formats}
    try:
        if not args.individual:
            for fmt in formats:
                filename = output_dir / f'{args.prefix}.{fmt}'
                merged[fmt] = open(filename, 'w', encoding='utf-8', newline='')
                if fmt == 'gff':
                    merged[fmt].write('##gff-version 3\n')

        for accession in tqdm(accessions, desc='Downloading', unit='accession'):
            for fmt in formats:
                try:
                    tmp, count, key = retrieve_one(s3, bucket, key_prefix, accession, fmt)
                    if tmp is None:
                        missing.append((accession, fmt))
                        continue
                    with tmp:
                        if args.individual:
                            dest = output_dir / f'{accession}.{fmt}'
                            # Temporary pathname prevents partially written final files.
                            fd, temp_name = tempfile.mkstemp(prefix=f'.{accession}.{fmt}.',
                                                               suffix='.tmp', dir=output_dir)
                            try:
                                with os.fdopen(fd, 'w', encoding='utf-8', newline='') as out:
                                    if fmt == 'gff':
                                        out.write('##gff-version 3\n')
                                    shutil.copyfileobj(tmp, out, length=1024 * 1024)
                                os.replace(temp_name, dest)
                            finally:
                                if os.path.exists(temp_name):
                                    os.unlink(temp_name)
                        else:
                            shutil.copyfileobj(tmp, merged[fmt], length=1024 * 1024)
                    counts[fmt] += 1
                    entries[fmt] += count
                except Exception as exc:
                    failed.append((accession, fmt, str(exc)))
                    tqdm.write(f'[ERROR] {accession} ({fmt}): {exc}')
    finally:
        for handle in merged.values():
            handle.close()

    with open(output_dir / args.missing_output, 'w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['Accession', 'Format'])
        writer.writerows(missing)
    with open(output_dir / args.failed_output, 'w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['Accession', 'Format', 'Error'])
        writer.writerows(failed)

    print('\n===== SUMMARY =====')
    for fmt in formats:
        print(f'{fmt}: {counts[fmt]} accession files, {entries[fmt]} records/features')
    print(f'Missing accession/format pairs: {len(missing)}')
    print(f'Failed accession/format pairs: {len(failed)}')
    print(f'Missing report: {output_dir / args.missing_output}')
    print(f'Failed report: {output_dir / args.failed_output}')


if __name__ == '__main__':
    main()
