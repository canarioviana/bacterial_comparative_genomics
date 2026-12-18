#!/usr/bin/env python3
"""
Turn per-sample RGI outputs into two genome x gene matrices.

Usage : run with no arguments from the directory that holds 5_rgi/, or pass
        the tables explicitly.
Input : 5_rgi/<sample>.tsv  (one RGI 'main' table per genome; the genome name is
        the file name without its extension)
Output: 5_rgi_identity.tsv  (cell = Best_Identities)
        5_rgi_proteins.tsv  (cell = ORF_ID, reduced to the bare identifier)

Columns are the non-redundant values of Best_Hit_ARO. Absent gene = empty cell.
If a genome hits the same ARO more than once, the identity cell keeps the
highest value and the protein cell keeps every ORF_ID, joined by ';'.

Four annotation rows are appended at the bottom of each matrix:

    AMR Gene Family      value of 'AMR Gene Family' for that gene
    Drug Class           value of 'Drug Class' for that gene
    Resistance Mechanism value of 'Resistance Mechanism' for that gene
    Genomes with hit     number of genomes with a non-empty cell in that column

If a gene carries more than one distinct annotation across genomes, the values
are joined by ' | ', because 'Drug Class' already uses ';' internally.

ORF_ID handling: the description after the first whitespace is dropped, then
NCBI/BLAST database prefixes are skipped, so

    WP_246815923.1 MULTISPECIES: VanW family protein  -> WP_246815923.1
    V5D93_07760 chloramphenicol efflux transporter    -> V5D93_07760
    lcl|NZ_CP012345.1_prot_WP_999999.1_42 product     -> NZ_CP012345.1_prot_WP_999999.1_42
    gnl|MYDB|ABC_00120 product                        -> ABC_00120
    gi|12345|ref|WP_000123.1|                         -> WP_000123.1
    sp|P12345|NAME_SPECIES                            -> P12345
"""

import argparse
import csv
import glob
import os
import re
import sys

REQUIRED = ("Best_Hit_ARO", "Best_Identities", "ORF_ID")

# Annotation rows appended at the bottom of each matrix, in this order.
ANNOTATION_COLUMNS = ("AMR Gene Family", "Drug Class", "Resistance Mechanism")
COUNT_LABEL = "Genomes with hit"

# 'Drug Class' already uses ';', so distinct values are joined by something else.
JOIN = " | "

# NCBI/BLAST deflines put the accession after a database prefix.
DB_PREFIXES = {"lcl", "gnl", "ref", "gb", "emb", "dbj", "sp", "tr",
               "pir", "prf", "pdb", "pat", "bbs", "gi", "tpg", "tpe", "tpd"}

# 'gnl' is followed by an arbitrary database name, so the accession sits two
# fields later instead of one.
DOUBLE_FIELD_PREFIXES = {"gnl"}


def strip_db_prefix(token):
    """Return the bare identifier from a '|'-delimited NCBI/BLAST defline token.

    Takes the field following the LAST recognised database prefix, which handles
    both 'ref|ACC|' and the older 'gi|NNN|ref|ACC|'. Falls back to the first
    field when no prefix is recognised.
    """
    fields = token.split("|")
    if len(fields) == 1:
        return token

    last = None
    for i, field in enumerate(fields):
        if field.lower() in DB_PREFIXES:
            last = i
    if last is None:
        return fields[0]

    offset = 2 if fields[last].lower() in DOUBLE_FIELD_PREFIXES else 1
    candidate = fields[last + offset] if last + offset < len(fields) else ""
    return candidate or fields[0]


def clean_orf(orf):
    """Drop the description, then drop any database prefix."""
    token = orf.split()[0] if orf.split() else orf
    return strip_db_prefix(token)


def natural_key(text):
    """Sort so that 32 < 20KM1400 reads sensibly and IHP2 < IHP10."""
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", text)]


def sample_name(path, strip_suffix=""):
    name = os.path.splitext(os.path.basename(path))[0]
    if strip_suffix and name.endswith(strip_suffix) and name != strip_suffix:
        name = name[: -len(strip_suffix)]
    return name


def read_table(path, annotation_columns):
    """Yield (aro, identity, orf_id, annotation) from one RGI table.

    'annotation' maps each requested column to its value on that row. Blank
    rows are skipped.
    """
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return
        wanted = REQUIRED + tuple(annotation_columns)
        missing = [c for c in wanted if c not in reader.fieldnames]
        if missing:
            sys.exit(f"{path}: missing column(s): {', '.join(missing)}")
        for row in reader:
            aro = (row.get("Best_Hit_ARO") or "").strip()
            if not aro:
                continue  # blank separator line
            yield (aro,
                   (row.get("Best_Identities") or "").strip(),
                   (row.get("ORF_ID") or "").strip(),
                   {c: (row.get(c) or "").strip() for c in annotation_columns})


def write_matrix(path, genomes, genes, cells, na, annotation, annotation_columns,
                 count_label):
    """Write the matrix, then the annotation rows and the per-gene genome count."""
    counts = [sum(1 for g in genomes if cells[g].get(gene, na) not in ("", na))
              for gene in genes]

    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Genome"] + genes)
        for g in genomes:
            w.writerow([g] + [cells[g].get(gene, na) for gene in genes])
        for column in annotation_columns:
            w.writerow([column] + [JOIN.join(annotation.get(gene, {}).get(column, []))
                                   for gene in genes])
        w.writerow([count_label] + [str(n) for n in counts])


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="*", metavar="FILE",
                    help="RGI tables (default: every .tsv/.txt in 5_rgi/)")
    ap.add_argument("--strip-suffix", metavar="TEXT", default="",
                    help="drop TEXT from the end of each genome name, e.g. _rgi")
    ap.add_argument("--identity-out", default="5_rgi_identity.tsv")
    ap.add_argument("--proteins-out", default="5_rgi_proteins.tsv")
    ap.add_argument("--na-value", default="",
                    help="text written for an absent gene (default: empty cell); "
                         "it is not counted as a hit")
    ap.add_argument("--orf-full", action="store_true",
                    help="write ORF_ID verbatim, with description and prefixes")
    ap.add_argument("--keep-db-prefix", action="store_true",
                    help="cut at the first space or '|' only, without skipping prefixes")
    ap.add_argument("--sort-genes", choices=("name", "prevalence"), default="name",
                    help="column order (default: name)")
    ap.add_argument("--annotation-columns", nargs="*", metavar="NAME",
                    default=list(ANNOTATION_COLUMNS),
                    help="RGI columns appended as rows, in order "
                         f"(default: {', '.join(ANNOTATION_COLUMNS)}); "
                         "pass none to append only the count row")
    ap.add_argument("--count-label", default=COUNT_LABEL,
                    help=f"label of the count row (default: {COUNT_LABEL})")
    args = ap.parse_args()

    # With no arguments, take the project layout: 5_rgi/<sample>.tsv
    inputs = args.inputs
    if not inputs:
        for pattern in ("*.tsv", "*.txt"):
            inputs += sorted(glob.glob(os.path.join("5_rgi", pattern)))
    if not inputs:
        sys.exit("No input files: pass them as arguments, or run this from the "
                 "directory that holds 5_rgi/.")

    annotation_columns = tuple(args.annotation_columns)

    identity = {}   # genome -> gene -> best identity (float, for comparison)
    proteins = {}   # genome -> gene -> list of ORF_IDs
    annotation = {}  # gene -> column -> list of distinct values
    genomes = []
    genes = set()
    rewrites = {}   # original -> result, for reporting

    for path in inputs:
        genome = sample_name(path, args.strip_suffix)
        if genome in identity:
            sys.exit(f"Duplicate genome name '{genome}' (two files with the same stem).")
        genomes.append(genome)
        identity[genome] = {}
        proteins[genome] = {}

        for aro, ident, orf, row_annotation in read_table(path, annotation_columns):
            genes.add(aro)

            # Annotation: collect the distinct values seen across all genomes.
            entry = annotation.setdefault(aro, {c: [] for c in annotation_columns})
            for column in annotation_columns:
                value = row_annotation[column]
                if value and value not in entry[column]:
                    entry[column].append(value)

            # Identity: keep the highest value if the ARO is hit more than once.
            try:
                value = float(ident)
            except ValueError:
                value = None
            if value is not None:
                previous = identity[genome].get(aro)
                if previous is None or value > previous:
                    identity[genome][aro] = value
            else:
                identity[genome].setdefault(aro, None)

            if orf and not args.orf_full:
                if args.keep_db_prefix:
                    orf = re.split(r"[\s|]", orf, maxsplit=1)[0]
                else:
                    original = orf
                    orf = clean_orf(orf)
                    if "|" in original.split()[0]:
                        rewrites[original.split()[0]] = orf

            bucket = proteins[genome].setdefault(aro, [])
            if orf and orf not in bucket:
                bucket.append(orf)

    if not genes:
        sys.exit("No hits found in the input files.")

    gene_list = sorted(genes, key=natural_key)
    if args.sort_genes == "prevalence":
        prevalence = {g: sum(1 for gen in genomes if g in proteins[gen]) for g in gene_list}
        gene_list.sort(key=lambda g: (-prevalence[g], natural_key(g)))

    genome_list = sorted(genomes, key=natural_key)

    ident_cells = {g: {k: ("" if v is None else f"{v:g}") for k, v in identity[g].items()}
                   for g in genome_list}
    prot_cells = {g: {k: ";".join(v) for k, v in proteins[g].items()}
                  for g in genome_list}

    write_matrix(args.identity_out, genome_list, gene_list, ident_cells,
                 args.na_value, annotation, annotation_columns, args.count_label)
    write_matrix(args.proteins_out, genome_list, gene_list, prot_cells,
                 args.na_value, annotation, annotation_columns, args.count_label)

    print(f"{len(genome_list)} genomes x {len(gene_list)} genes", file=sys.stderr)
    print(f"wrote {args.identity_out} and {args.proteins_out}", file=sys.stderr)

    for original, result in list(rewrites.items())[:5]:
        print(f"note: stripped database prefix: '{original}' -> '{result}'", file=sys.stderr)
    if len(rewrites) > 5:
        print(f"note: ... and {len(rewrites) - 5} more", file=sys.stderr)

    for g in genome_list:
        for k, v in proteins[g].items():
            if len(v) > 1:
                print(f"note: {g} has {len(v)} hits to '{k}' ({';'.join(v)})",
                      file=sys.stderr)

    # Report genes whose annotation is not the same across all genomes
    for gene in gene_list:
        for column in annotation_columns:
            values = annotation.get(gene, {}).get(column, [])
            if len(values) > 1:
                print(f"note: '{gene}' has {len(values)} distinct values for "
                      f"{column}: {JOIN.join(values)}", file=sys.stderr)


if __name__ == "__main__":
    main()
