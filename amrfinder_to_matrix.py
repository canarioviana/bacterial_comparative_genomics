#!/usr/bin/env python3
"""
Turn per-sample AMRFinderPlus outputs into two genome x gene matrices.

Usage : run with no arguments from the directory that holds 5_amrfinder/, or
        pass the tables explicitly.
Input : 5_amrfinder/<sample>.tsv  (one AMRFinderPlus table per genome)
Output: 5_amrfinder_identity.tsv  (cell = % Identity to reference)
        5_amrfinder_proteins.tsv  (cell = Protein id)

Columns are the non-redundant values of 'Element symbol'. Absent gene = empty
cell. If a genome carries the same element more than once, the identity cell
keeps the highest value and the protein cell keeps every Protein id, joined
by ';'.

Four annotation rows are appended at the bottom of each matrix:

    Element name      value of 'Element name' for that element
    Class             value of 'Class' for that element
    Subclass          value of 'Subclass' for that element
    Genomes with hit  number of genomes with a non-empty cell in that column

If an element carries more than one distinct annotation across genomes, the
values are joined by ' | '.

The genome name comes from the 'Name' column when AMRFinderPlus was run with
--name, otherwise from the file name without its extension.
"""

import argparse
import csv
import glob
import os
import re
import sys

GENE_COL = "Element symbol"
IDENT_COL = "% Identity to reference"
PROT_COL = "Protein id"
NAME_COL = "Name"

# Annotation rows appended at the bottom of each matrix, in this order.
ANNOTATION_COLUMNS = ("Element name", "Class", "Subclass")
COUNT_LABEL = "Genomes with hit"

# Joined with something other than ';', which AMRFinderPlus uses inside fields.
JOIN = " | "

# NCBI/BLAST deflines put the accession after a database prefix.
DB_PREFIXES = {"lcl", "gnl", "ref", "gb", "emb", "dbj", "sp", "tr",
               "pir", "prf", "pdb", "pat", "bbs", "gi", "tpg", "tpe", "tpd"}
DOUBLE_FIELD_PREFIXES = {"gnl"}


def strip_db_prefix(token):
    """Return the bare identifier from a '|'-delimited NCBI/BLAST defline token."""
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


def clean_id(value):
    """Drop any description, then drop any database prefix."""
    token = value.split()[0] if value.split() else value
    return strip_db_prefix(token)


def natural_key(text):
    """Sort so that 32 < 20KM1400 reads sensibly and IHP2 < IHP10."""
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", text)]


def file_genome(path, strip_suffix=""):
    name = os.path.splitext(os.path.basename(path))[0]
    if strip_suffix and name.endswith(strip_suffix) and name != strip_suffix:
        name = name[: -len(strip_suffix)]
    return name


def read_table(path, annotation_columns):
    """Yield (genome_from_name_col, symbol, identity, protein_id, annotation).

    'annotation' maps each requested column to its value on that row.
    """
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return
        wanted = (GENE_COL, IDENT_COL, PROT_COL) + tuple(annotation_columns)
        missing = [c for c in wanted if c not in reader.fieldnames]
        if missing:
            sys.exit(f"{path}: missing column(s): {', '.join(missing)}")
        for row in reader:
            symbol = (row.get(GENE_COL) or "").strip()
            if not symbol:
                continue  # blank trailing line
            yield ((row.get(NAME_COL) or "").strip(),
                   symbol,
                   (row.get(IDENT_COL) or "").strip(),
                   (row.get(PROT_COL) or "").strip(),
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
                    help="AMRFinderPlus tables (default: every .tsv/.txt in 5_amrfinder/)")
    ap.add_argument("--identity-out", default="5_amrfinder_identity.tsv")
    ap.add_argument("--proteins-out", default="5_amrfinder_proteins.tsv")
    ap.add_argument("--na-value", default="",
                    help="text written for an absent gene (default: empty cell)")
    ap.add_argument("--strip-suffix", metavar="TEXT", default="_amrfinder",
                    help="drop TEXT from the end of a genome name taken from the "
                         "file name (default: _amrfinder)")
    ap.add_argument("--genome-from-filename", action="store_true",
                    help="ignore the Name column and always use the file name")
    ap.add_argument("--protein-full", action="store_true",
                    help="write Protein id verbatim, with description and prefixes")
    ap.add_argument("--sort-genes", choices=("name", "prevalence"), default="name",
                    help="column order (default: name)")
    ap.add_argument("--annotation-columns", nargs="*", metavar="NAME",
                    default=list(ANNOTATION_COLUMNS),
                    help="AMRFinderPlus columns appended as rows, in order "
                         f"(default: {', '.join(ANNOTATION_COLUMNS)}); "
                         "pass none to append only the count row")
    ap.add_argument("--count-label", default=COUNT_LABEL,
                    help=f"label of the count row (default: {COUNT_LABEL})")
    args = ap.parse_args()

    annotation_columns = tuple(args.annotation_columns)

    inputs = args.inputs
    if not inputs:
        for pattern in ("*.tsv", "*.txt"):
            inputs += sorted(glob.glob(os.path.join("5_amrfinder", pattern)))
    if not inputs:
        sys.exit("No input files: pass them as arguments, or run this from the "
                 "directory that holds 5_amrfinder/.")

    identity = {}   # genome -> gene -> best identity (float)
    proteins = {}   # genome -> gene -> list of protein ids
    annotation = {}  # gene -> column -> list of distinct values
    genomes = []
    genes = set()
    empty_files = []

    for path in inputs:
        fallback = file_genome(path, args.strip_suffix)
        rows = list(read_table(path, annotation_columns))
        if not rows:
            # A genome with no AMR hits still belongs in the matrix, as an empty row.
            empty_files.append(fallback)
            genome = fallback
            if genome not in identity:
                genomes.append(genome)
                identity[genome] = {}
                proteins[genome] = {}
            continue

        for name_col, symbol, ident, protein, row_annotation in rows:
            genome = fallback if args.genome_from_filename else (name_col or fallback)
            if genome not in identity:
                genomes.append(genome)
                identity[genome] = {}
                proteins[genome] = {}
            genes.add(symbol)

            # Annotation: collect the distinct values seen across all genomes.
            entry = annotation.setdefault(symbol, {c: [] for c in annotation_columns})
            for column in annotation_columns:
                value = row_annotation[column]
                if value and value not in entry[column]:
                    entry[column].append(value)

            try:
                value = float(ident)
            except ValueError:
                value = None
            if value is not None:
                previous = identity[genome].get(symbol)
                if previous is None or value > previous:
                    identity[genome][symbol] = value
            else:
                identity[genome].setdefault(symbol, None)

            if protein and not args.protein_full:
                protein = clean_id(protein)
            bucket = proteins[genome].setdefault(symbol, [])
            if protein and protein not in bucket:
                bucket.append(protein)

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
    for g in empty_files:
        print(f"note: {g} has no AMR hits (empty row kept)", file=sys.stderr)
    for g in genome_list:
        for k, v in proteins[g].items():
            if len(v) > 1:
                print(f"note: {g} has {len(v)} hits to '{k}' ({';'.join(v)})",
                      file=sys.stderr)

    # Report elements whose annotation is not the same across all genomes
    for gene in gene_list:
        for column in annotation_columns:
            values = annotation.get(gene, {}).get(column, [])
            if len(values) > 1:
                print(f"note: '{gene}' has {len(values)} distinct values for "
                      f"{column}: {JOIN.join(values)}", file=sys.stderr)


if __name__ == "__main__":
    main()
