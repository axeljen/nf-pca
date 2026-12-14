#!/usr/bin/env python3
"""Concatenate ordered ANGSD gzip tables, retaining just one header."""

import argparse
import gzip
import shutil


def merge_tables(paths, output, require_sites=False):
    header = None
    sites = 0
    with gzip.open(output, "wt", encoding="utf-8") as destination:
        for path in paths:
            with gzip.open(path, "rt", encoding="utf-8") as source:
                current = next(source, None)
                if current is None:
                    raise ValueError(f"ANGSD table {path} is missing its header")
                if header is None:
                    header = current
                    destination.write(header)
                elif current != header:
                    raise ValueError(f"ANGSD table headers differ: {path}")
                first_site = next(source, None)
                if first_site is not None:
                    sites += 1
                    destination.write(first_site)
                    shutil.copyfileobj(source, destination)
    if header is None or (require_sites and not sites):
        raise ValueError("ANGSD produced no sites; check BAMs, selected scaffolds, and filters")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beagles", nargs="+", required=True)
    parser.add_argument("--frequencies", nargs="+", required=True)
    args = parser.parse_args()
    try:
        merge_tables(args.beagles, "angsd.beagle.gz", require_sites=True)
        merge_tables(args.frequencies, "angsd.mafs.gz")
    except ValueError as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
