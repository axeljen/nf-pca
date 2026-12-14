#!/usr/bin/env python3
"""Validate a scaffold/length file and create ordered ANGSD intervals."""

import argparse
from pathlib import Path


def read_genome(path):
    scaffolds = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.split()
            if len(fields) != 2 or not fields[1].isdigit() or int(fields[1]) < 1:
                raise ValueError(f"{path}: expected scaffold<TAB>positive length")
            scaffold, length = fields[0], int(fields[1])
            if ":" in scaffold or scaffold in scaffolds:
                raise ValueError(f"{path}: duplicate scaffold or unsupported ':' in {scaffold}")
            scaffolds[scaffold] = length
    if not scaffolds:
        raise ValueError(f"{path}: genome file is empty")
    return scaffolds


def chunk_regions(scaffolds, chunk_size):
    chunk = []
    bases = 0
    for scaffold, length in scaffolds.items():
        start = 1
        while start <= length:
            end = min(length, start + chunk_size - bases - 1) if chunk_size else length
            chunk.append(f"{scaffold}:{start}-{end}")
            bases += end - start + 1
            start = end + 1
            if chunk_size and bases == chunk_size:
                yield chunk
                chunk = []
                bases = 0
    if chunk:
        yield chunk


def prepare_regions(genome, chunk_size, reference_genome=None):
    if chunk_size < 0:
        raise ValueError("chunk_size must be nonnegative")
    scaffolds = read_genome(genome)
    if reference_genome:
        reference = read_genome(reference_genome)
        for scaffold, length in scaffolds.items():
            if reference.get(scaffold) != length:
                raise ValueError(f"Scaffold {scaffold} is absent from the reference or has a different length")
    directory = Path("chunks")
    directory.mkdir()
    for index, chunk in enumerate(chunk_regions(scaffolds, chunk_size)):
        (directory / f"{index}.regions").write_text("\n".join(chunk) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--reference-genome", type=Path)
    parser.add_argument("--chunk-size", type=int, required=True)
    args = parser.parse_args()
    try:
        prepare_regions(args.genome, args.chunk_size, args.reference_genome)
    except ValueError as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
