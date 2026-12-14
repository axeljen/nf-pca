#!/usr/bin/env python3
"""Validate sample metadata and preserve the source order used by PCA tools."""

import argparse
import csv
from pathlib import Path
import subprocess


def read_rows(path):
    with open(path, encoding="utf-8") as handle:
        return [
            line.rstrip("\r\n").split("\t")
            for line in handle
            if line.strip() and not line.lstrip().startswith("#")
        ]


def bam_sample(bam):
    try:
        result = subprocess.run(
            ["samtools", "view", "-H", str(bam)],
            check=True, capture_output=True, text=True,
        )
    except FileNotFoundError as exc:
        raise ValueError("samtools is required to read BAM read-group sample IDs") from exc
    except subprocess.CalledProcessError as exc:
        raise ValueError(f"Unable to read BAM header {bam}: {exc.stderr.strip()}") from exc
    samples = set()
    groups = 0
    for line in result.stdout.splitlines():
        if not line.startswith("@RG\t"):
            continue
        groups += 1
        values = [field[3:] for field in line.split("\t")[1:] if field.startswith("SM:")]
        if len(values) != 1 or not values[0].strip():
            raise ValueError(f"BAM {bam} has a read group without exactly one nonempty SM tag")
        samples.add(values[0])
    if not groups:
        raise ValueError(f"BAM {bam} has no read groups; an @RG SM tag is required")
    if len(samples) != 1:
        raise ValueError(f"BAM {bam} contains multiple read-group SM values: {', '.join(sorted(samples))}")
    return samples.pop()


def prepare_samples(bam_list=None, bam_base_dir=None, sample_list=None, popfile=None,
                    staged_bams=None):
    bams = {}
    if bam_list:
        rows = read_rows(bam_list)
        if rows and rows[0] == ["sample", "bam"]:
            rows = rows[1:]
        if staged_bams is not None and len(rows) != len(staged_bams):
            raise ValueError("Staged BAM count does not match BAM list")
        available = []
        for index, row in enumerate(rows):
            if len(row) not in (1, 2):
                raise ValueError("BAM list must contain a path or sample<TAB>path per line")
            bam = Path(row[-1])
            if bam.suffix not in (".bam", ".cram"):
                raise ValueError(f"Expected a .bam or .cram path, got: {bam}")
            if not bam.is_absolute():
                bam = Path(bam_base_dir) / bam
            sample = bam_sample(staged_bams[index] if staged_bams is not None else bam)
            if len(row) == 2 and row[0] != sample:
                raise ValueError(f"BAM list sample {row[0]} does not match read-group SM {sample} in {bam}")
            available.append(sample)
            bams[sample] = str(bam)
    else:
        rows = read_rows(sample_list)
        if any(len(row) != 1 for row in rows):
            raise ValueError("Sample names must not contain tabs")
        available = [row[0] for row in rows]

    if any(not sample or any(c.isspace() for c in sample) for sample in available):
        raise ValueError("Sample IDs must be nonempty and contain no whitespace")
    if len(set(available)) != len(available):
        raise ValueError("Duplicate sample IDs in input; each BAM must have a unique read-group SM")
    if len(set(bams.values())) != len(bams):
        raise ValueError("The same BAM path is assigned to multiple samples")

    populations = {}
    if popfile:
        rows = read_rows(popfile)
        if rows and rows[0] == ["sample", "pop"]:
            rows = rows[1:]
        if not rows:
            raise ValueError("Population file is empty")
        for row in rows:
            if len(row) != 2 or not all(field.strip() for field in row):
                raise ValueError("Population file requires sample<TAB>pop on every row")
            sample, population = row
            if sample in populations:
                raise ValueError(f"Duplicate sample in population file: {sample}")
            populations[sample] = population
        unknown = set(populations) - set(available)
        if unknown:
            raise ValueError(f"Population samples absent from input: {', '.join(sorted(unknown))}")

    selected = [s for s in available if not popfile or s in populations]
    if len(selected) < 3:
        raise ValueError("PCA requires at least three selected samples")
    return selected, populations, bams


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--bam-list")
    source.add_argument("--sample-list")
    parser.add_argument("--bam-base-dir", default=".")
    parser.add_argument("--staged-bams", nargs="*")
    parser.add_argument("--popfile")
    args = parser.parse_args()
    try:
        selected, populations, bams = prepare_samples(**vars(args))
    except ValueError as exc:
        parser.exit(1, f"Sample validation failed: {exc}\n")

    with open("samples.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "pop"])
        writer.writerows((s, populations.get(s, "")) for s in selected)
    with open("keep.txt", "w", encoding="utf-8") as handle:
        handle.write("#IID\n" + "\n".join(selected) + "\n")
    with open("selected_bams.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows((s, bams[s]) for s in selected if s in bams)


if __name__ == "__main__":
    main()
