#!/usr/bin/env python3
"""Plot PCAngsd covariance or PLINK 2 eigenvectors with sample-ID joins."""

import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_pca(matrix, method, samples, eigenvalues=None, components=10):
    if method == "pcangsd":
        covariance = np.loadtxt(matrix, ndmin=2)
        if covariance.shape != (len(samples), len(samples)):
            raise ValueError("Covariance dimensions do not match selected sample order")
        if not np.isfinite(covariance).all() or not np.allclose(covariance, covariance.T):
            raise ValueError("Covariance matrix must be finite and symmetric")
        values, vectors = np.linalg.eigh(covariance)
        order = np.argsort(values)[::-1]
        values = values[order]
        if values[-1] < -1e-6 * max(1, abs(values[0])):
            raise ValueError("Covariance matrix has significantly negative eigenvalues")
        values = np.maximum(values, 0)
        count = min(components, len(samples) - 1)
        scores = vectors[:, order[:count]]
        ids = list(samples)
        # The complete covariance spectrum is available, unlike PLINK's top PCs.
        fractions = values[:count] / values.sum() if values.sum() > 0 else None
        values = values[:count]
    else:
        with open(matrix, encoding="utf-8") as handle:
            header = handle.readline().lstrip("#").split()
            if "IID" not in header:
                raise ValueError("PLINK eigenvector header must contain IID")
            pc_columns = [i for i, name in enumerate(header) if name.startswith("PC")]
            if len(pc_columns) < 2:
                raise ValueError("PLINK output must contain at least two PCs")
            rows = [line.split() for line in handle if line.strip()]
        ids = [row[header.index("IID")] for row in rows]
        if len(set(ids)) != len(ids) or set(ids) - set(samples):
            raise ValueError("PLINK sample IDs are duplicated or absent from sample metadata")
        scores = np.array([[float(row[i]) for i in pc_columns] for row in rows])
        values = np.atleast_1d(np.loadtxt(eigenvalues))
        if len(values) != scores.shape[1]:
            raise ValueError("PLINK eigenvalue and eigenvector dimensions differ")
        # Do not label top-PC-normalized eigenvalues as total variance explained.
        fractions = None
    if len(ids) < 3 or scores.shape[1] < 2:
        raise ValueError("Plotting requires at least three samples and two PCs")
    if not np.isfinite(scores).all() or not np.isfinite(values).all() or values.sum() <= 0:
        raise ValueError("PCA output is nonfinite or has no positive variance")
    return ids, scores, values, fractions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--method", choices=["pcangsd", "plink"], required=True)
    parser.add_argument("--eigenvalues")
    parser.add_argument("--components", type=int, default=10)
    parser.add_argument("--label-samples", action="store_true")
    args = parser.parse_args()
    with open(args.samples, encoding="utf-8") as handle:
        samples = {row["sample"]: row["pop"] for row in csv.DictReader(handle, delimiter="\t")}
    try:
        ids, scores, values, fractions = load_pca(
            args.matrix, args.method, samples, args.eigenvalues, args.components
        )
    except ValueError as exc:
        parser.exit(1, f"PCA plotting failed: {exc}\n")

    with open("pca.scores.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "pop"] + [f"PC{i + 1}" for i in range(scores.shape[1])])
        writer.writerows([sample, samples[sample], *scores[i]] for i, sample in enumerate(ids))
    with open("pca.eigenvalues.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["PC", "eigenvalue", "variance_fraction"])
        writer.writerows(
            (i + 1, value, fractions[i] if fractions is not None else "")
            for i, value in enumerate(values)
        )

    fig, axis = plt.subplots(figsize=(8, 6), layout="constrained")
    groups = list(dict.fromkeys(samples[s] for s in ids))
    colors = plt.get_cmap("tab20" if len(groups) <= 20 else "hsv")
    for i, group in enumerate(groups):
        indexes = [j for j, sample in enumerate(ids) if samples[sample] == group]
        axis.scatter(scores[indexes, 0], scores[indexes, 1],
                     color=colors(i / max(1, len(groups))), label=group or None, alpha=0.85)
    if any(groups):
        axis.legend(title="Population", bbox_to_anchor=(1.02, 1), loc="upper left")
    if args.label_samples:
        for sample, (x, y) in zip(ids, scores[:, :2]):
            axis.annotate(sample, (x, y), xytext=(3, 3), textcoords="offset points", fontsize=7)
    for i, setter in enumerate((axis.set_xlabel, axis.set_ylabel)):
        suffix = f" ({fractions[i]:.1%})" if fractions is not None else ""
        setter(f"PC{i + 1}{suffix}")
    axis.set_title("PCAngsd" if args.method == "pcangsd" else "PLINK 2 PCA")
    fig.savefig("pca.png", dpi=200)
    fig.savefig("pca.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
