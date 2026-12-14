"""Opt-in end-to-end tests using real tools on PATH (no containers)."""

import csv
import gzip
import os
import random
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(os.environ.get("NF_PCA_INTEGRATION") == "1",
                     "Set NF_PCA_INTEGRATION=1 with Nextflow and bioinformatics tools on PATH")
class WorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.directory = Path(cls.temp.name)
        cls.samples = [f"sample_{i}" for i in range(8)]
        rng = random.Random(42)
        genotypes = [
            [sum(rng.random() < (0.25 if i < 4 else 0.75) for _ in range(2))
             for i in range(8)]
            for _ in range(400)
        ]
        cls.vcf = cls.directory / "input.vcf"
        with cls.vcf.open("w") as handle:
            handle.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n')
            handle.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            handle.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
            handle.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
            handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            handle.write("\t".join(cls.samples) + "\n")
            for site, calls in enumerate(genotypes):
                gt = ["0/0", "0/1", "1/1"]
                handle.write(f"1\t{100 + site * 100}\t.\tA\tC\t60\tPASS\t.\tGT:GQ:DP\t")
                handle.write("\t".join(f"{gt[call]}:60:12" for call in calls) + "\n")
            for position, calls in [
                (50000, ["0/0:60:12"] * 6 + ["1/1:60:12"] * 2),
                (50001, ["0/1:0:12"] * 8),
                (50002, ["0/1:60:1"] * 8),
            ]:
                handle.write(f"1\t{position}\t.\tA\tC\t60\tPASS\t.\tGT:GQ:DP\t")
                handle.write("\t".join(calls) + "\n")

        cls.reference = cls.directory / "reference.fa"
        cls.reference.write_text(">1\n" + "A" * 100000 + "\n>2\n" + "A" * 100000 + "\n")
        subprocess.run(["samtools", "faidx", str(cls.reference)], check=True)
        cls.bamlist = cls.directory / "bams.txt"
        with cls.bamlist.open("w") as bamlist:
            for i, sample in enumerate(cls.samples):
                # Identical basenames exercise collision-safe Nextflow staging.
                folder = cls.directory / sample
                folder.mkdir()
                sam = folder / "reads.sam"
                with sam.open("w") as handle:
                    handle.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:100000\n"
                                 "@SQ\tSN:2\tLN:100000\n")
                    handle.write(f"@RG\tID:group_{i}\tSM:{sample}\n")
                    for scaffold, sites in [("1", genotypes), ("2", genotypes[:20])]:
                        for site, calls in enumerate(sites):
                            for read in range(12):
                                alt = read < 6 * calls[i]
                                sequence = "A" * 30 + ("C" if alt else "A") + "A" * 49
                                handle.write(
                                    f"r{scaffold}_{site}_{read}\t0\t{scaffold}\t"
                                    f"{70 + site * 100}\t60\t80M\t"
                                    f"*\t0\t0\t{sequence}\t{'I' * 80}\n"
                                )
                bam = folder / "reads.bam"
                subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
                subprocess.run(["samtools", "index", str(bam)], check=True)
                subprocess.run(
                    ["samtools", "view", "-C", "-T", str(cls.reference),
                     "-o", str(folder / "reads.cram"), str(bam)], check=True,
                )
                bamlist.write(f"{sample}/reads.bam\n")

        cls.cramlists = {}
        for mode in ("mixed", "cram"):
            path = cls.directory / f"{mode}.txt"
            path.write_text("".join(
                f"{sample}/reads.{'cram' if mode == 'cram' or i % 2 == 0 else 'bam'}\n"
                for i, sample in enumerate(cls.samples)
            ))
            cls.cramlists[mode] = path

        cls.popfile = cls.directory / "populations.tsv"
        cls.popfile.write_text(
            "sample\tpop\n" + "".join(
                f"{sample}\t{'east' if i < 4 else 'west'}\n"
                for i, sample in reversed(list(enumerate(cls.samples[:6])))
            )
        )
        cls.config = cls.directory / "test.config"
        cls.config.write_text(
            "process {\n"
            "    withName: '.*' { cpus = 1; memory = '1 GB'; time = '5m' }\n"
            "}\n"
        )

    def run_pipeline(self, mode, population, *, run_name=None, reference=None,
                     genome=None, chunk_size=0):
        bam_mode = mode != "vcf"
        name = run_name or f"{mode}_{population}"
        outdir = self.directory / name
        command = [
            "nextflow", "-log", str(self.directory / f"{name}.log"),
            "run", str(ROOT / "main.nf"), "-profile", "local", "-ansi-log", "false",
            "-c", str(self.config), "-work-dir", str(self.directory / f"work_{name}"),
            "--outdir", str(outdir), "--pcangsd_eig", "1", "--allow_small_cohort", "true",
            "--min_gq", "20", "--min_dp", "5", "--min_ind", "0",
            "--bamfiles" if bam_mode else "--vcf",
            str(self.cramlists.get(mode, self.bamlist) if bam_mode else self.vcf),
        ]
        if reference or mode in self.cramlists:
            command.extend(["--reference", str(reference or self.reference)])
        if genome:
            command.extend(["--genome", str(genome)])
        command.extend(["--chunk_size", str(chunk_size)])
        if population:
            command.extend(["--popfile", str(self.popfile)])
        else:
            command.extend(["--ld_prune", "false"])
        result = subprocess.run(
            command, cwd=self.directory, capture_output=True, text=True, timeout=180
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with open(outdir / "pca/pca.scores.tsv", encoding="utf-8") as handle:
            scores = list(csv.DictReader(handle, delimiter="\t"))
        expected = self.samples[:6] if population else self.samples
        self.assertEqual([row["sample"] for row in scores], expected)
        self.assertTrue(all(
            row["pop"] == ("east" if i < 4 else "west") if population else row["pop"] == ""
            for i, row in enumerate(scores)
        ))
        self.assertEqual(len([key for key in scores[0] if key.startswith("PC")]), len(expected) - 1)
        for filename in ["pca.png", "pca.pdf", "pca.eigenvalues.tsv"]:
            self.assertGreater((outdir / "pca" / filename).stat().st_size, 0)
        if bam_mode:
            self.assertFalse((outdir / "angsd/chunks").exists())
            with gzip.open(outdir / "angsd/angsd.beagle.gz", "rt") as handle:
                self.assertEqual(len(handle.readline().split()), 3 + 3 * len(expected))
                self.assertEqual(len(handle.readline().split()), 3 + 3 * len(expected))
            with open(outdir / "pipeline_info/trace.tsv", encoding="utf-8") as handle:
                conversions = [
                    row for row in csv.DictReader(handle, delimiter="\t")
                    if row["name"].startswith("CRAM2BAM (")
                ]
            expected_conversions = (
                len(expected) if mode == "cram" else len(expected) // 2 if mode == "mixed" else 0
            )
            self.assertEqual(len(conversions), expected_conversions)
            # Compare likelihood columns, not just labels, to catch sample reordering.
            if mode != "bam":
                with gzip.open(outdir / "angsd/angsd.beagle.gz", "rt") as handle:
                    actual = handle.readlines()
                baseline = self.directory / f"bam_{population}/angsd/angsd.beagle.gz"
                with gzip.open(baseline, "rt") as handle:
                    self.assertEqual(actual, handle.readlines())
        else:
            self.assertTrue((outdir / "plink/filtered.pgen").is_file())
            self.assertEqual((outdir / "plink/pruned.prune.in").exists(), population)
            with open(outdir / "plink/filtered.pvar", encoding="utf-8") as handle:
                positions = {int(row.split()[1]) for row in handle if not row.startswith("#")}
            self.assertEqual(50000 in positions, not population)
            self.assertNotIn(50001, positions)
            self.assertNotIn(50002, positions)
        return outdir

    def test_reference_indexing_chunk_merge_and_scaffold_selection(self):
        baseline = self.run_pipeline("bam", True)
        reference = self.directory / "unindexed.fa"
        reference.write_bytes(self.reference.read_bytes())
        chunked = self.run_pipeline(
            "bam", True, run_name="chunked", reference=reference, chunk_size=10000,
        )
        self.assertFalse(Path(f"{reference}.fai").exists())
        self.assertEqual((chunked / "reference/genome.txt").read_text(),
                         "1\t100000\n2\t100000\n")
        for suffix in ("beagle", "mafs"):
            with gzip.open(baseline / f"angsd/angsd.{suffix}.gz", "rt") as handle:
                expected = handle.readlines()
            with gzip.open(chunked / f"angsd/angsd.{suffix}.gz", "rt") as handle:
                self.assertEqual(handle.readlines(), expected)
        with open(chunked / "pipeline_info/trace.tsv", encoding="utf-8") as handle:
            tasks = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(sum(row["name"].startswith("ANGSD (") for row in tasks), 20)
        self.assertEqual(sum(row["name"] == "CONCAT_BEAGLE" for row in tasks), 1)

        genome = self.directory / "selected.genome.txt"
        genome.write_text("2\t100000\n")
        for size in (0, 25000):
            with self.subTest(chunk_size=size):
                selected = self.run_pipeline(
                    "bam", True, run_name=f"selected_{size}", genome=genome, chunk_size=size,
                    reference=self.reference if size else None,
                )
                with gzip.open(baseline / "angsd/angsd.beagle.gz", "rt") as handle:
                    header, *sites = handle.readlines()
                with gzip.open(selected / "angsd/angsd.beagle.gz", "rt") as handle:
                    self.assertEqual(handle.readlines(),
                                     [header] + [site for site in sites if site.startswith("2_")])

    def test_chunks_pack_across_scaffolds_without_changing_likelihoods(self):
        baseline = self.run_pipeline("bam", True)
        packed = self.run_pipeline(
            "bam", True, run_name="packed_chunks", reference=self.reference, chunk_size=70000,
        )
        for suffix in ("beagle", "mafs"):
            with gzip.open(baseline / f"angsd/angsd.{suffix}.gz", "rt") as handle:
                expected = handle.read()
            with gzip.open(packed / f"angsd/angsd.{suffix}.gz", "rt") as handle:
                self.assertEqual(handle.read(), expected)
        with open(packed / "pipeline_info/trace.tsv", encoding="utf-8") as handle:
            tasks = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(sum(row["name"].startswith("ANGSD (") for row in tasks), 3)
        region_files = list((self.directory / "work_packed_chunks").glob("*/*/1.regions"))
        self.assertEqual(len(region_files), 1)
        self.assertEqual(region_files[0].read_text(), "1:70001-100000\n2:1-40000\n")

        genome = self.directory / "reverse.genome.txt"
        genome.write_text("2\t100000\n1\t100000\n")
        combined = self.run_pipeline(
            "bam", True, run_name="combined_chunk", genome=genome, chunk_size=250000,
        )
        for suffix in ("beagle", "mafs"):
            with gzip.open(baseline / f"angsd/angsd.{suffix}.gz", "rt") as handle:
                header, *sites = handle.readlines()
            expected = [header] + [
                site for scaffold in ("2", "1") for site in sites
                if site.split()[0].split("_")[0] == scaffold
            ]
            with gzip.open(combined / f"angsd/angsd.{suffix}.gz", "rt") as handle:
                self.assertEqual(handle.readlines(), expected)
        with open(combined / "pipeline_info/trace.tsv", encoding="utf-8") as handle:
            tasks = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(sum(row["name"].startswith("ANGSD (") for row in tasks), 1)

    def test_bam_path_with_and_without_populations(self):
        for population in (True, False):
            with self.subTest(population=population):
                self.run_pipeline("bam", population)

    def test_missing_bam_indexes_created_by_angsd(self):
        baseline = self.run_pipeline("bam", True)
        originals = []
        sibling = self.directory / self.samples[1] / "reads.bai"
        standard = self.directory / self.samples[1] / "reads.bam.bai"
        standard.rename(sibling)
        try:
            for i in (0, 2, 6):
                index = self.directory / self.samples[i] / "reads.bam.bai"
                backup = index.with_suffix(".bai.saved")
                index.rename(backup)
                originals.append((index, backup))
            for chunk_size, all_missing in ((0, False), (50000, False), (0, True)):
                if all_missing:
                    for i in (1, 3, 4, 5):
                        index = sibling if i == 1 else self.directory / self.samples[i] / "reads.bam.bai"
                        backup = index.with_suffix(".bai.saved")
                        index.rename(backup)
                        originals.append((index, backup))
                name = f"missing_indexes_{chunk_size}_{all_missing}"
                with self.subTest(chunk_size=chunk_size, all_missing=all_missing):
                    output = self.run_pipeline(
                        "bam", True, run_name=name, reference=self.reference,
                        chunk_size=chunk_size,
                    )
                    with gzip.open(baseline / "angsd/angsd.beagle.gz", "rt") as handle:
                        expected = handle.read()
                    with gzip.open(output / "angsd/angsd.beagle.gz", "rt") as handle:
                        self.assertEqual(handle.read(), expected)
                    tasks = [
                        path.parent
                        for path in (self.directory / f"work_{name}").glob("*/*/.command.sh")
                        if "angsd -bam bamlist.txt" in path.read_text()
                    ]
                    self.assertEqual(len(tasks), 4 if chunk_size else 1)
                    for task in tasks:
                        indexes = list(task.glob("bams*/*.bam.bai"))
                        self.assertEqual(len(indexes), 6)
                        self.assertEqual(sum(not index.is_symlink() for index in indexes),
                                         6 if all_missing else 2)
                    for index, _ in originals:
                        self.assertFalse(index.exists())
        finally:
            for index, backup in originals:
                backup.rename(index)
            sibling.rename(standard)

    def test_vcf_path_with_and_without_populations(self):
        for population in (True, False):
            with self.subTest(population=population):
                self.run_pipeline("vcf", population)

    def test_cram_and_mixed_paths_preserve_bam_likelihood_order(self):
        for population in (True, False):
            with self.subTest(mode="bam", population=population):
                self.run_pipeline("bam", population)
            for mode in ("mixed", "cram"):
                with self.subTest(mode=mode, population=population):
                    self.run_pipeline(mode, population)

    def test_cram_requires_reference(self):
        result = subprocess.run(
            ["nextflow", "-log", str(self.directory / "missing_reference.log"),
             "run", str(ROOT / "main.nf"), "-profile", "local", "-ansi-log", "false",
             "-c", str(self.config), "-work-dir", str(self.directory / "work_missing_reference"),
             "--outdir", str(self.directory / "missing_reference"),
             "--bamfiles", str(self.cramlists["cram"])],
            cwd=self.directory, capture_output=True, text=True, timeout=180,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--reference (a reference FASTA) is required", result.stdout + result.stderr)
