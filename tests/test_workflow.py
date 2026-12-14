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
        cls.reference.write_text(">1\n" + "A" * 100000 + "\n")
        subprocess.run(["samtools", "faidx", str(cls.reference)], check=True)
        cls.bamlist = cls.directory / "bams.txt"
        with cls.bamlist.open("w") as bamlist:
            for i, sample in enumerate(cls.samples):
                # Identical basenames exercise collision-safe Nextflow staging.
                folder = cls.directory / sample
                folder.mkdir()
                sam = folder / "reads.sam"
                with sam.open("w") as handle:
                    handle.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:100000\n")
                    handle.write(f"@RG\tID:group_{i}\tSM:{sample}\n")
                    for site, calls in enumerate(genotypes):
                        for read in range(12):
                            alt = read < 6 * calls[i]
                            sequence = "A" * 30 + ("C" if alt else "A") + "A" * 49
                            handle.write(
                                f"r{site}_{read}\t0\t1\t{70 + site * 100}\t60\t80M\t"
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

    def run_pipeline(self, mode, population):
        bam_mode = mode != "vcf"
        name = f"{mode}_{population}"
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
        if mode in self.cramlists:
            command.extend(["--reference", str(self.reference)])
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

    def test_bam_path_with_and_without_populations(self):
        for population in (True, False):
            with self.subTest(population=population):
                self.run_pipeline("bam", population)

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
        self.assertIn("--reference (an indexed reference FASTA) is required", result.stdout + result.stderr)
