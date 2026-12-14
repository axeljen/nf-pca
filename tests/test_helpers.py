import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def load_helper(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


samples_helper = load_helper("prepare_samples")
prepare_samples = samples_helper.prepare_samples
load_pca = load_helper("plot_pca").load_pca


class HelperTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)

    def write(self, name, text):
        path = self.directory / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_bam_subset_uses_source_order_and_list_relative_paths(self):
        source = self.write(
            "bams.txt",
            "# comment\nsample\tbam\nA\tdata/a.bam\nB\tdata/b.bam\n"
            "C\tdata/c.bam\nD\tdata/d.bam\n",
        )
        pop = self.write("pop.tsv", "sample\tpop\nD\twest\nA\teast\nC\twest\n")
        with patch.object(samples_helper, "bam_sample", side_effect=["A", "B", "C", "D"]):
            selected, groups, bams = prepare_samples(
                bam_list=source, bam_base_dir=self.directory, popfile=pop
            )
        self.assertEqual(selected, ["A", "C", "D"])
        self.assertEqual(groups["A"], "east")
        self.assertEqual(bams["C"], str(self.directory / "data/c.bam"))

    def test_paths_only_bam_list_and_no_population(self):
        source = self.write("bams.txt", "a.bam\nb.bam\nc.bam\n")
        with patch.object(samples_helper, "bam_sample", side_effect=["A", "B", "C"]):
            selected, populations, _ = prepare_samples(
                bam_list=source, bam_base_dir=self.directory
            )
        self.assertEqual(selected, ["A", "B", "C"])
        self.assertEqual(populations, {})

    def test_mixed_bam_cram_list_uses_staged_headers_and_source_order(self):
        source = self.write("bams.txt", "a.cram\nb.bam\nc.cram\n")
        staged = ["staged/a.cram", "staged/b.bam", "staged/c.cram"]
        with patch.object(samples_helper, "bam_sample", side_effect=["A", "B", "C"]) as header:
            selected, _, bams = prepare_samples(
                bam_list=source, bam_base_dir=self.directory, staged_bams=staged
            )
        self.assertEqual(selected, ["A", "B", "C"])
        self.assertEqual([call.args[0] for call in header.call_args_list], staged)
        self.assertEqual(bams["C"], str(self.directory / "c.cram"))

    def test_invalid_population_files_fail(self):
        source = self.write("samples.txt", "A\nB\nC\nD\n")
        for content, message in [
            ("A\teast\nA\twest\nB\teast\nC\twest\n", "Duplicate sample"),
            ("A\teast\nB\teast\nunknown\twest\n", "absent from input"),
            ("A\teast\nB\twest\n", "at least three"),
            ("", "empty"),
            ("A\nB\teast\nC\twest\n", "sample<TAB>pop"),
        ]:
            with self.subTest(content=content):
                pop = self.write("pop.tsv", content)
                with self.assertRaisesRegex(ValueError, message):
                    prepare_samples(sample_list=source, popfile=pop)

    def test_duplicate_bam_ids_fail(self):
        source = self.write("bams.txt", "dir1/a.bam\ndir2/a.bam\nb.bam\n")
        with patch.object(samples_helper, "bam_sample", side_effect=["same", "same", "B"]):
            with self.assertRaisesRegex(ValueError, "Duplicate sample IDs"):
                prepare_samples(bam_list=source, bam_base_dir=self.directory)

    def test_explicit_id_must_match_read_group(self):
        source = self.write("bams.txt", "wrong\tdata/a.bam\n")
        with patch.object(samples_helper, "bam_sample", return_value="actual"):
            with self.assertRaisesRegex(ValueError, "does not match read-group SM"):
                prepare_samples(bam_list=source, bam_base_dir=self.directory)

    def test_bam_read_group_validation(self):
        for header, expected, message in [
            ("@RG\tID:one\tSM:sample\n@RG\tID:two\tSM:sample\n", "sample", None),
            ("@HD\tVN:1.6\n", None, "no read groups"),
            ("@RG\tID:one\n", None, "without exactly one nonempty SM"),
            ("@RG\tID:one\tSM:A\n@RG\tID:two\tSM:B\n", None, "multiple read-group SM"),
        ]:
            with self.subTest(header=header):
                result = subprocess.CompletedProcess([], 0, stdout=header, stderr="")
                with patch.object(samples_helper.subprocess, "run", return_value=result):
                    if message:
                        with self.assertRaisesRegex(ValueError, message):
                            samples_helper.bam_sample("a.bam")
                    else:
                        self.assertEqual(samples_helper.bam_sample("a.bam"), expected)

    def test_covariance_scores_and_variance_use_full_spectrum(self):
        matrix = self.directory / "matrix.cov"
        np.savetxt(matrix, np.diag([4.0, 3.0, 2.0, 1.0]))
        ids, scores, values, fractions = load_pca(
            matrix, "pcangsd", dict.fromkeys(["D", "A", "C", "B"], ""), components=2
        )
        self.assertEqual(ids, ["D", "A", "C", "B"])
        self.assertEqual(scores.shape, (4, 2))
        np.testing.assert_allclose(values, [4, 3])
        np.testing.assert_allclose(fractions, [0.4, 0.3])

    def test_covariance_shape_mismatch_fails(self):
        matrix = self.directory / "matrix.cov"
        np.savetxt(matrix, np.eye(3))
        with self.assertRaisesRegex(ValueError, "dimensions"):
            load_pca(matrix, "pcangsd", dict.fromkeys(["A", "B", "C", "D"], ""))

    def test_plink_plot_joins_ids_after_sample_filtering(self):
        matrix = self.write(
            "pca.eigenvec", "#FID IID PC1 PC2\n0 C 0.1 0.2\n0 A 0.3 0.4\n0 D 0.5 0.6\n"
        )
        values = self.write("pca.eigenval", "4\n2\n")
        samples = self.write("samples.tsv", "sample\tpop\nA\teast\nB\teast\nC\twest\nD\tnorth\n")
        result = subprocess.run(
            [sys.executable, str(ROOT / "bin/plot_pca.py"), "--matrix", str(matrix),
             "--samples", str(samples), "--method", "plink", "--eigenvalues", str(values)],
            cwd=self.directory, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        with open(self.directory / "pca.scores.tsv", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(r["sample"], r["pop"]) for r in rows],
                         [("C", "west"), ("A", "east"), ("D", "north")])
        for name in ("pca.png", "pca.pdf"):
            self.assertGreater((self.directory / name).stat().st_size, 1000)
        with open(self.directory / "pca.eigenvalues.tsv", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(all(row["variance_fraction"] == "" for row in rows))


if __name__ == "__main__":
    unittest.main()
