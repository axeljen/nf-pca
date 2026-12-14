import gzip
import importlib.util
import os
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_helper(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


regions = load_helper("prepare_regions")
merge_tables = load_helper("merge_angsd").merge_tables


class AngsdHelperTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)

    def write(self, name, text):
        path = self.directory / name
        path.write_text(text, encoding="utf-8")
        return path

    def prepare(self, genome, chunk_size, reference=None):
        previous = Path.cwd()
        with tempfile.TemporaryDirectory(dir=self.directory) as working:
            try:
                os.chdir(working)
                regions.prepare_regions(genome, chunk_size, reference)
                paths = sorted(Path("chunks").glob("*.regions"), key=lambda path: int(path.stem))
                return [path.read_text() for path in paths]
            finally:
                os.chdir(previous)

    def test_chunks_cover_only_selected_scaffolds_in_input_order(self):
        genome = self.write("genome.txt", "# selected\nscaf2\t10\nscaf1\t3\nscaf3\t8\n")
        self.assertEqual(
            self.prepare(genome, 4),
            ["scaf2:1-4\n", "scaf2:5-8\n", "scaf2:9-10\nscaf1:1-2\n",
             "scaf1:3-3\nscaf3:1-3\n", "scaf3:4-7\n", "scaf3:8-8\n"],
        )

    def test_short_scaffolds_share_chunks_without_empty_trailing_chunk(self):
        genome = self.write("genome.txt", "a\t3\nb\t2\nc\t4\nd\t1\n")
        for size, expected in [
            (0, ["a:1-3\nb:1-2\nc:1-4\nd:1-1\n"]),
            (5, ["a:1-3\nb:1-2\n", "c:1-4\nd:1-1\n"]),
            (10, ["a:1-3\nb:1-2\nc:1-4\nd:1-1\n"]),
            (20, ["a:1-3\nb:1-2\nc:1-4\nd:1-1\n"]),
        ]:
            with self.subTest(chunk_size=size):
                self.assertEqual(self.prepare(genome, size), expected)

    def test_no_chunking_uses_one_task_and_validates_reference_subset(self):
        genome = self.write("genome.txt", "scaf2\t10\n")
        reference = self.write("reference.txt", "scaf1\t20\nscaf2\t10\n")
        self.assertEqual(self.prepare(genome, 0, reference), ["scaf2:1-10\n"])
        for text in ("missing\t10\n", "scaf2\t9\n"):
            genome.write_text(text)
            with self.assertRaisesRegex(ValueError, "absent.*different length"):
                self.prepare(genome, 4, reference)

    def test_malformed_genomes_fail(self):
        for text in ("", "a\n", "a\t0\n", "a\t-1\n", "a\t1.5\n",
                     "a\t4\na\t4\n", "a:1\t4\n"):
            with self.subTest(text=text):
                genome = self.write("genome.txt", text)
                with self.assertRaises(ValueError):
                    self.prepare(genome, 4)
        with self.assertRaisesRegex(ValueError, "nonnegative"):
            self.prepare(genome, -1)

    def gzip_table(self, name, text):
        path = self.directory / name
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
        return path

    def test_merge_preserves_order_one_header_and_accepts_empty_chunks(self):
        header = "marker allele1 allele2 sample sample sample\n"
        paths = [
            self.gzip_table("2.gz", header + "scaf2_4 A C 0.1 0.2 0.7\n"),
            self.gzip_table("0.gz", header),
            self.gzip_table("1.gz", header + "scaf1_1 A C 0.3 0.2 0.5\n"),
        ]
        output = self.directory / "merged.gz"
        merge_tables(paths, output, require_sites=True)
        with gzip.open(output, "rt") as handle:
            self.assertEqual(handle.read(), header + "scaf2_4 A C 0.1 0.2 0.7\n"
                             "scaf1_1 A C 0.3 0.2 0.5\n")

    def test_merge_rejects_empty_results_missing_or_mismatched_headers(self):
        header = self.gzip_table("header.gz", "marker allele1 allele2\n")
        output = self.directory / "merged.gz"
        with self.assertRaisesRegex(ValueError, "no sites"):
            merge_tables([header, header], output, require_sites=True)
        empty = self.gzip_table("empty.gz", "")
        with self.assertRaisesRegex(ValueError, "missing its header"):
            merge_tables([empty], output)
        different = self.gzip_table("different.gz", "different header\n")
        with self.assertRaisesRegex(ValueError, "headers differ"):
            merge_tables([header, different], output)
