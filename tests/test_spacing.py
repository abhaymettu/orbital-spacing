"""Small independent examples. No network, optional packages or catalogue."""

import hashlib
import io
import tarfile
import unittest
from collections import Counter
from itertools import pairwise, permutations, product
from math import fsum
from pathlib import Path
from random import Random
from statistics import correlation
from tempfile import TemporaryDirectory
from unittest.mock import patch

from compare import plotted
from sources import fetch, members
from spacing import infer_runs, mixture, rank_law, shuffle


def scatter(runs):
    return [(x, y) for run in runs for x, y in pairwise(run)]


class Order(unittest.TestCase):
    def setUp(self):
        self.gaps = [(1, 3, 4, 2), (9, 7, 8), (12, 13)]

    def test_recovers_interleaved_runs_without_host_names(self):
        pairs = [(2, 3), (8, 9), (1, 2 + 1e-12), (3, 4)]
        self.assertEqual(infer_runs(pairs)[0], [[1], [2, 0, 3]])

    def test_branch_merge_and_cycle_are_errors(self):
        for pairs in [
            [(1, 2), (2, 4), (2, 3)],
            [(1, 3), (2, 3), (3, 4)],
            [(9, 8), (2, 1), (1, 2)],
        ]:
            with self.assertRaises(ValueError):
                infer_runs(pairs)

    def test_joint_law_by_exhaustion(self):
        counts = Counter()
        pooled = []
        for sample in product(*map(permutations, self.gaps)):
            pooled.extend(scatter(sample))
        # Two gaps are reversible but contribute no rank information.
        for sample in product(*map(permutations, self.gaps[:2])):
            counts[sum(abs(a - b) for a, b in scatter(sample))] += 1
        result, law = rank_law(self.gaps)
        self.assertEqual(counts, law)
        self.assertEqual(result["D"], 8)
        self.assertEqual(result["informative"], 2)
        self.assertAlmostEqual(mixture(self.gaps)["r"], correlation(*zip(*pooled)))

    def test_two_gaps_have_no_variable_rank_distance(self):
        result, law = rank_law([(1, 7), (9, 8)])
        self.assertEqual((result["informative"], result["p_two_sided"]), (0, 1))
        self.assertEqual(law, {0: 1})

    def test_tied_rank_refused(self):
        with self.assertRaises(ValueError):
            rank_law([(2, 3, 2)])

    def test_simulation_matches_literal_shuffles(self):
        seed, n = 71, 401
        observed = correlation(*zip(*scatter(self.gaps)))
        stats, sampled = shuffle(self.gaps, observed, draws=n, seed=seed)
        rng = Random(seed)
        paths = [rng.choices(list(permutations(q)), k=n) for q in self.gaps]
        direct = sorted(
            correlation(*zip(*scatter(replicate))) for replicate in zip(*paths)
        )
        self.assertAlmostEqual(stats["mean"], fsum(direct) / n)
        self.assertLess(max(abs(a - b) for a, b in zip(direct, sampled)), 1e-12)


class Sources(unittest.TestCase):
    def test_no_offline_download_or_silent_corruption(self):
        with TemporaryDirectory() as d, patch("sources.download") as get:
            file = Path(d) / "source"
            source = ("https://example.org/", hashlib.sha256(b"good").hexdigest())
            with self.assertRaises(FileNotFoundError):
                fetch(file.name, source, cache=file.parent, offline=True)
            get.assert_not_called()
            get.return_value = b"bad"
            with self.assertRaises(ValueError):
                fetch(file.name, source, cache=file.parent)
            self.assertFalse(file.exists())
            get.return_value = b"good"
            self.assertEqual(fetch(file.name, source, cache=file.parent), b"good")
            file.write_bytes(b"tampered")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                fetch(file.name, source, cache=file.parent, offline=True)
            self.assertEqual(file.read_bytes(), b"tampered")

    def test_archive_members(self):
        digest = hashlib.sha256(b"data").hexdigest()
        for kinds in ([], [tarfile.SYMTYPE], [tarfile.REGTYPE] * 2, [tarfile.REGTYPE]):
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz") as tf:
                for kind in kinds:
                    item = tarfile.TarInfo("expected")
                    item.type = kind
                    item.size = 4 if kind == tarfile.REGTYPE else 0
                    tf.addfile(item, io.BytesIO(b"data"))
            if kinds == [tarfile.REGTYPE]:
                self.assertEqual(
                    members(buf.getvalue(), {"expected": digest}), {"expected": b"data"}
                )
            else:
                with self.assertRaises(ValueError):
                    members(buf.getvalue(), {"expected": digest})

    def test_deleting_a_wide_gap_can_create_a_disjoint_pair(self):
        star = [
            (p, f"K00001.0{i}", "1234567") for i, p in enumerate([1, 2, 8, 16, 32], 1)
        ]
        result = plotted({"K00001": star})
        self.assertEqual([r["bridge"] for r in result], [1, 0])
        self.assertEqual(len(result[0]["planets"].split("|")), 4)


if __name__ == "__main__":
    unittest.main()
