import unittest
import pandas as pd
from atlas import OUT, keep


class AtlasTests(unittest.TestCase):
    def test_boundaries(self):
        obs = pd.DataFrame(dict(n_genes_by_counts=[199, 200, 2499, 2500, 500],
                                pct_counts_mt=[1, 1, 4.9, 1, 5]))
        self.assertEqual(keep(obs).tolist(), [False, True, True, False, False])

    def test_cell_conservation(self):
        table = pd.read_csv(OUT / "membership.csv", index_col=0)
        markers = pd.read_csv(OUT / "markers.csv", index_col=0)
        self.assertEqual(table.to_numpy().sum(), 2638)
        self.assertTrue((table.sum(axis=1) == markers.cells).all())

    def test_cutoff_order(self):
        df = pd.read_csv(OUT / "qc.csv").sort_values("mt_limit")
        self.assertTrue(df.retained.is_monotonic_increasing)
