import importlib.util
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location(
    'plot_diversity', Path(__file__).resolve().parents[1] /
    'processes/diversity_analysis/plot_diversity.py')
diversity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(diversity)


class SingleGroupPermanovaTests(unittest.TestCase):
    def setUp(self):
        self.ids = ['a', 'b', 'c', 'd']
        self.dist = pd.DataFrame(
            [[0, .1, .8, .9], [.1, 0, .7, .8],
             [.8, .7, 0, .2], [.9, .8, .2, 0]],
            index=self.ids, columns=self.ids)

    def test_one_group_is_reported_as_unavailable_with_and_without_blocks(self):
        groups = pd.Series(['LungBrush'] * 4, index=self.ids)
        for blocks in [None, pd.Series(['p1', 'p1', 'p2', 'p2'], index=self.ids)]:
            result, pairs = diversity.compute_permanova(self.dist, groups, blocks=blocks)
            self.assertEqual(result.iloc[0]['status'], 'skipped')
            self.assertTrue(np.isnan(result.iloc[0]['p-value']))
            self.assertTrue(pairs.empty)
            self.assertIn('group1', pairs.columns)

    def test_groups_are_counted_after_alignment(self):
        groups = pd.Series(['brush'] * 4 + ['oral'], index=self.ids + ['absent'])
        result, _ = diversity.compute_permanova(self.dist, groups)
        self.assertEqual(result.iloc[0]['status'], 'skipped')

    def test_two_groups_still_tested(self):
        groups = pd.Series(['A', 'A', 'B', 'B'], index=self.ids, name='group')
        result, pairs = diversity.compute_permanova(self.dist, groups, permutations=9)
        self.assertTrue(np.isfinite(result.iloc[0]['test statistic']))
        self.assertEqual(len(pairs), 1)
        self.assertTrue(0 <= result.iloc[0]['p-value'] <= 1)


if __name__ == '__main__':
    unittest.main()
