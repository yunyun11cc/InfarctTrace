"""核对冻结候选按基因 ID 关联入选频率。"""

from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

candidates = import_module('archive.experiments.02_feature_selection.common.candidate_table')


class CandidateTablesTest(unittest.TestCase):
    def test_candidate_order_and_frequency_follow_symbol_and_gene_id(self):
        genes = list(candidates.CORE_GENES)
        ids = [f'ENSMUSG{i:011d}' for i in range(len(genes))]
        ranking = pd.DataFrame({'基因符号': genes[::-1], '基因ID': ids[::-1]})
        observed = [i / 10 for i in range(len(genes))]
        bootstrap = pd.DataFrame(
            {'基因ID': ids[1:] + ids[:1],
             **{method: observed[1:] + observed[:1] for method in (*candidates.METHODS, 'Mean')}}
        )
        with TemporaryDirectory() as temp:
            output = Path(temp)
            (output / 'tables').mkdir()
            (output / 'resampling/tables').mkdir(parents=True)
            ranking.to_csv(output / 'tables/feature_ranking.tsv', sep='\t', index=False)
            bootstrap.to_csv(output / 'resampling/tables/bootstrap_selection_probability.tsv',
                             sep='\t', index=False)
            result = candidates.read_candidate_frequencies(output)

            self.assertEqual(result.index.tolist(), genes)
            self.assertEqual(result['gene_id'].tolist(), ids)
            self.assertEqual(result['Mean'].tolist(), observed)

            bootstrap.iloc[:-1].to_csv(
                output / 'resampling/tables/bootstrap_selection_probability.tsv', sep='\t', index=False
            )
            with self.assertRaisesRegex(ValueError, '入选频率'):
                candidates.read_candidate_frequencies(output)
