import unittest
from pathlib import Path

import polars
from polars.testing import assert_frame_equal, assert_schema_equal

# on older python versions, we require importlib.resrouces now
try:
    from importlib.resources import files as resource_files
except ImportError:
    from importlib_resources import files as resource_files  # type: ignore

from cayman.annotate.crazy_annotator import ThresholdTable
from . import test_data

class Test_ThresholdTable(unittest.TestCase):

    @classmethod
    def setUpClass(cls):

        cls.cutoff_file = str(
                Path(resource_files(test_data).joinpath("cutoffs.csv")).resolve()  # ty:ignore[invalid-argument-type]
            )

    def test_init_and_load(self):

        df = polars.scan_csv(self.cutoff_file, has_header=True)
        with self.assertRaises(ValueError):
            ThresholdTable(table=df.collect())  # ty:ignore[invalid-argument-type]

        with self.assertRaises(TypeError):
            ThresholdTable(table=df)  # ty:ignore[invalid-argument-type]

        thresholds = ThresholdTable.load(self.cutoff_file)

        schema = {
            'cutoff': polars.Float64,
            'family': polars.Categorical("family"),
            'fold': polars.UInt8,
            'familyType': polars.Categorical("familyType"),
            'num_folds': polars.UInt8,
        }

        assert_schema_equal(thresholds.table.schema, schema)

        family_medians = {
            "familyType": ["AA","CBM","CE","GH","GT","PL"],
            "median_cutoff": [1.3447e-35, 1.3130e-18, 2.5082e-21, 3.9171e-18, 8.3099e-50, 1.0519e-48],
        }

        expected = (
            polars.from_dict(family_medians)
            .with_columns(
                polars.col("familyType").cast(polars.Categorical("familyType"))
            )
        )
        assert_frame_equal(
            expected,
            thresholds.familyType_median_cutoffs,
            check_exact=False,
            check_row_order=False,
            rel_tol=1e-3
        )

    def test_missing_thresholds(self):
        missing = [
            'GH43_18__GH43_18__fold5.mafft', 'GH13_12__GH13_12__fold1.mafft',
            'GT44__GT44__fold1.mafft', 'GH107__GH107__fold1.mafft',
            'GH107__GH107__fold2.mafft', 'GH107__GH107__fold3.mafft',
            'GH13_25__GH13_25__fold5.mafft', 'GH160__GH160__fold4.mafft',
            'PL21__PL21__fold2.mafft', 'PL21__PL21__fold3.mafft',
            'PL21__PL21__fold4.mafft', 'PL21__PL21__fold5.mafft',
            'PL14__PL14__fold2.mafft', 'PL14__PL14__fold3.mafft',
            'PL14__PL14__fold4.mafft', 'PL14__PL14__fold5.mafft',
            'CBM15__CBM15__fold5.mafft', 'GH13_24__GH13_24__fold2.mafft',
            'GH13_24__GH13_24__fold3.mafft', 'GH13_24__GH13_24__fold4.mafft',
            'GH13_24__GH13_24__fold5.mafft', 'GH13_35__GH13_35__fold4.mafft',
            'PL29__PL29__fold4.mafft', 'GH119__GH119__fold1.mafft',
            'GH13_17__GH13_17__fold1.mafft', 'CBM53__CBM53__fold5.mafft',
            'GH13_40__GH13_40__fold1.mafft', 'GH13_41__GH13_41__fold1.mafft',
            'CBM81__CBM81__fold3.mafft', 'CBM81__CBM81__fold4.mafft',
            'CBM76__CBM76__fold3.mafft', 'PL3_5__PL3_5__fold1.mafft',
            'GH43_27__GH43_27__fold2.mafft', 'GH5_30__GH5_30__fold5.mafft',
            'GH16_25__GH16_25__fold2.mafft', 'GH16_25__GH16_25__fold3.mafft',
            'GH43_37__GH43_37__fold2.mafft', 'GH43__GH43__fold2.mafft',
            'GH43__GH43__fold3.mafft', 'GH43__GH43__fold4.mafft',
            'GH43__GH43__fold5.mafft', 'CBM79__CBM79__fold1.mafft',
            'CBM79__CBM79__fold2.mafft', 'CBM79__CBM79__fold3.mafft',
            'GH43_32__GH43_32__fold1.mafft', 'CE17__CE17__fold4.mafft',
            'PL33_2__PL33_2__fold3.mafft',
        ]
        thresholds = ThresholdTable.load(self.cutoff_file)
        self.assertEqual(thresholds.hmms_which_will_be_skipped.sort(), missing.sort())