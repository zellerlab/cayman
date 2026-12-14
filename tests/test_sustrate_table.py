import unittest
from pathlib import Path

import polars
from polars.testing import assert_schema_equal

# on older python versions, we require importlib.resrouces now
try:
    from importlib.resources import files as resource_files
except ImportError:
    from importlib_resources import files as resource_files  # type: ignore

from cayman.annotate.crazy_annotator import SubstrateTables
import cayman.annotate.data

class Test_SubstrateTables(unittest.TestCase):

    @classmethod
    def setUpClass(cls):

        cls.substrate_file = str(
            Path(
                resource_files(cayman.annotate.data)  # ty:ignore[invalid-argument-type]
                .joinpath("cazy_substrate_annotations.parquet")
            ).resolve()
        )

    def test_init_and_load(self):

        df = polars.scan_csv(self.substrate_file, has_header=True)
        with self.assertRaises(TypeError):
            SubstrateTables(table=df)  # ty:ignore[invalid-argument-type]

        substates = SubstrateTables.load(self.substrate_file)

        schema = {
            "family": polars.Categorical("family"),
            "kingdom": polars.Categorical("kingdom"),
            "function_at_destination_1": polars.List(polars.Categorical("function_at_destination_1")),
            "function_at_destination_2": polars.List(polars.Categorical("function_at_destination_2")),
            "function_at_destination_3": polars.List(polars.Categorical("function_at_destination_3")),
            "glycan_annotation": polars.List(polars.Categorical("glycan_annotation")),
            "dbCAN3_substrate": polars.List(polars.Categorical("dbCAN3_substrate")),
        }

        assert_schema_equal(substates.family_table.schema, schema)
        assert_schema_equal(substates.subfamily_table.schema, schema)

        self.assertEqual(substates.subfamily_table.n_unique("family"), 235)
        self.assertEqual(substates.family_table.n_unique("family"), 290)