import unittest
import unittest.mock
import os
import sys
import tempfile
import logging
import pickle
from pathlib import Path

# TODO on older python versions, we require importlib.resrouces now
try:
    from importlib.resources import files as resource_files
except ImportError:
    from importlib_resources import files as resource_files  # type: ignore

from rich.console import Console
import cayman.annotate.crazy_annotator
from cayman._cli import main
from . import test_data


class Test_CLI(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # logger.handlers.clear()
        # logger.addHandler(logging.StreamHandler(stream=io.StringIO()))
        logging.disable()

        # this is the function which we want to mock to save time on tests
        cls._orig_annotate = staticmethod(cayman.annotate.crazy_annotator.CazyAnnotator._annotate)

        cls.tempfile = tempfile.NamedTemporaryFile(suffix=".csv")
        cls.hmms_path = str(
            Path(resource_files(test_data).joinpath("hmms_bin", "cayman.v3.h3m")).resolve()  # ty:ignore[invalid-argument-type]
        )
        proteins_fasta = str(
            Path(resource_files(test_data).joinpath("protein.faa")).resolve()  # ty:ignore[invalid-argument-type]
        )
        cls.cutoff_file = str(
            Path(resource_files(test_data).joinpath("cutoffs.csv")).resolve()  # ty:ignore[invalid-argument-type]
        )

        cls.arguments_normal = [
            "annotate_proteome",
            cls.hmms_path,
            proteins_fasta,
            "--cutoffs",
            cls.cutoff_file,
            "-o",
            cls.tempfile.name,
            "-t",
            str(max(len(os.sched_getaffinity(0))-2, 1))
            if sys.platform == "linux"
            else "1"
        ]

        cls.tempfile2 = tempfile.NamedTemporaryFile(suffix=".csv")
        cls.substrate_annotation = [
            "annotate_proteome",
            cls.hmms_path,
            proteins_fasta,
            "--cutoffs",
            cls.cutoff_file,
            "-o",
            cls.tempfile2.name,
            "--annotate-substrates",
            "family",
            "-t",
            str(max(len(os.sched_getaffinity(0))-2, 1))
            if sys.platform == "linux"
            else "1"
        ]

        cls.maxDiff = None

    @classmethod
    def tearDownClass(cls):
        cls.tempfile.close()
        # shutil.rmtree(Path(tempfile.gettempdir(), "pdbs"))

    def _annotate_mock(
        self,
        hmms,
        sequences,
        blacklist=None,
        threads=1,
        console=Console(quiet=True),
    ):
        cache_fn = Path(__file__).parent / "test_data" / "test_hits" / "cazy_hits.pkl"
        cache_fn.parent.mkdir(parents=True, exist_ok=True)
        if not cache_fn.exists():
            hits = list(
                self._orig_annotate(
                    hmms=hmms,
                    sequences=sequences,
                    threads=threads,
                    blacklist=blacklist,
                    console=console,
                )
            )
            with open(cache_fn, "wb") as f:
                pickle.dump(hits, f)
        with open(cache_fn, "rb") as f:
            return iter(pickle.load(f))

    def test_generating_annotation_results(self):
        # wrap the call to main in the mock.patch (monkey patch)
        # so that when the CazyAnnotator._annotate is called,
        # it instead loads the pickled data
        with unittest.mock.patch(
            target="cayman.annotate.crazy_annotator.CazyAnnotator._annotate",
            new=self._annotate_mock,
        ):
            self.assertEqual(main(self.arguments_normal), 0)
        # self.assertEqual(main(self.arguments_normal), 0)

        with open(
            self.tempfile.name, "r"
        ) as f:
            actual = f.read()

        with resource_files(test_data).joinpath(
            "result.csv"
        ).open() as f:
            expected = f.read()

        self.assertMultiLineEqual(actual.strip(), expected.strip())

    def test_generating_annotation_results_with_substrate_annotation(self):
        # wrap the call to main in the mock.patch (monkey patch)
        # so that when the CazyAnnotator._annotate is called,
        # it instead loads the pickled data
        with unittest.mock.patch(
            target="cayman.annotate.crazy_annotator.CazyAnnotator._annotate",
            new=self._annotate_mock,
        ):
            self.assertEqual(main(self.substrate_annotation), 0)
        # self.assertEqual(main(self.substrate_annotation), 0)

        with open(
            self.tempfile2.name, "r"
        ) as f:
            actual = f.read()

        with resource_files(test_data).joinpath(
            "result_with_substrates.csv"
        ).open() as f:
            expected = f.read()

        self.assertMultiLineEqual(actual.strip(), expected.strip())