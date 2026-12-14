import unittest
import os
import tempfile
from pathlib import Path

# on older python versions, we require importlib.resrouces now
try:
    from importlib.resources import files as resource_files
except ImportError:
    from importlib_resources import files as resource_files  # type: ignore

import polars
from polars.testing import assert_frame_equal
from rich.console import Console

import cayman.annotate.data
from cayman.annotate.crazy_annotator import ThresholdTable, HMMLoader, CazyAnnotator, Sequences, CazyResultsTable, SubstrateTables
from . import test_data


class Test_CazyAnnotator(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp_dir = tempfile.TemporaryDirectory()

        fasta_content = """>AVQ15184.1 glycogen-debranching protein
        MYYNFNHYINLGANLEKDGCSFAIYAKNVNSLSLNIFHSSEDTVPYEKHILSPSEHKLGDIWSIFLENIKEGTLYNWEIN
        GMAILDPYALAYTGNETIENKKSIVLARVGTETKHILIPKKDMIIYESHIGLFTKSSSSNTLNGATYSAFEEKIPYLKNL
        GINVVEFLPIFEWDDFTGNLDRESFFLKNVWGYNPINFFALTKKYSSSKDENSANEINEFKKLIFSLHKNGIEVILDVVY
        NHTAEGGTGGKVYNFKAMGENIFYTKDRENYFTNFSGCGNTLNCNHKVVKDMIIQSLLYWYLEVGVDGFRFDLAPVLGRD
        SNNQWARHSLLHELIEHPILSHAKLIAESWDLGGYFVGAMPSGWCEWNGAYRDTVRQFIRGDFGQVPELIKRIFGSVDIF
        HANKNGYQSSINFICCHDGFTMWDLVSYNLKHNILNGENNQDGENNNHSYNHGEEGFTENPHIISLRKQQIKNMILILYI
        SQGIPMLLMGDEMGRTQLGNNNAYCQDNPTTWVDWDRKKDFEDVFLFTKNMINLRKSYSIFKKETPLIEGEEVILHGIKL
        YQPDLSFHSLSIAFQLKDIKSNTDFYIAFNSYTEQLCFELPILENKSWYILTDTSKVDTCNFQETKCQDTHCCVLPKSSV
        ILISK
        >AVQ14098.1 FAD-binding oxidoreductase
        MGNHIYNKVSEELVEKFKKIVPGKVYTKDEINKDFFHDEMPIYGEGEPEVVIDVTTTEAISEIMKLCYENNIPVIPRGAG
        TGLTGAAVAITGGVMLNMTKMNKILAYDYENFVVRVEPGVLLNELAEDALKQGLLYPPDPGEKFATLGGNVSTNAGGMRA
        VKYGTTRDYVRAMTVVLPTGEIIKLGATVSKTSTGYSLLNLMIGSEGTLGVITELTLKLIPAPKETISLIIPYENLDECI
        ATVPKFFMNHLQPQALEFMEREIVLASERYIGKSVFPKTLEGVDIGAYLLVTFDGDNMEALEEITERASEVVLEAGALDV
        LVADTPAKKKDAWAARSSFLEAIEAETKLLDECDVVVPVNQIAPYLHYVNEVGKKYDFTVKSFGHAGDGNLHIYACSNDM
        EIGEFKRQVEEFLTDIYSKASELGGLISGEHGIGYGKMEYLANFSGEVNMRLMRGIKEVFDPKMILNPNKVCYKA
        """

        cls.seq_file = Path(cls.temp_dir.name) / "sequence.fasta"
        cls.seq_file.write_text(fasta_content)

        cls.cutoff_file = Path(
            resource_files(test_data).joinpath("cutoffs.csv")  # ty:ignore[invalid-argument-type]
        ).resolve()

        cls.hmm_file = Path(
            resource_files(test_data).joinpath("hmms_bin", "cayman.v3.h3m")  # ty:ignore[invalid-argument-type]
        ).resolve()

        cls.substrate_file = str(
            Path(
                resource_files(cayman.annotate.data)  # ty:ignore[invalid-argument-type]
                .joinpath("cazy_substrate_annotations.parquet")
            ).resolve()
        )

        cls.console = Console(quiet=True)

    @classmethod
    def tearDownClass(cls):
        cls.temp_dir.cleanup()

    def test_consumption(self):
        annotator = CazyAnnotator(
            hmms=HMMLoader.read_hmms(hmmdb_path=self.hmm_file)
        )
        seqs = Sequences.read_sequences_from_file(path=self.seq_file)

        full_results = annotator.annotate(
            sequences=seqs.sequences,
            threads=len(os.sched_getaffinity(0)),
            console=self.console,
        )
        self.assertIsNotNone(full_results)
        self.assertEqual(full_results.table.height, 420)

        with self.assertRaises(ValueError):
            annotator.annotate(
                sequences=seqs.sequences,
                threads=len(os.sched_getaffinity(0)),
                console=self.console,
            )

    def test_blacklisting_hmms_without_threshold(self):
        """
        This test is here to demonstrate that silently dropping hmms without
        thresholds is not a good design choice
        """
        annotator = CazyAnnotator(
            hmms=list(HMMLoader.read_hmms(hmmdb_path=self.hmm_file))
        )
        seqs = Sequences.read_sequences_from_file(path=self.seq_file)
        thresholds = ThresholdTable.load(self.cutoff_file)

        blacklist_results = annotator.annotate(
            sequences=seqs.sequences,
            threads=len(os.sched_getaffinity(0)),
            blacklist=thresholds.hmms_which_will_be_skipped,
            console=self.console,
        )

        full_results = annotator.annotate(
            sequences=seqs.sequences,
            threads=len(os.sched_getaffinity(0)),
            console=self.console,
        )

        missed_hmms = (
            full_results.table
            .join(blacklist_results.table, on=full_results.table.columns, how="anti")
            ["hmm"]
            .unique().sort().to_list()
        )

        # AVQ15184.1 is never anntoated because of the blacklist
        expected = [
            "GH13_17__GH13_17__fold1.mafft", "GH13_35__GH13_35__fold4.mafft",
            "GH13_40__GH13_40__fold1.mafft", "GH13_41__GH13_41__fold1.mafft",
        ]
        self.assertEqual(missed_hmms, expected)

        annotations_filtered = annotator.curate_annotations(
            thresholds=thresholds,
            cazy_results=full_results,  # ty:ignore[invalid-argument-type]
        )
        # goes from 420 to 5
        self.assertEqual(len(annotations_filtered), 5)

        black_results = full_results.table.filter(polars.col("hmm").is_in(missed_hmms))

        # test to show that a blacklisted result passes the filter if it is above the
        # family threshold. fam threshold for GH is 8.3099e-50
        black_results_filtered = (
            CazyResultsTable(black_results)
            .apply_thresholds(thresholds)
            .drop("num_folds")
        )

        confident_blacks = (
            black_results
            .join(
                other=thresholds.familyType_median_cutoffs,
                on="familyType",
                how="left",
            )
            .rename({"median_cutoff": "cutoff"})
            .filter(polars.col("pvalue")<polars.col("cutoff"))
        )

        assert_frame_equal(
            black_results_filtered,
            confident_blacks,
            check_column_order=False,
            check_exact=False, rel_tol=1e-5,
        )

    def test_substrate_annotation(self):
        """
        This test is here to demonstrate that silently dropping hmms without
        thresholds is not a good design choice
        """
        annotator = CazyAnnotator(
            hmms=list(HMMLoader.read_hmms(hmmdb_path=self.hmm_file))
        )
        seqs = Sequences.read_sequences_from_file(path=self.seq_file)
        substates = SubstrateTables.load(self.substrate_file)

        results = annotator.annotate(
            sequences=seqs.sequences,
            threads=len(os.sched_getaffinity(0)),
            console=self.console,
        )

        if results is not None:
            annotated_results = substates.annotate_substrate(
                table=results.table,
                level="family",
            ).filter(polars.col("glycan_annotation").is_not_null())

            self.assertEqual(annotated_results.height, 405)

            annotated_results = substates.annotate_substrate(
                table=results.table,
                level="subfamily",
            ).filter(polars.col("glycan_annotation").is_not_null())

            self.assertEqual(annotated_results.height, 395)

        else:
            raise ValueError("Should have gotten results from the annotation!")