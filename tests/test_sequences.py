import unittest
import tempfile
from pathlib import Path

from cayman.annotate.crazy_annotator import Sequences


class Test_Sequences(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.temp_dir = tempfile.TemporaryDirectory()

        double_fasta_content = """>AVQ15184.1
        MYYNFNHYINLGANLEKDGCSFAIYAKNVNSLSLNIFHSSEDTVPYEKHILSPSEHKLGDIWSIFLENIKEGTLYNWEIN
        >AVQ15184.1 blasphemy
        MYYNFNHYINLGANLEKDGCSFAIYAKNVNSLSLNIFHSSEDTVPYEKHILSPSEHKLGDIWSIFLENIKEGTLYNWEIN
        """

        two_fasta_content = """>AVQ15184.1
        MYYNFNHYINLGANLEKDGCSFAIYAKNVNSLSLNIFHSSEDTVPYEKHILSPSEHKLGDIWSIFLENIKEGTLYNWEIN
        >AVQ15184.2
        MYYNFNHYINLGANLEKDGCSFAIYAKNVNSLSLNIFHSSEDTVPYEKHILSPSEHKLGDIWSIFLENIKEGTLYNWEIN
        """

        cls.seq_file = Path(cls.temp_dir.name) / "sequence.fasta"
        cls.seq_file.write_text(two_fasta_content)

        cls.seq_twice_file = Path(cls.temp_dir.name) / "sequence_twice.fasta"
        cls.seq_twice_file.write_text(double_fasta_content)

    @classmethod
    def tearDownClass(cls):
        cls.temp_dir.cleanup()

    def test_load(self):
        # Test error with duplicate accession names
        with self.assertRaises((FileNotFoundError, KeyError)):
            Sequences.read_sequences_from_file(self.seq_twice_file)

        sequences = Sequences.read_sequences_from_file(self.seq_file)

        self.assertEqual(len(sequences), 2)
