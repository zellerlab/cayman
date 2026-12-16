from __future__ import annotations
from dataclasses import dataclass

import os
import logging
import itertools
import collections
from typing import IO, List, Iterable, Optional, Iterator, Literal, BinaryIO, AnyStr
from pathlib import Path
from statistics import geometric_mean

try:
    from importlib.resources import files as resource_files
except ImportError:
    from importlib_resources import files as resource_files  # type: ignore

import rich.progress
import pandas as pd
import numpy as np
import polars
import pyhmmer
from rich.console import Console
from pyhmmer.hmmer import hmmsearch

from . import data

logger = logging.getLogger(__name__)


def is_parquet_file(path: Path) -> bool:
    # Check if the file exists
    if not path.is_file():
        raise FileNotFoundError(f"{path} does not exist.")

    with open(path, "rb") as file:
        peek = file.peek(4)

    return peek.startswith(b"PAR1")


class Sequences:
    def __init__(self, sequences: pyhmmer.easel.DigitalSequenceBlock):
        # indexed builds a name to sequence mapping and fails if there are duplicates
        self.index = sequences.indexed
        self.sequences = sequences

    def __len__(self) -> int:
        return len(self.index)

    @classmethod
    def read_sequences_from_file(
        cls,
        path: AnyStr | os.PathLike[AnyStr] | BinaryIO,
        format: str | None = None,
    ) -> Sequences:
        """
        Read sequences from file and store them in the attribute sequences
        :param path: path to the sequence file
        :return: Sequences
        """
        with pyhmmer.easel.SequenceFile(
            path,
            format=format,
            digital=True,
            alphabet=pyhmmer.easel.Alphabet.amino(),
        ) as f:
            return Sequences(f.read_block())


class HMMLoader(Iterable[pyhmmer.plan7.HMM]):
    def __init__(self, hmms: Iterable[pyhmmer.plan7.HMM]):
        self.hmms = hmms

    def __iter__(self) -> Iterator[pyhmmer.plan7.HMM]:
        return iter(self.hmms)

    @staticmethod
    def _read_hmm_from_file(path: Path|str) -> Iterator[pyhmmer.plan7.HMM]:
        """
        Read HMM from file
        :param path: path to the HMM file
        :return: None
        """
        with pyhmmer.plan7.HMMFile(path) as hmm_file:
            for hmm in hmm_file:
                yield hmm

    @classmethod
    def read_hmms(
        self,
        file_with_paths: Optional[Path]=None,
        hmmdb_path: Optional[Path]=None,
    ) -> HMMLoader:
        """
        Read HMMs from a either a file with paths to HMM files
        Or from a directory containing HMM files
        Or from a single HMM file
        :param file_with_paths: path to the file with paths
        :param hmmdb_path: path to directory of HMMs or single HMM file
        :return: 'HMMLoader'
        """

        if file_with_paths is None and hmmdb_path is not None:
            if hmmdb_path.is_file():
                return HMMLoader(self._read_hmm_from_file(hmmdb_path))
            elif hmmdb_path.is_dir():
                return HMMLoader(
                    itertools.chain.from_iterable(
                        self._read_hmm_from_file(os.path.join(hmmdb_path, f))
                        for f in os.listdir(hmmdb_path)
                    )
                )
            else:
                raise ValueError(
                    f"Encounterd path which isnt a file or a dir at {str(hmmdb_path)}"
                )

        elif hmmdb_path is None and file_with_paths is not None:
            with open(file_with_paths, 'r') as _in:
                return HMMLoader(
                    itertools.chain.from_iterable(
                        self._read_hmm_from_file(f.strip())
                        for f in _in
                    )
                )

        else:
            raise ValueError(
                "Pass either a file with paths or a path to HMMLoader.read_hmms()"
            )

    def write_to_h3m_file(self, output: Path):
        """Write the hmms to a single h3m binary file"""
        output = Path(output).with_suffix(".h3m")
        output.parent.mkdir(parents=True, exist_ok=True)
        with open(output, "wb") as f:
            for hmm in self.hmms:
                hmm.write(f, binary=True)


# TODO in the setup.py download the zenodo repo
# runa static vonverter script wihcih concats and writes them to a binarz h3m file
# and saves them someplace
# the converted hm3 file should live in the annotated folder
# but shouldnt be commited which means add it to the gitignore
# This makes the cli flag hmmdb optional. only if set will the loader take what the user asks

@dataclass(frozen=True)
class CazyHit:
    hmm_name: str
    seq_name: str
    start: int
    end: int
    pvalue: float


class CazyAnnotator:

    def __init__(
        self,
        hmms: Iterable[pyhmmer.plan7.HMM],
    ):
        self.hmms = hmms
        self.background = pyhmmer.plan7.Background(pyhmmer.easel.Alphabet.amino())

    @staticmethod
    def _annotate(
        hmms: Iterable[pyhmmer.plan7.HMM],
        sequences: pyhmmer.easel.SequenceBlock,
        threads: int = 1,
        blacklist: Optional[List[str]] = None, # List of hmm names to skip
        console: rich.console.Console | None = None,
    ) -> Iterator[CazyHit]:

        hmms = iter(hmms)
        if blacklist is not None:
            hmms = (
                hmm
                for hmm in hmms
                if hmm.name not in blacklist
            )

        try:
            first_hmm = next(hmms)
        except StopIteration:
            raise ValueError("No HMMs available for annotation!")

        hmms = list(itertools.chain([first_hmm], hmms))

        with rich.progress.Progress(
            *rich.progress.Progress.get_default_columns(),
            rich.progress.TimeElapsedColumn(),
            rich.progress.MofNCompleteColumn(),
            console=rich.console.Console() if console is None else console,
        ) as progress:

            task_domains = progress.add_task("Annotating", total=len(hmms))
            def callback(h, t):
                progress.update(task_domains, advance=1)

            hmm_hits = hmmsearch(
                queries=hmms,  # only the hmms in the whitelist
                sequences=sequences,
                cpus=threads,
                callback=callback,
                # We always keep this fixed to the hmm db size
                Z=len(hmms),
                # bit_cutoffs=bit_cutoffs,
                # domE is the reporting theshold -
                # setting it means we are stricter than the inclusion threshold
                domE=10,
            )
            for hits in hmm_hits:
                for hit in hits.reported:
                    for domain in hit.domains.reported:
                        # TODO consider envabling this
                        # if domain.pvalue > 0.000645: # the largest pvalue in the cutoffs
                        #     continue

                        yield CazyHit(
                            hmm_name=hits.query.name, # ty:ignore[invalid-argument-type]
                            seq_name=hit.name,
                            start=domain.env_from,
                            end=domain.env_to,
                            pvalue=domain.pvalue,
                            # domain.i_evalue, # Do not collect unless you set Z
                            # domain.c_evalue, # Do not collect unless you set DomZ
                        )

            # hmm names are only needed to match to the thresholds
            # so once we integrate the thresholds, we dont need the names anymore

    def annotate(
            self,
            sequences: pyhmmer.easel.SequenceBlock,
            threads: int = 1,
            blacklist: Optional[List[str]] = None, # List of hmm names to skip
            console: Console | None = None,
        ) -> CazyResultsTable | None:

            if console is None:
                console = Console()

            return CazyResultsTable.create_from_TopHits(
                self._annotate(
                    hmms=self.hmms,
                    sequences=sequences,
                    threads=threads,
                    blacklist=blacklist,
                    console=console,
                ),
            )

    def curate_annotations(
        self,
        thresholds: ThresholdTable,
        cazy_results: CazyResultsTable,
    ) -> pd.DataFrame:

        annotations_with_fold_counts = cazy_results.apply_thresholds(
            thresholds=thresholds,
        ).to_pandas() # TODO only this line causes the pyarrow dependency

        annotations_with_fold_counts = annotations_with_fold_counts.groupby(['sequenceID', "family"])
        annotations_with_fold_counts_series = []
        names = []
        for name, group in annotations_with_fold_counts:
            names.append(name)
            annotations_with_fold_counts_series.append(group)

        annotations_with_fold_counts_series = pd.Series(annotations_with_fold_counts_series)
        
        logger.info("Merging annotations...")
        annotations_filtered = pd.concat(list(annotations_with_fold_counts_series.apply(CazyAnnotator.merge_annots)))

        tmp2 = annotations_filtered.groupby("sequenceID")
        aSeries = []
        names = []
        for name, group in tmp2:
            names.append(name)
            aSeries.append(group)
        aSeries = pd.Series(aSeries)
        logger.info("Resolving overlapping annotations...")
        annotations_filtered = pd.concat(list(aSeries.apply(CazyAnnotator.resolve_overlapping_annotations)))

        # Write start and end coordinates out as integers and not floats
        annotations_filtered['start'] = [int(x) for x in annotations_filtered['start']]
        annotations_filtered['end'] = [int(x) for x in annotations_filtered['end']]
        annotations_filtered['annotLength'] = annotations_filtered['end'] - annotations_filtered['start']
        annotations_filtered = annotations_filtered[[True if x >= 10 else False for x in list(annotations_filtered['annotLength'])]]

        annotations_filtered['start_protein'] = annotations_filtered['start']
        annotations_filtered['end_protein'] = annotations_filtered['end']

        ## TRANSFORM INTO NUCLEOTIDE COORDINATES!
        annotations_filtered['start'] = [(x * 3) - 2 for x in annotations_filtered['start']]
        annotations_filtered['end'] = [x * 3 for x in annotations_filtered['end']]
        annotations_filtered['annotLength'] = [x * 3 for x in annotations_filtered['annotLength']]
        #annotations_filtered.to_csv(base_dir + "/" + gc_name + "_all_v3_FINAL.csv", index = False)      
        
        return annotations_filtered

    @staticmethod
    def resolve_overlapping_annotations(df):

        # NOTE
        # Conceptually this fn resolves cases where multiple regions
        # (from the merging done in merge_annots) overlapp.
        # These regions will stem from different CAZy families
        # Instead of reporting them all, we select the best region per residue
        # by taking the hmm with the lowest p-value
        # this means that for this example:
        # Annotation A: 100-200, p=1e-50 (has lower p-value)
        # Annotation B: 150-250, p=1e-10
        # you would get:
        # 100-200 -> A (since better p-value it is reported in full)
        # 200-250 -> B (this one is truncated silently!)
        # I think the fact that it is reporting truncated regions
        # for the overlapping partner with the higher p-value is a conceptual issue.
        # I think the clean way (and more performant way) to do it would be
        # to discard the overlap with the higher p-value entirely

        if df.shape[0] == 1:
            return(df)

        if all(df['pvalue'] == 0):
            df['pvalue'] = 1E-500
        else:
            smallestNonZero = min([x for x in df['pvalue'] if x > 0])
            df['pvalue'] = [x if x > 0 else smallestNonZero for x in df['pvalue']]

        #numberFolds = len(list(set(list(df['fold']))))
        df['start'] = [int(x) for x in df['start']]
        df['end'] = [int(x) for x in df['end']]
        ranges = [list(range(x,y)) for x, y in zip(df['start'], df['end'])]
        cc = collections.defaultdict(int)
        # Get geomtric mean p-value over folds within a residue
        p_vals = list(df['pvalue'])
        families = list(df['family'])
        p_vals_dict = collections.defaultdict(dict)
        for i_r in range(len(ranges)):
            for i in ranges[i_r]:
                ## cc is like a depth of coverage dict.
                cc[i] += 1
                p_vals_dict[i][i_r] = p_vals[i_r]
        #print(p_vals_dict)

        ranges = ranges
        final_ranges = dict()
        # loop over residues, memorizing the 'range to take' by taking that range that correspond to the smallest p-value
        # Save it in final_ranges
        for residue in sorted(cc):
            #coverage = cc[residue]
            p_values = p_vals_dict[residue]
            #print(p_values)
            smallest_p_value = None
            range_i_to_take = None
            #print("I have {} p-values".format(len(p_values)))
            for range_index, p_value in p_values.items():
                #print(range_index, p_value)
                if smallest_p_value is None or p_value < smallest_p_value:
                    #print("Updating smallest_p_value")
                    smallest_p_value = p_value
                    range_i_to_take = range_index
            final_ranges[residue] = range_i_to_take

        # Loop over chosen ranges
        oldRangeIndex = None
        rangesOut = []
        currentRange = []
        for residue in sorted(cc):
            currentRangeIndex = final_ranges[residue]
            #print(oldRangeIndex, currentRangeIndex)
            if oldRangeIndex is None or (oldRangeIndex) == currentRangeIndex:
                #print("Appending to current range")
                currentRange.append([residue, currentRangeIndex])
            else:
                if len(currentRange) > 1:
                    rangesOut.append(currentRange)
                currentRange = []
            oldRangeIndex = currentRangeIndex

        # Append final range...
        if len(currentRange) > 1:
            rangesOut.append(currentRange)

        ranges = []
        # There's a one-off problem with the index, fixing it here
        for i, r in enumerate(rangesOut):
            if i >= 1:
                ranges.append([r[0][0] -1, r[-1][0]])
            else:
                ranges.append([r[0][0], r[-1][0]])
        #ranges = [[x[0][0], x[-1][0]] for x in rangesOut]
        pvals_fin = [p_vals[x[0][1]] for x in rangesOut]
        families = [families[x[0][1]] for x in rangesOut]

        out = pd.DataFrame({"sequenceID" : [list(df['sequenceID'])[0]] * len(ranges),
                        "start" : [x[0] for x in ranges],
                        "end" : [x[1] for x in ranges],
                        'pvalue' : pvals_fin,
                        'family' : families})
        return(out)

    @staticmethod
    def merge_annots(df):
        
        # NOTE
        # So conceptually this fn is supposed to execute this paragraph from the paper:
        # "we kept only those residues where at least
        # half the fold-specific HMMs (rounded up) yielded a significant hit."

        # But in practise it also has to aggregate the p-values from multiple hmms
        # The latter is accomplished by:
        # - assigning the p-value from the hmm to each residue it hit (residue level)
        # - for residues hit by multiple hmms, take the geometric mean
        # - now we have again 1 p-value per residue
        # - calculate the geometric mean over p-values in the region
        # - in summary it does geometric means twice: fold -> residue -> region
        # This is residue level calculation is very costly
        # and also conceptually questionable

        # NOTE
        # In the future we will probably move towards a version where
        # instead of a majority vote we will randomly (seeded) select one HMM per fold
        # this avoids a) the performance penalty for running all HMMs
        # b) it avoids the difficulties of merging regions and potentially having to avg
        # then instead, users can just disentangle overlapping domains (which will
        # always come from different families), keeping the lowest pvalue
        # Though for the purposes of substrate annotation, that is not even not needed

        # NOTE the only issue with this is that cayman only keeps an HMM family hit if a
        # majority of its HMM folds agree (on a per residue basis). Thus it could be 
        # that if without the majority voting, minority HMMs might pass if they are 
        # randomly selected through the seed. This majority voting is also harsh for
        # families with 2 and 4 folds. 2 and 3 folds must agree respectively

        # Emulate scipy.stats.mstats.gmean
        def gmean(iterable):
            if all(x == 0 for x in iterable):
                return 0
            else:
                return(geometric_mean(iterable))

        numFolds = list(df['num_folds'])[0]
        if (np.isnan(numFolds)):
            numFolds = 1
        foldCutoff = round(numFolds/2)

        if all(df['pvalue'] == 0):
            df['pvalue'] = 1E-500
        else:
            smallestNonZero = min([x for x in df['pvalue'] if x > 0])
            df['pvalue'] = [x if x > 0 else smallestNonZero for x in df['pvalue']]
        #numberFolds = len(list(set(list(df['fold']))))
        ranges = [list(range(x,y)) for x, y in zip(df['start'], df['end'])]
        cc = collections.defaultdict(int)
        # Get geomtric mean p-value over folds within a residue
        p_vals = list(df['pvalue'])
        p_vals_dict = collections.defaultdict(list)
        for i_r in range(len(ranges)):
            for i in ranges[i_r]:
                cc[i] += 1
                p_vals_dict[i].append(p_vals[i_r])
        for index, entry in p_vals_dict.items():
            p_vals_dict[index] = gmean(entry)
        # Merge ranges
        ranges = []
        currentRange = []
        oldKey = None
        for key in sorted(cc):
            value = cc[key]
            if value > foldCutoff:
                if oldKey is None or (oldKey+1) == key :
                    currentRange.append(key)
                else:
                    #print('appending range')
                    if len(currentRange) > 1:
                        ranges.append(currentRange)
                    currentRange = []
                oldKey = key
        if len(currentRange) > 1:
            ranges.append(currentRange)
        ranges = [range(x[0], x[-1]) for x in ranges]
        # Get get geomtric mean of p-values within a range
        pvals_fin = []
        tmp = []
        for r in ranges:
            for i in r:
                tmp.append(p_vals_dict[i])
            pvals_fin.append(gmean(tmp))
        ranges = [list(x) for x in ranges]
        #return(ranges)
        ranges = [[x[0], x[-1]] for x in ranges]
        out = pd.DataFrame({"sequenceID" : [list(df['sequenceID'])[0]] * len(ranges),
                        "start" : [x[0] for x in ranges],
                        "end" : [x[1] for x in ranges],
                        'pvalue' : pvals_fin,
                            # CAREFUL: This only makes sense if you group by family, otherwise this will introduce bugs!
                        'family' : [list(df['family'])[0]] * len(ranges)})
        return(out)


class CazyResultsTable:
    schema = polars.Schema(
        {
            "hmm": polars.Categorical("hmm"),
            "sequenceID": polars.Categorical("sequenceID"),
            "start": polars.UInt32,
            "end": polars.UInt32,
            "pvalue": polars.Float64,
            "family": polars.Categorical("family"),
            "familyType": polars.Categorical("familyType"),
            "fold": polars.UInt8,
        }
    )

    def __init__(self, table: polars.DataFrame):
        self.table = table.select(
            [
                "hmm",
                "sequenceID",
                "start",
                "end",
                "pvalue",
                "family",
                "familyType",
                "fold",
            ]
        )
        self._validate()

    def _validate(self):
        if isinstance(self.table, polars.DataFrame):
            if self.table.schema != self.schema:
                raise ValueError(f"Got wrong schema. Expected {self.schema}")
        else:
            raise TypeError(f"Expected polars DataFrame but got {type(self.table)}")

    @classmethod
    def load(cls, file: str | Path) -> CazyResultsTable:
        if is_parquet_file(Path(file)):
            tbl = polars.read_parquet(file)
        else:
            tbl = polars.read_csv(file, separator="\t", schema_overrides=cls.schema)

        return CazyResultsTable(tbl)

    def dump(
        self,
        file: str | Path | IO[bytes],
        format: Literal["tsv", "parquet", "csv"] = "parquet",
    ):
        if format == "parquet":
            self.table.write_parquet(file)
        elif format == "tsv":
            self.table.write_csv(file, separator="\t")
        elif format == "csv":
            self.table.write_csv(file)
        else:
            raise NotImplementedError

    @classmethod
    def create_from_TopHits(
        cls,
        hits: Iterable[CazyHit],
    ) -> CazyResultsTable | None:
        tbl_data = collections.defaultdict(list)
        for hit in hits:
            tbl_data["hmm"].append(hit.hmm_name)
            tbl_data["sequenceID"].append(hit.seq_name)
            tbl_data["start"].append(hit.start)
            tbl_data["end"].append(hit.end)
            tbl_data["pvalue"].append(hit.pvalue)

        if not tbl_data:
            return None # report in caller

        results = polars.from_dict(data=tbl_data,schema_overrides=cls.schema)

        hmms = (
            results.select("hmm")
            .unique()
            .with_columns(polars.col("hmm").cast(polars.String))
            .with_columns(
                # GH13_1__GH13_1__fold1.mafft   -> GH13_1
                # GH13__GH13__fold5.mafft       -> GH13
                # family is something with a pattern like GH13 or GH13_1
                polars.col("hmm").str.extract(r"^(.*?)__", 1).alias("family"),
                polars.col("hmm").str
                .extract(r"fold(\d+)", 1) # capture digits after "fold"
                .cast(polars.UInt8)
                .alias("fold")
            )
            # Process hmm name into family, familyType and fold columns
            .with_columns(
                polars.col("family").str.replace_all(r"[_\d]", "").alias("familyType")
                .cast(polars.Categorical("familyType")),
                polars.col("family").cast(polars.Categorical("family")),
                polars.col("hmm").cast(polars.Categorical("hmm")),
            )
        )

        df = (
            results
            .join(
                other=hmms,
                on="hmm",
                how="left",
            )
        )

        return CazyResultsTable(df)

    def apply_thresholds(self, thresholds: ThresholdTable) -> polars.DataFrame:
        # NOTE I am returning a DataFrame instead of a CazyResultsTable because the
        # later merge function needs the num_folds column to be there
        return (
            self.table
            .join(
                other=thresholds.table,
                on=["family", "fold", "familyType"],
                how="left",
            )
            # in case of no cutoff we use the median familty cutoff
            .join(
                thresholds.familyType_median_cutoffs,
                on="familyType",
                how="left",
            )
            # NOTE
            # where the cutoff is none, replace it with the median cutoff
            # of the enitre Cazyme familyType (e.g. CBM or GH)
            .with_columns(
                polars.coalesce(
                    polars.col("cutoff"),
                    polars.col("median_cutoff")
                ).alias("cutoff")
            )
            .drop("median_cutoff")
            # filter by fold and family specific pvalue threshold
            .filter(polars.col("pvalue")<polars.col("cutoff")) # NOTE the < and not <=!
        )


class ThresholdTable:
    _load_schema = polars.Schema(
        {
            # "Unnamed: 0": polars.UInt32,
            "cutoff": polars.Float64,
            # "F1": polars.Float64,
            # "predictedPos": polars.UInt32,
            # "Ps": polars.UInt32,
            "family": polars.String,
            "fold": polars.UInt8,
        }
    )

    schema = polars.Schema(
        {
            "cutoff": polars.Float64,
            "family": polars.Categorical("family"),
            "fold": polars.UInt8,
            "familyType": polars.Categorical("familyType"),
            "num_folds": polars.UInt8,
        }
    )
    # NOTE that the cutoffs v3 table includes useless columns
    # that we never ever use anyway. I just skip them to keep the code clean

    def __init__(self, table: polars.DataFrame):
        self.table = table.select(
            [
                # "Unnamed: 0",
                "cutoff",
                # "F1",
                # "predictedPos",
                # "Ps",
                "family",
                "fold",
            ]
        )
        self._preprocess() # TODO this is all unnecessary and can be saved in the tbl
        self._validate()

    def _validate(self):
        if isinstance(self.table, polars.DataFrame):
            if self.table.schema != self.schema:
                raise ValueError(
                    f"Got wrong schema. Expected {self.schema} "
                    f"but got {self.table.schema}"
                )
        else:
            raise TypeError(f"Expected polars DataFrame but got {type(self.table)}")

    @classmethod
    def load(cls, file: str | Path) -> ThresholdTable:
        if is_parquet_file(Path(file)):
            tbl = polars.read_parquet(file, columns=cls._load_schema.names())
        else:
            tbl = polars.read_csv(
                file,
                columns=cls._load_schema.names(),
                schema_overrides=cls._load_schema,
            )

        return ThresholdTable(tbl)

    @property
    def hmms_which_will_be_skipped(self) -> List[str]:
        """
        Identify the HMMs for which only some members of the family have a threshold
        I do this because hits to these hmms will be skipped silently in cayman
        In order to replicate this behaviour,
        it is most efficient to simply never annotate with these hmms in the first place

        Returns list of str of hmm names

        Note:
            - I make no judgement on wether this is wise or not
            (actually I think its stupid but whatever)
        """
        # make a df of all the families with cutoffs
        # and all the folds that should be there
        expected = (
            self.table
            .select(["family"])
            .unique()
            .with_columns(
                fold=polars.lit([1, 2, 3, 4, 5])
            )
            .explode("fold")
        )

        # do an anti join of the expected family-fold cobminations with existing ones
        # to get a df of all the misssing family-fold combinations
        # for which we lack threshodls
        missing = (
            expected
            .join(
                other=self.table.select(["family", "fold"]),
                on=["family", "fold"],
                how="anti",
            )
            .with_columns(
                hmm_name=polars.col("family")
                + "__" + polars.col("family") +
                "__fold" + polars.col("fold").cast(polars.String) + ".mafft"
            )
            ["hmm_name"].to_list()
        )
        return missing

    @property
    def familyType_median_cutoffs(self) -> polars.DataFrame:
        return (
            self.table
            .group_by("familyType")
            .agg(
                polars.col("cutoff").median().alias("median_cutoff"),
            )
        )

    def _preprocess(self):
        counts = (
            self.table
            .group_by("family")
            .agg(
                polars.col("fold").len().alias("num_folds").cast(polars.UInt8),
            )
        )
        self.table = (
            self.table
            .with_columns(
                polars.col("family")
                # we keep only the letters
                .str.replace_all(r"[_\d]", "") # remove underscores and digits
                .alias("familyType")
                .cast(dtype=polars.Categorical("familyType")),
            )
            .join(
                other=counts,
                how="left",
                on="family",
            )
            .with_columns(
                polars.col("family").cast(dtype=polars.Categorical("family"))
            )
        )


class SubstrateTables:
    _load_schema = polars.Schema(
        {
            "substrate_origin": polars.String,
            "function_in_origin": polars.List(polars.String),
            "function_at_destination_1": polars.List(polars.String),
            "function_at_destination_2": polars.List(polars.String),
            "function_at_destination_3": polars.List(polars.String),
            "Family": polars.String,
            "Subfamily": polars.String,
            "description": polars.String,
            "glycan_annotation": polars.List(polars.String),
            "dbCAN3_substrate": polars.List(polars.String),
            "agreement": polars.String,
            "comments": polars.String,
        }
    )

    schema = polars.Schema(
        {
            "Family": polars.Categorical("family"),
            "Subfamily": polars.Categorical("family"),
            "function_at_destination_1":  polars.List(polars.Categorical("function_at_destination_1")),
            "function_at_destination_2":  polars.List(polars.Categorical("function_at_destination_2")),
            "function_at_destination_3":  polars.List(polars.Categorical("function_at_destination_3")),
            "glycan_annotation":  polars.List(polars.Categorical("glycan_annotation")),
            "dbCAN3_substrate":  polars.List(polars.Categorical("dbCAN3_substrate")),
        }
    )
    # NOTE that the cutoffs v3 table includes useless columns
    # that we never ever use anyway. I just skip them to keep the code clean

    def __init__(self, table: polars.DataFrame):
        t = table.select(self.schema.names()).cast(dtypes=self.schema)

        if isinstance(t, polars.DataFrame):
            if t.schema != self.schema:
                raise ValueError(
                    f"Got wrong schema. Expected {self.schema} "
                    f"but got {t.schema}"
                )
        else:
            raise TypeError(f"Expected polars DataFrame but got {type(t)}")

        families_without_subfamilies = (
            t.group_by("Family").len().filter(polars.col("len")==1)["Family"]
        )

        self.family_table = (
            t.filter(polars.col("Family")==polars.col("Subfamily")).drop("Family")
            .rename({"Subfamily": "family"})
        )
        self.subfamily_table = (
            t
            .filter(
                # those families with no subfamilies OR
                (polars.col("Family").is_in(families_without_subfamilies.implode()))
                # those where family != subfamily -> i.e. the specific subfamilies
                | (polars.col("Family")!=polars.col("Subfamily"))
            )
            .drop("Family")
            .rename({"Subfamily": "family"})
        )

    @classmethod
    def load(cls, file: str | Path | None = None) -> SubstrateTables:
        if file is None:
            file = Path(
                resource_files(data)  # ty:ignore[invalid-argument-type]
                .joinpath("cazy_substrate_annotations.parquet")
            ).resolve()

        if is_parquet_file(Path(file)):
            tbl = polars.read_parquet(file, columns=cls._load_schema.names())
        else:
            raise ValueError("Expected substrate table in parquet format.")
        return SubstrateTables(tbl)

    def annotate_substrate(
        self,
        table: polars.DataFrame,
        level: Literal["family", "subfamily"],
    ) -> polars.DataFrame:
        """
        Annotate the given table of CAZy HMM hits with substrates.
        Annotate at either the 'family' or the 'subfamily' level.

        Note:
            Generally annotating at the subfamily level is preferred but it may not
            annotate genes which could only be assinged a CAZy family (for example GH13)
            but not a subfamily (like GH13_1)

        Note:
            Generally the most structured substrate annotations are those curated
            by Ducarmon et al. namely 'function_at_destination_n' n=[1,2,3]
        """

        if "family" not in table.columns:
            raise ValueError("Expecting input table to contain HMM 'family' column")

        if table["family"].dtype != polars.Categorical("family"):
            table = table.cast({"family": polars.Categorical("family")})

        if level == "family":
            substrates = self.family_table
            t = table.with_columns(
                polars.col("family").cast(polars.String)
                .str.split("_").list.first().alias("_family")
                .cast(polars.Categorical("family"))
            )
        elif level == "subfamily":
            substrates = self.subfamily_table
            t = table.with_columns(polars.col("family").alias("_family"))
        else:
            raise ValueError(
                f"Unexpected substrate annotation level {level}. Pick 'family' or 'subfamily'")

        return (
            t
            .join(
                other=substrates,
                left_on="_family",
                right_on="family",
                how="left",
            )
            .drop("_family")
        )
