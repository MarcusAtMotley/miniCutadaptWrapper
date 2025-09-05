#!/usr/bin/env -S uv run --script
#./
# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "cutadapt",
#   "pyyaml",
#   "tqdm",
#   "biopython",
#   "loguru",
# ]
# ///
"""
portable_cutadapt_wrapper.py
Marcus Viscardi, 8/19/2025

General goal of this script is to build a simple wrapper of cutadapt and leverage
uv so that it can be run on different devices with ease!

We'll want defaults for the parser based on our basic NNSR and mNNSR barcodes,
and then allow for some flexibility in the command line arguments.

Let's use a yml file to store the defaults, so that we can easily change them
as we use different barcode options!
"""
from sys import executable
from pathlib import Path
from typing import Tuple
from json import load
from subprocess import run

import tqdm.auto as tqdm
from Bio import SeqIO

from tempfile import NamedTemporaryFile

from loguru import logger
import sys

VALID_LOG_LEVELS = ["TRACE", "DEBUG", "INFO", "SUCCESS", "WARNING", "ERROR", "CRITICAL"]

class PairedEndCutAdaptRunner:
    def __init__(self,
                 fastq_r1: Path,
                 fastq_r2: Path,
                 output_dir: Path,
                 output_name_override: str = None,
                 adapter_name: str = None,
                 adapter_sequence: str = None,
                 error_rate: float = 0.0,
                 reverse_complement_search: bool = False,
                 min_overlap: int = 6,
                 action: str = "trim",
                 flip_reads: bool = False,
                 subsample: int = -1,
                 **kwargs
                 ):

        self.flip_reads = flip_reads
        if flip_reads:
            self.read_1 = fastq_r2
            self.read_2 = fastq_r1
        else:
            self.read_1 = fastq_r1
            self.read_2 = fastq_r2
        self.adapter_name = adapter_name if adapter_name else "Adapter"
        self.adapter_sequence = adapter_sequence
        assert adapter_sequence is not None, "Adapter sequence must be provided."
        self.error_rate = error_rate
        self.reverse_complement_search = reverse_complement_search
        self.min_overlap = min_overlap
        self.action = action
        assert self.action in ("trim", "retain", "none", "mask", "crop", "lowercase")
        self.output_dir = output_dir
        if isinstance(self.output_dir, str):
            self.output_dir = Path(self.output_dir)
        if output_dir is None:
            logger.info(f"Output directory not provided. Going to try to make a subdirectory called 'cutadapt' next to the R1 read.")
            self.output_dir = self.read_1.parent / "cutadapt"
        if not self.output_dir.exists():
            if not kwargs.get("do_not_make_output_dir", False):
                self.output_dir.mkdir(parents=True, exist_ok=True)
            else:
                raise FileNotFoundError(f"Output directory {self.output_dir} does not exist and "
                                        "do_not_make_output_dir is set to True. Please create the directory manually.")
        if not self.output_dir.exists():
            # Weird situtaion where the output directory does not exist, but we are not allowed to create it.
            # Roll back to the parent directory of the first read.
            logger.info(f"Output directory {self.output_dir} does not exist and could not be created(?) "
                  f"Using parent directory of R1 read instead.")
            self.output_dir = self.read_1.parent
        assert self.output_dir.exists(), f"Output directory {self.output_dir} does not exist. Please create it manually."

        self.output_name_override = output_name_override
        if not self.output_name_override:
            logger.debug("No output name override, using default name.")
            self.output_file_r1 = self.output_dir / self.read_1.name.replace(".fastq", ".cutadapt.fastq")
            self.output_file_r2 = self.output_dir / self.read_2.name.replace(".fastq", ".cutadapt.fastq")
            self.json_report = self.output_dir / f"{self.read_1.name}.cutadapt.json"
            self.txt_report = self.output_dir / f"{self.read_1.name}.cutadapt.txt"
        else:
            logger.debug(f"Output name override: {self.output_name_override}")
            self.output_file_r1 = self.output_dir / f"{self.output_name_override}_R1.cutadapt.fastq"
            self.output_file_r2 = self.output_dir / f"{self.output_name_override}_R2.cutadapt.fastq"
            self.json_report = self.output_dir / f"{self.output_name_override}.cutadapt.json"
            self.txt_report = self.output_dir / f"{self.output_name_override}.cutadapt.txt"

        # This needs to be last so the output files are set correctly!
        if subsample > 0:
            max_pairs = subsample
            tmp_r1 = NamedTemporaryFile(delete=False, suffix=".fastq")
            tmp_r2 = NamedTemporaryFile(delete=False, suffix=".fastq")
            logger.info(f"Subsampling {max_pairs} pairs from R1/R2 reads.")
            with open(self.read_1, "r") as r1, open(self.read_2, "r") as r2, \
                 open(tmp_r1.name, "w") as out_r1, open(tmp_r2.name, "w") as out_r2:
                for i in range(max_pairs):
                    for _ in range(4):
                        out_r1.write(r1.readline())
                    for _ in range(4):
                        out_r2.write(r2.readline())
            self.read_1 = Path(tmp_r1.name)
            self.read_2 = Path(tmp_r2.name)
        self.double_tagged_reads = -1
        self.single_tagged_reads = -1
        self.untagged_reads = -1
        self.frac_tagged_reads = -1


    def run(self, threads=1, extra_params=None, quiet=False, **kwargs) -> Tuple[str, str]:
        cutadapt_call = [
            executable, "-m", "cutadapt",
            f"--action={self.action}",
            "-j", str(threads),
        ]
        cutadapt_call.extend(["-g", f"{self.adapter_name}={self.adapter_sequence}"])
        cutadapt_call.extend(["-G", f"{self.adapter_name}={self.adapter_sequence}"])
        add_to_cutadapt_call = [
            "--overlap", str(self.min_overlap),
            "--error-rate", str(self.error_rate),
            "--rename", "'{id} Barcode={r1.adapter_name}:{r2.adapter_name} Seq={r1.match_sequence}:{r2.match_sequence} {comment}'",
            str(self.read_1), str(self.read_2),
            "-o", str(self.output_file_r1), "-p", str(self.output_file_r2),
            f"--json={self.json_report}",
            # f"--wildcard-file={self.wildcard_report}",
        ]
        cutadapt_call.extend(add_to_cutadapt_call)

        if self.reverse_complement_search:
            cutadapt_call.append("--rc")
        if isinstance(extra_params, list) or isinstance(extra_params, tuple):
            cutadapt_call.extend(extra_params)
        elif isinstance(extra_params, str):
            cutadapt_call.append(extra_params)
        if quiet:
            cutadapt_call.append("--quiet")
        # print("Running cutadapt with the following command:")
        # print(" ".join(cutadapt_call))
        logger.debug(f"Running cutadapt with the following command: {' '.join(cutadapt_call)}")
        result = run(cutadapt_call, capture_output=True, text=True)
        logger.debug(f"Cutadapt completed with return code {result.returncode}. ")
        if result.returncode != 0:
            raise RuntimeError(f"Cutadapt failed: {result.stderr}")
        with open(self.txt_report, "w") as f:
            f.write(result.stdout)
        return result.stdout, result.stderr

    def read_json_report(self) -> dict:
        if not self.json_report.exists():
            raise FileNotFoundError(f"JSON report {self.json_report} does not exist.")
        with open(self.json_report, 'r') as f:
            return load(f)

    def print_quick_report(self):
        if not self.json_report.exists():
            raise ValueError("JSON report not set. Run the cutadapt command first. Or use read_json_report() to load it.")
        report = self.read_json_report()
        read_counts = report.get('read_counts', {})
        total_out_reads = read_counts.get('output', 0)
        total_found_adapters_r1 = read_counts.get('read1_with_adapter', 0)
        total_found_adapters_r2 = read_counts.get('read2_with_adapter', 0)
        # Lets turn this whole thing into a single string for easy logging
        quick_report = (
            f"Quick Report:\n"
            f"\tInput files: {self.read_1}, {self.read_2}\n"
            f"\tOutput files: {self.output_file_r1}, {self.output_file_r2}\n"
            f"\tAdapter sequence: {self.adapter_sequence}\n"
            f"\tTotal output reads:       {total_out_reads:>9} reads\n"
            f"\tTotal reads with adapter R1: {total_found_adapters_r1:>9} "
            f"reads ({total_found_adapters_r1 / total_out_reads:.2%})\n"
            f"\tTotal reads with adapter R2: {total_found_adapters_r2:>9} "
            f"reads ({total_found_adapters_r2 / total_out_reads:.2%})\n"
            f"\tTotal adapters found: {total_found_adapters_r1 + total_found_adapters_r2:>9} reads "
            f"({(total_found_adapters_r1 + total_found_adapters_r2) / total_out_reads:.2%})\n"
            f"\tJSON report: {self.json_report}\n"
            f"\tText report: {self.txt_report}\n"
        )
        logger.info(quick_report)

    def provide_mini_results_dict(self):
        """
        Provides a mini results dictionary with basic information about the run.
        """
        if not self.json_report.exists():
            raise ValueError("JSON report not set. Run the cutadapt command first. Or use read_json_report() to load it.")
        report = self.read_json_report()
        read_counts = report.get('read_counts', {})
        total_out_reads = read_counts.get('output', 0)
        total_found_adapters_r1 = read_counts.get('read1_with_adapter', 0)
        total_found_adapters_r2 = read_counts.get('read2_with_adapter', 0)

        return {
            "output_file_r1": str(self.output_file_r1),
            "output_file_r2": str(self.output_file_r2),
            "adapter_sequence": self.adapter_sequence,
            "total_output_reads": total_out_reads,
            "total_found_adapters_r1": total_found_adapters_r1,
            "total_found_adapters_r2": total_found_adapters_r2,
            "percentage_found_r1": (total_found_adapters_r1 / total_out_reads * 100) if total_out_reads > 0 else 0,
            "percentage_found_r2": (total_found_adapters_r2 / total_out_reads * 100) if total_out_reads > 0 else 0,
            "overall_percentage_barcoded": self.frac_tagged_reads,
            "number_tagged": self.single_tagged_reads + self.double_tagged_reads,
            "number_double_tagged": self.double_tagged_reads,
            "number_single_tagged": self.single_tagged_reads,
            "number_untagged": self.untagged_reads,
            "whole_output_json": report,
        }

    def update_json_report(self):
        # We want to load the existing json report, update it with the new information, and then write it back out.
        if not self.json_report.exists():
            raise ValueError("JSON report not set. Run the cutadapt command first. Or use read_json_report() to load it.")
        report = self.read_json_report()
        add_on_info = {
            "adapter_name": self.adapter_name,
            "adapter_sequence": self.adapter_sequence,
            "output_file_r1": str(self.output_file_r1),
            "output_file_r2": str(self.output_file_r2),
            "number_double_tagged": self.double_tagged_reads,
            "number_single_tagged": self.single_tagged_reads,
            "number_untagged": self.untagged_reads,
            "overall_percentage_barcoded": self.frac_tagged_reads,
            "number_tagged": self.single_tagged_reads + self.double_tagged_reads,
        }
        report.update({"additional_info": add_on_info})
        with open(self.json_report, 'w') as f:
            import json
            json.dump(report, f, indent=2)
        logger.success(f"JSON report updated successfully.")

    def split_tagged_and_untagged_reads(self,
                                        name_for_hits: str = "tagged",
                                        name_for_misses: str = "untagged",
                                        ) -> None:
        """
        Splits the reads into tagged and untagged based on the presence of adapter sequence.
        """
        tagged_fastq_r1 = self.output_file_r1.with_suffix(f".{name_for_hits}.fastq")
        tagged_fastq_r2 = self.output_file_r2.with_suffix(f".{name_for_hits}.fastq")
        untagged_fastq_r1 = self.output_file_r1.with_suffix(f".{name_for_misses}.fastq")
        untagged_fastq_r2 = self.output_file_r2.with_suffix(f".{name_for_misses}.fastq")
        with open(tagged_fastq_r1, 'w') as tagged_r1,\
             open(tagged_fastq_r2, 'w') as tagged_r2,\
             open(untagged_fastq_r1, 'w') as untagged_r1,\
             open(untagged_fastq_r2, 'w') as untagged_r2:
            iterator = tqdm.tqdm(enumerate(zip(SeqIO.parse(self.output_file_r1, "fastq"),
                                               SeqIO.parse(self.output_file_r2, "fastq"))),
                                 total=sum(1 for _ in SeqIO.parse(self.output_file_r1, "fastq")))
            single_tags, double_tags, untags = 0, 0, 0
            for i, (record_r1, record_r2) in iterator:
                comments_r1 = record_r1.description.split()
                comments_r2 = record_r2.description.split()
                assert comments_r1[1:2] == comments_r2[1:2], \
                    (f"Comments do not match between R1 and R2: {comments_r1} vs {comments_r2}. "
                     f"Could read order have been changed?")
                barcode_1, barcode_2 = comments_r1[1].split("=")[1].split(":")
                if barcode_1 == self.adapter_name and barcode_2 == self.adapter_name:
                    # This is a double tagged read (interesting? wouldn't expect this!)
                    SeqIO.write(record_r1, tagged_r1, "fastq")
                    SeqIO.write(record_r2, tagged_r2, "fastq")
                    double_tags += 1
                elif barcode_1 == self.adapter_name or barcode_2 == self.adapter_name:
                    # This is a tagged read (one of the reads has the adapter)
                    SeqIO.write(record_r1, tagged_r1, "fastq")
                    SeqIO.write(record_r2, tagged_r2, "fastq")
                    single_tags += 1
                else:
                    # This is an untagged read
                    SeqIO.write(record_r1, untagged_r1, "fastq")
                    SeqIO.write(record_r2, untagged_r2, "fastq")
                    untags += 1
                if (i % 100 == 0 and i > 0) or i == len(iterator)-1:
                    iterator.set_description(f"Splitting reads: "
                                             f"{name_for_hits.title()}: {single_tags} ({single_tags / i:.1%}) "
                                             f"Double {name_for_hits.title()}: {double_tags} ({double_tags / i:.1%}) "
                                             f"{name_for_misses.title()}: {untags} ({untags / i:.1%})")
        logger.debug(f"Tagged reads written to {tagged_fastq_r1} and {tagged_fastq_r2}.")
        logger.debug(f"Untagged reads written to {untagged_fastq_r1} and {untagged_fastq_r2}.")
        logger.success(f"{name_for_hits.title()}: {single_tags} ({single_tags / i:.1%}) "
                    f"Double {name_for_hits.title()}: {double_tags} ({double_tags / i:.1%}) "
                    f"{name_for_misses.title()}: {untags} ({untags / i:.1%})")
        # Now we should delete the original output files, since we have split them
        try:
            self.output_file_r1.unlink(missing_ok=True)
            self.output_file_r2.unlink(missing_ok=True)
        except Exception as e:
            logger.info(f"Could not delete original output files: {e}")
            logger.info("You may want to delete them manually if you don't need them anymore.")
        self.double_tagged_reads = double_tags
        self.single_tagged_reads = single_tags
        self.untagged_reads = untags
        self.frac_tagged_reads = (single_tags + double_tags) / (single_tags + double_tags + untags) if (single_tags + double_tags + untags) > 0 else 0



def parse_args():
    import argparse
    parser = argparse.ArgumentParser(description="Run cutadapt on paired-end FASTQ files.")
    parser.add_argument("fastq_r1", type=Path, help="Path to the first FASTQ file (R1).")
    parser.add_argument("fastq_r2", type=Path, help="Path to the second FASTQ file (R2).")
    parser.add_argument("-c", "--config-file", type=Path, default=None,
                        help="Path to a YAML configuration file with default parameters.")
    parser.add_argument("--output-dir", type=Path, required=False, default=None,
                        help="Directory to save output files. Defaults to the directory of the input files.")
    parser.add_argument("--do-not-make-output-dir", action='store_true',
                        help="Do not create the output directory if it does not exist. "
                             "This will raise an error if the directory does not exist.")
    parser.add_argument("--output-name-override", type=str, default=None,
                        help="Override for output file names. [default, input_file_name+.cutadapt.<suffix>].")
    parser.add_argument("--adapter-name", type=str, default=None,
                        help="Name of the adapter sequence.")
    parser.add_argument("--adapter-sequence", type=str, required=False, default=None,
                        help="Adapter sequence to search for. Can be complete, or partial if you choose to use"
                             "the --anchor-sequence, --max-dist-from-read-start, and --convert options.")
    parser.add_argument("--anchor-sequence", type=str, default=None,
                        help="Anchor sequence to use for adapter matching. Default is None.")
    parser.add_argument("--max-dist-from-read-start", type=int,
                        default=None,
                        help="Maximum distance from the start of the read to search for the adapter sequence. "
                             "Default is None, which means.")
    parser.add_argument("--convert-CtoY", action='store_true',
                        help="Convert C to Y in the adapter sequence. Important for EM treated libraries.")
    parser.add_argument("--convert-GtoR", action='store_true',
                        help="Convert G to R in the adapter sequence. May be important for EM treated libraries?")
    parser.add_argument("--error-rate", type=float, default=0.0,
                        help="Error rate for adapter matching.")
    parser.add_argument("--reverse-complement-search", action='store_true',
                        help="Search for reverse complement of adapter.")
    parser.add_argument("--min-overlap", type=int, default=10,
                        help="Minimum overlap length for adapter matching.")
    parser.add_argument("--action", type=str,
                        choices=["trim", "retain", "none", "mask", "crop", "lowercase"],
                        default="trim",
                        help="Action to perform on reads with adapters.")
    parser.add_argument("--flip-reads", action='store_true',
                        help="Flip R1 and R2 reads.")
    parser.add_argument("--threads", type=int, default=1,
                        help="Number of threads to use.")
    parser.add_argument("--suffix-for-tagged-read-files", type=str, default="tagged",
                        help="Suffix for tagged read files. Default is 'tagged'.")
    parser.add_argument("--suffix-for-untagged-read-files", type=str, default="untagged",
                        help="Suffix for untagged read files. Default is 'untagged'.")
    parser.add_argument("--extra-params", nargs='*', default=None,
                        help="Additional parameters to pass to cutadapt.")
    parser.add_argument("--do-not-split", action='store_true',
                        help="Do not split reads into tagged and untagged. "
                             "This will keep the output as a single file.")
    parser.add_argument("--subsample", type=int, default=-1,
                        help="Subsample the input files to this many pairs. "
                             "Useful for testing with smaller datasets. Default is -1 (no subsampling).")
    parser.add_argument("--allow-indels", action='store_true',
                        help="Allow indels in the adapter sequence.")
    parser.add_argument("--log-path", type=Path, default=None,
                        help="Path to the logging file. Defaults to not writing log to a file.")
    parser.add_argument(
        "--log-level",
        "-l",
        type=str.upper,  # Convert input to uppercase for case-insensitivity
        choices=VALID_LOG_LEVELS,
        default="INFO",  # Default log level
        help=f"Set the logging level. Choices: {', '.join(VALID_LOG_LEVELS)} (default: INFO)",
    )

    args = parser.parse_args()
    # Remove default handler and add a new one with the specified level
    logger.remove()
    logger.add(sys.stderr, level=args.log_level)
    if args.log_path is not None and args.log_path.parent.is_dir():
        logger.add(args.log_path, level="DEBUG")
    return args

def parse_yaml_config(config_file: Path):
    import yaml
    with open(config_file, 'r') as f:
        config = yaml.safe_load(f)
    return config

def merge_config_with_args(args, config):
    """
    Merges command line arguments with configuration file parameters.
    Command line arguments (including argparse defaults) take precedence over configuration file parameters.
    """
    # from pprint import pprint
    merged_args = vars(args).copy()
    # pprint(merged_args)
    # pprint(config)
    for key, value in config.items():
        # Only set config value if argparse did not provide a value (is None or missing)
        merged_args[key] = value
    # pprint(merged_args)
    return merged_args

def main(test_dict_override=None):
    if test_dict_override is not None:
        # For testing purposes, we can override the args with a dictionary
        merged_args = test_dict_override
    else:
        args = parse_args()
        if args.config_file:
            config = parse_yaml_config(args.config_file)
            merged_args = merge_config_with_args(args, config)
        else:
            merged_args = vars(args)
    assert merged_args["fastq_r1"].exists(), f"R1 FASTQ file {merged_args['fastq_r1']} does not exist."
    assert merged_args["fastq_r2"].exists(), f"R2 FASTQ file {merged_args['fastq_r2']} does not exist."
    assert merged_args["adapter_sequence"] is not None, "Adapter sequence must be provided in CLI or yaml."
    merged_args["adapter_sequence"] = assemble_adapter_sequence(
        merged_args["adapter_sequence"],
        anchor_sequence=merged_args.get("anchor_sequence", ""),
        n_length=merged_args.get("max_dist_from_read_start", 0),
        convert_CtoY=merged_args.get("convert_CtoY", False),
        convert_GtoR=merged_args.get("convert_GtoR", False)
    )
    logger.info(f"Initializing PairedEndCutAdaptRunner")
    logger.debug(merged_args)
    runner = PairedEndCutAdaptRunner(**merged_args)

    logger.info("Starting PairedEndCutAdaptRunner. Searching for the following adapter sequence:")
    logger.info(runner.adapter_sequence)
    result_stdout, result_stderr = runner.run(**merged_args)
    runner.print_quick_report()
    if not merged_args.get("do_not_split", False):
        logger.info("Splitting reads into tagged and untagged based on adapter presence.")
        runner.split_tagged_and_untagged_reads(name_for_hits=merged_args['suffix_for_tagged_read_files'],
                                               name_for_misses=merged_args['suffix_for_untagged_read_files'])
        runner.update_json_report()
    else:
        logger.info("Not splitting reads into tagged and untagged. Keeping the output as a single file.")

def assemble_adapter_sequence(adapter_base_seq: str,
                              anchor_sequence: str = "",
                              n_length: int = 0,
                              convert_CtoY: bool = False,
                              convert_GtoR: bool = False) -> str:
    """
    Assembles an adapter sequence based on the provided parameters.
    :param adapter_base_seq:
    :param anchor_sequence:
    :param n_length:
    :param CtoY:
    :param GtoR:
    :return:
    """
    if convert_CtoY:
        adapter_base_seq = adapter_base_seq.replace("C", "Y")
    if convert_GtoR:
        adapter_base_seq = adapter_base_seq.replace("G", "R")
    if n_length > 0:
        n_sequence = "N{" + str(n_length) + "}" if n_length > 1 else "N"
    else:
        n_sequence = ""
    if anchor_sequence == "" or not anchor_sequence:
        adapter_sequence = adapter_base_seq
    else:
        adapter_sequence = f"{anchor_sequence}{n_sequence}{adapter_base_seq}"
    return adapter_sequence

if __name__ == "__main__":
    main()
