# README.txt
### Marcus Viscardi - Sept 5, 2025
### For portable_cutadapt_wrapper.py

## *Quickstart*:
1. Have `uv` installed on your system (https://astral.sh/uv/).
2. Make sure `portable_cutadapt_wrapper.py` is executable: `chmod +x portable_cutadapt_wrapper.py`
3. Run the script with your paired-end FASTQ files and a config file:
   ```bash
   ./portable_cutadapt_wrapper.py {read1.fq} {read2.fq} --config runner_settings_readStart_EM_e0.0.yaml --output-dir {output_directory}
   ```

## Description:

As long as uv is installed on the system, this script should work on Linux, MacOS, and Windows (with WSL).
The script `portable_cutadapt_wrapper.py` is a wrapper for cutadapt that automatically handles installation of cutadapt and its dependencies in a virtual environment.
It also provides a simple command-line interface for running cutadapt with common options.
And most importantly, it can read params from a config file, so we can freeze the settings that work best for us.

Additionally included in this directory is a set of parameters that seem to handle TNA-EM really well,
maximizing RNA barcodes identified while minimizing the number of erroneously called barcodes in DNA libraries.

## Installation:
Just make sure that uv is installed on your system and then make sure the script is executable.

Install uv:
```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```
or
```bash
wget -qO- https://astral.sh/uv/install.sh | sh
```

## Running the script:
```bash
./portable_cutadapt_wrapper.py {read1.fq} {read2.fq} --config {config_file.yaml} --output-dir {output_directory}
```

## Outputs:
The script will create the output directory if it does not exist (unless you specify the `--do-not-make-output-dir` flag).

It will then run cutadapt on the input FASTQ files and save the output files in the specified output directory.

By default, it will create two sets of output files: one for reads with adapters (tagged) and one for reads without adapters (untagged).
The output files will be named based on the input file names, with the suffixes specified in the config file (defaults are 'tagged' and 'untagged').

Additionally, two files will be produced:
1. A txt file with a summary of the cutadapt run (named based on the input file name with the suffix `.cutadapt.summary.txt`).
2. A json file with detailed statistics from the cutadapt run (named based on the input file name with the suffix `.cutadapt.stats.json`).


## Help with options:
```bash
./portable_cutadapt_wrapper.py --help
```
This will print the following help message:
```
Run cutadapt on paired-end FASTQ files.

positional arguments:
  fastq_r1              Path to the first FASTQ file (R1).
  fastq_r2              Path to the second FASTQ file (R2).

options:
  -h, --help            show this help message and exit
  -c, --config-file CONFIG_FILE
                        Path to a YAML configuration file with default parameters.
  --output-dir OUTPUT_DIR
                        Directory to save output files. Defaults to the directory of the input files.
  --do-not-make-output-dir
                        Do not create the output directory if it does not exist. This will raise an error if the directory does not exist.
  --output-name-override OUTPUT_NAME_OVERRIDE
                        Override for output file names. [default, input_file_name+.cutadapt.<suffix>].
  --adapter-name ADAPTER_NAME
                        Name of the adapter sequence.
  --adapter-sequence ADAPTER_SEQUENCE
                        Adapter sequence to search for. Can be complete, or partial if you choose to usethe --anchor-sequence, --max-dist-from-read-start, and --convert
                        options.
  --anchor-sequence ANCHOR_SEQUENCE
                        Anchor sequence to use for adapter matching. Default is None.
  --max-dist-from-read-start MAX_DIST_FROM_READ_START
                        Maximum distance from the start of the read to search for the adapter sequence. Default is None, which means.
  --convert-CtoY        Convert C to Y in the adapter sequence. Important for EM treated libraries.
  --convert-GtoR        Convert G to R in the adapter sequence. May be important for EM treated libraries?
  --error-rate ERROR_RATE
                        Error rate for adapter matching.
  --reverse-complement-search
                        Search for reverse complement of adapter.
  --min-overlap MIN_OVERLAP
                        Minimum overlap length for adapter matching.
  --action {trim,retain,none,mask,crop,lowercase}
                        Action to perform on reads with adapters.
  --flip-reads          Flip R1 and R2 reads.
  --threads THREADS     Number of threads to use.
  --suffix-for-tagged-read-files SUFFIX_FOR_TAGGED_READ_FILES
                        Suffix for tagged read files. Default is 'tagged'.
  --suffix-for-untagged-read-files SUFFIX_FOR_UNTAGGED_READ_FILES
                        Suffix for untagged read files. Default is 'untagged'.
  --extra-params [EXTRA_PARAMS ...]
                        Additional parameters to pass to cutadapt.
  --do-not-split        Do not split reads into tagged and untagged. This will keep the output as a single file.
  --subsample SUBSAMPLE
                        Subsample the input files to this many pairs. Useful for testing with smaller datasets. Default is -1 (no subsampling).
  --allow-indels        Allow indels in the adapter sequence.
  --log-path LOG_PATH   Path to the logging file. Defaults to not writing log to a file.
  --log-level, -l {TRACE,DEBUG,INFO,SUCCESS,WARNING,ERROR,CRITICAL}
                        Set the logging level. Choices: TRACE, DEBUG, INFO, SUCCESS, WARNING, ERROR, CRITICAL (default: INFO)
```

## Provided default config file

The provide file (`runner_settings_readStart_EM_e0.0.yaml`), comes with the follow settings:
```yaml
adapter_name: NNSR
adapter_sequence: TCCGATCTCT
anchor_sequence: X  # This forces the adapter to be found right at the start of the read
max_dist_from_read_start: 22  # This can likely be widely adjusted, but 22 seemed reasonable during early tests. It must work with an anchor_sequence of X
convert_CtoY: true
convert_GtoR: true
error_rate: 0.0  # Keeping this at zero when the conversions are on seems to work best and keep miscalling low
reverse_complement_search: false
min_overlap: 10
action: lowercase  # This one can be changed to 'trim' if you want hard trimming instead of just tagging
flip_reads: false
threads: 12
extra_params: []
do_not_make_output_dir: false  # If this is turned on the script will throw an error if the output directory does not exist
suffix_for_tagged_read_files: barcoded  # This can be changed to 'tagged' or 'RNA' if you prefer
suffix_for_untagged_read_files: unbarcoded  # This can be changed to 'untagged' or 'DNA' if you prefer
```
Additionally, any param in the help message can be added to the config file! Just swap dashes for underscores.
