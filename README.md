# db2-flattener

[![CI](https://github.com/Lattice-Data/db2-flattener/actions/workflows/ci.yml/badge.svg)](https://github.com/Lattice-Data/db2-flattener/actions/workflows/ci.yml)
[![Coverage Status](https://coveralls.io/repos/github/Lattice-Data/db2-flattener/badge.svg?branch=main)](https://coveralls.io/github/Lattice-Data/db2-flattener?branch=main)

Flattener utility for the [Lattice Database](https://data.lattice-data.org/).
It gathers a MatrixFileSet from DB2 and writes MAIN, BIOHUB, GEO, SAMPLES, and
GUIDE_METADATA CSVs, plus SRA_BIOSAMPLE, SRA_FILE and SRA_SEQUENCE_FILESET TSVs.
The SRA sheets are tab-separated because their values routinely contain commas;
tabs and newlines in free-text cells are collapsed to spaces so the output needs
no quoting.
Ported from [lattice-tools](https://github.com/Lattice-Data/lattice-tools)
`TOOLS-285-GEO-Flattener` at
[`d4de994`](https://github.com/Lattice-Data/lattice-tools/commit/d4de994638e44e79c04dffed13e7a8b213955fd6).

Runs on Python 3.10 and up, through 3.14 (`requires-python = ">=3.10,<3.15"`).

## Install (dev)

From the repository root:

```bash
pip install -e ".[dev]"
```

Pin a release (requires the `v2.0.0` tag on GitHub):

```bash
pip install "db2-flattener @ git+https://github.com/Lattice-Data/db2-flattener.git@v2.0.0"
```

Check the running code with `db2-flattener --version`.

Set Lattice API credentials as environment variables. Names follow the `--mode`
value, which must start with `db2_` (for example `db2_demo`):

```bash
export DB2_DEMO_KEY=...
export DB2_DEMO_SECRET=...
export DB2_DEMO_SERVER=https://lattice-api-dev.demo.lattice-data.org/
```

## Flatten from this directory

After the editable install, any of these work from the repository root. Output
is written under a directory in the current working directory named
`{CRO_orders}_{timestamp}` (unique `sequence_file_sets_CRO_order` values from
MAIN, sorted and joined by `_`). If no CRO_order values are present, the
directory is `MatrixFileSet_{uuid8}_{timestamp}`.

Exactly one of these BIOHUB version flags is required:

- `--s3-order-dir` / `-s` — S3 URI of the order subdirectory; versions are
  resolved per template type and set (below).
- `--biohub-version` / `-b` — explicit version (`1` or `v1`) used for every
  samples and guide template in the run; S3 is not checked.

With `-s`, BIOHUB template versions are read from file names in
`{order}/metadata/` and resolved **independently per template type and set**:

- Only `samples_template_set{N}_v{M}.csv` and `guide_template_set{N}_v{M}.csv`
  count (case-insensitive). Names without a set number, or that otherwise
  don't match, are ignored.
- Each output is the highest `v#` found for that type and set, plus 1. If none
  is found for that type and set, it is `v1`. Gaps are not filled.

For example, with `samples_template_set1_v2.csv` and `guide_template_set1_v1.csv`
in `metadata/`, the run writes `samples_template_set1_v3.csv` and
`guide_template_set1_v2.csv`; a `set2` with no prior files gets `v1` for both.

By default the run is **strict**: any ERROR or WARNING audit on gathered
objects refuses flatten (exit 1) after printing category counts. Optional
mutually exclusive overrides:

- `--force-only-warning` — continue when only WARNING audits are present;
  still stop on ERROR
- `--force-all-audit` — continue even when ERROR or WARNING audits are present

Separately from audits, the run always stops (exit 1) if any gathered object
has `status: deleted`. It prints one row per object (`type | uuid | aliases`)
and no `--force-*` flag overrides it. The run likewise stops if two RawMatrixFiles
share a `geo_file_name` (compared case-insensitively), listing each file's `@id`
and `s3_uri`.

```bash
python flatten.py -u <matrix-file-set-uuid> -m db2_demo -s s3://bucket/path/to/order/
db2-flattener -u <matrix-file-set-uuid> -m db2_demo -s s3://bucket/path/to/order/
python -m db2_flattener -u <matrix-file-set-uuid> -m db2_demo -b 2
db2-flattener -u <matrix-file-set-uuid> -m db2_demo -s s3://bucket/path/to/order/ --force-only-warning
db2-flattener -u <matrix-file-set-uuid> -m db2_demo -b 1 --sra-xml --s3-prefix orders/AN1/fastq --sra-release-date 2027-06-30
```

`--sra-xml` also writes an NCBI submission XML for each SRA set, in the format of
[NCBI's BioProject + BioSample + SRA sample](https://github.com/ncbi/submission-schema/blob/master/sra/samples/sra.submission.bs.bp.run.xml):

- `<Description>` (organization name, contact email, first and last name) and
  the `spuid_namespace` come from
  [`sra_submission.yaml`](src/db2_flattener/schema/data/sra_submission.yaml).
  Pass `--sra-xml-config PATH` to use a different file.
- The BioProject title and description are `bioproject.title` and
  `bioproject.description` in the config. The packaged `sra_submission.yaml`
  has dummy text for `submit/Test` runs, and a run that still uses it prints a
  `====WARNING====`; replace it (or pass `--sra-xml-config`) before a real
  submission. The run stops before writing any output if either is empty. Set 1 creates the BioProject, and later
  sets point to it by SPUID (the MatrixFileSet uuid).
- To use a BioProject that already exists (from an earlier submission, or one
  that loaded in a partly failed one), set `bioproject.accession` in the
  config (`PRJNA…`). Then no set creates a BioProject, every run points to it
  by `<PrimaryId db="BioProject">`, the title, description and sample_scope
  are not used, and the run prints which BioProject it is using. Keep a real
  accession in a per-study copy passed with `--sra-xml-config`, not the
  packaged file. Its `DataType` is
  `raw sequence reads`, which fits every library type; each run's
  `library_strategy`, `library_source` and `library_selection` say what that
  run's reads are. `bioproject.data_type` in the config can change it, but only
  to a value NCBI's `bioproject.xsd` accepts.
- The BioProject's `sample_scope` comes from the config's
  `bioproject.sample_scope` (default `eMultiisolate`; `sra_submission.yaml`
  lists the accepted values). It decides the BioProject's `<Organism>`, taken
  from the order's BioSample organisms: `eMonoisolate` and `eMultiisolate`
  require one shared organism, and the run stops before writing anything if the
  BioSamples have several or none; `eMultispecies` leaves it out (with a
  warning if every BioSample is one species); any other scope adds it when all
  BioSamples share one.
- `<Hold release_date>` is one year from the run date. Use `--sra-release-date
  YYYY-MM-DD` (it must be after today) to pick a different date.
- Each SRA file is listed as `<File cloud_url="s3://{bucket}/{prefix}/{filename}">`
  with `DataType` `sra-run-fastq`. The filename is the one in `sra_file_setN.tsv`.
  `--s3-prefix` (the subdirectories the fastq files are in) is required with
  `--sra-xml`. `--s3-bucket` defaults to `submissions-bcp-sra`.
- The XML has one run (`AddFiles`) per SequenceFileSet, listing only that
  set's files. A GEX library with several SequenceFileSets, which is one row in
  `sra_file_setN.tsv`, becomes several runs. Every run of a library has the
  unsuffixed `library_ID` as its `library_name`.
- Each run's `design_description` (SRA's required "goal and setup of the
  library") and `library_construction_protocol` (how the library was built)
  come from the config's `sra_run` templates of the same names, filled per
  library from all its MAIN rows: `{technology}`
  (library_construction_technology), `{feature_types}`,
  `{genetic_modification_strategy}` (e.g. `CRISPR interference screen`) and
  `{experimental_condition}` (experimental conditions summary). The defaults
  give e.g. `CRISPR Guide Capture library; CRISPR interference screen; IFNg`
  and `10x gene expression flex v1; CRISPR Guide Capture`; a blank value drops
  its `; `. A non-blank `design_description` in `sra_file_setN.tsv` replaces
  only the XML's `design_description`; the TSV column itself stays blank.
- SPUIDs are uuids, so they stay unique across orders: each run's is its
  SequenceFileSet's uuid, and each BioSample's is the uuid of its CRO group's
  GEX library (or ATAC library when the group has no GEX). Runs point to their
  group's BioSample through that uuid, and the BioSample keeps the group name
  as its `sample_name` attribute. The run stops before writing any output if a
  group has more than one GEX (or ATAC) library, or neither. The XML step also
  stops if a library row has no SequenceFileSet, or a set has no files.
- A BioSample that already exists at NCBI is not created again. Its accession
  is read from the dbxrefs of the library the BioSample stands for (the GEX
  library, or ATAC without GEX): an item `Biomaterial:SAMN…`. That group's
  runs point to it by `<PrimaryId db="BioSample">`, and its organism is not
  checked. Other libraries' dbxrefs (e.g. CRISPR) are not read. The run lists
  the existing BioSamples it uses, and stops before writing any output if a
  library has more than one `Biomaterial:SAMN…`. The `<Comment>` names only
  what the submission creates (e.g. `SRA` when the BioProject and every
  BioSample already exist).
- The BioSample package is `Human.1.0` for Homo sapiens and
  `Model.organism.animal.1.0` for everything else. Its `<Descriptor><Title>` is
  the GEO title without the library strategy, e.g.
  `cohort1_batch2_1; pooled; CRISPR interference screen`, since one BioSample
  covers its group's GEX and CRISPR runs. Every other non-empty biosample
  column becomes an attribute, with the leading `*` dropped. A BioSample with
  no organism stops the run.

Layout:

```
{CRO_orders}_{timestamp}/
  MAIN.csv
  GEO/
    geo_metadata.csv                     # includes genetic_modification_alias when present
    demultiplexing_samples.csv           # omitted when empty; same alias column when present
    md5_checksums.tsv                    # tab-separated; file name, file checksum: RawMatrixFile geo_file_name and md5sum; omitted when no files
    {gm_alias}_guide_metadata.csv        # copy of each BIOHUB guide template
  SRA/
    setN/                                # one folder per set; ≤4.8 TB of files each
      sra_biosample_setN.tsv             # paired with sra_file_setN
      sra_file_setN.tsv                  # sample_name groups packed under 4.8 TB
      sra_sequence_fileset_setN.tsv      # library_ID, sequence_file_set_uuid; one row per set
      submission.xml                     # only with --sra-xml; BioProject (set 1) + BioSample + SRA files
  BIOHUB/
    samples_template_setN_v#.csv         # one per GeneticModification; set1 when none; own v#
    guide_template_setN_v#.csv           # matching guide TabularFile; omitted when empty/missing; own v#
```


## Download a MatrixFileSet's raw matrix files

`db2-flattener-download` downloads every RawMatrixFile of a MatrixFileSet from
its `s3_uri` into `--out-directory` (created if missing). A file with a
`geo_file_name` is saved under that name; otherwise it keeps its S3 file name.
If a file of that name already exists in the directory it is not downloaded,
and a warning is printed:

```
====== WARNING ====== For {s3_uri}, there already exists a file {geo_file_name}
```

(`{geo_file_name}` only appears when the field is set.) If two or more
RawMatrixFiles would be saved under the same name (compared case-insensitively,
e.g. Cell Ranger's `filtered_feature_bc_matrix.h5` from different prefixes, or
a repeated `geo_file_name`), none of them is downloaded and an error lists
their `s3_uri`s; the other files still download. The run exits 1 if any file
was refused or failed to download.

```bash
db2-flattener-download -u <matrix-file-set-uuid> -m db2_demo --out-directory ./h5s
python -m db2_flattener.download -u <matrix-file-set-uuid> -m db2_demo -o ./h5s
```

## Fetch latest schema from Lattice

After the editable install, the following can be used to run
`src/db2_flattener/schema/generate.py`

```bash
db2-flattener-generate-constants [OPTIONS]
```

Use the `--help` flag for further info on args.

By default this fetches the schema profiles from prod and demo, prints status
and general diffs to the terminal, and updates
`src/db2_flattener/schema/data/constants.yaml` if changes are
found.

## Test

```bash
pytest
```

With coverage:

```bash
pytest --cov=db2_flattener --cov-report=term-missing
```

CI runs the suite on Python 3.10 and 3.14 — the floor declared by
`requires-python` and the newest release. Coverage is uploaded to Coveralls
once per commit, from the 3.10 job.

## Lint and format

Ruff handles both, configured in `pyproject.toml`. Install the pre-commit hook
once and it runs on every commit:

```bash
pip install pre-commit && pre-commit install
```

The hook formats in place and then lints. To run it over the whole tree without
committing:

```bash
pre-commit run --all-files
```

CI runs the same checks as `ruff check .` and `ruff format --check .`.

## License

MIT. Copyright (c) 2026 Lattice Data Coordination. See [LICENSE](LICENSE).
