import csv
import re
from datetime import datetime
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd

from db2_flattener.flatten.biohub_version import next_biohub_version
from db2_flattener.flatten.sra_xml import (
    BIOSAMPLE_DBXREF_PREFIX,
    DEFAULT_S3_BUCKET,
    SRA_LIBRARY_KEY_COL,
    SRA_RUN_TEMPLATE_DEFAULTS,
    bioproject_from_config,
    bioproject_organism,
    build_sra_submission_xml,
    check_biosample_organisms,
    default_release_date,
    format_sra_run_template,
    load_sra_submission_config,
    split_sequence_file_set_rows,
    template_fields,
    write_sra_submission_xml,
)
from db2_flattener.gather import lattice as DB2lattice
from db2_flattener.gather.gatherer import DB2Gatherer
from db2_flattener.schema.constants import (
    BIOHUB_COLUMN_DEFAULTS,
    BIOHUB_PRIMARY_CELL_CULTURE_TERM_PREFIX,
    BIOHUB_SORT_ONTOLOGY_IDS,
    BIOHUB_WARN_IF_BLANK,
    EXPERIMENTAL_CONDITION_SUMMARY_COL,
    GENETIC_PERTURBATION_MAP,
    GEO_CELL_TYPE_COL,
    GEO_COLUMN_DEFAULTS,
    GEO_FLEX_LIBRARY_PROTOCOLS,
    GEO_INSTRUMENT_MODEL_MAP,
    GEO_LIBRARY_STRATEGY_FEATURE_COL,
    GEO_LIBRARY_STRATEGY_MAP,
    GEO_LIBRARY_STRATEGY_PLATE_FEATURE_COL,
    GEO_LIBRARY_STRATEGY_SOURCE_COLS,
    GEO_MD5_CHECKSUM_COL,
    GEO_MD5_FILE_NAME_COL,
    GEO_RUN_CARDINALITY_MAP,
    GEO_SUSPENSION_TYPE_COLS,
    GEO_TITLE_MAX_LENGTH,
    GUIDE_ALLOWED_ROLES,
    GUIDE_CONTROL_ROLE,
    GUIDE_CONTROL_ROLE_ALIASES,
    GUIDE_INTENDED_FEATURE_COLS,
    GUIDE_METADATA_COLUMN_MAP,
    GUIDE_NA_PLACEHOLDERS,
    HOST_DONOR_ID_COL,
    LIBRARY_CONSTRUCTION_TECHNOLOGY_TERM_ID_COLS,
    LIBRARY_GROUP_ID_COLS,
    MULTIOME_LIBRARY_TERM_IDS,
    NO_DISEASE,
    NOT_APPLICABLE,
    PART_3_PROP_MAP,
    PROP_MAP_BIOHUB,
    PROP_MAP_GEO,
    PROP_MAP_SAMPLES,
    PROP_MAP_SRA_BIOSAMPLE,
    PROP_MAP_SRA_FILE,
    REFORMAT_LIST,
    SEX_ONTOLOGY_MAP,
    SRA_FILE_INSTRUMENT_MODEL_MAP,
    SRA_FILE_LIBRARY_LAYOUT_MAP,
    SRA_FILE_LIBRARY_SELECTION_MAP,
    SRA_FILE_LIBRARY_SOURCE_MAP,
    SRA_FILE_LIBRARY_STRATEGY_MAP,
    SRA_FILE_PLATFORM_PREFIXES,
    SRA_LIBRARY_ID_MULTIPLEXING_SUFFIX_MAP,
    SRA_LIBRARY_ID_SUFFIX_MAP,
    THICKNESS_WITH_UNITS_COL,
    TISSUE_TYPE_MAP,
    Configs,
)
from db2_flattener.utils import (
    ages_from_developmental_stages,
    collapse_dataframe,
    collapse_duplicate_columns,
    combine_bound_columns,
    expand_list_column,
    extract_controlled_term_id,
    extract_references_from_field,
    extract_uuid_from_id,
    get_config_obj_type,
    get_url_prefix_from_id,
    is_empty,
    join_sequence_column,
    normalize_guide_rna_file_refs,
    numeric_text,
    sanitize_tabular_dataframe,
    sanitize_tabular_text,
    sort_ontology_term_id_column,
    split_controlled_term_columns,
    strip_author_metadata_column_prefix,
    to_items,
)

# For SRA Biosample sheet creation, utilizing TISSUE_TYPE_MAP to get various sample types
SAMPLE_URL_PREFIXES = tuple(f"{name.replace(' ', '_')}s" for name in TISSUE_TYPE_MAP.values())

# SequenceFileSet slots that link to SequenceFiles, in filename column order
SEQUENCE_FILE_SET_FILE_SLOTS = (
    "index1",
    "index2",
    "read1",
    "read2",
    "read3",
    "trimmed_cram",
    "untrimmed_cram",
)

# SequenceFileSet slot vs. gathered SequenceFile mismatches, in warning order
SLOT_ISSUE_KINDS = {
    "not_gathered": (
        "SequenceFileSet slot file(s) are not in any raw matrix file's derived_from; "
        "sra_sequence_fileset lists their set, but SRA filenames leave them out"
    ),
    "no_back_link": (
        "SequenceFileSet slot file(s) are in derived_from but do not list that set in "
        "sequence_file_sets, so the library's MAIN and non-CRISPR SRA filenames leave "
        "them out"
    ),
    "not_in_slots": (
        "SequenceFile(s) list a SequenceFileSet in sequence_file_sets that has no slot "
        "pointing back"
    ),
    "unattached": (
        "derived_from SequenceFile(s) reach no gathered library through "
        "sequence_file_sets, so MAIN and SRA leave them out"
    ),
}

# Max total SequenceFile bytes per SRA file/biosample chunk (4.8 TB: margin under the 5 TB limit)
SRA_CHUNK_MAX_BYTES = 4_800 * 1000**3  # 4_800_000_000_000

# MAIN / biohub-source columns used to assign rows to a GeneticModification set
BIOHUB_LIBRARY_ID_COLS = (
    "droplet_based_libraries_@id",
    "plate_based_libraries_@id",
)


def age_with_units(value, units) -> str | None:
    """
    '29 years' from an age bound and its units. None when the bound is empty.

    Pluralises off the bare unit, so 'year' and 'years' in the data both give
    '29 years' and '1 year'.
    """
    if is_empty(value):
        return None
    text = numeric_text(value)
    if is_empty(units):
        return text
    unit = str(units).strip().rstrip("s")
    return f"{text} {unit}" if text == "1" else f"{text} {unit}s"


class DB2Flattener:
    def __init__(self, connection: DB2lattice.Connection, configs: Configs):
        # Setup connection
        self.connection: DB2lattice.Connection = connection
        self.configs = configs

        # Initialize gatherer
        self.gatherer = DB2Gatherer(self.connection, configs)

    def flatten_matrix_file_set(
        self,
        matrix_file_set_uuid,
        *,
        biohub_versions: dict[tuple[str, int], int] | None = None,
        biohub_version: str | None = None,
        audit_mode: str = "strict",
        sra_xml: bool = False,
        sra_release_date=None,
        sra_xml_config=None,
        s3_bucket: str = DEFAULT_S3_BUCKET,
        s3_prefix: str | None = None,
    ):
        """
        Flatten a MatrixFileSet into library-indexed data and save CSVs under
        `{CRO_orders}_{timestamp}/` (or `MatrixFileSet_{uuid8}_{timestamp}/`
        when no CRO_order values are present).

        biohub_versions maps ``(kind, set_number)`` (kind ``samples`` or
        ``guide``) to the highest v# already present for that template. Each
        BIOHUB file is written as that value + 1, or ``v1`` when absent.
        None/empty → every template is ``v1``.

        biohub_version (e.g. ``v3``), when given, is used for every BIOHUB
        template instead. Mutually exclusive with biohub_versions.

        audit_mode controls whether ERROR/WARNING audits stop the run:
        ``strict`` (default), ``warnings_ok``, or ``all_ok``.

        sra_xml also writes SRA/set{N}/submission.xml for each SRA set.
        Its <Hold> is sra_release_date (a date), else one year from today, and
        its submitter comes from sra_xml_config (default: the packaged
        sra_submission.yaml). Its files are s3://{s3_bucket}/{s3_prefix}/{filename};
        s3_prefix is required with sra_xml.
        """
        if biohub_version is not None and biohub_versions is not None:
            raise ValueError("provide only one of biohub_version or biohub_versions")
        print(f"Processing MatrixFileSet {matrix_file_set_uuid}")

        # Gather all data
        complete_data = self.gatherer.gather_complete_library_data(matrix_file_set_uuid)

        if not complete_data:
            print("Error: No data gathered")
            return None

        # Independent of audits and audit_mode: any deleted object is a hard stop.
        self._enforce_no_deleted_objects(complete_data)

        # Two raw matrix files cannot share a geo_file_name: GEO and the
        # downloader would both collide on it. Also a hard stop before any output.
        self._enforce_unique_geo_file_names(complete_data)

        print("Creating DataFrames...")

        # Fail before creating output dirs when any GM lacks exactly one alias.
        self._validate_genetic_modification_aliases(complete_data)

        audit_counts = self._collect_audit_category_counts(complete_data)
        self._print_audit_category_counts(audit_counts)
        self._enforce_audit_policy(audit_counts, audit_mode)

        # Create main DataFrame and sample DataFrame
        main_df, sample_df = self.create_dataframe(complete_data)
        main_df = main_df.dropna(axis=1, how="all")
        if sample_df is not None:
            sample_df = sample_df.dropna(axis=1, how="all")

        # Split dict columns into _term_id / _term_name before writing CSV.
        # Biohub takes its own copy of the per-sample frame here, before
        # create_samples_dataframe pares that frame down for the SAMPLES sheet.
        main_df = split_controlled_term_columns(main_df)
        biohub_samples = None
        if sample_df is not None and not sample_df.empty:
            sample_df = split_controlled_term_columns(sample_df)
            biohub_samples = sample_df.copy()
            sample_df = self._attach_plate_library_id(main_df, sample_df)
            sample_df = self.create_samples_dataframe(sample_df)

        # Fail before creating output dirs when the SRA XML can't be built.
        sra_xml_context = None
        if sra_xml:
            if is_empty(s3_prefix) or not str(s3_prefix).strip("/ "):
                raise ValueError(
                    "sra_xml needs s3_prefix: the S3 prefix the fastq files live under"
                )
            sra_config = load_sra_submission_config(sra_xml_config)
            sra_xml_context = {
                "s3_bucket": s3_bucket,
                "s3_prefix": s3_prefix,
                "config": sra_config,
                "project": bioproject_from_config(sra_config, complete_data.get("matrix_file_set")),
                "release_date": sra_release_date or default_release_date(),
            }
            spuids = self._biosample_spuids(main_df)
            sra_xml_context["biosample_spuids"] = spuids
            sra_xml_context["biosample_titles"] = self._biosample_titles(main_df, spuids)
            sra_xml_context["biosample_accessions"] = self._biosample_accessions(main_df, spuids)
            sra_xml_context["run_texts"] = self._sra_run_texts(
                main_df, sra_xml_context["config"]["sra_run"]
            )

        # Fail before creating output dirs on libraries the GEO sheet can't represent.
        self._refuse_multiome_libraries(main_df)
        self._refuse_atac_libraries(main_df)

        # SRA frames are built before any output is written, so the SRA XML's
        # one-run-per-SequenceFileSet check below can stop the run up front.
        # Both sheets key off the same library ids, and building them warns about
        # unmapped feature types, so they are built once here rather than per sheet.
        library_ids = self._library_ids(main_df)
        sra_biosample_df = self.create_sra_biosample_dataframe(main_df, library_ids=library_ids)
        sequence_file_set_df = self.create_sequence_file_set_dataframe(complete_data)
        sra_files_df = self.create_sra_files_dataframe(
            main_df, sequence_file_set_df=sequence_file_set_df, library_ids=library_ids
        )
        if sra_xml_context is not None:
            sra_xml_context["sequence_file_sets"] = sequence_file_set_df
            # Fail before creating output dirs on a library with no SequenceFileSet,
            # a set with no files, or a BioSample with no organism; the writer
            # repeats both checks per set.
            split_sequence_file_set_rows(sra_files_df, sequence_file_set_df)
            sanitized_biosamples = sanitize_tabular_dataframe(sra_biosample_df)
            check_biosample_organisms(
                sanitized_biosamples, existing=sra_xml_context["biosample_accessions"]
            )
            # The BioProject's organism, by sample_scope, from every set's BioSamples;
            # an existing BioProject (bioproject.accession) is not created, so none
            if is_empty(sra_xml_context["project"].get("accession")):
                sra_xml_context["project"] = {
                    **sra_xml_context["project"],
                    "organism": bioproject_organism(
                        sanitized_biosamples,
                        sra_xml_context["config"]["bioproject"]["sample_scope"],
                    ),
                }

        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        cro_orders = self._unique_cro_orders(main_df)
        if cro_orders:
            dir_name = f"{'_'.join(cro_orders)}_{timestamp}"
        else:
            dir_name = f"MatrixFileSet_{matrix_file_set_uuid[:8]}_{timestamp}"

        outdir = Path(dir_name)
        geo_dir = outdir / "GEO"
        sra_dir = outdir / "SRA"
        biohub_dir = outdir / "BIOHUB"
        for subdir in (geo_dir, sra_dir, biohub_dir):
            subdir.mkdir(parents=True, exist_ok=True)

        main_output = outdir / "MAIN.csv"
        geo_output = geo_dir / "geo_metadata.csv"
        sample_output = geo_dir / "demultiplexing_samples.csv"

        # Save main DataFrame to CSV
        print(f"Saving main DataFrame to {main_output}...")
        main_df.to_csv(main_output, index=False)

        print(f"✅ Main CSV file created: {main_output}")
        print(f"   Rows: {len(main_df)}")
        print(f"   Columns: {len(main_df.columns)}")

        # Multiplexed files contribute one Biohub row per sample. Other files
        # still contribute their main_df rows. Split by GeneticModification set.
        self._write_biohub_outputs(
            biohub_dir,
            geo_dir,
            main_df,
            biohub_samples,
            complete_data,
            biohub_versions=biohub_versions,
            biohub_version=biohub_version,
        )

        # Create GEO DataFrame from main DataFrame
        geo_df = self.create_geo_dataframe(main_df)
        print(f"Saving geo DataFrame to {geo_output}...")
        geo_df.to_csv(geo_output, index=False)
        print(f"✅ GEO CSV file created: {geo_output}")

        # GEO MD5 checksums: geo_file_name and md5sum of each RawMatrixFile
        md5_df = self.create_md5_checksums_dataframe(complete_data)
        if not md5_df.empty:
            md5_output = geo_dir / "md5_checksums.tsv"
            print(f"Saving MD5 checksums to {md5_output}...")
            md5_df = sanitize_tabular_dataframe(md5_df)
            md5_df.to_csv(md5_output, index=False, sep="\t", quoting=csv.QUOTE_NONE)
            print(f"✅ MD5 checksums TSV file created: {md5_output}")
            self._warn_md5_files_missing_from_geo(complete_data, main_df)

        # SRA sheets: chunk by sample_name so each set stays under 4.8 TB of files.
        self._write_sra_chunked_outputs(
            sra_dir, sra_files_df, sra_biosample_df, sra_xml=sra_xml_context
        )

        # Save sample DataFrame if it exists
        if sample_df is not None and not sample_df.empty:
            print(f"Saving sample DataFrame to {sample_output}...")
            sample_df.to_csv(sample_output, index=False)

            print(f"✅ Sample CSV file created: {sample_output}")
            print(f"   Rows: {len(sample_df)}")
            print(f"   Columns: {len(sample_df.columns)}")

        print(f"✅ Output directory created: {outdir}")
        return str(outdir)

    @staticmethod
    def _unique_cro_orders(main_df):
        """Sorted unique CRO_order values from MAIN ``sequence_file_sets_CRO_order``."""
        col = "sequence_file_sets_CRO_order"
        if col not in main_df.columns:
            return []
        orders = set()
        for val in main_df[col]:
            orders.update(DB2Flattener._cro_order_parts(val))
        return sorted(orders)

    @staticmethod
    def _cro_order_parts(value) -> list[str]:
        """Non-empty CRO orders in one '; '-joined sequence_file_sets_CRO_order cell."""
        parts = []
        for item in to_items(value):
            for part in str(item).split("; "):
                part = part.strip()
                if part:
                    parts.append(part)
        return parts

    @staticmethod
    def _print_shared_warning(header, members):
        """
        Print header, then one line per (@id, CRO orders) member, sorted by @id.

        Used where several objects share a value that should identify one of them.
        """
        lines = [f"====WARNING==== {header}:"]
        for atid, orders in sorted(members, key=lambda member: member[0]):
            orders = sorted(orders)
            if not orders:
                label = "no CRO order"
            elif len(orders) == 1:
                label = f"CRO order {orders[0]}"
            else:
                label = f"CRO orders {', '.join(orders)}"
            lines.append(f"  {atid} ({label})")
        print("\n".join(lines))

    @classmethod
    def _warn_shared_sample_names(cls, sample_info):
        """Warn about each sample_name carried by more than one sample uuid."""
        by_name: dict[str, list[dict]] = {}
        for info in sample_info.values():
            name = info["sample_name"]
            if not is_empty(name):
                by_name.setdefault(str(name), []).append(info)

        for name in sorted(by_name):
            shared = by_name[name]
            if len(shared) > 1:
                cls._print_shared_warning(
                    f'sample_name "{name}" is shared by {len(shared)} samples',
                    [(info["@id"], info["cro_orders"]) for info in shared],
                )

    @staticmethod
    def _warn_missing_geo_file_names(missing):
        """
        List every RawMatrixFile without a geo_file_name, sorted by @id.

        The one report of a missing name: create_md5_checksums_dataframe leaves
        the md5_checksums.tsv cell blank without warning again. Which of these
        files miss the GEO sheet altogether is reported by
        _warn_md5_files_missing_from_geo.
        """
        if not missing:
            return
        lines = [
            f"====WARNING==== {len(missing)} RawMatrixFile(s) have no geo_file_name; "
            'their "processed data file" and md5_checksums.tsv "file name" cells are left empty:'
        ]
        for atid, alias in sorted(missing.items(), key=lambda item: str(item[0])):
            lines.append(f"  {atid}" + (f" ({alias})" if alias else ""))
        print("\n".join(lines))

    def _geo_library_mask(self, main_df) -> pd.Series:
        """True for the main_df rows create_geo_dataframe keeps (GEX/ATAC libraries)."""
        if main_df.empty:
            return pd.Series(False, index=main_df.index, dtype=bool)
        return main_df.apply(self._row_is_geo_library, axis=1).astype(bool)

    def _warn_md5_files_missing_from_geo(self, complete_data, main_df) -> None:
        """
        List the RawMatrixFiles md5_checksums.tsv lists but the GEO sheet does not.

        md5_checksums.tsv has every RawMatrixFile of the MatrixFileSet, while the
        GEO sheet only has files on a GEX/ATAC library row, so the two disagree
        for a file with no such library (e.g. CRISPR-only) or with no library at
        all. Compared by uuid, so files without a geo_file_name are caught too.
        """
        raw_matrix_files = (complete_data.get("resolved_objects") or {}).get("RawMatrixFile") or {}
        if not raw_matrix_files:
            return
        uuid_col = "raw_matrix_file_uuid"
        on_main = set()
        on_geo = set()
        if uuid_col in main_df.columns:
            on_main = set(main_df[uuid_col].dropna())
            on_geo = set(main_df.loc[self._geo_library_mask(main_df), uuid_col].dropna())

        missing = []
        for raw_id, rmf in raw_matrix_files.items():
            uuid = self._object_uuid(rmf)
            if uuid in on_geo:
                continue
            reason = "no GEX/ATAC library" if uuid in on_main else "not on any library"
            missing.append((str(raw_id), self._join_unique(rmf.get("aliases") or []), rmf, reason))
        if not missing:
            return

        lines = [
            f"====WARNING==== {len(missing)} RawMatrixFile(s) are in md5_checksums.tsv "
            "but not on the GEO sheet:"
        ]
        for raw_id, alias, rmf, reason in sorted(missing, key=lambda item: item[0]):
            name = rmf.get("geo_file_name")
            name = "no geo_file_name" if is_empty(name) else f"file name {name}"
            lines.append(f"  {raw_id}" + (f" ({alias})" if alias else "") + f": {name}; {reason}")
        print("\n".join(lines))

    def create_dataframe(self, complete_data):
        """Create main library/raw-file DataFrame and sample DataFrame keyed by raw matrix file"""
        libraries_data = complete_data["libraries"]
        resolved_controlled_terms = complete_data["resolved_objects"].get("ControlledTerm", {})

        print("Creating DataFrame by raw matrix file...")

        rows = []
        sample_df = None
        # One (raw matrix file, sample) pair per sample on each file
        file_sample_pairs = []

        # Raw matrix file-based rows - samples field is always present
        # First, collect all raw matrix files and their associated libraries
        raw_file_to_libraries = {}
        sample_metadata = {}  # One row per unique sample, keyed by sample uuid

        for lib_data in libraries_data.values():
            library = lib_data["library"]
            samples = lib_data["samples"]
            raw_matrix_files = lib_data["raw_matrix_files"]

            for raw_file in raw_matrix_files:
                raw_file_id = raw_file.get("@id")
                if raw_file_id not in raw_file_to_libraries:
                    raw_file_to_libraries[raw_file_id] = {"library_entries": [], "all_samples": []}

                # Add this library's data to the raw matrix file
                existing_lib_ids = {
                    entry["library"].get("@id")
                    for entry in raw_file_to_libraries[raw_file_id]["library_entries"]
                }
                if library.get("@id") not in existing_lib_ids:
                    raw_file_to_libraries[raw_file_id]["library_entries"].append(
                        {"library": library, "raw_file": raw_file}
                    )
                raw_file_to_libraries[raw_file_id]["all_samples"].extend(samples)

                # Collect per-sample metadata for later merge with raw matrix files
                for sample_ref in raw_file.get("samples", []):
                    sample_obj = next((s for s in samples if s.get("@id") == sample_ref), None)
                    if sample_obj:
                        sample_key = self._object_uuid(sample_obj)
                        if sample_key in sample_metadata:
                            continue

                        sample_metadata[sample_key] = {}

                        sample_type = get_config_obj_type(sample_obj, self.configs)
                        sample_config = self.configs.OBJECT_CONFIG[sample_type]
                        sample_refs = sample_config.get("references", {})
                        for field in sample_config.get("fields", []):
                            value = sample_obj.get(field)
                            if field == "audit" and self._is_empty_audit(value):
                                continue
                            # Special handling for author_metadata dictionary
                            if field == "author_metadata" and isinstance(value, dict):
                                for key, val in value.items():
                                    field_name = f"{sample_type}_{field}_{'_'.join(key.split(' '))}"
                                    sample_metadata[sample_key][field_name] = val
                            else:
                                if self._is_controlled_term_field(field, sample_refs):
                                    value = self._resolve_controlled_term_value(
                                        value, resolved_controlled_terms
                                    )
                                field_name = f"{sample_type}_{field}"
                                sample_metadata[sample_key][field_name] = value
                                if field == "sources":
                                    titles = self._source_titles(value)
                                    if titles:
                                        sample_metadata[sample_key][
                                            f"{sample_type}_sources_title"
                                        ] = self._join_unique(titles)

                        self._flatten_resolved_references(
                            sample_obj,
                            lib_data,
                            sample_metadata,
                            sample_key,
                            resolved_controlled_terms,
                        )
                        self._add_derived_sample_fields(
                            sample_obj, sample_type, sample_metadata[sample_key], lib_data
                        )

        unnamed_samples = set()
        # Library-embedded samples left without a sample_name, which
        # _sample_probe_barcode_map skips
        unmapped_samples = set()
        # {sample uuid: {"@id", "sample_name", "cro_orders"}}
        sample_info = {}
        # {raw matrix file @id: alias} for files whose processed data file
        # cells would be left empty
        missing_geo_file_names = {}

        # Create one row per (raw matrix file, library)
        for file_data in raw_file_to_libraries.values():
            library_entries = file_data["library_entries"]
            samples = file_data["all_samples"]

            # File-level fields are the same on every library copy of this raw file.
            representative_raw_file = library_entries[0]["raw_file"]
            sample_uuids = []
            sample_names = []
            for sample_ref in representative_raw_file.get("samples", []):
                sample_obj = next((s for s in samples if s.get("@id") == sample_ref), None)
                if sample_obj:
                    sample_uuids.append(self._object_uuid(sample_obj))
                    sample_info.setdefault(
                        sample_uuids[-1],
                        {
                            "@id": sample_obj.get("@id"),
                            "sample_name": sample_obj.get("sample_name"),
                            "cro_orders": set(),
                        },
                    )
                    sample_names.append(sample_obj.get("sample_name"))
                    if is_empty(sample_obj.get("sample_name")):
                        unnamed_samples.add(sample_obj.get("@id"))

            shared = {
                "raw_matrix_file_uuid": self._object_uuid(representative_raw_file),
                "raw_matrix_file_alias": self._join_unique(
                    representative_raw_file.get("aliases") or []
                ),
                "raw_file_samples": self._join_unique(sample_names),
                # Counted for 'pooled' in place of raw_file_samples, which collapses
                # samples sharing a sample_name and drops unnamed ones
                "raw_file_sample_uuids": self._join_unique(sample_uuids),
            }
            # Direct copies, not _join_unique(): that stringifies booleans and integers.
            for field in (
                "is_multiplexed",
                "file_format",
                "file_size",
                "geo_file_name",
                "software",
                "software_version",
            ):
                shared[f"raw_matrix_files_{field}"] = representative_raw_file.get(field)
            geo_file_name = shared["raw_matrix_files_geo_file_name"]
            if is_empty(geo_file_name) or (
                isinstance(geo_file_name, str) and not geo_file_name.strip()
            ):
                missing_geo_file_names[representative_raw_file.get("@id")] = shared[
                    "raw_matrix_file_alias"
                ]

            # Recorded here, where the samples are still separate values, rather
            # than by splitting raw_file_samples back apart on '; ' afterwards
            file_sample_pairs.extend(
                {
                    "raw_matrix_file_uuid": shared["raw_matrix_file_uuid"],
                    "raw_matrix_file_alias": shared["raw_matrix_file_alias"],
                    "raw_matrix_files_geo_file_name": shared["raw_matrix_files_geo_file_name"],
                    "sample_uuid": uuid,
                }
                for uuid in sample_uuids
            )

            for entry in library_entries:
                lib = entry["library"]
                # This libraries scoped copy of the raw matrix file
                # Which has the library specific sequence_file and sequence_file_set metadata
                raw_file = entry["raw_file"]
                row = dict(shared)
                lib_type = get_config_obj_type(lib, self.configs)
                for field in self.configs.OBJECT_CONFIG[lib_type].get("fields", []):
                    value = lib.get(field)
                    if field == "audit" and self._is_empty_audit(value):
                        continue
                    if field == "samples":
                        value = self._with_sample_names(value, samples)
                        unmapped_samples.update(
                            item.get("@id")
                            for item in to_items(value)
                            if isinstance(item, dict) and is_empty(item.get("sample_name"))
                        )
                    row[f"{lib_type}_{field}"] = value

                for obj_type in ("sequence_files", "sequence_file_sets", "tabular_files"):
                    obj_config = self.configs.OBJECT_CONFIG.get(obj_type, {})
                    for obj_field in obj_config.get("fields", []):
                        values = []
                        for obj in raw_file.get(obj_type, []):
                            value = obj.get(obj_field)
                            if obj_field == "audit":
                                if self._is_empty_audit(value):
                                    continue
                            elif value in (None, ""):
                                continue
                            values.append(value)
                        if obj_field == "audit" and not values:
                            continue
                        row[f"{obj_type}_{obj_field}"] = (
                            self._join_unique(values) if values else None
                        )
                rows.append(row)

                # A sample's CRO orders are those of the file sets on its files
                orders = self._cro_order_parts(row.get("sequence_file_sets_CRO_order"))
                for uuid in sample_uuids:
                    sample_info[uuid]["cro_orders"].update(orders)

        if unnamed_samples:
            print(
                f"====WARNING==== {len(unnamed_samples)} sample(s) have no sample_name and are "
                f"left out of raw_file_samples: {sorted(unnamed_samples)}"
            )
        unmapped_samples.discard(None)
        if unmapped_samples:
            print(
                f"====WARNING==== {len(unmapped_samples)} library sample(s) have no sample_name and "
                f"are left out of the sample_name : barcode map: {sorted(unmapped_samples)}"
            )
        self._warn_shared_sample_names(sample_info)
        self._warn_missing_geo_file_names(missing_geo_file_names)

        main_df = pd.DataFrame(rows)

        # SAMPLES is one row per (raw matrix file, sample), which is what makes a
        # multiplexed file readable. MAIN stays one row per (raw matrix file,
        # library), so it takes a copy of that frame rolled up to one row per
        # file: joining the exploded frame straight on would multiply every
        # library row by the file's sample count.
        sample_df = None
        if sample_metadata and file_sample_pairs and not main_df.empty:
            per_sample_df = pd.DataFrame.from_dict(sample_metadata, orient="index")
            per_sample_df.index.name = "sample_uuid"
            per_sample_df = per_sample_df.reset_index()

            # One row per (raw matrix file, sample), whichever library recorded it
            pairs_df = pd.DataFrame(file_sample_pairs).drop_duplicates(
                subset=["raw_matrix_file_uuid", "sample_uuid"]
            )
            sample_df = pairs_df.merge(per_sample_df, on="sample_uuid", how="left")
            # Before the rollup, which drops empty values: a tissue without a
            # summary would otherwise vanish from a file pooling several samples
            sample_df = self._default_tissue_condition_summary(sample_df)

            # MAIN already has the file alias and geo_file_name from shared, and
            # carries each sample type's _uuid column, so none is rolled up again
            not_rolled_up = (
                "raw_matrix_file_uuid",
                "raw_matrix_file_alias",
                "raw_matrix_files_geo_file_name",
                "sample_uuid",
            )
            rolled_up = sample_df.groupby("raw_matrix_file_uuid", as_index=False).agg(
                {
                    column: self._combine_sample_values
                    for column in sample_df.columns
                    if column not in not_rolled_up
                }
            )
            main_df = main_df.merge(rolled_up, on="raw_matrix_file_uuid", how="left")

            print(
                f"Creating sample DataFrame with {len(sample_df)} rows "
                f"({sample_df['raw_matrix_file_uuid'].nunique()} raw matrix files)..."
            )

        return main_df, sample_df

    def create_samples_dataframe(self, sample_df) -> pd.DataFrame:
        """
        Build the SAMPLES sheet from post-merge sample_df: keep mapped columns,
        and rename them.
        """
        # The summary got its default in create_dataframe; the terms are still
        # controlled-term dicts there, so they get theirs here, once split
        sample_df = self._default_tissue_condition_summary(
            sample_df.copy(), col="experimental_conditions_controlled_terms_term_name"
        )
        plate_experiment = self._frame_has_plate_library(sample_df)

        columns_to_keep = [k for k in PROP_MAP_SAMPLES if k in sample_df.columns]
        columns_to_keep.extend(
            c
            for c in (
                "human_donors_ethnicities_term_name",
                "human_donors_@id",
                self.DONORS_WITHOUT_ETHNICITIES_COL,
                "tissues_@id",
            )
            if c in sample_df.columns and c not in columns_to_keep
        )
        columns_to_keep.extend(
            c
            for c in sample_df.columns
            if re.search("_author_metadata_", c) and c not in columns_to_keep
        )
        if not plate_experiment:
            rt_sources = {key for key, name in PROP_MAP_SAMPLES.items() if name == "RT_index"}
            columns_to_keep = [c for c in columns_to_keep if c not in rt_sources]
        sample_df = sample_df[columns_to_keep].copy()

        sample_df.rename(columns=PROP_MAP_SAMPLES, inplace=True)
        sample_df = strip_author_metadata_column_prefix(sample_df)
        sample_df = collapse_duplicate_columns(sample_df)

        col = "genetic_modifications_strategy"
        if col in sample_df.columns:
            sample_df[col] = sample_df[col].replace(GENETIC_PERTURBATION_MAP)

        # An ExperimentalCondition can carry several controlled terms
        sample_df = join_sequence_column(sample_df, "experimental_condition_term", sep="; ")

        sample_df = self._add_samples_donor_ethnicity(sample_df)
        sample_df = join_sequence_column(sample_df, "sample_probe_barcode")
        sample_df = join_sequence_column(sample_df, "RT_index", sep=",")
        if plate_experiment and "sample_probe_barcode" in sample_df.columns:
            sample_df = sample_df.rename(columns={"sample_probe_barcode": "hash_index"})
        return sample_df

    def _attach_plate_library_id(self, main_df, sample_df):
        """Copy the plate library id onto sample rows so the SAMPLES sheet can see it.

        Rolled up to one value per raw matrix file, so two libraries do not
        repeat each sample. create_samples_dataframe drops the column after
        using it to choose the barcode header.
        """
        plate_id = "plate_based_libraries_@id"
        if (
            sample_df is None
            or sample_df.empty
            or plate_id not in main_df.columns
            or plate_id in sample_df.columns
            or "raw_matrix_file_uuid" not in main_df.columns
            or "raw_matrix_file_uuid" not in sample_df.columns
        ):
            return sample_df

        file_level = main_df.loc[:, ["raw_matrix_file_uuid", plate_id]]
        file_level = file_level.groupby("raw_matrix_file_uuid", as_index=False).agg(
            {plate_id: self._combine_sample_values}
        )
        return sample_df.merge(file_level, on="raw_matrix_file_uuid", how="left")

    def _row_is_gex(self, row) -> bool:
        """Filter df to only GEX libraries"""
        droplet_ft = row.get("droplet_based_libraries_feature_types")
        plate_ft = row.get("plate_based_libraries_feature_types")

        def has_gex(ft):
            if ft is None or (isinstance(ft, float) and pd.isna(ft)):
                return None  # missing
            if isinstance(ft, str):
                return "Gene Expression" in ft
            if isinstance(ft, list):
                return "Gene Expression" in ft
            return "Gene Expression" in str(ft)

        droplet = has_gex(droplet_ft)
        plate = has_gex(plate_ft)

        if droplet is True or plate is True:
            return True
        if droplet is False or plate is False:
            return False

        # Missing feature_types: plate assumed GEX, droplet assumed non-GEX
        if pd.notna(row.get("plate_based_libraries_@id")) or pd.notna(
            row.get("plate_based_libraries_CRO_group_identifier")
        ):
            return True
        if pd.notna(row.get("droplet_based_libraries_@id")) or pd.notna(
            row.get("droplet_based_libraries_CRO_group_identifier")
        ):
            return False
        return True  # if no GEX found, keep all

    def _row_is_geo_library(self, row) -> bool:
        """Filter df to GEX or ATAC libraries."""
        droplet_ft = row.get("droplet_based_libraries_feature_types")
        plate_ft = row.get("plate_based_libraries_feature_types")

        def has_geo_feature(ft):
            if ft is None or (isinstance(ft, float) and pd.isna(ft)):
                return None  # missing
            if isinstance(ft, str):
                return "Gene Expression" in ft or "ATAC" in ft
            if isinstance(ft, list):
                return "Gene Expression" in ft or "ATAC" in ft
            text = str(ft)
            return "Gene Expression" in text or "ATAC" in text

        droplet = has_geo_feature(droplet_ft)
        plate = has_geo_feature(plate_ft)

        if droplet is True or plate is True:
            return True
        if droplet is False or plate is False:
            return False

        # Missing feature_types: plate assumed GEX, droplet assumed non-GEX
        if pd.notna(row.get("plate_based_libraries_@id")) or pd.notna(
            row.get("plate_based_libraries_CRO_group_identifier")
        ):
            return True
        if pd.notna(row.get("droplet_based_libraries_@id")) or pd.notna(
            row.get("droplet_based_libraries_CRO_group_identifier")
        ):
            return False
        return True  # if no GEX/ATAC found, keep all

    def create_md5_checksums_dataframe(self, complete_data) -> pd.DataFrame:
        """
        One row per RawMatrixFile of the MatrixFileSet: its geo_file_name and md5sum.

        Columns follow the GEO submission template ('file name', 'file checksum').
        A file missing either value keeps its row with that cell blank. A missing
        md5sum is warned about here; a missing geo_file_name is not, since
        create_dataframe's warning already lists those files. Rows are sorted by
        file name (blank names last), then by @id. Empty frame when the
        MatrixFileSet has no RawMatrixFiles.
        """
        raw_matrix_files = (complete_data.get("resolved_objects") or {}).get("RawMatrixFile") or {}
        rows = []
        for raw_id, rmf in raw_matrix_files.items():
            file_name = rmf.get("geo_file_name")
            checksum = rmf.get("md5sum")
            if is_empty(checksum):
                print(f"====== WARNING ====== RawMatrixFile {raw_id} has no md5sum; left blank")
            rows.append(
                {
                    GEO_MD5_FILE_NAME_COL: "" if is_empty(file_name) else str(file_name),
                    GEO_MD5_CHECKSUM_COL: "" if is_empty(checksum) else str(checksum),
                    "_id": raw_id,
                }
            )
        md5_df = pd.DataFrame(rows, columns=[GEO_MD5_FILE_NAME_COL, GEO_MD5_CHECKSUM_COL, "_id"])
        md5_df["_blank_name"] = md5_df[GEO_MD5_FILE_NAME_COL].eq("")
        md5_df = md5_df.sort_values(["_blank_name", GEO_MD5_FILE_NAME_COL, "_id"], kind="mergesort")
        return md5_df[[GEO_MD5_FILE_NAME_COL, GEO_MD5_CHECKSUM_COL]].reset_index(drop=True)

    def create_geo_dataframe(self, main_df) -> pd.DataFrame:
        """
        Build GEO submission dataframe from already-split main_df, taking GEX and ATAC libraries.

        Expects _term_name columns (not raw dict columns).
        """
        geo_source = main_df[self._geo_library_mask(main_df)].copy()
        print(f"GEO: filtered to {len(geo_source)} GEX/ATAC rows out of {len(main_df)} MAIN rows")

        # *SRA Experiment or Run (and *BioSample, read out of it below) are required
        # GEO columns, so keep its dbxrefs sources even when no library has dbxrefs.
        subset_keys = [
            k
            for k, geo_col in PROP_MAP_GEO.items()
            if k in geo_source.columns or geo_col == "*SRA Experiment or Run"
        ]
        subset_keys.extend(k for k in GEO_LIBRARY_STRATEGY_SOURCE_COLS if k in geo_source.columns)
        subset_keys.extend(k for k in geo_source.columns if re.search("_author_metadata_", k))
        if "raw_file_sample_uuids" in geo_source.columns:
            subset_keys.append("raw_file_sample_uuids")
        geo_df = geo_source.reindex(columns=subset_keys)
        geo_df.rename(columns=PROP_MAP_GEO, inplace=True)
        geo_df = strip_author_metadata_column_prefix(geo_df)
        geo_df = collapse_duplicate_columns(geo_df)
        # *SRA Experiment or Run and *BioSample come from the GEX library only, so
        # clear the dbxrefs on every other row before the rows are merged by GroupID.
        col = "*SRA Experiment or Run"
        if col in geo_df.columns and not geo_source.empty:
            gex_rows = geo_source.apply(self._row_is_gex, axis=1).astype(bool)
            geo_df.loc[~gex_rows, col] = pd.NA
        if "genetic_modification_alias" in geo_df.columns:
            geo_df["genetic_modification_alias"] = geo_df["genetic_modification_alias"].map(
                self._map_geo_genetic_modification_alias
            )
        geo_df = self._add_geo_molecule(geo_df)
        geo_df = self._add_geo_library_strategy(geo_df)
        # Before the collapse, so a library whose files disagree lists both the
        # value and the default rather than hiding the gap
        geo_df = self._apply_column_defaults(geo_df, GEO_COLUMN_DEFAULTS)

        ethnicity = {}
        if "*library name" in geo_df.columns:
            ethnicity = self._ethnicity_by_library(
                geo_source,
                geo_df["*library name"],
                self._tissue_row_mask(geo_source),
            )

        group_col = "*library name"
        geo_df = collapse_dataframe(geo_df, group_col=group_col)
        if ethnicity:
            geo_df["donor_ethnicity"] = geo_df["*library name"].map(ethnicity)
        col = "genetic_modifications_strategy"
        if col in geo_df.columns:
            geo_df[col] = geo_df[col].map(self._map_geo_genetic_strategy)
        col = "donor_sex"
        if col in geo_df.columns:
            geo_df[col] = geo_df[col].map(self._pool_mixed_geo_sex)
        col = "*library strategy"
        if col in geo_df.columns:
            geo_df[col] = geo_df[col].map(self._pool_mixed_geo_strategy)
        col = PROP_MAP_GEO[EXPERIMENTAL_CONDITION_SUMMARY_COL]
        if col in geo_df.columns:
            geo_df[col] = geo_df[col].map(self._join_distinct_summaries)
        geo_df = self._add_geo_title(
            geo_df, source_col=col, drop_source=False, max_length=GEO_TITLE_MAX_LENGTH
        )
        geo_df = geo_df.drop(columns=["raw_file_sample_uuids"], errors="ignore")
        col = "*single or paired-end"
        if col in geo_df.columns:
            geo_df[col] = geo_df[col].replace(GEO_RUN_CARDINALITY_MAP)
        col = "*instrument model"
        if col in geo_df.columns:
            geo_df[col] = geo_df[col].replace(GEO_INSTRUMENT_MODEL_MAP)
        col = "*SRA Experiment or Run"
        if col in geo_df.columns:
            # Both columns come from the same dbxrefs cell, so read BioSample out
            # before the SRA accessions overwrite it.
            biosample = geo_df[col].map(self._extract_geo_biosample)
            geo_df[col] = geo_df[col].map(self._extract_geo_sra_accession)
            geo_df.insert(geo_df.columns.get_loc(col) + 1, "*BioSample", biosample)
        return expand_list_column(geo_df, "processed data file")

    @staticmethod
    def _extract_dbxref_accessions(val, prefix: str):
        """Take unique accessions after a given prefix from a dbxref cell."""
        accessions = []
        for item in to_items(val):
            text = str(item).strip()
            if text.startswith(prefix):
                accession = text[len(prefix) :]
                if accession:
                    accessions.append(accession)
        unique = list(dict.fromkeys(accessions))
        if not unique:
            return pd.NA
        return unique[0] if len(unique) == 1 else unique

    @classmethod
    def _extract_geo_sra_accession(cls, val):
        """Take unique accessions after an SRA: prefix from a dbxref cell."""
        return cls._extract_dbxref_accessions(val, "SRA:")

    @classmethod
    def _extract_geo_biosample(cls, val):
        """Take unique accessions after a Biomaterial: prefix from a dbxref cell."""
        return cls._extract_dbxref_accessions(val, "Biomaterial:")

    @staticmethod
    def _map_geo_genetic_strategy(val):
        """Translate each '; '-joined genetic strategy; leave non-strings unchanged."""
        if not isinstance(val, str):
            return val
        parts = [part.strip() for part in val.split("; ") if part.strip()]
        if not parts:
            return val
        mapped = [GENETIC_PERTURBATION_MAP.get(part, part) for part in parts]
        return "; ".join(mapped)

    @classmethod
    def _map_geo_genetic_modification_alias(cls, val):
        """Sanitize a GEO genetic_modification_alias cell; empty stays empty."""
        if is_empty(val):
            return val
        return cls._genetic_modification_alias_label(val)

    @staticmethod
    def _pool_mixed_geo_strategy(val):
        """Rewrite a mix of scRNA-seq, snRNA-seq, and RNA-Seq to RNA-Seq."""
        rna_strategies = {"scRNA-seq", "snRNA-seq", "RNA-Seq"}
        if isinstance(val, (list, tuple)):
            strategies = {str(item).strip() for item in val if not is_empty(item)}
            if len(strategies) >= 2 and strategies <= rna_strategies:
                return "RNA-Seq"
        return val

    @staticmethod
    def _pool_mixed_geo_sex(val):
        """Rewrite male and female, as a list or a '; '-joined string, to a pooled label."""
        if isinstance(val, (list, tuple)):
            parts = [part for item in val if not is_empty(item) for part in str(item).split("; ")]
        elif isinstance(val, str):
            parts = val.split("; ")
        else:
            return val
        sexes = {part.strip().lower() for part in parts if part.strip()}
        if sexes == {"male", "female"}:
            return "pooled male and female"
        return val

    @staticmethod
    def _add_geo_title(
        geo_df: pd.DataFrame,
        *,
        title_col: str = "*title",
        source_col: str = EXPERIMENTAL_CONDITION_SUMMARY_COL,
        drop_source: bool = True,
        name_col: str = "*library name",
        strategy_col: str = "*library strategy",
        max_length: int | None = None,
    ) -> pd.DataFrame:
        """
        Build title as '<library name> <library strategy>; <summary>; pooled;
        <genetic modification strategy>'.

        The library name is the library's CRO_group_identifier. It leads every
        title, which keeps GEO titles unique (GEO requires that), and the format
        is the same whether or not a library has an ExperimentalCondition.
        Empty parts are skipped; see _geo_title.
        drop_source=False keeps the summary column, for a sheet that also
        reports it under its own name.
        max_length warns about, but does not truncate, any title longer than
        it, so a curator can shorten it by hand; GEO caps titles at 120.
        """
        geo_df = geo_df.copy()
        geo_df[title_col] = geo_df.apply(
            DB2Flattener._geo_title,
            axis=1,
            summary_col=source_col,
            name_col=name_col,
            strategy_col=strategy_col,
        )
        if max_length is not None:
            too_long = [
                title
                for title in geo_df[title_col]
                if isinstance(title, str) and len(title) > max_length
            ]
            if too_long:
                print(
                    f"====WARNING==== {len(too_long)} {title_col} value(s) exceed {max_length} "
                    f"characters and will need shortening, e.g. {too_long[0]!r} "
                    f"({len(too_long[0])} characters)"
                )
        if drop_source and source_col in geo_df.columns:
            geo_df = geo_df.drop(columns=[source_col])
        return geo_df

    @staticmethod
    def _geo_title(
        row: pd.Series,
        summary_col: str = EXPERIMENTAL_CONDITION_SUMMARY_COL,
        name_col: str = "*library name",
        strategy_col: str = "*library strategy",
    ):
        """
        One row's title; see _add_geo_title for the order.

        'pooled' only when the row has more than one distinct sample uuid, so
        samples sharing a sample_name, or lacking one, still count. A row without
        raw_file_sample_uuids counts its distinct sample names instead. Any cell
        may be a list after collapse_dataframe, or a '; '-joined string, so each
        is read through _distinct_parts. A library whose samples carry several
        distinct summaries gets them sorted and joined with '; '. Genetic
        modification strategies are mapped through GENETIC_PERTURBATION_MAP,
        since _map_geo_genetic_strategy leaves list cells unmapped.
        """
        parts = DB2Flattener._distinct_parts
        strategies = [
            GENETIC_PERTURBATION_MAP.get(part, part)
            for part in parts(row.get("genetic_modifications_strategy"))
        ]

        left = " ".join(
            part
            for part in (
                "; ".join(parts(row.get(name_col))),
                "; ".join(parts(row.get(strategy_col))),
            )
            if part
        )
        uuids = parts(row.get("raw_file_sample_uuids"))
        pooled = len(uuids) > 1 if uuids else len(parts(row.get("samples"))) > 1
        groups = [
            left,
            "; ".join(parts(row.get(summary_col))),
            "pooled" if pooled else "",
            "; ".join(dict.fromkeys(strategies)),
        ]
        return "; ".join(group for group in groups if group) or None

    @staticmethod
    def _distinct_parts(value) -> list[str]:
        """
        Distinct non-empty items of a cell, sorted.

        A cell may be a scalar, a list (after collapse_dataframe), or a
        '; '-joined string (how create_dataframe joins several values), so
        every item is split on '; ' first.
        """
        items = {
            part.strip()
            for item in to_items(value)
            if not is_empty(item)
            for part in str(item).split("; ")
        } - {""}
        return sorted(items)

    @staticmethod
    def _join_distinct_summaries(value):
        """
        Distinct summaries in a cell, sorted and joined with '; '.

        Each item is split on '; ' first, because create_dataframe joins a
        sample's several conditions that way: ['a; b', 'a'] becomes 'a; b'.
        """
        return "; ".join(DB2Flattener._distinct_parts(value)) or None

    @staticmethod
    def _add_geo_molecule(geo_df: pd.DataFrame) -> pd.DataFrame:
        """Build *molecule from feature_types and library_protocol."""

        def _feature_types(row: pd.Series):
            droplet_ft = row.get(GEO_LIBRARY_STRATEGY_FEATURE_COL)
            if not is_empty(droplet_ft):
                return droplet_ft
            return row.get(GEO_LIBRARY_STRATEGY_PLATE_FEATURE_COL)

        def _has_feature(ft, name: str) -> bool:
            if is_empty(ft):
                return False
            if isinstance(ft, list):
                return name in ft
            return name in str(ft)

        def _map_row(row: pd.Series):
            ft = _feature_types(row)
            if _has_feature(ft, "ATAC"):
                return "genomic DNA"
            if _has_feature(ft, "Gene Expression"):
                protocol = row.get("library_protocol")
                if protocol in GEO_FLEX_LIBRARY_PROTOCOLS:
                    return "total RNA"
                return "polyA RNA"
            return None

        geo_df = geo_df.copy()
        geo_df["*molecule"] = geo_df.apply(_map_row, axis=1)
        return geo_df

    @staticmethod
    def _add_geo_library_strategy(geo_df: pd.DataFrame) -> pd.DataFrame:
        """Build *library strategy from feature_types and suspension_type, then drop sources."""
        source_cols = [c for c in GEO_LIBRARY_STRATEGY_SOURCE_COLS if c in geo_df.columns]
        if not source_cols:
            return geo_df

        def _feature_types(row: pd.Series):
            droplet_ft = row.get(GEO_LIBRARY_STRATEGY_FEATURE_COL)
            if not is_empty(droplet_ft):
                return droplet_ft
            return row.get(GEO_LIBRARY_STRATEGY_PLATE_FEATURE_COL)

        def _has_feature(ft, name: str) -> bool:
            if is_empty(ft):
                return False
            if isinstance(ft, list):
                return name in ft
            return name in str(ft)

        def _suspension_types(row: pd.Series) -> list:
            items = []
            for col in GEO_SUSPENSION_TYPE_COLS:
                if col in row.index:
                    items.extend(to_items(row.get(col)))
            return list(dict.fromkeys(items))

        def _map_row(row: pd.Series):
            ft = _feature_types(row)
            if _has_feature(ft, "Gene Expression"):
                strategies = []
                for susp in _suspension_types(row):
                    mapped = GEO_LIBRARY_STRATEGY_MAP.get(("Gene Expression", susp))
                    if mapped:
                        strategies.append(mapped)
                unique = list(dict.fromkeys(strategies))
                if not unique:
                    return None
                return unique[0] if len(unique) == 1 else unique
            if _has_feature(ft, "ATAC"):
                return GEO_LIBRARY_STRATEGY_MAP[("ATAC", None)]
            return None

        geo_df = geo_df.copy()
        geo_df["*library strategy"] = geo_df.apply(_map_row, axis=1)
        return geo_df.drop(columns=source_cols)

    def _sample_probe_barcode_map(self, library_samples):
        """
        Build one library's 'sample_name : barcode|barcode' map.

        library_samples is a library's embedded 'samples' field, each item
        carrying 'sample_name' (added by _with_sample_names) and
        'multiplexing_barcodes'. Entries are sorted by sample_name, so the
        string does not depend on the API's ordering. Returns None when no
        sample carries barcodes.
        """
        if not isinstance(library_samples, list):
            return None

        entries = []
        for sample in library_samples:
            if not isinstance(sample, dict):
                continue
            name = sample.get("sample_name")
            if is_empty(name):
                continue
            barcodes = sample.get("multiplexing_barcodes") or []
            if isinstance(barcodes, str):
                barcodes = [barcodes]
            entries.append((str(name), "|".join(str(barcode) for barcode in barcodes)))

        if not any(barcodes for _, barcodes in entries):
            return None

        entries.sort(key=lambda entry: entry[0])
        return ", ".join(f"{name} : {barcodes}" for name, barcodes in entries)

    @staticmethod
    def _with_sample_names(library_samples, sample_objs):
        """
        Copy of a library's embedded 'samples' with each item's 'sample_name'
        filled in from the full sample objects. The API embeds these items
        without sample_name.
        """
        if not isinstance(library_samples, list):
            return library_samples
        names = {
            obj.get("@id"): obj.get("sample_name")
            for obj in sample_objs
            if isinstance(obj, dict) and obj.get("@id")
        }
        result = []
        for item in library_samples:
            if isinstance(item, dict) and "sample_name" not in item and item.get("@id") in names:
                item = {**item, "sample_name": names[item["@id"]]}
            result.append(item)
        return result

    def create_sra_biosample_dataframe(self, main_df, library_ids=None) -> pd.DataFrame:
        """
        Build the SRA/BioSample dataframe from main_df: one row per CRO group.

        Grouped on the library's CRO_group_identifier, which
        PROP_MAP_SRA_BIOSAMPLE renames to 'sample_name'. That identifier spans a
        group's libraries, so the GEX libraries are taken and the rest dropped,
        as on GEO, one row per group rather than per library.

        library_ids is the _library_ids Series for this same main_df, row-aligned
        and unfiltered. SRA_FILE needs the same Series, so flatten_matrix_file_set
        builds it once and hands it to both; left unset it is built here, which is
        what a caller holding only main_df wants.
        """
        group_cols = [
            col
            for col in (
                "droplet_based_libraries_CRO_group_identifier",
                "plate_based_libraries_CRO_group_identifier",
            )
            if col in main_df.columns
        ]
        if not group_cols:
            print(
                "Warning: MAIN has no library CRO group identifier column; "
                "SRA_BIOSAMPLE will be empty"
            )
            return pd.DataFrame()

        if main_df.empty:
            return pd.DataFrame()

        # Filtered before anything is built: every cell below is keyed by a
        # sample_name taken from this frame, so the two have to stay row-aligned
        gex_mask = main_df.apply(self._row_is_gex, axis=1)
        print(
            f"SRA_BIOSAMPLE: filtered to {int(gex_mask.sum())} GEX rows "
            f"out of {len(main_df)} MAIN rows"
        )
        # The one cell taken from the unfiltered frame, so it has to be built here
        library_id = self._library_ids_by_group(main_df, gex_mask, library_ids=library_ids)
        main_df = main_df[gex_mask].reset_index(drop=True)
        if main_df.empty:
            return pd.DataFrame()

        columns_to_keep = [k for k in PROP_MAP_SRA_BIOSAMPLE if k in main_df.columns]
        sra_df = main_df[columns_to_keep].copy()

        sra_df.rename(columns=PROP_MAP_SRA_BIOSAMPLE, inplace=True)
        sra_df = collapse_duplicate_columns(sra_df)

        # Every cell below is built while sample_name is still row-aligned with
        # main_df, then attached after the collapse: one value per library already,
        # so there is nothing left to aggregate. Donor cells split their MAIN value
        # on '; ' because create_dataframe collapses a multi-donor sample that way.
        donor_prefixes = ("human_donors", "non_human_donors")
        isolate = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "cxg_donor_id",
            prefixes=donor_prefixes,
            split_joined=True,
            formatter=self._format_pooled_values,
        )
        sex = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "sex",
            prefixes=donor_prefixes,
            split_joined=True,
            formatter=self._format_pooled_sex,
        )
        ethnicity = self._ethnicity_by_library(
            main_df,
            sra_df["sample_name"],
            self._tissue_row_mask(main_df),
        )
        age = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "developmental_stages_term_name",
            transform=ages_from_developmental_stages,
            formatter=self._format_pooled_values,
        )
        age_lower = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "lower_bound_age",
            "age_units",
            optional=True,
            transform=age_with_units,
            formatter=self._format_pooled_values,
        )
        age_upper = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "upper_bound_age",
            "age_units",
            optional=True,
            transform=age_with_units,
            formatter=self._format_pooled_values,
        )
        provider = self._biomaterial_provider_by_library(main_df, sra_df["sample_name"])
        collection_date = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "date_obtained"
        )
        geo_loc_name = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "collection_geographical_location"
        )
        tissue = self._tissue_by_library(main_df, sra_df["sample_name"])
        suspension_type = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "suspension_type", optional=True
        )
        # Distinct ExperimentalCondition summaries across the library's samples.
        # A sample with no condition contributes nothing. Pooled with '; '
        # rather than ', ', since summaries themselves contain commas.
        condition_summary = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "summary",
            optional=True,
            prefixes=("experimental_conditions",),
            gap=None,
            split_joined=True,
            formatter=lambda values: self._format_pooled_values(values, sep="; "),
        )
        # intended_cell_types is only on cell lines and organoids, so a tissue or
        # primary cell culture genuinely cannot have one, hence 'not applicable'
        intended_cell_type = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "intended_cell_types_term_name",
            optional=True,
            prefixes=("cell_lines", "organoids"),
            gap="not applicable",
        )
        # The suspension columns below are on all four sample types, and take
        # their sources from BIOHUB: kits to selection_kits, enrichment factors
        # to selection_markers.
        enriched_cell_types = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "enriched_cell_types_term_name", optional=True
        )
        depleted_cell_types = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "depleted_cell_types_term_name", optional=True
        )
        selection_kits = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "selection_kits", optional=True
        )
        enrichment_factors = self._sample_field_by_library(
            main_df, sra_df["sample_name"], "selection_markers", optional=True
        )
        # preservation_method is on tissues alone, so any other sample type has
        # none to report, hence 'not applicable'
        preservation_method = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "preservation_method",
            optional=True,
            prefixes=("tissues",),
            gap="not applicable",
        )
        # 'strategy' lives on the linked GeneticModification, whose url_prefix is
        # itself the MAIN column prefix. A sample with no modification has no
        # strategy to report, hence 'not applicable'.
        genetic_strategy = self._sample_field_by_library(
            main_df,
            sra_df["sample_name"],
            "strategy",
            optional=True,
            prefixes=("genetic_modifications",),
            gap="not applicable",
            translate=GENETIC_PERTURBATION_MAP,
            split_joined=True,
        )

        # New optional columns: every one is left out when no group has a value,
        # and otherwise fills a group with no value with 'not applicable', or
        # 'none' for disease. Only the sample types with the field are read.
        def optional_field(field, prefixes=SAMPLE_URL_PREFIXES, gap=NOT_APPLICABLE):
            return self._sample_field_by_library(
                main_df,
                sra_df["sample_name"],
                field,
                optional=True,
                prefixes=prefixes,
                gap=gap,
            )

        selection_methods = optional_field("selection_methods")
        disease = optional_field("diseases_term_name", gap=NO_DISEASE)
        cell_line = optional_field("sample_terms_term_name", prefixes=("cell_lines",))
        # MAIN column -> sheet column, for the fields no sheet carried before
        part_3 = []
        for source, column in PART_3_PROP_MAP.items():
            prefix, field = self._split_sample_column(source)
            part_3.append((column, optional_field(field, prefixes=(prefix,))))

        # Barcodes are per row, so they do go through the collapse: that is what
        # turns rows disagreeing on the map into a list
        barcode_map = None
        for samples_col in ("droplet_based_libraries_samples", "plate_based_libraries_samples"):
            if samples_col not in main_df.columns:
                continue
            mapped = main_df[samples_col].map(self._sample_probe_barcode_map)
            barcode_map = mapped if barcode_map is None else barcode_map.fillna(mapped)
        if barcode_map is not None and barcode_map.map(lambda v: not is_empty(v)).any():
            barcode_column = (
                "sample_name: hash_index"
                if self._frame_has_plate_library(main_df)
                else "sample_name: sample_probe_barcode"
            )
            sra_df[barcode_column] = barcode_map

        unnamed = int(sra_df["sample_name"].isna().sum())
        if unnamed:
            print(
                f"Warning: dropping {unnamed} of {len(sra_df)} MAIN row(s) with no library "
                "CRO group identifier from SRA_BIOSAMPLE"
            )
            sra_df = sra_df[sra_df["sample_name"].notna()]

        if sra_df.empty:
            return sra_df

        if len(sra_df.columns) == 1:
            # groupby().agg({}) raises, so a frame of nothing but the key dedupes
            sra_df = sra_df.drop_duplicates().reset_index(drop=True)
        else:
            sra_df = collapse_dataframe(sra_df, group_col="sample_name")

        # Beside sample_name rather than at the end: this is what identifies the
        # row's libraries, now the key names their group instead. Positional, so
        # it cannot join the append-ordered lists below.
        if library_id:
            sra_df.insert(1, "library_id", sra_df["sample_name"].map(library_id))

        # Required: every builder above seeds a cell for every group, so these
        # are always assigned - a blank one would be rejected by BioSample
        required = (
            ("*isolate", isolate),
            ("*age", age),
            ("*sex", sex),
            ("*tissue", tissue),
            ("*biomaterial_provider", provider),
            ("*collection_date", collection_date),
            ("*geo_loc_name", geo_loc_name),
        )
        # Optional: the column is left out entirely when no group has a value,
        # but once one does, every group gets a cell
        optional = (
            ("suspension_type", suspension_type),
            ("experimental_condition_summary", condition_summary),
            ("intended_cell_type", intended_cell_type),
            ("suspension_enriched_cell_types", enriched_cell_types),
            ("suspension_depleted_cell_types", depleted_cell_types),
            ("suspension_selection_kits", selection_kits),
            ("suspension_enrichment_factors", enrichment_factors),
            ("genetic_perturbation_strategy", genetic_strategy),
            ("preservation_method", preservation_method),
            ("ethnicity", ethnicity),
            ("age_lower_bound", age_lower),
            ("age_upper_bound", age_upper),
            ("suspension_selection_methods", selection_methods),
            ("disease", disease),
            ("cell_line", cell_line),
            *part_3,
        )
        for column, cells in required:
            sra_df[column] = sra_df["sample_name"].map(cells)
        for column, cells in optional:
            if cells:
                sra_df[column] = sra_df["sample_name"].map(cells)

        return sra_df

    def create_sequence_file_set_dataframe(self, complete_data) -> pd.DataFrame:
        """
        One row per SequenceFileSet: uuid, library link and filenames from linked files.

        Filenames come from index1, index2, read1, read2, read3, trimmed_cram,
        untrimmed_cram in that order. Each SequenceFile prefers sra_file_names,
        else the s3_uri basename.
        Intermediate only; not written as a CSV.

        Cross-checks each set's slots against the SequenceFiles gathered for its
        library (across all its raw matrix files) and warns on mismatches; see
        _cross_check_library_slots.
        """
        if not complete_data:
            return pd.DataFrame()

        resolved = complete_data.get("resolved_objects") or {}
        seq_files_by_id = resolved.get("SequenceFile") or {}
        rows_by_set_id = {}
        issues = {kind: {} for kind in SLOT_ISSUE_KINDS}
        attached_file_ids = set()

        for lib_data in (complete_data.get("libraries") or {}).values():
            # What this library's SRA rows can see: files and sets across all its raw files
            library_files = {}
            library_sets = {}
            for raw_file in lib_data.get("raw_matrix_files") or []:
                local_files = {
                    sf.get("@id"): sf
                    for sf in (raw_file.get("sequence_files") or [])
                    if isinstance(sf, dict) and sf.get("@id")
                }
                library_files.update(local_files)
                for file_set in raw_file.get("sequence_file_sets") or []:
                    if not isinstance(file_set, dict):
                        continue
                    set_id = file_set.get("@id")
                    if not set_id:
                        continue
                    library_sets.setdefault(set_id, file_set)
                    if set_id in rows_by_set_id:
                        continue
                    library_ref = file_set.get("library", "")
                    if isinstance(library_ref, dict):
                        library_atid = library_ref.get("@id") or None
                    else:
                        library_atid = library_ref or None
                    names = []
                    total_size = 0
                    for slot in SEQUENCE_FILE_SET_FILE_SLOTS:
                        ref = file_set.get(slot)
                        if is_empty(ref):
                            continue
                        file_id = ref.get("@id") if isinstance(ref, dict) else ref
                        if not file_id:
                            continue
                        seq_file = local_files.get(file_id) or seq_files_by_id.get(file_id)
                        if not seq_file:
                            continue
                        names.extend(self._sequence_file_filenames(seq_file))
                        total_size += self._coerce_file_size(seq_file.get("file_size"))
                    names = list(dict.fromkeys(names))
                    set_uuid = file_set.get("uuid")
                    if is_empty(set_uuid):
                        set_uuid = extract_uuid_from_id(set_id)
                    row = {
                        "sequence_file_set_@id": set_id,
                        "sequence_file_set_uuid": set_uuid,
                        "library_@id": library_atid,
                        "file_size": total_size,
                    }
                    for i, name in enumerate(names):
                        col = "filename" if i == 0 else f"filename{i + 1}"
                        row[col] = name
                    rows_by_set_id[set_id] = row

            attached_file_ids.update(library_files)
            self._cross_check_library_slots(library_sets, library_files, seq_files_by_id, issues)

        for file_id, seq_file in seq_files_by_id.items():
            if file_id not in attached_file_ids and isinstance(seq_file, dict):
                set_ids = sorted(self._sequence_file_set_ids(seq_file))
                issues["unattached"].setdefault(
                    (file_id,), (self._object_label(seq_file), ", ".join(set_ids) or "none")
                )

        self._warn_sequence_file_set_slot_mismatches(issues)
        if not rows_by_set_id:
            return pd.DataFrame()
        return pd.DataFrame(list(rows_by_set_id.values()))

    @staticmethod
    def _sequence_file_set_ids(seq_file) -> set:
        """The set @ids a SequenceFile lists in sequence_file_sets."""
        refs = seq_file.get("sequence_file_sets") or []
        if isinstance(refs, (str, dict)):
            refs = [refs]
        ids = set()
        for ref in refs:
            ref_id = ref.get("@id") if isinstance(ref, dict) else ref
            if ref_id:
                ids.add(ref_id)
        return ids

    @staticmethod
    def _object_label(obj) -> str:
        """First alias of an embedded or full object, else its @id."""
        aliases = obj.get("aliases") if isinstance(obj, dict) else None
        if isinstance(aliases, list) and aliases:
            return str(aliases[0])
        return (obj.get("@id") if isinstance(obj, dict) else None) or str(obj)

    @classmethod
    def _cross_check_library_slots(cls, library_sets, library_files, seq_files_by_id, issues):
        """
        Record mismatches between one library's sets and its gathered SequenceFiles.

        library_files are the derived_from SequenceFiles that reach this library
        through a set, across all of its raw matrix files, which is what its SRA
        rows see. For each slot whose file is not among them, the reason is:
        - not_gathered: no raw matrix file is derived from it;
        - no_back_link: it was gathered, but its sequence_file_sets does not list
          the set, so the gatherer never linked it to this library.
        Reverse direction, not_in_slots: a library file lists one of these sets,
        but none of that set's slots names it.
        """
        for set_id, file_set in library_sets.items():
            slot_file_ids = set()
            for slot in SEQUENCE_FILE_SET_FILE_SLOTS:
                ref = file_set.get(slot)
                if is_empty(ref):
                    continue
                file_id = ref.get("@id") if isinstance(ref, dict) else ref
                if not file_id:
                    continue
                slot_file_ids.add(file_id)
                if file_id in library_files:
                    continue
                gathered = seq_files_by_id.get(file_id)
                kind = "no_back_link" if gathered else "not_gathered"
                label = cls._object_label(gathered or ref)
                issues[kind].setdefault((set_id, slot, file_id), label)

            for file_id, seq_file in library_files.items():
                if file_id not in slot_file_ids and set_id in cls._sequence_file_set_ids(seq_file):
                    issues["not_in_slots"].setdefault((set_id, file_id), None)

    @staticmethod
    def _warn_sequence_file_set_slot_mismatches(issues):
        """Print one warning block per non-empty issue kind, sorted by @id."""
        for kind, header in SLOT_ISSUE_KINDS.items():
            found = issues.get(kind) or {}
            if not found:
                continue
            lines = [f"====WARNING==== {len(found)} {header}:"]
            for key, value in sorted(found.items()):
                if kind == "not_in_slots":
                    set_id, file_id = key
                    lines.append(f"  {set_id}: {file_id}")
                elif kind == "unattached":
                    (file_id,) = key
                    label, set_ids = value
                    name = "" if label == file_id else f" ({label})"
                    lines.append(f"  {file_id}{name}: sequence_file_sets {set_ids}")
                else:
                    set_id, slot, file_id = key
                    name = "" if value == file_id else f" ({value})"
                    lines.append(f"  {set_id} {slot}: {file_id}{name}")
            print("\n".join(lines))

    @classmethod
    def _sequence_file_filenames(cls, seq_file: dict) -> list[str]:
        """Filenames for one SequenceFile: prefer sra_file_names, else s3_uri basename."""
        sra_names = seq_file.get("sra_file_names")
        if not is_empty(sra_names):
            return cls._sra_filename_parts(sra_names, basename=False)
        s3_uri = seq_file.get("s3_uri")
        if not is_empty(s3_uri):
            return cls._sra_filename_parts(s3_uri, basename=True)
        return []

    @staticmethod
    def _coerce_file_size(val) -> int:
        """Parse a single file_size cell to a non-negative int; missing/invalid → 0."""
        if is_empty(val):
            return 0
        try:
            return max(0, int(float(val)))
        except (TypeError, ValueError):
            return 0

    @classmethod
    def _sra_file_size_from_sequence_file_sets(cls, sra_rows, sequence_file_set_df) -> pd.Series:
        """Sum SequenceFileSet file_size totals per library (same source as CRISPR)."""
        if (
            sra_rows.empty
            or "_library_atid" not in sra_rows.columns
            or sequence_file_set_df is None
            or sequence_file_set_df.empty
            or "library_@id" not in sequence_file_set_df.columns
            or "file_size" not in sequence_file_set_df.columns
        ):
            return pd.Series(0, index=sra_rows.index, dtype=int)

        sizes = sequence_file_set_df.copy()
        sizes["file_size"] = sizes["file_size"].map(cls._coerce_file_size)
        by_library = sizes.groupby("library_@id", sort=False)["file_size"].sum()
        return (
            sra_rows["_library_atid"]
            .map(by_library)
            .fillna(0)
            .map(cls._coerce_file_size)
            .astype(int)
        )

    @staticmethod
    def _sequence_file_set_uuids_by_library(sra_rows, sequence_file_set_df) -> pd.Series:
        """Per SRA row, the uuids of every SequenceFileSet linked to its library."""
        empty = pd.Series([[] for _ in range(len(sra_rows))], index=sra_rows.index, dtype=object)
        if (
            sra_rows.empty
            or "_library_atid" not in sra_rows.columns
            or sequence_file_set_df is None
            or sequence_file_set_df.empty
            or "library_@id" not in sequence_file_set_df.columns
            or "sequence_file_set_uuid" not in sequence_file_set_df.columns
        ):
            return empty

        sets = sequence_file_set_df
        if "sequence_file_set_@id" in sets.columns:
            sets = sets.sort_values("sequence_file_set_@id", kind="mergesort")
        by_library = {}
        for library_atid, set_uuid in zip(
            sets["library_@id"], sets["sequence_file_set_uuid"], strict=True
        ):
            if is_empty(library_atid) or is_empty(set_uuid):
                continue
            uuids = by_library.setdefault(library_atid, [])
            if set_uuid not in uuids:
                uuids.append(set_uuid)
        return pd.Series(
            [list(by_library.get(atid, [])) for atid in sra_rows["_library_atid"]],
            index=sra_rows.index,
            dtype=object,
        )

    @staticmethod
    def _drop_empty_sra_filename_columns(df: pd.DataFrame) -> pd.DataFrame:
        """Drop filename / filenameN columns that are empty for every row."""
        if df is None or df.empty:
            return df
        drop_cols = []
        for col in df.columns:
            if col != "filename" and not re.fullmatch(r"filename\d+", str(col)):
                continue
            if all(is_empty(v) for v in df[col].tolist()):
                drop_cols.append(col)
        return df.drop(columns=drop_cols) if drop_cols else df

    @staticmethod
    def _sra_sequence_file_set_rows(file_chunk: pd.DataFrame) -> pd.DataFrame:
        """
        One row per (library_ID, sequence_file_set_uuid) for an SRA file chunk.

        A library with several SequenceFileSets repeats its library_ID on each row.
        Libraries with no linked SequenceFileSet are warned about and left out.
        """
        columns = ["library_ID", "sequence_file_set_uuid"]
        if (
            file_chunk is None
            or file_chunk.empty
            or "library_ID" not in file_chunk.columns
            or "_sequence_file_set_uuids" not in file_chunk.columns
        ):
            return pd.DataFrame(columns=columns)

        rows = []
        missing = []
        for library_id, uuids in zip(
            file_chunk["library_ID"], file_chunk["_sequence_file_set_uuids"], strict=True
        ):
            if is_empty(library_id):
                continue
            uuids = [u for u in (uuids if isinstance(uuids, list) else []) if not is_empty(u)]
            if not uuids:
                if library_id not in missing:
                    missing.append(library_id)
                continue
            rows.extend((library_id, set_uuid) for set_uuid in uuids)

        if missing:
            print(
                f"====WARNING==== {len(missing)} library_ID(s) have no SequenceFileSet uuid "
                f"and are left out of sra_sequence_fileset: {', '.join(map(str, missing))}"
            )
        return pd.DataFrame(rows, columns=columns).drop_duplicates().reset_index(drop=True)

    def _write_sra_chunked_outputs(self, sra_dir, sra_files_df, sra_biosample_df, sra_xml=None):
        """
        Write setN/sra_file_setN.tsv, setN/sra_biosample_setN.tsv and
        setN/sra_sequence_fileset_setN.tsv
        under ≤4.8 TB sample_name packs.

        sra_xml (config, project, release_date, s3_bucket, s3_prefix,
        biosample_spuids, sequence_file_sets) also writes setN/submission.xml from
        the same two frames, one run per SequenceFileSet. Set 1 creates the
        BioProject; later sets reference it.
        """
        chunks = self._chunk_sra_by_sample_name(sra_files_df)
        for set_n, file_chunk in enumerate(chunks, start=1):
            helper_cols = ["file_size", "_sequence_file_set_uuids", SRA_LIBRARY_KEY_COL]
            write_files = file_chunk.drop(columns=helper_cols, errors="ignore")
            write_files = self._drop_empty_sra_filename_columns(write_files)
            sample_names = set()
            if "sample_name" in write_files.columns:
                sample_names = {
                    name for name in write_files["sample_name"].tolist() if not is_empty(name)
                }
            if (
                sra_biosample_df is not None
                and not sra_biosample_df.empty
                and "sample_name" in sra_biosample_df.columns
            ):
                bio_chunk = sra_biosample_df[
                    sra_biosample_df["sample_name"].isin(sample_names)
                ].copy()
            else:
                bio_chunk = pd.DataFrame()

            # Sanitize first, then write unquoted: a literal '"' is written as-is
            # rather than wrapped and doubled, and any tab or newline that got
            # past the sanitizer raises instead of writing a corrupt row.
            write_files = sanitize_tabular_dataframe(write_files)
            bio_chunk = sanitize_tabular_dataframe(bio_chunk)

            # Everything for one set in one folder, ready to upload together
            set_dir = sra_dir / f"set{set_n}"
            set_dir.mkdir(parents=True, exist_ok=True)
            file_output = set_dir / f"sra_file_set{set_n}.tsv"
            bio_output = set_dir / f"sra_biosample_set{set_n}.tsv"
            print(f"Saving SRA file DataFrame to {file_output}...")
            write_files.to_csv(file_output, index=False, sep="\t", quoting=csv.QUOTE_NONE)
            print(f"✅ SRA file TSV file created: {file_output}")
            print(f"   Rows: {len(write_files)}")
            print(f"   Columns: {len(write_files.columns)}")
            print(f"Saving SRA/BioSample DataFrame to {bio_output}...")
            bio_chunk.to_csv(bio_output, index=False, sep="\t", quoting=csv.QUOTE_NONE)
            print(f"✅ SRA/BioSample TSV file created: {bio_output}")
            print(f"   Rows: {len(bio_chunk)}")
            print(f"   Columns: {len(bio_chunk.columns)}")

            fileset_chunk = sanitize_tabular_dataframe(self._sra_sequence_file_set_rows(file_chunk))
            fileset_output = set_dir / f"sra_sequence_fileset_set{set_n}.tsv"
            print(f"Saving SRA sequence file set DataFrame to {fileset_output}...")
            fileset_chunk.to_csv(fileset_output, index=False, sep="\t", quoting=csv.QUOTE_NONE)
            print(f"✅ SRA sequence file set TSV file created: {fileset_output}")
            print(f"   Rows: {len(fileset_chunk)}")

            if sra_xml is not None:
                # NCBI expects the file named submission.xml, one per upload folder
                xml_output = set_dir / "submission.xml"
                print(f"Saving SRA submission XML to {xml_output}...")
                # One run per SequenceFileSet, listing that set's own files
                xml_files = split_sequence_file_set_rows(
                    file_chunk, sra_xml["sequence_file_sets"]
                ).drop(columns=helper_cols, errors="ignore")
                tree = build_sra_submission_xml(
                    bio_chunk,
                    sanitize_tabular_dataframe(xml_files),
                    config=sra_xml["config"],
                    project=sra_xml["project"],
                    release_date=sra_xml["release_date"],
                    s3_bucket=sra_xml["s3_bucket"],
                    s3_prefix=sra_xml["s3_prefix"],
                    biosample_spuids=sra_xml["biosample_spuids"],
                    biosample_titles=sra_xml.get("biosample_titles"),
                    biosample_accessions=sra_xml.get("biosample_accessions"),
                    run_texts=sra_xml.get("run_texts"),
                    include_bioproject=set_n == 1,
                )
                write_sra_submission_xml(tree, xml_output)
                print(f"✅ SRA submission XML file created: {xml_output}")

    @classmethod
    def _chunk_sra_by_sample_name(
        cls, sra_files_df, max_bytes: int = SRA_CHUNK_MAX_BYTES
    ) -> list[pd.DataFrame]:
        """Pack SRA_FILE rows by sample_name into chunks totaling ≤ max_bytes."""
        if sra_files_df is None or sra_files_df.empty:
            return [pd.DataFrame() if sra_files_df is None else sra_files_df.copy()]

        df = sra_files_df.copy()
        if "sample_name" not in df.columns:
            print("Warning: SRA_FILE has no sample_name; writing as a single chunk")
            return [df]

        if "file_size" not in df.columns:
            df["file_size"] = 0
        df["file_size"] = df["file_size"].map(cls._coerce_file_size)

        order = list(dict.fromkeys(df["sample_name"].tolist()))
        groups = []
        for name in order:
            part = df.loc[df["sample_name"] == name]
            groups.append((name, part, int(part["file_size"].sum())))

        chunks: list[pd.DataFrame] = []
        current_parts: list[pd.DataFrame] = []
        current_size = 0
        for name, part, size in groups:
            if current_parts and current_size + size > max_bytes:
                chunks.append(pd.concat(current_parts, ignore_index=True))
                current_parts = []
                current_size = 0
            if not current_parts and size > max_bytes:
                print(
                    f"Warning: sample_name {name!r} totals {size} bytes "
                    f"(> {max_bytes}); writing alone in its own SRA set"
                )
                chunks.append(part.reset_index(drop=True))
                continue
            current_parts.append(part)
            current_size += size
        if current_parts:
            chunks.append(pd.concat(current_parts, ignore_index=True))
        return chunks or [df.iloc[0:0].copy()]

    def create_sra_files_dataframe(
        self, main_df, sequence_file_set_df=None, library_ids=None
    ) -> pd.DataFrame:
        """
        Build the SRA file dataframe from main_df: one row per CRO group × library.

        sample_name is the same CRO_group_identifier as SRA_BIOSAMPLE. Unlike that
        sheet, every library in the group gets its own row, including non-GEX.
        Duplicate MAIN rows (same library on more than one raw matrix file)
        collapse to one. CRISPR libraries expand to one row per SequenceFileSet
        when sequence_file_set_df is provided; non-CRISPR keep MAIN filenames.

        library_ids is the _library_ids Series for this same main_df, shared with
        SRA_BIOSAMPLE so the two sheets do not each rebuild it; left unset it is
        built here.
        """
        group_cols = [
            col
            for col in (
                "droplet_based_libraries_CRO_group_identifier",
                "plate_based_libraries_CRO_group_identifier",
            )
            if col in main_df.columns
        ]
        if not group_cols:
            print(
                "Warning: MAIN has no library CRO group identifier column; SRA_FILE will be empty"
            )
            return pd.DataFrame()

        if main_df.empty:
            return pd.DataFrame()

        title_source_cols = []
        seen = set()
        for col in (
            "raw_file_samples",
            "raw_file_sample_uuids",
            "genetic_modifications_strategy",
            EXPERIMENTAL_CONDITION_SUMMARY_COL,
        ):
            if col in main_df.columns and col not in seen:
                seen.add(col)
                title_source_cols.append(col)

        if "sequence_files_sra_file_names" in main_df.columns:
            filename_source = "sequence_files_sra_file_names"
            filename_basename = False
        elif "sequence_files_s3_uri" in main_df.columns:
            filename_source = "sequence_files_s3_uri"
            filename_basename = True
        else:
            filename_source = None
            filename_basename = False

        columns_to_keep = [k for k in PROP_MAP_SRA_FILE if k in main_df.columns]
        for col in title_source_cols:
            if col not in columns_to_keep:
                columns_to_keep.append(col)
        if filename_source and filename_source not in columns_to_keep:
            columns_to_keep.append(filename_source)
        sra_df = main_df[columns_to_keep].copy()
        sra_df.rename(columns=PROP_MAP_SRA_FILE, inplace=True)
        if "raw_file_samples" in sra_df.columns:
            sra_df.rename(columns={"raw_file_samples": "samples"}, inplace=True)
        sra_df = collapse_duplicate_columns(sra_df)

        if library_ids is None:
            library_ids = self._library_ids(main_df)
        sra_df["library_ID"] = library_ids
        self._warn_duplicate_library_ids(main_df, sra_df["library_ID"])
        library_atid = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_@id" for kind in ("droplet", "plate")]
        )
        library_uuid = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_uuid" for kind in ("droplet", "plate")]
        )

        feature_types = self._coalesce_columns(
            main_df,
            [f"{kind}_based_libraries_feature_types" for kind in ("droplet", "plate")],
        )
        if feature_types is None:
            sra_df["library_strategy"] = None
            sra_df["library_source"] = None
            sra_df["library_selection"] = None
            sra_df["_feature_types"] = None
        else:
            sra_df["library_strategy"] = feature_types.map(self._map_sra_library_strategy)
            sra_df["library_source"] = feature_types.map(self._map_sra_library_source)
            sra_df["library_selection"] = feature_types.map(self._map_sra_library_selection)
            sra_df["_feature_types"] = feature_types

        run_cardinality = main_df.get("sequence_file_sets_run_cardinality")
        if run_cardinality is None:
            sra_df["library_layout"] = None
        else:
            sra_df["library_layout"] = run_cardinality.map(self._map_sra_library_layout)

        sequencing_platform = main_df.get("sequence_file_sets_sequencing_platform")
        if sequencing_platform is None:
            sra_df["platform"] = None
        else:
            sra_df["platform"] = sequencing_platform.map(self._map_sra_platform)
        if "instrument_model" not in sra_df.columns:
            sra_df["instrument_model"] = None
        # Mapped before the collapse, like platform, so libraries spanning several
        # values (list or '; '-joined cells) are rewritten per value too
        sra_df["instrument_model"] = sra_df["instrument_model"].map(self._map_sra_instrument_model)
        if "filetype" not in sra_df.columns:
            sra_df["filetype"] = None

        barcode_map = None
        for samples_col in ("droplet_based_libraries_samples", "plate_based_libraries_samples"):
            if samples_col not in main_df.columns:
                continue
            mapped = main_df[samples_col].map(self._sample_probe_barcode_map)
            barcode_map = mapped if barcode_map is None else barcode_map.fillna(mapped)
        if barcode_map is not None and barcode_map.map(lambda v: not is_empty(v)).any():
            barcode_column = (
                "sample_name: hash_index"
                if self._frame_has_plate_library(main_df)
                else "sample_name: sample_probe_barcode"
            )
            sra_df[barcode_column] = barcode_map

        # library_ID comes last: a group's libraries share one when their feature
        # types have no suffix, so it is only a guess at which library a row is
        dedup_key = None
        for key in (library_atid, library_uuid, sra_df["library_ID"]):
            if key is not None:
                dedup_key = key if dedup_key is None else dedup_key.fillna(key)
        sra_df["_dedup"] = dedup_key

        unnamed = int(sra_df["sample_name"].isna().sum())
        if unnamed:
            print(
                f"Warning: dropping {unnamed} of {len(sra_df)} MAIN row(s) with no library "
                "CRO group identifier from SRA_FILE"
            )
            sra_df = sra_df[sra_df["sample_name"].notna()]

        if sra_df.empty:
            return sra_df.drop(columns=["_dedup"], errors="ignore").reset_index(drop=True)

        if "_dedup" in sra_df.columns:
            sra_df["_dedup"] = sra_df["_dedup"].fillna(sra_df["sample_name"])
            sra_df = collapse_dataframe(sra_df, group_col="_dedup", sort=False)
            sra_df = sra_df.rename(columns={"_dedup": "_library_atid"})
        else:
            sra_df = collapse_dataframe(sra_df, group_col="sample_name", sort=False)

        col = "genetic_modifications_strategy"
        if col in sra_df.columns:
            sra_df[col] = sra_df[col].map(self._map_geo_genetic_strategy)

        sra_df = self._add_geo_title(
            sra_df,
            title_col="title",
            name_col="sample_name",
            strategy_col="library_strategy",
        )

        sra_df["design_description"] = ""
        if "_feature_types" in sra_df.columns:
            sra_df["_is_crispr"] = sra_df["_feature_types"].map(self._sra_feature_has_crispr)
            if bool(sra_df["_is_crispr"].any()):
                sra_df["options"] = sra_df["_is_crispr"].map(
                    lambda is_crispr: "--ignoreNames" if is_crispr else ""
                )
        else:
            sra_df["_is_crispr"] = False

        drop_cols = [
            c
            for c in (
                "samples",
                "raw_file_sample_uuids",
                "_feature_types",
            )
            if c in sra_df.columns
        ]
        if drop_cols:
            sra_df = sra_df.drop(columns=drop_cols)

        ordered = [
            c
            for c in (
                "sample_name",
                "library_ID",
                "library_strategy",
                "library_source",
                "library_selection",
                "library_layout",
                "platform",
                "instrument_model",
                "filetype",
                "title",
                "design_description",
                "options",
                "sample_name: sample_probe_barcode",
                "sample_name: hash_index",
                "donor_ids",
                "donor_dev_stage",
                "tissue",
                "genetic_modifications_strategy",
                "_library_atid",
                "_is_crispr",
            )
            if c in sra_df.columns
        ]
        if filename_source and filename_source in sra_df.columns:
            ordered.append(filename_source)
        sra_df = sra_df[ordered]
        # Unsuffixed library_ID, kept through the CRISPR per-SequenceFileSet split
        # so the SRA XML can put a library's sets back into one run
        sra_df[SRA_LIBRARY_KEY_COL] = sra_df["library_ID"]
        sra_df = self._apply_sra_filenames(
            sra_df,
            sequence_file_set_df=sequence_file_set_df,
            filename_source=filename_source,
            filename_basename=filename_basename,
        )
        sort_cols = [c for c in ("sample_name", "sequence_file_set_@id") if c in sra_df.columns]
        if sort_cols:
            sra_df = sra_df.sort_values(sort_cols, kind="mergesort")
        helper_cols = [
            c
            for c in (
                "_library_atid",
                "_is_crispr",
                "library_@id",
                "sequence_file_set_@id",
                "sequence_file_set_uuid",
            )
            if c in sra_df.columns
        ]
        if helper_cols:
            sra_df = sra_df.drop(columns=helper_cols)
        if "file_size" in sra_df.columns:
            sra_df["file_size"] = sra_df["file_size"].map(self._coerce_file_size)
        else:
            sra_df["file_size"] = 0
        if "_sequence_file_set_uuids" in sra_df.columns:
            uuids = sra_df.pop("_sequence_file_set_uuids")
            sra_df["_sequence_file_set_uuids"] = uuids.map(
                lambda v: v if isinstance(v, list) else []
            )
        else:
            sra_df["_sequence_file_set_uuids"] = [[] for _ in range(len(sra_df))]
        sra_df[SRA_LIBRARY_KEY_COL] = sra_df.pop(SRA_LIBRARY_KEY_COL)
        return sra_df.reset_index(drop=True)

    @staticmethod
    def _map_sra_feature_type(ft, mapping):
        """Map the first listed feature type through mapping, or None if unmapped."""
        for item in to_items(ft):
            mapped = mapping.get(item)
            if mapped:
                return mapped
        return None

    @classmethod
    def _map_sra_library_strategy(cls, ft):
        """Map library feature_types to an SRA library_strategy, or None if unmapped."""
        return cls._map_sra_feature_type(ft, SRA_FILE_LIBRARY_STRATEGY_MAP)

    @classmethod
    def _map_sra_library_source(cls, ft):
        """Map library feature_types to an SRA library_source, or None if unmapped."""
        return cls._map_sra_feature_type(ft, SRA_FILE_LIBRARY_SOURCE_MAP)

    @classmethod
    def _map_sra_library_selection(cls, ft):
        """Map library feature_types to an SRA library_selection, or None if unmapped."""
        return cls._map_sra_feature_type(ft, SRA_FILE_LIBRARY_SELECTION_MAP)

    @staticmethod
    def _sra_feature_has_crispr(ft) -> bool:
        """True when feature_types include CRISPR Guide Capture."""
        return any("CRISPR Guide Capture" in str(item) for item in to_items(ft))

    @staticmethod
    def _library_id_from_group(group, feature_types, multiplexing_methods=None):
        """
        A library's SRA id: its CRO group identifier plus one suffix per feature type.

        Suffixes follow SRA_LIBRARY_ID_SUFFIX_MAP order rather than the API's list
        order, so a library always gets the same id. Multiplexing Capture takes its
        suffix from multiplexing_methods and goes last. Anything unmapped is left
        out with a warning; with no suffix at all the plain group id is returned.
        """
        if is_empty(group):
            return None

        types = set(to_items(feature_types))
        suffixes = [
            suffix for feature, suffix in SRA_LIBRARY_ID_SUFFIX_MAP.items() if feature in types
        ]

        unmapped = types - set(SRA_LIBRARY_ID_SUFFIX_MAP) - {"Multiplexing Capture"}
        if unmapped:
            print(
                f"====WARNING==== library {group} has feature type(s) {sorted(unmapped)} "
                "with no library ID suffix"
            )

        if "Multiplexing Capture" in types:
            declared = to_items(multiplexing_methods)
            methods = [
                suffix
                for method, suffix in SRA_LIBRARY_ID_MULTIPLEXING_SUFFIX_MAP.items()
                if method in declared
            ]
            if len(methods) == 1:
                suffixes.extend(methods)
            else:
                print(
                    f"====WARNING==== Multiplexing Capture library {group} needs exactly one of "
                    f"{sorted(SRA_LIBRARY_ID_MULTIPLEXING_SUFFIX_MAP)} in multiplexing_methods; "
                    f"found {declared}. Its library ID has no multiplexing suffix"
                )

        return "_".join([str(group), *suffixes])

    @classmethod
    def _map_sra_library_layout(cls, val):
        """Map sequence file set run_cardinality to an SRA library_layout, or None."""
        if is_empty(val):
            return None
        mapped = []
        for item in to_items(val):
            for part in str(item).split(";"):
                part = part.strip()
                if not part:
                    continue
                mapped.append(SRA_FILE_LIBRARY_LAYOUT_MAP.get(part))
        if not mapped:
            return None
        unique = {item for item in mapped if item is not None}
        if None not in mapped and unique in ({"paired"}, {"single"}):
            return next(iter(unique))
        print(
            f"Warning: SRA_FILE cannot map run_cardinality {val!r} to a single "
            "library_layout (paired or single)"
        )
        return None

    @classmethod
    def _map_sra_instrument_model(cls, val):
        """Rewrite instrument models through SRA_FILE_INSTRUMENT_MODEL_MAP.

        Takes a string, a '; '-joined string, or a list, and returns the same
        shape with each value mapped. Anything else (None, NaN) is unchanged.
        """
        if isinstance(val, (list, tuple)):
            return [cls._map_sra_instrument_model(item) for item in val]
        if isinstance(val, str):
            return "; ".join(
                SRA_FILE_INSTRUMENT_MODEL_MAP.get(part, part) for part in val.split("; ")
            )
        return val

    @staticmethod
    def _map_sra_platform(val):
        """Map sequencing_platform to an SRA platform by vendor prefix, or None."""
        for item in to_items(val):
            if is_empty(item):
                continue
            text = str(item)
            for prefix, platform in SRA_FILE_PLATFORM_PREFIXES:
                if text.startswith(prefix):
                    return platform
        return None

    @classmethod
    def _sra_filename_parts(cls, val, *, basename: bool) -> list[str]:
        """Split a joined or collapsed filename cell into unique names."""
        names = []
        for item in to_items(val):
            for part in str(item).split("; "):
                part = part.strip()
                if not part:
                    continue
                names.append(PurePosixPath(part).name if basename else part)
        return list(dict.fromkeys(names))

    @classmethod
    def _add_sra_filenames(cls, sra_df, source_col, *, basename: bool) -> pd.DataFrame:
        """Replace source_col with filename, filename2, filename3, … on the right."""
        if source_col not in sra_df.columns:
            return sra_df
        names = sra_df[source_col].map(lambda val: cls._sra_filename_parts(val, basename=basename))
        sra_df = sra_df.drop(columns=[source_col])
        max_n = int(names.map(len).max()) if len(names) else 0
        if max_n == 0:
            return sra_df
        for i in range(max_n):
            col = "filename" if i == 0 else f"filename{i + 1}"
            sra_df[col] = names.map(lambda xs, i=i: xs[i] if i < len(xs) else pd.NA)
        return sra_df

    @classmethod
    def _apply_sra_filenames(
        cls,
        sra_df,
        *,
        sequence_file_set_df,
        filename_source,
        filename_basename: bool,
    ) -> pd.DataFrame:
        """
        Attach filenames, file_size and _sequence_file_set_uuids for SRA rows.

        Non-CRISPR: MAIN filenames; file_size is the sum of matching SequenceFileSet
        totals (same SequenceFile object sums as CRISPR), one row per library.
        CRISPR: expand to one row per SequenceFileSet when matches exist; keep one
        row with no filenames when none do.
        """
        if sra_df.empty:
            return sra_df

        is_crispr = (
            sra_df["_is_crispr"].fillna(False).astype(bool)
            if "_is_crispr" in sra_df.columns
            else pd.Series(False, index=sra_df.index)
        )
        non_crispr = sra_df.loc[~is_crispr].copy()
        crispr = sra_df.loc[is_crispr].copy()

        if not non_crispr.empty:
            if filename_source and filename_source in non_crispr.columns:
                non_crispr = cls._add_sra_filenames(
                    non_crispr, filename_source, basename=filename_basename
                )
            non_crispr["file_size"] = cls._sra_file_size_from_sequence_file_sets(
                non_crispr, sequence_file_set_df
            )
            non_crispr["_sequence_file_set_uuids"] = cls._sequence_file_set_uuids_by_library(
                non_crispr, sequence_file_set_df
            )

        if not crispr.empty:
            if filename_source and filename_source in crispr.columns:
                crispr = crispr.drop(columns=[filename_source])
            if (
                sequence_file_set_df is not None
                and not sequence_file_set_df.empty
                and "_library_atid" in crispr.columns
                and "library_@id" in sequence_file_set_df.columns
            ):
                crispr = crispr.merge(
                    sequence_file_set_df,
                    left_on="_library_atid",
                    right_on="library_@id",
                    how="left",
                )
                crispr = cls._suffix_crispr_library_ids(crispr)
            if "file_size" not in crispr.columns:
                crispr["file_size"] = 0
            else:
                crispr["file_size"] = crispr["file_size"].map(cls._coerce_file_size)
            if "sequence_file_set_uuid" in crispr.columns:
                crispr["_sequence_file_set_uuids"] = crispr["sequence_file_set_uuid"].map(
                    lambda v: [] if is_empty(v) else [v]
                )
                crispr = crispr.drop(columns=["sequence_file_set_uuid"])
            else:
                crispr["_sequence_file_set_uuids"] = [[] for _ in range(len(crispr))]

        parts = [part for part in (non_crispr, crispr) if not part.empty]
        if not parts:
            return sra_df
        return pd.concat(parts, ignore_index=True, sort=False)

    @staticmethod
    def _suffix_crispr_library_ids(crispr: pd.DataFrame) -> pd.DataFrame:
        """Append .1, .2, … to library_ID when a CRISPR library has multiple SequenceFileSets.

        A library with only one matched SequenceFileSet keeps the unsuffixed library_ID.
        """
        if crispr.empty or "library_ID" not in crispr.columns:
            return crispr
        if "sequence_file_set_@id" not in crispr.columns:
            return crispr

        crispr = crispr.copy()
        group_col = "_library_atid" if "_library_atid" in crispr.columns else None
        sort_cols = [c for c in (group_col, "sequence_file_set_@id") if c]
        crispr = crispr.sort_values(sort_cols, kind="mergesort").reset_index(drop=True)

        matched = crispr["sequence_file_set_@id"].map(lambda v: not is_empty(v))
        if not matched.any():
            return crispr
        matched_rows = crispr.loc[matched]
        if group_col:
            group_sizes = matched_rows.groupby(group_col, sort=False)[group_col].transform("size")
            suffixes = matched_rows.groupby(group_col, sort=False).cumcount().add(1)
            multi = group_sizes.gt(1)
        else:
            suffixes = pd.Series(range(1, len(matched_rows) + 1), index=matched_rows.index)
            multi = pd.Series(len(matched_rows) > 1, index=matched_rows.index)
        suffix_idx = multi[multi].index
        if suffix_idx.empty:
            return crispr
        base = matched_rows.loc[suffix_idx, "library_ID"].map(
            lambda v: "" if is_empty(v) else str(v)
        )
        crispr.loc[suffix_idx, "library_ID"] = base + "." + suffixes.loc[suffix_idx].astype(str)
        return crispr

    # Anything not listed sorts alphabetically after these
    SEX_POOL_ORDER = ("male", "female")

    @classmethod
    def _format_pooled_sex(cls, sexes) -> str | None:
        """
        'male' for one sex, 'pooled male and female' across a mixed pool.

        Values outside the pair pool the same way: 'pooled male and unknown'.
        """
        unique = {str(sex).strip() for sex in sexes if not is_empty(sex)}
        if not unique:
            return None

        def sort_key(sex):
            if sex in cls.SEX_POOL_ORDER:
                return (0, cls.SEX_POOL_ORDER.index(sex), "")
            return (1, 0, sex)

        ordered = sorted(unique, key=sort_key)
        if len(ordered) == 1:
            return ordered[0]
        return "pooled " + ", ".join(ordered[:-1]) + " and " + ordered[-1]

    @staticmethod
    def _provider_titles(value) -> list[str]:
        """
        Provider titles from a 'sources' or 'lab' cell: a dict, or a list of them.

        A bare '@id' path yields nothing: 'sources' declares a multi-type linkTo,
        which extract.get_link_to() ignores, so the gatherer never resolves it to
        an object carrying a title.
        """
        titles = []
        for item in to_items(value):
            if isinstance(item, dict):
                title = item.get("title") or item.get("name")
                if title and str(title).strip():
                    titles.append(str(title).strip())
        return titles

    @staticmethod
    def _format_pooled_values(values, sep: str = ", ") -> str | None:
        """'pooled: a, b' across several values, or the bare value for a lone one."""
        entries = [value for value in values if value]
        if not entries:
            return None
        if len(entries) == 1:
            return entries[0]
        return "pooled: " + sep.join(entries)

    def _library_ids_by_group(self, main_df, gex_mask, library_ids=None):
        """
        Per-group 'library_id' cell: every library in the group, GEX ones first.

        The one builder taking the unfiltered frame, because the non-GEX
        libraries it reports are exactly the rows the GEX filter removes. Both
        halves of a group carry the same CRO identifier, so grouping still works
        on the wider frame. gex_mask is passed in rather than recomputed to keep
        one answer to what counts as GEX.

        Each library's id comes from _library_ids, passed in where the caller
        already has it. Sorted within each half, but GEX before the rest: plain
        sorting would lead with the CRISPR library, whose suffix happens to come
        first.
        """
        groups = self._coalesce_columns(
            main_df,
            [f"{kind}_based_libraries_CRO_group_identifier" for kind in ("droplet", "plate")],
        )
        if library_ids is None:
            library_ids = self._library_ids(main_df)
        if library_ids is None:
            return {}

        # {group: (gex library ids, everything else)}
        by_group: dict[str, tuple[set[str], set[str]]] = {}
        for group, library_id, is_gex in zip(groups, library_ids, gex_mask, strict=True):
            if not isinstance(group, str) or not library_id:
                continue
            gex, other = by_group.setdefault(group, (set(), set()))
            (gex if is_gex else other).add(library_id)

        return {
            group: ", ".join(sorted(gex) + sorted(other))
            for group, (gex, other) in by_group.items()
        }

    def _warn_duplicate_library_ids(self, main_df, library_ids):
        """
        Warn about each library_ID that more than one library @id ends up with.

        Takes the ids before _suffix_crispr_library_ids: its .1, .2 separate one
        library's SequenceFileSets, not different libraries.
        """

        def coalesce(field):
            values = self._coalesce_columns(
                main_df, [f"{kind}_based_libraries_{field}" for kind in ("droplet", "plate")]
            )
            return [None] * len(main_df) if values is None else list(values)

        cro_orders = (
            list(main_df["sequence_file_sets_CRO_order"])
            if "sequence_file_sets_CRO_order" in main_df.columns
            else [None] * len(main_df)
        )

        # {library_ID: {library @id: {"group", "feature_types", "cro_orders"}}}
        by_id: dict[str, dict[str, dict]] = {}
        for library_id, atid, group, feature_types, orders in zip(
            library_ids,
            coalesce("@id"),
            coalesce("CRO_group_identifier"),
            coalesce("feature_types"),
            cro_orders,
            strict=True,
        ):
            if is_empty(library_id) or is_empty(atid):
                continue
            library = by_id.setdefault(library_id, {}).setdefault(
                atid, {"group": group, "feature_types": set(), "cro_orders": set()}
            )
            library["feature_types"].update(str(ft) for ft in to_items(feature_types))
            library["cro_orders"].update(self._cro_order_parts(orders))

        for library_id in sorted(by_id):
            libraries = by_id[library_id]
            if len(libraries) < 2:
                continue
            group = next(iter(libraries.values()))["group"]
            feature_types = sorted(
                {ft for library in libraries.values() for ft in library["feature_types"]}
            )
            detail = f" ({', '.join(feature_types)})" if feature_types else ""
            self._print_shared_warning(
                f'library_ID "{library_id}" is shared by {len(libraries)} libraries '
                f"in group {group}{detail}",
                [(atid, library["cro_orders"]) for atid, library in libraries.items()],
            )

    def _library_ids(self, main_df):
        """
        Each MAIN row's library id from _library_id_from_group, or None with no group column.

        MAIN carries one row per (raw matrix file, library), so a library spanning
        several raw matrix files reaches this loop once per file. _library_id_from_group
        reads feature_types as a set and multiplexing_methods by membership, so rows
        agreeing on those three values cannot produce different ids: the first row of
        each distinct triple is computed and the rest reuse it. That keeps its two
        warnings to one per library rather than one per row. The cache is local to the
        call on purpose, so a later flatten in the same process warns again.
        """

        def coalesce(field):
            return self._coalesce_columns(
                main_df, [f"{kind}_based_libraries_{field}" for kind in ("droplet", "plate")]
            )

        groups = coalesce("CRO_group_identifier")
        if groups is None:
            return None
        empty = pd.Series(None, index=main_df.index, dtype=object)
        feature_types = coalesce("feature_types")
        methods = coalesce("multiplexing_methods")
        feature_types = empty if feature_types is None else feature_types
        methods = empty if methods is None else methods

        cache: dict[tuple, str | None] = {}
        library_ids = []
        for group, ft, mm in zip(groups, feature_types, methods, strict=True):
            key = (
                None if is_empty(group) else str(group),
                tuple(sorted(str(item) for item in to_items(ft))),
                tuple(sorted(str(item) for item in to_items(mm))),
            )
            if key not in cache:
                cache[key] = self._library_id_from_group(group, ft, mm)
            library_ids.append(cache[key])
        return pd.Series(library_ids, index=main_df.index, dtype=object)

    def _biomaterial_provider_by_library(self, main_df, library_key):
        """
        Build the 'biomaterial_provider' cell per library, keyed by CRO group.

        Falls back per row, not per column: a sample with no usable 'sources' uses
        its own 'lab' even where a sibling has one. Distinct titles join with '; '.
        Missing columns are still warned about, but do not drop the column: this
        one is required, so it fills with 'not provided' instead.
        """
        prefixes = SAMPLE_URL_PREFIXES
        sources = self._coalesce_columns(main_df, [f"{prefix}_sources" for prefix in prefixes])
        labs = self._coalesce_columns(main_df, [f"{prefix}_lab" for prefix in prefixes])
        if sources is None and labs is None:
            print(
                "Warning: MAIN has no sample sources or lab column; "
                "SRA_BIOSAMPLE reports biomaterial_provider as 'not provided'"
            )

        empty = pd.Series(None, index=main_df.index, dtype=object)
        sources = empty if sources is None else sources
        labs = empty if labs is None else labs

        titles_by_library: dict[str, set[str]] = {}
        for library, source, lab in zip(library_key, sources, labs, strict=True):
            if not isinstance(library, str):
                continue
            # Seeded for every group, so a group with nothing still gets a cell:
            # this column is required, and a blank one would be rejected
            found = titles_by_library.setdefault(library, set())
            titles = self._provider_titles(source) or self._provider_titles(lab)
            found.update(titles or ["not provided"])

        return {library: "; ".join(sorted(titles)) for library, titles in titles_by_library.items()}

    @staticmethod
    def _tissue_row_mask(df) -> pd.Series:
        """True where the row is a Tissue (ethnicity is tissue-only)."""
        col = "tissues_@id"
        if col not in df.columns:
            return pd.Series(False, index=df.index)
        return df[col].map(lambda v: not is_empty(v))

    @classmethod
    def _default_tissue_condition_summary(
        cls, df, col: str = EXPERIMENTAL_CONDITION_SUMMARY_COL
    ) -> pd.DataFrame:
        """
        Fill an empty ExperimentalCondition field with 'na' on Tissue rows.

        Only when some row has a value: a column that exists but is empty
        everywhere is dropped later, and must not be revived as all 'na'.

        create_dataframe calls this on the per-sample frame, before the rollup
        to one MAIN row per file drops empty values, so a pooled file reports
        'na' beside its other samples' summaries on every sheet. 'col' picks
        another column, such as SAMPLES' controlled term names.
        """
        if col not in df.columns:
            return df
        empty = df[col].map(is_empty)
        if empty.all():
            return df
        missing = empty & cls._tissue_row_mask(df)
        if not missing.any():
            return df
        df = df.copy()
        df.loc[missing, col] = "na"
        return df

    HUMAN_DONOR_ID_COL = "human_donors_@id"
    # Stands in for the donor of a tissue row that has no human donor id
    UNKNOWN_DONOR = "<unknown donor>"
    # MAIN column listing the human donors (by @id) that have no ethnicities
    DONORS_WITHOUT_ETHNICITIES_COL = "human_donors_without_ethnicities"
    # Cell value for a donor whose ethnicity is unknown, as on the other
    # GEO / SRA biosample cells
    ETHNICITY_GAP = "not provided"

    @staticmethod
    def _donor_ids(val) -> set[str]:
        """Distinct donor @ids in one MAIN cell: a '; '-joined string or a list."""
        return {
            part.strip() for item in to_items(val) for part in str(item).split("; ") if part.strip()
        }

    @classmethod
    def _format_ethnicity(cls, values, donor_count) -> str | None:
        """
        One cell for the ethnicities of a library's (or sample's) human donors.

        Several terms from exactly one donor are that donor's own, so they read
        'a; b'. With more than one donor, or an unknown count, the terms are the
        merged set across donors and keep the 'pooled: a, b' form.
        """
        entries = [value for value in values if value]
        if not entries:
            return None
        if donor_count == 1:
            return "; ".join(entries)
        return cls._format_pooled_values(entries)

    def _ethnicity_by_library(self, main_df, library_key, include) -> dict:
        """
        Per-library ethnicity cell from HumanDonor.ethnicities, tissue rows only.

        The donor count is the number of distinct human donors across the
        library's included rows, read from human_donors_@id. Without that column
        the count is unknown and the pooled form is used.
        """
        terms = self._sample_field_by_library(
            main_df,
            library_key,
            "ethnicities_term_name",
            prefixes=("human_donors",),
            optional=True,
            split_joined=True,
            formatter=list,
            include=include,
        )
        if not terms:
            return {}

        donors_by_library: dict[str, set[str]] = {}
        if self.HUMAN_DONOR_ID_COL in main_df.columns:
            for library, keep, cell in zip(
                library_key, include, main_df[self.HUMAN_DONOR_ID_COL], strict=True
            ):
                if keep and isinstance(library, str):
                    # A row with no human donor id is a subject whose donor is
                    # unknown, so it counts as another donor: it adds the
                    # 'not provided' gap to the cell, and the result must not
                    # read as one donor's own ethnicities.
                    donors_by_library.setdefault(library, set()).update(
                        self._donor_ids(cell) or {self.UNKNOWN_DONOR}
                    )

        # Donors with no ethnicities add nothing to the terms, so say so: a
        # known donor pooled with an unknown one must not read as one ethnicity
        unknown_by_library: dict[str, set[str]] = {}
        if self.DONORS_WITHOUT_ETHNICITIES_COL in main_df.columns:
            for library, keep, cell in zip(
                library_key, include, main_df[self.DONORS_WITHOUT_ETHNICITIES_COL], strict=True
            ):
                if keep and isinstance(library, str):
                    unknown_by_library.setdefault(library, set()).update(self._donor_ids(cell))

        cells = {}
        for library, values in terms.items():
            if unknown_by_library.get(library) and self.ETHNICITY_GAP not in values:
                values = [*values, self.ETHNICITY_GAP]
            donors = len(donors_by_library[library]) if library in donors_by_library else None
            cells[library] = self._format_ethnicity(values, donors)
        return cells

    def _add_samples_donor_ethnicity(self, sample_df) -> pd.DataFrame:
        """SRA-style pooled ethnicity for tissue rows only; drop source columns."""
        source = "human_donors_ethnicities_term_name"
        donor_col = self.HUMAN_DONOR_ID_COL
        unknown_col = self.DONORS_WITHOUT_ETHNICITIES_COL
        tissue = self._tissue_row_mask(sample_df)
        drop = [
            c for c in (source, donor_col, unknown_col, "tissues_@id") if c in sample_df.columns
        ]
        if source not in sample_df.columns:
            return sample_df.drop(columns=drop) if drop else sample_df

        if donor_col in sample_df.columns:
            donor_counts = [len(self._donor_ids(cell)) for cell in sample_df[donor_col]]
        else:
            donor_counts = [None] * len(sample_df)
        if unknown_col in sample_df.columns:
            has_unknown = [bool(self._donor_ids(cell)) for cell in sample_df[unknown_col]]
        else:
            has_unknown = [False] * len(sample_df)

        def _cell(val, donors, unknown):
            texts = sorted(self._field_texts((val,), None, True, None))
            if texts and unknown and self.ETHNICITY_GAP not in texts:
                texts.append(self.ETHNICITY_GAP)
            return self._format_ethnicity(texts, donors) if texts else None

        values = pd.Series(
            [
                _cell(val, donors, unknown)
                for val, donors, unknown in zip(
                    sample_df[source], donor_counts, has_unknown, strict=True
                )
            ],
            index=sample_df.index,
            dtype=object,
        ).where(tissue)
        sample_df = sample_df.drop(columns=drop)
        if not values.notna().any():
            return sample_df
        values = values.mask(tissue & values.isna(), self.ETHNICITY_GAP)
        sample_df["donor_ethnicity"] = values
        return sample_df

    def _sample_field_by_library(
        self,
        main_df,
        library_key,
        *fields,
        optional=False,
        prefixes=SAMPLE_URL_PREFIXES,
        gap="not provided",
        translate=None,
        split_joined=False,
        transform=None,
        formatter=None,
        include=None,
    ):
        """
        Per-library cell for a field on the sample or on something it links to.

        Every cell on this sheet is an unordered set of the distinct values its
        library's samples carry. A sample with no value contributes 'gap', unless
        gap is None. An array field contributes each of its items separately.

        'prefixes' narrows which MAIN column prefixes are read - the sample types
        for a field on the sample itself, or a linked object's prefix.
        'split_joined' splits items on '; ', which is how create_dataframe
        collapses a field when a sample references several of an object; only set
        it where that is the source, so a value legitimately containing '; ' is
        never torn apart.
        'transform' combines one row's fields into a single value, for a value
        that needs its units. 'translate' rewrites each value through a lookup.
        'formatter' renders the finished list, defaulting to a '; ' join.
        'optional' decides only whether the column exists: nothing anywhere means
        nothing is returned and the column drops.
        'include' is an optional row mask: False skips that row so it neither
        contributes a value nor the gap.
        """
        empty = pd.Series(None, index=main_df.index, dtype=object)
        sources = []
        for field in fields:
            found_column = self._coalesce_columns(
                main_df, [f"{prefix}_{field}" for prefix in prefixes]
            )
            sources.append(empty if found_column is None else found_column)

        include_flags = (
            [True] * len(main_df) if include is None else [bool(flag) for flag in include]
        )
        found: dict[str, set[str]] = {}
        missing: set[str] = set()
        for library, keep, *row in zip(library_key, include_flags, *sources, strict=True):
            if not keep or not isinstance(library, str):
                continue
            found.setdefault(library, set())
            texts = self._field_texts(row, transform, split_joined, translate)
            if texts:
                found[library].update(texts)
            else:
                missing.add(library)

        if optional and not any(found.values()):
            return {}

        render = formatter or "; ".join
        cells = {}
        for library, present in found.items():
            values = sorted(present)
            if gap is not None and (library in missing or not values):
                values.append(gap)
            cells[library] = render(values)
        return cells

    @staticmethod
    def _field_texts(row, transform, split_joined, translate) -> list[str]:
        """One row's fields as zero or more cell values."""
        if transform:
            # to_items so a transform may return one value or several: a cell
            # describing two subjects yields an age each, not just the first
            return [str(text).strip() for text in to_items(transform(*row)) if not is_empty(text)]

        # numeric_text before the split, or str() stamps a float's '.0' on first
        texts = [numeric_text(item) for item in to_items(row[0])]
        if split_joined:
            texts = [part for text in texts for part in text.split("; ")]
        if translate:
            texts = [translate.get(text, text) for text in texts]
        return [text for text in texts if text]

    SAMPLE_TYPES = ("tissues", "cell_lines", "organoids", "primary_cell_cultures")
    # Sample types with no tissue of origin to report
    TISSUELESS_SAMPLE_TYPES = ("cell_lines", "primary_cell_cultures")

    def _tissue_by_library(self, main_df, library_key):
        """
        Per-library 'tissue' cell, keyed by CRO group.

        A cell line or primary cell culture has no tissue, so it reports
        'not applicable'. A tissue or organoid reports its sample_terms, which is
        an array - each term becomes its own entry. A sample with no term at all
        contributes 'not provided', a different thing from 'not applicable': the
        schema should not allow it, but this column is required and cannot be
        left blank. A MAIN with no sample_terms column at all fills the same way,
        rather than dropping a required column.

        Both markers are INSDC missing-value terms, which is what BioSample
        validates a required attribute against.
        """
        tissueless = [
            main_df[f"{prefix}_@id"]
            for prefix in self.TISSUELESS_SAMPLE_TYPES
            if f"{prefix}_@id" in main_df.columns
        ]
        terms = self._coalesce_columns(
            main_df,
            [
                f"{prefix}_sample_terms_term_name"
                for prefix in SAMPLE_URL_PREFIXES
                if prefix not in self.TISSUELESS_SAMPLE_TYPES
            ],
        )
        empty = pd.Series(None, index=main_df.index, dtype=object)
        terms = empty if terms is None else terms
        # True where the row's sample is one of the tissueless types
        is_tissueless = [
            any(not is_empty(column.iloc[row]) for column in tissueless)
            for row in range(len(main_df))
        ]

        by_library: dict[str, set[str]] = {}
        for library, term, tissueless_row in zip(library_key, terms, is_tissueless, strict=True):
            if not isinstance(library, str):
                continue
            found = by_library.setdefault(library, set())
            if tissueless_row:
                found.add("not applicable")
                continue
            found.update([str(item).strip() for item in to_items(term)] or ["not provided"])

        return {library: "; ".join(sorted(values)) for library, values in by_library.items()}

    @staticmethod
    def _coalesce_columns(main_df, columns):
        """First non-null value across columns, or None when none of them exist."""
        out = None
        for col in columns:
            if col not in main_df.columns:
                continue
            out = main_df[col] if out is None else out.fillna(main_df[col])
        return out

    def create_guide_metadata_dataframe(self, file_info):
        """
        Build a guide-metadata DataFrame from one guide RNA TabularFile.

        file_info is the TabularFile object (or embed) for a single BIOHUB set.
        None returns None. Control rows have intended_features_* cleared.
        """
        if not file_info:
            return None

        guide_df = DB2lattice.read_tabular_file(file_info, self.connection)
        present = [col for col in GUIDE_METADATA_COLUMN_MAP if col in guide_df.columns]
        if not present:
            print("Warning: guide RNA file has none of the expected GUIDE_METADATA columns")
            return None
        result = guide_df[present].rename(columns=GUIDE_METADATA_COLUMN_MAP).copy()
        result = self._normalize_and_validate_guide_roles(result)
        return self._blank_control_guide_intended_features(result)

    @staticmethod
    def _normalize_and_validate_guide_roles(guide_df):
        """Normalize Control aliases; warn on roles outside the allowed set."""
        if "role" not in guide_df.columns:
            return guide_df

        alias_mask = guide_df["role"].isin(GUIDE_CONTROL_ROLE_ALIASES)
        if alias_mask.any():
            guide_df.loc[alias_mask, "role"] = GUIDE_CONTROL_ROLE

        unexpected = []
        for idx, value in guide_df["role"].items():
            if value in GUIDE_ALLOWED_ROLES:
                continue
            guide_id = guide_df.at[idx, "id"] if "id" in guide_df.columns else idx
            unexpected.append(f"id={guide_id} role={value!r}")
        if unexpected:
            allowed = ", ".join(sorted(GUIDE_ALLOWED_ROLES))
            examples = "; ".join(unexpected[:5])
            more = f" (+{len(unexpected) - 5} more)" if len(unexpected) > 5 else ""
            print(
                f"====WARNING==== {len(unexpected)} guide row(s) have unexpected role; "
                f"expected one of [{allowed}]. Examples: {examples}{more}"
            )
        return guide_df

    @staticmethod
    def _blank_control_guide_intended_features(guide_df):
        """Clear intended_features_* on Control rows; warn on unexpected values."""
        if "role" not in guide_df.columns:
            return guide_df

        control_mask = guide_df["role"] == GUIDE_CONTROL_ROLE
        if not control_mask.any():
            return guide_df

        def _is_allowed_empty(value):
            if is_empty(value):
                return True
            text = value.strip() if isinstance(value, str) else str(value).strip()
            return text == "" or text in GUIDE_NA_PLACEHOLDERS

        for col in GUIDE_INTENDED_FEATURE_COLS:
            if col not in guide_df.columns:
                continue
            unexpected = []
            for idx in guide_df.index[control_mask]:
                value = guide_df.at[idx, col]
                if _is_allowed_empty(value):
                    continue
                guide_id = guide_df.at[idx, "id"] if "id" in guide_df.columns else idx
                unexpected.append(f"id={guide_id} {col}={value!r}")
            if unexpected:
                examples = "; ".join(unexpected[:5])
                more = f" (+{len(unexpected) - 5} more)" if len(unexpected) > 5 else ""
                print(
                    f"====WARNING==== {len(unexpected)} Control guide(s) had non-empty {col}; "
                    f"clearing. Examples: {examples}{more}"
                )
            # mask() rebuilds the series so float64 all-NaN columns (read_csv)
            # accept "" without an incompatible-dtype FutureWarning / future raise.
            guide_df[col] = guide_df[col].mask(control_mask, "")
        return guide_df

    def _write_biohub_outputs(
        self,
        biohub_dir,
        geo_dir,
        main_df,
        biohub_samples,
        complete_data,
        *,
        biohub_versions: dict[tuple[str, int], int] | None = None,
        biohub_version: str | None = None,
    ):
        """Write BIOHUB samples/guide templates, split by GeneticModification set.

        Each file's v# is resolved independently per type and set from
        ``biohub_versions`` (see ``next_biohub_version``), unless
        ``biohub_version`` is given, which is then used for every file.
        Guide frames are also copied to GEO as ``{alias}_guide_metadata.csv``.
        """

        def template_version(kind, set_number):
            if biohub_version is not None:
                return biohub_version
            return next_biohub_version(biohub_versions, kind, set_number)

        source = self.biohub_source_dataframe(main_df, biohub_samples)
        sets = self._biohub_guide_sets(complete_data)

        if not sets:
            biohub_df = self.create_biohub_dataframe(source)
            samples_version = template_version("samples", 1)
            biohub_output = biohub_dir / f"samples_template_set1_{samples_version}.csv"
            print(f"Saving biohub DataFrame to {biohub_output}...")
            biohub_df.to_csv(biohub_output, index=False)
            print(f"✅ Biohub CSV file created: {biohub_output}")
            return

        assigned_index = set()
        set_subsets = []
        for biohub_set in sets:
            library_ids = biohub_set["library_ids"]
            if source.empty:
                subset = source
            else:
                mask = source.apply(
                    lambda row, libs=library_ids: bool(self._row_library_ids(row) & libs),
                    axis=1,
                )
                subset = source.loc[mask]
                assigned_index.update(subset.index.tolist())
            set_subsets.append((biohub_set, subset))

        if not source.empty:
            unassigned = len(source.index.difference(assigned_index))
            if unassigned:
                message = (
                    f"{unassigned} BIOHUB source row(s) have no matching GeneticModification set"
                )
                print(f"Warning: {message}")
                raise ValueError(message)

        for biohub_set, subset in set_subsets:
            set_n = biohub_set["set_number"]
            biohub_df = self.create_biohub_dataframe(subset)
            samples_version = template_version("samples", set_n)
            samples_output = biohub_dir / f"samples_template_set{set_n}_{samples_version}.csv"
            print(f"Saving biohub DataFrame to {samples_output}...")
            biohub_df.to_csv(samples_output, index=False)
            print(f"✅ Biohub CSV file created: {samples_output}")

            file_info = biohub_set["file_info"]
            if not file_info:
                continue
            guide_df = self.create_guide_metadata_dataframe(file_info)
            if guide_df is None or guide_df.empty:
                continue
            guide_version = template_version("guide", set_n)
            guide_output = biohub_dir / f"guide_template_set{set_n}_{guide_version}.csv"
            print(f"Saving guide metadata DataFrame to {guide_output}...")
            guide_df.to_csv(guide_output, index=False)
            print(f"✅ Guide metadata CSV file created: {guide_output}")
            print(f"   Rows: {len(guide_df)}")
            print(f"   Columns: {len(guide_df.columns)}")

            alias = biohub_set["alias"]
            geo_guide_output = geo_dir / f"{alias}_guide_metadata.csv"
            print(f"Saving GEO guide metadata DataFrame to {geo_guide_output}...")
            guide_df.to_csv(geo_guide_output, index=False)
            print(f"✅ GEO guide metadata CSV file created: {geo_guide_output}")

    def _biohub_guide_sets(self, complete_data):
        """
        One BIOHUB set per GeneticModification (sorted by @id).

        Each set expects exactly one guide TabularFile. Divergence (0 or >1 files
        on a GM, or a TabularFile claimed by two GMs) is warned and that set's
        guide file is skipped; samples are still written for the set.
        """
        resolved = complete_data.get("resolved_objects") or {}
        genetic_modifications = resolved.get("GeneticModification") or {}
        if not genetic_modifications:
            return []

        gathered = resolved.get("TabularFile") or {}
        gm_to_libraries = {gm_id: set() for gm_id in genetic_modifications}
        for lib_data in (complete_data.get("libraries") or {}).values():
            library = lib_data.get("library") or {}
            lib_atid = library.get("@id")
            if not lib_atid:
                continue
            for gm in lib_data.get("genetic_modifications") or []:
                gm_id = gm.get("@id") if isinstance(gm, dict) else None
                if gm_id in gm_to_libraries:
                    gm_to_libraries[gm_id].add(lib_atid)

        library_to_gms = {}
        for gm_id, libs in gm_to_libraries.items():
            for lib_atid in libs:
                library_to_gms.setdefault(lib_atid, set()).add(gm_id)
        for lib_atid, gm_ids in sorted(library_to_gms.items()):
            if len(gm_ids) > 1:
                raise ValueError(
                    f"Library {lib_atid} is linked to multiple GeneticModifications: "
                    f"{sorted(gm_ids)}; expected one GM per library"
                )

        claimed_files = {}
        sets = []
        for set_number, gm_id in enumerate(sorted(genetic_modifications), start=1):
            gm = genetic_modifications[gm_id]
            file_entries = []
            for file_info in normalize_guide_rna_file_refs(gm.get("guide_rna_files")):
                key = file_info.get("@id") or file_info.get("s3_uri")
                if not key:
                    continue
                resolved_file = gathered.get(file_info.get("@id"), file_info)
                file_entries.append((key, resolved_file))

            file_info = None
            if not file_entries:
                print(
                    f"Warning: GeneticModification {gm_id} has no guide_rna_files; "
                    f"skipping guide_template for set{set_number}"
                )
            elif len(file_entries) > 1:
                labels = [key for key, _ in file_entries]
                print(
                    f"Warning: GeneticModification {gm_id} has {len(file_entries)} "
                    f"guide_rna_files; expected one. Skipping guide_template for "
                    f"set{set_number}. Files: {labels}"
                )
            else:
                key, resolved_file = file_entries[0]
                prior_gm = claimed_files.get(key)
                if prior_gm is not None:
                    print(
                        f"Warning: guide TabularFile {key} is shared by "
                        f"{prior_gm} and {gm_id}; skipping guide_template for "
                        f"set{set_number}"
                    )
                else:
                    claimed_files[key] = gm_id
                    file_info = resolved_file

            sets.append(
                {
                    "set_number": set_number,
                    "gm_id": gm_id,
                    "file_info": file_info,
                    "library_ids": gm_to_libraries[gm_id],
                    "alias": self._genetic_modification_alias_label(gm.get("aliases"), gm_id=gm_id),
                }
            )
        return sets

    @classmethod
    def _genetic_modification_alias_label(cls, aliases, *, gm_id=None) -> str:
        """Require exactly one GM alias; strip lab prefix and sanitize for GEO/filenames."""
        parts = []
        for item in to_items(aliases):
            if is_empty(item):
                continue
            for part in str(item).split(";"):
                part = part.strip()
                if part:
                    parts.append(part)
        # Preserve order while dropping duplicates
        unique = list(dict.fromkeys(parts))
        if len(unique) != 1:
            gm_label = gm_id if gm_id is not None else "GeneticModification"
            raise ValueError(f"{gm_label} must have exactly one alias; found {unique!r}")
        label = unique[0]
        if ":" in label:
            label = label.split(":", 1)[1]
        return re.sub(r"[^A-Za-z0-9._-]", "_", label)

    @classmethod
    def _validate_genetic_modification_aliases(cls, complete_data) -> None:
        """Raise if any GeneticModification lacks exactly one alias."""
        resolved = (complete_data or {}).get("resolved_objects") or {}
        genetic_modifications = resolved.get("GeneticModification") or {}
        for gm_id, gm in genetic_modifications.items():
            aliases = gm.get("aliases") if isinstance(gm, dict) else None
            cls._genetic_modification_alias_label(aliases, gm_id=gm_id)

    @classmethod
    def _row_library_ids(cls, row):
        """Library @ids on a biohub-source row (droplet and/or plate)."""
        ids = set()
        for col in BIOHUB_LIBRARY_ID_COLS:
            if col not in row.index:
                continue
            val = row[col]
            if is_empty(val):
                continue
            for item in to_items(val):
                for part in str(item).split("; "):
                    part = part.strip()
                    if part:
                        ids.add(part)
        return ids

    @staticmethod
    def _frame_has_plate_library(df) -> bool:
        """True when any plate library column on this frame has a value."""
        for column in df.columns:
            if not str(column).startswith("plate_based_libraries_"):
                continue
            if df[column].map(lambda value: not is_empty(value)).any():
                return True
        return False

    def biohub_source_dataframe(self, main_df, sample_df):
        """
        Rows create_biohub_dataframe should read.

        Files with raw_matrix_files_is_multiplexed true contribute the per-sample
        frame (one row per sample, sample_name from that sample's own sample_name).
        Every other file contributes its main_df rows, where sample_name still
        comes from raw_file_samples. A flagged file with no sample rows stays
        on main_df.
        """
        if (
            sample_df is None
            or sample_df.empty
            or "raw_matrix_file_uuid" not in main_df.columns
            or "raw_matrix_file_uuid" not in sample_df.columns
            or "raw_matrix_files_is_multiplexed" not in main_df.columns
        ):
            return main_df

        multiplexed = set(
            main_df.loc[
                main_df["raw_matrix_files_is_multiplexed"].eq(True),
                "raw_matrix_file_uuid",
            ].dropna()
        )
        if not multiplexed:
            return main_df

        exploded = sample_df.loc[sample_df["raw_matrix_file_uuid"].isin(multiplexed)].copy()
        if exploded.empty:
            return main_df

        names = self._coalesce_columns(
            exploded, [f"{sample_type}_sample_name" for sample_type in self.SAMPLE_TYPES]
        )
        if names is not None:
            exploded["sample_name"] = names
        if "raw_file_samples" in exploded.columns:
            exploded = exploded.drop(columns=["raw_file_samples"])

        # Library and file-set fields are not on the per-sample frame. Collapse
        # to one value per file first so two libraries do not repeat each sample.
        # Author-metadata columns use the same selection as create_biohub_dataframe.
        # A column already on the sample rows is left there, so per-sample values
        # are not replaced by the rolled-up MAIN copy.
        extras = [
            column
            for column in PROP_MAP_BIOHUB
            if column != "raw_file_samples"
            and column in main_df.columns
            and column not in exploded.columns
        ]
        extras.extend(
            column
            for column in main_df.columns
            if re.search("_author_metadata_", column)
            and column not in exploded.columns
            and column not in extras
        )
        # Library @ids: plate recognition after per-sample rows replace main, and
        # BIOHUB set splitting. create_biohub_dataframe does not write these.
        for lib_id_col in BIOHUB_LIBRARY_ID_COLS:
            if (
                lib_id_col in main_df.columns
                and lib_id_col not in exploded.columns
                and lib_id_col not in extras
            ):
                extras.append(lib_id_col)
        if extras:
            file_level = main_df.loc[
                main_df["raw_matrix_file_uuid"].isin(exploded["raw_matrix_file_uuid"]),
                ["raw_matrix_file_uuid", *extras],
            ]
            file_level = file_level.groupby("raw_matrix_file_uuid", as_index=False).agg(
                {column: self._combine_sample_values for column in extras}
            )
            exploded = exploded.merge(file_level, on="raw_matrix_file_uuid", how="left")

        plain = main_df.loc[
            ~main_df["raw_matrix_file_uuid"].isin(set(exploded["raw_matrix_file_uuid"]))
        ]
        return pd.concat([plain, exploded], ignore_index=True)

    def create_biohub_dataframe(self, main_df) -> pd.DataFrame:
        """
        Build Biohub samples dataframe from main_df
        """
        plate_experiment = self._frame_has_plate_library(main_df)
        main_df, non_cl_samples = self._keep_cl_primary_cell_culture_terms(main_df)
        columns_to_keep = [k for k in PROP_MAP_BIOHUB if k in main_df.columns]
        columns_to_keep.extend([k for k in main_df.columns if re.search("_author_metadata_", k)])
        # Multiplexed rows already carry sample_name from the sample. Keeping
        # it here lets collapse_duplicate_columns coalesce it with the
        # raw_file_samples rename used by every other row.
        if "sample_name" in main_df.columns and "sample_name" not in columns_to_keep:
            columns_to_keep.append("sample_name")
        if not plate_experiment:
            rt_sources = {key for key, name in PROP_MAP_BIOHUB.items() if name == "RT_index"}
            columns_to_keep = [c for c in columns_to_keep if c not in rt_sources]
        biohub_df = main_df[columns_to_keep].copy()
        biohub_df.rename(columns=PROP_MAP_BIOHUB, inplace=True)
        biohub_df = strip_author_metadata_column_prefix(biohub_df)
        biohub_df = collapse_duplicate_columns(biohub_df)
        # A file pooling samples joins their summaries with _join_unique, which
        # leaves 'a; a; b' when one sample already carried 'a; b'
        col = "experimental_condition_summary"
        if col in biohub_df.columns:
            biohub_df[col] = biohub_df[col].map(self._join_distinct_summaries)
        biohub_df = self._apply_column_defaults(biohub_df, BIOHUB_COLUMN_DEFAULTS)

        # Deduplicate rows, must join lists as they are not hashable
        list_cols = [
            col
            for col in biohub_df.columns
            if biohub_df[col].dropna().map(lambda x: isinstance(x, list)).any()
        ]
        for col in list_cols:
            biohub_df[col] = biohub_df[col].apply(lambda x: tuple(x) if isinstance(x, list) else x)
        biohub_df.drop_duplicates(inplace=True)

        # Add columns default values if not present
        if "disease_ontology_term_id" not in biohub_df.columns:
            biohub_df["disease_ontology_term_id"] = "PATO:0000461"
        else:
            biohub_df["disease_ontology_term_id"] = biohub_df["disease_ontology_term_id"].apply(
                lambda v: pd.NA if (v is None or v == "" or v == [] or v == ()) else v
            )
            biohub_df["disease_ontology_term_id"] = biohub_df["disease_ontology_term_id"].fillna(
                "PATO:0000461"
            )

        if "self_reported_ethnicity_ontology_term_id" not in biohub_df.columns:
            biohub_df["self_reported_ethnicity_ontology_term_id"] = np.where(
                biohub_df["organism_ontology_term_id"] == "NCBITaxon:9606", "unknown", "na"
            )
        else:
            # HumanDonor.ethnicities is a list, so a donor with none arrives as an
            # empty list or tuple rather than a null: treat those as missing too
            biohub_df["self_reported_ethnicity_ontology_term_id"] = biohub_df[
                "self_reported_ethnicity_ontology_term_id"
            ].apply(
                lambda v: pd.NA if (isinstance(v, (list, tuple)) and not v) or is_empty(v) else v
            )
            biohub_df.loc[
                biohub_df["self_reported_ethnicity_ontology_term_id"].isna()
                & (biohub_df["organism_ontology_term_id"] == "NCBITaxon:9606"),
                "self_reported_ethnicity_ontology_term_id",
            ] = "unknown"
            biohub_df.loc[
                biohub_df["self_reported_ethnicity_ontology_term_id"].isna()
                & (biohub_df["organism_ontology_term_id"] != "NCBITaxon:9606"),
                "self_reported_ethnicity_ontology_term_id",
            ] = "na"

        if "preservation_method" not in biohub_df.columns:
            biohub_df["preservation_method"] = "unknown"
        else:
            biohub_df["preservation_method"] = biohub_df["preservation_method"].apply(
                lambda v: pd.NA if (v is None or v == "" or v == [] or v == ()) else v
            )
            biohub_df["preservation_method"] = biohub_df["preservation_method"].fillna("unknown")

        if "experimental_condition_ontology_term_id" in biohub_df.columns:
            biohub_df["experimental_condition_ontology_term_id"] = biohub_df[
                "experimental_condition_ontology_term_id"
            ].apply(lambda v: pd.NA if (v is None or v == "" or v == [] or v == ()) else v)
            biohub_df["experimental_condition_ontology_term_id"] = biohub_df[
                "experimental_condition_ontology_term_id"
            ].fillna("na")

        for col in BIOHUB_SORT_ONTOLOGY_IDS:
            if col in biohub_df.columns:
                biohub_df = sort_ontology_term_id_column(biohub_df, col)

        # Combine multiple columns into one
        biohub_df = combine_bound_columns(
            biohub_df,
            lower_col="tissues_lower_bound_age",
            upper_col="tissues_upper_bound_age",
            units_col="tissues_age_units",
            out_col="age",
        )

        # Update values to match schema
        if "sex_ontology_term_id" in biohub_df.columns:
            biohub_df["sex_ontology_term_id"] = biohub_df["sex_ontology_term_id"].apply(
                self._map_sex_ontology_term_id
            )
        if "tissue_type" in biohub_df.columns:
            biohub_df["tissue_type"] = biohub_df["tissue_type"].apply(
                lambda x: TISSUE_TYPE_MAP.get(x[0], x) if isinstance(x, (list, tuple)) else x
            )
            cell_line = biohub_df["tissue_type"] == "cell line"
            for col in (
                "development_stage_ontology_term_id",
                "donor_id",
                "sex_ontology_term_id",
                "self_reported_ethnicity_ontology_term_id",
            ):
                if col not in biohub_df.columns:
                    biohub_df[col] = pd.NA
                biohub_df.loc[cell_line, col] = "na"
        if "development_stage_ontology_term_id" in biohub_df.columns:
            biohub_df["development_stage_ontology_term_id"] = (
                biohub_df["development_stage_ontology_term_id"].replace("", pd.NA).fillna("unknown")
            )
        if "genetic_perturbation_strategy" in biohub_df.columns:
            biohub_df["genetic_perturbation_strategy"] = biohub_df[
                "genetic_perturbation_strategy"
            ].replace(GENETIC_PERTURBATION_MAP)
        for field in REFORMAT_LIST:
            biohub_df = join_sequence_column(biohub_df, field)
        biohub_df = join_sequence_column(biohub_df, "RT_index", sep=",")
        if plate_experiment and "sample_probe_barcode" in biohub_df.columns:
            biohub_df = biohub_df.rename(columns={"sample_probe_barcode": "hash_index"})

        self._warn_blank_biohub_columns(biohub_df, non_cl_samples)
        return biohub_df

    @classmethod
    def _biohub_sample_labels(cls, df) -> pd.Series:
        """
        The sample name(s) each BIOHUB row is reported under in warnings.

        Coalesced per row: biohub_source_dataframe mixes multiplexed rows, which
        carry sample_name, with plain MAIN rows, which carry only raw_file_samples.
        """
        names = cls._coalesce_columns(df, ["sample_name", "raw_file_samples"])
        if names is None:
            return pd.Series("(unnamed sample)", index=df.index)
        return names.map(
            lambda v: (
                "; ".join(map(str, to_items(list(v) if isinstance(v, tuple) else v)))
                or "(unnamed sample)"
            )
        )

    def _keep_cl_primary_cell_culture_terms(self, df):
        """
        Keep only Cell Ontology terms in primary_cell_cultures_sample_terms_term_id.

        BIOHUB's tissue_ontology_term_id must be a CL term for a primary cell
        culture. Every other term is dropped and reported. Returns the filtered
        copy and {sample label: [dropped terms]} for samples left with no CL term.
        """
        col = "primary_cell_cultures_sample_terms_term_id"
        if col not in df.columns:
            return df, {}

        prefix = BIOHUB_PRIMARY_CELL_CULTURE_TERM_PREFIX
        labels = self._biohub_sample_labels(df)
        dropped_by_sample: dict[str, set[str]] = {}
        left_without_cl: dict[str, list[str]] = {}
        kept_cells = []
        for label, value in zip(labels, df[col], strict=True):
            terms = [str(term) for term in to_items(value)]
            kept = [term for term in terms if term.startswith(prefix)]
            dropped = [term for term in terms if not term.startswith(prefix)]
            if dropped:
                dropped_by_sample.setdefault(label, set()).update(dropped)
                if not kept:
                    left_without_cl[label] = sorted(set(dropped))
            if not kept:
                kept_cells.append(None)
            else:
                kept_cells.append(kept[0] if len(kept) == 1 else kept)

        if dropped_by_sample:
            details = "; ".join(
                f"{label}: {', '.join(sorted(terms))}"
                for label, terms in sorted(dropped_by_sample.items())
            )
            print(
                f"====WARNING==== BIOHUB tissue_ontology_term_id keeps only {prefix} terms for "
                f"primary cell cultures; dropped non-{prefix} terms from "
                f"{len(dropped_by_sample)} sample(s): {details}"
            )
        df = df.copy()
        df[col] = kept_cells
        return df, left_without_cl

    def _warn_blank_biohub_columns(self, biohub_df, non_cl_samples) -> None:
        """Warn, naming the samples, wherever a BIOHUB_WARN_IF_BLANK column is blank."""
        if biohub_df.empty:
            return
        labels = self._biohub_sample_labels(biohub_df)
        for col in BIOHUB_WARN_IF_BLANK:
            if col in biohub_df.columns:
                blank = biohub_df[col].map(
                    lambda v: is_empty(v) or (isinstance(v, (list, tuple)) and not v)
                )
            else:
                blank = pd.Series(True, index=biohub_df.index)
            if not blank.any():
                continue
            samples = sorted(set(labels[blank]))
            if col == "tissue_ontology_term_id":
                reasons = [
                    f"{label} (only non-{BIOHUB_PRIMARY_CELL_CULTURE_TERM_PREFIX} terms: "
                    f"{', '.join(non_cl_samples[label])})"
                    if label in non_cl_samples
                    else f"{label} (no sample term)"
                    for label in samples
                ]
            else:
                reasons = samples
            print(
                f"====WARNING==== BIOHUB {col} is blank for {len(samples)} sample(s): "
                f"{'; '.join(reasons)}"
            )

    @staticmethod
    def _map_sex_ontology_term_id(value):
        """Map donor sex to a BIOHUB ontology term id; multi-value cells become unknown."""
        if is_empty(value):
            return value
        if isinstance(value, (list, tuple, set)):
            parts = [str(item).strip() for item in value if not is_empty(item)]
        else:
            parts = [part.strip() for part in str(value).split("; ") if part.strip()]
        if len(parts) > 1:
            return "unknown"
        if len(parts) == 1:
            return SEX_ONTOLOGY_MAP.get(parts[0], parts[0])
        return value

    @staticmethod
    def _apply_column_defaults(df: pd.DataFrame, defaults: dict) -> pd.DataFrame:
        """
        Fill each optional column's empty cells with its default.

        A column with no value in any row is dropped instead, so the sheet only
        gains a column some sample actually fills. Whole-number floats, which a
        number column holding a null is stored as, are written without '.0'.
        """

        def blank(value):
            return is_empty(value) or (isinstance(value, (list, tuple)) and not value)

        def tidy(value):
            if isinstance(value, float) and value.is_integer():
                return int(value)
            return value

        for column, default in defaults.items():
            if column not in df.columns:
                continue
            empty = df[column].map(blank)
            if empty.all():
                df = df.drop(columns=[column])
                continue
            df[column] = [
                default if is_blank else tidy(value)
                for value, is_blank in zip(df[column], empty, strict=True)
            ]
        return df

    @staticmethod
    def _split_sample_column(column) -> tuple[str, str]:
        """Split a MAIN sample column into (sample type prefix, field)."""
        for prefix in SAMPLE_URL_PREFIXES:
            if column.startswith(f"{prefix}_"):
                return prefix, column[len(prefix) + 1 :]
        raise ValueError(f"{column} is not a sample column")

    @staticmethod
    def _is_cl_term(term) -> bool:
        """True for a controlled-term dict whose id is a Cell Ontology term."""
        if not isinstance(term, dict):
            return False
        term_id = extract_controlled_term_id(term.get("@id", "")) or ""
        return term_id.startswith(BIOHUB_PRIMARY_CELL_CULTURE_TERM_PREFIX)

    @classmethod
    def _geo_cell_types(cls, sample_type, metadata):
        """
        The controlled terms GEO '**cell type' reports for one sample.

        One field per sample, never two combined: intended cell types first where
        the sample type has them (cell lines, organoids), then enriched cell
        types. A primary cell culture with neither falls back to its Cell
        Ontology sample terms. None when the sample has none of these.
        """
        candidates = []
        if sample_type in ("cell_lines", "organoids"):
            candidates.append(metadata.get(f"{sample_type}_intended_cell_types"))
        candidates.append(metadata.get(f"{sample_type}_enriched_cell_types"))
        if sample_type == "primary_cell_cultures":
            terms = [
                term
                for term in to_items(metadata.get(f"{sample_type}_sample_terms"))
                if cls._is_cl_term(term)
            ]
            candidates.append(terms)
        for value in candidates:
            terms = [term for term in to_items(value) if isinstance(term, dict)]
            if terms:
                return terms
        return None

    def _add_derived_sample_fields(self, sample_obj, sample_type, metadata, lib_data):
        """
        Add the per-sample columns built from more than one field.

        Built here, while each sample is still separate, so a file pooling
        several samples rolls up each sample's own result.
        """
        metadata[GEO_CELL_TYPE_COL] = self._geo_cell_types(sample_type, metadata)

        if sample_type == "tissues":
            thickness = sample_obj.get("thickness")
            if not is_empty(thickness):
                units = sample_obj.get("thickness_units")
                text = numeric_text(thickness)
                metadata[THICKNESS_WITH_UNITS_COL] = (
                    f"{text} {units}".strip() if not is_empty(units) else text
                )

        if sample_type == "cell_lines" and not is_empty(sample_obj.get("host")):
            metadata[HOST_DONOR_ID_COL] = self._host_donor_id(sample_obj, lib_data)

    def _host_donor_id(self, sample_obj, lib_data):
        """The cxg_donor_id of a cell line's host donor, or None if it can't be found."""
        host = sample_obj.get("host")
        if isinstance(host, dict):
            donor_id = host.get("cxg_donor_id")
            if not is_empty(donor_id):
                return donor_id
            host = host.get("@id")
        for prefix in ("human_donors", "non_human_donors"):
            for donor in lib_data.get(prefix, []):
                if donor.get("@id") == host and not is_empty(donor.get("cxg_donor_id")):
                    return donor.get("cxg_donor_id")
        print(
            f"====WARNING==== cell line {sample_obj.get('@id')} has host {host}, but no "
            "cxg_donor_id was found for it; its 'host' cell is left empty"
        )
        return None

    # Sample reference fields left out of the referenced-object columns.
    # CellLine.host is a donor, but not the one the line came from: flattened,
    # its values would join the 'donors' donor in human_donors_* /
    # non_human_donors_*, so donor id, sex and organism would mix the two.
    UNFLATTENED_REFERENCE_FIELDS = frozenset({"host"})

    def _flatten_resolved_references(
        self, sample_obj, lib_data, sample_metadata, sample_key, resolved_controlled_terms
    ):
        """Flatten resolved reference objects into sample_metadata columns."""
        sample_type = get_config_obj_type(sample_obj, self.configs)
        config = self.configs.OBJECT_CONFIG.get(sample_type, {})

        refs_by_prefix = {}
        for field_name, ref_types in config.get("references", {}).items():
            ref_type_list = [ref_types] if isinstance(ref_types, str) else ref_types
            if "controlled_terms" in ref_type_list:
                continue
            # References are grouped by object type, not by field, so a field
            # pointing at the same type as another would merge into its columns
            if field_name in self.UNFLATTENED_REFERENCE_FIELDS:
                continue

            refs = extract_references_from_field(
                sample_obj.get(field_name), field_name, self.configs
            )
            for ref in refs:
                prefix = get_url_prefix_from_id(ref, self.configs)
                if prefix:
                    refs_by_prefix.setdefault(prefix, []).append(ref)

        for url_prefix, refs in refs_by_prefix.items():
            seen = set()
            unique_refs = [r for r in refs if not (r in seen or seen.add(r))]

            resolved_objs = [
                obj
                for ref in unique_refs
                for obj in lib_data.get(url_prefix, [])
                if obj.get("@id") == ref
            ]

            obj_config = self.configs.OBJECT_CONFIG.get(url_prefix, {})
            obj_refs = obj_config.get("references", {})

            for obj_field in obj_config.get("fields", []):
                col = f"{url_prefix}_{obj_field}"
                field_ref_types = obj_refs.get(obj_field, [])
                if isinstance(field_ref_types, str):
                    field_ref_types = [field_ref_types]
                is_controlled_term = "controlled_terms" in field_ref_types

                values = []
                for obj in resolved_objs:
                    value = obj.get(obj_field)
                    if obj_field == "audit" and self._is_empty_audit(value):
                        continue
                    if value is None:
                        continue
                    if is_controlled_term:
                        value = self._resolve_controlled_term_value(
                            value, resolved_controlled_terms
                        )
                    if value not in (None, ""):
                        values.append(value)

                # Specific handling for author metadata fields
                if obj_field == "author_metadata":
                    values_by_key = {}
                    for value in values:
                        if isinstance(value, dict):
                            for key, val in value.items():
                                sanitized_key = "_".join(key.split(" "))
                                values_by_key.setdefault(sanitized_key, []).append(val)
                    for key, vals in values_by_key.items():
                        col = f"{url_prefix}_{obj_field}_{key}"
                        sample_metadata[sample_key][col] = self._join_unique(vals)

                elif is_controlled_term:
                    # _join_unique() would str() these dicts into the cell
                    sample_metadata[sample_key][col] = self._dedupe_terms(values)

                elif obj_field == "audit" and not values:
                    continue

                else:
                    sample_metadata[sample_key][col] = self._join_unique(values) if values else None

            # A donor with no ethnicities adds nothing to the merged terms above,
            # so a sample pooling a known and an unknown donor would read as one
            # ethnicity. Record which donors are unknown, so GEO, SRA biosample and
            # SAMPLES can say so. Only when 'ethnicities' is a fetched field:
            # otherwise every donor would look unknown.
            if url_prefix == "human_donors" and "ethnicities" in obj_config.get("fields", []):
                unknown = [
                    obj.get("@id") for obj in resolved_objs if is_empty(obj.get("ethnicities"))
                ]
                sample_metadata[sample_key][self.DONORS_WITHOUT_ETHNICITIES_COL] = (
                    self._join_unique(unknown) if unknown else None
                )

    def _resolve_controlled_term(self, term_ref, resolved_controlled_terms):
        """
        Resolve a controlled term reference to the ControlledTerm object

        Returns the object ({'@id': ..., 'term_name': ...}) rather than the bare
        term id, so split_controlled_term_columns() can emit both a _term_id and
        a _term_name column. Some reference fields already arrive as embedded
        dicts carrying term_name; those are passed through untouched, so
        both reference shapes end up identical downstream.
        """
        if not term_ref:
            return None

        if isinstance(term_ref, dict):
            # Already embedded with a term_name - nothing to look up
            if term_ref.get("term_name"):
                return term_ref
            ref_id = term_ref.get("@id", "")
        else:
            ref_id = term_ref

        return resolved_controlled_terms.get(ref_id)

    @staticmethod
    def _source_titles(value):
        """Collect title values from an embedded Source object or list of objects."""
        if value is None or value == []:
            return []
        items = value if isinstance(value, list) else [value]
        titles = []
        for item in items:
            if isinstance(item, dict):
                title = item.get("title")
                if title not in (None, ""):
                    titles.append(title)
        return titles

    @staticmethod
    def _is_empty_audit(val) -> bool:
        """True when audit is missing, blank, or an empty object."""
        if is_empty(val):
            return True
        return isinstance(val, dict) and not val

    def _api_type_for_object(self, obj) -> str:
        """Resolve a Lattice object's API type name for audit reporting."""
        prefix = get_config_obj_type(obj, self.configs)
        if prefix:
            api_type = (self.configs.OBJECT_CONFIG.get(prefix) or {}).get("api_type")
            if api_type:
                return api_type
            return prefix
        atype = obj.get("@type")
        if isinstance(atype, list) and atype:
            return str(atype[0])
        if isinstance(atype, str) and atype:
            return atype
        return "Unknown"

    @staticmethod
    def _walk_objects(complete_data):
        """Yield (known_api_type, node) for every dict with an ``@id`` in complete_data.

        The one traversal shared by the audit and deleted-object checks, so both
        always cover the same objects. Walks ``resolved_objects`` first (where the
        API type is known from the key), then every other top-level key
        (``matrix_file_set``, ``libraries``, ...) and everything nested in them.
        ``known_api_type`` is None outside ``resolved_objects``. The same ``@id``
        can be yielded more than once (link stubs, copies); callers choose which
        copy to use.
        """

        def visit(node, known_api_type=None):
            if isinstance(node, dict):
                obj_id = node.get("@id")
                if isinstance(obj_id, str) and obj_id:
                    yield known_api_type, node
                for value in node.values():
                    yield from visit(value, None)
            elif isinstance(node, (list, tuple)):
                for item in node:
                    yield from visit(item, None)

        data = complete_data or {}
        resolved = data.get("resolved_objects") or {}
        if isinstance(resolved, dict):
            for api_type, by_id in resolved.items():
                if isinstance(by_id, dict):
                    for obj in by_id.values():
                        yield from visit(obj, api_type)
                else:
                    yield from visit(by_id, api_type)

        for key, value in data.items():
            if key != "resolved_objects":
                yield from visit(value, None)

    def _iter_audited_objects(self, complete_data):
        """Yield (object_type, obj) for every Lattice object in complete_data.

        Each ``@id`` is yielded once. When the same ``@id`` appears as an
        embedded link stub (no audit) and later as a full object with audit,
        the audited copy wins so policy does not miss sample ERROR/WARNING.
        """
        best = {}  # @id -> (object_type, obj)

        for known_api_type, node in self._walk_objects(complete_data):
            obj_id = node["@id"]
            object_type = known_api_type or self._api_type_for_object(node)
            prev = best.get(obj_id)
            if prev is None:
                best[obj_id] = (object_type, node)
                continue
            _, prev_obj = prev
            if self._is_empty_audit(prev_obj.get("audit")) and not self._is_empty_audit(
                node.get("audit")
            ):
                best[obj_id] = (object_type, node)

        yield from best.values()

    def _collect_deleted_objects(self, complete_data):
        """Return sorted (object_type, uuid, aliases) for every status 'deleted' object.

        Independent of audits: considers every object ``_walk_objects`` yields
        whose ``status`` is ``deleted``. Each ``@id`` is reported once; link
        stubs carrying no ``status`` are ignored.
        """
        found = {}  # @id -> (object_type, uuid, aliases)

        for known_api_type, node in self._walk_objects(complete_data):
            obj_id = node["@id"]
            if node.get("status") != "deleted" or obj_id in found:
                continue
            found[obj_id] = (
                known_api_type or self._api_type_for_object(node),
                extract_uuid_from_id(obj_id),
                [str(a) for a in to_items(node.get("aliases"))],
            )

        return sorted(found.values(), key=lambda row: (row[0], row[1]))

    @staticmethod
    def _print_deleted_objects(deleted) -> None:
        """Print one row per deleted object: type | uuid | raw aliases."""
        print("======")
        print("DELETED objects:")
        for object_type, uuid, aliases in deleted:
            alias_text = ", ".join(aliases) if aliases else "(no aliases)"
            print(f"  {object_type} | {uuid} | {alias_text}")
        print("======")

    def _enforce_no_deleted_objects(self, complete_data) -> None:
        """Raise (after printing them) when any gathered object has status 'deleted'."""
        deleted = self._collect_deleted_objects(complete_data)
        if not deleted:
            return
        self._print_deleted_objects(deleted)
        raise ValueError(
            f"Refusing to flatten: {len(deleted)} gathered object(s) have status 'deleted'"
        )

    @staticmethod
    def _collect_duplicate_geo_file_names(complete_data):
        """Return groups of RawMatrixFiles sharing a geo_file_name, case-insensitively.

        Each group is ``(names, files)``: the distinct spellings seen (sorted) and
        a list of ``(@id, s3_uri)`` sorted by @id. Only groups of two or more
        files are returned, sorted by the casefolded name. Blank names are
        skipped; they are reported separately as a blank cell in md5_checksums.
        """
        raw_matrix_files = (complete_data.get("resolved_objects") or {}).get("RawMatrixFile") or {}
        by_name = {}  # casefolded name -> [(name, @id, s3_uri)]
        for raw_id, rmf in raw_matrix_files.items():
            name = rmf.get("geo_file_name")
            if is_empty(name):
                continue
            name = str(name)
            by_name.setdefault(name.casefold(), []).append((name, raw_id, rmf.get("s3_uri")))

        groups = []
        for key in sorted(by_name):
            entries = by_name[key]
            if len(entries) < 2:
                continue
            names = sorted({name for name, _, _ in entries})
            files = sorted((raw_id, s3_uri) for _, raw_id, s3_uri in entries)
            groups.append((names, files))
        return groups

    def _enforce_unique_geo_file_names(self, complete_data) -> None:
        """Raise (after printing them) when raw matrix files share a geo_file_name."""
        groups = self._collect_duplicate_geo_file_names(complete_data)
        if not groups:
            return
        for names, files in groups:
            print(
                f"====== ERROR ====== {len(files)} raw matrix files share "
                f"geo_file_name {' / '.join(names)}:"
            )
            for raw_id, s3_uri in files:
                print(f"    {raw_id} | {s3_uri if not is_empty(s3_uri) else '(no s3_uri)'}")
        raise ValueError(
            f"Refusing to flatten: {len(groups)} geo_file_name(s) are shared by more than "
            "one raw matrix file"
        )

    def _collect_audit_category_counts(self, complete_data):
        """Count ERROR/WARNING audit categories by object type."""
        counts = {"ERROR": {}, "WARNING": {}}
        for object_type, obj in self._iter_audited_objects(complete_data):
            audit = obj.get("audit")
            if self._is_empty_audit(audit) or not isinstance(audit, dict):
                continue
            for level in ("ERROR", "WARNING"):
                items = audit.get(level)
                if is_empty(items):
                    continue
                for item in to_items(items):
                    if not isinstance(item, dict):
                        continue
                    category = item.get("category")
                    if is_empty(category):
                        continue
                    key = (object_type, str(category))
                    level_counts = counts[level]
                    level_counts[key] = level_counts.get(key, 0) + 1
        return counts

    @staticmethod
    def _print_audit_category_counts(counts) -> None:
        """Print ERROR/WARNING blocks only when that level has counts."""
        printed = False
        for level in ("ERROR", "WARNING"):
            level_counts = counts.get(level) or {}
            if not level_counts:
                continue
            print("======")
            print(f"{level} audits:")
            for (object_type, category), n in sorted(level_counts.items()):
                print(f"  {object_type} | {category}: {n}")
            printed = True
        if printed:
            print("======")

    @staticmethod
    def _enforce_audit_policy(counts, audit_mode: str) -> None:
        """Raise when audits violate the selected CLI policy."""
        has_error = bool(counts.get("ERROR"))
        has_warning = bool(counts.get("WARNING"))
        if audit_mode == "all_ok":
            return
        if audit_mode == "warnings_ok":
            if has_error:
                raise ValueError(
                    "Refusing to flatten: ERROR audits present (use --force-all-audit to override)"
                )
            return
        if has_error or has_warning:
            raise ValueError(
                "Refusing to flatten: audits present "
                "(use --force-only-warning or --force-all-audit)"
            )

    @classmethod
    def _refuse_multiome_libraries(cls, main_df) -> None:
        """Raise when any library's construction technology is a multiome assay."""
        group_ids = cls._coalesce_columns(main_df, LIBRARY_GROUP_ID_COLS)
        found: dict[str, set[str]] = {}
        for col in LIBRARY_CONSTRUCTION_TECHNOLOGY_TERM_ID_COLS:
            if col not in main_df.columns:
                continue
            for idx, val in main_df[col].items():
                terms = {str(item).strip() for item in to_items(val)}
                terms &= MULTIOME_LIBRARY_TERM_IDS
                if not terms:
                    continue
                group = None if group_ids is None else group_ids.at[idx]
                label = "(no GroupID)" if is_empty(group) else str(group)
                found.setdefault(label, set()).update(terms)
        if not found:
            return
        lines = [f"====WARNING==== {len(found)} library group(s) use a multiome assay:"]
        lines.extend(f"  {group} ({', '.join(sorted(found[group]))})" for group in sorted(found))
        print("\n".join(lines))
        raise ValueError("Refusing to flatten: multiome libraries are not supported")

    @classmethod
    def _refuse_atac_libraries(cls, main_df) -> None:
        """Raise when any library's feature_types include ATAC."""
        group_ids = cls._coalesce_columns(main_df, LIBRARY_GROUP_ID_COLS)
        found: set[str] = set()
        for col in (GEO_LIBRARY_STRATEGY_FEATURE_COL, GEO_LIBRARY_STRATEGY_PLATE_FEATURE_COL):
            if col not in main_df.columns:
                continue
            for idx, val in main_df[col].items():
                if not any("ATAC" in str(item) for item in to_items(val)):
                    continue
                group = None if group_ids is None else group_ids.at[idx]
                found.add("(no GroupID)" if is_empty(group) else str(group))
        if not found:
            return
        lines = [f"====WARNING==== {len(found)} library group(s) have an ATAC library:"]
        lines.extend(f"  {group}" for group in sorted(found))
        print("\n".join(lines))
        raise ValueError("Refusing to flatten: ATAC libraries are not supported")

    @staticmethod
    def _xml_group_key(group) -> str:
        """
        A CRO group id as the SRA XML sees it: the writer sanitizes the sheets
        before building the XML, so a stray tab or newline becomes a space.
        """
        return sanitize_tabular_text(str(group))

    def _biosample_spuids(self, main_df) -> dict[str, str]:
        """
        {CRO group identifier: BioSample SPUID} for the SRA XML, keyed by the
        sanitized group id (_xml_group_key) the XML looks it up by.

        The SPUID is the uuid of the group's GEX library, or of its ATAC library
        when the group has no GEX: CRO group names are not unique across orders,
        uuids are. Raises, naming the groups, when a group has more than one
        such library or none, since its BioSample would have no single SPUID.
        """
        groups = self._coalesce_columns(main_df, LIBRARY_GROUP_ID_COLS)
        if groups is None:
            return {}
        uuids = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_uuid" for kind in ("droplet", "plate")]
        )
        feature_types = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_feature_types" for kind in ("droplet", "plate")]
        )

        # {group: (gex library uuids, atac library uuids)}
        by_group: dict[str, tuple[set[str], set[str]]] = {}
        for idx, group in groups.items():
            if is_empty(group):
                continue
            gex, atac = by_group.setdefault(self._xml_group_key(group), (set(), set()))
            uuid = None if uuids is None else uuids.at[idx]
            if is_empty(uuid):
                continue
            if self._row_is_gex(main_df.loc[idx]):
                gex.add(str(uuid))
            elif feature_types is not None and any(
                "ATAC" in str(item) for item in to_items(feature_types.at[idx])
            ):
                atac.add(str(uuid))

        spuids, problems = {}, []
        for group, (gex, atac) in sorted(by_group.items()):
            candidates, kind = (gex, "GEX") if gex else (atac, "ATAC")
            if len(candidates) == 1:
                spuids[group] = next(iter(candidates))
            elif candidates:
                problems.append(f"  {group}: {len(candidates)} {kind} libraries")
            else:
                problems.append(f"  {group}: no GEX or ATAC library uuid")
        if problems:
            print(
                "====WARNING==== SRA XML needs one GEX (or ATAC) library per group "
                "for its BioSample SPUID:\n" + "\n".join(problems)
            )
            raise ValueError(
                f"SRA XML: {len(problems)} library group(s) have no single GEX or ATAC "
                "library uuid for the BioSample SPUID"
            )
        return spuids

    def _sra_run_texts(self, main_df, templates: dict) -> dict[str, dict[str, str]]:
        """
        {library @id: {sra_run key: text}} for the SRA XML runs: each of
        SRA_RUN_TEMPLATE_DEFAULTS' keys (design_description,
        library_construction_protocol) filled from its config template.

        Placeholders come from all of the library's MAIN rows, distinct values
        sorted: {technology} (library_construction_technology term name) and
        {feature_types} ', '-joined; {genetic_modification_strategy} (mapped
        through GENETIC_PERTURBATION_MAP) and {experimental_condition}
        (experimental conditions summary) '; '-joined. A library missing a
        value a template uses (DB2 does not require
        library_construction_technology) gets it blank, and a warning names it.
        """

        def coalesce(field):
            return self._coalesce_columns(
                main_df, [f"{kind}_based_libraries_{field}" for kind in ("droplet", "plate")]
            )

        atids = coalesce("@id")
        if atids is None:
            return {}
        parts = DB2Flattener._distinct_parts
        sources = {
            "technology": ("library_construction_technology", ", "),
            "feature_types": ("feature_types", ", "),
            "genetic_modification_strategy": ("genetic_modifications_strategy", "; "),
            "experimental_condition": (EXPERIMENTAL_CONDITION_SUMMARY_COL, "; "),
        }
        columns = {
            "technology": coalesce("library_construction_technology_term_name"),
            "feature_types": coalesce("feature_types"),
            "genetic_modification_strategy": main_df.get("genetic_modifications_strategy"),
            "experimental_condition": main_df.get(EXPERIMENTAL_CONDITION_SUMMARY_COL),
        }
        groups = self._coalesce_columns(main_df, LIBRARY_GROUP_ID_COLS)
        rows: dict[str, list] = {}
        for idx, atid in atids.items():
            if not is_empty(atid):
                rows.setdefault(atid, []).append(idx)

        texts = {}
        missing: dict[tuple[str, str], list[str]] = {}
        for atid, idxs in rows.items():
            values = {}
            for field, column in columns.items():
                cells = [] if column is None else [column.at[idx] for idx in idxs]
                items = sorted({part for cell in cells for part in parts(cell)})
                if field == "genetic_modification_strategy":
                    items = list(dict.fromkeys(GENETIC_PERTURBATION_MAP.get(i, i) for i in items))
                values[field] = sources[field][1].join(items)
            texts[atid] = {
                key: format_sra_run_template(template, values)
                for key, template in templates.items()
                if key in SRA_RUN_TEMPLATE_DEFAULTS
            }
            group = None if groups is None else groups.at[idxs[0]]
            label = str(atid) if is_empty(group) else f"{group} ({atid})"
            for key in texts[atid]:
                for field in template_fields(templates[key]):
                    if is_empty(values.get(field)):
                        missing.setdefault((key, sources[field][0]), []).append(label)
        for (key, source), labels in missing.items():
            lines = [
                f"====WARNING==== {len(labels)} library(ies) have no {source}; their SRA XML "
                f"{key} leaves it blank:"
            ]
            lines.extend(f"  {label}" for label in labels)
            print("\n".join(lines))
        return texts

    def _biosample_accessions(self, main_df, biosample_spuids) -> dict[str, str]:
        """
        {CRO group identifier: existing BioSample accession} for the SRA XML,
        keyed, like _biosample_spuids, by the sanitized group id.

        Read from the dbxrefs of the library the BioSample stands for (the one
        whose uuid is the group's SPUID: GEX, else ATAC): an item
        "Biomaterial:SAMN..." gives "SAMN...". A group with one is not created
        again, and its runs reference it by accession; a group with none is
        left out. Raises, naming the groups, when a library has more than one.
        """
        groups = self._coalesce_columns(main_df, LIBRARY_GROUP_ID_COLS)
        uuids = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_uuid" for kind in ("droplet", "plate")]
        )
        dbxrefs = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_dbxrefs" for kind in ("droplet", "plate")]
        )
        if groups is None or uuids is None or dbxrefs is None or not biosample_spuids:
            return {}
        prefix = "Biomaterial:"
        found: dict[str, set[str]] = {}
        for idx, group in groups.items():
            if is_empty(group):
                continue
            key = self._xml_group_key(group)
            if biosample_spuids.get(key) != uuids.at[idx]:
                continue
            for item in DB2Flattener._distinct_parts(dbxrefs.at[idx]):
                if item.startswith(BIOSAMPLE_DBXREF_PREFIX):
                    found.setdefault(key, set()).add(item[len(prefix) :])
        problems = [
            f"  {group}: {', '.join(sorted(accessions))}"
            for group, accessions in sorted(found.items())
            if len(accessions) > 1
        ]
        if problems:
            raise ValueError(
                "SRA XML: these CRO groups' libraries have more than one BioSample "
                f"accession ({BIOSAMPLE_DBXREF_PREFIX}...) in dbxrefs:\n" + "\n".join(problems)
            )
        accessions = {group: next(iter(values)) for group, values in sorted(found.items())}
        if accessions:
            lines = [
                f"SRA XML: {len(accessions)} BioSample(s) already exist (library dbxrefs); "
                "they are not created again, and their runs reference the accession:"
            ]
            lines.extend(f"  {group}: {accession}" for group, accession in accessions.items())
            print("\n".join(lines))
        return accessions

    def _biosample_titles(self, main_df, biosample_spuids) -> dict[str, str]:
        """
        {CRO group identifier: BioSample <Descriptor><Title>} for the SRA XML,
        keyed, like _biosample_spuids, by the sanitized group id.

        The GEO title without its library strategy: '<group>; <summary>; pooled;
        <genetic modification strategy>'. A BioSample spans the group's GEX and
        CRISPR (or ATAC) runs, so an assay name would only fit some of them; each
        run's own title keeps it. Built from the rows of the library whose uuid
        is the group's SPUID, i.e. the same library the BioSample stands for.
        """
        groups = self._coalesce_columns(main_df, LIBRARY_GROUP_ID_COLS)
        uuids = self._coalesce_columns(
            main_df, [f"{kind}_based_libraries_uuid" for kind in ("droplet", "plate")]
        )
        if groups is None or uuids is None or not biosample_spuids:
            return {}
        keep = [
            not is_empty(group) and biosample_spuids.get(self._xml_group_key(group)) == uuid
            for group, uuid in zip(groups, uuids, strict=True)
        ]
        source_cols = {
            "raw_file_samples": "samples",
            "raw_file_sample_uuids": "raw_file_sample_uuids",
            "genetic_modifications_strategy": "genetic_modifications_strategy",
            EXPERIMENTAL_CONDITION_SUMMARY_COL: EXPERIMENTAL_CONDITION_SUMMARY_COL,
        }
        frame = pd.DataFrame({"sample_name": groups[keep].map(self._xml_group_key)})
        for col, name in source_cols.items():
            if col in main_df.columns:
                frame[name] = main_df.loc[keep, col]
        if frame.empty:
            return {}
        if len(frame.columns) > 1:
            frame = collapse_dataframe(frame, group_col="sample_name", sort=False)
        else:
            frame = frame.drop_duplicates()
        return {
            row["sample_name"]: DB2Flattener._geo_title(
                row, name_col="sample_name", strategy_col="_no_strategy"
            )
            for _, row in frame.iterrows()
        }

    @staticmethod
    def _is_controlled_term_field(field_name, references):
        """True if OBJECT_CONFIG marks this field as a controlled_terms reference"""
        ref_types = references.get(field_name, [])
        if isinstance(ref_types, str):
            ref_types = [ref_types]
        return "controlled_terms" in ref_types

    def _resolve_controlled_term_value(self, value, resolved_controlled_terms):
        """
        Resolve a controlled term field value to a dict, or list of dicts

        Deliberately not passed through _join_unique(): keeping dict shape is
        what lets split_controlled_term_columns() split the column into
        _term_id / _term_name. Array-typed fields keep list shape;
        split_term_cell() collapses a single-element list to scalars itself.
        """
        if value is None or value == []:
            return None

        refs = to_items(value)
        resolved = [
            term
            for term in (
                self._resolve_controlled_term(ref, resolved_controlled_terms) for ref in refs
            )
            if term
        ]

        if not resolved:
            return None
        return resolved if isinstance(value, list) else resolved[0]

    def _combine_sample_values(self, values):
        """
        One column's values across the samples sharing a raw matrix file.

        Mirrors how _flatten_resolved_references combines a field across several
        referenced objects: controlled terms stay dicts, because _join_unique()
        would str() them into the cell and split_controlled_term_columns() could
        no longer split them into _term_id and _term_name.

        A single distinct value passes through untouched - first, before any
        combining - so a file carrying one sample, which is every file in a run
        that is not multiplexed, keeps exactly the cell it had before: the same
        type, and terms in their original order rather than sorted by id.
        """
        present = [value for value in values if not is_empty(value)]
        if not present:
            return None

        unique = []
        for value in present:
            if value not in unique:
                unique.append(value)
        if len(unique) == 1:
            return unique[0]

        items = [item for value in unique for item in to_items(value)]
        if any(isinstance(item, dict) for item in items):
            # Only controlled terms can be deduped by id; anything else dict-
            # shaped, such as an embedded 'sources', is kept as it is rather
            # than dropped for having no '@id'
            if all(isinstance(item, dict) and item.get("@id") for item in items):
                return self._dedupe_terms(items)
            return items
        return self._join_unique(unique)

    @staticmethod
    def _dedupe_terms(values):
        """
        Flatten and de-duplicate resolved controlled terms by @id,
        while keeping them as dicts
        """
        flat = []
        for value in values:
            flat.extend(to_items(value))

        by_id = {term["@id"]: term for term in flat if isinstance(term, dict) and term.get("@id")}
        terms = sorted(by_id.values(), key=lambda term: term["@id"])

        if not terms:
            return None
        return terms[0] if len(terms) == 1 else terms

    def _join_unique(self, items):
        """Join unique non-empty items with semicolon"""
        # Flatten any list-valued items (e.g. array-typed fields) before stringifying
        flattened_items = []
        for item in items:
            if isinstance(item, list):
                flattened_items.extend(item)
            else:
                flattened_items.append(item)

        # Filter out empty/None values. Do not use truthiness: False (and 0)
        # must be kept so boolean fields like is_pilot_order survive flattening.
        filtered_items = [
            str(item).strip()
            for item in flattened_items
            if item is not None and str(item).strip() != ""
        ]

        if not filtered_items:
            return

        # Remove duplicates and sort
        unique_items = sorted(set(filtered_items))
        return "; ".join(unique_items)

    @staticmethod
    def _object_uuid(obj):
        """An object's uuid, used as a join key because aliases and names can repeat."""
        uuid = obj.get("uuid")
        if is_empty(uuid):
            raise ValueError(f"{obj.get('@id')!r} has no uuid")
        return uuid
