"""
SRA submission XML (BioProject + BioSample + SRA files) built from the SRA sheets.

Follows NCBI's sra.submission.bs.bp.run.xml sample:
https://github.com/ncbi/submission-schema/blob/master/sra/samples/sra.submission.bs.bp.run.xml

One XML per SRA set, from the same sra_biosample_set{N} / sra_file_set{N}
frames the TSVs are written from. Only set 1 creates the BioProject; later sets
point at it by SPUID, so a multi-set order registers one project.
"""

import re
import string
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import pandas as pd
import yaml

from db2_flattener.utils import is_empty

DEFAULT_CONFIG_PATH = (
    Path(__file__).resolve().parent.parent / "schema" / "data" / "sra_submission.yaml"
)

HUMAN_ORGANISM = "Homo sapiens"
HUMAN_PACKAGE = "Human.1.0"
MODEL_ORGANISM_PACKAGE = "Model.organism.animal.1.0"

# SRA_BIOSAMPLE columns that become their own elements, not <Attribute>s
BIOSAMPLE_ID_COL = "sample_name"
BIOSAMPLE_ORGANISM_COL = "*organism"

# SRA_FILE column -> <Attribute name> on AddFiles, in output order
SRA_FILE_ATTRIBUTE_MAP = {
    "instrument_model": "instrument_model",
    "library_ID": "library_name",
    "title": "title",
    "library_strategy": "library_strategy",
    "library_source": "library_source",
    "library_selection": "library_selection",
    "library_layout": "library_layout",
    # Both SRA Experiment fields: the TSV template's design_description fills the
    # required DESIGN_DESCRIPTION, and NCBI's sample XMLs use
    # library_construction_protocol. No schema says which names the XML route
    # reads, so the same text goes under both.
    "design_description": ("design_description", "library_construction_protocol"),
}
SRA_FILE_DATA_TYPE = "sra-run-fastq"
# bioproject.xsd's IntendedDataTypeSet/DataType values; NCBI rejects anything else.
# The default, "raw sequence reads", fits every library type (GEX, CRISPR, ATAC,
# multiplexing); each run's library_strategy/source/selection says which it is.
BIOPROJECT_DATA_TYPES = (
    "genome sequencing",
    "raw sequence reads",
    "genome sequencing and assembly",
    "metagenome",
    "metagenomic assembly",
    "assembly",
    "transcriptome",
    "proteomic",
    "map",
    "clone ends",
    "targeted loci",
    "targeted loci cultured",
    "targeted loci environmental",
    "random survey",
    "exome",
    "variation",
    "epigenomics",
    "phenotype or genotype",
    "other",
)
DEFAULT_BIOPROJECT_DATA_TYPE = "raw sequence reads"
DEFAULT_S3_BUCKET = "submissions-bcp-sra"
FILENAME_COL_RE = re.compile(r"^filename(\d*)$")
# Hidden SRA_FILE column: the library_ID before CRISPR's .1, .2, … per-set suffix
SRA_LIBRARY_KEY_COL = "_sra_library_id"
# Column split_sequence_file_set_rows adds: the run's SequenceFileSet uuid, its SPUID
SRA_SEQUENCE_FILE_SET_UUID_COL = "_sequence_file_set_uuid"
# Column split_sequence_file_set_rows adds: the set's library @id
SRA_LIBRARY_ATID_COL = "_library_atid"
# sra_run.library_construction_protocol placeholders, filled per library
PROTOCOL_FIELDS = ("technology", "feature_types")
DEFAULT_LIBRARY_CONSTRUCTION_PROTOCOL = "{technology}; {feature_types}"


def load_sra_submission_config(path=None) -> dict:
    """Read the submitter config (default: the packaged sra_submission.yaml)."""
    config_path = Path(path) if path else DEFAULT_CONFIG_PATH
    with open(config_path) as fh:
        config = yaml.safe_load(fh) or {}
    organization = config.get("organization") or {}
    missing = [
        f"organization.{key}"
        for key in ("name", "contact", "first", "last")
        if is_empty(organization.get(key))
    ]
    if is_empty(config.get("spuid_namespace")):
        missing.append("spuid_namespace")
    if missing:
        raise ValueError(f"SRA submission config {config_path} is missing: {', '.join(missing)}")
    bioproject = config.setdefault("bioproject", {})
    data_type = bioproject.setdefault("data_type", DEFAULT_BIOPROJECT_DATA_TYPE)
    if data_type not in BIOPROJECT_DATA_TYPES:
        raise ValueError(
            f"SRA submission config {config_path}: bioproject.data_type {data_type!r} is not "
            f"one NCBI accepts: {', '.join(BIOPROJECT_DATA_TYPES)}"
        )
    sra_run = config.get("sra_run") or {}
    config["sra_run"] = sra_run
    template = sra_run.setdefault(
        "library_construction_protocol", DEFAULT_LIBRARY_CONSTRUCTION_PROTOCOL
    )
    try:
        format_library_construction_protocol(template, {})
    except (KeyError, IndexError, ValueError) as err:
        raise ValueError(
            f"SRA submission config {config_path}: sra_run.library_construction_protocol "
            f"{template!r} can only use {{{'}, {'.join(PROTOCOL_FIELDS)}}}: {err}"
        ) from None
    return config


def protocol_template_fields(template) -> list[str]:
    """The {placeholder} names template uses, in order."""
    if is_empty(template):
        return []
    return [name for _, name, _, _ in string.Formatter().parse(str(template)) if name]


def format_library_construction_protocol(template, values: dict) -> str:
    """
    Fill template's {technology} / {feature_types} from values, dropping
    separators an empty value leaves at either end. A missing value, None, NaN
    or pd.NA is blank, never the text "nan".
    """
    if is_empty(template):
        return ""
    filled = {
        field: "" if is_empty(values.get(field)) else _text(values[field])
        for field in PROTOCOL_FIELDS
    }
    return str(template).format(**filled).strip(" ;,")


def default_release_date(today: date | None = None) -> date:
    """One year after today; 29 February falls back to 28 February."""
    today = today or date.today()
    try:
        return today.replace(year=today.year + 1)
    except ValueError:
        return today.replace(year=today.year + 1, day=28)


def biosample_package(organism) -> str:
    """Human.1.0 for Homo sapiens, Model.organism.animal.1.0 for anything else."""
    return HUMAN_PACKAGE if str(organism).strip() == HUMAN_ORGANISM else MODEL_ORGANISM_PACKAGE


def _text(value) -> str:
    return str(value).strip()


def _spuid(parent, namespace, value):
    ET.SubElement(parent, "SPUID", spuid_namespace=namespace).text = _text(value)


def _identifier(parent, namespace, value):
    _spuid(ET.SubElement(parent, "Identifier"), namespace, value)


def _filename_columns(columns) -> list[str]:
    """filename, filename2, ... filenameN in numeric order."""
    names = [col for col in columns if FILENAME_COL_RE.match(col)]
    return sorted(names, key=lambda col: int(FILENAME_COL_RE.match(col).group(1) or 1))


def s3_cloud_url(bucket: str, prefix: str, filename) -> str:
    """s3://{bucket}/{prefix}/{filename}, ignoring stray slashes and an s3:// on bucket."""
    bucket = str(bucket).strip().removeprefix("s3://").strip("/")
    parts = [bucket, str(prefix).strip().strip("/"), _text(filename).lstrip("/")]
    return "s3://" + "/".join(part for part in parts if part)


def _filename_col(n: int) -> str:
    return "filename" if n == 1 else f"filename{n}"


def split_sequence_file_set_rows(
    files_df: pd.DataFrame, sequence_file_set_df: pd.DataFrame
) -> pd.DataFrame:
    """
    One row per SequenceFileSet, for one SRA run each.

    Each SRA_FILE row lists its sets in _sequence_file_set_uuids: a GEX library
    row may hold several, a CRISPR row (already split per set) one. Every set
    becomes its own row with the library row's other values, the set's own files
    from sequence_file_set_df as filename, filename2, …, its uuid in
    SRA_SEQUENCE_FILE_SET_UUID_COL, and the unsuffixed library_ID when
    SRA_LIBRARY_KEY_COL is present. A set listed by two rows is kept once.
    Raises, naming the libraries, when a row has no set or a set has no files,
    since that run would have no SPUID or nothing to upload.
    """
    if files_df is None or files_df.empty:
        return files_df
    sets_by_uuid = {}
    if sequence_file_set_df is not None and not sequence_file_set_df.empty:
        set_filename_cols = _filename_columns(sequence_file_set_df.columns)
        for _, set_row in sequence_file_set_df.iterrows():
            names = [set_row[col] for col in set_filename_cols if not is_empty(set_row[col])]
            sets_by_uuid.setdefault(
                set_row["sequence_file_set_uuid"], (names, set_row.get("library_@id"))
            )

    filename_cols = _filename_columns(files_df.columns)
    rows, seen, problems = [], set(), []
    for _, row in files_df.iterrows():
        library_id = row.get("library_ID")
        uuids = row.get("_sequence_file_set_uuids")
        uuids = [u for u in (uuids if isinstance(uuids, list) else []) if not is_empty(u)]
        if not uuids:
            problems.append(f"{library_id}: no SequenceFileSet")
            continue
        for set_uuid in uuids:
            if set_uuid in seen:
                continue
            seen.add(set_uuid)
            names, library_atid = sets_by_uuid.get(set_uuid, ([], None))
            if not names:
                problems.append(f"{library_id}: SequenceFileSet {set_uuid} has no files")
                continue
            run = row.drop(filename_cols)
            for n, name in enumerate(names, start=1):
                run[_filename_col(n)] = name
            if SRA_LIBRARY_KEY_COL in row.index and not is_empty(row[SRA_LIBRARY_KEY_COL]):
                run["library_ID"] = row[SRA_LIBRARY_KEY_COL]
            run[SRA_SEQUENCE_FILE_SET_UUID_COL] = set_uuid
            run[SRA_LIBRARY_ATID_COL] = library_atid
            rows.append(run)
    if problems:
        raise ValueError(
            "SRA XML needs one SequenceFileSet with files per run: " + "; ".join(problems)
        )
    return pd.DataFrame(rows).reset_index(drop=True)


def _add_description(root, config, release_date, comment):
    org_cfg = config["organization"]
    description = ET.SubElement(root, "Description")
    ET.SubElement(description, "Comment").text = comment
    organization = ET.SubElement(description, "Organization", role="owner", type="institute")
    ET.SubElement(organization, "Name").text = org_cfg["name"]
    contact = ET.SubElement(organization, "Contact", email=org_cfg["contact"])
    name = ET.SubElement(contact, "Name")
    ET.SubElement(name, "First").text = org_cfg["first"]
    ET.SubElement(name, "Last").text = org_cfg["last"]
    ET.SubElement(description, "Hold", release_date=release_date.isoformat())


def _add_bioproject_action(root, config, project):
    namespace = config["spuid_namespace"]
    bp_cfg = config["bioproject"]
    add_data = ET.SubElement(ET.SubElement(root, "Action"), "AddData", target_db="BioProject")
    content = ET.SubElement(ET.SubElement(add_data, "Data", content_type="xml"), "XmlContent")
    project_el = ET.SubElement(content, "Project", schema_version="2.0")
    _spuid(ET.SubElement(project_el, "ProjectID"), namespace, project["spuid"])
    descriptor = ET.SubElement(project_el, "Descriptor")
    ET.SubElement(descriptor, "Title").text = _text(project["title"])
    ET.SubElement(ET.SubElement(descriptor, "Description"), "p").text = _text(
        project["description"]
    )
    submission = ET.SubElement(
        ET.SubElement(project_el, "ProjectType"),
        "ProjectTypeSubmission",
        sample_scope=bp_cfg.get("sample_scope", "eMultiisolate"),
    )
    ET.SubElement(ET.SubElement(submission, "IntendedDataTypeSet"), "DataType").text = bp_cfg.get(
        "data_type", DEFAULT_BIOPROJECT_DATA_TYPE
    )
    _identifier(add_data, namespace, project["spuid"])


def _biosample_spuid(biosample_spuids: dict, sample_name):
    spuid = biosample_spuids.get(sample_name)
    if is_empty(spuid):
        raise ValueError(f"SRA XML has no BioSample SPUID (library uuid) for {sample_name}")
    return spuid


def check_biosample_organisms(biosample_df: pd.DataFrame) -> None:
    """
    Raise, naming every BioSample (sample_name) with no *organism, since
    biosample.xsd requires <Organism>. The flattener runs this before writing
    any output; build_sra_submission_xml runs it again.
    """
    if biosample_df is None or biosample_df.empty or BIOSAMPLE_ID_COL not in biosample_df.columns:
        return
    organisms = (
        biosample_df[BIOSAMPLE_ORGANISM_COL]
        if BIOSAMPLE_ORGANISM_COL in biosample_df.columns
        else pd.Series(None, index=biosample_df.index, dtype=object)
    )
    missing = [
        str(name)
        for name, organism in zip(biosample_df[BIOSAMPLE_ID_COL], organisms, strict=True)
        if not is_empty(name) and is_empty(organism)
    ]
    if missing:
        raise ValueError(
            f"SRA XML: {len(missing)} BioSample(s) have no organism, which NCBI requires: "
            + ", ".join(missing)
        )


def _add_biosample_action(root, namespace, row: pd.Series, spuid, title=None):
    sample_name = row[BIOSAMPLE_ID_COL]
    organism = row.get(BIOSAMPLE_ORGANISM_COL)
    add_data = ET.SubElement(ET.SubElement(root, "Action"), "AddData", target_db="BioSample")
    content = ET.SubElement(ET.SubElement(add_data, "Data", content_type="XML"), "XmlContent")
    biosample = ET.SubElement(content, "BioSample", schema_version="2.0")
    # biosample.xsd order: SampleId, Descriptor, Organism, Package, Attributes
    _spuid(ET.SubElement(biosample, "SampleId"), namespace, spuid)
    title = sample_name if is_empty(title) else title
    ET.SubElement(ET.SubElement(biosample, "Descriptor"), "Title").text = _text(title)
    ET.SubElement(ET.SubElement(biosample, "Organism"), "OrganismName").text = _text(organism)
    ET.SubElement(biosample, "Package").text = biosample_package(organism)
    attributes = ET.SubElement(biosample, "Attributes")
    # The SPUID is a uuid, so the readable CRO group name goes in as sample_name
    ET.SubElement(attributes, "Attribute", attribute_name="sample_name").text = _text(sample_name)
    for col, value in row.items():
        if col in (BIOSAMPLE_ID_COL, BIOSAMPLE_ORGANISM_COL) or is_empty(value):
            continue
        ET.SubElement(attributes, "Attribute", attribute_name=col.lstrip("*")).text = _text(value)
    _identifier(add_data, namespace, spuid)


def _add_files_action(
    root,
    namespace,
    project_spuid,
    biosample_spuid,
    row: pd.Series,
    filename_cols,
    s3_location,
    protocol=None,
):
    run_spuid = row.get(SRA_SEQUENCE_FILE_SET_UUID_COL)
    if is_empty(run_spuid):
        raise ValueError(f"SRA XML has no run SPUID (SequenceFileSet uuid) for {row['library_ID']}")
    add_files = ET.SubElement(ET.SubElement(root, "Action"), "AddFiles", target_db="SRA")
    for col in filename_cols:
        if is_empty(row.get(col)):
            continue
        cloud_url = s3_cloud_url(*s3_location, row[col])
        file_el = ET.SubElement(add_files, "File", cloud_url=cloud_url)
        ET.SubElement(file_el, "DataType").text = SRA_FILE_DATA_TYPE
    for col, names in SRA_FILE_ATTRIBUTE_MAP.items():
        value = row.get(col)
        # A blank design_description falls back to the config-built protocol
        if col == "design_description" and is_empty(value):
            value = protocol
        if is_empty(value):
            continue
        text = _text(value)
        # SRA's controlled vocabulary spells layouts PAIRED / SINGLE
        if col == "library_layout":
            text = text.upper()
        for name in (names,) if isinstance(names, str) else names:
            ET.SubElement(add_files, "Attribute", name=name).text = text
    for target, spuid in (("BioProject", project_spuid), ("BioSample", biosample_spuid)):
        ref = ET.SubElement(add_files, "AttributeRefId", name=target)
        _spuid(ET.SubElement(ref, "RefId"), namespace, spuid)
    _identifier(add_files, namespace, run_spuid)


def build_sra_submission_xml(
    biosample_df: pd.DataFrame,
    files_df: pd.DataFrame,
    *,
    config: dict,
    project: dict,
    release_date: date,
    s3_prefix: str,
    biosample_spuids: dict,
    biosample_titles: dict | None = None,
    library_protocols: dict | None = None,
    s3_bucket: str = DEFAULT_S3_BUCKET,
    include_bioproject: bool = True,
) -> ET.ElementTree:
    """
    The <Submission> tree for one SRA set.

    project holds the BioProject's spuid, title and description. When
    include_bioproject is False the project is only referenced by SPUID.
    biosample_spuids maps each sample_name (CRO group) to its BioSample SPUID,
    the group's GEX library uuid (ATAC without GEX). files_df has one row per
    run, as split_sequence_file_set_rows makes it, and each run's SPUID is its
    SequenceFileSet uuid. A missing one raises. biosample_titles maps each
    sample_name to its <Descriptor><Title>; a group without one uses its name.
    library_protocols maps a library @id (SRA_LIBRARY_ATID_COL) to the run's
    library_construction_protocol, used where design_description is blank.
    Each SRA file is a <File cloud_url="s3://{s3_bucket}/{s3_prefix}/{filename}">.
    """
    namespace = config["spuid_namespace"]
    root = ET.Element("Submission")
    comment = "BP(1.0)+BS(1.0)+SRA" if include_bioproject else "BS(1.0)+SRA"
    _add_description(root, config, release_date, comment)
    if include_bioproject:
        _add_bioproject_action(root, config, project)

    check_biosample_organisms(biosample_df)
    if biosample_df is not None and BIOSAMPLE_ID_COL in biosample_df.columns:
        for _, row in biosample_df.iterrows():
            if not is_empty(row[BIOSAMPLE_ID_COL]):
                spuid = _biosample_spuid(biosample_spuids, row[BIOSAMPLE_ID_COL])
                title = (biosample_titles or {}).get(row[BIOSAMPLE_ID_COL])
                _add_biosample_action(root, namespace, row, spuid, title)

    if files_df is not None and "library_ID" in files_df.columns:
        filename_cols = _filename_columns(files_df.columns)
        for _, row in files_df.iterrows():
            if not is_empty(row["library_ID"]):
                _add_files_action(
                    root,
                    namespace,
                    project["spuid"],
                    _biosample_spuid(biosample_spuids, row.get("sample_name")),
                    row,
                    filename_cols,
                    (s3_bucket, s3_prefix),
                    protocol=(library_protocols or {}).get(row.get(SRA_LIBRARY_ATID_COL)),
                )

    tree = ET.ElementTree(root)
    ET.indent(tree)
    return tree


def bioproject_from_matrix_file_set(matrix_file_set: dict) -> dict:
    """
    BioProject spuid/title/description from a MatrixFileSet: title is its
    submitter_comment, description its description, spuid its uuid. Raises when
    either text field is empty, since NCBI requires both.
    """
    matrix_file_set = matrix_file_set or {}
    title = matrix_file_set.get("submitter_comment")
    description = matrix_file_set.get("description")
    missing = [
        field
        for field, value in (("submitter_comment", title), ("description", description))
        if is_empty(value)
    ]
    if missing:
        raise ValueError(
            f"SRA XML needs the MatrixFileSet's {' and '.join(missing)} for the BioProject "
            f"title and description; MatrixFileSet {matrix_file_set.get('uuid')} has none"
        )
    return {"spuid": matrix_file_set["uuid"], "title": title, "description": description}


def write_sra_submission_xml(tree: ET.ElementTree, path) -> None:
    tree.write(path, encoding="utf-8", xml_declaration=True)
