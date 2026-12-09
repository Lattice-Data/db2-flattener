"""
SRA submission XML (BioProject + BioSample + SRA files) built from the SRA sheets.

Follows NCBI's sra.submission.bs.bp.run.xml sample:
https://github.com/ncbi/submission-schema/blob/master/sra/samples/sra.submission.bs.bp.run.xml

One XML per SRA set, from the same sra_biosample_set{N} / sra_file_set{N}
frames the TSVs are written from. Only set 1 creates the BioProject; later sets
point at it by SPUID, so a multi-set order registers one project.
"""

import re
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
    "design_description": "library_construction_protocol",
}
SRA_FILE_DATA_TYPE = "sra-run-fastq"
DEFAULT_S3_BUCKET = "submissions-bcp-sra"
FILENAME_COL_RE = re.compile(r"^filename(\d*)$")
# Hidden SRA_FILE column: the library_ID before CRISPR's .1, .2, … per-set suffix
SRA_LIBRARY_KEY_COL = "_sra_library_id"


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
    config.setdefault("bioproject", {})
    return config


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


def merge_library_rows(files_df: pd.DataFrame) -> pd.DataFrame:
    """
    One row per library: rows sharing SRA_LIBRARY_KEY_COL (a CRISPR library split
    into one row per SequenceFileSet) become one row. That row keeps the first
    row's other values, takes back the unsuffixed library_ID, and lists every
    row's files in order as filename, filename2, …. Other rows pass through as
    they are.
    """
    if files_df is None or files_df.empty or SRA_LIBRARY_KEY_COL not in files_df.columns:
        return files_df
    # A row with no key is its own library
    keys = files_df[SRA_LIBRARY_KEY_COL].astype(object)
    keys = keys.where(
        keys.notna(), pd.Series(files_df.index, index=files_df.index).map("_row{}".format)
    )
    if not keys.duplicated().any():
        return files_df

    filename_cols = _filename_columns(files_df.columns)
    rows = []
    for _, group in files_df.groupby(keys, sort=False):
        row = group.iloc[0].copy()
        if len(group) > 1:
            names = [
                name
                for _, part in group.iterrows()
                for name in (part[col] for col in filename_cols)
                if not is_empty(name)
            ]
            row = row.drop(filename_cols)
            for n, name in enumerate(names, start=1):
                row[_filename_col(n)] = name
            row["library_ID"] = row[SRA_LIBRARY_KEY_COL]
        rows.append(row)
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
        "data_type", "transcriptome or gene expression"
    )
    _identifier(add_data, namespace, project["spuid"])


def _add_biosample_action(root, namespace, row: pd.Series):
    sample_name = row[BIOSAMPLE_ID_COL]
    organism = row.get(BIOSAMPLE_ORGANISM_COL)
    add_data = ET.SubElement(ET.SubElement(root, "Action"), "AddData", target_db="BioSample")
    content = ET.SubElement(ET.SubElement(add_data, "Data", content_type="XML"), "XmlContent")
    biosample = ET.SubElement(content, "BioSample", schema_version="2.0")
    _spuid(ET.SubElement(biosample, "SampleId"), namespace, sample_name)
    if not is_empty(organism):
        ET.SubElement(ET.SubElement(biosample, "Organism"), "OrganismName").text = _text(organism)
    ET.SubElement(biosample, "Package").text = biosample_package(organism)
    attributes = ET.SubElement(biosample, "Attributes")
    for col, value in row.items():
        if col in (BIOSAMPLE_ID_COL, BIOSAMPLE_ORGANISM_COL) or is_empty(value):
            continue
        ET.SubElement(attributes, "Attribute", attribute_name=col.lstrip("*")).text = _text(value)
    _identifier(add_data, namespace, sample_name)


def _add_files_action(root, namespace, project_spuid, row: pd.Series, filename_cols, s3_location):
    add_files = ET.SubElement(ET.SubElement(root, "Action"), "AddFiles", target_db="SRA")
    for col in filename_cols:
        if is_empty(row.get(col)):
            continue
        cloud_url = s3_cloud_url(*s3_location, row[col])
        file_el = ET.SubElement(add_files, "File", cloud_url=cloud_url)
        ET.SubElement(file_el, "DataType").text = SRA_FILE_DATA_TYPE
    for col, name in SRA_FILE_ATTRIBUTE_MAP.items():
        value = row.get(col)
        if is_empty(value):
            continue
        text = _text(value)
        # SRA's controlled vocabulary spells layouts PAIRED / SINGLE
        if name == "library_layout":
            text = text.upper()
        ET.SubElement(add_files, "Attribute", name=name).text = text
    for target, spuid in (("BioProject", project_spuid), ("BioSample", row.get("sample_name"))):
        if is_empty(spuid):
            continue
        ref = ET.SubElement(add_files, "AttributeRefId", name=target)
        _spuid(ET.SubElement(ref, "RefId"), namespace, spuid)
    _identifier(add_files, namespace, row["library_ID"])


def build_sra_submission_xml(
    biosample_df: pd.DataFrame,
    files_df: pd.DataFrame,
    *,
    config: dict,
    project: dict,
    release_date: date,
    s3_prefix: str,
    s3_bucket: str = DEFAULT_S3_BUCKET,
    include_bioproject: bool = True,
) -> ET.ElementTree:
    """
    The <Submission> tree for one SRA set.

    project holds the BioProject's spuid, title and description. When
    include_bioproject is False the project is only referenced by SPUID.
    Each SRA file is a <File cloud_url="s3://{s3_bucket}/{s3_prefix}/{filename}">.
    """
    namespace = config["spuid_namespace"]
    root = ET.Element("Submission")
    comment = "BP(1.0)+BS(1.0)+SRA" if include_bioproject else "BS(1.0)+SRA"
    _add_description(root, config, release_date, comment)
    if include_bioproject:
        _add_bioproject_action(root, config, project)

    if biosample_df is not None and BIOSAMPLE_ID_COL in biosample_df.columns:
        for _, row in biosample_df.iterrows():
            if not is_empty(row[BIOSAMPLE_ID_COL]):
                _add_biosample_action(root, namespace, row)

    if files_df is not None and "library_ID" in files_df.columns:
        filename_cols = _filename_columns(files_df.columns)
        for _, row in files_df.iterrows():
            if not is_empty(row["library_ID"]):
                _add_files_action(
                    root, namespace, project["spuid"], row, filename_cols, (s3_bucket, s3_prefix)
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
