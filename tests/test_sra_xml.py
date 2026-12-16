"""SRA submission XML built from the SRA biosample and file sheets."""

import re
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import pandas as pd
import pytest

from db2_flattener.flatten.flattener import DB2Flattener
from db2_flattener.flatten.sra_xml import (
    DEFAULT_CONFIG_PATH,
    PLACEHOLDER_BIOPROJECT_TEXT,
    bioproject_from_config,
    bioproject_organism,
    biosample_package,
    build_sra_submission_xml,
    check_biosample_organisms,
    default_release_date,
    format_sra_run_template,
    load_sra_submission_config,
    s3_cloud_url,
    split_sequence_file_set_rows,
)
from db2_flattener.utils import is_empty

RELEASE = date(2027, 12, 9)
PROJECT = {
    "spuid": "mfs-uuid",
    "title": "Liver CRISPRi screen",
    "description": "Mouse liver.",
    "organism": "Mus musculus",
}
# BioSample SPUID per CRO group: its GEX library's uuid
BIOSAMPLE_SPUIDS = {"S1": "s1-gex-uuid", "S2": "s2-gex-uuid"}


def config():
    """The packaged config without its bioproject.accession, which a submitter may fill in."""
    cfg = load_sra_submission_config()
    cfg["bioproject"]["accession"] = None
    return cfg


def filled_config_path(tmp_path, accession=None):
    """
    The packaged config with a BioProject title and description filled in, and
    bioproject.accession set to accession (blank by default, whatever the
    packaged file holds).
    """
    # beside tmp_path, so tests that check tmp_path stays empty still can
    path = tmp_path.parent / f"{tmp_path.name}_sra_filled.yaml"
    text = DEFAULT_CONFIG_PATH.read_text()
    for field, value in (("title", "T"), ("description", "D")):
        text = text.replace(f'"{PLACEHOLDER_BIOPROJECT_TEXT[field]}"', value)
    text = re.sub(r"(?m)^  accession:.*$", f"  accession: {accession or ''}", text)
    path.write_text(text)
    return path


def biosample_df():
    return pd.DataFrame(
        {
            "sample_name": ["S1", "S2"],
            "library_id": ["S1_GEX", "S2_GEX"],
            "*organism": ["Homo sapiens", "Mus musculus"],
            "*tissue": ["liver", None],
        }
    )


def files_df():
    return pd.DataFrame(
        {
            "sample_name": ["S1", "S2"],
            "library_ID": ["S1_GEX", "S2_GEX"],
            "library_strategy": ["RNA-Seq", "RNA-Seq"],
            "library_source": ["TRANSCRIPTOMIC SINGLE CELL"] * 2,
            "library_selection": ["cDNA", "cDNA"],
            "library_layout": ["paired", "paired"],
            "platform": ["ILLUMINA", "ILLUMINA"],
            "instrument_model": ["Illumina NovaSeq X", "Illumina NovaSeq X"],
            "title": ["S1 title", "S2 title"],
            "design_description": ["10x 3' v3", ""],
            "filename2": ["s1_R2.fastq.gz", "s2_R2.fastq.gz"],
            "filename": ["s1_R1.fastq.gz", "s2_R1.fastq.gz"],
            "filename10": ["s1_I10.fastq.gz", None],
            "_sequence_file_set_uuid": ["s1-set", "s2-set"],
        }
    )


def build(include_bioproject=True):
    return build_sra_submission_xml(
        biosample_df(),
        files_df(),
        config=config(),
        project=PROJECT,
        release_date=RELEASE,
        s3_prefix="orders/AN1/fastq",
        biosample_spuids=BIOSAMPLE_SPUIDS,
        biosample_titles={"S1": "S1; pooled; CRISPR interference screen"},
        include_bioproject=include_bioproject,
    ).getroot()


def test_packaged_config_fills_description():
    root = build()
    org = root.find("Description/Organization")
    assert org.get("role") == "owner" and org.get("type") == "institute"
    assert org.findtext("Name") == (
        "Lattice, Department of Biomedical Data Science, Stanford University"
    )
    assert org.find("Contact").get("email") == "lattice-ncbi@stanford.edu"
    assert org.findtext("Contact/Name/First") == "Lattice"
    assert org.findtext("Contact/Name/Last") == "Info"
    assert root.find("Description/Hold").get("release_date") == "2027-12-09"
    assert root.findtext("Description/Comment") == "BP(1.0)+BS(1.0)+SRA"


def test_action_order_is_bioproject_biosamples_then_files():
    targets = [
        (child.tag, child.get("target_db"))
        for action in build().findall("Action")
        for child in action
    ]
    assert targets == [
        ("AddData", "BioProject"),
        ("AddData", "BioSample"),
        ("AddData", "BioSample"),
        ("AddFiles", "SRA"),
        ("AddFiles", "SRA"),
    ]


def test_bioproject_title_and_description():
    project = build().find("Action/AddData[@target_db='BioProject']/Data/XmlContent/Project")
    assert project.findtext("ProjectID/SPUID") == "mfs-uuid"
    assert project.find("ProjectID/SPUID").get("spuid_namespace") == "Lattice"
    assert project.findtext("Descriptor/Title") == "Liver CRISPRi screen"
    assert project.findtext("Descriptor/Description/p") == "Mouse liver."
    data_type = "ProjectType/ProjectTypeSubmission/IntendedDataTypeSet/DataType"
    assert project.findtext(data_type) == "raw sequence reads"
    submission = project.find("ProjectType/ProjectTypeSubmission")
    assert submission.get("sample_scope") == "eMultiisolate"
    # bioproject.xsd order: Organism before IntendedDataTypeSet
    assert [child.tag for child in submission] == ["Organism", "IntendedDataTypeSet"]
    assert submission.findtext("Organism/OrganismName") == "Mus musculus"


def test_later_sets_reference_bioproject_without_creating_it():
    root = build(include_bioproject=False)
    assert root.find("Action/AddData[@target_db='BioProject']") is None
    assert root.findtext("Description/Comment") == "BS(1.0)+SRA"
    ref = root.find("Action/AddFiles/AttributeRefId[@name='BioProject']/RefId/SPUID")
    assert ref.text == "mfs-uuid"


def test_biosample_package_attributes_and_identifier():
    samples = build().findall("Action/AddData[@target_db='BioSample']")
    human = samples[0].find("Data/XmlContent/BioSample")
    assert human.findtext("SampleId/SPUID") == "s1-gex-uuid"
    assert human.findtext("Descriptor/Title") == "S1; pooled; CRISPR interference screen"
    # biosample.xsd order
    assert [child.tag for child in human] == [
        "SampleId",
        "Descriptor",
        "Organism",
        "Package",
        "Attributes",
    ]
    assert human.findtext("Organism/OrganismName") == "Homo sapiens"
    assert human.findtext("Package") == "Human.1.0"
    attrs = {a.get("attribute_name"): a.text for a in human.findall("Attributes/Attribute")}
    assert attrs == {"sample_name": "S1", "library_id": "S1_GEX", "tissue": "liver"}
    assert samples[0].findtext("Identifier/SPUID") == "s1-gex-uuid"

    mouse = samples[1].find("Data/XmlContent/BioSample")
    assert mouse.findtext("Package") == "Model.organism.animal.1.0"
    # no title given: the group name
    assert mouse.findtext("Descriptor/Title") == "S2"
    # empty cells are left out rather than written blank
    assert "tissue" not in {a.get("attribute_name") for a in mouse.findall("Attributes/Attribute")}


def test_sra_files_attributes_and_refs():
    first = build().findall("Action/AddFiles")[0]
    assert [f.get("cloud_url") for f in first.findall("File")] == [
        "s3://submissions-bcp-sra/orders/AN1/fastq/s1_R1.fastq.gz",
        "s3://submissions-bcp-sra/orders/AN1/fastq/s1_R2.fastq.gz",
        "s3://submissions-bcp-sra/orders/AN1/fastq/s1_I10.fastq.gz",
    ]
    assert {f.findtext("DataType") for f in first.findall("File")} == {"sra-run-fastq"}
    attrs = {a.get("name"): a.text for a in first.findall("Attribute")}
    assert attrs == {
        "instrument_model": "Illumina NovaSeq X",
        "library_name": "S1_GEX",
        "title": "S1 title",
        "library_strategy": "RNA-Seq",
        "library_source": "TRANSCRIPTOMIC SINGLE CELL",
        "library_selection": "cDNA",
        "library_layout": "PAIRED",
        # No run_texts, so no library_construction_protocol
        "design_description": "10x 3' v3",
    }
    assert first.findtext("AttributeRefId[@name='BioSample']/RefId/SPUID") == "s1-gex-uuid"
    assert first.findtext("Identifier/SPUID") == "s1-set"

    second = build().findall("Action/AddFiles")[1]
    assert len(second.findall("File")) == 2
    second_names = {a.get("name") for a in second.findall("Attribute")}
    assert "library_construction_protocol" not in second_names
    assert "design_description" not in second_names


def test_default_release_date_is_one_year_out():
    assert default_release_date(date(2026, 12, 9)) == date(2027, 12, 9)
    assert default_release_date(date(2028, 2, 29)) == date(2029, 2, 28)


def test_biosample_package_by_organism():
    assert biosample_package("Homo sapiens") == "Human.1.0"
    assert biosample_package("Mus musculus") == "Model.organism.animal.1.0"


def test_bioproject_title_and_description_come_from_config(tmp_path, capsys):
    cfg = load_sra_submission_config(filled_config_path(tmp_path))
    # the MatrixFileSet's own text fields are not used, only its uuid
    mfs = {"uuid": "u1", "submitter_comment": "MFS title", "description": "MFS description"}
    assert bioproject_from_config(cfg, mfs) == {"spuid": "u1", "title": "T", "description": "D"}
    assert "WARNING" not in capsys.readouterr().out


def test_packaged_dummy_bioproject_text_warns(capsys):
    project = bioproject_from_config(config(), {"uuid": "u1"})
    assert project["title"] == PLACEHOLDER_BIOPROJECT_TEXT["title"]
    assert project["description"] == PLACEHOLDER_BIOPROJECT_TEXT["description"]
    out = capsys.readouterr().out
    assert "====WARNING==== SRA XML BioProject bioproject.title and bioproject.description" in out
    # only the field still holding the dummy is named
    cfg = config()
    cfg["bioproject"]["title"] = "Real title"
    bioproject_from_config(cfg, {"uuid": "u1"})
    assert "BioProject bioproject.description still" in capsys.readouterr().out


def base_config_text():
    return (
        "organization:\n  name: Org\n  contact: a@b.org\n  first: A\n  last: B\n"
        "spuid_namespace: NS\n"
    )


@pytest.mark.parametrize(
    ("value", "expected"),
    [("", None), ("PRJNA123456", "PRJNA123456"), ("' PRJEB42 '", "PRJEB42"), ("PRJDB7", "PRJDB7")],
)
def test_config_bioproject_accession(tmp_path, value, expected):
    path = tmp_path / "sra.yaml"
    path.write_text(base_config_text() + f"bioproject:\n  accession: {value}\n")
    assert load_sra_submission_config(path)["bioproject"]["accession"] == expected


@pytest.mark.parametrize("value", ["SAMN123", "PRJNA", "prjna123", "PRJNA12x"])
def test_config_rejects_a_malformed_bioproject_accession(tmp_path, value):
    path = tmp_path / "sra.yaml"
    path.write_text(base_config_text() + f"bioproject:\n  accession: {value}\n")
    with pytest.raises(ValueError, match="is not a BioProject accession"):
        load_sra_submission_config(path)


def test_bioproject_accession_skips_title_and_description(capsys):
    cfg = config()
    cfg["bioproject"].update(accession="PRJNA123456", title="", description=None)
    assert bioproject_from_config(cfg, {"uuid": "u1"}) == {
        "spuid": "u1",
        "accession": "PRJNA123456",
    }
    out = capsys.readouterr().out
    assert "using existing BioProject PRJNA123456" in out
    assert "WARNING" not in out


def test_existing_bioproject_is_referenced_by_accession_not_created():
    root = build_sra_submission_xml(
        biosample_df(),
        files_df(),
        config=config(),
        project={"spuid": "mfs-uuid", "accession": "PRJNA123456"},
        release_date=RELEASE,
        s3_prefix="p",
        biosample_spuids=BIOSAMPLE_SPUIDS,
    ).getroot()
    assert root.find("Action/AddData[@target_db='BioProject']") is None
    assert root.findtext("Description/Comment") == "BS(1.0)+SRA"
    runs = root.findall("Action/AddFiles")
    assert runs
    for run in runs:
        bp_ref = run.find("AttributeRefId[@name='BioProject']/RefId")
        assert bp_ref.find("SPUID") is None
        assert bp_ref.find("PrimaryId").get("db") == "BioProject"
        assert bp_ref.findtext("PrimaryId") == "PRJNA123456"
        # BioSamples are still created here, so referenced by SPUID
        assert run.find("AttributeRefId[@name='BioSample']/RefId/SPUID") is not None


def test_flatten_with_bioproject_accession_skips_the_organism_check(tmp_path, monkeypatch):
    """A mixed-species order stops an eMultiisolate BioProject, but not an existing one."""
    flattener = mixed_species_flattener(tmp_path, monkeypatch)
    path = filled_config_path(tmp_path, accession="PRJNA123456")

    def no_organism(*args, **kwargs):
        raise AssertionError("bioproject_organism called for an existing BioProject")

    class ReachedOutput(Exception):
        pass

    def stop(self, *args, **kwargs):
        raise ReachedOutput

    monkeypatch.setattr("db2_flattener.flatten.flattener.bioproject_organism", no_organism)
    # The organism check runs before any output folder; reaching one means it passed
    monkeypatch.setattr(Path, "mkdir", stop)
    with pytest.raises(ReachedOutput):
        flattener.flatten_matrix_file_set(
            "u", biohub_version="v1", sra_xml=True, s3_prefix="p", sra_xml_config=path
        )


def test_blank_bioproject_text_stops_the_run():
    cfg = config()
    cfg["bioproject"]["title"] = ""
    cfg["bioproject"]["description"] = None
    with pytest.raises(
        ValueError, match="needs bioproject.title and bioproject.description in the SRA"
    ):
        bioproject_from_config(cfg, {"uuid": "u1"})
    cfg["bioproject"]["title"] = "T"
    with pytest.raises(ValueError, match="needs bioproject.description in"):
        bioproject_from_config(cfg, {"uuid": "u1"})


def test_config_override_and_missing_keys(tmp_path):
    path = tmp_path / "sra.yaml"
    path.write_text(
        "organization:\n  name: Org\n  contact: a@b.org\n  first: A\n  last: B\n"
        "spuid_namespace: NS\n"
    )
    assert load_sra_submission_config(path)["spuid_namespace"] == "NS"
    path.write_text("organization:\n  name: Org\n")
    with pytest.raises(ValueError, match="organization.contact"):
        load_sra_submission_config(path)


def test_config_data_type_must_be_one_ncbi_accepts(tmp_path):
    path = tmp_path / "sra.yaml"
    base = (
        "organization:\n  name: Org\n  contact: a@b.org\n  first: A\n  last: B\n"
        "spuid_namespace: NS\n"
    )
    path.write_text(base)
    assert load_sra_submission_config(path)["bioproject"]["data_type"] == "raw sequence reads"
    path.write_text(base + "bioproject:\n  data_type: transcriptome\n")
    assert load_sra_submission_config(path)["bioproject"]["data_type"] == "transcriptome"
    path.write_text(base + "bioproject:\n  data_type: transcriptome or gene expression\n")
    with pytest.raises(ValueError, match="not one NCBI accepts"):
        load_sra_submission_config(path)


def test_config_protocol_template_defaults_and_rejects_unknown_fields(tmp_path):
    path = tmp_path / "sra.yaml"
    base = (
        "organization:\n  name: Org\n  contact: a@b.org\n  first: A\n  last: B\n"
        "spuid_namespace: NS\n"
    )
    path.write_text(base)
    assert load_sra_submission_config(path)["sra_run"] == {
        "design_description": (
            "{feature_types} library; {genetic_modification_strategy}; {experimental_condition}"
        ),
        "library_construction_protocol": "{technology}; {feature_types}",
    }
    path.write_text(base + "sra_run:\n  library_construction_protocol: '{technology}'\n")
    sra_run = load_sra_submission_config(path)["sra_run"]
    assert sra_run["library_construction_protocol"] == "{technology}"
    # the other key keeps its default
    assert sra_run["design_description"].startswith("{feature_types} library")
    for key in ("library_construction_protocol", "design_description"):
        path.write_text(base + f"sra_run:\n  {key}: '{{chemistry}}'\n")
        with pytest.raises(ValueError, match=f"sra_run.{key} .* can only use"):
            load_sra_submission_config(path)


@pytest.mark.parametrize(
    "values, expected",
    [
        (
            {"technology": "10x flex v1", "feature_types": "Gene Expression"},
            "10x flex v1; Gene Expression",
        ),
        ({"feature_types": "Gene Expression"}, "Gene Expression"),
        ({"technology": "10x flex v1"}, "10x flex v1"),
        ({}, ""),
        # NaN (pandas' fill for a missing cell) and pd.NA are blank, not "nan"
        ({"technology": float("nan"), "feature_types": "Gene Expression"}, "Gene Expression"),
        ({"technology": pd.NA, "feature_types": "Gene Expression"}, "Gene Expression"),
    ],
)
def test_format_protocol_drops_separators_of_missing_values(values, expected):
    assert format_sra_run_template("{technology}; {feature_types}", values) == expected


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        (
            {
                "feature_types": "CRISPR Guide Capture",
                "genetic_modification_strategy": "CRISPR interference screen",
                "experimental_condition": "IFNg; untreated",
            },
            "CRISPR Guide Capture library; CRISPR interference screen; IFNg; untreated",
        ),
        # a blank middle value leaves no "; ;"
        (
            {"feature_types": "Gene Expression", "experimental_condition": "IFNg"},
            "Gene Expression library; IFNg",
        ),
        ({"feature_types": "Gene Expression"}, "Gene Expression library"),
    ],
)
def test_design_description_template_drops_blank_middle_values(values, expected):
    template = "{feature_types} library; {genetic_modification_strategy}; {experimental_condition}"
    assert format_sra_run_template(template, values) == expected


def test_design_description_wins_over_protocol():
    root = build_sra_submission_xml(
        biosample_df(),
        files_df().assign(_library_atid=["/libs/s1/", "/libs/s2/"]),
        config=config(),
        project=PROJECT,
        release_date=RELEASE,
        s3_prefix="p",
        biosample_spuids=BIOSAMPLE_SPUIDS,
        run_texts={
            atid: {"design_description": "design", "library_construction_protocol": "protocol"}
            for atid in ("/libs/s1/", "/libs/s2/")
        },
    ).getroot()

    def texts(name):
        return [
            run.findtext(f"Attribute[@name='{name}']") for run in root.findall("Action/AddFiles")
        ]

    # S1 has a TSV design_description, S2's is blank; it overrides only design_description
    assert texts("design_description") == ["10x 3' v3", "design"]
    assert texts("library_construction_protocol") == ["protocol", "protocol"]
    # library_construction_protocol follows design_description
    names = [a.get("name") for a in root.find("Action/AddFiles").findall("Attribute")]
    assert names[-2:] == ["design_description", "library_construction_protocol"]


TEMPLATES = {
    "design_description": (
        "{feature_types} library; {genetic_modification_strategy}; {experimental_condition}"
    ),
    "library_construction_protocol": "{technology}; {feature_types}",
}


def test_sra_run_texts_per_library():
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame(
        [
            {
                **library_row("G1", "g1-gex", ["Gene Expression"]),
                "droplet_based_libraries_library_construction_technology_term_name": "10x flex v1",
            },
            # same library on a second raw matrix file
            {
                **library_row("G1", "g1-gex", ["Gene Expression"]),
                "droplet_based_libraries_library_construction_technology_term_name": "10x flex v1",
            },
            {
                **library_row("G1", "g1-cri", ["CRISPR Guide Capture"]),
                "droplet_based_libraries_library_construction_technology_term_name": "10x flex v1",
            },
        ]
    )
    main_df["genetic_modifications_strategy"] = "interference screen"
    main_df["experimental_conditions_summary"] = ["IFNg", "untreated", "IFNg"]
    texts = flattener._sra_run_texts(main_df, TEMPLATES)
    assert texts == {
        # conditions gathered from both of the library's rows
        "/droplet_based_libraries/g1-gex/": {
            "design_description": (
                "Gene Expression library; CRISPR interference screen; IFNg; untreated"
            ),
            "library_construction_protocol": "10x flex v1; Gene Expression",
        },
        "/droplet_based_libraries/g1-cri/": {
            "design_description": "CRISPR Guide Capture library; CRISPR interference screen; IFNg",
            "library_construction_protocol": "10x flex v1; CRISPR Guide Capture",
        },
    }


def test_biosample_needs_organism():
    bio = biosample_df().assign(**{"*organism": ["Homo sapiens", None]})
    with pytest.raises(ValueError, match="1 BioSample\\(s\\) have no organism.*: S2$"):
        build_sra_submission_xml(
            bio,
            files_df(),
            config=config(),
            project=PROJECT,
            release_date=RELEASE,
            s3_prefix="p",
            biosample_spuids=BIOSAMPLE_SPUIDS,
        )


def test_write_sra_chunked_outputs_writes_xml_per_set(tmp_path):
    flattener = DB2Flattener.__new__(DB2Flattener)
    real_chunk = flattener._chunk_sra_by_sample_name
    flattener._chunk_sra_by_sample_name = lambda df: real_chunk(df, max_bytes=100)
    files = files_df().assign(file_size=[60, 60], _sequence_file_set_uuids=[["s1-set"], ["s2-set"]])
    sra_xml = {
        "config": config(),
        "project": PROJECT,
        "release_date": RELEASE,
        "s3_bucket": "my-bucket",
        "s3_prefix": "p",
        "biosample_spuids": BIOSAMPLE_SPUIDS,
        "sequence_file_sets": pd.DataFrame(
            {
                "sequence_file_set_uuid": ["s1-set", "s2-set"],
                "filename": ["s1_R1.fastq.gz", "s2_R1.fastq.gz"],
                "filename2": ["s1_R2.fastq.gz", "s2_R2.fastq.gz"],
            }
        ),
    }

    flattener._write_sra_chunked_outputs(tmp_path, files, biosample_df(), sra_xml=sra_xml)

    set1 = ET.parse(tmp_path / "set1" / "submission.xml").getroot()
    set2 = ET.parse(tmp_path / "set2" / "submission.xml").getroot()
    assert set1.find("Action/AddData[@target_db='BioProject']") is not None
    assert set2.find("Action/AddData[@target_db='BioProject']") is None
    assert [
        s.text for s in set1.findall("Action/AddData/Data/XmlContent/BioSample/SampleId/SPUID")
    ] == ["s1-gex-uuid"]
    assert [s.text for s in set2.findall("Action/AddFiles/Identifier/SPUID")] == ["s2-set"]
    assert (tmp_path / "set1" / "submission.xml").read_text().startswith("<?xml")
    assert set2.find("Action/AddFiles/File").get("cloud_url") == "s3://my-bucket/p/s2_R1.fastq.gz"


def test_write_sra_chunked_outputs_skips_xml_by_default(tmp_path):
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener._write_sra_chunked_outputs(tmp_path, files_df(), biosample_df())
    assert not list(tmp_path.rglob("*.xml"))


@pytest.mark.parametrize(
    "bucket, prefix",
    [
        ("submissions-bcp-sra", "a/b"),
        ("s3://submissions-bcp-sra/", "/a/b/"),
        ("submissions-bcp-sra", " a/b "),
    ],
)
def test_s3_cloud_url_ignores_stray_slashes(bucket, prefix):
    assert s3_cloud_url(bucket, prefix, "f.fastq.gz") == "s3://submissions-bcp-sra/a/b/f.fastq.gz"


def test_flatten_refuses_sra_xml_without_s3_prefix():
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener.gatherer = type("G", (), {"gather_complete_library_data": lambda self, u: {"x": 1}})()
    for check in (
        "_enforce_no_deleted_objects",
        "_enforce_unique_geo_file_names",
        "_validate_genetic_modification_aliases",
        "_print_audit_category_counts",
        "_enforce_audit_policy",
        "_attach_plate_library_id",
        "_refuse_multiome_libraries",
        "_refuse_atac_libraries",
    ):
        setattr(flattener, check, lambda *a, **k: None)
    flattener._collect_audit_category_counts = lambda data: {}
    flattener.create_dataframe = lambda data: (pd.DataFrame({"a": [1]}), None)
    with pytest.raises(ValueError, match="s3_prefix"):
        flattener.flatten_matrix_file_set("u", biohub_version="v1", sra_xml=True)


def crispr_split_files():
    """SRA_FILE as built: GEX one row, CRI split into .1/.2 per SequenceFileSet."""
    return pd.DataFrame(
        {
            "sample_name": ["S1", "S1", "S1"],
            "library_ID": ["S1_GEX", "S1_CRI.1", "S1_CRI.2"],
            "library_strategy": ["RNA-Seq", "OTHER", "OTHER"],
            "options": ["", "--ignoreNames", "--ignoreNames"],
            "filename": ["gex_R1.fastq.gz", "cri1_R1.fastq.gz", "cri2_R1.fastq.gz"],
            "filename2": ["gex_R2.fastq.gz", "cri1_R2.fastq.gz", "cri2_R2.fastq.gz"],
            "filename3": ["gex_I1.fastq.gz", None, None],
            "file_size": [10, 20, 30],
            "_sequence_file_set_uuids": [["g1", "g2"], ["c1"], ["c2"]],
            "_sra_library_id": ["S1_GEX", "S1_CRI", "S1_CRI"],
        }
    )


def sequence_file_sets():
    """Each SequenceFileSet's own files, as create_sequence_file_set_dataframe builds them."""
    return pd.DataFrame(
        {
            "sequence_file_set_uuid": ["g1", "g2", "c1", "c2"],
            "filename": [
                "gex1_R1.fastq.gz",
                "gex2_R1.fastq.gz",
                "cri1_R1.fastq.gz",
                "cri2_R1.fastq.gz",
            ],
            "filename2": [
                "gex1_R2.fastq.gz",
                "gex2_R2.fastq.gz",
                "cri1_R2.fastq.gz",
                "cri2_R2.fastq.gz",
            ],
            "filename3": ["gex1_I1.fastq.gz", None, None, None],
            "library_@id": ["/libs/gex/", "/libs/gex/", "/libs/cri/", "/libs/cri/"],
        }
    )


def test_split_gives_each_sequence_file_set_its_own_row():
    runs = split_sequence_file_set_rows(crispr_split_files(), sequence_file_sets())
    assert list(runs["_sequence_file_set_uuid"]) == ["g1", "g2", "c1", "c2"]
    assert list(runs["_library_atid"]) == ["/libs/gex/", "/libs/gex/", "/libs/cri/", "/libs/cri/"]
    # library_ID is the unsuffixed library on every set's row
    assert list(runs["library_ID"]) == ["S1_GEX", "S1_GEX", "S1_CRI", "S1_CRI"]
    g1, g2 = runs.iloc[0], runs.iloc[1]
    assert [g1["filename"], g1["filename2"], g1["filename3"]] == [
        "gex1_R1.fastq.gz",
        "gex1_R2.fastq.gz",
        "gex1_I1.fastq.gz",
    ]
    assert [g2["filename"], g2["filename2"]] == ["gex2_R1.fastq.gz", "gex2_R2.fastq.gz"]
    assert is_empty(g2.get("filename3"))
    assert list(runs["options"]) == ["", "", "--ignoreNames", "--ignoreNames"]


def test_split_keeps_a_set_listed_twice_once():
    files = crispr_split_files()
    files.at[1, "_sequence_file_set_uuids"] = ["g1"]
    runs = split_sequence_file_set_rows(files.iloc[:2], sequence_file_sets())
    assert list(runs["_sequence_file_set_uuid"]) == ["g1", "g2"]


@pytest.mark.parametrize(
    "uuids, problem",
    [([], "S1_GEX: no SequenceFileSet"), (["gone"], "SequenceFileSet gone has no files")],
)
def test_split_refuses_runs_without_a_set_or_files(uuids, problem):
    files = crispr_split_files().iloc[:1].copy()
    files.at[0, "_sequence_file_set_uuids"] = uuids
    with pytest.raises(ValueError, match=problem):
        split_sequence_file_set_rows(files, sequence_file_sets())


def test_xml_has_one_run_per_sequence_file_set(tmp_path):
    flattener = DB2Flattener.__new__(DB2Flattener)
    sra_xml = {
        "config": config(),
        "project": PROJECT,
        "release_date": RELEASE,
        "s3_bucket": "b",
        "s3_prefix": "p",
        "biosample_spuids": {"S1": "gex-uuid"},
        "sequence_file_sets": sequence_file_sets(),
        "run_texts": {
            "/libs/gex/": {
                "design_description": "Gene Expression library",
                "library_construction_protocol": "10x flex v1; Gene Expression",
            },
            "/libs/cri/": {
                "design_description": "CRISPR Guide Capture library",
                "library_construction_protocol": "10x flex v1; CRISPR Guide Capture",
            },
        },
    }
    bio = pd.DataFrame({"sample_name": ["S1"], "*organism": ["Homo sapiens"]})
    flattener._write_sra_chunked_outputs(tmp_path, crispr_split_files(), bio, sra_xml=sra_xml)

    tsv = pd.read_csv(tmp_path / "set1" / "sra_file_set1.tsv", sep="\t")
    assert list(tsv["library_ID"]) == ["S1_GEX", "S1_CRI.1", "S1_CRI.2"]
    assert "_sra_library_id" not in tsv.columns
    assert "_sequence_file_set_uuid" not in tsv.columns
    fileset = pd.read_csv(tmp_path / "set1" / "sra_sequence_fileset_set1.tsv", sep="\t")
    assert list(fileset["library_ID"]) == ["S1_GEX", "S1_GEX", "S1_CRI.1", "S1_CRI.2"]

    runs = ET.parse(tmp_path / "set1" / "submission.xml").getroot().findall("Action/AddFiles")
    assert [run.findtext("Identifier/SPUID") for run in runs] == ["g1", "g2", "c1", "c2"]
    # design_description is blank in the TSV, so each library's config-built texts are used
    assert [run.findtext("Attribute[@name='design_description']") for run in runs] == [
        "Gene Expression library",
        "Gene Expression library",
        "CRISPR Guide Capture library",
        "CRISPR Guide Capture library",
    ]
    assert [run.findtext("Attribute[@name='library_construction_protocol']") for run in runs] == [
        "10x flex v1; Gene Expression",
        "10x flex v1; Gene Expression",
        "10x flex v1; CRISPR Guide Capture",
        "10x flex v1; CRISPR Guide Capture",
    ]
    assert [run.findtext("Attribute[@name='library_name']") for run in runs] == [
        "S1_GEX",
        "S1_GEX",
        "S1_CRI",
        "S1_CRI",
    ]
    # Every run belongs to the group's one BioSample, the GEX library's uuid
    assert {run.findtext("AttributeRefId[@name='BioSample']/RefId/SPUID") for run in runs} == {
        "gex-uuid"
    }
    assert [f.get("cloud_url") for f in runs[0].findall("File")] == [
        "s3://b/p/gex1_R1.fastq.gz",
        "s3://b/p/gex1_R2.fastq.gz",
        "s3://b/p/gex1_I1.fastq.gz",
    ]
    assert [f.get("cloud_url") for f in runs[3].findall("File")] == [
        "s3://b/p/cri2_R1.fastq.gz",
        "s3://b/p/cri2_R2.fastq.gz",
    ]


def test_build_refuses_missing_spuids():
    with pytest.raises(ValueError, match="BioSample SPUID.*S2"):
        build_sra_submission_xml(
            biosample_df(),
            files_df(),
            config=config(),
            project=PROJECT,
            release_date=RELEASE,
            s3_prefix="p",
            biosample_spuids={"S1": "s1-gex-uuid"},
        )
    files = files_df().assign(_sequence_file_set_uuid=["s1-set", None])
    with pytest.raises(ValueError, match="run SPUID.*S2_GEX"):
        build_sra_submission_xml(
            biosample_df(),
            files,
            config=config(),
            project=PROJECT,
            release_date=RELEASE,
            s3_prefix="p",
            biosample_spuids=BIOSAMPLE_SPUIDS,
        )


def library_row(group, uuid, feature_types, kind="droplet"):
    return {
        f"{kind}_based_libraries_CRO_group_identifier": group,
        f"{kind}_based_libraries_uuid": uuid,
        f"{kind}_based_libraries_@id": f"/{kind}_based_libraries/{uuid}/",
        f"{kind}_based_libraries_feature_types": feature_types,
    }


def test_biosample_spuid_is_gex_library_uuid_else_atac():
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame(
        [
            library_row("G1", "g1-cri", ["CRISPR Guide Capture"]),
            library_row("G1", "g1-gex", ["Gene Expression"]),
            # same library on a second raw matrix file
            library_row("G1", "g1-gex", ["Gene Expression"]),
            library_row("A1", "a1-atac", ["ATAC"]),
        ]
    )
    assert flattener._biosample_spuids(main_df) == {"G1": "g1-gex", "A1": "a1-atac"}


@pytest.mark.parametrize(
    "rows, problem",
    [
        (
            [
                library_row("G1", "gex-1", ["Gene Expression"]),
                library_row("G1", "gex-2", ["Gene Expression"]),
            ],
            "G1: 2 GEX libraries",
        ),
        ([library_row("G1", "cri", ["CRISPR Guide Capture"])], "G1: no GEX or ATAC"),
    ],
)
def test_biosample_spuid_refuses_ambiguous_or_missing_groups(rows, problem, capsys):
    flattener = DB2Flattener.__new__(DB2Flattener)
    with pytest.raises(ValueError, match="BioSample SPUID"):
        flattener._biosample_spuids(pd.DataFrame(rows))
    assert problem in capsys.readouterr().out


def test_biosample_title_is_geo_title_without_library_strategy():
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame(
        [
            {
                **library_row("G1", "g1-cri", ["CRISPR Guide Capture"]),
                "raw_file_sample_uuids": "s1; s2",
                "genetic_modifications_strategy": "interference screen",
            },
            {
                **library_row("G1", "g1-gex", ["Gene Expression"]),
                "raw_file_sample_uuids": "s1; s2",
                "genetic_modifications_strategy": "interference screen",
                "experimental_conditions_summary": "treated",
            },
            {
                **library_row("G2", "g2-gex", ["Gene Expression"]),
                "raw_file_sample_uuids": "s3",
            },
        ]
    )
    spuids = flattener._biosample_spuids(main_df)
    assert flattener._biosample_titles(main_df, spuids) == {
        "G1": "G1; treated; pooled; CRISPR interference screen",
        "G2": "G2",
    }


def test_biosample_maps_use_the_sanitized_group_id_the_xml_looks_up(tmp_path):
    """A pasted tab in a CRO group id: the writer turns it into a space before the XML."""
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame(
        [
            {
                **library_row("G\t1", "g1-gex", ["Gene Expression"]),
                "raw_file_sample_uuids": "s1; s2",
            }
        ]
    )
    spuids = flattener._biosample_spuids(main_df)
    titles = flattener._biosample_titles(main_df, spuids)
    assert spuids == {"G 1": "g1-gex"}
    assert titles == {"G 1": "G 1; pooled"}

    files = pd.DataFrame(
        {
            "sample_name": ["G\t1"],
            "library_ID": ["G\t1_GEX"],
            "file_size": [10],
            "_sequence_file_set_uuids": [["set-1"]],
        }
    )
    bio = pd.DataFrame({"sample_name": ["G\t1"], "*organism": ["Homo sapiens"]})
    sra_xml = {
        "config": config(),
        "project": PROJECT,
        "release_date": RELEASE,
        "s3_bucket": "b",
        "s3_prefix": "p",
        "biosample_spuids": spuids,
        "biosample_titles": titles,
        "sequence_file_sets": pd.DataFrame(
            {"sequence_file_set_uuid": ["set-1"], "filename": ["g1_R1.fastq.gz"]}
        ),
    }
    flattener._write_sra_chunked_outputs(tmp_path, files, bio, sra_xml=sra_xml)

    root = ET.parse(tmp_path / "set1" / "submission.xml").getroot()
    biosample = root.find("Action/AddData/Data/XmlContent/BioSample")
    assert biosample.findtext("SampleId/SPUID") == "g1-gex"
    assert biosample.findtext("Descriptor/Title") == "G 1; pooled"
    run = root.find("Action/AddFiles")
    assert run.findtext("AttributeRefId[@name='BioSample']/RefId/SPUID") == "g1-gex"


def test_flatten_stops_before_writing_when_a_library_has_no_sequence_file_set(
    tmp_path, monkeypatch
):
    """The one-run-per-SequenceFileSet check runs before any output folder exists."""
    monkeypatch.chdir(tmp_path)
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener.gatherer = type(
        "G",
        (),
        {
            "gather_complete_library_data": lambda self, u: {
                "matrix_file_set": {"uuid": "mfs", "submitter_comment": "T", "description": "D"}
            }
        },
    )()
    for check in (
        "_enforce_no_deleted_objects",
        "_enforce_unique_geo_file_names",
        "_validate_genetic_modification_aliases",
        "_print_audit_category_counts",
        "_enforce_audit_policy",
        "_refuse_multiome_libraries",
        "_refuse_atac_libraries",
    ):
        setattr(flattener, check, lambda *a, **k: None)
    flattener._collect_audit_category_counts = lambda data: {}
    main_df = pd.DataFrame([library_row("S1", "s1-gex", ["Gene Expression"])])
    flattener.create_dataframe = lambda data: (main_df, None)
    flattener.create_sra_biosample_dataframe = lambda df, library_ids=None: pd.DataFrame(
        {"sample_name": ["S1"], "*organism": ["Homo sapiens"]}
    )
    flattener.create_sequence_file_set_dataframe = lambda data: pd.DataFrame()
    flattener.create_sra_files_dataframe = lambda df, **k: pd.DataFrame(
        {"sample_name": ["S1"], "library_ID": ["S1_GEX"], "_sequence_file_set_uuids": [[]]}
    )

    with pytest.raises(ValueError, match="S1_GEX: no SequenceFileSet"):
        flattener.flatten_matrix_file_set(
            "u",
            biohub_version="v1",
            sra_xml=True,
            s3_prefix="p",
            sra_xml_config=filled_config_path(tmp_path),
        )
    assert list(tmp_path.iterdir()) == []


def test_library_without_technology_gets_blank_protocol_part_and_a_warning(capsys):
    """DB2 does not require library_construction_technology; pandas fills the gap with NaN."""
    flattener = DB2Flattener.__new__(DB2Flattener)
    tech = "droplet_based_libraries_library_construction_technology_term_name"
    main_df = pd.DataFrame(
        [
            {**library_row("G1", "g1-gex", ["Gene Expression"]), tech: "10x flex v1"},
            library_row("G2", "g2-gex", ["Gene Expression"]),
        ]
    )
    assert pd.isna(main_df.at[1, tech])
    texts = flattener._sra_run_texts(
        main_df, {"library_construction_protocol": "{technology}; {feature_types}"}
    )
    assert texts == {
        "/droplet_based_libraries/g1-gex/": {
            "library_construction_protocol": "10x flex v1; Gene Expression"
        },
        "/droplet_based_libraries/g2-gex/": {"library_construction_protocol": "Gene Expression"},
    }
    out = capsys.readouterr().out
    assert (
        "1 library(ies) have no library_construction_technology; their SRA XML "
        "library_construction_protocol leaves it blank" in out
    )
    assert "G2 (/droplet_based_libraries/g2-gex/)" in out
    assert "G1 (" not in out


def test_no_warning_for_a_field_the_template_does_not_use(capsys):
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame([library_row("G1", "g1-gex", ["Gene Expression"])])
    assert flattener._sra_run_texts(main_df, {"design_description": "{feature_types}"}) == {
        "/droplet_based_libraries/g1-gex/": {"design_description": "Gene Expression"}
    }
    assert "WARNING" not in capsys.readouterr().out


def test_check_biosample_organisms_names_every_missing_one():
    bio = pd.DataFrame(
        {"sample_name": ["S1", "S2", "S3", None], "*organism": ["Homo sapiens", None, "", None]}
    )
    with pytest.raises(ValueError, match="2 BioSample\\(s\\) have no organism.*: S2, S3$"):
        check_biosample_organisms(bio)
    check_biosample_organisms(bio.iloc[:1])


def test_flatten_stops_before_writing_when_a_biosample_has_no_organism(tmp_path, monkeypatch):
    """The organism check runs before any output folder exists."""
    monkeypatch.chdir(tmp_path)
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener.gatherer = type(
        "G",
        (),
        {
            "gather_complete_library_data": lambda self, u: {
                "matrix_file_set": {"uuid": "mfs", "submitter_comment": "T", "description": "D"}
            }
        },
    )()
    for check in (
        "_enforce_no_deleted_objects",
        "_enforce_unique_geo_file_names",
        "_validate_genetic_modification_aliases",
        "_print_audit_category_counts",
        "_enforce_audit_policy",
        "_refuse_multiome_libraries",
        "_refuse_atac_libraries",
    ):
        setattr(flattener, check, lambda *a, **k: None)
    flattener._collect_audit_category_counts = lambda data: {}
    main_df = pd.DataFrame([library_row("S1", "s1-gex", ["Gene Expression"])])
    flattener.create_dataframe = lambda data: (main_df, None)
    flattener.create_sra_biosample_dataframe = lambda df, library_ids=None: pd.DataFrame(
        {"sample_name": ["S1"], "*organism": [None]}
    )
    flattener.create_sequence_file_set_dataframe = lambda data: pd.DataFrame(
        {"sequence_file_set_uuid": ["set-1"], "filename": ["s1_R1.fastq.gz"]}
    )
    flattener.create_sra_files_dataframe = lambda df, **k: pd.DataFrame(
        {"sample_name": ["S1"], "library_ID": ["S1_GEX"], "_sequence_file_set_uuids": [["set-1"]]}
    )

    with pytest.raises(ValueError, match="have no organism.*: S1$"):
        flattener.flatten_matrix_file_set(
            "u",
            biohub_version="v1",
            sra_xml=True,
            s3_prefix="p",
            sra_xml_config=filled_config_path(tmp_path),
        )
    assert list(tmp_path.iterdir()) == []


def config_with_scope(tmp_path, scope):
    path = tmp_path / "sra.yaml"
    path.write_text(
        "organization:\n  name: Org\n  contact: a@b.org\n  first: A\n  last: B\n"
        f"spuid_namespace: NS\nbioproject:\n  sample_scope: {scope}\n"
    )
    return load_sra_submission_config(path)


def test_config_sample_scope_defaults_and_must_be_one_ncbi_accepts(tmp_path):
    assert config()["bioproject"]["sample_scope"] == "eMultiisolate"
    assert config_with_scope(tmp_path, "eMultispecies")["bioproject"]["sample_scope"] == (
        "eMultispecies"
    )
    with pytest.raises(ValueError, match="sample_scope 'multiisolate' is not one NCBI accepts"):
        config_with_scope(tmp_path, "multiisolate")


def organisms(*names):
    return pd.DataFrame(
        {"sample_name": [f"S{i}" for i in range(len(names))], "*organism": list(names)}
    )


@pytest.mark.parametrize("scope", ["eMonoisolate", "eMultiisolate"])
def test_isolate_scopes_need_one_shared_organism(scope):
    assert bioproject_organism(organisms("Mus musculus", "Mus musculus"), scope) == ("Mus musculus")
    with pytest.raises(ValueError, match="needs one organism.*2 \\(Homo sapiens, Mus musculus\\)"):
        bioproject_organism(organisms("Mus musculus", "Homo sapiens"), scope)
    with pytest.raises(ValueError, match="0 \\(none\\)"):
        bioproject_organism(organisms(None), scope)


def test_multispecies_has_no_organism_and_warns_on_a_single_species(capsys):
    assert bioproject_organism(organisms("Mus musculus", "Homo sapiens"), "eMultispecies") is None
    assert "WARNING" not in capsys.readouterr().out
    assert bioproject_organism(organisms("Mus musculus"), "eMultispecies") is None
    assert "every BioSample is Mus musculus" in capsys.readouterr().out


@pytest.mark.parametrize("scope", ["eEnvironment", "eSynthetic", "eSingleCell", "eOther"])
def test_other_scopes_take_a_shared_organism_if_there_is_one(scope):
    assert bioproject_organism(organisms("Mus musculus", "Mus musculus"), scope) == ("Mus musculus")
    assert bioproject_organism(organisms("Mus musculus", "Homo sapiens"), scope) is None


def test_bioproject_without_organism_for_multispecies(tmp_path):
    root = build_sra_submission_xml(
        biosample_df(),
        files_df(),
        config=config_with_scope(tmp_path, "eMultispecies"),
        project={**PROJECT, "organism": None},
        release_date=RELEASE,
        s3_prefix="p",
        biosample_spuids=BIOSAMPLE_SPUIDS,
    ).getroot()
    submission = root.find(
        "Action/AddData[@target_db='BioProject']/Data/XmlContent/Project/ProjectType/"
        "ProjectTypeSubmission"
    )
    assert submission.get("sample_scope") == "eMultispecies"
    assert submission.find("Organism") is None


def test_build_refuses_isolate_scope_bioproject_without_organism():
    with pytest.raises(ValueError, match="sample_scope eMultiisolate needs an organism"):
        build_sra_submission_xml(
            biosample_df(),
            files_df(),
            config=config(),
            project={**PROJECT, "organism": None},
            release_date=RELEASE,
            s3_prefix="p",
            biosample_spuids=BIOSAMPLE_SPUIDS,
        )


def mixed_species_flattener(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener.gatherer = type(
        "G",
        (),
        {
            "gather_complete_library_data": lambda self, u: {
                "matrix_file_set": {"uuid": "mfs", "submitter_comment": "T", "description": "D"}
            }
        },
    )()
    for check in (
        "_enforce_no_deleted_objects",
        "_enforce_unique_geo_file_names",
        "_validate_genetic_modification_aliases",
        "_print_audit_category_counts",
        "_enforce_audit_policy",
        "_refuse_multiome_libraries",
        "_refuse_atac_libraries",
    ):
        setattr(flattener, check, lambda *a, **k: None)
    flattener._collect_audit_category_counts = lambda data: {}
    main_df = pd.DataFrame(
        [
            library_row("S1", "s1-gex", ["Gene Expression"]),
            library_row("S2", "s2-gex", ["Gene Expression"]),
        ]
    )
    flattener.create_dataframe = lambda data: (main_df, None)
    flattener.create_sra_biosample_dataframe = lambda df, library_ids=None: pd.DataFrame(
        {"sample_name": ["S1", "S2"], "*organism": ["Mus musculus", "Homo sapiens"]}
    )
    flattener.create_sequence_file_set_dataframe = lambda data: pd.DataFrame(
        {"sequence_file_set_uuid": ["set-1", "set-2"], "filename": ["a.fastq.gz", "b.fastq.gz"]}
    )
    flattener.create_sra_files_dataframe = lambda df, **k: pd.DataFrame(
        {
            "sample_name": ["S1", "S2"],
            "library_ID": ["S1_GEX", "S2_GEX"],
            "_sequence_file_set_uuids": [["set-1"], ["set-2"]],
        }
    )
    return flattener


def test_flatten_stops_before_writing_on_a_multi_species_multiisolate_order(tmp_path, monkeypatch):
    flattener = mixed_species_flattener(tmp_path, monkeypatch)
    with pytest.raises(ValueError, match="eMultiisolate needs one organism"):
        flattener.flatten_matrix_file_set(
            "u",
            biohub_version="v1",
            sra_xml=True,
            s3_prefix="p",
            sra_xml_config=filled_config_path(tmp_path),
        )
    assert list(tmp_path.iterdir()) == []


def with_dbxrefs(row, dbxrefs, kind="droplet"):
    return {**row, f"{kind}_based_libraries_dbxrefs": dbxrefs}


def test_biosample_accession_comes_from_the_biosample_librarys_dbxrefs(capsys):
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame(
        [
            with_dbxrefs(
                library_row("G1", "g1-gex", ["Gene Expression"]),
                ["Biomaterial:SAMN111", "SRA:SRX1"],
            ),
            # the CRISPR library is not the BioSample's library, so its dbxrefs are ignored
            with_dbxrefs(
                library_row("G1", "g1-cri", ["CRISPR Guide Capture"]), ["Biomaterial:SAMN999"]
            ),
            # no GEX: the ATAC library stands for the BioSample
            with_dbxrefs(
                library_row("G2", "g2-atac", ["Chromatin Accessibility (ATAC)"]),
                ["Biomaterial:SAMN222"],
            ),
            # only Biomaterial:SAMN... counts
            with_dbxrefs(library_row("G3", "g3-gex", ["Gene Expression"]), ["Biomaterial:SAMEA3"]),
            library_row("G4", "g4-gex", ["Gene Expression"]),
        ]
    )
    spuids = flattener._biosample_spuids(main_df)
    assert spuids["G2"] == "g2-atac"
    assert flattener._biosample_accessions(main_df, spuids) == {
        "G1": "SAMN111",
        "G2": "SAMN222",
    }
    out = capsys.readouterr().out
    assert "2 BioSample(s) already exist" in out
    assert "G1: SAMN111" in out


def test_biosample_accession_same_library_on_several_rows_is_one():
    flattener = DB2Flattener.__new__(DB2Flattener)
    row = with_dbxrefs(library_row("G1", "g1-gex", ["Gene Expression"]), ["Biomaterial:SAMN1"])
    main_df = pd.DataFrame([row, row])
    spuids = flattener._biosample_spuids(main_df)
    assert flattener._biosample_accessions(main_df, spuids) == {"G1": "SAMN1"}


def test_biosample_with_two_accessions_stops():
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame(
        [
            with_dbxrefs(
                library_row("G1", "g1-gex", ["Gene Expression"]),
                ["Biomaterial:SAMN1", "Biomaterial:SAMN2"],
            )
        ]
    )
    spuids = flattener._biosample_spuids(main_df)
    with pytest.raises(ValueError, match="more than one BioSample accession.*\n  G1: SAMN1, SAMN2"):
        flattener._biosample_accessions(main_df, spuids)


def test_no_dbxrefs_column_means_no_existing_biosamples(capsys):
    """MAIN has no dbxrefs column when no library in the order has dbxrefs."""
    flattener = DB2Flattener.__new__(DB2Flattener)
    main_df = pd.DataFrame([library_row("G1", "g1-gex", ["Gene Expression"])])
    assert flattener._biosample_accessions(main_df, flattener._biosample_spuids(main_df)) == {}
    assert "already exist" not in capsys.readouterr().out


def test_existing_biosample_is_referenced_by_accession_not_created():
    # S1 already exists, so its missing organism does not matter
    bio = biosample_df().assign(**{"*organism": [None, "Mus musculus"]})
    root = build_sra_submission_xml(
        bio,
        files_df(),
        config=config(),
        project=PROJECT,
        release_date=RELEASE,
        s3_prefix="p",
        biosample_spuids=BIOSAMPLE_SPUIDS,
        biosample_accessions={"S1": "SAMN111"},
    ).getroot()
    created = root.findall("Action/AddData[@target_db='BioSample']")
    assert [a.findtext(".//SampleId/SPUID") for a in created] == ["s2-gex-uuid"]
    assert root.findtext("Description/Comment") == "BP(1.0)+BS(1.0)+SRA"
    first, second = root.findall("Action/AddFiles")
    s1_ref = first.find("AttributeRefId[@name='BioSample']/RefId")
    assert s1_ref.find("SPUID") is None
    assert s1_ref.find("PrimaryId").get("db") == "BioSample"
    assert s1_ref.findtext("PrimaryId") == "SAMN111"
    assert second.findtext("AttributeRefId[@name='BioSample']/RefId/SPUID") == "s2-gex-uuid"


def test_existing_bioproject_and_biosamples_give_a_runs_only_submission():
    root = build_sra_submission_xml(
        biosample_df(),
        files_df(),
        config=config(),
        project={"spuid": "mfs-uuid", "accession": "PRJNA123456"},
        release_date=RELEASE,
        s3_prefix="p",
        biosample_spuids=BIOSAMPLE_SPUIDS,
        biosample_accessions={"S1": "SAMN111", "S2": "SAMN222"},
    ).getroot()
    assert root.findall("Action/AddData") == []
    assert root.findtext("Description/Comment") == "SRA"
    refs = [
        run.findtext("AttributeRefId[@name='BioSample']/RefId/PrimaryId")
        for run in root.findall("Action/AddFiles")
    ]
    assert refs == ["SAMN111", "SAMN222"]


def test_organism_check_skips_existing_biosamples():
    bio = pd.DataFrame({"sample_name": ["S1", "S2"], "*organism": [None, None]})
    check_biosample_organisms(bio, existing={"S1": "SAMN1", "S2": "SAMN2"})
    with pytest.raises(ValueError, match=": S2$"):
        check_biosample_organisms(bio, existing={"S1": "SAMN1"})
