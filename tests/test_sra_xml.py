"""SRA submission XML built from the SRA biosample and file sheets."""

import xml.etree.ElementTree as ET
from datetime import date

import pandas as pd
import pytest

from db2_flattener.flatten.flattener import DB2Flattener
from db2_flattener.flatten.sra_xml import (
    bioproject_from_matrix_file_set,
    biosample_package,
    build_sra_submission_xml,
    default_release_date,
    load_sra_submission_config,
)

RELEASE = date(2027, 12, 9)
PROJECT = {"spuid": "mfs-uuid", "title": "Liver CRISPRi screen", "description": "Mouse liver."}


def config():
    return load_sra_submission_config()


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
        }
    )


def build(include_bioproject=True):
    return build_sra_submission_xml(
        biosample_df(),
        files_df(),
        config=config(),
        project=PROJECT,
        release_date=RELEASE,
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


def test_later_sets_reference_bioproject_without_creating_it():
    root = build(include_bioproject=False)
    assert root.find("Action/AddData[@target_db='BioProject']") is None
    assert root.findtext("Description/Comment") == "BS(1.0)+SRA"
    ref = root.find("Action/AddFiles/AttributeRefId[@name='BioProject']/RefId/SPUID")
    assert ref.text == "mfs-uuid"


def test_biosample_package_attributes_and_identifier():
    samples = build().findall("Action/AddData[@target_db='BioSample']")
    human = samples[0].find("Data/XmlContent/BioSample")
    assert human.findtext("SampleId/SPUID") == "S1"
    assert human.findtext("Organism/OrganismName") == "Homo sapiens"
    assert human.findtext("Package") == "Human.1.0"
    attrs = {a.get("attribute_name"): a.text for a in human.findall("Attributes/Attribute")}
    assert attrs == {"library_id": "S1_GEX", "tissue": "liver"}
    assert samples[0].findtext("Identifier/SPUID") == "S1"

    mouse = samples[1].find("Data/XmlContent/BioSample")
    assert mouse.findtext("Package") == "Model.organism.animal.1.0"
    # empty cells are left out rather than written blank
    assert "tissue" not in {a.get("attribute_name") for a in mouse.findall("Attributes/Attribute")}


def test_sra_files_attributes_and_refs():
    first = build().findall("Action/AddFiles")[0]
    assert [f.get("file_path") for f in first.findall("File")] == [
        "s1_R1.fastq.gz",
        "s1_R2.fastq.gz",
        "s1_I10.fastq.gz",
    ]
    assert {f.findtext("DataType") for f in first.findall("File")} == {"generic-data"}
    attrs = {a.get("name"): a.text for a in first.findall("Attribute")}
    assert attrs == {
        "instrument_model": "Illumina NovaSeq X",
        "library_name": "S1_GEX",
        "title": "S1 title",
        "library_strategy": "RNA-Seq",
        "library_source": "TRANSCRIPTOMIC SINGLE CELL",
        "library_selection": "cDNA",
        "library_layout": "PAIRED",
        "library_construction_protocol": "10x 3' v3",
    }
    assert first.findtext("AttributeRefId[@name='BioSample']/RefId/SPUID") == "S1"
    assert first.findtext("Identifier/SPUID") == "S1_GEX"

    second = build().findall("Action/AddFiles")[1]
    assert len(second.findall("File")) == 2
    assert "library_construction_protocol" not in {
        a.get("name") for a in second.findall("Attribute")
    }


def test_default_release_date_is_one_year_out():
    assert default_release_date(date(2026, 12, 9)) == date(2027, 12, 9)
    assert default_release_date(date(2028, 2, 29)) == date(2029, 2, 28)


def test_biosample_package_by_organism():
    assert biosample_package("Homo sapiens") == "Human.1.0"
    assert biosample_package("Mus musculus") == "Model.organism.animal.1.0"


def test_bioproject_needs_submitter_comment_and_description():
    project = bioproject_from_matrix_file_set(
        {"uuid": "u1", "submitter_comment": "T", "description": "D"}
    )
    assert project == {"spuid": "u1", "title": "T", "description": "D"}
    with pytest.raises(ValueError, match="submitter_comment and description"):
        bioproject_from_matrix_file_set({"uuid": "u1"})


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


def test_write_sra_chunked_outputs_writes_xml_per_set(tmp_path):
    flattener = DB2Flattener.__new__(DB2Flattener)
    real_chunk = flattener._chunk_sra_by_sample_name
    flattener._chunk_sra_by_sample_name = lambda df: real_chunk(df, max_bytes=100)
    files = files_df().assign(file_size=[60, 60])
    sra_xml = {"config": config(), "project": PROJECT, "release_date": RELEASE}

    flattener._write_sra_chunked_outputs(tmp_path, files, biosample_df(), sra_xml=sra_xml)

    set1 = ET.parse(tmp_path / "sra_submission_set1.xml").getroot()
    set2 = ET.parse(tmp_path / "sra_submission_set2.xml").getroot()
    assert set1.find("Action/AddData[@target_db='BioProject']") is not None
    assert set2.find("Action/AddData[@target_db='BioProject']") is None
    assert [
        s.text for s in set1.findall("Action/AddData/Data/XmlContent/BioSample/SampleId/SPUID")
    ] == ["S1"]
    assert [s.text for s in set2.findall("Action/AddFiles/Identifier/SPUID")] == ["S2_GEX"]
    assert (tmp_path / "sra_submission_set1.xml").read_text().startswith("<?xml")


def test_write_sra_chunked_outputs_skips_xml_by_default(tmp_path):
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener._write_sra_chunked_outputs(tmp_path, files_df(), biosample_df())
    assert not list(tmp_path.glob("*.xml"))
