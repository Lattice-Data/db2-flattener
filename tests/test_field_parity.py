"""
Field parity across GEO, SRA biosample and BIOHUB.

Covers the per-sample derived columns (GEO '**cell type', tissue thickness,
cell line host), the columns newly read from every sample type, the defaults
those optional columns fill, and the BIOHUB blank-value warnings.
"""

import pandas as pd
import pytest
from test_create_dataframe import make_flattener as make_biohub_flattener
from test_geo_dataframe import gex_row
from test_geo_dataframe import make_flattener as make_geo_flattener
from test_sra_biosample import main_frame
from test_sra_biosample import make_flattener as make_sra_flattener

from db2_flattener.schema.constants import (
    GEO_CELL_TYPE_COL,
    HOST_DONOR_ID_COL,
    THICKNESS_WITH_UNITS_COL,
)


def term(term_id, name):
    return {"@id": f"/controlled_terms/{term_id}/", "term_name": name}


HEPATOCYTE = term("CL:0000182", "hepatocyte")
MONOCYTE = term("CL:0000576", "monocyte")
MACROPHAGE = term("CL:0000235", "macrophage")
LIVER = term("UBERON:0002107", "liver")


# --- GEO '**cell type', picked per sample ---


@pytest.mark.parametrize(
    "sample_type, metadata, expected",
    [
        pytest.param(
            "tissues", {"tissues_enriched_cell_types": [MONOCYTE]}, [MONOCYTE], id="tissue"
        ),
        pytest.param(
            "cell_lines",
            {
                "cell_lines_intended_cell_types": [HEPATOCYTE],
                "cell_lines_enriched_cell_types": [MONOCYTE],
            },
            [HEPATOCYTE],
            id="cell-line-intended-first",
        ),
        pytest.param(
            "cell_lines",
            {"cell_lines_enriched_cell_types": [MONOCYTE]},
            [MONOCYTE],
            id="cell-line-falls-back-to-enriched",
        ),
        pytest.param(
            "organoids",
            {"organoids_intended_cell_types": [HEPATOCYTE]},
            [HEPATOCYTE],
            id="organoid-intended",
        ),
        pytest.param(
            "organoids",
            {"organoids_enriched_cell_types": [MONOCYTE]},
            [MONOCYTE],
            id="organoid-falls-back-to-enriched",
        ),
        pytest.param(
            "primary_cell_cultures",
            {
                "primary_cell_cultures_enriched_cell_types": [MONOCYTE],
                "primary_cell_cultures_sample_terms": [MACROPHAGE],
            },
            [MONOCYTE],
            id="pcc-enriched-first",
        ),
        pytest.param(
            "primary_cell_cultures",
            {"primary_cell_cultures_sample_terms": [MACROPHAGE, LIVER]},
            [MACROPHAGE],
            id="pcc-falls-back-to-cl-sample-terms",
        ),
        pytest.param(
            "primary_cell_cultures",
            {"primary_cell_cultures_sample_terms": [LIVER]},
            None,
            id="pcc-non-cl-sample-term",
        ),
        pytest.param("tissues", {}, None, id="nothing"),
    ],
)
def test_geo_cell_types(sample_type, metadata, expected):
    assert make_geo_flattener()._geo_cell_types(sample_type, metadata) == expected


# --- Derived per-sample fields ---


def test_thickness_joins_units():
    metadata = {}
    make_geo_flattener()._add_derived_sample_fields(
        {"thickness": 10.0, "thickness_units": "micrometer"}, "tissues", metadata, {}
    )
    assert metadata[THICKNESS_WITH_UNITS_COL] == "10 micrometer"


def test_host_reads_donor_cxg_donor_id():
    metadata = {}
    lib_data = {"human_donors": [{"@id": "/human_donors/h1/", "cxg_donor_id": "HOST1"}]}
    make_geo_flattener()._add_derived_sample_fields(
        {"@id": "/cell_lines/c1/", "host": "/human_donors/h1/"}, "cell_lines", metadata, lib_data
    )
    assert metadata[HOST_DONOR_ID_COL] == "HOST1"


def test_host_not_found_warns(capsys):
    metadata = {}
    make_geo_flattener()._add_derived_sample_fields(
        {"@id": "/cell_lines/c1/", "host": "/human_donors/missing/"}, "cell_lines", metadata, {}
    )
    assert metadata[HOST_DONOR_ID_COL] is None
    assert "no cxg_donor_id was found" in capsys.readouterr().out


# --- GEO columns and defaults ---


def geo(*rows):
    main_df = pd.DataFrame([gex_row(**row) for row in rows]).dropna(axis=1, how="all")
    return make_geo_flattener().create_geo_dataframe(main_df)


def test_geo_new_columns_fill_defaults():
    geo_df = geo(
        {
            "droplet_based_libraries_CRO_group_identifier": "libA",
            "tissues_diseases_term_name": "hepatitis",
            "tissues_orientation": "coronal",
            "geo_cell_types_term_name": "hepatocyte",
        },
        {
            "droplet_based_libraries_CRO_group_identifier": "libB",
            "raw_matrix_files_geo_file_name": "libB.h5",
            "cell_lines_selection_kits": "EasySep",
            "cell_lines_developmental_stages_term_name": "embryonic",
            "tissues_developmental_stages_term_name": None,
            "primary_cell_cultures_passage_number": 3.0,
            "geo_cell_types_term_name": None,
        },
    ).set_index("*library name")

    assert geo_df.loc["libA", "disease"] == "hepatitis"
    assert geo_df.loc["libB", "disease"] == "none"
    assert geo_df.loc["libA", "orientation"] == "coronal"
    assert geo_df.loc["libB", "orientation"] == "not applicable"
    assert geo_df.loc["libA", "selection_kits"] == "not applicable"
    assert geo_df.loc["libB", "selection_kits"] == "EasySep"
    assert geo_df.loc["libB", "donor_dev_stage"] == "embryonic"
    assert geo_df.loc["libA", "passage_number"] == "not applicable"
    assert geo_df.loc["libB", "passage_number"] == 3
    assert geo_df.loc["libB", "**cell type"] == "not provided"


def test_geo_optional_columns_left_out_when_no_value():
    geo_df = geo({"geo_cell_types_term_name": None})
    for column in ("disease", "orientation", "selection_kits", "passage_number", "**cell type"):
        assert column not in geo_df.columns


# --- SRA biosample ---


def test_sra_biosample_new_columns():
    main_df = main_frame(
        {
            "droplet_based_libraries_CRO_group_identifier": ["LIB_A", "LIB_B"],
            "cell_lines_sample_terms_term_name": ["THP-1", None],
            "cell_lines_selection_methods": [["FACS"], None],
            "tissues_diseases_term_name": [None, "hepatitis"],
            "tissues_orientation": [None, "coronal"],
            HOST_DONOR_ID_COL: ["HOST1", None],
        }
    )

    sra_df = make_sra_flattener().create_sra_biosample_dataframe(main_df).set_index("sample_name")

    assert sra_df.loc["LIB_A", "cell_line"] == "THP-1"
    assert sra_df.loc["LIB_B", "cell_line"] == "not applicable"
    assert sra_df.loc["LIB_A", "suspension_selection_methods"] == "FACS"
    assert sra_df.loc["LIB_B", "suspension_selection_methods"] == "not applicable"
    assert sra_df.loc["LIB_A", "disease"] == "none"
    assert sra_df.loc["LIB_B", "disease"] == "hepatitis"
    assert sra_df.loc["LIB_A", "orientation"] == "not applicable"
    assert sra_df.loc["LIB_B", "orientation"] == "coronal"
    assert sra_df.loc["LIB_A", "host"] == "HOST1"
    assert sra_df.loc["LIB_B", "host"] == "not applicable"
    for column in ("passage_number", "thickness", "origin_cell_types", "host_tissue"):
        assert column not in sra_df.columns


# --- BIOHUB ---


def biohub(rows):
    frame = pd.DataFrame(rows)
    frame["human_donors_taxa_term_id"] = "NCBITaxon:9606"
    return make_biohub_flattener().create_biohub_dataframe(frame)


def test_biohub_reads_organoids_and_primary_cell_cultures(capsys):
    biohub_df = biohub(
        [
            {
                "raw_file_samples": "org1",
                "organoids_@type": ["Organoid", "Biosample", "Item"],
                "organoids_sample_terms_term_id": "UBERON:0002107",
                "organoids_developmental_stages_term_id": "HsapDv:0000087",
                "organoids_diseases_term_id": "MONDO:0005015",
                "organoids_suspension_type": "cell",
                "organoids_preservation_method": "fresh",
                "organoids_enriched_cell_types_term_name": ["hepatocyte"],
                "organoids_selection_methods": ["FACS"],
            },
            {
                "raw_file_samples": "pcc1",
                "primary_cell_cultures_@type": ["PrimaryCellCulture", "Biosample", "Item"],
                "primary_cell_cultures_sample_terms_term_id": ["CL:0000235", "UBERON:0002107"],
                "primary_cell_cultures_lower_bound_age": 30,
                "primary_cell_cultures_upper_bound_age": 40,
                "primary_cell_cultures_age_units": "year",
                "primary_cell_cultures_suspension_type": "cell",
            },
        ]
    ).set_index("sample_name")

    assert biohub_df.loc["org1", "tissue_type"] == "organoid"
    assert biohub_df.loc["pcc1", "tissue_type"] == "primary cell culture"
    assert biohub_df.loc["org1", "tissue_ontology_term_id"] == "UBERON:0002107"
    assert biohub_df.loc["pcc1", "tissue_ontology_term_id"] == "CL:0000235"
    assert biohub_df.loc["org1", "development_stage_ontology_term_id"] == "HsapDv:0000087"
    assert biohub_df.loc["org1", "disease_ontology_term_id"] == "MONDO:0005015"
    assert biohub_df.loc["pcc1", "disease_ontology_term_id"] == "PATO:0000461"
    assert biohub_df.loc["org1", "preservation_method"] == "fresh"
    assert biohub_df.loc["pcc1", "preservation_method"] == "unknown"
    assert biohub_df.loc["org1", "suspension_enriched_cell_types"] == "hepatocyte"
    assert biohub_df.loc["pcc1", "suspension_enriched_cell_types"] == "not applicable"
    assert biohub_df.loc["org1", "selection_methods"] == "FACS"
    assert biohub_df.loc["pcc1", "selection_methods"] == "not applicable"
    assert "30" in str(biohub_df.loc["pcc1", "age"])

    out = capsys.readouterr().out
    assert "dropped non-CL: terms from 1 sample(s): pcc1: UBERON:0002107" in out
    assert "tissue_ontology_term_id is blank" not in out
    assert "suspension_type is blank" not in out


def test_biohub_warns_on_blank_tissue_and_suspension_type(capsys):
    biohub(
        [
            {
                "raw_file_samples": "pcc1",
                "primary_cell_cultures_@type": ["PrimaryCellCulture", "Biosample", "Item"],
                "primary_cell_cultures_sample_terms_term_id": "UBERON:0002107",
            },
            {
                "raw_file_samples": "t1",
                "tissues_@type": ["Tissue", "Biosample", "Item"],
                "tissues_suspension_type": "nucleus",
            },
        ]
    )

    out = capsys.readouterr().out
    assert (
        "tissue_ontology_term_id is blank for 2 sample(s): "
        "pcc1 (only non-CL: terms: UBERON:0002107); t1 (no sample term)"
    ) in out
    assert "suspension_type is blank for 1 sample(s): pcc1" in out


def test_biohub_new_columns_left_out_when_no_value():
    biohub_df = biohub(
        [
            {
                "raw_file_samples": "t1",
                "tissues_@type": ["Tissue", "Biosample", "Item"],
                "tissues_sample_terms_term_id": "UBERON:0002107",
                "tissues_suspension_type": "cell",
            }
        ]
    )
    for column in ("selection_methods", "suspension_depleted_cell_types", "orientation"):
        assert column not in biohub_df.columns


def test_create_dataframe_adds_geo_cell_types_column():
    """The derived column reaches MAIN so GEO can read its _term_name half."""
    flattener = make_biohub_flattener()
    metadata = {"tissues_enriched_cell_types": [MONOCYTE]}
    flattener._add_derived_sample_fields({}, "tissues", metadata, {})
    assert metadata[GEO_CELL_TYPE_COL] == [MONOCYTE]


def test_create_dataframe_end_to_end_derived_columns():
    """From raw objects: the derived columns reach MAIN and split into _term_name."""
    from test_create_dataframe import _complete_data, _lib, _rmf

    from db2_flattener.flatten.flattener import DB2Flattener
    from db2_flattener.schema.constants import Configs
    from db2_flattener.utils import split_controlled_term_columns

    configs = Configs(
        FIELD_TYPES={},
        OBJECT_CONFIG={
            "droplet_based_libraries": {
                "api_type": "DropletBasedLibrary",
                "fields": ["@id", "feature_types", "CRO_group_identifier", "aliases"],
                "references": {},
            },
            "tissues": {
                "api_type": "Tissue",
                "fields": ["@id", "aliases", "enriched_cell_types", "thickness", "thickness_units"],
                "references": {"enriched_cell_types": "controlled_terms"},
            },
        },
    )
    flattener = DB2Flattener.__new__(DB2Flattener)
    flattener.connection = None
    flattener.configs = configs
    flattener.gatherer = None
    tissue = {
        "@id": "/tissues/s1/",
        "@type": ["Tissue"],
        "uuid": "uuid-s1",
        "aliases": ["lab:s1"],
        "sample_name": "s1",
        "enriched_cell_types": [MONOCYTE],
        "thickness": 10,
        "thickness_units": "micrometer",
    }
    data = _complete_data(
        [(_lib("/droplet_based_libraries/l1/", ["Gene Expression"]), [_rmf()], [tissue])]
    )

    main_df, _ = flattener.create_dataframe(data)
    main_df = split_controlled_term_columns(main_df.dropna(axis=1, how="all"))

    assert list(main_df["geo_cell_types_term_name"]) == ["monocyte"]
    assert list(main_df[THICKNESS_WITH_UNITS_COL]) == ["10 micrometer"]


def test_biohub_warnings_label_mixed_multiplexed_and_plain_rows(capsys):
    """A plain row (raw_file_samples only) beside a multiplexed one (sample_name)."""
    biohub(
        [
            {
                "sample_name": "mux1",
                "tissues_@type": ["Tissue", "Biosample", "Item"],
                "tissues_sample_terms_term_id": "UBERON:0002048",
                "tissues_suspension_type": "cell",
            },
            {
                "raw_file_samples": "pcc1",
                "primary_cell_cultures_@type": ["PrimaryCellCulture", "Biosample", "Item"],
                "primary_cell_cultures_sample_terms_term_id": "UBERON:0002107",
                "primary_cell_cultures_suspension_type": "cell",
            },
        ]
    )

    out = capsys.readouterr().out
    assert "dropped non-CL: terms from 1 sample(s): pcc1: UBERON:0002107" in out
    assert (
        "tissue_ontology_term_id is blank for 1 sample(s): "
        "pcc1 (only non-CL: terms: UBERON:0002107)"
    ) in out
    assert "(unnamed sample)" not in out
