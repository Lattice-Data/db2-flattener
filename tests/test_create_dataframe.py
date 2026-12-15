import pandas as pd
import pytest

from db2_flattener.flatten.flattener import DB2Flattener
from db2_flattener.schema.constants import Configs
from db2_flattener.utils import split_controlled_term_columns

MIN_CONFIGS = Configs(
    FIELD_TYPES={
        "donors": {"type": "array", "elements": "string"},
    },
    OBJECT_CONFIG={
        "droplet_based_libraries": {
            "api_type": "DropletBasedLibrary",
            "fields": ["@id", "feature_types", "CRO_group_identifier", "aliases", "audit"],
            "references": {},
        },
        "tissues": {
            "api_type": "Tissue",
            "fields": ["@id", "aliases", "author_metadata", "sources", "donors", "audit"],
            "references": {"donors": "human_donors"},
        },
        "sequence_files": {
            "api_type": "SequenceFile",
            "fields": ["@id", "audit"],
            "references": {},
        },
        "human_donors": {
            "api_type": "HumanDonor",
            "fields": ["@id", "audit"],
            "references": {},
        },
    },
)


def make_flattener():
    f = DB2Flattener.__new__(DB2Flattener)
    f.connection = None
    f.configs = MIN_CONFIGS
    f.gatherer = None
    return f


def _tissue(
    sample_id="/tissues/s1/",
    alias="lab:sample1",
    author_metadata=None,
    sources=None,
    donors=None,
    audit=None,
):
    return {
        "@id": sample_id,
        "@type": ["Tissue"],
        "uuid": f"uuid-{sample_id.strip('/').split('/')[-1]}",
        "aliases": [alias],
        "author_metadata": author_metadata,
        "sources": sources,
        "donors": donors,
        "audit": audit,
    }


def _lib(lib_id, feature_types, cro="RSJS_fast_1", alias=None, audit=None):
    return {
        "@id": lib_id,
        "@type": ["DropletBasedLibrary"],
        "feature_types": feature_types,
        "CRO_group_identifier": cro,
        "aliases": [alias or f"lab:{feature_types[0].replace(' ', '_')}"],
        "audit": audit,
    }


def _rmf(rmf_id="/raw_matrix_files/r1/", alias="lab:rmf1", sample_id="/tissues/s1/", **file_fields):
    allowed = {
        "is_multiplexed",
        "file_format",
        "file_size",
        "geo_file_name",
        "software",
        "software_version",
        "sequence_files",
    }
    unknown = set(file_fields) - allowed
    if unknown:
        raise TypeError(f"unexpected raw matrix file fields: {sorted(unknown)}")
    return {
        "@id": rmf_id,
        "uuid": f"uuid-{rmf_id.strip('/').split('/')[-1]}",
        "aliases": [alias],
        "samples": [sample_id],
        **file_fields,
    }


def _complete_data(libs_with_rmfs):
    """libs_with_rmfs: list of (library, [raw_matrix_files], [samples])"""
    libraries = {}
    for i, (lib, rmfs, samples) in enumerate(libs_with_rmfs):
        libraries[f"uuid-{i}"] = {
            "library": lib,
            "raw_matrix_files": rmfs,
            "samples": samples,
        }
    return {"libraries": libraries, "resolved_objects": {"ControlledTerm": {}}}


# --- _row_is_geo_library ---


@pytest.mark.parametrize(
    "row,expected",
    [
        ({"droplet_based_libraries_feature_types": ["Gene Expression"]}, True),
        ({"droplet_based_libraries_feature_types": ["ATAC"]}, True),
        ({"droplet_based_libraries_feature_types": ["CRISPR Guide Capture"]}, False),
        ({"droplet_based_libraries_feature_types": "Gene Expression"}, True),
        ({"plate_based_libraries_feature_types": ["Gene Expression"]}, True),
        # missing FT: plate assumed GEX
        ({"plate_based_libraries_@id": "/plate_based_libraries/p1/"}, True),
        # missing FT: droplet assumed non-GEX
        ({"droplet_based_libraries_@id": "/droplet_based_libraries/d1/"}, False),
    ],
)
def test_row_is_geo_library(row, expected):
    f = make_flattener()
    assert f._row_is_geo_library(pd.Series(row)) is expected


# --- create_dataframe: one row per (RMF, library) ---


def test_create_dataframe_one_row_per_rmf_library():
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")
    cri = _lib("/droplet_based_libraries/cri/", ["CRISPR Guide Capture"], alias="lab:cri")

    main_df, sample_df = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
                (cri, [rmf], [sample]),
            ]
        )
    )

    assert len(main_df) == 2
    assert set(main_df["droplet_based_libraries_@id"]) == {
        "/droplet_based_libraries/gex/",
        "/droplet_based_libraries/cri/",
    }
    assert set(main_df["raw_matrix_file_alias"]) == {"lab:rmf1"}
    ftypes = set()
    for ft in main_df["droplet_based_libraries_feature_types"]:
        ftypes.update(ft if isinstance(ft, list) else [ft])
    assert "Gene Expression" in ftypes
    assert "CRISPR Guide Capture" in ftypes


def test_create_dataframe_flattens_library_audit():
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf()
    audit = {"ERROR": [{"category": "x"}], "WARNING": [{"category": "y"}]}
    gex = _lib(
        "/droplet_based_libraries/gex/",
        ["Gene Expression"],
        alias="lab:gex",
        audit=audit,
    )

    main_df, _ = f.create_dataframe(_complete_data([(gex, [rmf], [sample])]))

    assert list(main_df["droplet_based_libraries_audit"]) == [audit]


@pytest.mark.parametrize("empty_audit", [None, {}, ""])
def test_create_dataframe_skips_empty_library_audit(empty_audit):
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf()
    gex = _lib(
        "/droplet_based_libraries/gex/",
        ["Gene Expression"],
        alias="lab:gex",
        audit=empty_audit,
    )

    main_df, _ = f.create_dataframe(_complete_data([(gex, [rmf], [sample])]))

    assert "droplet_based_libraries_audit" not in main_df.columns


def test_create_dataframe_flattens_sample_audit():
    f = make_flattener()
    audit = {"ERROR": [{"category": "missing developmental stage"}]}
    sample = _tissue(audit=audit)
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")

    main_df, _ = f.create_dataframe(_complete_data([(gex, [rmf], [sample])]))

    assert list(main_df["tissues_audit"]) == [audit]


@pytest.mark.parametrize("empty_audit", [None, {}, ""])
def test_create_dataframe_skips_empty_sample_audit(empty_audit):
    f = make_flattener()
    sample = _tissue(audit=empty_audit)
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")

    main_df, _ = f.create_dataframe(_complete_data([(gex, [rmf], [sample])]))

    assert "tissues_audit" not in main_df.columns


def test_create_dataframe_flattens_sequence_file_audit():
    f = make_flattener()
    audit = {"WARNING": [{"category": "odd barcode"}]}
    sample = _tissue()
    rmf = _rmf(
        sequence_files=[{"@id": "/sequence_files/sf1/", "audit": audit}],
    )
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")

    main_df, _ = f.create_dataframe(_complete_data([(gex, [rmf], [sample])]))

    assert "sequence_files_audit" in main_df.columns
    assert str(audit) in str(main_df["sequence_files_audit"].iloc[0])


@pytest.mark.parametrize("empty_audit", [None, {}, ""])
def test_create_dataframe_skips_empty_sequence_file_audit(empty_audit):
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf(
        sequence_files=[{"@id": "/sequence_files/sf1/", "audit": empty_audit}],
    )
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")

    main_df, _ = f.create_dataframe(_complete_data([(gex, [rmf], [sample])]))

    assert "sequence_files_audit" not in main_df.columns


def test_create_dataframe_flattens_resolved_reference_audit():
    f = make_flattener()
    audit = {"ERROR": [{"category": "donor missing sex"}]}
    donor = {"@id": "/human_donors/d1/", "audit": audit}
    sample = _tissue(donors=["/human_donors/d1/"])
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")

    data = _complete_data([(gex, [rmf], [sample])])
    data["libraries"]["uuid-0"]["human_donors"] = [donor]
    main_df, _ = f.create_dataframe(data)

    assert "human_donors_audit" in main_df.columns
    assert str(audit) in str(main_df["human_donors_audit"].iloc[0])


@pytest.mark.parametrize("empty_audit", [None, {}, ""])
def test_create_dataframe_skips_empty_resolved_reference_audit(empty_audit):
    f = make_flattener()
    donor = {"@id": "/human_donors/d1/", "audit": empty_audit}
    sample = _tissue(donors=["/human_donors/d1/"])
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")

    data = _complete_data([(gex, [rmf], [sample])])
    data["libraries"]["uuid-0"]["human_donors"] = [donor]
    main_df, _ = f.create_dataframe(data)

    assert "human_donors_audit" not in main_df.columns


def test_create_dataframe_dedupes_same_library_twice_on_rmf():
    """Same lib attached via two library buckets should not double MAIN rows."""
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
                (gex, [rmf], [sample]),
            ]
        )
    )

    assert len(main_df) == 1
    assert main_df.iloc[0]["droplet_based_libraries_@id"] == "/droplet_based_libraries/gex/"


def test_sample_df_not_inflated_when_rmf_has_two_libraries():
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")
    cri = _lib("/droplet_based_libraries/cri/", ["CRISPR Guide Capture"], alias="lab:cri")

    main_df, sample_df = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
                (cri, [rmf], [sample]),
            ]
        )
    )

    assert len(main_df) == 2
    assert sample_df is not None
    assert sample_df["raw_matrix_file_alias"].nunique() == 1
    assert len(sample_df) == 1


# --- author_metadata explode ---


def test_author_metadata_dict_exploded_to_columns():
    f = make_flattener()
    sample = _tissue(author_metadata={"mouse litter batch": "A1", "diet": "fasted"})
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
            ]
        )
    )

    # The field name is retained in the column: create_biohub_dataframe selects
    # these columns with re.search('_author_metadata_', k), and
    # strip_author_metadata_column_prefix only drops the prefix later, for BIOHUB
    assert "tissues_author_metadata_mouse_litter_batch" in main_df.columns
    assert "tissues_author_metadata_diet" in main_df.columns
    assert main_df.iloc[0]["tissues_author_metadata_mouse_litter_batch"] == "A1"
    assert main_df.iloc[0]["tissues_author_metadata_diet"] == "fasted"
    assert "tissues_author_metadata" not in main_df.columns


def test_author_metadata_non_dict_kept_as_normal_field():
    f = make_flattener()
    sample = _tissue(author_metadata=None)
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
            ]
        )
    )

    assert "tissues_author_metadata" in main_df.columns
    assert "tissues_mouse_litter_batch" not in main_df.columns


def test_sources_title_extracted_from_embedded_dict():
    f = make_flattener()
    sample = _tissue(sources={"title": "Vendor X"})
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
            ]
        )
    )

    assert main_df.iloc[0]["tissues_sources_title"] == "Vendor X"
    assert main_df.iloc[0]["tissues_sources"] == {"title": "Vendor X"}


def test_sources_title_extracted_from_list_of_dicts():
    f = make_flattener()
    sample = _tissue(sources=[{"title": "Vendor X"}])
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
            ]
        )
    )

    assert main_df.iloc[0]["tissues_sources_title"] == "Vendor X"


def test_sources_without_title_does_not_add_title_column():
    f = make_flattener()
    sample = _tissue(sources={"@id": "/sources/s1/"})
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
            ]
        )
    )

    assert "tissues_sources_title" not in main_df.columns
    assert main_df.iloc[0]["tissues_sources"] == {"@id": "/sources/s1/"}


# --- _join_unique: keep boolean False ---


def test_join_unique_keeps_false():
    f = make_flattener()
    assert f._join_unique([False]) == "False"
    assert f._join_unique([True]) == "True"
    assert f._join_unique([False, True]) == "False; True"


def test_join_unique_still_drops_empty_values():
    f = make_flattener()
    assert f._join_unique([None, "", "  "]) is None
    assert f._join_unique(["a", None, "", "b"]) == "a; b"


def test_create_dataframe_keeps_is_pilot_order_false():
    f = make_flattener()
    f.configs = Configs(
        FIELD_TYPES={},
        OBJECT_CONFIG={
            **MIN_CONFIGS.OBJECT_CONFIG,
            "sequence_file_sets": {
                "api_type": "SequenceFileSet",
                "fields": ["is_pilot_order"],
                "references": {},
            },
        },
    )
    sample = _tissue()
    rmf = _rmf()
    rmf["sequence_file_sets"] = [{"is_pilot_order": False}]
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
            ]
        )
    )

    assert main_df.iloc[0]["sequence_file_sets_is_pilot_order"] == "False"


RAW_MATRIX_FILE_COLUMNS = (
    "raw_matrix_files_is_multiplexed",
    "raw_matrix_files_file_format",
    "raw_matrix_files_file_size",
    "raw_matrix_files_geo_file_name",
    "raw_matrix_files_software",
    "raw_matrix_files_software_version",
)


def test_create_dataframe_copies_raw_matrix_file_fields():
    """File-level fields stay typed: boolean False and integer file_size are not stringified."""
    f = make_flattener()
    sample = _tissue()
    present = _rmf(
        is_multiplexed=False,
        file_format="hdf5",
        file_size=4096,
        geo_file_name="GSM1_matrix.h5",
        software="cellranger",
        software_version="7.1.0",
    )
    also_true = _rmf(
        rmf_id="/raw_matrix_files/r2/",
        alias="lab:rmf2",
        is_multiplexed=True,
        file_format="mtx",
        file_size=8,
        software="kallisto",
        software_version="0.48.0",
    )
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [present], [sample]),
                (gex, [also_true], [sample]),
            ]
        )
    )

    by_alias = main_df.set_index("raw_matrix_file_alias")
    false_row = by_alias.loc["lab:rmf1"]
    # Truthiness, not `is`: pandas may store these as numpy scalars. The string
    # "False" from _join_unique() would be truthy, so this still catches that.
    assert not false_row["raw_matrix_files_is_multiplexed"]
    assert not isinstance(false_row["raw_matrix_files_is_multiplexed"], str)
    assert false_row["raw_matrix_files_file_format"] == "hdf5"
    assert false_row["raw_matrix_files_file_size"] == 4096
    assert not isinstance(false_row["raw_matrix_files_file_size"], (str, float))
    assert false_row["raw_matrix_files_geo_file_name"] == "GSM1_matrix.h5"
    assert false_row["raw_matrix_files_software"] == "cellranger"
    assert false_row["raw_matrix_files_software_version"] == "7.1.0"
    assert by_alias.loc["lab:rmf2", "raw_matrix_files_is_multiplexed"]


def test_create_dataframe_nulls_omitted_raw_matrix_file_fields():
    f = make_flattener()
    sample = _tissue()
    omitted = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(_complete_data([(gex, [omitted], [sample])]))

    for column in RAW_MATRIX_FILE_COLUMNS:
        assert pd.isna(main_df.iloc[0][column])


GEO_NAME_WARNING = "RawMatrixFile(s) have no geo_file_name"


def test_warns_listing_every_raw_matrix_file_without_geo_file_name(capsys):
    f = make_flattener()
    sample = _tissue()
    named = _rmf(geo_file_name="GSM1_matrix.h5")
    unnamed = _rmf(rmf_id="/raw_matrix_files/r2/", alias="lab:rmf2")
    blank = _rmf(rmf_id="/raw_matrix_files/r3/", alias="lab:rmf3", geo_file_name="  ")
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    main_df, _ = f.create_dataframe(
        _complete_data([(gex, [named], [sample]), (gex, [blank, unnamed], [sample])])
    )

    out = capsys.readouterr().out
    assert f"====WARNING==== 2 {GEO_NAME_WARNING}" in out
    block = out[out.index(GEO_NAME_WARNING) :].splitlines()
    assert (
        f"====WARNING==== 2 {GEO_NAME_WARNING}; "
        'their "processed data file" and md5_checksums.tsv "file name" cells are left empty:'
    ) in out.splitlines()
    assert block[1:3] == [
        "  /raw_matrix_files/r2/ (lab:rmf2)",
        "  /raw_matrix_files/r3/ (lab:rmf3)",
    ]
    assert "/raw_matrix_files/r1/" not in "\n".join(block[:3])
    assert len(main_df) == 3


def test_warns_once_per_file_shared_by_several_libraries(capsys):
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")
    cri = _lib("/droplet_based_libraries/cri/", ["CRISPR Guide Capture"], alias="lab:cri")

    f.create_dataframe(_complete_data([(cri, [rmf], [sample]), (gex, [rmf], [sample])]))

    out = capsys.readouterr().out
    assert f"====WARNING==== 1 {GEO_NAME_WARNING}" in out
    assert out.splitlines().count("  /raw_matrix_files/r1/ (lab:rmf1)") == 1


def test_no_geo_file_name_warning_when_every_file_is_named(capsys):
    f = make_flattener()
    sample = _tissue()
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"])

    f.create_dataframe(_complete_data([(gex, [_rmf(geo_file_name="GSM1.h5")], [sample])]))

    assert GEO_NAME_WARNING not in capsys.readouterr().out


def test_create_dataframe_shares_raw_matrix_file_fields_across_libraries():
    f = make_flattener()
    sample = _tissue()
    rmf = _rmf(
        is_multiplexed=True,
        file_format="hdf5",
        file_size=4096,
        geo_file_name="GSM1_matrix.h5",
        software="cellranger",
        software_version="7.1.0",
    )
    gex = _lib("/droplet_based_libraries/gex/", ["Gene Expression"], alias="lab:gex")
    cri = _lib("/droplet_based_libraries/cri/", ["CRISPR Guide Capture"], alias="lab:cri")

    main_df, _ = f.create_dataframe(
        _complete_data(
            [
                (gex, [rmf], [sample]),
                (cri, [rmf], [sample]),
            ]
        )
    )

    assert len(main_df) == 2
    for column in RAW_MATRIX_FILE_COLUMNS:
        assert set(main_df[column]) == {main_df.iloc[0][column]}
    assert main_df.iloc[0]["raw_matrix_files_is_multiplexed"]
    assert main_df.iloc[0]["raw_matrix_files_file_size"] == 4096


def test_biohub_tissue_type_from_tissues_cell_lines_or_both():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [
                ["Tissue", "Biosample", "Item"],
                None,
                ["Tissue", "Biosample", "Item"],
            ],
            "cell_lines_@type": [
                None,
                ["CellLine", "Biosample", "Item"],
                ["CellLine", "Biosample", "Item"],
            ],
            "tissues_sample_terms_term_id": ["UBERON:0002048", None, "UBERON:0002048"],
            "cell_lines_sample_terms_term_id": [None, "CL:0000000", None],
            "tissues_developmental_stages_term_id": ["HsapDv:0000087", None, "HsapDv:0000087"],
            "tissues_multiplexing_barcodes": ["BC001", None, "BC003"],
            "cell_lines_multiplexing_barcodes": [None, "BC005", None],
            "tissues_suspension_type": ["cell", None, "cell"],
            "cell_lines_suspension_type": [None, "cell", None],
            "tissues_preservation_method": ["fresh", None, "fresh"],
            "cell_lines_preservation_method": [None, "frozen", None],
            "human_donors_cxg_donor_id": ["donor1", "donor2", "donor3"],
            "human_donors_sex": ["female", "male", "female"],
            "human_donors_ethnicities_term_id": [
                "HANCESTRO:0005",
                "HANCESTRO:0008",
                "HANCESTRO:0005",
            ],
            "human_donors_taxa_term_id": [
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
            ],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df["tissue_type"]) == ["tissue", "cell line", "tissue"]
    assert list(biohub_df["tissue_ontology_term_id"]) == [
        "UBERON:0002048",
        "CL:0000000",
        "UBERON:0002048",
    ]
    assert list(biohub_df["development_stage_ontology_term_id"]) == [
        "HsapDv:0000087",
        "na",
        "HsapDv:0000087",
    ]
    assert list(biohub_df["donor_id"]) == ["donor1", "na", "donor3"]
    assert list(biohub_df["sex_ontology_term_id"]) == ["PATO:0000383", "na", "PATO:0000383"]
    assert list(biohub_df["self_reported_ethnicity_ontology_term_id"]) == [
        "HANCESTRO:0005",
        "na",
        "HANCESTRO:0005",
    ]
    assert list(biohub_df["organism_ontology_term_id"]) == [
        "NCBITaxon:9606",
        "NCBITaxon:9606",
        "NCBITaxon:9606",
    ]
    assert list(biohub_df["sample_probe_barcode"]) == ["BC001", "BC005", "BC003"]
    assert list(biohub_df["suspension_type"]) == ["cell", "cell", "cell"]
    assert list(biohub_df["preservation_method"]) == ["fresh", "frozen", "fresh"]


def test_biohub_assay_ontology_term_id_from_plate_library():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1"],
            "plate_based_libraries_library_construction_technology_term_id": ["EFO:0030004"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df["assay_ontology_term_id"]) == ["EFO:0030004"]


def test_biohub_intended_cell_types_from_cell_lines_and_organoids():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1", "S2", "S3"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"] * 3,
            "cell_lines_intended_cell_types_term_name": [["hepatocyte"], None, None],
            "organoids_intended_cell_types_term_name": [
                None,
                ["neuron", "astrocyte"],
                None,
            ],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert "cell_lines_intended_cell_types_term_name" not in biohub_df.columns
    assert "organoids_intended_cell_types_term_name" not in biohub_df.columns
    values = list(biohub_df["intended_cell_types"])
    assert values[:2] == ["hepatocyte", "neuron|astrocyte"]
    assert pd.isna(values[2])


def test_biohub_plate_library_names_barcode_column_hash_index():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1"],
            "tissues_multiplexing_barcodes": [["BC001", "CR001"]],
            "plate_based_libraries_@id": ["/plate_based_libraries/p1/"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df["hash_index"]) == ["BC001|CR001"]
    assert "sample_probe_barcode" not in biohub_df.columns
    assert "plate_based_libraries_@id" not in biohub_df.columns


def test_multiplexed_plate_biohub_names_barcode_column_hash_index():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "raw_matrix_files_is_multiplexed": [True, True],
            "raw_file_samples": ["H1; H2", "H1; H2"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606"],
            "plate_based_libraries_@id": [
                "/plate_based_libraries/p1/",
                "/plate_based_libraries/p1/",
            ],
        }
    )
    sample_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "tissues_sample_name": ["H1", "H2"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606"],
            "tissues_multiplexing_barcodes": ["BC001", "BC002"],
        }
    )

    biohub_df = f.create_biohub_dataframe(f.biohub_source_dataframe(main_df, sample_df))
    by_name = biohub_df.set_index("sample_name")

    assert list(by_name.loc[["H1", "H2"], "hash_index"]) == ["BC001", "BC002"]
    assert "sample_probe_barcode" not in biohub_df.columns
    assert "plate_based_libraries_@id" not in biohub_df.columns


def test_biohub_plate_library_maps_rt_index():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1"],
            "tissues_RT_indexes": [["SCALEQUANT-A1", "SCALEQUANT-B1"]],
            "plate_based_libraries_@id": ["/plate_based_libraries/p1/"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df["RT_index"]) == ["SCALEQUANT-A1,SCALEQUANT-B1"]
    assert "tissues_RT_indexes" not in biohub_df.columns
    assert "plate_based_libraries_@id" not in biohub_df.columns


def test_biohub_droplet_omits_rt_index():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1"],
            "tissues_RT_indexes": [["SCALEQUANT-A1", "SCALEQUANT-B1"]],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert "RT_index" not in biohub_df.columns
    assert "tissues_RT_indexes" not in biohub_df.columns


def test_multiplexed_plate_biohub_keeps_per_sample_rt_index():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "raw_matrix_files_is_multiplexed": [True, True],
            "raw_file_samples": ["H1; H2", "H1; H2"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606"],
            "plate_based_libraries_@id": [
                "/plate_based_libraries/p1/",
                "/plate_based_libraries/p1/",
            ],
        }
    )
    sample_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "tissues_sample_name": ["H1", "H2"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606"],
            "tissues_RT_indexes": [["SCALEQUANT-A1"], ["SCALEQUANT-B1", "SCALEQUANT-C1"]],
        }
    )

    biohub_df = f.create_biohub_dataframe(f.biohub_source_dataframe(main_df, sample_df))
    by_name = biohub_df.set_index("sample_name")

    assert list(by_name.loc[["H1", "H2"], "RT_index"]) == [
        "SCALEQUANT-A1",
        "SCALEQUANT-B1,SCALEQUANT-C1",
    ]
    assert "tissues_RT_indexes" not in biohub_df.columns
    assert "plate_based_libraries_@id" not in biohub_df.columns


def test_biohub_empty_development_stage_defaults_to_unknown():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                None,
            ],
            "cell_lines_@type": [
                None,
                None,
                None,
                None,
                ["CellLine", "Biosample", "Item"],
            ],
            "tissues_sample_terms_term_id": [
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
                None,
            ],
            "cell_lines_sample_terms_term_id": [None, None, None, None, "CL:0000000"],
            "tissues_developmental_stages_term_id": ["", None, pd.NA, "HsapDv:0000087", None],
            "human_donors_cxg_donor_id": ["donor1", "donor2", "donor3", "donor4", "donor5"],
            "human_donors_sex": ["female", "female", "female", "female", "male"],
            "human_donors_ethnicities_term_id": [
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0008",
            ],
            "human_donors_taxa_term_id": [
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
            ],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df["tissue_type"]) == [
        "tissue",
        "tissue",
        "tissue",
        "tissue",
        "cell line",
    ]
    assert list(biohub_df["development_stage_ontology_term_id"]) == [
        "unknown",
        "unknown",
        "unknown",
        "HsapDv:0000087",
        "na",
    ]


def test_biohub_sex_ontology_term_id_mapping():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                None,
            ],
            "cell_lines_@type": [
                None,
                None,
                None,
                None,
                None,
                None,
                ["CellLine", "Biosample", "Item"],
            ],
            "tissues_sample_terms_term_id": [
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
                None,
            ],
            "cell_lines_sample_terms_term_id": [
                None,
                None,
                None,
                None,
                None,
                None,
                "CL:0000000",
            ],
            "tissues_developmental_stages_term_id": [
                "HsapDv:0000087",
                "HsapDv:0000087",
                "HsapDv:0000087",
                "HsapDv:0000087",
                "HsapDv:0000087",
                "HsapDv:0000087",
                None,
            ],
            "human_donors_cxg_donor_id": [
                "donor1",
                "donor2",
                "donor3",
                "donor4",
                "donor5",
                "donor6",
                "donor7",
            ],
            "human_donors_sex": [
                "unspecified",
                "mixed",
                "female",
                "hermaphrodite",
                "female; male",
                "female; hermaphrodite",
                "unspecified",
            ],
            "human_donors_ethnicities_term_id": [
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0005",
                "HANCESTRO:0008",
            ],
            "human_donors_taxa_term_id": [
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
            ],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df["tissue_type"]) == [
        "tissue",
        "tissue",
        "tissue",
        "tissue",
        "tissue",
        "tissue",
        "cell line",
    ]
    assert list(biohub_df["sex_ontology_term_id"]) == [
        "unknown",
        "unknown",
        "PATO:0000383",
        "PATO:0001340",
        "unknown",
        "unknown",
        "na",
    ]


def test_biohub_preservation_method_defaults_to_unknown():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
            ],
            "tissues_sample_terms_term_id": [
                "UBERON:0002048",
                "UBERON:0002048",
                "UBERON:0002048",
            ],
            "tissues_preservation_method": ["fresh", None, ""],
            "human_donors_cxg_donor_id": ["donor1", "donor2", "donor3"],
            "human_donors_sex": ["female", "female", "female"],
            "human_donors_taxa_term_id": [
                "NCBITaxon:9606",
                "NCBITaxon:9606",
                "NCBITaxon:9606",
            ],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["preservation_method"]) == ["fresh", "unknown", "unknown"]

    main_df_no_preservation = main_df.drop(columns=["tissues_preservation_method"])
    biohub_df_missing = f.create_biohub_dataframe(main_df_no_preservation)
    assert list(biohub_df_missing["preservation_method"]) == ["unknown", "unknown", "unknown"]


def test_biohub_source_from_every_sample_type():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1", "S2", "S3", "S4"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"] * 4,
            "tissues_sources_title": ["JAX", None, None, None],
            "cell_lines_sources_title": [None, "ATCC", None, None],
            "organoids_sources_title": [None, None, "Vendor O", None],
            "primary_cell_cultures_sources_title": [None, None, None, "Vendor P"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert list(biohub_df.columns).count("source") == 1
    assert list(biohub_df["source"]) == ["JAX", "ATCC", "Vendor O", "Vendor P"]
    assert not [c for c in biohub_df.columns if c.endswith("_sources_title")]


def test_biohub_omits_source_without_sources_title():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_file_samples": ["S1"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)

    assert "source" not in biohub_df.columns


def test_multiplexed_biohub_keeps_per_sample_cell_line_source():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1"],
            "raw_matrix_files_is_multiplexed": [True],
            "raw_file_samples": ["C1; C2"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
            "cell_lines_sources_title": ["ATCC; Vendor X"],
        }
    )
    sample_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "cell_lines_sample_name": ["C1", "C2"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606"],
            "cell_lines_sources_title": ["ATCC", "Vendor X"],
        }
    )

    biohub_df = f.create_biohub_dataframe(f.biohub_source_dataframe(main_df, sample_df))
    by_name = biohub_df.set_index("sample_name")

    assert list(by_name.loc[["C1", "C2"], "source"]) == ["ATCC", "Vendor X"]


# --- multiplexed raw matrix files: one file carrying several samples ---

MULTIPLEX_CONFIGS = Configs(
    FIELD_TYPES={},
    OBJECT_CONFIG={
        "droplet_based_libraries": {
            "api_type": "DropletBasedLibrary",
            "fields": ["@id", "feature_types", "CRO_group_identifier", "aliases"],
            "references": {},
        },
        "tissues": {
            "api_type": "Tissue",
            "fields": ["@id", "aliases", "sample_name", "suspension_type", "selection_kits"],
            "references": {},
        },
    },
)


def _multiplex_flattener():
    f = DB2Flattener.__new__(DB2Flattener)
    f.connection = None
    f.configs = MULTIPLEX_CONFIGS
    f.gatherer = None
    return f


def _mx_tissue(sample_id, alias, suspension_type="cell", selection_kits=None, sample_name=None):
    return {
        "@id": sample_id,
        "@type": ["Tissue"],
        "uuid": f"uuid-{sample_id.strip('/').split('/')[-1]}",
        "aliases": [alias],
        "sample_name": sample_name,
        "suspension_type": suspension_type,
        "selection_kits": selection_kits,
    }


def _mx_run(tissues):
    """One library, one raw matrix file, carrying every tissue given."""
    rmf = {
        "@id": "/raw_matrix_files/r1/",
        "uuid": "uuid-r1",
        "aliases": ["lab:rmf1"],
        "samples": [t["@id"] for t in tissues],
    }
    lib = _lib("/droplet_based_libraries/d1/", ["Gene Expression"])
    return _multiplex_flattener().create_dataframe(_complete_data([(lib, [rmf], tissues)]))


MX_TWO = [
    _mx_tissue("/tissues/s1/", "lab:H1", "cell", ["EasySep A"], sample_name="Heart 1"),
    _mx_tissue("/tissues/s2/", "lab:H2", "nucleus", ["EasySep B"], sample_name="Heart 2"),
]


def test_multiplexed_file_gives_samples_a_row_each():
    """The point of the fix: neither sample is lost to the joined-alias merge."""
    _, sample_df = _mx_run(MX_TWO)

    assert len(sample_df) == 2
    assert list(sample_df["tissues_aliases"]) == [["lab:H1"], ["lab:H2"]]
    assert list(sample_df["raw_matrix_file_alias"]) == ["lab:rmf1", "lab:rmf1"]
    assert list(sample_df["tissues_suspension_type"]) == ["cell", "nucleus"]


def test_multiplexed_file_keeps_main_one_row_per_library():
    """MAIN must not be multiplied by the file's sample count."""
    main_df, _ = _mx_run(MX_TWO)

    assert len(main_df) == 1
    assert main_df.loc[0, "raw_file_samples"] == "Heart 1; Heart 2"


def test_samples_sharing_alias_and_name_stay_separate_by_uuid():
    twins = [
        _mx_tissue("/tissues/s1/", "lab:H1", "cell", sample_name="Heart"),
        _mx_tissue("/tissues/s2/", "lab:H1", "nucleus", sample_name="Heart"),
    ]
    main_df, sample_df = _mx_run(twins)

    assert list(sample_df["sample_uuid"]) == ["uuid-s1", "uuid-s2"]
    assert list(sample_df["tissues_suspension_type"]) == ["cell", "nucleus"]
    assert main_df.loc[0, "tissues_suspension_type"] == "cell; nucleus"


def test_sample_without_uuid_raises():
    tissue = _mx_tissue("/tissues/s1/", "lab:H1", sample_name="Heart")
    del tissue["uuid"]

    with pytest.raises(ValueError, match="/tissues/s1/"):
        _mx_run([tissue])


def test_sample_uuid_stays_off_main():
    main_df, sample_df = _mx_run(MX_TWO)

    assert "sample_uuid" in sample_df.columns
    assert "sample_uuid" not in main_df.columns


def test_raw_files_sharing_alias_stay_separate_by_uuid():
    t1 = _mx_tissue("/tissues/s1/", "lab:H1", "cell", sample_name="Heart 1")
    t2 = _mx_tissue("/tissues/s2/", "lab:H2", "nucleus", sample_name="Heart 2")
    rmfs = [
        {"@id": "/raw_matrix_files/r1/", "uuid": "uuid-r1", "aliases": ["lab:rmf"]},
        {"@id": "/raw_matrix_files/r2/", "uuid": "uuid-r2", "aliases": ["lab:rmf"]},
    ]
    rmfs[0]["samples"] = [t1["@id"]]
    rmfs[1]["samples"] = [t2["@id"]]
    lib = _lib("/droplet_based_libraries/d1/", ["Gene Expression"])

    main_df, sample_df = _multiplex_flattener().create_dataframe(
        _complete_data([(lib, rmfs, [t1, t2])])
    )

    by_file = main_df.set_index("raw_matrix_file_uuid")
    assert list(main_df["raw_matrix_file_alias"]) == ["lab:rmf", "lab:rmf"]
    assert by_file.loc["uuid-r1", "tissues_suspension_type"] == "cell"
    assert by_file.loc["uuid-r2", "tissues_suspension_type"] == "nucleus"
    assert list(sample_df["raw_matrix_file_uuid"]) == ["uuid-r1", "uuid-r2"]


def test_raw_file_without_uuid_raises():
    rmf = {"@id": "/raw_matrix_files/r1/", "aliases": ["lab:rmf1"], "samples": ["/tissues/s1/"]}
    lib = _lib("/droplet_based_libraries/d1/", ["Gene Expression"])

    with pytest.raises(ValueError, match="/raw_matrix_files/r1/"):
        _multiplex_flattener().create_dataframe(_complete_data([(lib, [rmf], [MX_TWO[0]])]))


def test_main_has_one_raw_matrix_file_alias_column():
    main_df, _ = _mx_run(MX_TWO)

    assert list(main_df["raw_matrix_file_uuid"]) == ["uuid-r1"]
    assert list(main_df.columns).count("raw_matrix_file_alias") == 1
    assert not any(col.startswith("raw_matrix_file_alias_") for col in main_df.columns)
    assert list(main_df.columns).count("raw_matrix_files_geo_file_name") == 1
    assert not any(col.startswith("raw_matrix_files_geo_file_name_") for col in main_df.columns)


def test_raw_file_samples_uses_sample_name_not_alias():
    main_df, sample_df = _mx_run(MX_TWO)

    assert main_df.loc[0, "raw_file_samples"] == "Heart 1; Heart 2"
    assert list(sample_df["tissues_aliases"]) == [["lab:H1"], ["lab:H2"]]
    assert list(sample_df["tissues_sample_name"]) == ["Heart 1", "Heart 2"]
    assert "sample_alias" not in sample_df.columns
    assert "sample_alias" not in main_df.columns


def test_library_embedded_samples_get_sample_name():
    """The API embeds library samples without sample_name; create_dataframe adds it."""
    rmf = {
        "@id": "/raw_matrix_files/r1/",
        "uuid": "uuid-r1",
        "aliases": ["lab:rmf1"],
        "samples": [t["@id"] for t in MX_TWO],
    }
    lib = _lib("/droplet_based_libraries/d1/", ["Gene Expression"])
    embedded = [
        {"@id": "/tissues/s1/", "aliases": ["lab:H1"], "multiplexing_barcodes": ["BC001"]},
        {"@id": "/tissues/s2/", "aliases": ["lab:H2"], "multiplexing_barcodes": ["BC002"]},
    ]
    lib["samples"] = embedded
    configs = Configs(
        FIELD_TYPES={},
        OBJECT_CONFIG={
            **MULTIPLEX_CONFIGS.OBJECT_CONFIG,
            "droplet_based_libraries": {
                **MULTIPLEX_CONFIGS.OBJECT_CONFIG["droplet_based_libraries"],
                "fields": [
                    *MULTIPLEX_CONFIGS.OBJECT_CONFIG["droplet_based_libraries"]["fields"],
                    "samples",
                ],
            },
        },
    )
    f = _multiplex_flattener()
    f.configs = configs

    main_df, _ = f.create_dataframe(_complete_data([(lib, [rmf], MX_TWO)]))

    samples = main_df.loc[0, "droplet_based_libraries_samples"]
    assert [s["sample_name"] for s in samples] == ["Heart 1", "Heart 2"]
    assert "sample_name" not in embedded[0]
    assert f._sample_probe_barcode_map(samples) == "Heart 1 : BC001, Heart 2 : BC002"


def test_unnamed_library_sample_left_out_of_barcode_map_warns_once(capsys):
    """Two libraries embed the unnamed sample; it is reported once."""
    tissues = [MX_TWO[0], _mx_tissue("/tissues/s2/", "lab:H2", "nucleus")]
    rmf = {
        "@id": "/raw_matrix_files/r1/",
        "uuid": "uuid-r1",
        "aliases": ["lab:rmf1"],
        "samples": [t["@id"] for t in tissues],
    }
    embedded = [
        {"@id": "/tissues/s1/", "multiplexing_barcodes": ["BC001"]},
        {"@id": "/tissues/s2/", "multiplexing_barcodes": ["BC002"]},
    ]
    libs = []
    for lib_id, feature_type in (("d1", "Gene Expression"), ("d2", "CRISPR Guide Capture")):
        lib = _lib(f"/droplet_based_libraries/{lib_id}/", [feature_type])
        lib["samples"] = embedded
        libs.append((lib, [rmf], tissues))
    f = _multiplex_flattener()
    f.configs = Configs(
        FIELD_TYPES={},
        OBJECT_CONFIG={
            **MULTIPLEX_CONFIGS.OBJECT_CONFIG,
            "droplet_based_libraries": {
                **MULTIPLEX_CONFIGS.OBJECT_CONFIG["droplet_based_libraries"],
                "fields": [
                    *MULTIPLEX_CONFIGS.OBJECT_CONFIG["droplet_based_libraries"]["fields"],
                    "samples",
                ],
            },
        },
    )

    main_df, _ = f.create_dataframe(_complete_data(libs))

    samples = main_df.loc[0, "droplet_based_libraries_samples"]
    assert f._sample_probe_barcode_map(samples) == "Heart 1 : BC001"
    out = capsys.readouterr().out
    assert out.count("left out of the sample_name : barcode map") == 1
    assert (
        "1 library sample(s) have no sample_name and are left out of the "
        "sample_name : barcode map: ['/tissues/s2/']"
    ) in out


def test_named_library_samples_do_not_warn_about_the_barcode_map(capsys):
    _mx_run(MX_TWO)

    assert "barcode map" not in capsys.readouterr().out


def test_multiplexed_file_joins_differing_sample_values_in_main():
    main_df, _ = _mx_run(MX_TWO)

    assert main_df.loc[0, "tissues_aliases"] == "lab:H1; lab:H2"
    assert main_df.loc[0, "tissues_suspension_type"] == "cell; nucleus"
    assert main_df.loc[0, "tissues_selection_kits"] == "EasySep A; EasySep B"


def test_main_lists_each_files_sample_uuids():
    main_df, _ = _mx_run(MX_TWO)

    assert main_df.loc[0, "raw_file_sample_uuids"] == "uuid-s1; uuid-s2"


def test_samples_sharing_a_name_still_title_as_pooled():
    twins = [
        _mx_tissue("/tissues/s1/", "lab:H1", "cell", sample_name="Heart"),
        _mx_tissue("/tissues/s2/", "lab:H2", "cell", sample_name="Heart"),
    ]
    main_df, _ = _mx_run(twins)

    assert main_df.loc[0, "raw_file_samples"] == "Heart"
    assert "pooled" in DB2Flattener._geo_title(main_df.loc[0])


def test_unnamed_sample_warns_and_still_titles_as_pooled(capsys):
    samples = [
        _mx_tissue("/tissues/s1/", "lab:H1", "cell", sample_name="Heart"),
        _mx_tissue("/tissues/s2/", "lab:H2", "cell"),
    ]
    main_df, _ = _mx_run(samples)

    assert main_df.loc[0, "raw_file_samples"] == "Heart"
    assert "pooled" in DB2Flattener._geo_title(main_df.loc[0])
    out = capsys.readouterr().out
    assert "1 sample(s) have no sample_name" in out
    assert "/tissues/s2/" in out


def _ordered_run(files):
    """files: (raw matrix file id, CRO order, [tissues]) per file, all on one library."""
    f = _multiplex_flattener()
    f.configs = Configs(
        FIELD_TYPES={},
        OBJECT_CONFIG={
            **MULTIPLEX_CONFIGS.OBJECT_CONFIG,
            "sequence_file_sets": {
                "api_type": "SequenceFileSet",
                "fields": ["CRO_order"],
                "references": {},
            },
        },
    )
    rmfs, tissues = [], []
    for rmf_id, order, file_tissues in files:
        rmfs.append(
            {
                "@id": rmf_id,
                "uuid": f"uuid-{rmf_id.strip('/').split('/')[-1]}",
                "aliases": ["lab:rmf"],
                "samples": [t["@id"] for t in file_tissues],
                "sequence_file_sets": [{"CRO_order": order}],
            }
        )
        tissues.extend(t for t in file_tissues if t not in tissues)
    lib = _lib("/droplet_based_libraries/d1/", ["Gene Expression"])
    return f.create_dataframe(_complete_data([(lib, rmfs, tissues)]))


def test_samples_sharing_a_name_warn_once(capsys):
    twins = [
        _mx_tissue("/tissues/s1/", "lab:H1", sample_name="Heart"),
        _mx_tissue("/tissues/s2/", "lab:H2", sample_name="Heart"),
    ]
    _ordered_run([("/raw_matrix_files/r1/", "ORD-1", twins)])

    out = capsys.readouterr().out
    assert out.count('sample_name "Heart"') == 1
    assert (
        '====WARNING==== sample_name "Heart" is shared by 2 samples:\n'
        "  /tissues/s1/ (CRO order ORD-1)\n"
        "  /tissues/s2/ (CRO order ORD-1)"
    ) in out


def test_shared_name_across_files_lists_each_samples_own_order(capsys):
    t1 = _mx_tissue("/tissues/s1/", "lab:H1", sample_name="Heart")
    t2 = _mx_tissue("/tissues/s2/", "lab:H2", sample_name="Heart")
    _ordered_run(
        [
            ("/raw_matrix_files/r1/", "ORD-1", [t1]),
            ("/raw_matrix_files/r2/", "ORD-2", [t2]),
        ]
    )

    out = capsys.readouterr().out
    assert "  /tissues/s1/ (CRO order ORD-1)\n  /tissues/s2/ (CRO order ORD-2)" in out


def test_distinct_sample_names_do_not_warn(capsys):
    _ordered_run([("/raw_matrix_files/r1/", "ORD-1", MX_TWO)])

    assert "is shared by" not in capsys.readouterr().out


def test_one_sample_on_two_files_does_not_warn(capsys):
    """The same uuid on two files is one sample; its orders are both files'."""
    t1 = _mx_tissue("/tissues/s1/", "lab:H1", sample_name="Heart")
    _ordered_run(
        [
            ("/raw_matrix_files/r1/", "ORD-1", [t1]),
            ("/raw_matrix_files/r2/", "ORD-2", [t1]),
        ]
    )

    assert "is shared by" not in capsys.readouterr().out


def test_single_sample_file_is_not_pooled():
    main_df, _ = _mx_run([MX_TWO[0]])

    assert main_df.loc[0, "raw_file_sample_uuids"] == "uuid-s1"
    assert "pooled" not in (DB2Flattener._geo_title(main_df.loc[0]) or "")


def test_sample_with_several_aliases_keeps_them_all_raw():
    """tissues_aliases is a list here, so building the sample rows must not hash it."""
    tissues = [
        {**MX_TWO[0], "aliases": ["lab:H1", "other-lab:heart-1"]},
        MX_TWO[1],
    ]
    main_df, sample_df = _mx_run(tissues)

    assert list(sample_df["tissues_aliases"]) == [["lab:H1", "other-lab:heart-1"], ["lab:H2"]]
    assert main_df.loc[0, "tissues_aliases"] == "lab:H1; lab:H2; other-lab:heart-1"


def test_multiplexed_file_does_not_repeat_a_shared_value():
    """Both samples agreeing is one value, not 'cell; cell'."""
    both_cell = [
        _mx_tissue("/tissues/s1/", "lab:H1", "cell"),
        _mx_tissue("/tissues/s2/", "lab:H2", "cell"),
    ]
    main_df, sample_df = _mx_run(both_cell)

    assert len(sample_df) == 2
    assert main_df.loc[0, "tissues_suspension_type"] == "cell"


def test_single_sample_file_passes_its_values_through_unchanged():
    """A list-valued field stays a list rather than being joined into a string."""
    main_df, sample_df = _mx_run([MX_TWO[0]])

    assert len(sample_df) == 1
    assert main_df.loc[0, "tissues_selection_kits"] == ["EasySep A"]
    assert main_df.loc[0, "tissues_suspension_type"] == "cell"


def test_multiplexed_biohub_uses_sample_name():
    """Multiplexed files are one Biohub row per sample; other files stay on main."""
    f = DB2Flattener.__new__(DB2Flattener)
    f.connection = None
    f.configs = Configs(
        FIELD_TYPES={},
        OBJECT_CONFIG={
            "droplet_based_libraries": {
                "api_type": "DropletBasedLibrary",
                "fields": [
                    "@id",
                    "feature_types",
                    "aliases",
                    "library_construction_technology",
                ],
                "references": {},
            },
            "tissues": {
                "api_type": "Tissue",
                "fields": [
                    "@id",
                    "aliases",
                    "sample_name",
                    "suspension_type",
                    "multiplexing_barcodes",
                ],
                "references": {},
            },
            "sequence_file_sets": {
                "api_type": "SequenceFileSet",
                "fields": ["is_pilot_order"],
                "references": {},
            },
        },
    )

    def tissue(sample_id, alias, suspension_type, barcode):
        return {
            "@id": sample_id,
            "@type": ["Tissue"],
            "uuid": f"uuid-{sample_id.strip('/').split('/')[-1]}",
            "aliases": [alias],
            "sample_name": f"{alias.split(':', 1)[1]} name",
            "suspension_type": suspension_type,
            "multiplexing_barcodes": barcode,
        }

    def assay_lib(lib_id, term_id):
        lib = _lib(lib_id, ["Gene Expression"])
        lib["library_construction_technology"] = {
            "@id": f"/controlled_terms/{term_id}/",
            "term_name": term_id,
        }
        return lib

    pooled = [
        tissue("/tissues/s1/", "lab:H1", "cell", "BC001"),
        tissue("/tissues/s2/", "lab:H2", "nucleus", "BC002"),
    ]
    pooled_file = {
        "@id": "/raw_matrix_files/r1/",
        "uuid": "uuid-r1",
        "aliases": ["lab:rmf1"],
        "geo_file_name": "GSM1_matrix.h5",
        "samples": [sample["@id"] for sample in pooled],
        "is_multiplexed": True,
        "sequence_file_sets": [{"is_pilot_order": True}],
    }
    separate = [
        tissue("/tissues/s3/", "lab:S1", "cell", "BC003"),
        tissue("/tissues/s4/", "lab:S2", "nucleus", "BC004"),
    ]
    separate_file = {
        "@id": "/raw_matrix_files/r2/",
        "uuid": "uuid-r2",
        "aliases": ["lab:rmf2"],
        "geo_file_name": "GSM2_matrix.h5",
        "samples": [sample["@id"] for sample in separate],
        "is_multiplexed": False,
        "sequence_file_sets": [{"is_pilot_order": False}],
    }

    main_df, sample_df = f.create_dataframe(
        _complete_data(
            [
                (assay_lib("/droplet_based_libraries/a/", "EFO:0000002"), [pooled_file], pooled),
                (assay_lib("/droplet_based_libraries/b/", "EFO:0000001"), [pooled_file], pooled),
                (
                    assay_lib("/droplet_based_libraries/c/", "EFO:0000003"),
                    [separate_file],
                    separate,
                ),
            ]
        )
    )
    # create_biohub_dataframe reads organism_ontology_term_id; this fixture has no donors.
    main_df["human_donors_taxa_term_id"] = "NCBITaxon:10090"
    sample_df["human_donors_taxa_term_id"] = "NCBITaxon:10090"
    main_df = split_controlled_term_columns(main_df)
    sample_df = split_controlled_term_columns(sample_df)

    biohub_samples = sample_df.copy()
    samples_sheet = f.create_samples_dataframe(sample_df)
    pd.testing.assert_frame_equal(sample_df, biohub_samples)
    pooled_samples = samples_sheet.loc[
        samples_sheet["processed data file"] == "GSM1_matrix.h5", "pre_pooled_sample"
    ]
    assert list(pooled_samples) == ["H1 name", "H2 name"]

    biohub_df = f.create_biohub_dataframe(f.biohub_source_dataframe(main_df, biohub_samples))
    by_name = biohub_df.set_index("sample_name")

    assert set(by_name.index) == {"H1 name", "H2 name", "S1 name; S2 name"}
    assert by_name.loc["H1 name", "suspension_type"] == "cell"
    assert by_name.loc["H2 name", "suspension_type"] == "nucleus"
    assert by_name.loc["H1 name", "sample_probe_barcode"] == "BC001"
    assert by_name.loc["H2 name", "sample_probe_barcode"] == "BC002"
    assert by_name.loc["H1 name", "assay_ontology_term_id"] == "EFO:0000001; EFO:0000002"
    assert by_name.loc["H2 name", "assay_ontology_term_id"] == "EFO:0000001; EFO:0000002"
    assert by_name.loc["H1 name", "is_pilot_data"] == "True"
    assert by_name.loc["H2 name", "is_pilot_data"] == "True"
    assert by_name.loc["S1 name; S2 name", "suspension_type"] == "cell; nucleus"
    assert by_name.loc["S1 name; S2 name", "assay_ontology_term_id"] == "EFO:0000003"
    assert by_name.loc["S1 name; S2 name", "sample_probe_barcode"] == "BC003; BC004"


def test_multiplexed_biohub_broadcasts_main_only_author_metadata():
    """A MAIN-only author-metadata column is copied; a sample column is not replaced."""
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "raw_matrix_files_is_multiplexed": [True, True],
            "raw_file_samples": ["H1; H2", "H1; H2"],
            "human_donors_taxa_term_id": ["NCBITaxon:10090", "NCBITaxon:10090"],
            "droplet_based_libraries_author_metadata_batch": ["JSS1", "JSS1"],
            "tissues_author_metadata_note": ["note-a; note-b", "note-a; note-b"],
        }
    )
    sample_df = pd.DataFrame(
        {
            "raw_matrix_file_uuid": ["uuid-rmf1", "uuid-rmf1"],
            "raw_matrix_file_alias": ["rmf1", "rmf1"],
            "tissues_sample_name": ["H1", "H2"],
            "human_donors_taxa_term_id": ["NCBITaxon:10090", "NCBITaxon:10090"],
            "tissues_author_metadata_note": ["note-a", "note-b"],
        }
    )

    biohub_df = f.create_biohub_dataframe(f.biohub_source_dataframe(main_df, sample_df))
    by_name = biohub_df.set_index("sample_name")

    assert list(by_name.loc[["H1", "H2"], "batch"]) == ["JSS1", "JSS1"]
    assert list(by_name.loc[["H1", "H2"], "note"]) == ["note-a", "note-b"]


# --- _combine_sample_values ---


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        pytest.param(["cell"], "cell", id="one-value-passes-through"),
        pytest.param(["cell", "cell"], "cell", id="identical-values-collapse"),
        pytest.param(["cell", "nucleus"], "cell; nucleus", id="distinct-values-join"),
        pytest.param([["A"]], ["A"], id="lone-list-is-not-joined"),
        pytest.param([None, "cell"], "cell", id="empty-values-ignored"),
        pytest.param([None, None], None, id="all-empty"),
        pytest.param([], None, id="no-values"),
    ],
)
def test_combine_sample_values(values, expected):
    assert make_flattener()._combine_sample_values(values) == expected


def test_combine_sample_values_keeps_controlled_terms_as_dicts():
    """_join_unique would str() these, and the term columns could not be split."""
    blood = {"@id": "/controlled_terms/UBERON:1/", "term_name": "blood"}
    liver = {"@id": "/controlled_terms/UBERON:2/", "term_name": "liver"}

    assert make_flattener()._combine_sample_values([blood, liver]) == [blood, liver]


def test_combine_sample_values_keeps_dicts_that_are_not_terms():
    """An embedded 'sources' has no '@id', so it must not be deduped away."""
    one = {"title": "Vendor X"}
    two = {"title": "Vendor Y"}

    assert make_flattener()._combine_sample_values([one, two]) == [one, two]


def test_biohub_disease_ontology_term_id_defaults_to_pato():
    f = make_flattener()
    base = {
        "tissues_@type": [
            ["Tissue", "Biosample", "Item"],
            ["Tissue", "Biosample", "Item"],
            ["Tissue", "Biosample", "Item"],
        ],
        "tissues_sample_terms_term_id": [
            "UBERON:0002048",
            "UBERON:0002048",
            "UBERON:0002048",
        ],
        "human_donors_cxg_donor_id": ["donor1", "donor2", "donor3"],
        "human_donors_sex": ["female", "female", "female"],
        "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606", "NCBITaxon:9606"],
    }

    biohub_absent = f.create_biohub_dataframe(pd.DataFrame(base))
    assert list(biohub_absent["disease_ontology_term_id"]) == [
        "PATO:0000461",
        "PATO:0000461",
        "PATO:0000461",
    ]

    main_df = pd.DataFrame(
        {
            **base,
            "tissues_diseases_term_id": ["MONDO:0005148", None, ""],
        }
    )
    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["disease_ontology_term_id"]) == [
        "MONDO:0005148",
        "PATO:0000461",
        "PATO:0000461",
    ]


def test_biohub_disease_ontology_term_id_sorts_and_joins_multiple():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [["Tissue", "Biosample", "Item"]],
            "tissues_sample_terms_term_id": ["UBERON:0002048"],
            "tissues_diseases_term_id": [["MONDO:0005148", "MONDO:0004992"]],
            "human_donors_cxg_donor_id": ["donor1"],
            "human_donors_sex": ["female"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
        }
    )
    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["disease_ontology_term_id"]) == ["MONDO:0004992 || MONDO:0005148"]


def test_biohub_experimental_condition_ontology_term_id_defaults():
    f = make_flattener()
    base = {
        "tissues_@type": [
            ["Tissue", "Biosample", "Item"],
            ["Tissue", "Biosample", "Item"],
            ["Tissue", "Biosample", "Item"],
        ],
        "tissues_sample_terms_term_id": [
            "UBERON:0002048",
            "UBERON:0002048",
            "UBERON:0002048",
        ],
        "human_donors_cxg_donor_id": ["donor1", "donor2", "donor3"],
        "human_donors_sex": ["female", "female", "female"],
        "human_donors_taxa_term_id": ["NCBITaxon:9606", "NCBITaxon:9606", "NCBITaxon:9606"],
    }

    biohub_absent = f.create_biohub_dataframe(pd.DataFrame(base))
    assert "experimental_condition_ontology_term_id" not in biohub_absent.columns

    controlled_only = pd.DataFrame(
        {
            **base,
            "experimental_conditions_controlled_terms_term_id": ["EFO:0000002", None, ""],
        }
    )
    biohub_controlled = f.create_biohub_dataframe(controlled_only)
    assert list(biohub_controlled["experimental_condition_ontology_term_id"]) == [
        "EFO:0000002",
        "na",
        "na",
    ]


def test_biohub_experimental_condition_ontology_term_id_sorts_multiple_terms():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [["Tissue", "Biosample", "Item"]],
            "tissues_sample_terms_term_id": ["UBERON:0002048"],
            "human_donors_cxg_donor_id": ["donor1"],
            "human_donors_sex": ["female"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
            "experimental_conditions_controlled_terms_term_id": [["EFO:0000002", "EFO:0000001"]],
        }
    )
    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["experimental_condition_ontology_term_id"]) == [
        "EFO:0000001 || EFO:0000002"
    ]


def test_biohub_organism_ontology_term_id_from_donor_taxa():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [
                ["Tissue", "Biosample", "Item"],
                ["Tissue", "Biosample", "Item"],
            ],
            "tissues_sample_terms_term_id": ["UBERON:0002048", "UBERON:0002107"],
            "human_donors_cxg_donor_id": ["donor1", None],
            "non_human_donors_cxg_donor_id": [None, "donor2"],
            "human_donors_sex": ["female", None],
            "non_human_donors_sex": [None, "male"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606", None],
            "non_human_donors_taxa_term_id": [None, "NCBITaxon:10090"],
        }
    )

    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["organism_ontology_term_id"]) == ["NCBITaxon:9606", "NCBITaxon:10090"]
    assert list(biohub_df["self_reported_ethnicity_ontology_term_id"]) == ["unknown", "na"]


def test_biohub_experimental_condition_summary_and_no_legacy_columns():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [["Tissue", "Biosample", "Item"]],
            "tissues_sample_terms_term_id": ["UBERON:0002048"],
            "human_donors_cxg_donor_id": ["donor1"],
            "human_donors_sex": ["female"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
            "experimental_conditions_summary": ["LPS for 4 hours"],
            "experimental_conditions_text_value": ["LPS"],
            "experimental_conditions_lower_bound_duration": [4],
            "experimental_conditions_upper_bound_duration": [4],
            "experimental_conditions_duration_units": ["hours"],
        }
    )
    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["experimental_condition_summary"]) == ["LPS for 4 hours"]
    for col in (
        "experimental_perturbation",
        "experimental_perturbation_time_point",
        "experimental_conditions_text_value",
        "experimental_conditions_lower_bound_duration",
    ):
        assert col not in biohub_df.columns


def test_biohub_experimental_condition_summary_dedupes_joined_summaries():
    f = make_flattener()
    main_df = pd.DataFrame(
        {
            "tissues_@type": [["Tissue", "Biosample", "Item"]],
            "tissues_sample_terms_term_id": ["UBERON:0002048"],
            "human_donors_cxg_donor_id": ["donor1"],
            "human_donors_sex": ["female"],
            "human_donors_taxa_term_id": ["NCBITaxon:9606"],
            "experimental_conditions_summary": ["a; a; b"],
        }
    )
    biohub_df = f.create_biohub_dataframe(main_df)
    assert list(biohub_df["experimental_condition_summary"]) == ["a; b"]


# --- experimental_condition_summary 'na' default ---

CONDITION_CONFIGS = Configs(
    FIELD_TYPES={},
    OBJECT_CONFIG={
        "droplet_based_libraries": MIN_CONFIGS.OBJECT_CONFIG["droplet_based_libraries"],
        "tissues": {
            "api_type": "Tissue",
            "fields": ["@id", "aliases", "sample_name", "experimental_condition"],
            "references": {"experimental_condition": "experimental_conditions"},
        },
        "cell_lines": {
            "api_type": "CellLine",
            "fields": ["@id", "aliases", "sample_name", "experimental_condition"],
            "references": {"experimental_condition": "experimental_conditions"},
        },
        "organoids": {
            "api_type": "Organoid",
            "fields": ["@id", "aliases", "sample_name", "experimental_condition"],
            "references": {"experimental_condition": "experimental_conditions"},
        },
        "primary_cell_cultures": {
            "api_type": "PrimaryCellCulture",
            "fields": ["@id", "aliases", "sample_name", "experimental_condition"],
            "references": {"experimental_condition": "experimental_conditions"},
        },
        "experimental_conditions": {
            "api_type": "ExperimentalCondition",
            "fields": ["@id", "summary"],
            "references": {},
        },
    },
)


def _condition_sample(sample_id, condition=None):
    kind = sample_id.strip("/").split("/")[0]
    name = sample_id.strip("/").split("/")[-1]
    return {
        "@id": sample_id,
        "@type": [CONDITION_CONFIGS.OBJECT_CONFIG[kind]["api_type"]],
        "uuid": f"uuid-{name}",
        "aliases": [f"lab:{name}"],
        "sample_name": name,
        "experimental_condition": condition,
    }


def _condition_run(samples, conditions):
    """One GEX library on one raw matrix file pooling every sample given."""
    f = DB2Flattener.__new__(DB2Flattener)
    f.connection = None
    f.configs = CONDITION_CONFIGS
    f.gatherer = None
    rmf = {
        "@id": "/raw_matrix_files/r1/",
        "uuid": "uuid-r1",
        "aliases": ["lab:rmf1"],
        "samples": [s["@id"] for s in samples],
    }
    lib = _lib("/droplet_based_libraries/d1/", ["Gene Expression"], cro="LIB_A")
    data = _complete_data([(lib, [rmf], samples)])
    data["libraries"]["uuid-0"]["experimental_conditions"] = conditions
    main_df, sample_df = f.create_dataframe(data)
    return f, main_df, sample_df


LPS = {"@id": "/experimental_conditions/lps/", "summary": "LPS for 4 hours"}


def test_pooled_tissue_without_summary_defaults_to_na_before_rollup():
    _, main_df, sample_df = _condition_run(
        [
            _condition_sample("/tissues/t1/", LPS["@id"]),
            _condition_sample("/tissues/t2/"),
        ],
        [LPS],
    )

    assert list(sample_df["experimental_conditions_summary"]) == ["LPS for 4 hours", "na"]
    assert list(main_df["experimental_conditions_summary"]) == ["LPS for 4 hours; na"]


def test_pooled_na_reaches_the_sheets_built_from_main():
    f, main_df, _ = _condition_run(
        [
            _condition_sample("/tissues/t1/", LPS["@id"]),
            _condition_sample("/tissues/t2/"),
        ],
        [LPS],
    )

    biosample = f.create_sra_biosample_dataframe(main_df)
    sra_files = f.create_sra_files_dataframe(main_df)

    assert list(biosample["experimental_condition_summary"]) == ["pooled: LPS for 4 hours; na"]
    assert "LPS for 4 hours; na" in sra_files["title"].iloc[0]


def test_pooled_cell_line_without_summary_stays_blank():
    _, main_df, sample_df = _condition_run(
        [
            _condition_sample("/tissues/t1/", LPS["@id"]),
            _condition_sample("/cell_lines/c1/"),
        ],
        [LPS],
    )

    summaries = sample_df["experimental_conditions_summary"].tolist()
    assert summaries[0] == "LPS for 4 hours"
    assert pd.isna(summaries[1])
    assert list(main_df["experimental_conditions_summary"]) == ["LPS for 4 hours"]


def test_no_summary_anywhere_adds_no_na():
    """A condition with no summary makes the column, but leaves it empty."""
    blank = {"@id": "/experimental_conditions/blank/", "summary": None}
    _, main_df, sample_df = _condition_run(
        [
            _condition_sample("/tissues/t1/", blank["@id"]),
            _condition_sample("/tissues/t2/"),
        ],
        [blank],
    )

    assert sample_df["experimental_conditions_summary"].isna().all()
    assert main_df["experimental_conditions_summary"].isna().all()


def test_summary_is_read_from_every_sample_type():
    conditions = [
        {"@id": f"/experimental_conditions/ec-{kind}/", "summary": f"{kind} condition"}
        for kind in ("tissues", "cell_lines", "organoids", "primary_cell_cultures")
    ]
    samples = [
        _condition_sample(f"/{kind}/s_{kind}/", f"/experimental_conditions/ec-{kind}/")
        for kind in ("tissues", "cell_lines", "organoids", "primary_cell_cultures")
    ]

    f, main_df, sample_df = _condition_run(samples, conditions)

    assert list(sample_df["experimental_conditions_summary"]) == [
        "tissues condition",
        "cell_lines condition",
        "organoids condition",
        "primary_cell_cultures condition",
    ]
    assert list(main_df["experimental_conditions_summary"]) == [
        "cell_lines condition; organoids condition; "
        "primary_cell_cultures condition; tissues condition"
    ]
    biosample = f.create_sra_biosample_dataframe(main_df)
    assert list(biosample["experimental_condition_summary"]) == [
        "pooled: cell_lines condition; organoids condition; "
        "primary_cell_cultures condition; tissues condition"
    ]


def test_cell_line_host_donor_is_not_merged_into_donor_columns():
    """CellLine.host points at a donor too, but only 'donors' fills the donor columns."""
    f = make_flattener()
    f.configs = Configs(
        FIELD_TYPES={
            "donors": {"type": "array", "elements": "string"},
            "host": {"type": "string"},
        },
        OBJECT_CONFIG={
            "droplet_based_libraries": MIN_CONFIGS.OBJECT_CONFIG["droplet_based_libraries"],
            "cell_lines": {
                "api_type": "CellLine",
                "fields": ["@id", "aliases", "donors", "host"],
                "references": {
                    "donors": ["human_donors", "non_human_donors"],
                    "host": ["human_donors", "non_human_donors"],
                },
            },
            "human_donors": {
                "api_type": "HumanDonor",
                "fields": ["@id", "cxg_donor_id", "sex"],
                "references": {},
            },
        },
    )
    cell_line = {
        "@id": "/cell_lines/c1/",
        "@type": ["CellLine"],
        "uuid": "uuid-c1",
        "aliases": ["lab:c1"],
        "donors": ["/human_donors/d1/"],
        "host": "/human_donors/h1/",
    }
    data = _complete_data(
        [
            (
                _lib("/droplet_based_libraries/l1/", ["Gene Expression"]),
                [_rmf(sample_id="/cell_lines/c1/")],
                [cell_line],
            )
        ]
    )
    library = next(iter(data["libraries"].values()))
    library["human_donors"] = [
        {"@id": "/human_donors/d1/", "cxg_donor_id": "THP-1", "sex": "male"},
        {"@id": "/human_donors/h1/", "cxg_donor_id": "HOST1", "sex": "female"},
    ]

    main_df, _ = f.create_dataframe(data)

    assert list(main_df["human_donors_cxg_donor_id"]) == ["THP-1"]
    assert list(main_df["human_donors_sex"]) == ["male"]
