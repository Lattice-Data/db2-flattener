from dataclasses import dataclass
from typing import Any, TypeAlias

# Contains information about objects
# Their types, and what fields can be found in each

# typing for various objects used with JSON profile parsing
Hierarchy: TypeAlias = dict[str, dict[str, dict]]
JSONProfile: TypeAlias = dict[str, Any]
FieldTypes: TypeAlias = dict[str, dict[str, str]]
ObjectConfig: TypeAlias = dict[str, dict[str, Any]]


@dataclass
class Configs:
    """
    Use as a container to hold the parsed configs from profile schemas
    Structure:
    FIELD_TYPES: {
        {field}: {
            "type": {datatype value},
            "elements {optional}": {datatype of collection items},
        }
    }

    OBJECT_CONFIG: {
        {object url_prefix}: {
            "api_type": {object API Name},
            "fields": list[fields],
            "references": {
                "{field}": {object url_prefix}
            }
        }
    }

    """

    FIELD_TYPES: FieldTypes
    OBJECT_CONFIG: ObjectConfig


# Audit/provenance fields present on nearly every Lattice schema profile.
# Excluded from OBJECT_CONFIG so they don't get flattened into a column
# (and, in submitted_by's case, resolved as a reference) for every object type.
EXCLUDED_FIELDS = {"creation_timestamp", "submitted_by"}

# Fields appended to every object fetch, so the deleted-object check can report
# the status, uuid (from @id) and aliases of any gathered object.
REQUIRED_FETCH_FIELDS = ("@id", "status", "aliases")

# Fields also always requested for one object type, whatever the schema snapshot
# lists. geo_file_name is a calculated field, so it is not in the snapshot.
REQUIRED_FETCH_FIELDS_BY_TYPE = {
    "RawMatrixFile": ("geo_file_name", "md5sum"),
}

# GEO submission template headers for GEO/md5_checksums.tsv
GEO_MD5_FILE_NAME_COL = "file name"
GEO_MD5_CHECKSUM_COL = "file checksum"

# URL length limit for chunking (includes base URL overhead)
MAX_URL_LENGTH = 3800
# Base URL overhead for chunking calculations (base URL + field params + safety margin)
BASE_URL_OVERHEAD = 700

# Fields requested when gathering ControlledTerm objects.
# DB2_utils.split_term_cell derives the term id from '@id', so term_name is the
# only other field needed downstream. The profile has 18 fields; requesting the
# rest is dead weight on every request.
CONTROLLED_TERM_FIELDS = ["@id", "term_name"]

# Source columns kept from a GeneticModification guide RNA tabular file, mapped
# to GUIDE_METADATA.csv output names. Order is the output column order.
# Only source columns that exist in the file are written.
GUIDE_METADATA_COLUMN_MAP = {
    "guide_id": "id",
    "guide_protospacer": "protospacer_sequence",
    "guide_role": "role",
    "guide_PAM": "protospacer_adjacent_motif",
    "guide_target_gene_id": "intended_features_feature_id",
    "guide_target_gene_name": "intended_features_gene_name",
}

# Control guides must not carry intended feature targets; these placeholders are
# cleared without warning when present in intended_features_* columns.
GUIDE_CONTROL_ROLE = "Control"
GUIDE_CONTROL_ROLE_ALIASES = frozenset({"control", "CONTROL"})
GUIDE_ALLOWED_ROLES = frozenset(
    {
        "Targeting a Gene",
        "Targeting a Region",
        GUIDE_CONTROL_ROLE,
    }
)
GUIDE_INTENDED_FEATURE_COLS = (
    "intended_features_feature_id",
    "intended_features_gene_name",
)
GUIDE_NA_PLACEHOLDERS = frozenset({"NA", "na", "N/A", "n/a"})

# Keys use _term_name suffix for columns produced by DB2_utils.split_controlled_term_columns
PROP_MAP_GEO = {
    "cell_lines_intended_cell_types_term_name": "**cell type",
    "cell_lines_sample_terms_term_name": "**cell_line",
    "droplet_based_libraries_CRO_group_identifier": "*library name",
    "plate_based_libraries_CRO_group_identifier": "*library name",
    "droplet_based_libraries_dbxrefs": "*SRA Experiment or Run",
    "plate_based_libraries_dbxrefs": "*SRA Experiment or Run",
    "sequence_file_sets_run_cardinality": "*single or paired-end",
    "droplet_based_libraries_library_construction_technology_term_name": "library_protocol",
    "plate_based_libraries_library_construction_technology_term_name": "library_protocol",
    "genetic_modifications_aliases": "genetic_modification_alias",
    "genetic_modifications_strategy": "genetic_modifications_strategy",
    "human_donors_cxg_donor_id": "donor_ids",
    "human_donors_sex": "donor_sex",
    "human_donors_taxa_term_name": "*organism",
    "non_human_donors_cxg_donor_id": "donor_ids",
    "non_human_donors_sex": "donor_sex",
    "non_human_donors_taxa_term_name": "*organism",
    "organoids_sample_terms_term_name": "**tissue",
    "primary_cell_cultures_enriched_cell_types_term_name": "**cell type",
    "raw_file_samples": "samples",
    "raw_matrix_files_geo_file_name": "processed data file",
    "sequence_file_sets_sequencing_platform": "*instrument model",
    "tissues_developmental_stages_term_name": "donor_dev_stage",
    "tissues_enriched_cell_types_term_name": "**cell type",
    "tissues_sample_terms_term_name": "**tissue",
    "tissues_sources_title": "source",
    "cell_lines_sources_title": "source",
    "organoids_sources_title": "source",
    "primary_cell_cultures_sources_title": "source",
    "experimental_conditions_summary": "experimental_condition_summary",
    "tissues_selection_kits": "selection_kits",
    "tissues_selection_markers": "selection_markers",
    "tissues_selection_methods": "selection_methods",
}

PROP_MAP_BIOHUB = {
    "raw_file_samples": "sample_name",
    "non_human_donors_cxg_donor_id": "donor_id",
    "human_donors_cxg_donor_id": "donor_id",
    "non_human_donors_taxa_term_id": "organism_ontology_term_id",
    "human_donors_taxa_term_id": "organism_ontology_term_id",
    "non_human_donors_sex": "sex_ontology_term_id",
    "human_donors_sex": "sex_ontology_term_id",
    "human_donors_ethnicities_term_id": "self_reported_ethnicity_ontology_term_id",
    "droplet_based_libraries_library_construction_technology_term_id": "assay_ontology_term_id",
    "plate_based_libraries_library_construction_technology_term_id": "assay_ontology_term_id",
    "tissues_upper_bound_age": "tissues_upper_bound_age",
    "tissues_lower_bound_age": "tissues_lower_bound_age",
    "tissues_age_units": "tissues_age_units",
    "tissues_diseases_term_id": "disease_ontology_term_id",
    "tissues_enriched_cell_types_term_name": "suspension_enriched_cell_types",
    "tissues_sample_terms_term_id": "tissue_ontology_term_id",
    "cell_lines_sample_terms_term_id": "tissue_ontology_term_id",
    "cell_lines_intended_cell_types_term_name": "intended_cell_types",
    "organoids_intended_cell_types_term_name": "intended_cell_types",
    "tissues_developmental_stages_term_id": "development_stage_ontology_term_id",
    "tissues_multiplexing_barcodes": "sample_probe_barcode",
    "cell_lines_multiplexing_barcodes": "sample_probe_barcode",
    "tissues_RT_indexes": "RT_index",
    "cell_lines_RT_indexes": "RT_index",
    "organoids_RT_indexes": "RT_index",
    "primary_cell_cultures_RT_indexes": "RT_index",
    "tissues_@type": "tissue_type",
    "cell_lines_@type": "tissue_type",
    "tissues_selection_markers": "suspension_enrichment_factors",
    "tissues_selection_kits": "suspension_selection_kits",
    "tissues_suspension_type": "suspension_type",
    "cell_lines_suspension_type": "suspension_type",
    "tissues_preservation_method": "preservation_method",
    "cell_lines_preservation_method": "preservation_method",
    "tissues_sources_title": "source",
    "cell_lines_sources_title": "source",
    "organoids_sources_title": "source",
    "primary_cell_cultures_sources_title": "source",
    "experimental_conditions_controlled_terms_term_id": "experimental_condition_ontology_term_id",
    "experimental_conditions_summary": "experimental_condition_summary",
    "genetic_modifications_strategy": "genetic_perturbation_strategy",
    "sequence_file_sets_is_pilot_order": "is_pilot_data",
}

PROP_MAP_SAMPLES = {
    "raw_matrix_files_geo_file_name": "processed data file",
    "tissues_sample_name": "pre_pooled_sample",
    "cell_lines_sample_name": "pre_pooled_sample",
    "organoids_sample_name": "pre_pooled_sample",
    "primary_cell_cultures_sample_name": "pre_pooled_sample",
    "human_donors_cxg_donor_id": "donor_id",
    "non_human_donors_cxg_donor_id": "donor_id",
    "human_donors_sex": "donor_sex",
    "non_human_donors_sex": "donor_sex",
    "human_donors_taxa_term_name": "organism",
    "non_human_donors_taxa_term_name": "organism",
    "cell_lines_intended_cell_types_term_name": "**cell type",
    "cell_lines_sample_terms_term_name": "**cell_line",
    "tissues_sample_terms_term_name": "tissue",
    "tissues_enriched_cell_types_term_name": "**cell type",
    "primary_cell_cultures_enriched_cell_types_term_name": "**cell type",
    "tissues_multiplexing_barcodes": "sample_probe_barcode",
    "cell_lines_multiplexing_barcodes": "sample_probe_barcode",
    "tissues_RT_indexes": "RT_index",
    "cell_lines_RT_indexes": "RT_index",
    "organoids_RT_indexes": "RT_index",
    "primary_cell_cultures_RT_indexes": "RT_index",
    "tissues_selection_kits": "selection_kits",
    "tissues_selection_markers": "selection_markers",
    "tissues_selection_methods": "selection_methods",
    "tissues_developmental_stages_term_name": "donor_dev_stage",
    "tissues_sources_title": "source",
    "cell_lines_sources_title": "source",
    "organoids_sources_title": "source",
    "primary_cell_cultures_sources_title": "source",
    "experimental_conditions_summary": "experimental_condition_summary",
    "experimental_conditions_controlled_terms_term_name": "experimental_condition_term",
    "genetic_modifications_aliases": "genetic_modification_alias",
    "genetic_modifications_strategy": "genetic_modifications_strategy",
}

# Only renames belong here; the derived columns are named in the flattener
# The reason these are not derived is because there's no value transform, gap markers
# or multiple source columns
PROP_MAP_SRA_BIOSAMPLE = {
    "droplet_based_libraries_CRO_group_identifier": "sample_name",
    "plate_based_libraries_CRO_group_identifier": "sample_name",
    "non_human_donors_taxa_term_name": "*organism",
    "human_donors_taxa_term_name": "*organism",
}

# library_ID, library_strategy, library_source, library_selection,
# library_layout, platform, title, design_description, and options are derived
PROP_MAP_SRA_FILE = {
    "droplet_based_libraries_CRO_group_identifier": "sample_name",
    "plate_based_libraries_CRO_group_identifier": "sample_name",
    "sequence_file_sets_sequencing_platform": "instrument_model",
    "sequence_files_file_format": "filetype",
    "human_donors_cxg_donor_id": "donor_ids",
    "non_human_donors_cxg_donor_id": "donor_ids",
    "tissues_developmental_stages_term_name": "donor_dev_stage",
    "tissues_sample_terms_term_name": "tissue",
    "organoids_sample_terms_term_name": "tissue",
    "genetic_modifications_strategy": "genetic_modifications_strategy",
}

SRA_FILE_LIBRARY_STRATEGY_MAP = {
    "Gene Expression": "RNA-Seq",
    "CRISPR Guide Capture": "OTHER",
    "Multiplexing Capture": "OTHER",
    "ATAC": "ATAC-seq",
}

SRA_FILE_LIBRARY_SOURCE_MAP = {
    "Gene Expression": "TRANSCRIPTOMIC SINGLE CELL",
    "CRISPR Guide Capture": "OTHER",
    "Multiplexing Capture": "OTHER",
    "ATAC": "GENOMIC SINGLE CELL",
}

SRA_FILE_LIBRARY_SELECTION_MAP = {
    "Gene Expression": "cDNA",
    "CRISPR Guide Capture": "PCR",
    "Multiplexing Capture": "OTHER",
    "ATAC": "OTHER",
}

# library_ID / library_id is the CRO group identifier plus these suffixes,
# joined with '_' in this order
SRA_LIBRARY_ID_SUFFIX_MAP = {
    "Gene Expression": "GEX",
    "CRISPR Guide Capture": "CRI",
    "Antibody Capture": "ADT",
    "ATAC": "ATAC",
}

# Multiplexing Capture takes its suffix from the library's multiplexing_methods,
# placed after the feature-type suffixes
SRA_LIBRARY_ID_MULTIPLEXING_SUFFIX_MAP = {
    "antibody hashing": "HTO",
    "combinatorial indexing": "hash_oligo",
}

SRA_FILE_LIBRARY_LAYOUT_MAP = {
    "paired-end": "paired",
    "single-end": "single",
    "paired-end-with-index": "paired",
    "paired-end-with-dual-index": "paired",
    "triplet": "paired",
}

SRA_FILE_PLATFORM_PREFIXES = (
    ("Illumina", "ILLUMINA"),
    ("Ultima", "ULTIMA"),
)

# SRA_FILE instrument_model values rewritten from the DB2 sequencing_platform
# value. Kept apart from GEO_INSTRUMENT_MODEL_MAP so the two sheets can diverge.
SRA_FILE_INSTRUMENT_MODEL_MAP = {
    "Ultima Genomics UG 100": "UG 100",
}

BIOHUB_SORT_ONTOLOGY_IDS = [
    "disease_ontology_term_id",
    "experimental_condition_ontology_term_id",
    "self_reported_ethnicity_ontology_term_id",
]

SEX_ONTOLOGY_MAP = {
    "female": "PATO:0000383",
    "male": "PATO:0000384",
    "hermaphrodite": "PATO:0001340",
    "unspecified": "unknown",
    "mixed": "unknown",
}

TISSUE_TYPE_MAP = {
    "CellLine": "cell line",
    "Organoid": "organoid",
    "PrimaryCellCulture": "primary cell culture",
    "Tissue": "tissue",
}

GEO_RUN_CARDINALITY_MAP = {
    "single-end": "single",
    "paired-end": "paired-end",
    "paired-end-with-index": "paired-end",
    "paired-end-with-dual-index": "paired-end",
    "triplet": "paired-end",
}

GEO_INSTRUMENT_MODEL_MAP = {
    "Ultima Genomics UG 100": "UG 100",
}

# Sample titles on GEO and SRA_FILE carry the ExperimentalCondition summary
EXPERIMENTAL_CONDITION_SUMMARY_COL = "experimental_conditions_summary"
# GEO SOFT !Sample_title: "string of length 1-120 characters"
# https://www.ncbi.nlm.nih.gov/geo/info/soft.html
GEO_TITLE_MAX_LENGTH = 120

GEO_LIBRARY_STRATEGY_FEATURE_COL = "droplet_based_libraries_feature_types"
GEO_LIBRARY_STRATEGY_PLATE_FEATURE_COL = "plate_based_libraries_feature_types"
GEO_SUSPENSION_TYPE_COLS = [
    "organoids_suspension_type",
    "cell_lines_suspension_type",
    "primary_cell_cultures_suspension_type",
    "tissues_suspension_type",
]
GEO_LIBRARY_STRATEGY_SOURCE_COLS = [
    GEO_LIBRARY_STRATEGY_FEATURE_COL,
    GEO_LIBRARY_STRATEGY_PLATE_FEATURE_COL,
    *GEO_SUSPENSION_TYPE_COLS,
]
GEO_LIBRARY_STRATEGY_MAP = {
    ("Gene Expression", "nucleus"): "snRNA-seq",
    ("Gene Expression", "cell"): "scRNA-seq",
    ("Gene Expression", "cell; nucleus"): "RNA-Seq",
    ("Gene Expression", "nucleus; cell"): "RNA-Seq",
    ("ATAC", None): "scATAC-seq",
}

GEO_FLEX_LIBRARY_PROTOCOLS = {
    "10x gene expression flex v1",
    "10x gene expression flex",
    "10x Flex Apex",
    "10x GEM-X Flex v1",
    "10x Next GEM Flex v1",
}

# library_construction_technology term ids the flattener refuses to flatten.
MULTIOME_LIBRARY_TERM_IDS = frozenset(
    {
        "EFO:0030059",  # 10x multiome
        "EFO:0920134",  # 10x GEM-X Epi Multiome
        "EFO:0920135",  # 10x Next-GEM Multiome
    }
)

# MAIN columns holding a library's library_construction_technology term id.
LIBRARY_CONSTRUCTION_TECHNOLOGY_TERM_ID_COLS = (
    "droplet_based_libraries_library_construction_technology_term_id",
    "plate_based_libraries_library_construction_technology_term_id",
)

# MAIN columns holding a library's GroupID (the GEO "*library name").
LIBRARY_GROUP_ID_COLS = (
    "droplet_based_libraries_CRO_group_identifier",
    "plate_based_libraries_CRO_group_identifier",
)

GENETIC_PERTURBATION_MAP = {
    "activation screen": "CRISPR activation screen",
    "interference screen": "CRISPR interference screen",
    "knockout mutation": "CRISPR knockout mutant",
    "knockout screen": "CRISPR knockout screen",
}

REFORMAT_LIST = [
    "sample_probe_barcode",
    "suspension_enrichment_factors",
    "suspension_selection_kits",
    "intended_cell_types",
]
