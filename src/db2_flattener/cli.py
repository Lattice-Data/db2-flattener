"""Command-line entry for flattening a MatrixFileSet."""

import argparse
import sys
from datetime import date

from db2_flattener import __version__
from db2_flattener.flatten.biohub_version import (
    latest_biohub_versions_from_s3,
    normalize_biohub_version,
)
from db2_flattener.flatten.flattener import DB2Flattener
from db2_flattener.flatten.sra_xml import DEFAULT_S3_BUCKET
from db2_flattener.gather.lattice import Connection
from db2_flattener.schema.constants import Configs
from db2_flattener.schema.generate import load_and_return_constant_dicts


def parse_release_date(value: str) -> date:
    """argparse type for --sra-release-date: an ISO date after today."""
    try:
        parsed = date.fromisoformat(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{value!r} is not a YYYY-MM-DD date") from None
    if parsed <= date.today():
        raise argparse.ArgumentTypeError(f"{value} is not after today")
    return parsed


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="db2-flattener",
        description="Flatten MatrixFileSet data for DB2 processing and export to CSV",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    parser.add_argument(
        "--uuid",
        "-u",
        required=True,
        help="UUID of the MatrixFileSet to process",
    )
    parser.add_argument(
        "--mode",
        "-m",
        help="mode/instance to run on",
        default="db2_demo",
    )
    version_group = parser.add_mutually_exclusive_group(required=True)
    version_group.add_argument(
        "--s3-order-dir",
        "-s",
        help="S3 URI of the order subdirectory. Each BIOHUB template's v# is "
        "taken independently per type and set from "
        "{samples|guide}_template_set{N}_v{M}.csv names in metadata/ under this "
        "path (none found for that type/set → v1; else highest v# + 1).",
    )
    version_group.add_argument(
        "--biohub-version",
        "-b",
        help="Explicit BIOHUB template version for every samples/guide template "
        "in this run (e.g. 1 or v1); S3 is not checked. "
        "Mutually exclusive with --s3-order-dir.",
    )
    audit_group = parser.add_mutually_exclusive_group()
    audit_group.add_argument(
        "--force-all-audit",
        action="store_true",
        help="Continue flattening even when ERROR or WARNING audits are present.",
    )
    audit_group.add_argument(
        "--force-only-warning",
        action="store_true",
        help="Continue flattening when only WARNING audits are present; "
        "still stop on ERROR audits.",
    )
    parser.add_argument(
        "--sra-xml",
        action="store_true",
        help="Also write SRA/set{N}/submission.xml (BioProject + BioSample + "
        "SRA files) for each SRA set. The BioProject title and description "
        "come from the SRA submission config's bioproject.title and "
        "bioproject.description.",
    )
    parser.add_argument(
        "--sra-release-date",
        type=parse_release_date,
        help="Release date (YYYY-MM-DD, after today) for the SRA XML <Hold>. "
        "Default: one year from today. Requires --sra-xml.",
    )
    parser.add_argument(
        "--sra-xml-config",
        help="YAML with the SRA XML submitter (organization name, contact, "
        "first, last) and spuid_namespace. Default: the packaged "
        "sra_submission.yaml. Requires --sra-xml.",
    )
    parser.add_argument(
        "--s3-bucket",
        metavar="BUCKET",
        help="S3 bucket that holds the SRA fastq files, without s3://. "
        f"Default: {DEFAULT_S3_BUCKET}. Requires --sra-xml.",
    )
    parser.add_argument(
        "--s3-prefix",
        metavar="PREFIX",
        help="Folder in --s3-bucket holding the fastq files (required with "
        "--sra-xml), e.g. orders/AN00025074 → "
        f"s3://{DEFAULT_S3_BUCKET}/orders/AN00025074/<filename>",
    )
    args = parser.parse_args()
    sra_only = {
        "--sra-release-date": args.sra_release_date,
        "--sra-xml-config": args.sra_xml_config,
        "--s3-bucket": args.s3_bucket,
        "--s3-prefix": args.s3_prefix,
    }
    if not args.sra_xml:
        given = [flag for flag, value in sra_only.items() if value is not None]
        if given:
            parser.error(f"{', '.join(given)} require --sra-xml")
    elif not (args.s3_prefix or "").strip("/ "):
        parser.error("--sra-xml requires --s3-prefix")
    print(f"{parser.prog} {__version__}")

    try:
        biohub_version = None
        biohub_versions = None
        if args.biohub_version is not None:
            biohub_version = normalize_biohub_version(args.biohub_version)
            print(f"BIOHUB template version (all templates): {biohub_version}")
        else:
            biohub_versions = latest_biohub_versions_from_s3(args.s3_order_dir)
            if biohub_versions:
                found = ", ".join(
                    f"{kind}_template_set{set_n}_v{version}"
                    for (kind, set_n), version in sorted(biohub_versions.items())
                )
                print(f"Latest BIOHUB templates in metadata/: {found}")
            else:
                print("No BIOHUB templates in metadata/; all templates start at v1")

        if args.force_all_audit:
            audit_mode = "all_ok"
        elif args.force_only_warning:
            audit_mode = "warnings_ok"
        else:
            audit_mode = "strict"

        connection = Connection(args.mode)
        field_types, object_config = load_and_return_constant_dicts(args.mode)
        configs = Configs(
            FIELD_TYPES=field_types,
            OBJECT_CONFIG=object_config,
        )
        flattener = DB2Flattener(connection, configs)
        output_dir = flattener.flatten_matrix_file_set(
            args.uuid,
            biohub_versions=biohub_versions,
            biohub_version=biohub_version,
            audit_mode=audit_mode,
            sra_xml=args.sra_xml,
            sra_release_date=args.sra_release_date,
            sra_xml_config=args.sra_xml_config,
            s3_bucket=args.s3_bucket or DEFAULT_S3_BUCKET,
            s3_prefix=args.s3_prefix,
        )

        if output_dir:
            print(f"\nSuccess! Output directory created: {output_dir}")
        else:
            print(f"Failed to process MatrixFileSet {args.uuid}")
            sys.exit(1)

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)
