from datetime import date

import pytest

from db2_flattener import __version__, cli


class FakeConnection:
    def __init__(self, mode):
        pass


class FakeFlattener:
    return_value = "ABC-123_20260814_095000"
    error = None
    last_biohub_versions = None
    last_biohub_version = None
    last_audit_mode = None
    last_sra_xml = None

    def __init__(self, connection, configs):
        pass

    def flatten_matrix_file_set(
        self,
        uuid,
        *,
        biohub_versions=None,
        biohub_version=None,
        audit_mode="strict",
        sra_xml=False,
        sra_release_date=None,
        sra_xml_config=None,
        s3_bucket=None,
        s3_prefix=None,
    ):
        FakeFlattener.last_sra_xml = (
            sra_xml,
            sra_release_date,
            sra_xml_config,
            s3_bucket,
            s3_prefix,
        )
        FakeFlattener.last_biohub_versions = biohub_versions
        FakeFlattener.last_biohub_version = biohub_version
        FakeFlattener.last_audit_mode = audit_mode
        if self.error is not None:
            raise self.error
        return self.return_value


ORDER = "s3://bucket/orders/AN1"


def _stub_cli(monkeypatch, flattener_cls=FakeFlattener, argv=None, latest_versions=None):
    monkeypatch.setattr(
        cli,
        "latest_biohub_versions_from_s3",
        lambda s3_order_dir: dict(latest_versions or {}),
    )
    monkeypatch.setattr(cli, "Connection", FakeConnection)
    monkeypatch.setattr(cli, "load_and_return_constant_dicts", lambda mode: ({}, {}))
    monkeypatch.setattr(cli, "DB2Flattener", flattener_cls)
    FakeFlattener.last_biohub_versions = None
    FakeFlattener.last_biohub_version = None
    FakeFlattener.last_audit_mode = None
    monkeypatch.setattr(
        "sys.argv",
        argv or ["db2-flattener", "-u", "abc-uuid", "-s", ORDER],
    )


def test_cli_version_exits_without_uuid(monkeypatch, capsys):
    monkeypatch.setattr("sys.argv", ["db2-flattener", "--version"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 0
    assert __version__ in capsys.readouterr().out


def test_cli_success_prints_path(monkeypatch, capsys):
    _stub_cli(monkeypatch)
    cli.main()
    out = capsys.readouterr().out
    assert f"db2-flattener {__version__}" in out
    assert "No BIOHUB templates in metadata/; all templates start at v1" in out
    assert "Success! Output directory created: ABC-123_20260814_095000" in out
    assert FakeFlattener.last_biohub_versions == {}
    assert FakeFlattener.last_biohub_version is None
    assert FakeFlattener.last_audit_mode == "strict"


def test_cli_s3_order_dir_passes_latest_versions(monkeypatch, capsys):
    latest = {("samples", 1): 2, ("guide", 1): 1}
    _stub_cli(monkeypatch, latest_versions=latest)
    cli.main()
    out = capsys.readouterr().out
    assert FakeFlattener.last_biohub_versions == latest
    assert (
        "Latest BIOHUB templates in metadata/: "
        "guide_template_set1_v1, samples_template_set1_v2" in out
    )


def test_cli_s3_error_exits_1(monkeypatch, capsys):
    def boom(s3_order_dir):
        raise FileNotFoundError(f"S3 order directory not found: {s3_order_dir}")

    _stub_cli(monkeypatch)
    monkeypatch.setattr(cli, "latest_biohub_versions_from_s3", boom)
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 1
    assert "S3 order directory not found" in capsys.readouterr().out


@pytest.mark.parametrize("value, expected", [("v3", "v3"), ("3", "v3")])
def test_cli_biohub_version_skips_s3(monkeypatch, capsys, value, expected):
    def no_s3(s3_order_dir):
        raise AssertionError("S3 should not be listed when -b is given")

    _stub_cli(monkeypatch, argv=["db2-flattener", "-u", "abc-uuid", "-b", value])
    monkeypatch.setattr(cli, "latest_biohub_versions_from_s3", no_s3)
    cli.main()
    assert FakeFlattener.last_biohub_version == expected
    assert FakeFlattener.last_biohub_versions is None
    assert f"BIOHUB template version (all templates): {expected}" in capsys.readouterr().out


def test_cli_invalid_biohub_version_exits_1(monkeypatch, capsys):
    _stub_cli(monkeypatch, argv=["db2-flattener", "-u", "abc-uuid", "-b", "v0"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 1
    assert "invalid biohub version" in capsys.readouterr().out


def test_cli_requires_version_flag(monkeypatch):
    monkeypatch.setattr("sys.argv", ["db2-flattener", "-u", "abc-uuid"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2


def test_cli_rejects_both_version_flags(monkeypatch):
    monkeypatch.setattr(
        "sys.argv",
        ["db2-flattener", "-u", "abc-uuid", "-s", ORDER, "-b", "v1"],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2


def test_cli_force_all_audit_sets_mode(monkeypatch):
    _stub_cli(
        monkeypatch,
        argv=["db2-flattener", "-u", "abc-uuid", "-s", ORDER, "--force-all-audit"],
    )
    cli.main()
    assert FakeFlattener.last_audit_mode == "all_ok"


def test_cli_force_only_warning_sets_mode(monkeypatch):
    _stub_cli(
        monkeypatch,
        argv=["db2-flattener", "-u", "abc-uuid", "-s", ORDER, "--force-only-warning"],
    )
    cli.main()
    assert FakeFlattener.last_audit_mode == "warnings_ok"


def test_cli_rejects_both_audit_force_flags(monkeypatch):
    monkeypatch.setattr(
        "sys.argv",
        [
            "db2-flattener",
            "-u",
            "abc-uuid",
            "-s",
            ORDER,
            "--force-all-audit",
            "--force-only-warning",
        ],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2


def test_cli_no_data_exits_1(monkeypatch, capsys):
    class NoDataFlattener(FakeFlattener):
        return_value = None

    _stub_cli(monkeypatch, NoDataFlattener)
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 1
    assert "Failed to process MatrixFileSet abc-uuid" in capsys.readouterr().out


def test_cli_exception_exits_1(monkeypatch, capsys):
    class ErrorFlattener(FakeFlattener):
        error = RuntimeError("boom")

    _stub_cli(monkeypatch, ErrorFlattener)
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 1
    assert "Error: boom" in capsys.readouterr().out


def test_cli_sra_xml_off_by_default(monkeypatch):
    _stub_cli(monkeypatch)
    cli.main()
    assert FakeFlattener.last_sra_xml == (False, None, None, "submissions-bcp-sra", None)


def test_cli_sra_xml_passes_release_date_and_config(monkeypatch):
    _stub_cli(
        monkeypatch,
        argv=[
            "db2-flattener",
            "-u",
            "abc-uuid",
            "-s",
            ORDER,
            "--sra-xml",
            "--sra-release-date",
            "2099-01-31",
            "--sra-xml-config",
            "sra.yaml",
            "--s3-bucket",
            "my-bucket",
            "--s3-prefix",
            "orders/AN1/fastq",
        ],
    )
    cli.main()
    assert FakeFlattener.last_sra_xml == (
        True,
        date(2099, 1, 31),
        "sra.yaml",
        "my-bucket",
        "orders/AN1/fastq",
    )


@pytest.mark.parametrize("value", ["2099-13-01", "not-a-date", "2000-01-01"])
def test_cli_rejects_bad_or_past_release_date(monkeypatch, value):
    _stub_cli(
        monkeypatch,
        argv=[
            "db2-flattener",
            "-u",
            "abc-uuid",
            "-s",
            ORDER,
            "--sra-xml",
            "--s3-prefix",
            "orders/AN1",
            "--sra-release-date",
            value,
        ],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2


def test_cli_release_date_requires_sra_xml(monkeypatch):
    _stub_cli(
        monkeypatch,
        argv=["db2-flattener", "-u", "abc-uuid", "-s", ORDER, "--sra-release-date", "2099-01-31"],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2


def test_cli_sra_xml_defaults_bucket(monkeypatch):
    _stub_cli(
        monkeypatch,
        argv=["db2-flattener", "-u", "abc-uuid", "-s", ORDER, "--sra-xml", "--s3-prefix", "p"],
    )
    cli.main()
    assert FakeFlattener.last_sra_xml[3:] == ("submissions-bcp-sra", "p")


@pytest.mark.parametrize("extra", [[], ["--s3-prefix", ""], ["--s3-prefix", "/"]])
def test_cli_sra_xml_requires_s3_prefix(monkeypatch, capsys, extra):
    _stub_cli(
        monkeypatch,
        argv=["db2-flattener", "-u", "abc-uuid", "-s", ORDER, "--sra-xml", *extra],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2
    assert "--sra-xml requires --s3-prefix" in capsys.readouterr().err


@pytest.mark.parametrize("flag", ["--s3-bucket", "--s3-prefix"])
def test_cli_s3_flags_require_sra_xml(monkeypatch, capsys, flag):
    _stub_cli(
        monkeypatch,
        argv=["db2-flattener", "-u", "abc-uuid", "-s", ORDER, flag, "x"],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2
    assert f"{flag} require --sra-xml" in capsys.readouterr().err
