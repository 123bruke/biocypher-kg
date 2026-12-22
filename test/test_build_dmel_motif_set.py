from pathlib import Path

from scripts.jaspar.build_dmel_motif_set import main


HEADER = "\t".join(
    [
        "motif_name_in_diff_header",
        "matrix_id",
        "symbol",
        "uniprot_ids",
        "fbgns",
        "n_partners",
        "status",
    ]
)


def write_mapping(path: Path, rows: list[str], header: str = HEADER) -> None:
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")


def test_missing_mapping_file_returns_error(tmp_path, capsys):
    result = main(tmp_path / "missing.tsv")

    assert result == 1
    assert "Mapping file not found" in capsys.readouterr().out


def test_missing_required_columns_returns_error(tmp_path, capsys):
    mapping = tmp_path / "mapping.tsv"
    write_mapping(mapping, [], header="matrix_id\tn_partners")

    result = main(mapping)

    output = capsys.readouterr().out
    assert result == 1
    assert "Missing required columns" in output
    assert "fbgns" in output


def test_malformed_rows_are_reported_and_valid_rows_are_counted(tmp_path, capsys):
    mapping = tmp_path / "mapping.tsv"
    write_mapping(
        mapping,
        [
            "MA0001.1 a\tMA0001.1\ta\tP1\tFBgn0000001\t2\tok",
            "MA0002.1 b\tMA0002.1\tb\tP2\tFBgn0000002\t\tok",
            "MA0003.1 c\tMA0003.1\tc\tP3\tFBgn0000003\t-1\tok",
            "MA0004.1 d\tMA0004.1\td\tP4\tFBgn0000004\tthree\tok",
        ],
    )

    result = main(mapping)

    output = capsys.readouterr().out
    assert result == 1
    assert "row 3" in output and "n_partners" in output
    assert "row 4" in output and "negative" in output
    assert "row 5" in output and "integer" in output
    assert "1 valid motifs, 3 invalid rows (1 heterodimers)" in output


def test_valid_mapping_reports_accurate_statistics(tmp_path, capsys):
    mapping = tmp_path / "mapping.tsv"
    write_mapping(
        mapping,
        [
            "MA0001.1 a\tMA0001.1\ta\tP1\tFBgn0000001\t1\tok",
            "MA0002.1 b\tMA0002.1\tb\tP2\tFBgn0000002;FBgn0000003\t2\tok",
        ],
    )

    result = main(mapping)

    assert result == 0
    assert "Validation successful: 2 motifs (1 heterodimers)." in capsys.readouterr().out


def test_unmapped_row_can_have_empty_mapping_values(tmp_path, capsys):
    mapping = tmp_path / "mapping.tsv"
    write_mapping(
        mapping,
        ["MA9999.1 no_gene\tMA9999.1\tno_gene\t\t\t1\tunmapped"],
    )

    result = main(mapping)

    assert result == 0
    assert "Validation successful: 1 motifs (0 heterodimers)." in capsys.readouterr().out
