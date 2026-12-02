import json

import pytest

from linear_alignment.cli import main, read_fasta


def test_two_record_json(tmp_path, capsys):
    path = tmp_path / "sequences.fa"
    path.write_text(">first\nAC\nGT\n>second\nACCT\n")
    assert main([str(path), "--json"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["score"] == 5
    assert result["sequence_a"] == "first"
    assert result["coordinates"] == "zero-based half-open"


def test_two_files_and_score_only(tmp_path, capsys):
    first, second = tmp_path / "a.fa", tmp_path / "b.fa"
    first.write_text(">first\nACGT\n")
    second.write_text(">second\nACCT\n")
    main([str(first), str(second), "--method", "score", "--json"])
    result = json.loads(capsys.readouterr().out)
    assert result["score"] == 5
    assert "aligned_a" not in result


def test_full_matrix_cli_limit(tmp_path, capsys):
    path = tmp_path / "input.fa"
    path.write_text(">a\nACGT\n>b\nACGT\n")
    with pytest.raises(SystemExit) as error:
        main([str(path), "--method", "full", "--max-cells", "10"])
    assert error.value.code == 2
    assert "exceeding max_cells" in capsys.readouterr().err


def test_protein_cli(tmp_path, capsys):
    path = tmp_path / "proteins.fa"
    path.write_text(">a\nMKWVTF\n>b\nMKWVTF\n")
    main([str(path), "--scoring", "blosum62", "--json"])
    result = json.loads(capsys.readouterr().out)
    assert result["scoring"] == "BLOSUM62"
    assert result["gap"] == -4
    assert result["aligned_a"] == "MKWVTF"


@pytest.mark.parametrize("content", ["ACGT\n", ">\nACGT\n"])
def test_invalid_fasta(tmp_path, content):
    path = tmp_path / "invalid.fa"
    path.write_text(content)
    with pytest.raises(ValueError):
        read_fasta(path)


def test_wrong_record_count(tmp_path, capsys):
    path = tmp_path / "one.fa"
    path.write_text(">a\nACGT\n")
    with pytest.raises(SystemExit):
        main([str(path)])
    assert "exactly two" in capsys.readouterr().err
