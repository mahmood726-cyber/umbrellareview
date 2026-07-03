import json

import pytest

from umbrella.cli import main


def test_examples_lists_builtins(capsys):
    rc = main(["examples"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "statins.json" in out
    assert "ivermectin.json" in out


def test_run_report(capsys):
    rc = main(["run", "data/statins.json"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "Umbrella review:" in out
    assert "Certification" in out
    assert "Recommendation:" in out


def test_run_json_is_parseable(capsys):
    rc = main(["run", "data/sglt2i.json", "--json"])
    out = capsys.readouterr().out
    assert rc == 0
    data = json.loads(out)
    assert "certification" in data
    assert "discordance" in data
    assert data["overlap"]["n_reviews"] == 3


def test_run_missing_file_returns_error(capsys):
    rc = main(["run", "data/does_not_exist.json"])
    err = capsys.readouterr().err
    assert rc == 2
    assert "not found" in err


def test_no_command_exits_nonzero():
    with pytest.raises(SystemExit) as exc:
        main([])
    assert exc.value.code != 0
