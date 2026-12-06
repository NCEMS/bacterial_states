"""workflow/scripts/subsample_fastq.py: the random sample of reads given to Centrifuge (`centrifuge_max_reads`)."""
import io
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "ecoli_ingest" / "workflow" / "scripts"))
import subsample_fastq  # noqa: E402


def _fastq(n, mate=1):
    return b"".join(f"@r{i}/{mate}\nACGT\n+\nIIII\n".encode() for i in range(n))


def _names(data):
    return [line[1:].split(b"/")[0] for line in data.splitlines()[::4]]


def test_sample_is_exact_random_and_the_same_for_both_mates():
    out1, out2 = io.BytesIO(), io.BytesIO()
    assert subsample_fastq.subsample(io.BytesIO(_fastq(1000, 1)), out1, 1000, 100) == 100
    assert subsample_fastq.subsample(io.BytesIO(_fastq(1000, 2)), out2, 1000, 100) == 100
    names = _names(out1.getvalue())
    assert len(set(names)) == 100 and names == _names(out2.getvalue())              # the same pairs, in file order
    idx = [int(n[1:]) for n in names]
    assert idx == sorted(idx) and idx != list(range(100)) and max(idx) > 500       # spread over the file, not its start
    again = io.BytesIO()
    subsample_fastq.subsample(io.BytesIO(_fastq(1000, 1)), again, 1000, 100)
    assert again.getvalue() == out1.getvalue()                                      # fixed seed
    other = io.BytesIO()
    subsample_fastq.subsample(io.BytesIO(_fastq(1000, 1)), other, 1000, 100, seed=2)
    assert other.getvalue() != out1.getvalue()


def test_small_files_and_zero_keep_everything():
    for n in (0, 50, 5000):
        out = io.BytesIO()
        assert subsample_fastq.subsample(io.BytesIO(_fastq(50)), out, 50, n) == 50
        assert out.getvalue() == _fastq(50)


def test_the_total_must_match_the_stream():
    with pytest.raises(SystemExit, match="were expected"):
        subsample_fastq.subsample(io.BytesIO(_fastq(40)), io.BytesIO(), 50, 10)
    with pytest.raises(SystemExit, match="inside a record"):
        subsample_fastq.subsample(io.BytesIO(b"@r\nACGT\n"), io.BytesIO(), 1, 1)


def test_total_from_the_fastp_report(tmp_path):
    report = tmp_path / "s_fastp.json"
    report.write_text(json.dumps({"summary": {"after_filtering": {"total_reads": 2000}}}))
    assert subsample_fastq.total_from_fastp(str(report), paired=False) == 2000
    assert subsample_fastq.total_from_fastp(str(report), paired=True) == 1000          # fastp counts both mates
