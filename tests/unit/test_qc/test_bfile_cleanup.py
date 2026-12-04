"""The temporary ``{out}_bfile/`` work directory is removed however a step ends.

sex, case_control, haplotype, hwe and kinship_check convert their input to a
PLINK 1.9 bfile under ``{out}_bfile/``. When a step was the last to run for a
group, that directory sat beside the final output and was left behind empty.
These tests drive each step through its failure paths with the tools stubbed
out, and check the directory is gone afterwards.
"""

from pathlib import Path
from typing import Callable

import pytest

from genotools.core.exceptions import ExternalToolError, QCError
from genotools.core.genotypes import GenotypeData, cleanup_bfile
from genotools.qc.config import CaseControlConfig, HaplotypeConfig, HWEConfig, SexConfig
from genotools.qc.steps import case_control, haplotype, hwe, relatedness, sex


def _pfile(tmp_path: Path) -> GenotypeData:
    input_path = tmp_path / "input"
    Path(f"{input_path}.pgen").touch()
    return GenotypeData(
        path=input_path, format="pfile", sample_count=2, variant_count=1
    )


def _fake_ensure_bfile(phenotypes: tuple[int, ...] = (1, 2)) -> Callable:
    """Stand-in for ``GenotypeData.ensure_bfile`` that writes a real work dir."""

    def ensure_bfile(self: GenotypeData, work_dir: Path) -> GenotypeData:
        work_dir = Path(work_dir)
        work_dir.mkdir(parents=True)
        bfile_path = work_dir / f"{self.path.name}_bfile"
        Path(f"{bfile_path}.bed").touch()
        Path(f"{bfile_path}.bim").write_text("1 rs1 0 1 A G\n")
        Path(f"{bfile_path}.fam").write_text(
            "".join(f"F{i} I{i} 0 0 1 {p}\n" for i, p in enumerate(phenotypes))
        )
        return GenotypeData(
            path=bfile_path, format="bfile", sample_count=2, variant_count=1
        )

    return ensure_bfile


def _raise_tool_error(*_args, **_kwargs) -> None:
    raise ExternalToolError(tool="plink", command="plink", returncode=1, stderr="boom")


def _write_nothing(*_args, **_kwargs) -> None:
    """A tool run that 'succeeds' but leaves no output, so the step raises QCError."""


# (step id, module, the name the step calls its tool by, how to call the step)
STEPS = [
    ("sex", sex, "run_plink", lambda d, o: sex.filter_sex(d, SexConfig(), o)),
    (
        "case_control",
        case_control,
        "run_plink",
        lambda d, o: case_control.filter_case_control(d, CaseControlConfig(), o),
    ),
    (
        "haplotype",
        haplotype,
        "run_plink",
        lambda d, o: haplotype.filter_haplotype(d, HaplotypeConfig(), o),
    ),
    ("hwe", hwe, "run_plink", lambda d, o: hwe.filter_hwe(d, HWEConfig(), o)),
    (
        "kinship_check",
        relatedness,
        "run_command",
        lambda d, o: relatedness.verify_kinship(d, o),
    ),
]


@pytest.fixture
def stub_kinship(monkeypatch) -> None:
    # verify_kinship returns early off Linux and needs a KING binary.
    monkeypatch.setattr(relatedness.platform, "system", lambda: "Linux")
    monkeypatch.setattr(relatedness, "get_king", lambda: Path("king"))


@pytest.mark.parametrize(
    ("tool", "expected"),
    [(_raise_tool_error, ExternalToolError), (_write_nothing, QCError)],
    ids=["tool_raises", "qc_error"],
)
@pytest.mark.parametrize(
    ("module", "tool_name", "run_step"),
    [s[1:] for s in STEPS],
    ids=[s[0] for s in STEPS],
)
def test_bfile_dir_removed_when_step_fails(
    tmp_path: Path, monkeypatch, stub_kinship, module, tool_name, run_step, tool, expected
) -> None:
    monkeypatch.setattr(GenotypeData, "ensure_bfile", _fake_ensure_bfile())
    monkeypatch.setattr(module, tool_name, tool)
    out_path = tmp_path / "out"

    with pytest.raises(expected):
        run_step(_pfile(tmp_path), out_path)

    assert not (tmp_path / "out_bfile").exists()


def test_bfile_dir_removed_when_case_control_has_no_controls(
    tmp_path: Path, monkeypatch
) -> None:
    # The early QCError, raised before PLINK runs at all.
    monkeypatch.setattr(
        GenotypeData, "ensure_bfile", _fake_ensure_bfile(phenotypes=(2, 2))
    )
    monkeypatch.setattr(case_control, "run_plink", _write_nothing)

    with pytest.raises(QCError, match="both cases"):
        case_control.filter_case_control(
            _pfile(tmp_path), CaseControlConfig(), tmp_path / "out"
        )

    assert not (tmp_path / "out_bfile").exists()


class TestCleanupBfile:
    def test_removes_files_and_empty_work_dir(self, tmp_path: Path) -> None:
        data = _pfile(tmp_path)
        bfile_data = _fake_ensure_bfile()(data, tmp_path / "out_bfile")

        cleanup_bfile(data, bfile_data)

        assert not (tmp_path / "out_bfile").exists()

    def test_keeps_work_dir_that_is_not_empty(self, tmp_path: Path) -> None:
        data = _pfile(tmp_path)
        bfile_data = _fake_ensure_bfile()(data, tmp_path / "out_bfile")
        other = tmp_path / "out_bfile" / "someone_elses_file"
        other.touch()

        cleanup_bfile(data, bfile_data)

        assert other.exists()
        assert not Path(f"{bfile_data.path}.bed").exists()

    def test_leaves_an_input_that_was_already_bfile(self, tmp_path: Path) -> None:
        input_path = tmp_path / "input"
        for ext in (".bed", ".bim", ".fam"):
            Path(f"{input_path}{ext}").touch()
        data = GenotypeData(
            path=input_path, format="bfile", sample_count=1, variant_count=1
        )

        # ensure_bfile returns the input itself when it is already a bfile.
        cleanup_bfile(data, data)

        for ext in (".bed", ".bim", ".fam"):
            assert Path(f"{input_path}{ext}").exists()

    def test_is_safe_when_already_removed(self, tmp_path: Path) -> None:
        data = _pfile(tmp_path)
        bfile_data = _fake_ensure_bfile()(data, tmp_path / "out_bfile")

        cleanup_bfile(data, bfile_data)
        cleanup_bfile(data, bfile_data)

        assert not (tmp_path / "out_bfile").exists()
