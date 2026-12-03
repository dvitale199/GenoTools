from pathlib import Path

from genotools.core.genotypes import GenotypeData
from genotools.qc.config import HWEConfig
from genotools.qc.steps import hwe


def test_filter_hwe_removes_temporary_bfile_directory(
    tmp_path: Path, monkeypatch
) -> None:
    input_path = tmp_path / "input"
    Path(f"{input_path}.pgen").touch()
    data = GenotypeData(
        path=input_path, format="pfile", sample_count=1, variant_count=1
    )
    bfile_dir = tmp_path / "out_bfile"
    bfile_path = bfile_dir / "input_bfile"

    def ensure_bfile(self, work_dir: Path) -> GenotypeData:
        work_dir.mkdir()
        for ext in (".bed", ".bim", ".fam"):
            Path(f"{bfile_path}{ext}").touch()
        return GenotypeData(
            path=bfile_path, format="bfile", sample_count=1, variant_count=1
        )

    def run_plink(*, output_path: Path, extra_args: list[str], **_kwargs) -> None:
        if "--write-snplist" in extra_args:
            Path(f"{output_path}.snplist").write_text("rs1\n")
        else:
            Path(f"{output_path}.hwe").write_text(
                "SNP TEST P\nrs1 ALL 0.9\n"
            )

    def run_plink2(*, output_path: Path, **_kwargs) -> None:
        Path(f"{output_path}.pgen").touch()
        Path(f"{output_path}.pvar").write_text(
            "#CHROM POS ID REF ALT\n1 1 rs1 A G\n"
        )
        Path(f"{output_path}.psam").write_text(
            "#FID IID SEX PHENO1\nF1 I1 1 1\n"
        )

    monkeypatch.setattr(GenotypeData, "ensure_bfile", ensure_bfile)
    monkeypatch.setattr(hwe, "run_plink", run_plink)
    monkeypatch.setattr(hwe, "run_plink2", run_plink2)

    hwe.filter_hwe(data, HWEConfig(), tmp_path / "out")

    assert not bfile_dir.exists()
