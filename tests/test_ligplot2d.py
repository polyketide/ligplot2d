"""Tests for ligplot2d on the bundled public PDB 8X3X (BbmA-ThDP-HPPA)."""
from __future__ import annotations

from pathlib import Path

from ligplot2d import ligplot_diagram

CIF_8X3X = Path(__file__).resolve().parents[1] / "examples" / "8X3X.cif.gz"


def test_eno_with_smiles_all_styles(tmp_path: Path):
    for style in ("ligplot", "paper", "combined"):
        out = tmp_path / f"eno_{style}.svg"
        res = ligplot_diagram(
            str(CIF_8X3X),
            "ENO",
            str(out),
            ligand_chain="A",
            smiles="OC(=O)C(O)=Cc1ccc(O)cc1",
            style=style,
        )
        assert res["ok"] is True
        assert out.is_file() and out.stat().st_size > 2000
        assert Path(res["table"]).is_file()
        assert res["bond_orders_known"] is True
        assert res["n_hbonds"] >= 3
        assert res["layout_quality"]["hard_overlaps"] == 0


def test_tpp_cofactor_detects_metal_and_hbonds(tmp_path: Path):
    out = tmp_path / "tpp.svg"
    res = ligplot_diagram(str(CIF_8X3X), "TPP", str(out), ligand_chain="A", style="ligplot")
    assert res["ok"] is True
    assert out.is_file()
    assert res["n_metal_contacts"] >= 1
    assert res["n_hbonds"] >= 4


def test_refuses_bad_style_and_missing_ligand(tmp_path: Path):
    r_style = ligplot_diagram(str(CIF_8X3X), "ENO", str(tmp_path / "x.svg"), style="unknown")
    assert r_style["ok"] is False
    r_lig = ligplot_diagram(str(CIF_8X3X), "NO_SUCH", str(tmp_path / "y.svg"))
    assert r_lig["ok"] is False
