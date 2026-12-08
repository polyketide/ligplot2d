#!/usr/bin/env python3
"""Build GitHub Pages interactive 2D protein-ligand inspector from committed benchmark SVGs & contact tables."""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("html_report", REPO / "ligplot2d" / "html_report.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("./site"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    eno_svg = (REPO / "examples/demo/8X3X_ENO_demo.svg").read_text(encoding="utf-8")
    eno_tsv = (REPO / "examples/demo/8X3X_ENO_demo.contacts.tsv").read_text(encoding="utf-8")
    tpp_svg = (REPO / "examples/8X3X_TPP_ligplot.svg").read_text(encoding="utf-8")

    datasets = [
        {
            "id": "8X3X_ENO",
            "label_en": "PDB 8X3X · ENO Substrate (Combined)",
            "label_ja": "PDB 8X3X · ENO 基質 (Combined様式)",
            "svg": eno_svg,
            "contacts": mod.parse_contacts_tsv(eno_tsv),
        },
        {
            "id": "8X3X_TPP",
            "label_en": "PDB 8X3X · ThDP + Mg²⁺ (Classic)",
            "label_ja": "PDB 8X3X · ThDP補酵素 + Mg²⁺ (古典様式)",
            "svg": tpp_svg,
            "contacts": [],
        },
    ]
    (args.out / "index.html").write_text(mod.render_ligplot_html(datasets, standalone=False), encoding="utf-8")
    print(f"Built ligplot2d interactive site at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
