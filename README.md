# ligplot2d

[![ci](https://github.com/polyketide/ligplot2d/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/ligplot2d/actions/workflows/ci.yml) [![webapp](https://img.shields.io/badge/Web_App-Live_(Zero--Install_·_EN%2F日本語)-2563eb)](https://polyketide.github.io/ligplot2d/)

Scriptable, offline **LigPlot-style 2D protein–ligand interaction diagrams** as editable SVG (plus a
machine-readable `.contacts.tsv` table) built on `gemmi`, `RDKit`, `NumPy`, and `SciPy`.

> **Attribution & honesty note:** `ligplot2d` is an independent open-source re-implementation of the
> classic LIGPLOT visual grammar (Wallace, Laskowski & Thornton, *Protein Eng.* 1995). It is **not**
> LigPlot+ and does not run HBPLUS. Figures generated here should be cited as LigPlot-style diagrams drawn
> with `ligplot2d` with explicit cutoffs.

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input** | [`examples/8X3X.cif.gz`](examples/8X3X.cif.gz) | Public X-ray mmCIF structure (`BbmA–ThDP–ENO`, chain `A`) + ligand SMILES `OC(=O)C(O)=Cc1ccc(O)cc1` |
| **Runner** | [`examples/demo/run_demo.sh`](examples/demo/run_demo.sh) | Reproducible CLI diagram & contact-table script |
| **Output** | [`examples/demo/8X3X_ENO_demo.svg`](examples/demo/8X3X_ENO_demo.svg) · [`examples/demo/8X3X_ENO_demo.contacts.tsv`](examples/demo/8X3X_ENO_demo.contacts.tsv) | Editable 2D interaction SVG (`0` hard overlaps, `0` crossings) + machine-readable H-bond / hydrophobic contact TSV |

```bash
ligplot2d examples/8X3X.cif.gz --ligand ENO --chain A \
  --smiles "OC(=O)C(O)=Cc1ccc(O)cc1" --style combined -o examples/demo/8X3X_ENO_demo.svg
```

![ligplot2d CLI terminal run screenshot](examples/demo/terminal_demo.png)


### Interactive HTML: Choose Mode A (Browser) or Mode B (CLI `--html`)

- **Mode A (Zero-Install Browser App)**: **[▶ Open Interactive Browser Viewer (`https://polyketide.github.io/ligplot2d/`)](https://polyketide.github.io/ligplot2d/)** — zero-install interactive browser inspector with `EN / 日本語` toggle.
- **Mode B (Offline Single-File HTML from CLI)**: generate a zero-CDN standalone interactive file ([`examples/demo/8X3X_ENO_report.html`](examples/demo/8X3X_ENO_report.html)) for local review or automated pipelines:

```bash
ligplot2d examples/8X3X.cif.gz --ligand ENO --chain A --smiles "OC(=O)C(O)=Cc1ccc(O)cc1" -o examples/demo/8X3X_ENO_demo.svg --html examples/demo/8X3X_ENO_report.html
```

![ligplot2d interactive browser web app preview](examples/demo/webapp_preview.png)

## Why

- **Fully scriptable & offline**: runs in batch pipelines over local PDB/mmCIF complexes or docked SDF
  poses with zero external servers and zero proprietary licences.
- **Honest chemistry (`flag, never fabricate`)**: ligand bond orders are drawn only when supplied via
  `--smiles` or `--ligand-file` (otherwise every ligand bond is drawn single and flagged in the JSON
  report). Polar pairs rejected by donor/acceptor role or angle and near-misses just outside the cutoff
  are written to the report instead of silently dropped.
- **Measured layout quality**: every render reports `hard_overlaps`, `hbond_line_crossings`, and
  `hbond_lines_cutting_a_bond` alongside the SVG and TSV table.
- **Three built-in styles**: `ligplot` (classic serif, every atom named), `paper` (clean sans-serif,
  one-letter labels), and `combined` (sans-serif with H-bond distances and bonded-atom labels).

## Examples (PDB 8X3X — BbmA–ThDP–HPPA)

### Combined publication style — HPPA enol substrate (`ENO/A603`, with SMILES)

![ligplot2d combined style on PDB 8X3X ENO](examples/8X3X_ENO_combined.svg)

*`ligplot2d examples/8X3X.cif.gz --ligand ENO --chain A --smiles "OC(=O)C(O)=Cc1ccc(O)cc1" --style combined --out examples/8X3X_ENO_combined.svg` (4 H-bonds, 11 hydrophobic contacts, 0 overlaps, 0 line crossings).*

### Classic style — ThDP cofactor + `Mg²⁺` metal coordination (`TPP/A601`)

![ligplot2d classic style on PDB 8X3X TPP with Mg2+ metal](examples/8X3X_TPP_ligplot.svg)

*`ligplot2d examples/8X3X.cif.gz --ligand TPP --chain A --style ligplot --out examples/8X3X_TPP_ligplot.svg`.*

## Install

Requires Python >= 3.10.

```bash
pip install git+https://github.com/polyketide/ligplot2d
```

## CLI & Python usage

```bash
# Classic LigPlot-style SVG + contacts.tsv from a PDB/mmCIF complex
ligplot2d complex.cif --ligand LIG --chain A --smiles "<SMILES>" --out diagram.svg

# Publication style with custom H-bond cutoff and docked-pose provenance caption
ligplot2d receptor.pdb --ligand-file pose.sdf --style combined \
  --hb-max 3.35 --caption "Docked pose (no electron density)" --out pose.svg
```

```python
from ligplot2d import ligplot_diagram

res = ligplot_diagram(
    "examples/8X3X.cif.gz",
    "ENO",
    "eno.svg",
    ligand_chain="A",
    smiles="OC(=O)C(O)=Cc1ccc(O)cc1",
    style="combined",
)
print(res["n_hbonds"], res["layout_quality"], res["table"])
```

## Contact criteria (all configurable)

| Interaction | Default geometric rule (heavy atoms) |
| :--- | :--- |
| Hydrogen bond | `N/O/S ··· N/O/S <= 3.35 Å`, donor–acceptor pair, antecedent angle `>= 90°` |
| Hydrophobic contact | `C/S ··· C/S <= 3.90 Å` |
| Metal coordination | `metal ··· N/O/S <= 2.80 Å` |
| Covalent bond | Any heavy-atom pair `<= 2.00 Å` |

## License

MIT. See [LICENSE](LICENSE).
