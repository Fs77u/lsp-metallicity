# lsp-metallicity

Code, pre-registrations and reports behind the preprint
**"Evidence that long secondary periods are more common in metal-poor Galactic red giants"** (S. Fukumoto, 2026; arXiv identifier to be added).

**Main result.** At fixed luminosity, metal-poor Galactic red giants are more likely to show a long secondary period (LSP).
With APOGEE DR17 [Fe/H] the pre-registered logit slope is β = −0.36 ± 0.12 dex⁻¹ (2,723 stars); with Gaia XP metallicities for
174,290 long-period variables β = −0.44 ± 0.02; globular clusters give the same sign (β = −1.05 ± 0.23). A metallicity bias tied to
variability amplitude cannot be fully excluded, and the physical cause of the effect is open. See `paper/` for the full text and caveats.

**About the name.** The repository was created as `lsp-massloss` to test the idea that LSPs drive mass loss from red giants.
That idea, and several others, were rejected along the way (`docs/hypothesis_status.md`); the result that survived is the metallicity
dependence, so the repository was renamed. The Python package keeps its original name `lspml`.

**AI use.** The research question, hypotheses, tests, analysis code, figures and text were produced with large language models
(Anthropic Claude; Google Gemini for ideas and critical review). The author, a non-specialist, set the aims and approved choices.
Details are in the paper's acknowledgements. Prompts and Gemini replies are in `gemini/`.

## Layout

| Path | Contents |
|---|---|
| `paper/` | LaTeX source, bibliography, figure scripts and referee responses. Build: `pdflatex main; bibtex main; pdflatex main; pdflatex main` with the A&A class (`aa.cls`, `linenoaa.sty`, not included). |
| `docs/` | Reports for every analysis step (`stage*_report.md`), the pre-registrations written before the data were examined (`preregistration_*.md`, `stage*_prereg.md`), the decision log and a literature check. Reports are in Japanese. |
| `scripts/` | Analysis scripts, one folder per step. Some scripts contain absolute paths such as `/home/user/lsp-massloss`; clone the repository there or edit the path. |
| `lspml/` | Shared code: Gaia DR4 column mapping, LSP classification, regression helpers. |
| `results/` | Tables and figures produced by the scripts (large inputs are not committed; scripts re-download them from the Gaia, SDSS and OGLE archives). |
| `theory/` | Exploratory envelope models (oscillatory convective modes, thermostat layer). Not part of the paper's claims. |
| `anomaly/` | A separate side project: anomaly detection in Gaia DR4 (not used in the paper). |
| `gemini/` | Prompts, logs and checks from the Gemini runs. |
| `tests/` | Unit tests (`python -m pytest -q tests`). |

## Where the paper's numbers come from

See the table in `paper/README.md`. Pre-registration commits cited in the paper: 994deea (APOGEE), 14ab9e3 (populations),
64e7d0a (clusters and wide binaries), 45e088b (APOGEE visits), c8543aa and 39a891f (open and globular clusters), 836a2db (amplitude bias).

## Reproducing the first step

```bash
pip install -r requirements.txt
python scripts/00_discover_schema.py      # record the DR4 table definitions in results/schema/
python scripts/01_fetch_dr4_lpv.py        # 3 kpc volume-limited sample -> data/ (not committed)
python scripts/01b_fetch_xgboost_mh.py    # XP [M/H] (XGBoost trained on APOGEE)
python scripts/02_lsp_metallicity_tally.py --mh xgboost
python -m pytest -q tests
```

Needs access to the Gaia archive (gea.esac.esa.int).

---

### 日本語の概要

赤色巨星の長周期二次変光（LSP）が、同じ明るさなら金属の少ない星ほど起きやすいことを示した論文のコード・事前登録・レポート一式です。
最初は「LSPは質量放出のエンジン」という仮説を調べるために作ったので旧名は `lsp-massloss` でしたが、その仮説は否定され、残った結論（金属量依存）に合わせて改名しました。
各段階のレポートは `docs/` にあります（日本語）。古い仮説の記述は経緯として残してあり、現在の結論は `paper/` が正です。
