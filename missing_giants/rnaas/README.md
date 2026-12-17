# RNAAS 短報（Research Notes of the AAS）

- note.tex / refs.bib / fig1.pdf（make_figure.py で再生成）。組版: `pdflatex note; bibtex note; pdflatex note; pdflatex note`
- 規定（2026-12 時点の AAS 公式ページ）: 1,500 語以内（題・見出し・図説明・文献込み、要旨 150 語以内）、図か表を 1 つ、単著は一人称単数 "I"、行番号なし。
  texcount で 1,034 語（文献を除く）。AASTeX は v7 推奨だがこの環境に無いので v6.3.1（[RNAAS] オプション）。Overleaf で aastex7 に差し替えても本文はそのまま使える。
- 投稿: https://aas.msubmit.net/ （査読なし・編集者の確認のみ、通常 72 時間以内に公開、掲載料なし、CC BY 4.0）。
