# General Physics II (12426) — Final Exam Review: source

Bilingual A4 study book (Part I English, Part II 한국어판) typeset with XeLaTeX.

## Layout
- `main.tex` — master file (cover → Part I → Part II)
- `style/gp2review.sty` — page geometry, fonts, colours, boxes (key formula, example, solution, caution, think-further, supplement), header/footer
- `en/`, `ko/` — edition sources: `00-cover` (EN only), `00-front` (contents, method table, conventions), `ch1`–`ch7` (units), `ch8` (self-check problems), `review` (formula sheet, law-choice flowchart, common mistakes)
- `figures/` — TikZ/PGFPlots figures shared by both editions (labels switch via `\EK{en}{ko}`)
  - `fig6-1.tex`, `fig6-2.tex`, `fig6-3.tex` are **generated** by `tools/gen_optics.py` from Snell's law; edit the script, not the files.

## Requirements
- TeX Live 2022+ with XeLaTeX, packages: fontspec, unicode-math, kotex (xetexko), tcolorbox, tikz, pgfplots, titlesec, fancyhdr, etoc, hyperref, bookmark, xltabular, colortbl, needspace, placeins
- Fonts: Libertinus Serif / Sans / Math (`.otf`, found via kpathsea), Noto Serif CJK and Noto Sans CJK (`.ttc` collections; face index 1 = KR)
- Python 3 (only to regenerate the optics figures)

## Build
```bash
python3 tools/gen_optics.py      # optional: regenerate figures 6-1..6-3
xelatex main.tex && xelatex main.tex && xelatex main.tex
# or: latexmk -xelatex main.tex
```
Three passes are needed for the contents pages, cross-references and bookmarks.

If the Noto CJK collections live elsewhere, define the path before the style loads, e.g. add
`\newcommand\gpCJKpath{/path/to/fonts/}` at the top of `main.tex` (trailing slash required).

Note: `pdffonts` reports the Korean font as `NotoSerifCJKjp-*`. All faces of the Noto CJK `.ttc` share one CFF table whose internal name is the JP one; the KR face (index 1) is the one actually selected.

## Editing notes
- Type an ASCII apostrophe `'` in sources, never the curly `’` (xetexko adds extra space after it).
- Units start on a new page; each chapter ends with `\notesfill` (ruled note lines if space remains).
