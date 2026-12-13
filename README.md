# General Physics II — Final Exam Review (English & Korean Edition)

Source of `General_Physics_II_Final_Review.pdf`: General Physics II (12426), units 1–7
— magnetic forces and fields, Ampère's law and induction, Faraday's law, inductance and
AC circuits, electromagnetic waves, reflection and refraction, and wave optics.
Part I is in English and Part II in Korean; the two parts have the same physics and
the same numbering.

The layout follows the Calculus II review (`hyucal2final`): same page geometry, fonts,
colours, headings, boxes, contents pages and appendix lettering.

## Compile

Requirements: TeX Live 2022 or newer with XeLaTeX, the `kotex` (xetexko) bundle,
TikZ/PGFPlots, tcolorbox, and these fonts:

| Role | Font |
|---|---|
| Latin text | STIX Two Text (`STIXTwoText-*.otf`, in TeX Live's `stix2-otf`) |
| Math | STIX Two Math (`STIXTwoMath-Regular.otf`) |
| Headings | Fira Sans (`FiraSans-*.otf`, in TeX Live's `fira`) |
| Korean | Noto Serif CJK KR, Noto Sans CJK KR (system fonts) |

```bash
latexmk -xelatex main.tex
```

or, without latexmk, run XeLaTeX three times (the table of contents, page
references and PDF bookmarks need the extra passes):

```bash
xelatex main.tex && xelatex main.tex && xelatex main.tex
```

All fonts are embedded in the resulting PDF.

## Layout of the source

| Path | Contents |
|---|---|
| `main.tex` | Master file: cover, Part I (English), Part II (Korean) |
| `gp2style.sty` | All layout: page geometry, fonts, colours, headings, running heads, boxes (key formula, example, solution, caution, think further, supplement), note lines, TOC |
| `cover.tex` | Cover page |
| `en/`, `ko/` | One file per unit (`unit01.tex` … `unit07.tex`), the method guide and conventions (`front-method.tex`), practice problems (`unit08-practice.tex`) and the review appendices A–C (`review-a-formulas.tex`, `review-b-guide.tex`, `review-c-mistakes.tex`) |
| `figures/` | 17 TikZ/PGFPlots figures, shared by both languages (labels switch with `\EK{en}{ko}`; captions live in the unit files) |
| `tools/gen_optics.py` | Generates `figures/fig6-1.tex`, `fig6-2.tex`, `fig6-3.tex` (prism, fibre, raindrop) from Snell's law |

## Editing notes

- `fig6-1.tex` … `fig6-3.tex` are generated: edit `tools/gen_optics.py`, then run `python3 tools/gen_optics.py`.
- Key formula boxes take the conditions after `\tcblower`; examples are written
  `\begin{example}{1.1}{Title}[label]`, followed by `\begin{solution}` with `\stp{Step}` labels.
- Type an ASCII apostrophe `'` in sources, never the curly `’` (xetexko adds extra space after it).
- Each unit ends with `\notesfill`, which fills the rest of the page with dotted note lines
  when at least 40 mm remain.
