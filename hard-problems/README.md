# General Physics II — 고난도 심화 예제 및 상세 해설집 (80문항)

`ferri128/hyugenphy2final` (한양대학교 일반물리학 2, Course 12426, 단원 1~7) 렉쳐노트를 기반으로 **GPT-6.3-Astra**가 제작하고 **Python(SymPy / NumPy / mpmath)**으로 전수 검산한 **초고난도 심화 예제 80문항(Set A 40문항 + 보너스 Set B 40문항) 및 상세 해설집**입니다.

## 주요 산출물

- **최종 PDF**: `General_Physics_II_Hard_Problems.pdf` (A4, **133쪽**, XeLaTeX Error 0 / Missing character 0 / Overfull 0)
  - **Part I — 고난도 문제편**: 풀이 없이 먼저 도전할 수 있는 80문항 (각 문항 우측 상단 `[해설]` 하이퍼링크)
  - **Part II — 상세 해설편**: 단계별 유도, 기호·수치 최종 답안 박스, 극한 검증 및 함정 분석 (`[문제 보기]` 양방향 링크)
- **XeLaTeX 소스**: `tex/` (`main.tex`, `cover.tex`, `gp2style.sty`, `problems/`, `solutions/`)
- **검산·빌드 스크립트**: `scripts/` (`build.ps1`, `verify_u12.py` ~ `verify_u78b.py`)

## 단원 구성 (각 단원 10문항: Set A 5 + Set B 5)

| 단원 | 주제 | 문항 번호 | Python 검산 |
|---|---|---|---|
| 단원 1 | 자기력과 자기장 II | 1.1 ~ 1.10 | PASS (10/10) |
| 단원 2 | 앙페르 법칙과 전자기 유도 | 2.1 ~ 2.10 | PASS (10/10) |
| 단원 3 | 패러데이 법칙, 인덕턴스와 교류 회로 | 3.1 ~ 3.10 | PASS (10/10) |
| 단원 4 | 전자기파 I | 4.1 ~ 4.10 | PASS (10/10) |
| 단원 5 | 전자기파 II와 광선 모형 | 5.1 ~ 5.10 | PASS (10/10) |
| 단원 6 | 빛의 반사와 굴절 | 6.1 ~ 6.10 | PASS (10/10) |
| 단원 7 | 파동광학 I | 7.1 ~ 7.10 | PASS (10/10) |
| 단원 8 | 전 단원 통합 심화 (Cross-Unit Synthesis) | 8.1 ~ 8.10 | PASS (10/10) |

## 재빌드 및 재검산 방법

```powershell
# XeLaTeX PDF 빌드
powershell -ExecutionPolicy Bypass -File scripts/build.ps1

# Python 전수 검산 (uv)
Get-ChildItem scripts/verify_*.py | ForEach-Object {
    uv run --with sympy --with numpy --with mpmath --with scipy python $_.FullName
}
```
