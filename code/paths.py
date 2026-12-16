"""
paths.py — where things are in this repository / 저장소 안 경로를 한 곳에서 정한다

English
-------
Every script in this repository imports its folders from here, so the scripts
run from any working directory and nobody has to edit paths inside them.

    REPO_ROOT     the repository root (the folder that holds README.md)
    CODE_DIR      code/                 Python pipeline and shared modules
    RESULTS_DIR   results/              processed results (CSV) behind the paper
    FIGURES_DIR   figures/              figures of the paper (PNG)
    OUTPUT_DIR    output/               anything else a run produces
                                        (output/cmd/: pipeline tables, isochrones,
                                        figures; output/paper/: tables and figures
                                        of the paper); not tracked by git

The raw FITS archive is NOT in the repository. Its location (the "data root")
is given by `--basedir` or the environment variable ASTRO_DATA_DIR; see
`config.get_basedir()`.

한국어
------
저장소의 모든 스크립트는 폴더 위치를 이 파일에서 가져온다. 그래서 어느 폴더에서
실행해도 되고, 스크립트 안의 경로를 고칠 필요가 없다.

    REPO_ROOT    저장소 맨 위 폴더(README.md 가 있는 곳)
    RESULTS_DIR  results/  논문의 표·그림을 만든 처리 결과(CSV)
    FIGURES_DIR  figures/  논문 그림(PNG)
    OUTPUT_DIR   output/   그 밖의 실행 산출물(output/cmd/ 파이프라인 표·등연령곡선·그림, output/paper/ 논문 표·그림).
                           git 에 넣지 않는다(.gitignore).

원시 FITS 영상은 저장소에 없다. 그 위치(데이터 루트)는 `--basedir` 인자나
환경변수 ASTRO_DATA_DIR 로 알려 준다(`config.get_basedir()`).
"""
import sys
from pathlib import Path

# The scripts print Korean and symbols such as ″ and −. A Windows console (e.g. cp949)
# cannot encode them, so switch the output to UTF-8 for every script that imports this module.
# 윈도 콘솔(cp949 등)에서도 한글·기호 출력이 깨지거나 멈추지 않게 출력을 UTF-8 로 둔다.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

CODE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CODE_DIR.parent
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"
OUTPUT_DIR = REPO_ROOT / "output"


def output_dir(*parts: str) -> Path:
    """Return OUTPUT_DIR/<parts...>, creating it if needed.

    실행 산출물 폴더 output/<parts...> 를 돌려준다(없으면 만든다).
    """
    p = OUTPUT_DIR.joinpath(*parts)
    p.mkdir(parents=True, exist_ok=True)
    return p
