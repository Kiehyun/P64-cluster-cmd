# =============================================================================
# 08_01_cmd_reduce.py — Step 1 of the cluster CMD pipeline: image reduction
#                       성단 CMD 파이프라인 1단계: 영상 처리
#
# English
#   What : builds the job list (cluster x telescope/camera/binning; nights from 2024-12-01),
#          copies the LIGHT frames of each job from the raw archive, makes master bias/dark/flat
#          (B and V flats of the same night), calibrates, measures frame quality (QC), aligns
#          and stacks each filter linearly; also a short-exposure stack, a saturation map from the
#          raw single frames and aperture photometry of five single frames (framecheck input).
#   Paper: Section II.2 (data, image processing); Table 1 (systems) and Table 2 (frames, FWHM)
#          are made from its outputs.
#   In   : <data root>/A3_CCD_obs_raw/...  raw FITS (not in this repository; --basedir or ASTRO_DATA_DIR)
#   Out  : <data root>/C5-CMD/_cmd/<job>/ 01_lights 02_masters 03_calibrated 04_qc/qc.csv
#          05_stack/ (stack_B/V.fits, align_report.csv, satpix.csv, framephot.csv);
#          output/cmd/cmd_job_plan.csv (job list)
#   Run  : python code/08_01_cmd_reduce.py --plan --basedir <data root>      # job list only
#          python code/08_01_cmd_reduce.py --all --workers 2 --basedir <data root>
#   Needs: astroalign, sep, ASTAP (only for frames without WCS), and code/06_01_deepsky_process.py,
#          code/_calib_select.py (shared reduction functions).
#   Public version: only paths were changed (results/output folders via paths.py, ASTAP found on PATH)
#          and this header was added; the processing is the one used for the paper.
#
# 한국어
#   하는 일: 작업 목록(성단 × 망원경·카메라·비닝, 2024-12-01 이후 밤)을 만들고, 원자료에서 LIGHT 를
#          복사해 마스터 bias·dark·flat(같은 밤 B·V 플랫)으로 보정, 프레임 품질검사(QC), 정렬, 필터별
#          선형 스택을 만든다. 짧은 노출 스택, 낱장 원본의 포화 지도, 낱장 5장 조리개 측광도 만든다.
#   논문  : Ⅱ장 2절(관측 자료·영상 처리). 표 1(관측 시스템)·표 2(프레임 수·FWHM)의 근거.
#   입력  : <데이터 루트>/A3_CCD_obs_raw/... 원시 FITS(저장소에 없음, --basedir 또는 ASTRO_DATA_DIR)
#   출력  : <데이터 루트>/C5-CMD/_cmd/<작업>/..., output/cmd/cmd_job_plan.csv
#   공개판에서 바꾼 것: 경로 처리(paths.py, ASTAP 위치)와 이 머리 주석뿐, 계산은 논문에 쓴 그대로.
# =============================================================================
"""
08_01_cmd_reduce.py — 성단 색-등급도(CMD)용 영상 처리: A3 원본 복사 → 보정 → QC → 정렬·스택 (2026-10-12)

대상: C5-CMD 의 성단들(CLUSTERS 목록). 옛 C5-CMD 폴더 이름은 틀린 것이 있었다(NGC2264 폴더에 NGC2664 자료, NGC2282 에
NGC2682, NGC7661 에 NGC7261) → **A3 폴더 이름의 대상**을 쓴다. 자료는 A3 원본에서만 가져온다(옛 C5-CMD 사본은 2026-10-12 삭제).

작업(job) = (성단, 장비 조합 망원경_카메라_비닝). 같은 조합의 여러 밤은 합치고, 다른 조합은 절대 섞지 않는다.
  --combos campaign(기본): C5-CMD 에 쓰인 조합(망원경·카메라 모델·비닝)과 같은 A3 폴더만
                            (GSON300+STF-8300M 1bin, RiLA600+ASI6200MMPro 3bin, GSON300+STL-11000M 1bin).
                            카메라 개체(시리얼)가 다르면 다른 조합이다(STL-11000M-SN1244 ≠ SN4587).
  --combos all            : A3 의 모든 조합(B·V 가 있는 밤)
  한 밤은 B·V 가 각각 3장 이상일 때만 넣는다.

단계(작업마다; 처리는 [[06_01_deepsky_process]] 의 단계 함수를 그대로 쓴다)
  collect    A3 → 01_lights/<관측폴더>/  측광 필터(U,B,V,R,I) LIGHT 만 복사
  masters    02_masters/  bias·dark 는 거리 무관 최근접, flat 은 180일 이내(CLAUDE.md 보정 정책)
  flatmatch  B·V 플랫이 서로 다른 날 것이면 둘 다 있는 가장 가까운 날(180일 이내) 것으로 다시 만든다(색 일관성)
  calibrate  03_calibrated/<F>/
  solveframes  WCS 없는 보정 프레임(A3 에서 솔빙 안 된 것)을 ASTAP 으로 솔빙 → 정렬 실패 때 WCS 재투영으로 살림
  levels     04_qc/raw_levels.csv — 원본(보정 전) 프레임의 최대값·포화 평탄부, 밤별 bias 수준 → 08_02 포화 판정용
  qc         04_qc/qc.csv (별 수·FWHM·타원율·배경·투명도로 이상 프레임 제외)
  stack      05_stack/stack_<F>.fits, count_<F>.fits — 기준 프레임(가장 날카로운 V)에 정렬, 배경(전역값) 빼고
             기준 프레임 밝기로 맞춘 가중 시그마 클리핑 평균. **선형·같은 격자**(B·V 화소가 1:1 대응)
  shortstack 노출이 섞인 필터는 가장 짧은 노출 프레임만으로 따로 쌓음(05_stack/short/) — 포화된 밝은 별용
  solve      스택에 WCS 가 없으면 ASTAP 으로 플레이트 솔빙. 시야 중심과 성단 좌표(SIMBAD) 거리 기록
  satmap     05_stack/satpix.csv — 통과한 **각 프레임의 원본(보정 전) ADU** 에서 lin_frac(0.75)×포화 수준 이상인 화소
             덩어리(2 px 이상)를 찾아 프레임 WCS → 스택 WCS 로(프레임에 WCS 가 없으면 astroalign 변환으로) 스택 좌표에 옮긴다. 08_02 가 이 근처 별을 sat 로 표시
             (스택 봉우리만 보면 짧은·긴 노출이 섞인 스택에서 포화를 놓친다).
  framephot  05_stack/framephot.csv — 필터마다 통과 프레임 5장(시간 순 고르게)에서, 스택에서 찾은 별(5σ 검출, 플래그 없음, 포화 덩어리
             근처 제외)을 프레임 WCS 위치에서 조리개 측광(반지름 1 FWHM). 08_02 가 스택 등급과 비교(일관성 점검·변광 후보).

★ 측광은 **선형 스택**(05_stack/stack_<F>.fits)에서만 한다. PixInsight 후보정(BXT·NXT·스트레치) 결과는 쓰지 않는다.
  한 장비 조합 = 한 스택(픽셀 스케일이 다른 조합을 재투영해 섞지 않음). 스택을 쓰는 까닭: 도심 하늘에서 한 장의 S/N 이
  낮아 어두운 주계열을 얻으려면 쌓아야 한다. 대신 포화는 낱장 원본에서(satmap), 스택 등급은 낱장 측광과 비교해(framephot) 검증한다.

작업 폴더: C5-CMD/_cmd/<성단>__<조합>/ (NAS). 기본은 로컬 ~/astro_work/C5-CMD/<작업>/ 에서 처리한 뒤
rsync 로 올리고 크기 대조 후 로컬 삭제([[_local_work]] 와 같은 방식). 01_lights·03_calibrated 는 A3 에서 다시
만들 수 있는 사본이고 크므로 기본으로 올리지 않는다(--push-frames 로 올림).

사용 예
  python Code/08_01_cmd_reduce.py --plan                       # 작업 목록만(output/cmd/cmd_job_plan.csv)
  python Code/08_01_cmd_reduce.py --all                        # 모든 작업(이미 끝난 작업은 건너뜀, --force 로 다시)
  python Code/08_01_cmd_reduce.py --job NGC2682__GSON300_STF-8300M-SN1709_1bin
  python Code/08_01_cmd_reduce.py --all --workers 3            # 작업 3개 동시
"""
import argparse
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from glob import glob
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import _fits_naming as N  # noqa: E402
import _local_work as LW  # noqa: E402
from config import get_basedir  # noqa: E402
import paths  # noqa: E402  (repository folders / 저장소 폴더)

C5 = "C5-CMD"
JOBS_SUB = "_cmd"
PHOT_FILTERS = ("U", "B", "V", "R", "I")
# C5-CMD 에 쓰인 장비 조합(망원경, 카메라 모델, 비닝)
CAMPAIGN = {("GSON300", "STF-8300M", "1bin"), ("RiLA600", "ASI6200MMPro", "3bin"), ("GSON300", "STL-11000M", "1bin")}
# 대상 이름 → SIMBAD 이름(시야 중심 확인용)
SIMBAD_NAME = {"ComaStarCluster": "Melotte 111", "M13": "M 13", "M3": "M 3", "M36": "M 36", "M39": "M 39"}
FLAG = ".push_pending"
LOCAL_ROOT = Path.home() / "astro_work"
# ASTAP plate solver: found on PATH, else the Linux default location / PATH 에서 찾고 없으면 리눅스 기본 위치
ASTAP = shutil.which("astap") or "/usr/local/bin/astap"


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


M06 = _load("m0601", "06_01_deepsky_process.py")


# ----------------------------------------------------------------------------- 작업 목록
# C5-CMD 성단 목록(2026-10-12 C5-CMD 의 옛 폴더에서 확인한 실제 대상 = A3 폴더 이름). 옛 C5-CMD 폴더 이름의 오류:
# NGC2264 폴더 = NGC2664 자료, NGC2282 = NGC2682, NGC7661 = NGC7261. 옛 C5-CMD 내용은 2026-10-12 사용자 승인으로 지워졌고
# (_cmd/ 만 남음) 자료는 모두 A3 원본에서 가져온다. 성단을 더 넣으려면 --cluster 로 지정하거나 이 목록에 더한다.
# 관측 기간(사용자 결정 2026-10-12): 이 CMD 분석·논문은 2024-12-01 이후 밤만 쓴다(최근 관측 캠페인; 옛 C5-CMD 폴더도
# 2025-01-17 ~ 2025-11-12). 기간 밖 밤만 있는 작업은 계획에서 빠지고(작업 폴더는 지우지 않음), 08_02 요약·R 도 계획에 있는
# 작업만 읽는다. 바꾸려면 여기 또는 --nights-from(빈 문자열이면 기간 제한 없음).
NIGHTS_FROM = "2024-12-01"
# 계획 단계에서 빼는 작업(사용자 결정 2026-10-12). 이유는 cmd_job_plan_skipped_nights.csv 에 남는다.
EXCLUDE_JOBS = {
    "NGC7296__GSON300_STL-11000M-SN4587_1bin":
        "대상 밖(off-target): 실제 시야 중심(RA 337.62°, Dec +53.85°, 플레이트 솔빙)이 NGC 7296 에서 94′(1.6°) — "
        "성단이 시야 밖(마운트 지향 기록만 NGC 7296). 표본에서 제외",
}
CLUSTERS = ["ComaStarCluster", "M13", "M3", "M36", "M39", "NGC1444", "NGC1496", "NGC2165", "NGC2259", "NGC2281",
            "NGC2395", "NGC2664", "NGC2682", "NGC7261", "NGC7296", "NGC7789", "NGC7790", "NGC869", "NGC884"]


def parse_folder(name):
    m = re.match(r"^(.+?)_LIGHT_-_(\d{4}-\d{2}-\d{2})_-_([^_]+)_(.+)_-_(\d+bin)$", name)
    if not m:
        return None
    return dict(obj=m.group(1), date=m.group(2), optic=m.group(3), ccd=m.group(4), bin=m.group(5))


def folder_filters(folder):
    """필터별 프레임 수(같은 프레임 중복 — 필터·시각(초)·노출이 같은 것 — 은 한 번만)."""
    keys = set()
    for f in glob(str(Path(folder) / "*.fit*")):
        el = Path(f).name.split("_")
        if len(el) > 4 and el[1].upper() == "LIGHT":
            keys.add((el[2], el[3][:19], el[4]))
    cnt = {}
    for k in keys:
        cnt[k[0]] = cnt.get(k[0], 0) + 1
    return cnt


def plan_jobs(base, combos="campaign", min_frames=3, log=print, extra=(), nights_from=NIGHTS_FROM):
    objs = sorted(set(CLUSTERS) | set(extra))
    a3 = base / "A3_CCD_obs_raw"
    rows, skipped = [], []
    # A3 목록: 공유 목록 .astro_state/a3_files.tsv(크기\t상대경로, 01_01 이 갱신)가 있으면 그것으로(NAS 를 훑는 glob 은
    # NAS 가 바쁠 때 수십 분 걸림, 2026-10-12). 고른 폴더는 실제로 있는지 확인하고 프레임 수는 폴더를 직접 센다.
    tsv = base / ".astro_state" / "a3_files.tsv"
    want = set(objs)
    if tsv.exists():
        folders = set()
        with open(tsv, encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")[-1].split("/")
                if len(parts) >= 4 and parts[1].startswith("LIGHT_"):
                    m = re.match(r"^(.+?)_LIGHT_-_", parts[2])
                    if m and m.group(1) in want:
                        folders.add(str(a3 / parts[0] / parts[1] / parts[2]))
        cands = sorted(folders)
        log(f"plan: A3 목록(a3_files.tsv)에서 후보 폴더 {len(cands)}개")
    else:
        cands = sorted(p for obj in objs for p in glob(str(a3 / "*" / "LIGHT_*" / f"{obj}_LIGHT_-_*")))
    for p in cands:
        info = parse_folder(Path(p).name)
        if not info or info["obj"] not in want:
            continue
        obj = info["obj"]
        key = (info["optic"], N.model_of(info["ccd"]), info["bin"])
        if combos == "campaign" and key not in CAMPAIGN:
            continue
        if not Path(p).is_dir():
            continue
        rel = str(Path(p).relative_to(base))
        if nights_from and info["date"] < nights_from:
            skipped.append(dict(cluster=obj, source=rel, filters="", why=f"관측 기간 밖({info['date']} < {nights_from})"))
            continue
        cnt = folder_filters(p)
        if cnt.get("B", 0) < min_frames or cnt.get("V", 0) < min_frames:
            skipped.append(dict(cluster=obj, source=rel, filters=json.dumps(cnt), why=f"B·V {min_frames}장 미만"))
            continue
        rows.append(dict(cluster=obj, combo=f"{info['optic']}_{info['ccd']}_{info['bin']}", date=info["date"],
                         source=rel, **{f"n_{f}": cnt.get(f, 0) for f in PHOT_FILTERS}))
    df = pd.DataFrame(rows)
    jobs = []
    for (c, k), g in df.groupby(["cluster", "combo"]):
        if f"{c}__{k}" in EXCLUDE_JOBS:
            for src in g["source"]:
                skipped.append(dict(cluster=c, source=src, filters="", why=f"작업 제외: {EXCLUDE_JOBS[f'{c}__{k}']}"))
            log(f"plan: {c}__{k} 제외 — {EXCLUDE_JOBS[f'{c}__{k}']}")
            continue
        jobs.append(dict(job=f"{c}__{k}", cluster=c, combo=k, nights=";".join(g["date"]), n_nights=len(g),
                         sources=list(g["source"]), **{f"n_{f}": int(g[f"n_{f}"].sum()) for f in PHOT_FILTERS}))
    return jobs, pd.DataFrame(skipped)


# ----------------------------------------------------------------------------- 단계
def step_collect(sources, work, base, log):
    """측광 필터 LIGHT 만 복사(이미 같은 크기면 건너뜀). A3 는 읽기만 한다."""
    for src in sources:
        src = base / src
        dst_dir = work / "01_lights" / src.name
        dst_dir.mkdir(parents=True, exist_ok=True)
        n_copy = n_skip = 0
        # A3 에 같은 프레임이 이름만 다르게 두 번 있는 경우가 있다(2026-10-12 NGC7296·869·884 2025-11-12:
        # '…-11-08-26-200_30sec' 과 '…-11-08-26_30sec'). 필터·촬영 시각(초)·노출이 같으면 하나만(밀리초 있는 쪽) 쓴다.
        seen, dups = {}, []
        for f in sorted(glob(str(src / "*.fit*")), key=lambda p: -len(Path(p).name)):
            el = Path(f).name.split("_")
            if len(el) < 5 or el[2] not in PHOT_FILTERS:
                continue
            key = (el[2], el[3][:19], el[4])
            if key in seen:
                dups.append(Path(f).name)
                continue
            seen[key] = f
        if dups:
            log(f"collect {src.name}: 같은 프레임 중복 {len(dups)}장 제외 (예: {dups[0]})")
        for f in sorted(seen.values()):
            dst = dst_dir / Path(f).name
            if dst.exists() and dst.stat().st_size == Path(f).stat().st_size:
                n_skip += 1
                continue
            for attempt in range(5):   # NAS 일시 오류는 잠시 뒤 다시
                try:
                    shutil.copy2(f, dst)
                    break
                except OSError as e:
                    if attempt == 4:
                        raise
                    log(f"   복사 재시도 {attempt + 1}/4 ({type(e).__name__}): {Path(f).name}")
                    time.sleep(5 * (attempt + 1))
            n_copy += 1
        log(f"collect {src.name}: 복사 {n_copy}장, 이미 있음 {n_skip}장")


def step_flatmatch(work, base, log, filters=("B", "V"), max_days=180):
    """B·V 플랫을 **같은 날** 것으로 맞춘다. 06_01 step_masters 는 필터마다 가장 가까운 날을 따로 고르므로
    밤에 따라 B 는 2025-04-06, V 는 2025-02-22 플랫이 된다(GSON300+STF-8300M-SN1709 2025-04 밤들). 그 사이 광학계가
    달라지면 B/V 비가 시야에서 달라져, 비교성 (b−v) 잔차가 가장자리에서 0.3 mag 까지 벌어졌다(2026-10-12 M13·M3).
    → 두 필터 플랫이 다른 날이면, B·V 가 모두 있는 날 중 촬영일에 가장 가까운 날(max_days 이내)로 둘 다 다시 만든다.
    (그날 R 플랫도 있으면 R 도 같이.) 그런 날이 없으면 그대로 두고 기록한다."""
    m0201 = M06._load_0201()
    for light_dir in sorted((work / "01_lights").iterdir()):
        mdir = work / "02_masters" / light_dir.name
        selp = mdir / "selection.json"
        if not selp.exists():
            continue
        sel = json.loads(selp.read_text(encoding="utf-8"))
        days = {f: str(sel["flats"].get(f, "")).split(" ")[-1] for f in filters}
        if len(set(days.values())) == 1 and all(re.match(r"\d{4}-\d{2}-\d{2}", d) for d in days.values()):
            continue
        info = m0201.parse_light_folder(light_dir.name)
        roots = m0201._cal_roots(base, info["ccd"], info["bin"])
        cands = []
        for parent in [r / f"Cal_{info['optic']}" for r in roots]:
            for c in m0201._index_cal(parent, "FLAT"):
                el = Path(c["path"]).name.split("_")
                if len(el) > 3:
                    cands.append((el[3][:10], c["filt"], c["path"]))
        from datetime import date
        ld = date.fromisoformat(info["date"])
        byday = {}
        for d, f, pth in cands:
            byday.setdefault(d, {}).setdefault(f, []).append(pth)
        ok = []
        for d, fs in byday.items():
            try:
                dd = abs((date.fromisoformat(d) - ld).days)
            except ValueError:
                continue
            if all(f in fs for f in filters) and dd <= max_days:
                ok.append((dd, d))
        if not ok:
            log(f"flatmatch {light_dir.name}: B·V 같은 날 플랫 없음({days}) → 그대로")
            sel["flatmatch"] = "같은 날 B·V 플랫 없음"
            selp.write_text(json.dumps(sel, ensure_ascii=False, indent=1), encoding="utf-8")
            continue
        dd, d = min(ok)
        bias = M06.read(mdir / "master_bias.fits")[0] if (mdir / "master_bias.fits").exists() else 0.0
        def prep(a):
            a = a - bias
            return a / np.median(a[a.shape[0] // 4: 3 * a.shape[0] // 4, a.shape[1] // 4: 3 * a.shape[1] // 4])
        redo = [f for f in byday[d] if f in PHOT_FILTERS and (mdir / f"master_flat_{f}.fits").exists() or f in filters]
        for f in sorted(set(redo)):
            flat = M06.median_combine(byday[d][f], prep)
            flat[~np.isfinite(flat) | (flat < 0.05)] = 1.0
            M06.write(mdir / f"master_flat_{f}.fits", flat)
            sel["flats"][f] = f"{len(byday[d][f][:60])}장 {d}"
        sel["flatmatch"] = f"B·V 플랫 날짜 {days} → 같은 날 {d}(촬영일과 {dd}일) 로 {sorted(set(redo))} 다시 만듦"
        selp.write_text(json.dumps(sel, ensure_ascii=False, indent=1), encoding="utf-8")
        log(f"flatmatch {light_dir.name}: {sel['flatmatch']}")


def step_solveframes(work, log, workers=4, timeout=90):
    """WCS 없는 보정 프레임을 ASTAP 으로 플레이트 솔빙(작업 폴더의 사본만 고침, A3 원본은 그대로).
    2026-10-12 M3(GSON300, 2025-04): A3 에서 솔빙 안 된 120 s V 프레임이 astroalign(MaxIterError)에도 실패해 통째로 빠졌다.
    06_01 정렬은 astroalign 이 실패하면 두 프레임 모두 WCS 가 있을 때 WCS 재투영으로 넘어가므로, 미리 솔빙해 두면 살릴 수 있다.
    satmap·framephot 의 좌표 변환도 WCS 를 쓴다.

    거짓 해 막기: 먼저 헤더 지향 3° 안(-r 3)에서 찾고, 안 되면 30°(-r 30)까지 넓힌다. 그다음 풀린 모든 프레임(원래 WCS 가
    있던 것 포함) 중심의 중앙값에서 0.5° 넘게 떨어진 해는 거짓으로 보고 지운다. 헤더 지향이 아니라 '다른 프레임들과의
    일치'로 판단하는 까닭: 2026-10-12 NGC7296(STL-11000M, 2025-11-12)은 마운트 지향 기록이 실제와 1.6° 달랐다(41장이
    모두 같은 곳으로 풀림 — 실제로 그곳을 찍은 것)."""
    from concurrent.futures import ThreadPoolExecutor
    from astropy.coordinates import SkyCoord
    from astropy.wcs import WCS
    WCSKEYS = ("CTYPE", "CRVAL", "CRPIX", "CD1_", "CD2_", "CDELT", "CROTA", "CUNIT", "PLTSOLVD", "A_", "B_", "AP_", "BP_")

    def strip_wcs(f):
        with fits.open(f, mode="update") as hd:
            for k in list(hd[0].header):
                if k.startswith(WCSKEYS):
                    del hd[0].header[k]

    def center(f):
        h = fits.getheader(f)
        try:
            w = WCS(h).celestial
            if not w.has_celestial:
                return None
            c = w.pixel_to_world(h["NAXIS1"] / 2, h["NAXIS2"] / 2)
            return float(c.ra.deg), float(c.dec.deg)
        except Exception:
            return None

    def solve(f):
        for r, z in (("3", "2"), ("3", "0"), ("3", "4"), ("30", "2"), ("30", "0")):
            try:
                subprocess.run([ASTAP, "-f", f, "-r", r, "-fov", "0", "-z", z, "-update"],
                               capture_output=True, text=True, timeout=timeout)
            except subprocess.TimeoutExpired:
                continue
            if fits.getheader(f).get("CTYPE1"):
                break
        for ext in (".wcs", ".ini"):
            try:
                Path(f).with_suffix(ext).unlink()
            except OSError:
                pass
        return f, bool(fits.getheader(f).get("CTYPE1"))

    cal = pd.read_csv(work / "03_calibrated" / "calibrated.csv")
    todo = cal[cal["pixscale_src"] != "WCS"]
    res = {}
    if len(todo):
        with ThreadPoolExecutor(workers) as ex:
            res = dict(ex.map(solve, todo["file"]))
    # 일치 검사(모든 WCS 프레임)
    cen = {f: center(f) for f in cal["file"]}
    pts = [(f, c) for f, c in cen.items() if c is not None]
    n_bad = 0
    if len(pts) >= 3:
        sc = SkyCoord([c[0] for _, c in pts], [c[1] for _, c in pts], unit="deg")
        u = sc.cartesian
        mc = SkyCoord(x=np.median(u.x), y=np.median(u.y), z=np.median(u.z), representation_type="cartesian")
        sep = sc.separation(mc).deg
        for (f, _), d in zip(pts, sep):
            if d > 0.5:
                strip_wcs(f)
                res[f] = False
                n_bad += 1
        mcs = SkyCoord(mc.represent_as("unitspherical"))
        log(f"solveframes: WCS 프레임 {len(pts)}장의 중앙 지향 RA {mcs.ra.deg:.3f} Dec {mcs.dec.deg:+.3f}, "
            f"여기서 0.5° 넘는 해 {n_bad}장 지움")
    for i, r in cal.iterrows():
        h = fits.getheader(r["file"])
        if h.get("CTYPE1"):
            sc_, src = M06.pixscale(h)
            cal.loc[i, ["pixscale", "pixscale_src"]] = [sc_, src]
        elif r["pixscale_src"] == "WCS":
            cal.loc[i, "pixscale_src"] = "거짓 WCS 지움"
    cal.to_csv(work / "03_calibrated" / "calibrated.csv", index=False)
    n_ok = sum(1 for f in todo["file"] if res.get(f))
    log(f"solveframes: WCS 없던 {len(todo)}장 중 ASTAP 솔빙 {n_ok}장 성공(일치 검사 뒤), {len(todo) - n_ok}장 실패")


def step_levels(work, log):
    """보정 전 원본 프레임의 수준: 최대값과 그 값을 가진 화소 수(포화 평탄부), 밤별 master bias 중앙값."""
    rows = []
    for light_dir in sorted((work / "01_lights").iterdir()):
        bias_p = work / "02_masters" / light_dir.name / "master_bias.fits"
        bias_med = float(np.median(fits.getdata(bias_p))) if bias_p.exists() else np.nan
        for f in sorted(glob(str(light_dir / "*.fit*"))):
            with fits.open(f, memmap=False) as h:
                d = h[0].data
                hdr = h[0].header
            mx = float(d.max())
            rows.append(dict(name=Path(f).name, night=light_dir.name, filter=Path(f).name.split("_")[2],
                             exptime=M06.exptime(hdr), raw_max=mx, n_at_max=int((d >= mx - 0.5).sum()),
                             p99999=float(np.percentile(d, 99.999)), bias_med=bias_med,
                             gain=_gain(hdr), bitpix=int(hdr.get("BITPIX", 16))))
    df = pd.DataFrame(rows)
    (work / "04_qc").mkdir(parents=True, exist_ok=True)
    df.to_csv(work / "04_qc" / "raw_levels.csv", index=False)
    plat = df[df["n_at_max"] >= 3]
    if len(plat):
        sat, src = float(plat["raw_max"].median()), f"평탄부(같은 최대값 화소 ≥3개) {len(plat)}장의 중앙값"
    else:
        sat, src = float(2 ** abs(int(df["bitpix"].iloc[0])) - 1), "포화 화소 없음 → ADC 최대값"
    meta = dict(sat_adu=sat, sat_src=src, gain=float(np.nanmedian(df["gain"])),
                bias_med={k: float(v) for k, v in df.groupby("night")["bias_med"].first().items()})
    (work / "04_qc" / "raw_levels.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    log(f"levels: 원본 {len(df)}장, 포화 수준 {sat:.0f} ADU ({src}), 이득 {meta['gain']:.3f} e-/ADU")


def step_qc(work, log):
    """프레임 QC. 06_01 의 측정(M06.measure)을 쓰되, 노출이 섞인 밤(30·60·120 s)에서 긴 노출이 '배경 밝음'으로,
    짧은 노출이 '별 신호 부족'으로 빠지지 않게 배경·별 신호를 **노출 시간당**으로 비교한다(2026-10-12 NGC1496).
    별 수는 같은 (필터·밤·노출) 묶음 안에서만 비교한다. 냉각이 꺼진 밤(작업 최저 온도 + 15 °C 초과, 0 °C 이상)은 뺀다."""
    cal = pd.read_csv(work / "03_calibrated" / "calibrated.csv")
    q = pd.DataFrame([{**r, **M06.measure(M06.read(r["file"])[0])} for r in cal.to_dict("records")])
    q["fwhm_arcsec"] = q["fwhm"] * q["pixscale"]
    t = q["exptime"].where(q["exptime"] > 0)
    q["bkg_rate"], q["flux_rate"] = q["bkg"] / t, q["star_flux"] / t
    q["reject"] = ""

    def hi(x, k):
        med = np.nanmedian(x)
        return med, med + k * max(1.4826 * np.nanmedian(np.abs(x - med)), 0.05 * abs(med))

    for _, g in q.groupby(["filter", "combo", "night"]):
        f_med, f_hi = hi(g["fwhm"], 3)
        e_med, e_hi = hi(g["ecc"], 3)
        b_med = np.nanmedian(g["bkg_rate"])
        s_med = np.nanmedian(g["flux_rate"])
        n_med = g.groupby("exptime")["n_stars"].transform("median")
        n_cnt = g.groupby("exptime")["n_stars"].transform("size")
        for i, r in g.iterrows():
            why = []
            if not np.isfinite(r["fwhm"]):
                why.append("별 측정 실패")
            elif n_cnt[i] >= 3 and r["n_stars"] < 0.5 * n_med[i]:
                why.append(f"별 부족({r['n_stars']:.0f}<{0.5 * n_med[i]:.0f})")
            if np.isfinite(r["fwhm"]) and r["fwhm"] > max(f_hi, 1.3 * f_med):
                why.append(f"FWHM {r['fwhm']:.2f}>{max(f_hi, 1.3 * f_med):.2f}")
            if np.isfinite(r["ecc"]) and r["ecc"] > max(e_hi, 0.25):
                why.append(f"타원율 {r['ecc']:.2f}(별 흐름)")
            if r["bkg_rate"] > 2.0 * b_med:
                why.append(f"배경/초 {r['bkg_rate']:.1f} > 2×중앙값")
            if np.isfinite(r["flux_rate"]) and r["flux_rate"] < 0.4 * s_med:
                why.append(f"별 신호/초 {r['flux_rate'] / s_med:.0%}(구름·투명도)")
            q.loc[i, "reject"] = "; ".join(why)
    # 냉각이 꺼진 밤: 센서 온도(파일 이름 '…_-20c_…')가 이 작업의 가장 찬 프레임보다 15 °C 넘게 높고 0 °C 이상이면 제외.
    # 다크는 냉각 온도에서 찍혀 있어 암전류·핫픽셀이 남는다(2026-10-12 M13 2024-06-26 STF-8300M +22 °C: FWHM 0.8 px 로
    # 핫픽셀을 별로 재고, 그 밤 프레임이 '가장 날카로운' 정렬 기준으로 뽑혔다). 작업 전체가 따뜻하면(예: 여름밤 +5 °C) 그대로 둔다.
    def _temp(p):
        el = Path(str(p)).name.split("_")
        try:
            return float(el[7].rstrip("c"))
        except (IndexError, ValueError):
            return np.nan
    q["ccd_temp"] = q["src"].map(_temp)
    tmin = np.nanmin(q["ccd_temp"]) if q["ccd_temp"].notna().any() else np.nan
    warm = (q["ccd_temp"] >= 0) & (q["ccd_temp"] > tmin + 15)
    if warm.any():
        q.loc[warm, "reject"] = q.loc[warm, "reject"].str.cat([f"냉각 꺼짐(센서 {t:+.0f} °C, 작업 최저 {tmin:+.0f} °C)"
                                                               for t in q.loc[warm, "ccd_temp"]], sep="; ").str.strip("; ")
    # 하늘이 너무 밝은 프레임: 보정 전 하늘 수준(배경 + bias)이 포화 수준의 50% 를 넘으면 별 대부분이 비선형·포화 영역에
    # 든다(2026-10-12 NGC884 RiLA600 V 120 s: 하늘 41,000 ADU / 65,535 → 거의 모든 별이 포화 예측). 깊이 이득보다 손해라 뺀다.
    lp = work / "04_qc" / "raw_levels.json"
    if lp.exists():
        lev = json.loads(lp.read_text(encoding="utf-8"))
        sky = q["bkg"] + q["night"].map(lambda n: lev["bias_med"].get(n, 0.0)).fillna(0.0)
        hi_sky = sky > 0.5 * lev["sat_adu"]
        if hi_sky.any():
            q.loc[hi_sky, "reject"] = q.loc[hi_sky, "reject"].str.cat(
                [f"하늘 밝음(원본 하늘 {v:.0f} ADU > 포화의 50%)" for v in sky[hi_sky]], sep="; ").str.strip("; ")
    # 다른 천체를 찍은 프레임: A3 폴더 이름·OBJECT 가 같아도 지향이 다른 경우가 있다(2026-10-12 A3
    # 'M13_LIGHT_-_2023-06-14_-_GSON300_STF-8300M' 36장은 M3 를 가리킴 → WCS 재투영으로 엉뚱한 격자에 쌓였다).
    # 프레임 중심(WCS, 없으면 헤더 RA/DEC)이 작업 전체 중앙 지향에서 0.5° 넘게 떨어지면 뺀다.
    from astropy.coordinates import SkyCoord
    def _center(f):
        from astropy.wcs import WCS
        h = fits.getheader(f)
        try:
            w = WCS(h).celestial
            if w.has_celestial:
                c = w.pixel_to_world(h["NAXIS1"] / 2, h["NAXIS2"] / 2)
                return c.ra.deg, c.dec.deg
        except Exception:
            pass
        try:
            return float(h["RA"]), float(h["DEC"])
        except (KeyError, TypeError, ValueError):
            return np.nan, np.nan
    cen = np.array([_center(f) for f in q["file"]])
    q["ra_c"], q["dec_c"] = cen[:, 0], cen[:, 1]
    okc = np.isfinite(q["ra_c"]) & np.isfinite(q["dec_c"])
    if okc.sum() >= 3:
        u = SkyCoord(q.loc[okc, "ra_c"].values, q.loc[okc, "dec_c"].values, unit="deg").cartesian
        mc = SkyCoord(x=np.median(u.x), y=np.median(u.y), z=np.median(u.z), representation_type="cartesian")
        q.loc[okc, "pointing_sep_deg"] = SkyCoord(q.loc[okc, "ra_c"].values, q.loc[okc, "dec_c"].values,
                                                  unit="deg").separation(mc).deg
        off = q["pointing_sep_deg"].fillna(0) > 0.5
        if off.any():
            q.loc[off, "reject"] = q.loc[off, "reject"].str.cat([f"다른 지향(중앙 지향에서 {d:.2f}°)"
                                                                 for d in q.loc[off, "pointing_sep_deg"]], sep="; ").str.strip("; ")
            log(f"qc: 다른 곳을 찍은 프레임 {int(off.sum())}장 제외 (밤: {sorted(q.loc[off, 'night'].str[:40].unique())})")
    q["accepted"] = q["reject"] == ""
    qdir = work / "04_qc"
    qdir.mkdir(parents=True, exist_ok=True)
    q.to_csv(qdir / "qc.csv", index=False)
    try:
        M06._qc_plot(q, qdir / "qc.png")
    except Exception as e:
        log(f"qc 그림 실패: {e}")
    for (c, f), g in q.groupby(["combo", "filter"]):
        log(f"qc {c} {f}: 통과 {int(g['accepted'].sum())}/{len(g)}, FWHM 중앙 {g['fwhm_arcsec'].median():.2f}″")
    for r in q[~q["accepted"]].itertuples():
        log(f"   제외 {Path(r.file).name}: {r.reject}")


def _gain(h):
    for k in ("EGAIN", "GAIN"):
        try:
            g = float(h[k])
            if 0.01 < g < 20:
                return g
        except (KeyError, TypeError, ValueError):
            pass
    return np.nan


def simbad_coord(obj):
    from astroquery.simbad import Simbad
    name = SIMBAD_NAME.get(obj) or re.sub(r"^NGC(\d+)$", r"NGC \1", obj)
    r = Simbad.query_object(name)
    if r is None or len(r) == 0:
        return None
    from astropy.coordinates import SkyCoord
    ra = r[0]["ra"] if "ra" in r.colnames else r[0]["RA"]
    de = r[0]["dec"] if "dec" in r.colnames else r[0]["DEC"]
    try:
        return SkyCoord(float(ra), float(de), unit="deg")
    except (TypeError, ValueError):
        return SkyCoord(ra, de, unit=("hourangle", "deg"))


def step_solve(work, obj, log):
    """스택 WCS 확인(없으면 ASTAP) + 시야 중심과 성단 좌표 거리."""
    from astropy.wcs import WCS
    sdir = work / "05_stack"
    stacks = sorted(glob(str(sdir / "stack_*.fits")))
    if not stacks:
        raise RuntimeError("스택 없음")
    info = {}
    for p in stacks:
        h = fits.getheader(p)
        if not h.get("CTYPE1"):
            log(f"solve {Path(p).name}: WCS 없음 → ASTAP")
            for rr in ("3", "30"):
                r = subprocess.run([ASTAP, "-f", p, "-r", rr, "-fov", "0", "-z", "2", "-update"],
                                   capture_output=True, text=True, timeout=600)
                if fits.getheader(p).get("CTYPE1"):
                    break
            h = fits.getheader(p)
            if not h.get("CTYPE1"):
                log(f"   ASTAP 실패: {r.stdout[-300:]}")
                continue
        w = WCS(h).celestial
        ny, nx = fits.getdata(p).shape
        c = w.pixel_to_world(nx / 2, ny / 2)
        info[Path(p).stem] = dict(ra=float(c.ra.deg), dec=float(c.dec.deg))
    try:
        t = simbad_coord(obj)
    except Exception as e:  # 네트워크
        t = None
        log(f"solve: SIMBAD 조회 실패 {e}")
    if t is not None and info:
        from astropy.coordinates import SkyCoord
        k = next(iter(info))
        sep = SkyCoord(info[k]["ra"], info[k]["dec"], unit="deg").separation(t).arcmin
        info["target_sep_arcmin"] = float(sep)
        log(f"solve: 시야 중심 RA {info[k]['ra']:.4f} Dec {info[k]['dec']:+.4f}, {obj}(SIMBAD)까지 {sep:.1f}′")
    (sdir / "wcs_check.json").write_text(json.dumps(info, ensure_ascii=False, indent=1), encoding="utf-8")


def step_shortstack(work, log, min_frames=2, ref_filters=("V", "R", "B")):
    """짧은 노출 스택(밝은 별용). 한 필터에 노출이 여러 가지면(예: 30·60·90·120 s) 가장 짧은 노출 프레임만으로 따로 쌓는다.
    긴 노출에서 포화된 밝은 별(구상성단 적색거성 끝, M39·Coma·M36 의 밝은 멤버 등)을 여기서 잰다(08_02 가 겹치는 별로
    등급 차를 맞춰 붙임). 기준 프레임·격자는 본 스택(step_align_stack)과 같은 규칙으로 골라 화소가 1:1 로 대응한다.
    → 05_stack/short/stack_<F>.fits, count_<F>.fits, short.json(필터별 노출·장수·프레임 목록)."""
    q = _stacked_frames(work)
    info, parts = {}, []
    for f, g in q.groupby("filter"):
        ts = sorted(g["exptime"].dropna().unique())
        if len(ts) < 2:
            continue
        gs = g[g["exptime"] == ts[0]]
        if len(gs) < min_frames:
            continue
        parts.append(gs)
        info[f] = dict(exptime=float(ts[0]), n=int(len(gs)), long_exptimes=[float(t) for t in ts[1:]],
                       frames=[Path(p).name for p in gs["file"]])
    sdir = work / "05_stack" / "short"
    if not parts:
        log("shortstack: 필터마다 노출이 하나뿐(또는 짧은 노출 프레임 부족) → 짧은 스택 없음")
        return
    acc = pd.read_csv(work / "04_qc" / "qc.csv")
    acc = acc[acc["accepted"]]
    combo = acc["combo"].iloc[0]
    g = acc[acc["combo"] == combo]
    pool = g[g["pixscale_src"] == "WCS"] if (g["pixscale_src"] == "WCS").any() else g
    ref_f = next((f for f in ref_filters if f in set(pool["filter"])), pool["filter"].iloc[0])
    ref_row = pool[pool["filter"] == ref_f].sort_values("fwhm").iloc[0]
    M06.FRAME_PLANE = False
    report = []
    stacks, ref_h = M06._group_stack(pd.concat(parts), ref_row, log, f"{combo}_short", report)
    w = M06._celestial_wcs(ref_h)
    sdir.mkdir(parents=True, exist_ok=True)
    for f, (st, cn, n) in stacks.items():
        h = w.to_header() if w is not None else fits.Header()
        h["FILTER"] = f
        h["NCOMBINE"] = n
        h["EXPTIME"] = (info[f]["exptime"], "short-exposure frames only")
        M06.write(sdir / f"stack_{f}.fits", st, h)
        M06.write(sdir / f"count_{f}.fits", cn)
        info[f]["n_stacked"] = int(n)
    pd.DataFrame(report).to_csv(sdir / "align_report.csv", index=False)
    (sdir / "short.json").write_text(json.dumps(dict(ref=Path(ref_row["file"]).name, filters=info), ensure_ascii=False,
                                                indent=1), encoding="utf-8")
    log("shortstack: " + ", ".join(f"{f} {v['exptime']:g} s × {v.get('n_stacked', 0)}장" for f, v in info.items()))


def _stacked_frames(work):
    """QC 통과 + 실제로 스택에 들어간 프레임(정렬 실패한 것은 뺌)."""
    q = pd.read_csv(work / "04_qc" / "qc.csv")
    q = q[q["accepted"]]
    rp = work / "05_stack" / "align_report.csv"
    if rp.exists():
        rep = pd.read_csv(rp)
        used = set(rep.loc[~rep["status"].astype(str).str.startswith("정렬 실패"), "file"].map(lambda p: Path(p).name))
        q = q[q["file"].map(lambda p: Path(p).name).isin(used)]
    return q


def _stack_wcs(work):
    from astropy.wcs import WCS
    h = fits.getheader(work / "05_stack" / "stack_V.fits")
    w = WCS(h).celestial
    return w if w.has_celestial else None


def _frame_mapper(work, rec, ws, cache):
    """프레임 화소 ↔ 스택 화소 변환 함수 쌍. 프레임에 WCS 가 있으면 WCS 로, 없으면(2026-10-12 Coma RiLA600: V·R 프레임
    33장이 A3 에서 솔빙 안 됨) astroalign 으로 보정 프레임 → V 스택 닮음변환을 구해 쓴다(스택도 astroalign 으로 정렬됐음)."""
    from astropy.wcs import WCS
    wf = WCS(fits.getheader(rec["file"])).celestial
    if wf.has_celestial:
        return (lambda x, y: ws.world_to_pixel(wf.pixel_to_world(x, y)),
                lambda x, y: wf.world_to_pixel(ws.pixel_to_world(x, y)), "WCS")
    import astroalign as aa
    if "ref" not in cache:
        cache["ref"] = np.ascontiguousarray(np.nan_to_num(fits.getdata(work / "05_stack" / "stack_V.fits")).astype(np.float32))
    src = np.ascontiguousarray(np.nan_to_num(fits.getdata(rec["file"])).astype(np.float32))
    T, _ = aa.find_transform(src, cache["ref"], detection_sigma=5, max_control_points=60)
    return (lambda x, y: tuple(T(np.c_[np.atleast_1d(x), np.atleast_1d(y)]).T),
            lambda x, y: tuple(T.inverse(np.c_[np.atleast_1d(x), np.atleast_1d(y)]).T), "astroalign")


def step_satmap(work, log, lin_frac=0.75):
    """각 통과 프레임의 원본 ADU 에서 비선형·포화 화소 덩어리를 찾아 스택 좌표로 옮긴다."""
    from astropy.wcs import WCS
    from scipy import ndimage
    lev = json.loads((work / "04_qc" / "raw_levels.json").read_text(encoding="utf-8"))
    thr = lin_frac * lev["sat_adu"]
    ws = _stack_wcs(work)
    if ws is None:
        raise RuntimeError("스택 WCS 없음 → satmap 불가")
    q = _stacked_frames(work)
    rows, no_wcs, failed, cache = [], 0, 0, {}
    for r in q.to_dict("records"):
        with fits.open(r["src"], memmap=False) as h:
            raw = h[0].data.astype(np.float32)
        lab, n = ndimage.label(raw >= thr, structure=np.ones((3, 3)))
        if n == 0:
            continue
        idx = np.arange(1, n + 1)
        npix = ndimage.sum(np.ones_like(raw), lab, idx)
        keep = idx[npix >= 2]
        if len(keep) == 0:
            continue
        try:
            to_stack, _, how = _frame_mapper(work, r, ws, cache)
        except Exception as e:
            failed += 1
            log(f"   satmap {Path(r['file']).name}: 스택 좌표 변환 실패({type(e).__name__}) → 이 프레임 포화 덩어리 못 옮김")
            continue
        no_wcs += how != "WCS"
        cy, cx = np.array(ndimage.center_of_mass(np.ones_like(raw), lab, keep)).T
        mx = ndimage.maximum(raw, lab, keep)
        sx, sy = to_stack(cx, cy)
        for a, b, c, d in zip(sx, sy, npix[keep - 1], mx):
            rows.append(dict(filter=r["filter"], frame=Path(r["file"]).name, x_stack=float(a), y_stack=float(b),
                             npix=int(c), raw_max=float(d), map=how))
    df = pd.DataFrame(rows, columns=["filter", "frame", "x_stack", "y_stack", "npix", "raw_max", "map"])
    df.to_csv(work / "05_stack" / "satpix.csv", index=False)
    meta = dict(lin_frac=lin_frac, thr_adu=thr, frames=int(len(q)), frames_astroalign=int(no_wcs), frames_map_failed=failed)
    (work / "05_stack" / "satpix.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    log(f"satmap: 원본 ≥ {thr:.0f} ADU 덩어리 {len(df)}개(프레임 {len(q)}장, WCS 없어 astroalign 으로 옮김 {no_wcs}장, 실패 {failed}장) "
        + ", ".join(f"{f} {n}" for f, n in df["filter"].value_counts().items()))


def step_framephot(work, log, n_per_filter=5, max_stars=1500):
    """스택의 밝은 별을 낱장 프레임 몇 장에서 조리개 측광(스택 등급 검증용)."""
    import sep
    from astropy.wcs import WCS
    from scipy.spatial import cKDTree
    ws = _stack_wcs(work)
    st = fits.getdata(work / "05_stack" / "stack_V.fits").astype(np.float64)
    d = np.ascontiguousarray(np.nan_to_num(st, nan=np.nanmedian(st)))
    bk = sep.Background(d, bw=64, bh=64)
    sub = d - bk.back()
    sep.set_extract_pixstack(5_000_000)
    obj = sep.extract(sub, 5.0, err=bk.globalrms, minarea=5)
    obj = obj[obj["flag"] == 0]
    sp = pd.read_csv(work / "05_stack" / "satpix.csv") if (work / "05_stack" / "satpix.csv").exists() else pd.DataFrame()
    if len(sp):
        far = cKDTree(sp[["x_stack", "y_stack"]].values).query(np.c_[obj["x"], obj["y"]])[0] > 25
        obj = obj[far]
    obj = np.sort(obj, order="flux")[::-1][:max_stars]
    world = ws.pixel_to_world(obj["x"], obj["y"])
    q = _stacked_frames(work).sort_values("date_obs")
    lev = json.loads((work / "04_qc" / "raw_levels.json").read_text(encoding="utf-8"))
    gain = lev.get("gain") or 1.0
    rows, cache = [], {}
    for f in ("B", "V"):
        g = q[q["filter"] == f]
        if g.empty:
            continue
        pick = g.iloc[np.unique(np.linspace(0, len(g) - 1, min(n_per_filter, len(g))).round().astype(int))]
        for r in pick.to_dict("records"):
            with fits.open(r["file"], memmap=False) as h:
                a = h[0].data.astype(np.float64)
            try:
                _, to_frame, how = _frame_mapper(work, r, ws, cache)
            except Exception as e:
                log(f"   framephot {Path(r['file']).name}: 좌표 변환 실패({type(e).__name__}) → 건너뜀")
                continue
            x, y = (np.asarray(v, float) for v in to_frame(obj["x"], obj["y"]))
            ins = (x > 30) & (y > 30) & (x < a.shape[1] - 30) & (y < a.shape[0] - 30)
            a = np.ascontiguousarray(np.nan_to_num(a, nan=np.nanmedian(a)))
            b = sep.Background(a, bw=64, bh=64)
            s = a - b.back()
            fw = float(r["fwhm"]) if np.isfinite(r["fwhm"]) else 4.0
            fl, fe, _ = sep.sum_circle(s, x[ins], y[ins], max(fw, 2.0), err=b.globalrms, gain=gain,
                                       bkgann=(2.5 * fw, 4 * fw), subpix=5)
            with np.errstate(invalid="ignore", divide="ignore"):
                m = -2.5 * np.log10(fl)
                em = 1.0857 * fe / fl
            for k, i in enumerate(np.where(ins)[0]):
                rows.append(dict(star=int(i), ra=world[i].ra.deg, dec=world[i].dec.deg, filter=f, map=how,
                                 frame=Path(r["file"]).name, date_obs=r["date_obs"], exptime=r["exptime"],
                                 fwhm_px=fw, mag=m[k], emag=em[k]))
    df = pd.DataFrame(rows)
    df.to_csv(work / "05_stack" / "framephot.csv", index=False)
    log(f"framephot: 별 {len(obj)}개 × 프레임 " + ", ".join(f"{f} {n}" for f, n in df.groupby("filter")["frame"].nunique().items()))


# ----------------------------------------------------------------------------- 로컬 작업 폴더
def push(nas, local, log, frames=False, keep=False):
    """로컬 → NAS. 01_lights·03_calibrated 는 frames=True 일 때만. 크기 대조 후 로컬 삭제."""
    (local / FLAG).touch()
    LW.swap_csv_paths(local, local, nas)
    excl = ["--exclude", FLAG] + ([] if frames else ["--exclude", "/01_lights", "--exclude", "/03_calibrated"])
    LW.rsync(local, nas, log, extra=excl)
    diff = LW.rsync(local, nas, log, extra=[*excl, "--dry-run", "--size-only", "--out-format=%n"])
    left = [x for x in diff.splitlines() if x and not x.endswith("/")]
    if left:
        log(f"local: 올린 뒤 크기 다른 파일 {len(left)}개 → 로컬 사본 보존 {local}")
        return False
    (local / FLAG).unlink()
    if not keep:
        shutil.rmtree(local)
    LW.file_log(nas / "process_log.txt")(f"local: NAS 로 올림·크기 확인, 로컬 사본 {'유지' if keep else '삭제'}")
    return True


ALL_STEPS = ["collect", "masters", "flatmatch", "calibrate", "solveframes", "levels", "qc", "stack", "shortstack", "solve",
             "satmap", "framephot"]


def run_job(job, args_d):
    """작업 하나. 결과 dict(job, status, minutes, note)."""
    args = argparse.Namespace(**args_d)
    base = get_basedir(args.basedir)
    nas = base / C5 / JOBS_SUB / job["job"]
    t0 = time.time()
    if not args.force and (nas / "05_stack" / "framephot.csv").exists() and (nas / "05_stack" / "stack_B.fits").exists() \
            and args.steps == ",".join(ALL_STEPS):
        return dict(job=job["job"], status="skip(이미 있음)", minutes=0.0, note="")
    local = Path(args.local_root).expanduser() / C5 / job["job"]
    nas.mkdir(parents=True, exist_ok=True)
    if args.local:
        if (local / FLAG).exists():
            push(nas, local, print, frames=args.push_frames, keep=True)
        local.mkdir(parents=True, exist_ok=True)
        if (nas / "process_log.txt").exists():
            shutil.copy2(nas / "process_log.txt", local / "process_log.txt")
        (local / FLAG).touch()
        LW.swap_csv_paths(local, nas, local)   # 남겨 둔 로컬 사본(--keep-local)의 CSV 경로를 다시 로컬로
        work = local
    else:
        work = nas
    log = M06.Log(work / "process_log.txt")
    steps = args.steps.split(",")
    status, note = "ok", ""
    try:
        log(f"=== {job['job']} 단계 {steps} | 밤 {job['nights']} | 원본 {len(job['sources'])}폴더")
        log("명령: python Code/08_01_cmd_reduce.py " + " ".join(sys.argv[1:]))
        (work / "job.json").write_text(json.dumps(job, ensure_ascii=False, indent=1), encoding="utf-8")
        if "collect" in steps:
            step_collect(job["sources"], work, base, log)
        if "masters" in steps:
            M06.step_masters(work, base, log, flat_max_days=180)
        if "flatmatch" in steps:
            step_flatmatch(work, base, log)
        if "calibrate" in steps:
            M06.step_calibrate(work, log)
        if "solveframes" in steps:
            step_solveframes(work, log)
        if "levels" in steps:
            step_levels(work, log)
        if "qc" in steps:
            step_qc(work, log)
        if "stack" in steps:
            q = pd.read_csv(work / "04_qc" / "qc.csv")
            acc = q[q["accepted"]]
            for f in ("B", "V"):
                if (acc["filter"] == f).sum() == 0:
                    raise RuntimeError(f"QC 를 통과한 {f} 프레임 없음")
            M06.FRAME_PLANE = False
            M06.step_align_stack(work, log, ref_filters=("V", "R", "B"))
        if "shortstack" in steps:
            step_shortstack(work, log)
        if "solve" in steps:
            step_solve(work, job["cluster"], log)
        if "satmap" in steps:
            step_satmap(work, log)
        if "framephot" in steps:
            step_framephot(work, log)
    except Exception as e:
        status, note = "fail", f"{type(e).__name__}: {e}"
        log(f"실패: {note}\n{traceback.format_exc()[-1500:]}")
    log(f"=== 끝 {status} ({(time.time() - t0) / 60:.1f}분)")
    if args.local:
        try:
            push(nas, local, log, frames=args.push_frames, keep=args.keep_local)
        except OSError as e:
            note += f" | NAS 올리기 실패({e}) → 로컬 보존 {local}"
            status = "fail"
    return dict(job=job["job"], status=status, minutes=round((time.time() - t0) / 60, 1), note=note)


def main(argv=None):
    ap = argparse.ArgumentParser(description="성단 CMD 영상 처리: A3 복사→보정→QC→정렬·스택(B,V,R)")
    ap.add_argument("--plan", action="store_true", help="작업 목록만 만들고 끝냄")
    ap.add_argument("--all", action="store_true", help="모든 작업 실행")
    ap.add_argument("--job", action="append", default=[], help="작업 이름(여러 번 가능)")
    ap.add_argument("--cluster", action="append", default=[], help="이 성단의 작업만")
    ap.add_argument("--combos", default="campaign", choices=["campaign", "all"])
    ap.add_argument("--nights-from", default=NIGHTS_FROM,
                    help=f"이 날짜(YYYY-MM-DD) 이후 밤만 씀(기본 {NIGHTS_FROM}, 빈 문자열이면 제한 없음)")
    ap.add_argument("--steps", default=",".join(ALL_STEPS))
    ap.add_argument("--force", action="store_true", help="이미 스택이 있어도 다시")
    ap.add_argument("--workers", type=int, default=1, help="동시에 처리할 작업 수")
    ap.add_argument("--basedir", default=None)
    ap.add_argument("--local", action=argparse.BooleanOptionalAction, default=True,
                    help="(기본) ~/astro_work/C5-CMD/<작업> 에서 처리하고 NAS 로 올림")
    ap.add_argument("--local-root", default=str(LOCAL_ROOT))
    ap.add_argument("--keep-local", action="store_true")
    ap.add_argument("--push-frames", action="store_true", help="01_lights·03_calibrated 도 NAS 로 올림")
    args = ap.parse_args(argv)
    base = get_basedir(args.basedir)
    jobs, skipped = plan_jobs(base, args.combos, extra=[c for c in args.cluster if c not in CLUSTERS],
                              nights_from=args.nights_from)
    out = paths.OUTPUT_DIR / "cmd"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{k: (";".join(v) if isinstance(v, list) else v) for k, v in j.items()} for j in jobs]).to_csv(
        out / "cmd_job_plan.csv", index=False)
    if len(skipped):
        skipped.to_csv(out / "cmd_job_plan_skipped_nights.csv", index=False)
    print(f"작업 {len(jobs)}개 (관측 기간 {args.nights_from or '제한 없음'} 이후; 빠진 밤 {len(skipped)}개: 기간 밖·B·V 부족) "
          f"→ {out / 'cmd_job_plan.csv'}")
    for j in jobs:
        print(f"  {j['job']:55s} 밤 {j['n_nights']} B {j['n_B']:3d} V {j['n_V']:3d} R {j['n_R']:3d}")
    if args.plan:
        return
    sel = [j for j in jobs if args.all or j["job"] in args.job or j["cluster"] in args.cluster]
    if not sel:
        print("실행할 작업 없음(--all, --job, --cluster)")
        return
    res_path = out / "cmd_reduce_runs.csv"
    ad = vars(args)
    results = []
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(run_job, j, ad): j for j in sel}
            for fu in as_completed(futs):
                r = fu.result()
                print(f"[{datetime.now():%H:%M}] {r}", flush=True)
                results.append(r)
                _append(res_path, r)
    else:
        for j in sel:
            r = run_job(j, ad)
            print(f"[{datetime.now():%H:%M}] {r}", flush=True)
            results.append(r)
            _append(res_path, r)


def _append(path, r):
    r = dict(r, finished=f"{datetime.now():%Y-%m-%d %H:%M}")
    pd.DataFrame([r]).to_csv(path, mode="a", header=not Path(path).exists(), index=False)


if __name__ == "__main__":
    main()
