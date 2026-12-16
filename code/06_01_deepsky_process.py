# =============================================================================
# 06_01_deepsky_process.py — shared image-reduction module (used as a library by 08_01)
#                            공용 영상 처리 모듈(08_01 이 라이브러리로 불러 씀)
#
# English
#   This is the observatory's general deep-sky processing script. The cluster CMD pipeline uses
#   only its reduction functions: step_masters, step_calibrate, measure (QC), step_align_stack,
#   median_combine, read/write, pixscale, Log, ... (see `M06.` in 08_01_cmd_reduce.py).
#   The colour-picture finishing steps (PixInsight, WordPress etc.) are not used for the paper.
#   Public version: only the file name of the calibration-selection module was changed
#   (_calib_select.py instead of the full 02_01 pipeline) and this header added.
#
# 한국어
#   관측소의 일반 딥스카이 처리 스크립트다. 성단 CMD 파이프라인은 여기서 보정·QC·정렬·스택 함수만
#   쓴다(08_01 의 `M06.` 참조). 천체사진 후보정(PixInsight 등) 부분은 논문과 무관하다.
#   공개판에서 바꾼 것: 보정 프레임 선택 모듈 파일 이름(_calib_select.py)과 이 주석뿐.
# =============================================================================
"""
06_01_deepsky_process.py — 딥스카이 천체사진 처리: 보정 → QC → 정렬 → 스택 → 후보정 (2026-10-03)

자료 흐름(볼트 원칙): A3 원본 관측 폴더의 LIGHT 를 C7-AstroPhoto/<이름>/01_lights/ 로 **복사**해 와서 처리한다.
보정 프레임(BIAS/DARK/FLAT)은 02_01 과 같은 규칙(같은 카메라·비닝, 가까운 달, 같은 필터)으로 A3 에서 골라 읽기만 한다.

단계
  1 collect    A3 → 01_lights/<관측폴더>/  (복사, 이미 있으면 건너뜀)
  2 masters    02_masters/<관측폴더>/  master_bias, master_dark_<t>s(바이어스 뺀 암전류), master_flat_<F>(정규화)
  3 calibrate  03_calibrated/<F>/  (light − bias − dark×t/t_d) / flat   (float32)
  4 qc         04_qc/qc.csv, qc.png  — 별 수·FWHM·타원율·배경·배경잡음·별 신호(투명도)를 재고
               (필터 × 장비 조합)별로 이상치 제외. FWHM 은 픽셀과 초각(″) 둘 다 기록
  5 align      장비 조합(망원경_카메라_비닝)마다 픽셀 스케일(″/px)을 구해 공통 스케일로 다시 샘플링한 뒤,
               기준 프레임(공통 스케일 조합 중 가장 날카로운 L/H 프레임)에 astroalign 으로 정렬(회전·이동·자오선 반전)
               공통 스케일 기본값 = 입력 중 가장 거친 스케일(세밀한 자료를 줄임), --pixscale 로 지정 가능
  6 stack      05_stack/stack_<F>.fits  — 배경 맞춤 + 별 밝기로 투명도 보정 + 가중 시그마 클리핑 평균, 장수 지도
  7 finish     06_final/  — (기본 --finisher pi) PixInsight 후보정: 06_02_pixinsight_finish.js
               (GradientCorrection → 채널 합성 → BN·ColorCalibration → BlurXTerminator → NoiseXTerminator
                → MultiscaleAdaptiveStretch → LRGB/HOO/SHO 합성 → XISF·TIFF·JPG)
               (--finisher python) 공통 영역 자르기, 배경 기울기 제거(2차 다항식), 색 합성(LRGB/RGB/HOO/SHO/MONO),
               배경 중성화·별 기준 화이트밸런스, 자동 스트레치(MTF), PNG(16bit)·JPG·선형 FITS

사용 예
  python Code/06_01_deepsky_process.py --name M13_LRGB_20190529 --palette LRGB \
      --source "A3_CCD_obs_raw/QSI683ws_1bin/LIGHT_GSON300/M13_LIGHT_-_2019-05-29_-_GSON300_QSI683ws_-_1bin"
  (--source 여러 개 = 여러 밤 합치기, --steps qc,align,stack,finish 처럼 일부 단계만 다시 실행 가능)
"""
import argparse
import importlib.util
import json
import shutil
import re
import sys
import time
import warnings
from datetime import datetime
from glob import glob
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.stats import sigma_clipped_stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import _fits_naming as N  # noqa: E402
import _local_work as LW  # noqa: E402
from config import get_basedir  # noqa: E402
import paths  # noqa: E402,F401  (UTF-8 console output / 콘솔 출력 UTF-8)

warnings.simplefilter("ignore")
OUT_ROOT_NAME = "C7-AstroPhoto"
ALL_STEPS = ["collect", "masters", "calibrate", "qc", "align", "stack", "finish"]


def _load_0201():
    spec = importlib.util.spec_from_file_location("p0201", HERE / "_calib_select.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


class Log:
    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def __call__(self, *msg):
        line = f"[{datetime.now():%H:%M:%S}] " + " ".join(str(m) for m in msg)
        print(line, flush=True)
        with open(self.path, "a", encoding="utf-8") as f:
            f.write(line + "\n")


def read(path):
    with fits.open(path, memmap=False) as h:
        return h[0].data.astype(np.float32), h[0].header


def write(path, data, header=None):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fits.PrimaryHDU(np.asarray(data, dtype=np.float32), header=header).writeto(path, overwrite=True)


def median_combine(paths, prep=None, max_n=60):
    paths = list(paths)[:max_n]
    arr = np.stack([prep(read(p)[0]) if prep else read(p)[0] for p in paths])
    return np.median(arr, axis=0).astype(np.float32)


def pixscale(h, folder_info=None):
    """프레임의 픽셀 스케일(″/px)과 출처. WCS → PIXSCALE 헤더 → instruments.toml 제원 순."""
    try:
        from astropy.wcs import WCS
        from astropy.wcs.utils import proj_plane_pixel_scales
        if h.get("CTYPE1"):
            sc = float(np.mean(proj_plane_pixel_scales(WCS(h).celestial)) * 3600)
            if 0.05 < sc < 30:
                return sc, "WCS"
    except Exception:
        pass
    try:
        sc = float(h["PIXSCALE"])
        if 0.05 < sc < 30:
            return sc, "PIXSCALE"
    except (KeyError, TypeError, ValueError):
        pass
    import _astro_utilities as au
    info = folder_info or {}
    optic = N.normalize_optic(h.get("OPTIC") or info.get("optic"))
    ccd = N.model_of(N.normalize_ccd(h.get("CCDNAME") or info.get("ccd")))
    binning = float(h.get("XBINNING") or str(info.get("bin", "1")).replace("bin", "") or 1)
    f = au.OPTICDIC.get(optic, {}).get("FOCALLEN")
    px = au.CCDDIC.get(ccd, {}).get("PIXSIZE")
    if f and px:
        return 206.265 * float(px) * binning / float(f), "제원"
    return np.nan, "모름"


def combo_of(h, info):
    optic = N.normalize_optic(h.get("OPTIC") or info.get("optic"))
    ccd = N.clean_token(h.get("CAMUNIT") or h.get("CCDNAME") or info.get("ccd"))
    return f"{optic}_{ccd}_{int(float(h.get('XBINNING') or 1))}bin"


def exptime(h):
    for k in ("EXPTIME", "EXPOSURE"):
        try:
            return float(h[k])
        except (KeyError, TypeError, ValueError):
            pass
    return np.nan


# ----------------------------------------------------------------------------- 1 collect
def step_collect(sources, work, base, log):
    a4 = base / "A4_CCD_duplicate_files"
    for src in sources:
        src = (base / src) if not Path(src).is_absolute() else Path(src)
        files = sorted(glob(str(src / "*.fit*")))
        dst_dir = work / "01_lights" / src.name
        cnt = {}
        for f in files:
            for attempt in range(5):  # NAS 일시 오류(BlockingIOError EAGAIN 등)는 잠시 뒤 다시 시도(2026-10-04 IC410)
                try:
                    act, _ = N.place_file(f, dst_dir / Path(f).name, a4, mode="copy")
                    break
                except OSError as e:
                    if attempt == 4:
                        raise
                    log(f"   복사 재시도 {attempt + 1}/4 ({type(e).__name__}): {Path(f).name}")
                    time.sleep(5 * (attempt + 1))
            cnt[act] = cnt.get(act, 0) + 1
        log(f"collect {src.name}: {len(files)}장 {cnt}")


# ----------------------------------------------------------------------------- 2 masters
def nearest_day_files(paths, light_days):
    """플랫 후보 중 촬영일(UT 날짜)에 가장 가까운 날의 것만 고른다(같은 거리면 둘 다).

    도심 하늘은 프레임 배경이 수만 ADU 라 플랫이 1%만 틀려도 배경에 수백 ADU 의 얼룩이 생긴다.
    한 달치를 섞으면 먼지·주변 감광 무늬가 그날과 달라지므로(실측 1.5~1.7% 차이) 가장 가까운 날만 쓴다.
    """
    from datetime import date
    def d(s):
        try:
            return date.fromisoformat(s)
        except ValueError:
            return None
    lds = [d(x) for x in light_days if d(x)]
    by_day = {}
    for p in paths:
        by_day.setdefault(Path(p).name.split("_")[3][:10], []).append(p)
    if not lds:
        return paths, sorted(by_day)
    dist = {k: min(abs((d(k) - l).days) for l in lds) for k in by_day if d(k)}
    if not dist:
        return paths, sorted(by_day)
    best = min(dist.values())
    days = sorted(k for k, v in dist.items() if v <= max(best, 1))
    return [p for k in days for p in by_day[k]], days


def flat_excluded(path, filt, exclude_flat):
    """--exclude-flat 항목('관측일' 또는 '필터:관측일')에 걸리는 플랫인가."""
    day = Path(path).name.split("_")[3][:10]
    return any(e == day or e == f"{filt}:{day}" for e in exclude_flat)


def build_self_flat(light_dir, filt, mdir, base, log, min_targets=3, center_frac=0.2):
    """밤하늘 셀프 플랫(2026-10-07 NGC2419·NGC4147: 맞는 날짜 플랫이 없음).
    같은 밤·같은 장비 조합(폴더 이름의 날짜·광학계·카메라·비닝)으로 찍은 **다른 대상들**의 LIGHT 를 A3 에서 읽기만 해서
    bias·dark 를 빼고, 별·천체를 가린 뒤(sep 분할 지도, 넓힘) 하늘 평면으로 나눠 정규화 → 대상마다 중앙값 → 대상들 사이 중앙값.
    모든 대상에서 가려진 곳(가운데 천체)은 주변 값으로 매끈하게 채운다. 대상이 min_targets 보다 적으면 만들지 않는다."""
    import sep
    from scipy.ndimage import binary_dilation, gaussian_filter, median_filter
    m = re.match(r"^(.+)_LIGHT_-_(\d{4}-\d{2}-\d{2})_-_(.+)$", light_dir.name)
    if not m:
        return None
    day, rest = m.group(2), m.group(3)
    sibs = sorted(p for p in glob(str(base / "A3_CCD_obs_raw" / "*" / "*" / f"*_LIGHT_-_{day}_-_{rest}")) if Path(p).is_dir())
    bias = read(mdir / "master_bias.fits")[0] if (mdir / "master_bias.fits").exists() else None
    darks = {float(Path(p).stem.split("_")[-1][:-1]): read(p)[0] for p in glob(str(mdir / "master_dark_*s.fits"))}
    per_target = []
    for sd in sibs:
        fs = sorted(p for p in glob(str(Path(sd) / f"*_LIGHT_{filt}_*.fit*")))[:30]
        if len(fs) < 3:
            continue
        stack = []
        for p in fs:
            d, h = read(p)
            d = d.astype(np.float32)
            if bias is not None:
                if bias.shape != d.shape:
                    log(f"   self-flat {filt}: bias 방향이 LIGHT 와 달라 만들지 않음")
                    return None
                d = d - bias
            t = float(h.get("EXPTIME") or h.get("EXPOSURE") or 0)
            if darks:
                td = min(darks, key=lambda x: abs(x - t))
                if darks[td].shape == d.shape:
                    d = d - darks[td] * (t / td if td > 0 else 1.0)
            bk = sep.Background(np.ascontiguousarray(d), bw=128, bh=128)
            try:
                _, seg = sep.extract(np.ascontiguousarray(d - bk.back()), 2.0, err=bk.globalrms, segmentation_map=True, minarea=5)
                mask = binary_dilation(seg > 0, iterations=6)
            except Exception:
                mask = np.zeros(d.shape, bool)
            mask |= d > np.nanmedian(d) + 5 * bk.globalrms
            hh, ww = d.shape                         # 대상은 늘 가운데 → 가운데 원(짧은 변의 rc 배)은 쓰지 않음(성단·은하 빛이 플랫을 오염)
            yy, xx = np.ogrid[:hh, :ww]
            mask |= (yy - hh / 2) ** 2 + (xx - ww / 2) ** 2 < (center_frac * min(hh, ww)) ** 2
            pl = _bg_plane(np.where(mask, np.nan, d), n=8)
            lvl = np.nanmedian(np.where(mask, np.nan, d))
            if not np.isfinite(lvl) or lvl <= 0:
                continue
            stack.append(np.where(mask, np.nan, d / (lvl + pl)))
        if len(stack) >= 3:
            per_target.append(np.nanmedian(np.stack(stack), axis=0).astype(np.float32))
            log(f"   self-flat {filt}: {Path(sd).name.split('_LIGHT_')[0]} {len(stack)}장")
    if len(per_target) < min_targets:
        log(f"   self-flat {filt}: 같은 밤 대상 {len(per_target)}개(< {min_targets}) → 만들지 않음")
        return None
    flat = np.nanmedian(np.stack(per_target), axis=0)
    hole = ~np.isfinite(flat)
    if hole.any():   # 모든 대상에서 가려진 곳(가운데): 구멍 바로 바깥 고리(폭 = 구멍 반지름의 절반)에만 2차 2D 다항식을 맞춰 채우고,
        # 바깥 80 px 는 실제 플랫 → 다항식으로 서서히 바꿔 경계 계단을 없앤다(2026-10-07 NGC2419: 전체 4차 맞춤은 원 경계가 보였음)
        from scipy.ndimage import distance_transform_edt
        hh, ww = flat.shape
        dout = distance_transform_edt(~hole)          # 구멍 밖 화소의 구멍까지 거리
        rh = np.sqrt(hole.sum() / np.pi)
        ring = (~hole) & (dout < 0.5 * rh) & np.isfinite(flat)
        sy, sx = np.nonzero(ring)
        k = slice(None, None, max(1, len(sy) // 20000))
        X, Y = (sx[k] - ww / 2) / ww, (sy[k] - hh / 2) / hh
        terms = lambda X, Y: np.stack([X ** i * Y ** j for i in range(3) for j in range(3 - i)], axis=-1)
        cf, *_ = np.linalg.lstsq(terms(X, Y), flat[sy[k], sx[k]], rcond=None)
        gy, gx = np.mgrid[0:hh, 0:ww]
        poly = (terms((gx - ww / 2) / ww, (gy - hh / 2) / hh) @ cf).astype(np.float32)
        w = np.where(hole, 1.0, np.clip(1 - dout / 80.0, 0, 1))
        w = w * w * (3 - 2 * w)
        flat = np.where(hole, poly, (1 - w) * np.nan_to_num(flat, nan=1.0) + w * poly)
    flat = gaussian_filter(flat, 1.5)                # 화소 잡음만 줄임(먼지 고리는 수십 px 라 남음)
    c = flat[flat.shape[0] // 4: 3 * flat.shape[0] // 4, flat.shape[1] // 4: 3 * flat.shape[1] // 4]
    flat = flat / np.median(c)
    flat[~np.isfinite(flat) | (flat < 0.05)] = 1.0
    write(mdir / f"master_flat_{filt}.fits", flat.astype(np.float32))
    log(f"   self-flat {filt}: 대상 {len(per_target)}개로 만듦(빈 곳 {hole.mean() * 100:.1f}% 채움)")
    return True


def step_masters(work, base, log, flat_max_days=180, exclude_flat=(), flat_borrow="", self_flat=""):
    m0201 = _load_0201()
    for light_dir in sorted((work / "01_lights").iterdir()):
        info = m0201.parse_light_folder(light_dir.name)
        sel = m0201.select_calibration_sources(light_dir, info, base, cal_max_days=0,
                                               cal_max_days_flat=flat_max_days)
        mdir = work / "02_masters" / light_dir.name
        mdir.mkdir(parents=True, exist_ok=True)
        meta = {"notes": sel["notes"], "bias": len(sel["bias"]),
                "darks": {str(k): len(v) for k, v in sel["darks"].items()},
                "flats": {k: len(v) for k, v in sel["flats"].items()}}
        bias = None
        if sel["bias"]:
            bias = median_combine(sel["bias"])
            write(mdir / "master_bias.fits", bias)
        zero = bias if bias is not None else 0.0
        for t, paths in sel["darks"].items():
            write(mdir / f"master_dark_{float(t):g}s.fits", median_combine(paths, lambda d: d - zero))
        light_days = sorted({Path(p).name.split("_")[3][:10] for p in glob(str(light_dir / "*.fit*"))})
        for filt, paths in list(sel["flats"].items()):
            if exclude_flat:
                kept = [p for p in paths if not flat_excluded(p, filt, exclude_flat)]
                if len(kept) < len(paths):
                    log(f"   flat {filt}: --exclude-flat 로 {len(paths) - len(kept)}장 뺌")
                if not kept:
                    log(f"   flat {filt}: 남은 플랫 없음 → 이 필터는 플랫 보정 안 함")
                    meta["flats"][filt] = "0장(모두 제외)"
                    continue
                paths = kept
            paths, used_days = nearest_day_files(paths, light_days)
            meta["flats"][filt] = f"{len(paths)}장 {','.join(used_days)}"
            def prep(d):
                d = d - zero
                return d / np.median(d[d.shape[0] // 4: 3 * d.shape[0] // 4, d.shape[1] // 4: 3 * d.shape[1] // 4])
            flat = median_combine(paths, prep)
            flat[~np.isfinite(flat) | (flat < 0.05)] = 1.0
            write(mdir / f"master_flat_{filt}.fits", flat)
        # --self-flat "B,G,L,R"(또는 all): 같은 밤 다른 대상 LIGHT 로 만든 셀프 플랫으로 바꿈(빌리기보다 먼저)
        if self_flat:
            light_filts0 = {Path(p).name.split("_")[2] for p in glob(str(light_dir / "*.fit*"))}
            want = light_filts0 if str(self_flat).lower() == "all" else {x.strip() for x in str(self_flat).split(",")} & light_filts0
            for f in sorted(want):
                if build_self_flat(light_dir, f, mdir, base, log):
                    meta["flats"][f] = "셀프 플랫"
        # --flat-borrow "G:L,L:B": 이 밤에 X 필터 플랫이 없으면 같은 밤 마스터 플랫 Y 를 대신 쓴다(2026-10-06 NGC2419·4147:
        # GSON300+STF-8300M 은 2022-09 뒤 G 플랫이 없어 G·L 이 보정 안 돼 먼지 고리). 센서 창의 먼지·주변 감광은 필터와 거의 무관.
        light_filts = {Path(p).name.split("_")[2] for p in glob(str(light_dir / "*.fit*"))}
        for pair in [x for x in str(flat_borrow).split(",") if ":" in x]:
            x, y = (t.strip() for t in pair.split(":"))
            if x in light_filts and not (mdir / f"master_flat_{x}.fits").exists() and (mdir / f"master_flat_{y}.fits").exists():
                shutil.copyfile(mdir / f"master_flat_{y}.fits", mdir / f"master_flat_{x}.fits")
                meta["flats"][x] = f"{y} 플랫 빌림"
                log(f"   flat {x}: 이 밤 {x} 플랫 없음 → {y} 플랫을 씀(--flat-borrow)")
        (mdir / "selection.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
        log(f"masters {light_dir.name}: bias {meta['bias']}장, dark {meta['darks']}, flat {meta['flats']}"
            + (f" | {'; '.join(sel['notes'])}" if sel["notes"] else ""))


# ----------------------------------------------------------------------------- 3 calibrate
_AXIS_SWAPS = {"rot90": lambda a: np.rot90(a, 1), "rot270": lambda a: np.rot90(a, 3),
               "transpose": lambda a: a.T, "antitranspose": lambda a: np.rot90(a, 2).T}


def orient_masters(light, masters, log, tag):
    """LIGHT 와 마스터의 가로·세로가 바뀌어 저장된 경우(촬영 프로그램 차이, 예: 2017 MaxIm 세로 저장) 마스터를 돌려 맞춘다.

    축이 바뀌는 네 변환 중 dark(없으면 bias)의 핫픽셀이 LIGHT 의 핫픽셀과 가장 잘 겹치는 것을 고른다.
    """
    from scipy import ndimage
    shapes = {np.shape(m) for m in masters.values() if np.ndim(m) == 2}
    if not shapes or shapes == {light.shape}:
        return masters
    ref_key = next((k for k in masters if k.startswith("dark")), next(iter(masters)))
    ref = masters[ref_key]
    if ref.shape != light.shape[::-1]:
        raise ValueError(f"{tag}: LIGHT {light.shape} 와 마스터 {ref.shape} 크기가 맞지 않음")
    lh = light - ndimage.median_filter(light, 3)
    score = {}
    for name, T in _AXIS_SWAPS.items():
        r = T(ref)
        rh = r - ndimage.median_filter(r, 3)
        hot = rh > np.percentile(rh, 99.95)
        score[name] = float(np.median(lh[hot]) / (1.4826 * np.median(np.abs(lh)) + 1e-6))
    best = max(score, key=score.get)
    log(f"   방향 맞춤 {tag}: LIGHT {light.shape} ≠ 마스터 {ref.shape} → 마스터에 {best} 적용 "
        f"(핫픽셀 일치 {', '.join(f'{k} {v:.1f}' for k, v in score.items())})")
    return {k: (_AXIS_SWAPS[best](v) if np.ndim(v) == 2 else v) for k, v in masters.items()}

def step_calibrate(work, log, no_calibration=False):
    m0201 = _load_0201()
    rows, nofilt = [], []
    for light_dir in sorted((work / "01_lights").iterdir()):
        info = m0201.parse_light_folder(light_dir.name) or {}
        mdir = work / "02_masters" / light_dir.name
        if no_calibration:  # 보정 없이 정렬·스택만(비교·비상용)
            mdir = work / "__no_calibration__"
        bias = read(mdir / "master_bias.fits")[0] if (mdir / "master_bias.fits").exists() else 0.0
        darks = {float(Path(p).stem.split("_")[-1][:-1]): read(p)[0] for p in glob(str(mdir / "master_dark_*s.fits"))}
        flats = {Path(p).stem.split("master_flat_")[1]: read(p)[0] for p in glob(str(mdir / "master_flat_*.fits"))}
        oriented = False
        for f in sorted(glob(str(light_dir / "*.fit*"))):
            d, h = read(f)
            if not oriented:
                ms = {"bias": bias, **{f"dark{k}": v for k, v in darks.items()}, **{f"flat{k}": v for k, v in flats.items()}}
                ms = orient_masters(d, ms, log, light_dir.name)
                bias = ms["bias"]
                darks = {k: ms[f"dark{k}"] for k in darks}
                flats = {k: ms[f"flat{k}"] for k in flats}
                oriented = True
            filt = N.normalize_filter(h.get("FILTER"))
            filt = {"HA": "H"}.get(filt, filt)
            if not filt or not str(filt).isalnum() or not str(filt)[0].isalpha():
                # 필터를 모르는 프레임('-' 등)은 어느 채널에도 넣을 수 없다(PixInsight 창 이름도 안 됨, 2026-10-04 NGC1491)
                nofilt.append(Path(f).name)
                continue
            t = exptime(h)
            out = d - bias
            dark_note = "none"
            if darks:
                td = min(darks, key=lambda x: abs(x - t))
                out = out - darks[td] * (t / td if td > 0 else 1.0)
                dark_note = f"{td:g}s" + ("" if td == t else f"x{t / td:.2f}")
            flat_key = filt if filt in flats else {"H": "HA", "HA": "H"}.get(filt)
            if flat_key in flats:
                out = out / flats[flat_key]
                flat_note = flat_key
            else:
                flat_note = "none"
            h["CALNOTE"] = f"bias={'y' if np.ndim(bias) else 'n'} dark={dark_note} flat={flat_note}"
            dst = work / "03_calibrated" / filt / (Path(f).stem + ".fits")
            write(dst, out, h)
            sc, sc_src = pixscale(h, info)
            rows.append(dict(file=str(dst), src=f, filter=filt, exptime=t, night=light_dir.name,
                             date_obs=h.get("DATE-OBS"), dark=dark_note, flat=flat_note,
                             combo=combo_of(h, info), pixscale=sc, pixscale_src=sc_src))
    if nofilt:
        log(f"calibrate: 필터 정보가 없는 프레임 {len(nofilt)}장 제외 (예: {nofilt[0]})")
    df = pd.DataFrame(rows)
    df.to_csv(work / "03_calibrated" / "calibrated.csv", index=False)
    no_flat = (df["flat"] == "none").sum()
    log(f"calibrate: {len(df)}장, 필터별 {df['filter'].value_counts().to_dict()}, 플랫 없음 {no_flat}장")
    for c, g in df.groupby("combo"):
        log(f"   장비 조합 {c}: {len(g)}장, 픽셀 스케일 {g['pixscale'].median():.3f}″/px "
            f"(출처 {g['pixscale_src'].value_counts().to_dict()})")


# ----------------------------------------------------------------------------- 4 qc
def measure(data):
    import sep
    d = np.ascontiguousarray(data, dtype=np.float32)
    bkg = sep.Background(d, bw=64, bh=64)
    sub = d - bkg
    sep.set_extract_pixstack(3_000_000)
    obj = None
    for th in (5.0, 10.0, 20.0):   # 밝고 큰 성운(M42 등)은 검출 픽셀이 넘쳐 sep 가 실패 → 기준을 높여 다시(2026-10-04)
        try:
            obj = sep.extract(sub, th, err=bkg.globalrms, minarea=6)
            break
        except Exception:
            continue
    if obj is None:
        return dict(n_stars=0, fwhm=np.nan, ecc=np.nan, bkg=float(bkg.globalback), bkg_rms=float(bkg.globalrms),
                    star_flux=np.nan)
    good = obj[(obj["flag"] == 0) & (obj["a"] > 0.5)]
    if len(good) > 20:  # 포화 별 제외: 가장 밝은 5%
        good = good[good["peak"] < np.percentile(good["peak"], 95)]
    if len(good) < 5:
        return dict(n_stars=len(obj), fwhm=np.nan, ecc=np.nan, bkg=bkg.globalback, bkg_rms=bkg.globalrms,
                    star_flux=np.nan)
    good = np.sort(good, order="flux")[::-1][:200]
    r, _ = sep.flux_radius(sub, good["x"], good["y"], 6.0 * good["a"], 0.5, subpix=5)
    return dict(n_stars=len(obj), fwhm=float(np.median(2 * r)), ecc=float(np.median(1 - good["b"] / good["a"])),
                bkg=float(bkg.globalback), bkg_rms=float(bkg.globalrms),
                star_flux=float(np.median(good["flux"][:50])))


def step_qc(work, log, exclude=()):
    cal = pd.read_csv(work / "03_calibrated" / "calibrated.csv")
    res = []
    for rec in cal.to_dict("records"):
        d, _ = read(rec["file"])
        res.append({**rec, **measure(d)})
    q = pd.DataFrame(res)
    q["fwhm_arcsec"] = q["fwhm"] * q["pixscale"]

    def robust_hi(x, k):
        med = np.nanmedian(x)
        mad = 1.4826 * np.nanmedian(np.abs(x - med))
        return med, med + k * max(mad, 0.05 * abs(med))

    reasons = []
    # 장비 조합마다 픽셀 크기가, 밤마다 하늘 밝기·시상이 달라(예: 홍천 vs 수원) 기준을 (필터·조합·밤)별로 잡는다.
    # 3장 미만인 밤은 같은 필터·조합 전체를 기준으로 쓴다.
    q["_grp"] = q["filter"].astype(str) + "|" + q["combo"].astype(str) + "|" + q["night"].astype(str)
    small = q.groupby("_grp")["file"].transform("size") < 3
    q.loc[small, "_grp"] = q.loc[small, "filter"].astype(str) + "|" + q.loc[small, "combo"].astype(str) + "|*"
    for _, g in q.groupby("_grp"):
        f_med, f_hi = robust_hi(g["fwhm"], 3)
        e_med, e_hi = robust_hi(g["ecc"], 3)
        b_med, b_hi = robust_hi(g["bkg"], 5)
        n_med = np.nanmedian(g["n_stars"])
        s_med = np.nanmedian(g["star_flux"])
        for i, r in g.iterrows():
            why = []
            if not np.isfinite(r["fwhm"]) or r["n_stars"] < 0.5 * n_med:
                why.append(f"별 부족({r['n_stars']:.0f}<{0.5 * n_med:.0f})")
            if np.isfinite(r["fwhm"]) and r["fwhm"] > max(f_hi, 1.3 * f_med):
                why.append(f"FWHM {r['fwhm']:.2f}>{max(f_hi, 1.3 * f_med):.2f}")
            if np.isfinite(r["ecc"]) and r["ecc"] > max(e_hi, 0.25):
                why.append(f"타원율 {r['ecc']:.2f}(별 흐름)")
            if r["bkg"] > max(b_hi, 2.0 * b_med):
                why.append(f"배경 밝음 {r['bkg']:.0f}")
            if np.isfinite(r["star_flux"]) and r["star_flux"] < 0.4 * s_med:
                why.append(f"별 신호 {r['star_flux'] / s_med:.0%}(구름·투명도)")
            reasons.append((i, "; ".join(why)))
    for i, w in reasons:
        q.loc[i, "reject"] = w
    # 사용자 지정 제외: "필터:관측일" 또는 파일 이름 일부(정규식). 예) H:2019-10-08 (달빛 기울기)
    for pat in exclude:
        if ":" in pat and re.match(r"^[A-Z]+:\d{4}-\d{2}-\d{2}$", pat):
            fl, day = pat.split(":")
            hit = (q["filter"] == fl) & q["night"].str.contains(day)
        else:
            hit = q["file"].str.contains(pat, regex=True)
        q.loc[hit, "reject"] = q.loc[hit, "reject"].fillna("").astype(str).str.cat(["제외 지정(" + pat + ")"] * int(hit.sum()), sep="; ").str.strip("; ")
        log(f"   제외 지정 {pat}: {int(hit.sum())}장")
    q["reject"] = q["reject"].fillna("")
    q = q.drop(columns=["_grp"])
    q["accepted"] = q["reject"] == ""
    qdir = work / "04_qc"
    qdir.mkdir(parents=True, exist_ok=True)
    q.to_csv(qdir / "qc.csv", index=False)
    _qc_plot(q, qdir / "qc.png")
    s = q.groupby(["combo", "filter"]).agg(acc=("accepted", "sum"), n=("accepted", "size"),
                                            fwhm=("fwhm_arcsec", "median"))
    for (c, f), r in s.iterrows():
        log(f"qc {c} {f}: 통과 {int(r['acc'])}/{int(r['n'])}, FWHM 중앙 {r['fwhm']:.2f}″")
    for r in q[~q["accepted"]].itertuples():
        log(f"   제외 {Path(r.file).name}: {r.reject}")


def _qc_plot(q, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["NanumGothic", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    q = q.sort_values("date_obs").reset_index(drop=True)
    fig, ax = plt.subplots(5, 1, figsize=(9, 9), sharex=True)
    for (f, c), g in q.groupby(["filter", "combo"]):
        lab = f if q["combo"].nunique() == 1 else f"{f} {c.split('_')[0]}"
        for a, col in zip(ax, ["fwhm_arcsec", "ecc", "n_stars", "star_flux", "bkg"]):
            a.plot(g.index, g[col], "o-", ms=3, lw=0.6, label=lab)
            bad = g[~g["accepted"]]
            a.plot(bad.index, bad[col], "x", color="k", ms=7)
            a.set_ylabel({"fwhm_arcsec": "FWHM [″]", "ecc": "1-b/a", "n_stars": "별 수",
                          "star_flux": "별 신호", "bkg": "배경 [ADU]"}[col])
    ax[0].legend(ncol=6, fontsize=8)
    ax[-1].set_xlabel("프레임(시간순), x = 제외")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ----------------------------------------------------------------------------- 5 align + 6 stack
def to_scale(d, from_scale, to_scale):
    """픽셀 스케일 from → to 로 다시 샘플링(줄일 땐 앨리어싱 방지 필터). 2% 이내면 그대로."""
    f = from_scale / to_scale
    if not np.isfinite(f) or abs(f - 1) < 0.02:
        return d
    from skimage.transform import rescale
    return rescale(np.nan_to_num(d, nan=np.nanmedian(d)), f, order=3, anti_aliasing=f < 1,
                   preserve_range=True).astype(np.float32)


def _ref_stars(ref):
    import sep
    rb = sep.Background(np.ascontiguousarray(np.nan_to_num(ref, nan=np.nanmedian(ref))))
    rsub = np.ascontiguousarray(np.nan_to_num(ref - rb.back()))
    stars = sep.extract(rsub, 8.0, err=rb.globalrms, minarea=8)
    # 포화 별 제외: 검출된 별 가운데 가장 밝은 5%만 뺀다.
    # (예전의 '영상 상위 0.01% 밝기의 70%' 기준은 별 꼭대기와 비슷해 거의 모든 별을 빼 버렸다 — 2026-10-03 M27)
    stars = stars[stars["flag"] == 0]
    if len(stars) > 20:
        stars = stars[stars["peak"] < np.percentile(stars["peak"], 95)]
    return rsub, np.sort(stars, order="flux")[::-1][:150]


def _flux_scale(img, rsub, stars, r=6.0):
    """기준 영상 별 위치에서의 밝기 비(투명도·장비 차이 보정)."""
    import sep
    fr, _, _ = sep.sum_circle(np.ascontiguousarray(np.nan_to_num(img)), stars["x"], stars["y"], r)
    fref, _, _ = sep.sum_circle(rsub, stars["x"], stars["y"], r)
    ok = (fr > 0) & (fref > 0)
    sc = float(np.median(fref[ok] / fr[ok])) if ok.sum() > 10 else 1.0
    return sc if 1e-3 < sc < 1e3 else 1.0


FRAME_PLANE = False   # --frame-plane


def _bg_plane(a, n=12):
    """배경 평면: n×n 칸 중앙값에 평면을 맞추되, 밝은 칸(은하·성운·성단)은 2.5σ 를 넘으면 빼고 다시 맞춘다(세 번)."""
    h, w = a.shape
    ys, xs, vs = [], [], []
    for i in range(n):
        for j in range(n):
            c = a[i * h // n:(i + 1) * h // n:2, j * w // n:(j + 1) * w // n:2]
            if np.isfinite(c).mean() > 0.5:
                ys.append((i + 0.5) * h / n); xs.append((j + 0.5) * w / n); vs.append(np.nanmedian(c))
    ys, xs, vs = map(np.array, (ys, xs, vs))
    if len(vs) < 6:
        return 0.0
    k = np.ones(len(vs), bool)
    for _ in range(3):
        A = np.c_[np.ones(k.sum()), xs[k], ys[k]]
        c, *_ = np.linalg.lstsq(A, vs[k], rcond=None)
        r = vs - (c[0] + c[1] * xs + c[2] * ys)
        sd = 1.4826 * np.median(np.abs(r[k] - np.median(r[k])))
        k = r < 2.5 * max(sd, 1e-6)          # 위로 튀는 칸(천체)만 뺀다
    yy, xx = np.mgrid[0:h, 0:w]
    return (c[1] * (xx - w / 2) + c[2] * (yy - h / 2)).astype(np.float32)   # 기울기만(평균 수준은 아래 globalback 이 뺌)


def _group_stack(g, ref_row, log, tag, report):
    """한 장비 조합 안에서 기준 프레임에 astroalign 으로 정렬 → 필터별 가중 시그마 클리핑 스택(그 조합의 원래 스케일)."""
    import astroalign as aa
    import sep
    ref, ref_h = read(ref_row["file"])
    rsub, stars = _ref_stars(ref)
    out = {}
    for filt, gf in g.groupby("filter"):
        frames, weights = [], []
        for rec in gf.to_dict("records"):
            d, dh = read(rec["file"])
            how = "ok"
            try:
                reg, foot = aa.register(np.ascontiguousarray(d), ref, detection_sigma=5, max_control_points=60)
            except Exception as e:
                # 별이 적은 협대역(Hα 등)은 astroalign 이 실패하기 쉽다 → 둘 다 WCS 가 있으면 WCS 로 재투영(2026-10-04 NGC2264 Hα 8장)
                wf, wr = _celestial_wcs(dh), _celestial_wcs(ref_h)
                if wf is None or wr is None:
                    report.append(dict(file=rec["file"], filter=filt, combo=rec["combo"], status=f"정렬 실패: {type(e).__name__}"))
                    continue
                from reproject import reproject_interp
                reg, fp = reproject_interp((np.nan_to_num(d.astype(np.float32)), wf), wr, shape_out=ref.shape)
                foot = ~(fp > 0.99)
                how = "ok"
                report.append(dict(file=rec["file"], filter=filt, combo=rec["combo"], status="WCS 재투영(astroalign 실패)"))
            reg = reg.astype(np.float32)
            reg[foot] = np.nan
            if FRAME_PLANE:   # 프레임마다 배경 기울기(평면)를 빼고 합친다(2026-10-06 M15·M101: 밤마다 기울기가 달라 경계·색 얼룩)
                reg = reg - _bg_plane(reg)
            bk = sep.Background(np.ascontiguousarray(np.nan_to_num(reg, nan=np.nanmedian(reg))))
            reg = reg - bk.globalback
            sc = _flux_scale(reg, rsub, stars)
            reg *= sc
            noise = bk.globalrms * sc
            frames.append(reg)
            weights.append(1.0 / max(noise, 1e-6) ** 2)
            report.append(dict(file=rec["file"], filter=filt, combo=rec["combo"], status=how, scale=sc, noise=noise))
        if frames:
            stack, count = sigma_clip_mean(np.stack(frames), np.array(weights))
            out[filt] = (stack, count, len(frames))
        log(f"stack {tag} {filt}: {len(frames)}장 결합 (정렬 실패 "
            f"{sum(1 for r in report if r['filter'] == filt and r['combo'] == tag and r['status'].startswith('정렬 실패'))}, "
            f"WCS 재투영 {sum(1 for r in report if r['filter'] == filt and r['combo'] == tag and r['status'].startswith('WCS'))})")
    return out, ref_h


def _celestial_wcs(h):
    from astropy.wcs import WCS
    try:
        w = WCS(h).celestial
        return w if w.has_celestial else None
    except Exception:
        return None


def _scaled_wcs(w, shape, factor):
    """픽셀 스케일을 factor 배(>1 이면 픽셀이 커짐)로 바꾼 WCS 와 새 크기."""
    w2 = w.deepcopy()
    w2.sip = None
    if w2.wcs.has_cd():
        w2.wcs.cd = w2.wcs.cd * factor
    else:
        w2.wcs.cdelt = w2.wcs.cdelt * factor
    w2.wcs.crpix = (np.array(w2.wcs.crpix) - 0.5) / factor + 0.5
    return w2, (int(round(shape[0] / factor)), int(round(shape[1] / factor)))


def step_align_stack(work, log, ref_filters=("L", "H", "R", "G", "V"), target_scale=None):
    """장비 조합(망원경_카메라_비닝)별로 정렬·스택한 뒤, 조합이 여럿이면 WCS 로 공통 스케일·격자에 재투영해 합친다.

    2026-10-03: 픽셀 스케일이 2.5배 다른 조합(M27: GSON300 0.93″ / RiLA600 0.37″)을 프레임 단위 별 무늬
    정렬(astroalign)로 직접 맞추면, 작은 시야의 밝은 별이 큰 영상의 밝은 별 목록과 겹치지 않아 전부 실패했다.
    → 조합 안에서는 astroalign(같은 스케일), 조합 사이는 플레이트 솔빙 좌표(WCS)로 맞춘다.
    """
    from reproject import reproject_adaptive, reproject_interp
    q = pd.read_csv(work / "04_qc" / "qc.csv")
    acc = q[q["accepted"]].copy()
    scales = acc.groupby("combo")["pixscale"].median()
    tgt = float(target_scale) if target_scale else float(scales.max())
    log("align: 장비 조합별 스케일 " + ", ".join(f"{c} {v:.3f}″/px" for c, v in scales.items())
        + f" → 공통 {tgt:.3f}″/px" + (" (지정)" if target_scale else " (가장 거친 스케일)"))
    sdir = work / "05_stack"
    sdir.mkdir(parents=True, exist_ok=True)
    report, groups = [], {}
    for combo, g in acc.groupby("combo"):
        pool = g[g["pixscale_src"] == "WCS"] if (g["pixscale_src"] == "WCS").any() else g
        ref_f = next((f for f in ref_filters if f in set(pool["filter"])), pool["filter"].iloc[0])
        ref_row = pool[pool["filter"] == ref_f].sort_values("fwhm").iloc[0]
        log(f"align {combo}: 기준 {Path(ref_row['file']).name} ({ref_f}, FWHM {ref_row['fwhm_arcsec']:.2f}″)")
        stacks, ref_h = _group_stack(g, ref_row, log, combo, report)
        groups[combo] = dict(stacks=stacks, header=ref_h, scale=float(scales[combo]))
    pd.DataFrame(report).to_csv(sdir / "align_report.csv", index=False)

    main = (scales - tgt).abs().idxmin()
    M = groups[main]
    fac = tgt / M["scale"]
    filters = sorted({f for G in groups.values() for f in G["stacks"]})
    if len(groups) == 1:
        # 스택은 기준 프레임 격자에 정렬돼 있으므로 기준 프레임의 WCS 를 그대로 붙인다(모자이크용, 2026-10-04)
        w1 = _celestial_wcs(M["header"])
        for f, (st, cn, n) in M["stacks"].items():
            w = w1
            if abs(fac - 1) > 0.02:
                st, cn = to_scale(st, M["scale"], tgt), to_scale(cn, M["scale"], tgt)
                w = _scaled_wcs(w1, M["stacks"][f][0].shape, fac)[0] if w1 is not None else None
            _write_stack(sdir, f, st, cn, n, tgt, [main], w)
        return

    w_main = _celestial_wcs(M["header"])
    if w_main is None:
        log(f"align: 기준 조합 {main} 의 기준 프레임에 WCS 가 없어 조합을 합칠 수 없음 → {main} 만 사용")
        groups = {main: M}
    any_shape = next(iter(M["stacks"].values()))[0].shape
    w_tgt, shape_tgt = _scaled_wcs(w_main, any_shape, fac) if w_main is not None else (None, any_shape)
    ref_for_flux = None
    for f in filters:
        layers = []
        for combo, G in groups.items():
            if f not in G["stacks"]:
                continue
            st, cn, n = G["stacks"][f]
            w = _celestial_wcs(G["header"])
            if w is None:
                log(f"   {combo} {f}: WCS 없음 → 제외")
                continue
            down = G["scale"] < tgt * 0.98
            fn = reproject_adaptive if down else reproject_interp
            kw = dict(conserve_flux=False) if down else {}
            r, _ = fn((np.nan_to_num(st, nan=0.0), w), w_tgt, shape_out=shape_tgt, **kw)
            rc, _ = reproject_interp((cn, w), w_tgt, shape_out=shape_tgt)
            r[~(rc > 0.5)] = np.nan
            layers.append((combo, r.astype(np.float32), np.nan_to_num(rc).astype(np.float32), n))
        if not layers:
            continue
        base = next((L for L in layers if L[0] == main), layers[0])
        rsub, stars = _ref_stars(base[1])
        comb_num = np.zeros(shape_tgt, np.float32)
        comb_w = np.zeros(shape_tgt, np.float32)
        count = np.zeros(shape_tgt, np.float32)
        for combo, r, rc, n in layers:
            sc = 1.0 if combo == base[0] else _flux_scale(r, rsub, stars)
            r = r * sc
            import sep
            noise = sep.Background(np.ascontiguousarray(np.nan_to_num(r, nan=np.nanmedian(r)))).globalrms
            wgt = np.where(np.isfinite(r), 1.0 / max(noise, 1e-6) ** 2, 0).astype(np.float32)
            comb_num += np.nan_to_num(r) * wgt
            comb_w += wgt
            count += rc
            log(f"   {f} {combo}: {n}장 스택을 {tgt:.3f}″/px 격자로 재투영, 밝기 배율 {sc:.3f}, 잡음 {noise:.1f}")
        st = np.where(comb_w > 0, comb_num / np.maximum(comb_w, 1e-12), np.nan).astype(np.float32)
        _write_stack(sdir, f, st, count, sum(L[3] for L in layers), tgt, [L[0] for L in layers], w_tgt)


def _write_stack(sdir, f, st, cn, n, tgt, combos, wcs=None):
    h = wcs.to_header() if wcs is not None else fits.Header()
    h["FILTER"] = f
    h["NCOMBINE"] = n
    h["PIXSCALE"] = (round(tgt, 4), "arcsec/px, common scale")
    h["COMBOS"] = ",".join(sorted(combos))
    write(sdir / f"stack_{f}.fits", st, h)
    write(sdir / f"count_{f}.fits", cn)


def sigma_clip_mean(cube, w, k=3.0, iters=3, chunk=256):
    """가중 시그마 클리핑 평균(행 단위로 나눠 메모리 절약). NaN(정렬 바깥)은 제외."""
    n, ny, nx = cube.shape
    out = np.full((ny, nx), np.nan, np.float32)
    cnt = np.zeros((ny, nx), np.float32)
    wv = w[:, None, None].astype(np.float32)
    for y0 in range(0, ny, chunk):
        c = cube[:, y0:y0 + chunk]
        mask = ~np.isfinite(c)
        for _ in range(iters):
            m = np.ma.array(c, mask=mask)
            med = np.ma.median(m, axis=0).filled(np.nan)
            std = m.std(axis=0).filled(np.nan)
            new = mask | (np.abs(c - med) > k * std)
            if (new == mask).all():
                break
            mask = new
        ww = np.where(mask, 0, wv)
        s = np.nansum(np.where(mask, 0, c) * ww, axis=0)
        ws = ww.sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[y0:y0 + chunk] = np.where(ws > 0, s / ws, np.nan)
        cnt[y0:y0 + chunk] = (~mask).sum(axis=0)
    return out, cnt


# ----------------------------------------------------------------------------- 7 finish
def remove_gradient(img, box=128, filt=3, thr=3.0, grow=6):
    """별·천체를 세그먼트로 가린 뒤, box px 격자의 배경 중앙값을 매끄럽게 이어 빼는 배경 모델(DBE 와 같은 생각).

    도심 하늘에서는 광공해 기울기와 플랫 잔차(하늘 수만 ADU × 플랫 오차 1~2%)가 겹쳐 큰 얼룩이 남는다.
    2026-10-03 M13 실측(남은 무늬/잡음): 원본 15 → 2차 다항식 6 → 세그먼트 가림+box256 4 → box128 1 → box64 0.3.
    격자가 작을수록 얼룩은 잘 지우지만 성운·은하의 넓은 희미한 부분도 배경으로 지울 수 있다 → 대상에 맞게 --bg-box.
    가리는 영역은 검출된 별·천체(세그먼트)뿐이다. '밝은 곳 전부'를 가리면 얼룩 자체가 가려져 지워지지 않는다.
    """
    import sep
    from scipy import ndimage
    d = np.ascontiguousarray(np.nan_to_num(img, nan=np.nanmedian(img)), dtype=np.float32)
    b0 = sep.Background(d, bw=box, bh=box, fw=filt, fh=filt)
    sep.set_extract_pixstack(5_000_000)
    sep.set_sub_object_limit(2048)
    _, seg = sep.extract(d - b0.back(), thr, err=b0.globalrms, minarea=5, segmentation_map=True)
    mask = ndimage.binary_dilation(seg > 0, iterations=grow)
    b1 = sep.Background(d, mask=mask, bw=box, bh=box, fw=filt, fh=filt)
    return (img - b1.back()).astype(np.float32)


def mtf(x, m):
    return ((m - 1) * x) / ((2 * m - 1) * x - m)


def auto_stretch(img, target=0.12, shadow=-2.8, ref=None):
    """PixInsight STF 와 같은 자동 스트레치. ref 를 주면 그 통계로 같은 변환(채널 연동)."""
    r = img if ref is None else ref
    med = np.nanmedian(r)
    mad = 1.4826 * np.nanmedian(np.abs(r - med))
    lo = med + shadow * mad
    hi = np.nanpercentile(r, 99.995)
    x = np.clip((img - lo) / (hi - lo), 0, 1)
    mn = np.clip((med - lo) / (hi - lo), 1e-6, 1)
    m = mtf(mn, target)  # 중앙값이 target 으로 가도록 하는 midtone
    return np.clip(mtf(x, m), 0, 1)


def star_white_balance(rgb, lum):
    import sep
    l = np.ascontiguousarray(np.nan_to_num(lum))
    b = sep.Background(l)
    obj = sep.extract(l - b, 10, err=b.globalrms, minarea=8)
    obj = obj[(obj["flag"] == 0)]
    obj = np.sort(obj, order="flux")[::-1][:300]
    fl = [sep.sum_circle(np.ascontiguousarray(np.nan_to_num(rgb[..., c])), obj["x"], obj["y"], 5.0)[0]
          for c in range(3)]
    ok = (fl[0] > 0) & (fl[1] > 0) & (fl[2] > 0)
    if ok.sum() < 20:
        return rgb, (1, 1, 1)
    g = fl[1][ok]
    k = (np.median(g / fl[0][ok]), 1.0, np.median(g / fl[2][ok]))
    return rgb * np.array(k, np.float32), k


def step_finish(work, log, palette, bg_box=128):
    import tifffile
    from PIL import Image
    from skimage import color
    sdir, fdir = work / "05_stack", work / "06_final"
    fdir.mkdir(parents=True, exist_ok=True)
    st = {Path(p).stem.split("_", 1)[1]: read(p)[0] for p in glob(str(sdir / "stack_*.fits"))
          if Path(p).stem.split("_", 1)[1].isalnum()}   # 예전 실행이 남긴 'stack_-' 같은 필터 없는 채널은 무시
    cn = {Path(p).stem.split("_", 1)[1]: read(p)[0] for p in glob(str(sdir / "count_*.fits"))}
    # 공통 영역: 모든 필터에서 장수가 그 필터 최댓값의 70% 이상인 직사각형
    cov = opts.get("cropCoverage") or 0.7   # 이 비율 이상 프레임이 덮은 곳만(2026-10-06 M101: 0.7 이면 회전된 밤의 테두리가 보임 → 0.95)
    valid = np.all([cn[f] >= cov * cn[f].max() for f in st], axis=0)
    ys, xs = np.where(valid)
    y0, y1, x0, x1 = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1
    st = {f: remove_gradient(v[y0:y1, x0:x1], box=bg_box) for f, v in st.items()}
    log(f"finish: 자르기 y{y0}:{y1} x{x0}:{x1}, 필터 {sorted(st)}")

    def pick(*names):
        for n_ in names:
            if n_ in st:
                return st[n_]
        return None

    name = work.name
    if palette in ("LRGB", "RGB"):
        R, G, B = pick("R"), pick("G"), pick("B")
        rgb = np.dstack([R, G, B])
        rgb -= np.nanmedian(rgb.reshape(-1, 3), axis=0)  # 배경 중성화
        L = pick("L") if palette == "LRGB" else None
        rgb, k = star_white_balance(rgb, L if L is not None else rgb.sum(2))
        log(f"화이트밸런스(별 기준, G=1): R×{k[0]:.3f} B×{k[2]:.3f}")
        lum_lin = rgb.mean(2)
        out = np.dstack([auto_stretch(rgb[..., c], ref=lum_lin) for c in range(3)])
        if L is not None:
            lab = color.rgb2lab(out)
            lab[..., 0] = auto_stretch(L) * 100
            # 색 포화도 약간 보강(L 로 밝기를 바꾸면 색이 묽어진다)
            lab[..., 1:] *= 1.0  # 채도 보강 없음(배경 얼룩까지 키우므로)
            out = np.clip(color.lab2rgb(lab), 0, 1)
    elif palette in ("HOO", "SHO"):
        H, O, S = pick("H", "HA"), pick("O"), pick("S")
        Hs, Os = auto_stretch(H), auto_stretch(O)
        if palette == "HOO" or S is None:
            out = np.dstack([Hs, 0.3 * Hs + 0.7 * Os, Os])
        else:
            out = np.dstack([auto_stretch(S), Hs, Os])
    else:
        one = st[sorted(st)[0]]
        out = np.dstack([auto_stretch(one)] * 3)
    out = np.nan_to_num(out)
    img16 = (out * 65535).astype(np.uint16)
    tifffile.imwrite(fdir / f"{name}.tif", img16)
    Image.fromarray((out * 255).astype(np.uint8)).save(fdir / f"{name}.jpg", quality=92)
    Image.fromarray((out * 255).astype(np.uint8)).save(fdir / f"{name}.png")
    write(fdir / f"{name}_linear_cropped_{'-'.join(sorted(st))}.fits", np.stack([st[f] for f in sorted(st)]))
    log(f"finish: {fdir / (name + '.jpg')}")


def inner_rect(valid):
    """valid(참=모든 필터가 충분히 덮는 곳) 안에 들어가는 큰 직사각형. 가장 덜 찬 가장자리를 한 줄씩 깎아 낸다.

    회전된 시야(여러 장비 조합·여러 밤)를 합치면 바깥 직사각형 모서리에 한쪽 자료만 있는 띠가 생긴다(2026-10-03 M27).
    """
    ys, xs = np.where(valid)
    y0, y1, x0, x1 = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1
    while y1 - y0 > 10 and x1 - x0 > 10:
        sub = valid[y0:y1, x0:x1]
        edges = {"t": sub[0].mean(), "b": sub[-1].mean(), "l": sub[:, 0].mean(), "r": sub[:, -1].mean()}
        e = min(edges, key=edges.get)
        if edges[e] >= 0.995:
            break
        step = max(1, int(0.002 * max(y1 - y0, x1 - x0)))
        if e == "t": y0 += step
        elif e == "b": y1 -= step
        elif e == "l": x0 += step
        else: x1 -= step
    return y0, y1, x0, x1


def to_tiff16(path):
    """float(0~1) TIFF → uint16 TIFF(채널당 16비트). 이미 16비트면 그대로."""
    import tifffile
    a = tifffile.imread(path)
    if a.dtype == np.uint16:
        return
    a16 = (np.clip(np.nan_to_num(a.astype(np.float64)), 0, 1) * 65535 + 0.5).astype(np.uint16)
    tifffile.imwrite(path, a16, photometric="rgb" if a16.ndim == 3 else "minisblack", compression="deflate")


def run_pixinsight(wrapper, env, logp, log, stall_min=10, tries=2):
    """PixInsight 자동 실행. 2026-10-04: 두 인스턴스가 겹쳐 시작하면 하나가 로그 0바이트로 멈췄다(모자이크 48분 정지).
    → 로컬 잠금 파일로 한 번에 하나만 돌리고, stall_min 분 동안 로그가 비어 있으면 끝내고 다시 시도한다."""
    import fcntl
    import os
    import signal
    import subprocess
    import types
    lock = Path.home() / ".cache" / "astro_pixinsight.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    with open(lock, "w") as lf:
        t0 = time.time()
        fcntl.flock(lf, fcntl.LOCK_EX)
        if time.time() - t0 > 5:
            log(f"finish(pi): 다른 PixInsight 작업을 {(time.time() - t0) / 60:.1f}분 기다림")
        for k in range(tries):
            if logp.exists():
                logp.unlink()
            # _pixinsight_gpu.sh: cuDNN 9.1 을 앞에 둬 RC Astro 가 GPU 로 돌게 함(없으면 PixInsight.sh, 2026-10-06)
            pr = subprocess.Popen(["bash", str(Path(__file__).with_name("_pixinsight_gpu.sh")), "--automation-mode", "-n", f"-r={wrapper}",
                                   "--force-exit"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env,
                                  start_new_session=True)
            t1, stalled = time.time(), False
            while pr.poll() is None:
                time.sleep(10)
                el = time.time() - t1
                if el > stall_min * 60 and (not logp.exists() or logp.stat().st_size == 0):
                    stalled = True
                elif el > 7200:
                    stalled = True
                if stalled:
                    os.killpg(pr.pid, signal.SIGKILL)
                    pr.wait()
                    break
            out, err = pr.communicate()
            if not stalled:
                return types.SimpleNamespace(stdout=out or "", stderr=err or "", returncode=pr.returncode)
            log(f"finish(pi): PixInsight 가 {(time.time() - t1) / 60:.0f}분 동안 진행 없음 → 끝내고 다시 시도 ({k + 1}/{tries})")
            time.sleep(15)
        return types.SimpleNamespace(stdout="", stderr="PixInsight 멈춤(재시도 실패)", returncode=-1)


def hdr_fill(st, spec, log):
    """HDR 중심부(2026-10-06 M42): 긴 노출에서 포화된 곳을 같은 밤의 포화 안 된 채널로 채운다(선형, 스택 공간).
    spec 예 "H:R,L:RGB" — H 의 포화부를 R 로, L 의 포화부를 R+G+B 로. 받는 채널 X 와 주는 채널 D 가
    둘 다 포화 안 된 밝은 띠(X 의 35~85 %)에서 X = a·D + b 를 맞추고, X 의 85 %(전환 시작)~97 %(완전 대체) 사이는
    smoothstep 으로 섞는다. 대체값이 원래보다 작아지지 않게 max 를 취한다. 별처럼 D 도 포화된 곳은 그대로 둔다."""
    out = dict(st)
    for pair in str(spec).split(","):
        x, d = (s.strip().upper() for s in pair.split(":"))
        if x not in st or not all(c in st for c in d):
            log(f"hdr: {pair} — 채널 없음, 건너뜀")
            continue
        X = st[x].astype(np.float64)
        D = sum(st[c].astype(np.float64) for c in d)
        top = np.nanpercentile(X, 99.999)                 # 포화 평탄부 높이
        dtop = np.nanpercentile(D, 99.999)
        sat = X >= 0.97 * top
        band = np.isfinite(X) & np.isfinite(D) & (X > 0.35 * top) & (X < 0.85 * top) & (D < 0.8 * dtop)
        if sat.sum() < 50 or band.sum() < 200:
            log(f"hdr: {x}←{d} — 포화 {int(sat.sum())}·맞춤 표본 {int(band.sum())} 부족, 건너뜀")
            continue
        a, b = np.polyfit(D[band], X[band], 1)
        for _ in range(2):                                # 2.5σ 밖 표본을 빼고 다시 맞춤
            r = X[band] - (a * D[band] + b)
            k = np.abs(r) < 2.5 * np.nanstd(r)
            a, b = np.polyfit(D[band][k], X[band][k], 1)
        t = np.clip((X - 0.85 * top) / (0.12 * top), 0, 1)
        t = t * t * (3 - 2 * t)
        Y = np.maximum(X, (1 - t) * X + t * (a * D + b))
        Y = np.where(np.isfinite(Y), Y, X)
        out[x] = Y.astype(np.float32)
        log(f"hdr: {x} 포화부 {int(sat.sum())}px 를 {d} 로 채움 (X = {a:.4g}·D + {b:.4g}, 맞춤 표본 {int(band.sum())}, "
            f"최대 {top:.4g} → {np.nanmax(Y):.4g}, ×{np.nanmax(Y) / top:.1f})")
    return out


def step_finish_pi(work, log, palette, opts):
    """자른 선형 스택을 PixInsight(06_02_pixinsight_finish.js)로 후보정한다."""
    import subprocess
    sdir, fdir = work / "05_stack", work / "06_final"
    fdir.mkdir(parents=True, exist_ok=True)
    st = {Path(p).stem.split("_", 1)[1]: read(p)[0] for p in glob(str(sdir / "stack_*.fits"))
          if Path(p).stem.split("_", 1)[1].isalnum()}   # 예전 실행이 남긴 'stack_-' 같은 필터 없는 채널은 무시
    cn = {Path(p).stem.split("_", 1)[1]: read(p)[0] for p in glob(str(sdir / "count_*.fits"))}
    rep = sdir / "align_report.csv"
    if rep.exists() and opts.get("cropMode") != "union":   # 이번 스택에 들어간 필터만(예전 실행이 남긴 stack_* 는 쓰지 않음)
        okf = set(pd.read_csv(rep).query("status == 'ok'")["filter"].astype(str))
        stale = sorted(set(st) - okf)
        if stale:
            log(f"finish(pi): 이번 스택에 없는 예전 채널 무시 {stale}")
        st = {f: v for f, v in st.items() if f in okf}
    for f in ("U", "I"):   # 측광 채널은 컬러 합성에 쓰지 않는다
        st.pop(f, None)
    if "G" not in st and "V" in st:   # G 가 없으면 V(측광 녹색)를 G 로(2026-10-04 NGC869)
        st["G"] = st.pop("V")
        cn["G"] = cn["V"]
        log("finish(pi): G 필터가 없어 V 를 G 로 사용")
    st.pop("V", None)
    valid = np.all([cn[f] >= 0.7 * cn[f].max() for f in st], axis=0)
    if opts.get("cropMode") == "union":   # 모자이크: 패널 전체를 감싸는 사각형, 빈 곳은 배경값으로 채움
        anyv = np.any([cn[f] > 0 for f in st], axis=0)
        ys, xs = np.where(anyv)
        y0, y1, x0, x1 = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1
        st = {f: np.where(np.isfinite(v) & (cn[f] > 0), v, np.nanmedian(v[cn[f] > 0])) for f, v in st.items()}
    else:
        y0, y1, x0, x1 = inner_rect(valid)
    my, mx = int((y1 - y0) * opts.get("cropMargin", 0)), int((x1 - x0) * opts.get("cropMargin", 0))
    y0, y1, x0, x1 = y0 + my, y1 - my, x0 + mx, x1 - mx   # 가장자리 플랫 잔차 테두리 제거
    crop = {f: v[y0:y1, x0:x1] for f, v in st.items()}
    if opts.get("hdrCore"):
        crop = hdr_fill(crop, opts["hdrCore"], log)
    chans = {}
    for f, c in crop.items():
        if opts.get("preBgBox", 0) > 0:                    # PixInsight 전에 세그먼트 가림 배경 제거
            c = remove_gradient(c, box=int(opts["preBgBox"]))
        c = c - np.nanpercentile(c, 0.5)               # PixInsight 는 0~1 범위를 기대 → 양수·정규화
        c = np.clip(np.nan_to_num(c / np.nanpercentile(c, 99.999)), 0, 1)
        path = fdir / f"linear_{f}.fits"
        write(path, c)
        chans[{"HA": "H"}.get(f, f)] = str(path)
    name = work.name + "_pi" + (f"_{opts['tag']}" if opts.get("tag") else "")
    job = dict(channels=chans, palette=palette, outBase=str(fdir / name),
               logFile=str(fdir / "pixinsight_log.txt"), opts=opts)
    wrapper = fdir / "_pi_job.js"
    wrapper.write_text("var JOB = " + json.dumps(job, ensure_ascii=False) + ";\n"
                       f'#include "{HERE / "06_02_pixinsight_finish.js"}"\n', encoding="utf-8")
    env = dict(__import__("os").environ)
    env.setdefault("DISPLAY", ":1")
    log(f"finish(pi): 자르기 y{y0}:{y1} x{x0}:{x1}, 채널 {sorted(chans)}, 옵션 {opts}")
    r = run_pixinsight(wrapper, env, fdir / "pixinsight_log.txt", log)
    # 최종 TIFF: PixInsight 는 영상 형식(32비트 부동소수)대로 저장한다 → 채널당 16비트 정수(48비트 RGB)로 바꿔 둔다.
    # 32비트 원본은 XISF 에 그대로 남는다(2026-10-04).
    tif = fdir / f"{name}.tif"
    if tif.exists():
        to_tiff16(tif)
        log(f"finish(pi): {tif.name} → 채널당 16비트 정수(48비트 RGB, deflate 무손실)")
    pl = fdir / "pixinsight_log.txt"
    for line in (pl.read_text(encoding="utf-8", errors="replace").splitlines() if pl.exists() else ["(PixInsight 로그 없음)"]):
        log("   PI| " + line)
    if not (fdir / f"{name}.jpg").exists():
        log("finish(pi): 결과 없음 — PixInsight 출력 끝부분:\n" + r.stdout[-2000:] + r.stderr[-2000:])


# ----------------------------------------------------------------------------- 로컬 작업 폴더
# 2026-10-04: 중간 파일(작업당 3~11 GB)을 NAS 에 직접 읽고 쓰다가 NAS 가 끊기자 남은 작업이 전부 실패했다(IC434 이후).
# → 기본으로 로컬(~/astro_work)에서 처리하고 끝나면 NAS 로 올린다([[_local_work]]). --no-local 이면 예전처럼 NAS 에서 직접.
#   이번 실행의 첫 단계에 필요한 입력 폴더만 받는다.
STEP_INPUTS = {"collect": [], "masters": ["01_lights"], "calibrate": ["01_lights", "02_masters"],
               "qc": ["03_calibrated"], "align": ["03_calibrated", "04_qc"], "stack": ["03_calibrated", "04_qc"],
               "finish": ["05_stack"]}


def run_steps(args, steps, work, base, log):
    t0 = time.time()
    if "collect" in steps:
        step_collect(args.source, work, base, log)
    if "masters" in steps:
        step_masters(work, base, log, flat_max_days=args.flat_max_days, exclude_flat=args.exclude_flat, flat_borrow=args.flat_borrow, self_flat=args.self_flat)
    if "calibrate" in steps:
        step_calibrate(work, log, no_calibration=args.no_calibration)
    if "qc" in steps:
        step_qc(work, log, exclude=args.exclude)
    if "align" in steps or "stack" in steps:
        step_align_stack(work, log, target_scale=args.pixscale)
    if "finish" in steps:
        if args.finisher == "pi":
            step_finish_pi(work, log, args.palette, dict(bxt=not args.no_bxt, nxt=args.nxt,
                                                         stretchTarget=args.stretch_target, saturation=args.saturation,
                                                         finalBackground=args.final_background,
                                                         shadowSigma=args.shadow_sigma, preBgBox=args.pre_bg_box,
                                                         cropMargin=args.crop_margin, tag=args.tag,
                                                         haToR=args.ha_to_r, haToL=0.3, haAsL=args.ha_as_l, haBoost=args.ha_boost, haToB=args.ha_to_b,
                                                         starlessBoost=args.starless_boost, oToB=args.o_to_b,
                                                         oToG=args.o_to_g, narrowLum=args.narrow_lum,
                                                         linearFit=args.linear_fit, hdrmt=args.hdrmt, lhe=args.lhe,
                                                         hooG=args.hoo_g, nebula=args.nebula, nebMtf=args.neb_mtf,
                                                         nebRamp=args.neb_ramp, nebLhe=args.neb_lhe, nebStars=args.neb_stars, nebSat=args.neb_sat, hdrCore=args.hdr_core, cropCoverage=args.crop_coverage, hdrBlend=args.hdr_blend, hdrLo=args.hdr_lo, hdrHi=args.hdr_hi,
                                                         nxtDetail=args.nxt_detail))
        else:
            step_finish(work, log, args.palette, bg_box=args.bg_box)
    log(f"=== 끝 ({(time.time() - t0) / 60:.1f}분)")


def main(argv=None):
    ap = argparse.ArgumentParser(description="딥스카이 처리: 보정→QC→정렬→스택→후보정")
    ap.add_argument("--name", required=True, help="작업 이름(폴더명), 예: M13_LRGB_20190529")
    ap.add_argument("--source", action="append", default=[], help="A3 관측 폴더(BASEDIR 기준 상대경로 가능), 여러 번 가능")
    ap.add_argument("--palette", default="LRGB", choices=["LRGB", "RGB", "HaLRGB", "HOO", "SHO", "MONO"])
    ap.add_argument("--steps", default=",".join(ALL_STEPS))
    ap.add_argument("--finisher", default="pi", choices=["pi", "python"], help="후보정: PixInsight(기본) 또는 파이썬")
    ap.add_argument("--no-calibration", action="store_true", help="bias/dark/flat 보정 없이 정렬·스택만")
    ap.add_argument("--nxt", type=float, default=0.8, help="NoiseXTerminator 강도(0이면 끔)")
    ap.add_argument("--no-bxt", action="store_true", help="BlurXTerminator 끔")
    ap.add_argument("--stretch-target", type=float, default=0.20, help="스트레치 배경 목표(그 뒤 --final-background 로 다시 어둡게)")
    ap.add_argument("--final-background", type=float, default=0.06, help="마지막 배경 밝기(0~1, 0이면 끔). 채널별로 맞춰 색 기운도 없앰")
    ap.add_argument("--saturation", type=float, default=0.6, help="스트레치(MAS) 때 채도 강도(0~1). 원색으로 뜨면 낮춤")
    ap.add_argument("--shadow-sigma", type=float, default=2.5, help="검은 점 = 배경 중앙값 − k×잡음")
    ap.add_argument("--pre-bg-box", type=int, default=0, help="PixInsight 전 파이썬 배경 제거 격자(px), 0이면 끔")
    ap.add_argument("--crop-margin", type=float, default=0.03, help="가장자리 자르기 비율")
    ap.add_argument("--tag", default="", help="결과 파일 이름 꼬리표(비교용)")
    ap.add_argument("--exclude", action="append", default=[], help="QC 에서 뺄 프레임: '필터:관측일'(예 H:2019-10-08) 또는 파일 이름 정규식. 여러 번 가능")
    ap.add_argument("--flat-max-days", type=int, default=180, help="플랫이 라이트 날짜에서 이 일수 안이어야 씀(기본 180, 0=무제한)")
    ap.add_argument("--self-flat", default="", help="밤하늘 셀프 플랫: 같은 밤·같은 장비의 다른 대상 LIGHT(A3, 읽기만)로 플랫을 만듦. 'B,G,L,R' 또는 'all'(대상 3개 이상일 때만)")
    ap.add_argument("--flat-borrow", default="", help="이 밤에 X 플랫이 없으면 같은 밤 Y 플랫을 씀. 예 'G:L,L:B'(왼쪽부터 시도)")
    ap.add_argument("--exclude-flat", action="append", default=[],
                    help="마스터 플랫에서 뺄 플랫 촬영일: '관측일'(예 2020-01-03) 또는 '필터:관측일'. 여러 번 가능. "
                         "남은 날 중 LIGHT 와 가장 가까운 날을 쓴다(그림자 진 플랫 등)")
    ap.add_argument("--ha-to-r", type=float, default=0.6, help="HaLRGB: R 에 섞을 Hα 비율")
    ap.add_argument("--ha-as-l", action="store_true", help="HaLRGB: L 대신 Hα 를 밝기로")
    ap.add_argument("--ha-boost", type=float, default=0, help="HaLRGB: 색 보정 뒤 Hα 를 R 의 성운 신호 수준에 맞춰 이 배수만큼 더함(L 에는 절반). 0=예전 방식(--ha-to-r)")
    ap.add_argument("--ha-to-b", type=float, default=0, help="HaLRGB(--ha-boost 와 함께): R 에 더한 Hα 의 이 비율을 B 에도(Hβ 흉내, 0.3 안팎이면 진홍·자홍). 0=끔")
    ap.add_argument("--starless-boost", type=float, default=0, help="성운만 밝게: 별 분리(SXT→StarNet2→StarMask) 후 배경 위 밝기를 mtf(m) 로(0.2~0.4, 작을수록 밝게, 0=끔)")
    ap.add_argument("--nebula", action="store_true",
                    help="성운 모드(06_02 nebulaEnhance, --starless-boost 대신): 별 분리 뒤 max(R,G,B) 기준 한 이득을 R·G·B 에 곱함(색조 유지)")
    ap.add_argument("--neb-mtf", type=float, default=0.35, help="성운 모드 곡선 mtf(작을수록 밝게)")
    ap.add_argument("--neb-ramp", type=float, default=6, help="성운 모드: 배경 중앙값에서 이 σ 배까지 곡선을 서서히 건다")
    ap.add_argument("--neb-lhe", type=float, default=0.3, help="성운 모드: 큰 반경 LocalHistogramEqualization 강도(0=끔)")
    ap.add_argument("--frame-plane", action="store_true", help="쌓기 전에 프레임마다 배경 평면(기울기)을 빼 밤마다 다른 기울기가 경계·색 얼룩을 만들지 않게(천체 칸은 제외하고 맞춤)")
    ap.add_argument("--crop-coverage", type=float, default=0.7, help="후보정 자르기: 채널마다 이 비율 이상의 프레임이 덮은 곳만 남김(0.7). 여러 밤 시야가 어긋나 테두리가 보이면 0.9~0.95")
    ap.add_argument("--hdr-core", default="", help="HDR 중심부: 포화된 채널을 같은 밤의 짧은·좁은 채널로 채움. 예 'H:R,L:RGB'(M42). 빈 값=끔")
    ap.add_argument("--hdr-blend", type=float, default=0, help="HDR 중심부 합성: 선형 사본을 asinh(β) 로 약하게 늘여 밝은 곳만 섞음. β(20~200, 클수록 밝게), 0=끔")
    ap.add_argument("--hdr-lo", type=float, default=0.7, help="HDR 합성 마스크 시작 밝기(최종 영상 0~1)")
    ap.add_argument("--hdr-hi", type=float, default=0.95, help="HDR 합성 마스크 완전 대체 밝기")
    ap.add_argument("--neb-sat", type=float, default=1.0, help="성운 모드: 성운 부분 채도 배율(배경→성운 smoothstep, 1=끔, 1.2~1.5)")
    ap.add_argument("--neb-stars", type=float, default=0.85, help="성운 모드: 별을 이 배율로 되돌림(screen)")
    ap.add_argument("--nxt-detail", type=float, default=0, help="NoiseXTerminator detail(0=기본 0.15, 성운 모드는 0.25 권장)")
    ap.add_argument("--bg-box", type=int, default=128, help="배경 모델 격자(px). 작을수록 얼룩 제거↑·넓은 성운 손실 위험↑")
    ap.add_argument("--pixscale", type=float, default=None, help="공통 픽셀 스케일(″/px). 기본: 입력 중 가장 거친 값")
    ap.add_argument("--o-to-b", type=float, default=0, help="HaLRGB: B 에 더할 [O III] 비율(0=끔)")
    ap.add_argument("--o-to-g", type=float, default=0, help="HaLRGB: G 에 더할 [O III] 비율(0=끔)")
    ap.add_argument("--narrow-lum", default="", choices=["", "H", "HO", "HOs"],
                    help="HOO/SHO: 밝기를 따로 스트레치해 입힘(H=Hα, HO=max(Hα,[O III]), HOs=Hα 를 [O III] 수준으로 키운 max — 색은 그대로)")
    ap.add_argument("--linear-fit", action="store_true", help="HOO/SHO: [O III]·[S II] 를 Hα 수준에 LinearFit")
    ap.add_argument("--hoo-g", type=float, default=0.3, help="HOO: G = k·Hα + (1−k)·[O III] 의 k (0 = 순수 HOO, Hα 가 붉게)")
    ap.add_argument("--hdrmt", type=int, default=0, help="HDRMultiscaleTransform 층 수(0=끔, 밝은 내부 구조)")
    ap.add_argument("--lhe", type=float, default=0, help="LocalHistogramEqualization 강도(0=끔, 국소 대비)")
    ap.add_argument("--basedir", default=None)
    ap.add_argument("--local", action=argparse.BooleanOptionalAction, default=True,
                    help="(기본) 로컬 작업 폴더에서 처리하고 끝나면 NAS 로 올림(필요한 입력만 받아 옴, 크기 대조 후 로컬 삭제). "
                         "--no-local 이면 NAS 에서 직접 처리")
    ap.add_argument("--local-root", default=str(LW.LOCAL_ROOT), help="로컬 작업 위치(<여기>/C7-AstroPhoto/<이름>)")
    ap.add_argument("--keep-local", action="store_true", help="올린 뒤 로컬 사본을 지우지 않음")
    args = ap.parse_args(argv)
    global FRAME_PLANE
    FRAME_PLANE = args.frame_plane

    base = get_basedir(args.basedir)
    nas = base / OUT_ROOT_NAME / args.name
    steps = args.steps.split(",")
    need = STEP_INPUTS[next(s for s in ALL_STEPS if s in steps)]
    with LW.workdir(nas, args.name, need, enabled=args.local, keep=args.keep_local, local_root=args.local_root) as work:
        log = Log(work / "process_log.txt")
        log(f"=== {args.name} ({args.palette}) 단계: {steps}")
        log(f"명령({datetime.now():%Y-%m-%d}): python Code/06_01_deepsky_process.py " + __import__("shlex").join(argv if argv is not None else sys.argv[1:]))   # 06_07 처리 기록용(2026-10-07)
        if args.local:
            log(f"local: {work} 에서 처리 (NAS 에서 받음: {need or '없음'})")
        run_steps(args, steps, work, base, log)


if __name__ == "__main__":
    main()
