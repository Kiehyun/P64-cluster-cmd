# =============================================================================
# 08_02_cmd_photometry.py — Step 2: photometry, standardization, members
#                           2단계: 측광·표준화·구성원 표시
#
# English
#   What : aperture and PSF photometry on the linear B and V stacks of each job, saturation flags,
#          short-stack splice for bright stars, standardization to Gaia DR3 synthetic JKC B,V
#          (Montegriffo et al. 2023) with comparison stars in the field, Hunt & Reffert (2023)
#          members, per-job choice of aperture or PSF photometry.
#   Paper: Section II.2 (photometry, standardization), II.3 (members); Table 2 RMS columns.
#   In   : <data root>/C5-CMD/_cmd/<job>/05_stack/ (from 08_01); Gaia DR3 and VizieR queries (internet)
#   Out  : <data root>/C5-CMD/_cmd/<job>/06_phot/cmd_<job>.csv (one row per star; shipped as
#          results/jobs/<job>/06_phot/), std_fit.json; output/cmd/cmd_jobs.csv (job summary)
#   Run  : python code/08_02_cmd_photometry.py --all --basedir <data root>
#          python code/08_02_cmd_photometry.py --summarize-only --basedir <data root>
#   Public version: only paths and this header changed; calculations are unchanged.
#
# 한국어
#   하는 일: 작업마다 B·V 선형 스택에서 조리개·PSF 측광, 포화 표시, 밝은 별은 짧은 노출 스택 값으로
#          잇기, 시야 안 Gaia DR3 합성 측광(JKC B·V) 비교성으로 표준화, HR23 구성원 표시, 작업별
#          조리개/PSF 선택.
#   논문  : Ⅱ장 2절(측광·표준화)·3절(구성원), 표 2 의 RMS 열.
#   출력  : 작업별 측광표 cmd_<작업>.csv(저장소 results/jobs/), output/cmd/cmd_jobs.csv
#   공개판에서 바꾼 것: 경로와 이 머리 주석뿐.
# =============================================================================
"""
08_02_cmd_photometry.py — 성단 CMD 측광·표준화 (2026-10-12)

입력: [[08_01_cmd_reduce]] 가 만든 C5-CMD/_cmd/<작업>/05_stack/stack_B.fits·stack_V.fits (같은 격자, 선형, 배경 뺌)
출력: C5-CMD/_cmd/<작업>/06_phot/cmd_<작업>.csv (별마다 한 줄), std_fit.json(표준화 계수), 카탈로그 캐시
      output/cmd/cmd_jobs.csv (작업 요약 — 모든 작업의 std_fit.json 에서 다시 만든다)

순서
 1 유효 영역: B·V 둘 다 장수 ≥ 최대의 50%.
 2 배경: sep 메시(64 px) 배경을 빼고, 별마다 조리개 바깥 고리(2.5–4 FWHM)에서 다른 천체(분할 지도)를 가린
   3σ 클리핑 중앙값을 국소 배경으로 다시 뺀다(성단 안쪽처럼 별이 빽빽한 곳의 과대 차감 방지).
 3 검출: V 스택에서 3σ, 최소 5 px. B 는 같은 위치에서 잰다(두 스택은 같은 격자).
 4 조리개: 반지름 = AP_FWHM(기본 1.0) × max(FWHM_B, FWHM_V) (FWHM 은 밝고 고립된 별의 중앙값). 도심 하늘은 배경 잡음이
   지배적이라(2026-10-12 NGC1496: 1.5 FWHM 에서 G=14 별 S/N 7) 작은 조리개가 S/N 이 높다. 조리개 보정(상수)은 ZP 에 흡수된다.
   오차 = 배경 잡음 + 별 광자(실효 이득) + 국소 배경 추정 오차.
   실효 이득 g_eff = g·(Σw)²/Σ(w²·s) — 프레임 i 가 밝기 배율 s_i·가중 w_i 로 평균됐을 때의 포아송 분산에서 유도.
 5 표시(flag)
   sat     : 포화·비선형 의심. 스택 봉우리 P(배경 위)를 프레임마다 원본 ADU 로 되돌려
             P_i = P·(FWHM_스택/FWHM_i)²/s_i + 배경_i + bias_밤 이 어느 한 프레임에서라도
             lin_frac(기본 0.75) × 포화 수준(08_01 levels: 원본 평탄부 중앙값, 없으면 ADC 최대)을 넘으면.
             또는 봉우리/총광량 비가 같은 밝기대 별 중앙값의 0.6배 미만(꼭대기가 잘린 별)이고 밝은 쪽 10% 안이면.
   edge    : 조리개·배경 고리가 유효 영역 밖에 걸림.
   crowd   : 이웃 검출의 빛이 조리개에 들어오는 몫(가우스 PSF 가정)이 자기 광량의 2% 초과(contam 열).
   sepflag : sep 검출 플래그(1=이웃과 겹침, 2=분리됨 …) — 기록만.
   (포화는 낱장 원본 판정 sat_frames 가 주이고, 스택 봉우리 예측 sat_pred·꼭대기 잘림 flat_top 은 보조.
    sat_frames 는 핫픽셀 덩어리를 거르려고, 배경 위 별 봉우리 예측이 (문턱 − 배경)의 30% 이상인 별에만 적용.)
   var_cand: 낱장 프레임 5장 비교에서 잔차 산포 > max(0.05, 3×프레임 오차, 3×같은 등급대 산포 중앙값) — 변광 후보, 등시선 맞춤에서 뺀다.
 ★ 측광은 선형 스택에서만(PixInsight 결과 아님). 낱장 비교(framecheck.csv, std_fit.json 의 framecheck)로 스택 등급을 검증.
 6 Gaia DR3(I/355/gaiadr3)와 교차: 처음 WCS 로 짝지은 뒤 fit_wcs_from_points(SIP 2차)로 WCS 를 다시 맞추고
   max(1.5″, 0.6 FWHM) 안에서 다시 짝짓는다.
 7 표준화: Gaia DR3 합성 측광(I/360/syntphot, Johnson-Kron-Cousins B·V; Montegriffo+2023)을 비교성으로
     V − v       = ZP_V + k_V·(B−V)            [+ a·x + b·y]
     (B−V)       = ZP_c + k_c·(b−v)            [+ a·x + b·y]
   비교성: 합성 측광 유효 범위 플래그(BFlag·VFlag = 1), 합성 오차 < 0.03 mag, RUWE < 1.4, 우리 flag 없음,
           S/N > 20(COMP_SNR), Gaia 이웃(검출 안 된 별 포함)의 조리개 오염 2% 이하(gaia_contam). 가중 최소제곱 + 3σ(로버스트) 반복 제외.
   공간 항은 없음 / 1차(x, y; 비교성 ≥ 30) / 2차(x, y, x², y², xy; ≥ 50) 중 BIC 가 10 이상 줄 때만 한 단계씩 올린다
   (플랫·PSF 차이로 생기는 방사형 무늬, 2026-10-12 M13 에서 (b−v) 잔차가 가장자리에서 0.3 mag). 계수·오차·잔차 RMS·N 을 std_fit.json 에.
 8 멤버: Hunt & Reffert 2023(J/A+A/673/A114/members, Gaia DR3 source_id 로 결합, Prob 기록, Prob ≥ 0.5 = 멤버).
   목록에 없는 성단(NGC2165·NGC2395·NGC2664)은 Gaia 고유운동 군집을 직접 찾는다: 중심 5′ 안과 바깥의
   고유운동 분포 차이(0.5 mas/yr 칸)에서 초과가 5σ·10개 이상일 때만 멤버로 표시(member_src 에 기록). 아니면 멤버 없음.

사용 예
  python Code/08_02_cmd_photometry.py --all
  python Code/08_02_cmd_photometry.py --job NGC2682__GSON300_STF-8300M-SN1709_1bin
"""
import argparse
import time
import importlib.util
import json
import sys
import traceback
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from config import get_basedir  # noqa: E402
import paths  # noqa: E402  (repository folders / 저장소 폴더)

C5 = "C5-CMD"
JOBS_SUB = "_cmd"
LIN_FRAC = 0.75
AP_FWHM = 1.0
COMP_SNR = 20   # 비교성 S/N 하한(B·V). 30 이면 도심 하늘의 얕은 영상(Coma: V≈15 에서 S/N 30)에서 비교성이 몇 개 안 남음
# 대상 이름 → Hunt & Reffert 2023 이름(2026-10-12 VizieR 에서 확인; M39 는 Theia_517 의 별칭 NGC_7092)
HR23_NAME = {"ComaStarCluster": "Melotte_111", "M13": "NGC_6205", "M3": "NGC_5272", "M36": "NGC_1960",
             "M39": "Theia_517", "M67": "NGC_2682"}


def hr23_name(obj):
    if obj in HR23_NAME:
        return HR23_NAME[obj]
    if obj.startswith("NGC"):
        return "NGC_" + obj[3:]
    return obj


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def log_to(path):
    def log(*msg):
        line = f"[{datetime.now():%H:%M:%S}] " + " ".join(str(m) for m in msg)
        print(line, flush=True)
        with open(path, "a", encoding="utf-8") as f:
            f.write(line + "\n")
    return log


# ----------------------------------------------------------------------------- 카탈로그(캐시)
def vizier_cone(cat, center, radius_deg, columns, cache, log, filters=None):
    if cache.exists():
        return pd.read_csv(cache)
    from astroquery.vizier import Vizier
    import astropy.units as u
    v = Vizier(columns=columns, row_limit=-1, column_filters=filters or {})
    v.TIMEOUT = 900
    for k in range(3):
        try:
            r = v.query_region(center, radius=radius_deg * u.deg, catalog=cat)
            break
        except Exception as e:
            log(f"   VizieR {cat} 재시도 {k + 1}: {e}")
            if k == 2:
                raise
    df = r[0].to_pandas() if len(r) else pd.DataFrame(columns=columns)
    df.to_csv(cache, index=False)
    log(f"   VizieR {cat}: {len(df)}행 (반경 {radius_deg * 60:.1f}′)")
    return df


def hr23_members(obj, cache, log):
    if cache.exists():
        return pd.read_csv(cache)
    from astroquery.vizier import Vizier
    v = Vizier(columns=["Name", "GaiaDR3", "Prob"], row_limit=-1)
    v.TIMEOUT = 600
    r = v.query_constraints(catalog="J/A+A/673/A114/members", Name=hr23_name(obj))
    df = r[0].to_pandas() if len(r) else pd.DataFrame(columns=["Name", "GaiaDR3", "Prob"])
    df.to_csv(cache, index=False)
    log(f"   HR23 멤버 {hr23_name(obj)}: {len(df)}개")
    return df


# ----------------------------------------------------------------------------- 측광
def fwhm_of(sub, rms, objs, ok):
    import sep
    o = objs[ok]
    if len(o) < 5:
        return np.nan
    o = o[np.argsort(o["flux"])[::-1]]
    o = o[int(len(o) * 0.02):][:300]   # 가장 밝은 2%(포화 위험)는 빼고 그다음 300개
    r, _ = sep.flux_radius(sub, o["x"], o["y"], 6.0 * o["a"], 0.5, subpix=5)
    return float(np.nanmedian(2 * r))


def local_bkg(sub, seg, x, y, r_in, r_out):
    """고리(r_in–r_out)에서 다른 천체 화소를 뺀 3σ 클리핑 중앙값·표준편차·화소 수."""
    ny, nx = sub.shape
    R = int(np.ceil(r_out)) + 1
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    out = np.full((len(x), 3), np.nan)
    for i, (xc, yc) in enumerate(zip(x, y)):
        xi, yi = int(round(xc)), int(round(yc))
        y0, y1, x0, x1 = yi - R, yi + R + 1, xi - R, xi + R + 1
        if y0 < 0 or x0 < 0 or y1 > ny or x1 > nx:
            continue
        d2 = (xx + xi - xc) ** 2 + (yy + yi - yc) ** 2
        m = (d2 >= r_in ** 2) & (d2 <= r_out ** 2) & (seg[y0:y1, x0:x1] == 0)
        v = sub[y0:y1, x0:x1][m]
        v = v[np.isfinite(v)]
        if len(v) < 10:
            continue
        for _ in range(3):
            med, sd = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v)))
            v2 = v[np.abs(v - med) < 3 * max(sd, 1e-6)]
            if len(v2) == len(v) or len(v2) < 10:
                break
            v = v2
        out[i] = (np.median(v), np.std(v), len(v))
    return out


CONTAM_MAX = 0.02


def contamination(xy, flux, r_ap, sig):
    """각 별 조리개(반지름 r_ap)에 이웃 별 빛이 들어오는 비율 Σ_j F_j·P(d_ij) / F_i.
    P(d) = 중심에서 d 떨어진 가우스 PSF(σ)의 빛 중 반지름 r_ap 원 안 몫 = 비중심 카이제곱(자유도 2) 누적분포."""
    from scipy.spatial import cKDTree
    from scipy.stats import ncx2
    tree = cKDTree(xy)
    pairs = tree.query_pairs(r_ap + 4 * sig, output_type="ndarray")
    out = np.zeros(len(xy))
    if len(pairs) == 0:
        return out
    i, j = pairs[:, 0], pairs[:, 1]
    d = np.hypot(*(xy[i] - xy[j]).T)
    p = ncx2.cdf((r_ap / sig) ** 2, 2, (d / sig) ** 2)
    np.add.at(out, i, flux[j] * p)
    np.add.at(out, j, flux[i] * p)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(flux > 0, out / flux, np.inf)


def g_eff_of(rep, gain):
    w = 1.0 / np.maximum(rep["noise"].values, 1e-6) ** 2
    s = rep["scale"].values
    return float(gain * w.sum() ** 2 / (w ** 2 * s).sum())


def fit_std(y, X, w, names, k=3.0, iters=10):
    """가중 최소제곱 + 로버스트 3σ 반복 제외. (계수, 오차, 사용 마스크, 잔차 RMS, BIC)."""
    use = np.isfinite(y) & np.all(np.isfinite(X), axis=1) & np.isfinite(w)
    for _ in range(iters):
        Xw = X[use] * np.sqrt(w[use])[:, None]
        yw = y[use] * np.sqrt(w[use])
        beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = y - X @ beta
        sd = 1.4826 * np.median(np.abs(res[use] - np.median(res[use])))
        new = np.isfinite(y) & np.all(np.isfinite(X), axis=1) & (np.abs(res) < k * max(sd, 0.005))
        if (new == use).all():
            break
        use = new
    n, p = int(use.sum()), X.shape[1]
    r = res[use]
    chi2 = float((r ** 2 * w[use]).sum())
    cov = np.linalg.pinv((X[use] * w[use][:, None]).T @ X[use]) * (chi2 / max(n - p, 1))
    rms = float(np.sqrt(np.mean(r ** 2)))
    bic = n * np.log(max(np.mean(r ** 2), 1e-12)) + p * np.log(max(n, 1))
    return dict(coef=dict(zip(names, beta.tolist())), err=dict(zip(names, np.sqrt(np.diag(cov)).tolist())),
                n=n, rms=rms, bic=float(bic)), use, res


def frame_check(tab, sdir, pdir, w0, log):
    """스택 기기 등급과 낱장 프레임 기기 등급 비교. 프레임마다 영점(밝고 깨끗한 별의 중앙값 차)을 빼면 남는 것이
    스택 등급의 일관성이다(같은 필터·장비라 색항이 같아 영점만 다르다 → 표준화와 같은 결과).
    별마다: 프레임 수, 잔차 로버스트 산포(scat_fr), 프레임 오차 중앙값(emed_fr), 변광 후보(var_cand).
    요약: 필터별·등급 구간별 잔차 중앙값(오프셋)과 산포."""
    from scipy.spatial import cKDTree
    p = sdir / "framephot.csv"
    for low in ("b", "v"):
        tab[f"nfr_{low}"], tab[f"scat_fr_{low}"], tab[f"emed_fr_{low}"] = 0, np.nan, np.nan
    tab["var_cand"] = False
    if not p.exists():
        log("   framephot.csv 없음 → 낱장 비교 건너뜀")
        return tab, "framephot 없음"
    fp = pd.read_csv(p)
    if fp.empty:
        return tab, "framephot 비어 있음"
    from astropy.coordinates import SkyCoord
    fx, fy = w0.world_to_pixel(SkyCoord(fp["ra"].values, fp["dec"].values, unit="deg"))
    d, j = cKDTree(np.c_[tab["x"], tab["y"]]).query(np.c_[fx, fy])
    fp["tab_i"] = np.where(d < 2.0, j, -1)
    fp = fp[fp["tab_i"] >= 0].copy()
    summ = {}
    out = []
    for f in ("B", "V"):
        low = f.lower()
        g = fp[fp["filter"] == f].copy()
        if g.empty:
            continue
        g["m_stack"] = tab[f"{low}_inst"].values[g["tab_i"]]
        g["V_std"] = tab["V"].values[g["tab_i"]]
        g["d"] = g["mag"] - g["m_stack"]
        clean = tab["good"].values[g["tab_i"]] & (tab[f"snr_{low}"].values[g["tab_i"]] > 50) & np.isfinite(g["d"])
        zp = g[clean].groupby("frame")["d"].median()
        g["resid"] = g["d"] - g["frame"].map(zp)
        out.append(g)
        def rsd(v):
            v = v[np.isfinite(v)]
            return 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) >= 3 else np.nan
        st = g.groupby("tab_i").agg(n=("resid", lambda v: int(np.isfinite(v).sum())), scat=("resid", rsd),
                                    emed=("emag", "median"))
        tab.loc[st.index, f"nfr_{low}"] = st["n"].values
        tab.loc[st.index, f"scat_fr_{low}"] = st["scat"].values
        tab.loc[st.index, f"emed_fr_{low}"] = st["emed"].values
        gg = g[clean.values if hasattr(clean, "values") else clean]
        bins = [-np.inf, 11, 12, 13, 14, 15, 16, 17, np.inf]
        lab = pd.cut(gg["V_std"], bins)
        summ[f] = [dict(V_bin=str(k), n=int(len(v)), offset=float(np.nanmedian(v["resid"])) if len(v) else None,
                        scatter=float(1.4826 * np.nanmedian(np.abs(v["resid"] - np.nanmedian(v["resid"])))) if len(v) else None)
                   for k, v in gg.groupby(lab, observed=True)]
        summ[f + "_frames"] = int(g["frame"].nunique())
        summ[f + "_overall_scatter"] = float(1.4826 * np.nanmedian(np.abs(gg["resid"] - np.nanmedian(gg["resid"])))) if len(gg) else None
        log(f"   낱장 비교 {f}: 프레임 {g['frame'].nunique()}장, 깨끗한 별 {gg['tab_i'].nunique()}개, "
            f"잔차 산포 {summ[f + '_overall_scatter'] if summ[f + '_overall_scatter'] is not None else float('nan'):.3f} mag; 등급 구간별 오프셋 "
            + ", ".join(f"{r['V_bin']}:{r['offset']:+.3f}(n{r['n']})" for r in summ[f] if r["n"]))
    if out:
        pd.concat(out).to_csv(pdir / "framecheck.csv", index=False)
    var = np.zeros(len(tab), bool)
    for low in ("b", "v"):
        n, sc, em = tab[f"nfr_{low}"].values, tab[f"scat_fr_{low}"].values, tab[f"emed_fr_{low}"].values
        # 같은 기기 등급대(0.5 mag 칸) 별들의 산포 중앙값의 3배도 넘어야 변광 후보(프레임 오차가 과소평가된 장비 —
        # STL-11000M 은 낱장 산포가 0.15–0.24 mag 라 오차 기준만으로는 수백~천여 개가 걸렸다, 2026-10-12)
        m = tab[f"{low}_inst"].values
        typ = np.full(len(tab), np.nan)
        ok = (n >= 3) & np.isfinite(sc) & np.isfinite(m)
        if ok.sum() >= 10:
            bins = np.floor(m / 0.5)
            med = pd.Series(sc[ok]).groupby(bins[ok]).median()
            typ = pd.Series(bins).map(med).values
        var |= ok & (sc > np.maximum(0.05, 3 * np.nan_to_num(em, nan=1.0))) & (sc > 3 * np.nan_to_num(typ, nan=0.0))
    tab["var_cand"] = var
    summ["n_var_cand"] = int(var.sum())
    log(f"   변광 후보(낱장 잔차 산포 > max(0.05, 3×오차, 3×등급대 중앙값)) {int(var.sum())}개")
    return tab, summ



# ----------------------------------------------------------------------------- PSF 측광(2026-10-12 추가)
GLOBULAR = {"M13", "M3"}
CROWD_PSF = 0.15          # 붐빔 문턱: 두 측광의 검증 RMS 가 비슷하면(≤ 0.002) 구상성단·붐비는 시야는 PSF
SHORT_RMS_MAX = 0.10      # 짧은·긴 스택을 붙일 때 겹치는 별 등급 차의 로버스트 산포 상한(넘으면 붙이지 않음)
PSF_FATAL = 2 | 4 | 8 | 64 | 128 | 256 | 512 | 1024 | 2048   # photutils 플래그 중 측정을 못 믿는 것


def sat_mask_image(shape, x, y, satflag, sp_f, fw):
    """포화·비선형 화소 가림 지도(스택 격자). 포화로 표시된 별마다, 낱장 원본에서 찾은 덩어리(satpix)의 가장 큰 크기로
    반지름 r = √(화소수/π) + 1 (최소 1 FWHM) 원을 가린다. 덩어리가 없는(스택 봉우리 예측·꼭대기 잘림만) 별은 1 FWHM."""
    from scipy.spatial import cKDTree
    m = np.zeros(shape, bool)
    idx = np.where(satflag)[0]
    if not len(idx):
        return m
    rad = np.full(len(idx), fw)
    if sp_f is not None and len(sp_f):
        tr = cKDTree(sp_f[["x_stack", "y_stack"]].values)
        for k, i in enumerate(idx):
            nb = tr.query_ball_point([x[i], y[i]], 2 * fw)
            if nb:
                rad[k] = max(fw, np.sqrt(sp_f["npix"].values[nb].max() / np.pi) + 1)
    ny, nx = shape
    for i, r in zip(idx, rad):
        R = int(np.ceil(r))
        y0, y1, x0, x1 = max(int(y[i]) - R, 0), min(int(y[i]) + R + 2, ny), max(int(x[i]) - R, 0), min(int(x[i]) + R + 2, nx)
        yy, xx = np.mgrid[y0:y1, x0:x1]
        m[y0:y1, x0:x1] |= (xx - x[i]) ** 2 + (yy - y[i]) ** 2 <= r * r
    return m


def build_epsf(sub, x, y, use, fw, log, tag, max_stars=200):
    """밝고 고립되고 포화 안 된 별로 경험적 PSF(ePSF, 2배 오버샘플). 별이 15개 미만이면 None."""
    from astropy.nddata import NDData
    from astropy.table import Table
    from photutils.psf import EPSFBuilder, extract_stars
    use = np.asarray(use)
    idx = (use if use.dtype.kind in "iu" else np.where(use)[0])[:max_stars]
    if len(idx) < 10:
        log(f"   ePSF {tag}: 쓸 별 {len(idx)}개(< 10) → PSF 측광 안 함")
        return None, 0
    half = int(np.ceil(3 * fw))
    stars = extract_stars(NDData(np.ascontiguousarray(sub)), Table({"x": x[idx], "y": y[idx]}), size=2 * half + 1)
    try:
        epsf, _ = EPSFBuilder(oversampling=2, maxiters=8, progress_bar=False)(stars)
    except Exception as e:
        log(f"   ePSF {tag}: 만들기 실패({type(e).__name__}: {e})")
        return None, 0
    return epsf, len(idx)


def psf_fit(sub, err, mask, epsf, x, y, flux0, fw, xy_bound=1.0):
    """PSFPhotometry: 이웃은 1.5 FWHM 안이면 한 묶음으로 동시 맞춤, 국소 배경은 2.5–4 FWHM 고리(MMM),
    포화 화소(mask)는 빼고 맞춘다(포화 별은 날개만으로 맞춰지고, 이웃의 빛에서는 모델로 빠진다). 위치는 ±xy_bound px."""
    from astropy.table import Table
    from photutils.background import LocalBackground, MMMBackground
    from photutils.psf import PSFPhotometry, SourceGrouper
    fs = 2 * int(np.ceil(1.5 * fw)) + 1
    phot = PSFPhotometry(epsf, (fs, fs), grouper=SourceGrouper(min_separation=1.5 * fw), aperture_radius=fw,
                         local_bkg_estimator=LocalBackground(2.5 * fw, 4 * fw, MMMBackground()),
                         xy_bounds=(xy_bound, xy_bound), fitter_maxiters=100, group_warning_threshold=10 ** 6)
    init = Table({"x": np.asarray(x, float), "y": np.asarray(y, float),
                  "flux": np.clip(np.nan_to_num(np.asarray(flux0, float), nan=1.0), 1.0, None)})
    res = phot(np.ascontiguousarray(sub), mask=mask, error=err, init_params=init)
    return res.to_pandas(), phot


def psf_bad_flags(r, mag):
    """PSF 맞춤 품질 표시: 치명 플래그(위치 밖·음의 광량·수렴 안 됨·화소 부족 등) 또는 qfit·cfit 가
    같은 등급대(0.5 mag) 중앙값에서 5×(로버스트 σ) 넘게 벗어남."""
    bad = (r["flags"].values.astype(int) & PSF_FATAL) > 0
    bins = np.floor(np.nan_to_num(mag, nan=99) / 0.5)
    for col in ("qfit", "cfit"):
        v = r[col].values.astype(float)
        s = pd.Series(v)
        g = s.groupby(bins)
        med = g.transform("median").values
        sd = 1.4826 * (s - med).abs().groupby(bins).transform("median").values
        dev = np.abs(v - med) if col == "cfit" else (v - med)
        bad |= ~np.isfinite(v) | (dev > 5 * np.maximum(sd, 1e-6))
    return bad


def robust(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return dict(n=int(len(v)), median=None, rsd=None)
    med = float(np.median(v))
    return dict(n=int(len(v)), median=med, rsd=float(1.4826 * np.median(np.abs(v - med))))


def binned(mag, d, width=1.0):
    ok = np.isfinite(mag) & np.isfinite(d)
    out = []
    if ok.sum() < 3:
        return out
    b = np.floor(mag[ok] / width) * width
    for k in np.unique(b):
        sel = b == k
        if sel.sum() >= 3:
            r = robust(d[ok][sel])
            out.append(dict(bin=float(k), n=r["n"], median=r["median"], rsd=r["rsd"]))
    return out


def quick_std(vi, bi, evi, ebi, Vs, BVs, eV, eB, use):
    """검증용 단순 표준화(공간 항 없음): 같은 비교성으로 V−v = a + k(B−V), (B−V) = c + k'(b−v) 를 3σ 반복 맞춤 → RMS·N."""
    out = {}
    bv = bi - vi
    for tag, yv, X, w in (("V", Vs - vi, np.c_[np.ones(len(vi)), BVs], 1 / (evi ** 2 + eV ** 2 + 1e-4)),
                          ("BV", BVs, np.c_[np.ones(len(vi)), bv], 1 / (evi ** 2 + ebi ** 2 + eV ** 2 + eB ** 2 + 1e-4))):
        yy = np.where(use, yv, np.nan)
        if np.isfinite(yy).sum() < 8:
            out[tag] = None
            continue
        f, u, _ = fit_std(yy, X, w, ["a", "k"])
        out[tag] = dict(rms=f["rms"], n=f["n"], k=f["coef"]["k"])
    return out


def pm_clump(gaia, center, r_in_deg, log):
    """고유운동 군집(HR23 에 없는 성단용). 초과가 5σ·10개 이상이면 (pm 중심, 시차 중앙값, 반경) 반환."""
    from astropy.coordinates import SkyCoord
    g = gaia[(gaia["Gmag"] < 18) & np.isfinite(gaia["pmRA"]) & np.isfinite(gaia["pmDE"])].copy()
    if len(g) < 50:
        return None, "Gaia 별 부족"
    sep = SkyCoord(g["RA_ICRS"].values, g["DE_ICRS"].values, unit="deg").separation(center).deg
    inn = sep < r_in_deg
    if inn.sum() < 15 or (~inn).sum() < 30:
        return None, f"안쪽 {inn.sum()}·바깥 {(~inn).sum()}개로 부족"
    rmax = sep.max()
    ratio = r_in_deg ** 2 / max(rmax ** 2 - r_in_deg ** 2, 1e-6)   # 넓이 비(시야 사각형 무시한 근사)
    ratio = inn.sum() / max((~inn).sum(), 1) if not np.isfinite(ratio) else ratio
    bins = np.arange(-20, 20.01, 0.5)
    hi, _, _ = np.histogram2d(g.loc[inn, "pmRA"], g.loc[inn, "pmDE"], bins=[bins, bins])
    ho, _, _ = np.histogram2d(g.loc[~inn, "pmRA"], g.loc[~inn, "pmDE"], bins=[bins, bins])
    from scipy.ndimage import uniform_filter
    hi3, ho3 = uniform_filter(hi, 3) * 9, uniform_filter(ho, 3) * 9
    exp = ho3 * ratio
    sig = (hi3 - exp) / np.sqrt(exp + 1)
    i, j = np.unravel_index(np.argmax(sig), sig.shape)
    exc = hi3[i, j] - exp[i, j]
    c = (bins[i] + 0.25, bins[j] + 0.25)
    note = f"고유운동 초과 {exc:.1f}개, {sig[i, j]:.1f}σ @ ({c[0]:+.2f}, {c[1]:+.2f}) mas/yr"
    if sig[i, j] < 5 or exc < 10:
        return None, note + " → 군집 아님(멤버 없음)"
    sel = inn & (np.hypot(g["pmRA"] - c[0], g["pmDE"] - c[1]) < 1.0)
    pm0 = (float(g.loc[sel, "pmRA"].median()), float(g.loc[sel, "pmDE"].median()))
    plx0 = float(g.loc[sel, "Plx"].median())
    return dict(pm=pm0, plx=plx0, r_pm=0.8, note=note), note


def sat_flags(subf, x, y, flux, snr, sepflag, rf, lev, spf, fwf, r_ap, fw, lin_frac):
    """포화·비선형 판정(스택 한 장). 반환 (낱장 원본 덩어리, 스택 봉우리 예측, 꼭대기 잘림, 예측 원본 봉우리).
    - 예측: 스택 봉우리 P 를 프레임마다 원본 ADU 로 되돌린 P·(FWHM_스택/FWHM_i)²/s_i + 배경_i + bias 가 lin_frac×포화 초과.
    - 꼭대기 잘림: 봉우리/광량 비가 같은 밝기대 중앙값의 0.6배 미만이고 밝은 10% 안.
    - 낱장 원본: 08_01 satmap 덩어리가 조리개+FWHM 안이고, 별 몫(배경 위) 예측 봉우리가 (문턱 − 가장 어두운 배경)의 30% 이상
      (핫픽셀 덩어리 거름 — NGC884 RiLA600)."""
    from scipy.spatial import cKDTree
    peak = np.array([np.nanmax(subf[max(int(yy) - 2, 0):int(yy) + 3, max(int(xx) - 2, 0):int(xx) + 3])
                     for xx, yy in zip(x, y)])
    bias = rf["night"].map(lambda n: lev["bias_med"].get(n, 0.0)).fillna(0.0).values
    A = (fwf / rf["fwhm"].values) ** 2 / rf["scale"].values
    Bc = rf["bkg"].values + np.nan_to_num(bias)
    pmax = np.nanmax(np.outer(peak, A) + Bc[None, :], axis=1) if len(rf) else np.full(len(x), np.nan)
    sat = pmax > lin_frac * lev["sat_adu"]
    ratio = peak / np.maximum(flux, 1e-9)
    bright = flux > np.nanpercentile(flux, 90)
    refr = np.nanmedian(ratio[(snr > 50) & ~sat & (sepflag == 0)])
    flat = bright & (ratio < 0.6 * refr)
    satf = np.zeros(len(x), bool)
    if spf is not None and len(spf):
        near = cKDTree(spf[["x_stack", "y_stack"]].values).query(np.c_[x, y])[0] < r_ap + fw
        starpk = np.nanmax(np.outer(peak, A), axis=1) if len(rf) else np.zeros(len(x))
        head = lin_frac * lev["sat_adu"] - (np.nanmin(Bc) if len(rf) else 0.0)
        satf = near & (starpk > 0.3 * max(head, 1.0))
    return satf, sat, flat, pmax


def photometry_job(jobdir, base, log, refresh=False, lin_frac=LIN_FRAC, ap_fwhm=AP_FWHM, phot_mode="auto"):
    import sep
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from astropy.wcs.utils import fit_wcs_from_points, proj_plane_pixel_scales
    from scipy.ndimage import distance_transform_edt
    from scipy.spatial import cKDTree
    import astropy.units as u

    job = json.loads((jobdir / "job.json").read_text(encoding="utf-8"))
    name, obj = job["job"], job["cluster"]
    pdir = jobdir / "06_phot"
    pdir.mkdir(exist_ok=True)
    sdir = jobdir / "05_stack"
    S, C, H = {}, {}, {}
    for f in ("B", "V"):
        with fits.open(sdir / f"stack_{f}.fits") as h:
            S[f] = h[0].data.astype(np.float64)
            H[f] = h[0].header
        C[f] = fits.getdata(sdir / f"count_{f}.fits").astype(np.float32)
    valid = np.isfinite(S["B"]) & np.isfinite(S["V"]) & (C["B"] >= 0.5 * C["B"].max()) & (C["V"] >= 0.5 * C["V"].max())
    lev = json.loads((jobdir / "04_qc" / "raw_levels.json").read_text(encoding="utf-8"))
    qc = pd.read_csv(jobdir / "04_qc" / "qc.csv")
    rep = pd.read_csv(sdir / "align_report.csv")
    rep = rep[rep["status"].isin(["ok", "WCS 재투영(astroalign 실패)"]) & np.isfinite(rep.get("scale", np.nan))]
    qc["key"] = qc["file"].map(lambda p: Path(p).name)
    rep["key"] = rep["file"].map(lambda p: Path(p).name)
    fr = rep.merge(qc[["key", "fwhm", "bkg", "night", "exptime"]], on="key", how="left")
    sep.set_extract_pixstack(5_000_000)
    sep.set_sub_object_limit(4096)
    sp = pd.read_csv(sdir / "satpix.csv") if (sdir / "satpix.csv").exists() else None
    if sp is None:
        log("   satpix.csv 없음(옛 08_01) → 포화는 스택 봉우리 예측만으로 판정")

    sub, rms, bk = {}, {}, {}
    for f in ("B", "V"):
        d = np.where(valid, S[f], np.nanmedian(S[f][valid]))
        d = np.ascontiguousarray(d)
        b = sep.Background(d, mask=~valid, bw=64, bh=64, fw=3, fh=3)
        sub[f] = d - b.back()
        rms[f] = b.rms()
        bk[f] = b
    objs, seg = sep.extract(sub["V"], 3.0, err=rms["V"], mask=~valid, minarea=5, deblend_cont=0.002,
                            segmentation_map=True)
    log(f"{name}: V 검출 {len(objs)}개, 유효 영역 {valid.mean() * 100:.0f}%")
    ok = (objs["flag"] == 0) & (objs["peak"] > 20 * bk["V"].globalrms)
    fwhm = {}
    for f in ("B", "V"):
        fwhm[f] = fwhm_of(sub[f], rms[f], objs, ok)
    fw = float(np.nanmax([fwhm["B"], fwhm["V"]]))
    r_ap, r_in, r_out = max(ap_fwhm * fw, 2.0), max(2.5 * fw, 4.0), max(4.0 * fw, 7.0)
    log(f"   FWHM B {fwhm['B']:.2f} V {fwhm['V']:.2f} px → 조리개 {r_ap:.2f}, 고리 {r_in:.1f}–{r_out:.1f} px")
    x, y = objs["x"], objs["y"]
    tab = pd.DataFrame(dict(id=np.arange(len(objs)) + 1, x=x, y=y, sepflag=objs["flag"]))
    gain = lev.get("gain")
    if not gain or not np.isfinite(gain):
        gain = 1.0
        log("   이득 모름 → 1.0 e-/ADU 로 둠(오차 과소·과대 가능)")
    for f in ("B", "V"):
        rf = fr[fr["filter"] == f]
        ge = g_eff_of(rf, gain) if len(rf) else gain
        flux, ferr, _ = sep.sum_circle(sub[f], x, y, r_ap, err=rms[f], gain=ge, subpix=5)
        lb = local_bkg(sub[f], seg, x, y, r_in, r_out)
        area = np.pi * r_ap ** 2
        flux = flux - lb[:, 0] * area
        ferr = np.sqrt(ferr ** 2 + (area * lb[:, 1]) ** 2 / np.maximum(lb[:, 2], 1))
        low = f.lower()
        tab[f"flux_{low}"], tab[f"eflux_{low}"] = flux, ferr
        with np.errstate(invalid="ignore", divide="ignore"):
            tab[f"{low}_inst"] = -2.5 * np.log10(flux)
            tab[f"e_{low}_inst"] = 1.0857 * ferr / flux
            tab[f"snr_{low}"] = flux / ferr
        satf, sat, flat, pmax = sat_flags(sub[f], x, y, flux, tab[f"snr_{low}"].values, objs["flag"], rf, lev,
                                          sp[sp["filter"] == f] if sp is not None else None, fwhm[f], r_ap, fw, lin_frac)
        tab[f"peak_raw_pred_{low}"] = pmax
        tab[f"sat_frames_{low}"] = satf
        tab[f"sat_pred_{low}"] = sat
        tab[f"sat_{low}"] = satf | sat | flat
        tab[f"flat_top_{low}"] = flat
        tab[f"geff_{low}"] = ge
        log(f"   {f}: 실효 이득 {ge:.1f} e-/ADU, 포화 표시 {int((satf | sat | flat).sum())} = 낱장 원본 {int(satf.sum())}"
            f" / 스택 봉우리 예측 {int(sat.sum())} / 꼭대기 잘림 {int(flat.sum())} (겹침 있음)")
    dist_inv = distance_transform_edt(valid)
    xi, yi = np.clip(np.round(x).astype(int), 0, valid.shape[1] - 1), np.clip(np.round(y).astype(int), 0, valid.shape[0] - 1)
    tab["edge"] = dist_inv[yi, xi] <= r_out
    # 이웃 오염: 이웃 j 의 빛 중 내 조리개에 들어오는 몫(가우스 PSF) × 광량비의 합. 2% 넘으면 crowd.
    sig_psf = fw / 2.3548
    fv = np.nan_to_num(tab["flux_v"].values, nan=0)
    tab["contam"] = contamination(np.c_[x, y], fv, r_ap, sig_psf)
    tab["crowd"] = tab["contam"] > CONTAM_MAX
    # 꼭대기 잘림(봉우리/광량 비가 낮음)은 붐비는 곳의 겹친 별에서도 생긴다(2026-10-12 M13 중심부: 포화가 아닌 별 수십 개가
    # 걸렸다) → 이웃 오염이 있는 별에는 적용하지 않는다(낱장 원본 판정·봉우리 예측은 그대로).
    for low in ("b", "v"):
        tab[f"flat_top_{low}"] = tab[f"flat_top_{low}"] & ~tab["crowd"]
        tab[f"sat_{low}"] = tab[f"sat_frames_{low}"] | tab[f"sat_pred_{low}"] | tab[f"flat_top_{low}"]
    tab["good"] = ~(tab["sat_b"] | tab["sat_v"] | tab["edge"] | tab["crowd"]) & np.isfinite(tab["v_inst"]) & np.isfinite(tab["b_inst"])

    # ---------------------------------------------------------------- PSF 측광·포화 별·짧은 노출 스택(2026-10-12)
    # 구상성단 중심부처럼 붐비는 곳은 조리개에 이웃 빛이 섞인다 → 경험적 PSF 로 이웃과 함께 맞춘다. 포화 화소는 가리고
    # 맞추므로 포화 별도 날개로 맞춰져 이웃 쪽에서는 그 빛이 빠지고(측정값은 sat_wing 으로 따로 표시), 밝은 별은
    # 짧은 노출 스택(08_01 shortstack)에서 다시 잰다.
    import sep as _sep
    from scipy.spatial import cKDTree as _KD
    kind_gc = obj in GLOBULAR
    bright_ok = tab["snr_v"].values > 10
    frac_crowd = float(np.mean(tab["crowd"].values[bright_ok])) if bright_ok.any() else 0.0
    # 주 측광(auto): 두 측광을 모두 재고 Gaia 비교성 검증으로 작업마다 고른다(아래 '주 측광 고르기'). 2026-10-12 1차 최종 실행에서
    # 'PSF 를 모든 작업에' 썼더니 STL-11000M 작업 등에서 B−V RMS 가 나빠졌다(NGC869 STL 0.099 → 0.176) — 그래서 작업별 선택.
    method = "aper" if phot_mode == "aper" else "psf"   # 잠정 — auto 이면 Gaia 비교성 검증 뒤 작업마다 다시 고른다(아래)
    psfinfo = dict(method=method, frac_crowd=frac_crowd, globular=kind_gc)
    log(f"   측광: 조리개·PSF 둘 다 잼(구상성단 {kind_gc}, 이웃 오염 비율 {frac_crowd:.2f}, 붐빔 기준 {CROWD_PSF})")
    satany = (tab["sat_b"] | tab["sat_v"]).values
    spf_of = {f: (sp[sp["filter"] == f] if sp is not None else None) for f in ("B", "V")}
    gef = {f: max(float(tab[f"geff_{f.lower()}"].iloc[0]), 1e-3) for f in ("B", "V")}
    err = {f: np.sqrt(rms[f] ** 2 + np.clip(sub[f], 0, None) / gef[f]) for f in ("B", "V")}
    smask = {f: sat_mask_image(valid.shape, x, y, tab[f"sat_{f.lower()}"].values, spf_of[f], fwhm[f]) | ~valid
             for f in ("B", "V")}
    cand = (~satany & ~tab["edge"].values & (tab["contam"].values < 0.001) & (tab["sepflag"].values == 0)
            & (tab["snr_v"].values > 50) & (tab["snr_b"].values > 30))
    order = np.argsort(-np.nan_to_num(tab["flux_v"].values, nan=0))
    order_all = order
    order = [i for i in order_all if cand[i]]
    order = order[int(len(order) * 0.05):]           # 가장 밝은 5%(비선형 위험)는 빼고
    if len(order) < 15:   # 별이 적으면(얕은 B 스택·붐비는 시야) 조건을 완화(2026-10-12 M3 GSON300-SN1709: 12개)
        cand2 = (~satany & ~tab["edge"].values & (tab["contam"].values < 0.01) & (tab["sepflag"].values == 0)
                 & (tab["snr_v"].values > 30) & (tab["snr_b"].values > 10))
        order = [i for i in order_all if cand2[i]]
        order = order[int(len(order) * 0.05):]
        log(f"   ePSF 별 조건 완화(이웃 오염 < 0.01, S/N V>30·B>10) → {len(order)}개")
    epsf = {}
    for f in ("B", "V"):
        epsf[f], psfinfo[f"epsf_n_{f}"] = build_epsf(sub[f], x, y, np.array(order, int), fwhm[f], log, f)
    have_psf = epsf["B"] is not None and epsf["V"] is not None
    if not have_psf and method == "psf":
        method = psfinfo["method"] = "aper"
        log("   ePSF 를 못 만들어 조리개 측광으로 둠")
    if have_psf:
        t0 = time.time()
        rV, physV = psf_fit(sub["V"], err["V"], smask["V"], epsf["V"], x, y, tab["flux_v"].values, fwhm["V"])
        n_new = 0
        if kind_gc:   # 구상성단: 1차 맞춤 잔차에서 못 찾았던 이웃을 더 찾아 다시 맞춤(반복 PSF 측광 한 번)
            hw = int(np.ceil(3 * fwhm["V"]))
            resid_img = physV.make_residual_image(np.ascontiguousarray(sub["V"]), psf_shape=(2 * hw + 1, 2 * hw + 1))
            try:
                nobj = _sep.extract(np.ascontiguousarray(resid_img.astype(np.float64)), 4.0, err=rms["V"],
                                    mask=smask["V"], minarea=5)
            except Exception:
                nobj = np.zeros(0, dtype=[("x", float), ("y", float), ("flux", float)])
            if len(nobj):
                dnew = _KD(np.c_[x, y]).query(np.c_[nobj["x"], nobj["y"]])[0]
                inner = dist_inv[np.clip(np.round(nobj["y"]).astype(int), 0, valid.shape[0] - 1),
                                 np.clip(np.round(nobj["x"]).astype(int), 0, valid.shape[1] - 1)] > r_out
                keep = (dnew > 1.0 * fwhm["V"]) & inner
                n_new = int(keep.sum())
                if n_new:
                    add = pd.DataFrame(dict(id=np.arange(n_new) + tab["id"].max() + 1, x=nobj["x"][keep], y=nobj["y"][keep],
                                            sepflag=-1))
                    for col in tab.columns:
                        if col not in add:
                            add[col] = False if tab[col].dtype == bool else np.nan
                    add["edge"] = False
                    tab = pd.concat([tab, add[tab.columns]], ignore_index=True)
                    for col in ("sat_b", "sat_v", "sat_frames_b", "sat_frames_v", "sat_pred_b", "sat_pred_v",
                                "flat_top_b", "flat_top_v", "crowd", "edge"):
                        tab[col] = tab[col].fillna(False).astype(bool)
                    x, y = tab["x"].values, tab["y"].values
                    satany = (tab["sat_b"] | tab["sat_v"]).values
                    f0 = np.where(np.isfinite(tab["flux_v"].values), tab["flux_v"].values, 0.0)
                    f0[len(f0) - n_new:] = nobj["flux"][keep]
                    rV, physV = psf_fit(sub["V"], err["V"], smask["V"], epsf["V"], x, y, f0, fwhm["V"])
            log(f"   PSF(구상): 1차 잔차에서 새 이웃 {n_new}개 더해 다시 맞춤")
        psfinfo["n_added_gc"] = n_new
        xf = np.where(np.isfinite(rV["x_fit"]), rV["x_fit"], x)
        yf = np.where(np.isfinite(rV["y_fit"]), rV["y_fit"], y)
        rB, _ = psf_fit(sub["B"], err["B"], smask["B"], epsf["B"], xf, yf,
                        np.nan_to_num(tab["flux_b"].values, nan=1.0), fwhm["B"], xy_bound=0.5)
        for f, r in (("V", rV), ("B", rB)):
            low = f.lower()
            fl, fe = r["flux_fit"].values, r["flux_err"].values
            with np.errstate(invalid="ignore", divide="ignore"):
                tab[f"psf_{low}_inst"] = -2.5 * np.log10(fl)
                tab[f"psf_e_{low}_inst"] = 1.0857 * fe / fl
                tab[f"psf_snr_{low}"] = fl / fe
            tab[f"qfit_{low}"], tab[f"cfit_{low}"], tab[f"psfflag_{low}"] = r["qfit"].values, r["cfit"].values, r["flags"].values
            tab[f"psf_bad_{low}"] = psf_bad_flags(r, tab[f"psf_{low}_inst"].values) & ~tab[f"sat_{low}"].values
        tab["x_psf"], tab["y_psf"] = xf, yf
        log(f"   PSF 맞춤 {len(tab)}개(ePSF 별 B {psfinfo['epsf_n_B']}·V {psfinfo['epsf_n_V']}, "
            f"품질 나쁨 B {int(tab['psf_bad_b'].sum())}·V {int(tab['psf_bad_v'].sum())}, {time.time() - t0:.0f}초)")
        # PSF 모양이 시야에서 바뀌는 것(넓은 시야의 코마 등) 보정: 고립·비포화·밝은 별의 (PSF − 조리개)를 시야 위치의
        # 2차 다항식으로 맞춰 PSF 등급에서 뺀다(위치마다 다른 '조리개 보정'). 별이 30개 미만이면 상수만.
        iso = (~satany & ~tab["edge"].values & (tab["contam"].values < 0.001) & (tab["sepflag"].values == 0)
               & (tab["snr_v"].values > 50) & ~tab["psf_bad_v"].values & ~tab["psf_bad_b"].values)
        nyy, nxx = valid.shape
        X2 = lambda xx, yy: np.c_[np.ones(len(xx)), (xx - nxx / 2) / nxx, (yy - nyy / 2) / nyy, ((xx - nxx / 2) / nxx) ** 2,
                                  ((yy - nyy / 2) / nyy) ** 2, (xx - nxx / 2) * (yy - nyy / 2) / (nxx * nyy)]
        for f in ("B", "V"):
            low = f.lower()
            dd_ = (tab[f"psf_{low}_inst"] - tab[f"{low}_inst"]).values
            ok_ = iso & np.isfinite(dd_)
            A_ = X2(x, y) if ok_.sum() >= 30 else np.ones((len(x), 1))
            use_ = ok_.copy()
            for _ in range(5):
                cf_, *_ = np.linalg.lstsq(A_[use_], dd_[use_], rcond=None)
                rr_ = dd_ - A_ @ cf_
                sd_ = 1.4826 * np.median(np.abs(rr_[use_]))
                new_ = ok_ & (np.abs(rr_) < 3 * max(sd_, 0.005))
                if (new_ == use_).all():
                    break
                use_ = new_
            corr = A_ @ cf_
            psfinfo[f"psf_apcorr_{f}"] = dict(n=int(use_.sum()), terms=int(A_.shape[1]), rms_before=robust(dd_[ok_])["rsd"],
                                             rms_after=robust(rr_[ok_])["rsd"], range=float(np.ptp(corr[ok_])) if ok_.any() else None)
            tab[f"psf_{low}_inst"] = tab[f"psf_{low}_inst"] - corr
        # 검증 1: 고립·비포화·밝은 별에서 (보정한) PSF − 조리개
        for f in ("B", "V"):
            low = f.lower()
            dd_ = (tab[f"psf_{low}_inst"] - tab[f"{low}_inst"]).values
            psfinfo[f"psf_minus_ap_{f}"] = robust(dd_[iso])
            psfinfo[f"psf_minus_ap_bins_{f}"] = binned(tab[f"{low}_inst"].values[iso], dd_[iso])
        log("   검증(고립 별 PSF−조리개): " + ", ".join(
            f"{f} N {psfinfo[f'psf_minus_ap_{f}']['n']} 중앙 {psfinfo[f'psf_minus_ap_{f}']['median'] or float('nan'):+.3f} "
            f"산포 {psfinfo[f'psf_minus_ap_{f}']['rsd'] or float('nan'):.3f}" for f in ("B", "V")))

    # ---------------------------------------------------------------- WCS·Gaia
    w0 = WCS(H["V"]).celestial
    if not w0.has_celestial:
        raise RuntimeError("스택에 WCS 없음")
    ny, nx = valid.shape
    cen = w0.pixel_to_world(nx / 2, ny / 2)
    corners = w0.pixel_to_world(np.array([0, nx, 0, nx]), np.array([0, 0, ny, ny]))
    rad = float(max(cen.separation(corners).deg)) * 1.02
    scale = float(np.mean(proj_plane_pixel_scales(w0)) * 3600)
    if refresh:
        for p in pdir.glob("cat_*.csv"):
            p.unlink()
    gaia = vizier_cone("I/355/gaiadr3", cen, rad,
                       ["Source", "RA_ICRS", "DE_ICRS", "Gmag", "BP-RP", "Plx", "e_Plx", "pmRA", "pmDE", "RUWE"],
                       pdir / "cat_gaia.csv", log, filters={"Gmag": "<20.5"})
    gaia = gaia.dropna(subset=["RA_ICRS", "DE_ICRS"]).reset_index(drop=True)
    gc = SkyCoord(gaia["RA_ICRS"].values, gaia["DE_ICRS"].values, unit="deg")
    # 1차 짝: 밝은 별로 평균 어긋남을 먼저 구함
    def match(w, thr):
        sc = w.pixel_to_world(x, y)
        idx, d2, _ = sc.match_to_catalog_sky(gc)
        return idx, d2.arcsec
    idx, d = match(w0, 10.0)
    brightish = (tab["snr_v"] > 30).values
    off_ok = brightish & (d < 10)
    log(f"   1차 짝(10″ 안) {off_ok.sum()}개, 거리 중앙값 {np.median(d[off_ok]) if off_ok.any() else np.nan:.2f}″")
    w = w0
    thr = max(1.5, 0.6 * fw * scale)
    for it in range(3):
        cand = brightish & (d < (5.0 if it == 0 else 2 * thr))
        # 짝이 하나의 Gaia 별로 겹치면 가장 가까운 것만
        dfm = pd.DataFrame(dict(i=np.where(cand)[0], g=idx[cand], d=d[cand])).sort_values("d").drop_duplicates("g")
        if len(dfm) < 12:
            break
        sip = 2 if len(dfm) > 100 else None
        try:
            w = fit_wcs_from_points((x[dfm["i"]], y[dfm["i"]]), gc[dfm["g"].values], projection="TAN", sip_degree=sip)
        except Exception as e:
            log(f"   WCS 다시 맞추기 실패: {e}")
            break
        idx, d = match(w, thr)
    m_ok = d < thr
    # 같은 Gaia 별에 여러 검출이 붙으면 가장 가까운 것만
    dfm = pd.DataFrame(dict(i=np.where(m_ok)[0], g=idx[m_ok], d=d[m_ok])).sort_values("d").drop_duplicates("g")
    tab["gaia_idx"] = -1
    tab.loc[dfm["i"].values, "gaia_idx"] = dfm["g"].values
    tab["match_arcsec"] = np.where(tab["gaia_idx"] >= 0, d, np.nan)
    sc = w.pixel_to_world(x, y)
    tab["ra"], tab["dec"] = sc.ra.deg, sc.dec.deg
    resid = tab.loc[tab["gaia_idx"] >= 0, "match_arcsec"]
    log(f"   Gaia 짝 {int((tab['gaia_idx'] >= 0).sum())}개 (기준 {thr:.2f}″, 거리 중앙값 {resid.median():.2f}″)")
    gsel = tab["gaia_idx"].values
    for col, src in [("source_id", "Source"), ("G", "Gmag"), ("BP_RP", "BP-RP"), ("plx", "Plx"), ("e_plx", "e_Plx"),
                     ("pmra", "pmRA"), ("pmdec", "pmDE"), ("ruwe", "RUWE"), ("ra_gaia", "RA_ICRS"), ("dec_gaia", "DE_ICRS")]:
        vals = gaia[src].values
        tab[col] = np.where(gsel >= 0, vals[np.clip(gsel, 0, None)], np.nan)
    tab["source_id"] = tab["source_id"].astype("Int64")
    # Gaia 이웃 오염(우리 검출로 분리 안 된 가까운 별까지): 같은 방식, 광량 = 10^(−0.4 G)
    gxy = np.c_[(gc.ra.deg - cen.ra.deg) * np.cos(np.deg2rad(cen.dec.deg)), gc.dec.deg - cen.dec.deg] * 3600 / scale
    gcont = contamination(gxy, 10 ** (-0.4 * np.nan_to_num(gaia["Gmag"].values, nan=30)), r_ap, sig_psf)
    tab["gaia_contam"] = np.where(gsel >= 0, gcont[np.clip(gsel, 0, None)], np.nan)
    tab["gaia_blend"] = (tab["gaia_contam"] > CONTAM_MAX).fillna(False).astype(bool)

    # ---------------------------------------------------------------- 합성 측광·표준화
    syn = vizier_cone("I/360/syntphot", cen, rad, ["Source", "Bmag", "Vmag", "FB", "e_FB", "FV", "e_FV", "BFlag", "VFlag"],
                      pdir / "cat_syntphot.csv", log)
    syn = syn.rename(columns={"Source": "source_id", "Bmag": "B_syn", "Vmag": "V_syn"})
    syn["e_B_syn"] = 1.0857 * syn["e_FB"] / syn["FB"]
    syn["e_V_syn"] = 1.0857 * syn["e_FV"] / syn["FV"]
    syn["source_id"] = syn["source_id"].astype("Int64")
    tab = tab.merge(syn[["source_id", "B_syn", "V_syn", "e_B_syn", "e_V_syn", "BFlag", "VFlag"]], on="source_id", how="left")
    tab["BV_syn"] = tab["B_syn"] - tab["V_syn"]
    # ---------------------------------------------------------------- 주 측광 고르기(auto): 같은 비교성으로 Gaia 합성 측광 대비 RMS
    # 두 측광(조리개·PSF) 모두 재 둔 뒤, 같은 비교성(목록 조건 + 포화·가장자리·이웃 오염·PSF 품질 모두 통과)으로 공간 항 없이
    # 단순 표준화해 RMS 를 비교한다. 작은 쪽을 쓰되(√(RMS_V² + RMS_B−V²)), 차이가 0.002 mag 이내이면 구상성단·붐비는 시야
    # (이웃 오염 비율 > CROWD_PSF)는 PSF, 나머지는 조리개. 비교성이 8개 미만이면 구상·붐빔 → PSF, 나머지 → 조리개.
    psfinfo["quickstd_aper"] = psfinfo["quickstd_psf"] = None
    if have_psf:
        cmn = ((tab["BFlag"] == 1) & (tab["VFlag"] == 1) & (tab["e_B_syn"] < 0.03) & (tab["e_V_syn"] < 0.03)
               & (tab["ruwe"] < 1.4) & ~tab["gaia_blend"] & (tab["sepflag"] == 0) & ~tab["sat_b"] & ~tab["sat_v"]
               & ~tab["edge"] & ~tab["crowd"] & ~tab["psf_bad_b"] & ~tab["psf_bad_v"]
               & (tab["snr_v"] > COMP_SNR) & (tab["snr_b"] > COMP_SNR)
               & np.isfinite(tab["psf_v_inst"]) & np.isfinite(tab["psf_b_inst"])).fillna(False).values.astype(bool)
        for tagm, vi, bi_, evi, ebi in (("aper", "v_inst", "b_inst", "e_v_inst", "e_b_inst"),
                                        ("psf", "psf_v_inst", "psf_b_inst", "psf_e_v_inst", "psf_e_b_inst")):
            psfinfo[f"quickstd_{tagm}"] = quick_std(tab[vi].values, tab[bi_].values, tab[evi].values, tab[ebi].values,
                                                    tab["V_syn"].values, tab["BV_syn"].values, tab["e_V_syn"].values,
                                                    tab["e_B_syn"].values, cmn)
        psfinfo["quickstd_n"] = int(cmn.sum())
        qa, qp = psfinfo["quickstd_aper"], psfinfo["quickstd_psf"]
        okq = all(q_ and q_.get("V") and q_.get("BV") for q_ in (qa, qp))
        if okq:
            ta = float(np.hypot(qa["V"]["rms"], qa["BV"]["rms"]))
            tp = float(np.hypot(qp["V"]["rms"], qp["BV"]["rms"]))
            psfinfo["quickstd_total_aper"], psfinfo["quickstd_total_psf"] = ta, tp
            log(f"   검증(같은 비교성 {int(cmn.sum())}개, 공간 항 없이): RMS V 조리개 {qa['V']['rms']:.3f} / PSF {qp['V']['rms']:.3f}, "
                f"B−V 조리개 {qa['BV']['rms']:.3f} / PSF {qp['BV']['rms']:.3f}")
        if phot_mode == "auto":
            prefer_psf = kind_gc or frac_crowd > CROWD_PSF
            if okq:
                method = ("psf" if prefer_psf else "aper") if abs(tp - ta) <= 0.002 else ("psf" if tp < ta else "aper")
            else:
                method = "psf" if prefer_psf else "aper"
    psfinfo["method"] = method
    log(f"   주 측광 결정: {'PSF' if method == 'psf' else '조리개'}")
    # 측광 열 정리: 조리개 값은 ap_* 로 남기고, 주 측광을 {f}_inst 로
    for f in ("B", "V"):
        low = f.lower()
        tab[f"ap_{low}_inst"], tab[f"ap_e_{low}_inst"], tab[f"ap_snr_{low}"] = (
            tab[f"{low}_inst"].copy(), tab[f"e_{low}_inst"].copy(), tab[f"snr_{low}"].copy())
    tab["contam_crowd"] = tab["crowd"].astype(bool)
    if method == "psf":
        for f in ("B", "V"):
            low = f.lower()
            tab[f"{low}_inst"], tab[f"e_{low}_inst"], tab[f"snr_{low}"] = (
                tab[f"psf_{low}_inst"], tab[f"psf_e_{low}_inst"], tab[f"psf_snr_{low}"])
        tab["crowd"] = (tab["psf_bad_b"] | tab["psf_bad_v"]).astype(bool)   # PSF 이면 이웃 오염 대신 맞춤 품질로 제외
    # 포화 별: 짧은 노출 스택 → 없으면 날개 맞춤
    short = {}
    shdir = sdir / "short"
    sj = json.loads((shdir / "short.json").read_text(encoding="utf-8")) if (shdir / "short.json").exists() else None
    xs_, ys_ = (tab["x_psf"].values, tab["y_psf"].values) if have_psf else (x, y)
    for f in ("B", "V"):
        low = f.lower()
        tab[f"src_{low}"] = np.where(tab[f"sat_{low}"].values, "none", "main")
        if not (sj and f in sj["filters"] and (shdir / f"stack_{f}.fits").exists()):
            continue
        fi = sj["filters"][f]
        Ss = fits.getdata(shdir / f"stack_{f}.fits").astype(np.float64)
        Cs = fits.getdata(shdir / f"count_{f}.fits")
        vs = np.isfinite(Ss) & (Cs >= 0.5 * Cs.max())
        ds = np.ascontiguousarray(np.where(vs, Ss, np.nanmedian(Ss[vs])))
        bs = _sep.Background(ds, mask=~vs, bw=64, bh=64, fw=3, fh=3)
        subs = ds - bs.back()
        rfs = fr[(fr["filter"] == f) & fr["key"].isin(fi["frames"])]
        spfs = spf_of[f][spf_of[f]["frame"].isin(fi["frames"])] if spf_of[f] is not None else None
        ges = g_eff_of(rfs, gain) if len(rfs) else gain
        bright = np.isfinite(tab[f"ap_snr_{low}"].values) & (tab[f"ap_snr_{low}"].values > 20) | tab[f"sat_{low}"].values
        bi = np.where(bright)[0]
        if method == "psf" and have_psf:
            eps, _n = build_epsf(subs, x, y, np.array(order, int), fwhm[f], log, f + "(짧은)")
            if eps is None:
                continue
            ms = sat_mask_image(vs.shape, x, y, np.zeros(len(x), bool), None, fwhm[f]) | ~vs
            rs, _ = psf_fit(subs, np.sqrt(bs.rms() ** 2 + np.clip(subs, 0, None) / max(ges, 1e-3)), ms, eps,
                            xs_[bi], ys_[bi], np.nan_to_num(tab[f"flux_{low}"].values[bi], nan=1.0), fwhm[f], xy_bound=0.5)
            fl, fe = rs["flux_fit"].values, rs["flux_err"].values
        else:
            fl, fe, _ = _sep.sum_circle(subs, x[bi], y[bi], r_ap, err=bs.rms(), gain=ges, subpix=5)
            lb = local_bkg(subs, seg, x[bi], y[bi], r_in, r_out) if len(seg) else np.zeros((len(bi), 3))
            fl = fl - lb[:, 0] * np.pi * r_ap ** 2
        with np.errstate(invalid="ignore", divide="ignore"):
            ms_ = -2.5 * np.log10(fl)
            es_ = 1.0857 * fe / fl
        satf_s, sat_s, flat_s, _ = sat_flags(subs, x[bi], y[bi], fl, fl / fe, tab["sepflag"].values[bi], rfs, lev, spfs,
                                             fwhm[f], r_ap, fw, lin_frac)
        sat_s = satf_s | sat_s | flat_s
        main_ok = (~tab[f"sat_{low}"].values[bi] & ~tab["edge"].values[bi] & ~tab["crowd"].values[bi]
                   & (tab[f"snr_{low}"].values[bi] > 30) & (fl / fe > 30) & ~sat_s & np.isfinite(ms_))
        dlt = tab[f"{low}_inst"].values[bi] - ms_
        st = robust(dlt[main_ok])
        short[f] = dict(exptime=fi["exptime"], n_frames=fi.get("n_stacked", fi["n"]), overlap_n=st["n"],
                        offset=st["median"], rms=st["rsd"])
        if st["n"] < 5 or st["median"] is None or st["rsd"] > SHORT_RMS_MAX:
            short[f]["joined"] = False
            log(f"   짧은 스택 {f}: 겹치는 별 {st['n']}개, 산포 {st['rsd'] if st['rsd'] is not None else float('nan'):.3f} "
                f"(N < 5 또는 산포 > {SHORT_RMS_MAX}) → 붙이지 않음")
            continue
        short[f]["joined"] = True
        tab.loc[bi, f"short_{low}_inst"] = ms_ + st["median"]
        tab.loc[bi, f"short_e_{low}_inst"] = es_
        tab.loc[bi, f"sat_short_{low}"] = sat_s
        rec = tab[f"sat_{low}"].values[bi] & ~sat_s & np.isfinite(ms_) & (fl / fe > 10)
        ri = bi[rec]
        tab.loc[ri, f"{low}_inst"] = ms_[rec] + st["median"]
        tab.loc[ri, f"e_{low}_inst"] = np.hypot(es_[rec], st["rsd"] / np.sqrt(st["n"]))
        tab.loc[ri, f"snr_{low}"] = (fl / fe)[rec]
        tab.loc[ri, f"src_{low}"] = "short"
        short[f]["n_recovered"] = int(len(ri))
        log(f"   짧은 스택 {f}({fi['exptime']:g} s × {short[f]['n_frames']}장): 겹침 {st['n']}개로 오프셋 "
            f"{st['median']:+.3f}, 산포 {st['rsd']:.3f} → 긴 노출 포화 별 {len(ri)}개 되살림")
    # 그래도 포화인 별: 포화 화소를 가린 PSF 날개 맞춤(주 측광 체계로 옮김) → sat_wing (표준화·등시선 맞춤에서 뺌)
    for f in ("B", "V"):
        low = f.lower()
        left = tab[f"src_{low}"].values == "none"
        if have_psf:
            iso_ok = (~satany & ~tab["edge"].values & (tab["contam"].values < 0.001) & (tab[f"ap_snr_{low}"].values > 50)
                      & ~tab[f"psf_bad_{low}"].values)
            off = 0.0 if method == "psf" else float(np.nanmedian((tab[f"{low}_inst"] - tab[f"psf_{low}_inst"]).values[iso_ok]))
            fat = (tab[f"psfflag_{low}"].values.astype(int) & (PSF_FATAL & ~8)) > 0
            w_ = left & np.isfinite(tab[f"psf_{low}_inst"].values) & ~fat
            tab.loc[w_, f"{low}_inst"] = tab.loc[w_, f"psf_{low}_inst"] + off
            tab.loc[w_, f"e_{low}_inst"] = tab.loc[w_, f"psf_e_{low}_inst"]
            tab.loc[w_, f"src_{low}"] = "wing"
            left = left & ~w_
        tab.loc[left, f"{low}_inst"] = np.nan
    for f in ("B", "V"):
        low = f.lower()
        psfinfo[f"n_sat_{f}"] = int(tab[f"sat_{low}"].sum())
        psfinfo[f"n_short_{f}"] = int((tab[f"src_{low}"] == "short").sum())
        psfinfo[f"n_wing_{f}"] = int((tab[f"src_{low}"] == "wing").sum())
        psfinfo[f"n_lost_{f}"] = int(((tab[f"src_{low}"] == "none")).sum())
    psfinfo["short"] = short
    log("   포화 별(B/V): " + ", ".join(f"{f} 포화 {psfinfo[f'n_sat_{f}']} → 짧은 스택 {psfinfo[f'n_short_{f}']}, "
                                         f"날개 {psfinfo[f'n_wing_{f}']}, 못 잼 {psfinfo[f'n_lost_{f}']}" for f in ("B", "V")))
    tab["sat_wing"] = (tab["src_b"] == "wing") | (tab["src_v"] == "wing")
    tab["good"] = (~tab["edge"] & ~tab["crowd"] & np.isfinite(tab["v_inst"]) & np.isfinite(tab["b_inst"])
                   & tab["src_b"].isin(["main", "short"]) & tab["src_v"].isin(["main", "short"]))
    x, y = tab["x"].values, tab["y"].values
    tab["comp"] = (tab["good"] & (tab["BFlag"] == 1) & (tab["VFlag"] == 1) & (tab["e_B_syn"] < 0.03) & (tab["e_V_syn"] < 0.03)
                   & (tab["ruwe"] < 1.4) & ~tab["gaia_blend"] & (tab["snr_v"] > COMP_SNR) & (tab["snr_b"] > COMP_SNR)
                   & (tab["sepflag"] == 0) & (tab["src_b"] == "main") & (tab["src_v"] == "main")).fillna(False).astype(bool)
    cp = tab[tab["comp"]]
    fitres = dict(job=name, cluster=obj, combo=job["combo"], nights=job["nights"], n_nights=job["n_nights"],
                  fwhm_B_px=fwhm["B"], fwhm_V_px=fwhm["V"], pixscale=scale, r_ap_px=r_ap, ap_fwhm=ap_fwhm, n_det=len(tab),
                  n_good=int(tab["good"].sum()), n_gaia=int((tab["gaia_idx"] >= 0).sum()), n_comp_cand=len(cp),
                  sat_adu=lev["sat_adu"], sat_src=lev["sat_src"], lin_frac=lin_frac,
                  frames_B=int((fr["filter"] == "B").sum()), frames_V=int((fr["filter"] == "V").sum()),
                  match_arcsec_med=float(resid.median()), phot=psfinfo, phot_method=psfinfo["method"])
    log(f"   비교성 후보 {len(cp)}개")
    tab["V"] = tab["BV"] = tab["e_V"] = tab["e_BV"] = np.nan
    tab["comp_used_V"] = tab["comp_used_BV"] = False
    tab["resid_V"] = tab["resid_BV"] = np.nan
    if len(cp) >= 8:
        xn = ((tab["x"] - nx / 2) / nx).values
        yn = ((tab["y"] - ny / 2) / ny).values
        bv_i = (tab["b_inst"] - tab["v_inst"]).values
        e_bv_i = np.hypot(tab["e_b_inst"], tab["e_v_inst"]).values
        cm = tab["comp"].values
        # 공간 항 후보: 0 없음, 1 (x, y), 2 (x, y, x², y², xy). 2026-10-12 M13(GSON300, 6밤): 비교성 (b−v) 잔차가 중심에서
        # 멀수록 0.3 mag 까지 커지는 방사형 무늬(플랫·PSF 차이) → 1차 평면으로는 못 잡아 2차 항을 더했다.
        SP = {0: (np.empty((len(tab), 0)), []), 1: (np.c_[xn, yn], ["ax", "ay"]),
              2: (np.c_[xn, yn, xn ** 2, yn ** 2, xn * yn], ["ax", "ay", "axx", "ayy", "axy"])}
        NMIN = {0: 0, 1: 30, 2: 50}

        def choose(yy, base, ww, base_names, tag):
            best = None
            for k in (0, 1, 2):
                if len(cp) < NMIN[k]:
                    continue
                X = np.c_[base, SP[k][0]]
                f, u, _ = fit_std(yy, X, ww, base_names + [f"{n}_{tag}" for n in SP[k][1]])
                if best is None or f["bic"] < best[0]["bic"] - 10:
                    best = (f, u, k)
            return best
        # 색 방정식
        yv = np.where(cm, tab["BV_syn"].values, np.nan)
        wv = 1.0 / (e_bv_i ** 2 + tab["e_B_syn"].values ** 2 + tab["e_V_syn"].values ** 2 + 0.01 ** 2)
        fc, uc, sp_c = choose(yv, np.c_[np.ones(len(tab)), bv_i], wv, ["ZP_c", "k_c"], "c")
        beta_c = np.array(list(fc["coef"].values()))
        BV = np.c_[np.ones(len(tab)), bv_i, SP[sp_c][0]] @ beta_c
        tab["BV"] = BV
        tab["e_BV"] = np.sqrt((fc["coef"]["k_c"] * e_bv_i) ** 2 + fc["err"]["ZP_c"] ** 2)
        tab["comp_used_BV"] = uc
        tab["resid_BV"] = np.where(cm, tab["BV_syn"] - BV, np.nan)
        # V 방정식(목록 B−V 로 맞추고, 적용은 위에서 구한 표준 B−V 로)
        yv2 = np.where(cm, tab["V_syn"].values - tab["v_inst"].values, np.nan)
        wv2 = 1.0 / (tab["e_v_inst"].values ** 2 + tab["e_V_syn"].values ** 2 + 0.01 ** 2)
        fvv, uvv, sp_v = choose(yv2, np.c_[np.ones(len(tab)), np.where(cm, tab["BV_syn"].values, np.nan)], wv2,
                                ["ZP_V", "k_V"], "V")
        beta_v = np.array(list(fvv["coef"].values()))
        tab["V"] = tab["v_inst"].values + np.c_[np.ones(len(tab)), BV, SP[sp_v][0]] @ beta_v
        tab["e_V"] = np.sqrt(tab["e_v_inst"] ** 2 + (fvv["coef"]["k_V"] * tab["e_BV"]) ** 2 + fvv["err"]["ZP_V"] ** 2)
        tab["comp_used_V"] = uvv
        tab["resid_V"] = np.where(cm, tab["V_syn"] - tab["V"], np.nan)
        spn = {0: "", 1: ", 공간 1차", 2: ", 공간 2차"}
        if fvv["n"] < 5 or fc["n"] < 5:   # 반복 제외 뒤 남은 비교성이 너무 적음(WCS 가 틀려 엉뚱한 별과 짝지은 경우 등)
            fitres["fail"] = f"표준화 맞춤에 남은 비교성 V {fvv['n']}·B−V {fc['n']}개(< 5)"
            tab["V"] = tab["BV"] = np.nan
        fitres.update(dict(fit_V=fvv, fit_BV=fc, spatial_V=int(sp_v), spatial_BV=int(sp_c),
                           n_comp_V=fvv["n"], n_comp_BV=fc["n"], rms_V=fvv["rms"], rms_BV=fc["rms"],
                           ZP_V=fvv["coef"]["ZP_V"], k_V=fvv["coef"]["k_V"], e_k_V=fvv["err"]["k_V"],
                           ZP_c=fc["coef"]["ZP_c"], k_c=fc["coef"]["k_c"], e_k_c=fc["err"]["k_c"]))
        log(f"   표준화 V: ZP {fvv['coef']['ZP_V']:.3f}, k_V {fvv['coef']['k_V']:+.3f}±{fvv['err']['k_V']:.3f}, "
            f"RMS {fvv['rms']:.3f} (N={fvv['n']}{spn[sp_v]}) | B−V: ZP {fc['coef']['ZP_c']:.3f}, "
            f"k_c {fc['coef']['k_c']:.3f}±{fc['err']['k_c']:.3f}, RMS {fc['rms']:.3f} (N={fc['n']}{spn[sp_c]})")
        # 검증 3: 표준화 잔차의 등급 의존(비교성), 짧은 스택·날개 맞춤 별 대 Gaia 합성 측광
        used = tab["comp_used_V"].values.astype(bool)
        psfinfo["resid_V_bins"] = binned(tab["V_syn"].values[used], tab["resid_V"].values[used])
        for srcn in ("short", "wing"):
            # 고립된 별만(우리 검출·Gaia 이웃 오염 ≤ 2%) — 붐비는 곳에서는 Gaia 짝 자체가 틀릴 수 있다
            sel = (((tab["src_v"] == srcn) | (tab["src_b"] == srcn)).values & np.isfinite(tab["V_syn"].values)
                   & ~tab["contam_crowd"].values.astype(bool) & ~tab["gaia_blend"].values.astype(bool))
            psfinfo[f"gaia_dV_{srcn}"] = robust((tab["V_syn"] - tab["V"]).values[sel])
            psfinfo[f"gaia_dBV_{srcn}"] = robust((tab["BV_syn"] - tab["BV"]).values[sel])
            g_ = psfinfo[f"gaia_dV_{srcn}"]
            if g_["n"]:
                log(f"   검증({srcn}) Gaia 합성 − 우리: V N {g_['n']} 중앙 {g_['median'] if g_['median'] is not None else float('nan'):+.3f} "
                    f"산포 {g_['rsd'] if g_['rsd'] is not None else float('nan'):.3f}")
    else:
        fitres["fail"] = f"비교성 {len(cp)}개(< 8) → 표준화 못 함"
        log("   " + fitres["fail"])

    # ---------------------------------------------------------------- 낱장 프레임과 비교(08_01 framephot)
    tab, fitres["framecheck"] = frame_check(tab, sdir, pdir, w0, log)

    # ---------------------------------------------------------------- 멤버
    tab["member_prob"] = np.nan
    tab["member"] = False
    hr = hr23_members(obj, pdir / "cat_hr23_members.csv", log)
    if len(hr):
        hr = hr.rename(columns={"GaiaDR3": "source_id", "Prob": "member_prob_hr"})
        hr["source_id"] = hr["source_id"].astype("Int64")
        tab = tab.merge(hr[["source_id", "member_prob_hr"]], on="source_id", how="left")
        tab["member_prob"] = tab["member_prob_hr"]
        tab = tab.drop(columns=["member_prob_hr"])
        tab["member"] = (tab["member_prob"] >= 0.5).fillna(False).astype(bool)
        fitres["member_src"] = f"Hunt & Reffert 2023 ({hr23_name(obj)}), Prob ≥ 0.5"
        fitres["n_hr23_total"] = len(hr)
    else:
        M01 = _load("m0801", "08_01_cmd_reduce.py")
        try:
            tc = M01.simbad_coord(obj)
        except Exception:
            tc = None
        pc, note = pm_clump(gaia, tc if tc is not None else cen, 5 / 60, log) if True else (None, "")
        fitres["pm_clump"] = note
        if pc:
            dpm = np.hypot(tab["pmra"] - pc["pm"][0], tab["pmdec"] - pc["pm"][1])
            dplx = np.abs(tab["plx"] - pc["plx"]) / np.sqrt(tab["e_plx"] ** 2 + 0.05 ** 2)
            tab["member"] = ((dpm < pc["r_pm"]) & (dplx < 3)).fillna(False).astype(bool)
            fitres["member_src"] = f"Gaia 고유운동 군집(자체 선택: {note}; |Δpm|<{pc['r_pm']} mas/yr, 시차 3σ)"
        else:
            fitres["member_src"] = f"없음(HR23 미등재; {note})"
        log(f"   멤버: {fitres['member_src']}")
    tab["member_src"] = fitres["member_src"]
    fitres["n_member_matched"] = int(tab["member"].sum())
    fitres["n_member_good"] = int((tab["member"] & tab["good"] & np.isfinite(tab["V"])).sum())
    # 다중 노출 정보(논문용, 2026-10-12 사용자 요청): 노출 구성, 짧은 스택 사용, 밝은 끝 한계, 짧은 스택으로 얻은 멤버
    used_fr = fr[fr["filter"].isin(["B", "V"])]
    ex = {f: sorted(float(t) for t in g["exptime"].dropna().unique()) for f, g in used_fr.groupby("filter")}
    shp = psfinfo.get("short") or {}
    # 다중 노출 = B·V 두 필터 모두 노출시간이 둘 이상(사용자 결정 2026-10-12). 한 필터만 섞인 경우는 multi_exposure_any 로 따로 남긴다
    fitres["multi_exposure"] = bool(all(len(ex.get(f, [])) > 1 for f in ("B", "V")))
    fitres["multi_exposure_any"] = bool(any(len(v) > 1 for v in ex.values()))
    fitres["exptimes"] = "; ".join(f"{f}:" + ",".join(f"{t:g}" for t in ex[f]) for f in sorted(ex))
    for f in ("B", "V"):
        n_all = int((used_fr["filter"] == f).sum())
        n_sh = int((shp.get(f) or {}).get("n_frames") or 0)
        fitres[f"n_short_frames_{f}"] = n_sh
        fitres[f"n_long_frames_{f}"] = n_all - n_sh if n_sh else n_all
    fitres["short_used"] = bool(any((shp.get(f) or {}).get("n_recovered", 0) > 0 for f in ("B", "V")))
    gm = tab["good"] & np.isfinite(tab["V"])
    gmain = gm & (tab["src_v"] == "main") & (tab["src_b"] == "main")
    fitres["V_bright_main"] = float(tab.loc[gmain, "V"].min()) if gmain.any() else None
    fitres["V_bright_all"] = float(tab.loc[gm, "V"].min()) if gm.any() else None
    memg = tab["member"] & gm
    fitres["n_member_from_short"] = int((memg & ((tab["src_v"] == "short") | (tab["src_b"] == "short"))).sum())
    fitres["n_member_wing"] = int((tab["member"] & tab["sat_wing"]).sum())
    fitres["V_member_min"] = float(tab.loc[memg, "V"].min()) if memg.any() else None
    fitres["V_member_max"] = float(tab.loc[memg, "V"].max()) if memg.any() else None
    log(f"   노출 {fitres['exptimes']} (다중 {fitres['multi_exposure']}), 짧은 스택 사용 {fitres['short_used']}, "
        f"밝은 끝 V {fitres['V_bright_main'] or float('nan'):.2f} → {fitres['V_bright_all'] or float('nan'):.2f}, "
        f"짧은 스택으로 얻은 멤버 {fitres['n_member_from_short']}, 날개 맞춤 멤버 {fitres['n_member_wing']}")
    log(f"   멤버 {fitres['n_member_matched']}개(측광 양호 {fitres['n_member_good']}개)")
    tab.insert(0, "job", name)
    tab.to_csv(pdir / f"cmd_{name}.csv", index=False)
    (pdir / "std_fit.json").write_text(json.dumps(fitres, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    return fitres


def planned_jobs(base):
    """현재 계획(output/cmd/cmd_job_plan.csv, 08_01 --plan — 관측 기간 포함)에 있는 작업 이름. 계획이 없으면 None(제한 없음)."""
    pl = paths.OUTPUT_DIR / "cmd" / "cmd_job_plan.csv"
    return set(pd.read_csv(pl)["job"]) if pl.exists() else None


def summarize(base):
    rows = []
    plan = planned_jobs(base)
    for p in sorted((base / C5 / JOBS_SUB).glob("*/06_phot/std_fit.json")):
        if plan is not None and p.parent.parent.name not in plan:   # 계획 밖(관측 기간 밖 등) 작업은 요약에서 뺀다
            continue
        d = json.loads(p.read_text(encoding="utf-8"))
        row = {k: v for k, v in d.items() if not isinstance(v, dict)}
        fc = d.get("framecheck")
        if isinstance(fc, dict):
            row.update(fc_B_frames=fc.get("B_frames"), fc_V_frames=fc.get("V_frames"),
                       fc_B_scatter=fc.get("B_overall_scatter"), fc_V_scatter=fc.get("V_overall_scatter"),
                       n_var_cand=fc.get("n_var_cand"),
                       fc_V_bright_offset=next((b["offset"] for b in fc.get("V", []) if b["n"] >= 5), None))
        dg = p.parent / "diagnostics.json"   # 08_04: 이득 설정·QC 제외·스택 구성
        if dg.exists():
            dd = json.loads(dg.read_text(encoding="utf-8"))
            for k in ("gain_settings", "qc_by_exposure", "stack_by_exposure", "stack_diag", "n_sky_reject_B", "n_sky_reject_V",
                      "n_align_fail_B", "n_align_fail_V", "n_qc_pass_B", "n_qc_pass_V", "n_stacked_B", "n_stacked_V"):
                row[k] = dd.get(k)
        ph = d.get("phot")
        if isinstance(ph, dict):
            row["frac_crowd"] = ph.get("frac_crowd")
            for f in ("B", "V"):
                pa = ph.get(f"psf_minus_ap_{f}") or {}
                row[f"psf_minus_ap_{f}_med"], row[f"psf_minus_ap_{f}_rsd"], row[f"psf_minus_ap_{f}_n"] = (
                    pa.get("median"), pa.get("rsd"), pa.get("n"))
                for k in ("sat", "short", "wing", "lost"):
                    row[f"n_{k}_{f}"] = ph.get(f"n_{k}_{f}")
                sh = (ph.get("short") or {}).get(f) or {}
                row[f"short_{f}_exptime"], row[f"short_{f}_overlap_n"], row[f"short_{f}_offset"], row[f"short_{f}_rms"] = (
                    sh.get("exptime"), sh.get("overlap_n"), sh.get("offset"), sh.get("rms"))
            for tagm in ("aper", "psf"):
                q_ = ph.get(f"quickstd_{tagm}") or {}
                row[f"qstd_{tagm}_rmsV"] = (q_.get("V") or {}).get("rms")
                row[f"qstd_{tagm}_rmsBV"] = (q_.get("BV") or {}).get("rms")
            for srcn in ("short", "wing"):
                for c_ in ("dV", "dBV"):
                    g_ = ph.get(f"gaia_{c_}_{srcn}") or {}
                    row[f"gaia_{c_}_{srcn}_n"], row[f"gaia_{c_}_{srcn}_med"], row[f"gaia_{c_}_{srcn}_rsd"] = (
                        g_.get("n"), g_.get("median"), g_.get("rsd"))
            rb = ph.get("resid_V_bins") or []
            if rb:
                meds = [b["median"] for b in rb if b["median"] is not None]
                row["residV_bin_range"] = (max(meds) - min(meds)) if meds else None
        rows.append(row)
    df = pd.DataFrame(rows)
    out = paths.OUTPUT_DIR / "cmd"
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "cmd_jobs.csv", index=False)
    return df


def main(argv=None):
    ap = argparse.ArgumentParser(description="성단 CMD 측광·표준화(Gaia DR3 합성 측광)·멤버 표시")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--job", action="append", default=[])
    ap.add_argument("--refresh", action="store_true", help="카탈로그 캐시를 지우고 다시 조회")
    ap.add_argument("--lin-frac", type=float, default=LIN_FRAC, help="포화 판정: 원본 포화 수준의 이 비율을 넘으면 sat")
    ap.add_argument("--ap-fwhm", type=float, default=AP_FWHM, help="조리개 반지름(FWHM 배수)")
    ap.add_argument("--phot", default="auto", choices=["auto", "psf", "aper"],
                    help="주 측광: auto(Gaia 비교성 RMS 가 작은 쪽, 비슷하면 구상·붐빔은 PSF) / psf / aper")
    ap.add_argument("--basedir", default=None)
    ap.add_argument("--summarize-only", action="store_true", help="측광 없이 cmd_jobs.csv 요약만 다시 만듦")
    args = ap.parse_args(argv)
    base = get_basedir(args.basedir)
    root = base / C5 / JOBS_SUB
    if args.summarize_only:
        df = summarize(base)
        print(f"요약 {len(df)}작업 → output/cmd/cmd_jobs.csv")
        return
    dirs = sorted(p.parent.parent for p in root.glob("*/05_stack/stack_V.fits"))
    plan = planned_jobs(base)
    if plan is not None:
        dirs = [d for d in dirs if d.name in plan]   # 계획 밖 작업 폴더는 남아 있어도 처리하지 않음
    if not args.all:
        dirs = [d for d in dirs if d.name in args.job]
    for d in dirs:
        if not (d / "05_stack" / "stack_B.fits").exists():
            print(f"{d.name}: stack_B 없음 → 건너뜀")
            continue
        log = log_to(d / "process_log.txt")
        try:
            photometry_job(d, base, log, refresh=args.refresh, lin_frac=args.lin_frac, ap_fwhm=args.ap_fwhm,
                           phot_mode=args.phot)
        except Exception as e:
            log(f"08_02 실패 {d.name}: {type(e).__name__}: {e}\n{traceback.format_exc()[-1500:]}")
            (d / "06_phot").mkdir(exist_ok=True)
            job = json.loads((d / "job.json").read_text(encoding="utf-8"))
            (d / "06_phot" / "std_fit.json").write_text(json.dumps(
                dict(job=d.name, cluster=job["cluster"], combo=job["combo"], nights=job["nights"],
                     fail=f"08_02 {type(e).__name__}: {e}"), ensure_ascii=False, indent=1), encoding="utf-8")
    df = summarize(base)
    print(f"요약 {len(df)}작업 → output/cmd/cmd_jobs.csv")


if __name__ == "__main__":
    main()
