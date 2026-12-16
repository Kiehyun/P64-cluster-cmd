# =============================================================================
# 08_03_cmd_references.py — Step 3: literature values, extinction maps, PARSEC isochrones
#                           3단계: 문헌값·소광 지도·PARSEC 등연령곡선
#
# English
#   What : for every cluster in the job plan collects Hunt & Reffert 2023, Cantat-Gaudin 2020,
#          Dias 2021, Harris (1996 ed.) and Baumgardt & Vasiliev 2021 values, SFD / SF11 and
#          Bayestar19 reddening, and downloads PARSEC v1.2S isochrones (UBVRIJHK) from the CMD 3.9
#          web service (cached).
#   Paper: Section II.3 (isochrones, adopted reddening), Table 4 literature columns, Fig. 3.
#   In   : output/cmd/cmd_job_plan.csv (08_01 --plan); internet (VizieR, CMD 3.9, Harvard Dataverse)
#   Out  : output/cmd/cmd_references.csv, output/cmd/isochrones/parsec_*.dat, bayestar19_pixels.csv
#          (shipped: results/cmd_references.csv, results/isochrones/)
#   Run  : python code/08_03_cmd_references.py --basedir <data root>
#          sensitivity tables: --mh-shift -0.2 --suffix _MHm0.2   (see cmd_robustness.R)
#   Note : Bayestar19 map file (0.54 GB) is downloaded to ~/astro_work/_dustmaps/ on first use.
#   Public version: only paths and this header changed.
#
# 한국어
#   하는 일: 성단마다 문헌값(HR23·CG20·Dias21·Harris·BV21), 소광 지도(SFD·SF11·Bayestar19)를 모으고
#          PARSEC 등연령곡선을 CMD 3.9 웹 서비스에서 받는다(캐시).
#   논문  : Ⅱ장 3절(등연령곡선·적색화 채택), 표 4 의 문헌 열, 그림 3.
#   출력  : output/cmd/cmd_references.csv, output/cmd/isochrones/ (저장소에는 results/ 에 사본)
#   공개판에서 바꾼 것: 경로와 이 머리 주석뿐.
# =============================================================================
"""
08_03_cmd_references.py — 성단 CMD 거리 맞춤의 참고 자료: 문헌값·소광 지도·PARSEC 등시선 내려받기 (2026-10-12)

[[08_02_cmd_photometry]] 다음, R 맞춤([[cmd_fit]], Code/R/cmd_fit.R) 전에 돌린다. 숫자 계산(맞춤·통계)은 하지 않고 모으기만 한다.

모으는 것(성단마다, output/cmd/cmd_references.csv)
  위치        SIMBAD 좌표
  HR23        Hunt & Reffert 2023 (J/A+A/673/A114/clusters): dist16/50/84(Gaia 시차 거리), logAge16/50/84, AV50, MOD50, r50, N
  CG20        Cantat-Gaudin+2020 (J/A+A/640/A1/table1): DistPc, AgeNN, AVNN, DMNN (HR23 에 없는 성단 확인용)
  Dias21      Dias+2021 (J/MNRAS/504/356/table12): [Fe/H], logage, Av, Dist (금속량 사전값)
  Harris      Harris 1996 목록 VizieR VII/202 (구상성단): [Fe/H], E(B−V), (m−M)V, V(HB), Rsun
  BV21        Baumgardt & Vasiliev 2021 (MNRAS 505, 5957) Gaia EDR3+HST 기반 구상성단 거리 R_Sun ± ΔR_Sun (kpc).
              VizieR 에 J/MNRAS/505/5957 표가 없어(2026-10-13 확인: "Table or Catalog not found") Baumgardt 웹 목록
              (people.smp.uq.edu.au/HolgerBaumgardt/globular/orbits_table.txt, 논문 표 1 의 갱신판)을 받아 쓴다.
              먼저 VizieR 를 시도하고 안 되면 웹 목록 — 출처는 BV21_src 열에 남긴다. 캐시 output/cmd/bv21_orbits_table.txt.
  SFD/SF11    IRSA DUST 서비스(성단 중심 화소값): E(B−V)_SFD, E(B−V)_SF11(=0.86×SFD). 시선 전체 적분값 →
              가까운 성단에는 상한
  Bayestar19  Green+2019 3차원 지도(적위 > −30°), 문헌 거리(HR23 dist50, 없으면 CG20)에서의 누적 적색화
              (best-fit 과 MCMC 표본 5개의 16/50/84 백분위, 신뢰 거리 범위 안인지). 웹 API(argonaut)가 응답하지 않아
              지도 파일(~/astro_work/_dustmaps/bayestar2019.fits.gz, Harvard Dataverse doi:10.7910/DVN/2EJ9TX, 0.54 GB,
              볼트 밖)을 직접 읽는다. 지도 단위 → E(B−V) = 0.883 × 지도값(B19_to_EBV 열; 원래 지도값 B19_* 도 남김).
              0.883 = Green+2019 식 30 의 E(g−r) = 0.901×지도값 × SF11 표 6 의 E(B−V) = 0.98 E(g−r) (dustmaps 문서
              docs/examples.rst 에서 2026-10-12 확인). SF11 재보정이 이미 들어 있으므로 0.86 을 다시 곱하지 않는다
              — 처음 판(0.884 × 0.86 = 0.760)은 0.86 을 두 번 적용해 약 14% 작았다(논문 작업에서 지적).
등시선(output/cmd/isochrones/, 캐시) — PARSEC v1.2S + COLIBRI (CMD 3.9 웹 서비스), UBVRIJHK(Maíz Apellániz 2006 + Bessell 1990),
  Kroupa IMF, A_V = 0(소광은 R 에서 적용).
  [M/H]: 구상성단 = Harris [Fe/H] + 0.21([α/Fe]=+0.3, Salaris+1993 식), 산개성단 = Dias21 [Fe/H] 있으면 그것, 없으면 0.0.
  나이 격자: HR23 logAge50(없으면 Dias21·CG20) ± 0.5 dex, 0.05 dex 간격(6.6~10.13 안). 사전값이 없으면 7.0~10.1, 0.1 간격.
           구상성단 9.90~10.13.

  ※ stev.oapd.inaf.it 는 중간 인증서를 보내지 않아 기본 CA 로는 TLS 검증이 실패한다(2026-10-12). 서버 인증서의
    AIA 주소에서 받은 ZeroSSL 중간 인증서(Code/certs/zerossl_rsa_dv_ca2.pem)를 시스템 CA 와 함께 써서 검증한다
    (검증을 끄지 않음).

사용 예
  python Code/08_03_cmd_references.py            # 모든 성단(output/cmd/cmd_job_plan.csv 기준)
  python Code/08_03_cmd_references.py --refresh  # 캐시 무시
"""
import argparse
import importlib.util
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from config import get_basedir  # noqa: E402
import paths  # noqa: E402  (repository folders / 저장소 폴더)

GLOBULAR = {"M13": "NGC 6205", "M3": "NGC 5272"}
SALARIS_ALPHA = 0.21          # log10(0.638·10^0.3 + 0.362)
B19_TO_EBV = 0.883            # dustmaps 문서(examples.rst): E(B−V) = 0.883 × Bayestar19 (Green+2019 식 30 × SF11 표 6; SF11 재보정 포함)
CERT = HERE / "certs" / "zerossl_rsa_dv_ca2.pem"
PARSEC_URL = "https://stev.oapd.inaf.it/cgi-bin/cmd_3.9"


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def ca_bundle(tmpdir):
    """시스템 CA + ZeroSSL 중간 인증서(없으면 서버 인증서의 AIA 주소에서 받아 저장)."""
    CERT.parent.mkdir(exist_ok=True)
    if not CERT.exists():
        der = tmpdir / "zs.der"
        subprocess.run(["curl", "-s", "-m", "60", "http://crt.sectigo.com/ZeroSSLRSADVSSLCA2.crt", "-o", str(der)], check=True)
        subprocess.run(["openssl", "x509", "-inform", "der", "-in", str(der), "-out", str(CERT)], check=True)
    sys_ca = next((p for p in ["/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt"] if Path(p).exists()), None)
    b = tmpdir / "ca_bundle.pem"
    b.write_text((Path(sys_ca).read_text() if sys_ca else "") + CERT.read_text())
    return b


def vz(cat, **cons):
    from astroquery.vizier import Vizier
    v = Vizier(columns=["**"], row_limit=-1)
    v.TIMEOUT = 300
    r = v.query_constraints(catalog=cat, **cons)
    return r[0].to_pandas() if len(r) else pd.DataFrame()


BV21_URL = "https://people.smp.uq.edu.au/HolgerBaumgardt/globular/orbits_table.txt"


def bv21(name, cache, log):
    """Baumgardt & Vasiliev 2021 구상성단 거리(kpc). name 예: 'NGC 5272'. 반환 dict(BV21_Rsun_kpc, e_BV21_Rsun_kpc, BV21_src)."""
    key = name.replace(" ", "_")
    try:   # 1) VizieR(표가 올라오면 자동으로 이쪽을 씀)
        t = vz("J/MNRAS/505/5957")
        if len(t):
            col = next((c for c in t.columns if c.lower() in ("name", "cluster")), None)
            dcol = next((c for c in t.columns if c.lower().replace("_", "") in ("rsun", "dist", "distance")), None)
            ecol = next((c for c in t.columns if c.lower().replace("_", "") in ("ersun", "edist", "drsun")), None)
            hit = t[t[col].astype(str).str.replace(" ", "_") == key] if col else t.iloc[0:0]
            if len(hit) and dcol:
                return dict(BV21_Rsun_kpc=float(hit[dcol].iloc[0]), e_BV21_Rsun_kpc=float(hit[ecol].iloc[0]) if ecol else np.nan,
                            BV21_src="VizieR J/MNRAS/505/5957")
    except Exception as e:
        log(f"   BV21 VizieR 없음/실패({type(e).__name__}) → 웹 목록")
    if not cache.exists():   # 2) Baumgardt 웹 목록
        subprocess.run(["curl", "-sL", "-m", "120", BV21_URL, "-o", str(cache)], check=True)
    for line in cache.read_text(encoding="utf-8", errors="replace").splitlines():
        el = line.split()
        if len(el) > 7 and el[0] == key:
            return dict(BV21_Rsun_kpc=float(el[5]), e_BV21_Rsun_kpc=float(el[6]),
                        BV21_src="Baumgardt 웹 목록 orbits_table.txt (BV21 표 1 갱신판; VizieR 표 없음)")
    return dict(BV21_src="없음")


def vz_cone(cat, coord, rad_deg):
    from astroquery.vizier import Vizier
    import astropy.units as u
    v = Vizier(columns=["**", "_r"], row_limit=-1)
    v.TIMEOUT = 300
    r = v.query_region(coord, radius=rad_deg * u.deg, catalog=cat)
    return r[0].to_pandas() if len(r) else pd.DataFrame()


def irsa_dust(ra, dec):
    import urllib.request
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={ra:.5f}+{dec:+.5f}+equ+j2000&regSize=2.0"
    txt = urllib.request.urlopen(url, timeout=120).read().decode()
    txt = re.sub(r"\s+", " ", txt)
    def get(tag):
        m = re.search(rf"<{tag}>\s*([0-9.]+)\s*\(mag\)", txt)
        return float(m.group(1)) if m else np.nan
    return dict(EBV_SFD=get("refPixelValueSFD"), EBV_SF11=get("refPixelValueSandF"),
                EBV_SFD_mean=get("meanValueSFD"), EBV_SF11_mean=get("meanValueSandF"))


B19_FILE = Path.home() / "astro_work" / "_dustmaps" / "bayestar2019.fits.gz"
B19_URL = "https://dataverse.harvard.edu/api/access/datafile/3424708"   # Green+2019, doi:10.7910/DVN/2EJ9TX
B19_DM = np.linspace(4.0, 19.0, 120)


def bayestar_rows(targets, cache, log, path=B19_FILE):
    """Bayestar19 지도 파일(FITS, HEALPix NEST, 행마다 NSIDE·화소·거리 모듈러스 120칸 E)에서 필요한 화소만 뽑는다.
    파일(압축 0.54 GB, 풀면 12 GB)을 풀지 않고 gzip 으로 흘려 읽으며 앞 12바이트(NSIDE, HEALPIX_INDEX)만 보고 고른다.
    targets: {이름: (l, b)}. 결과는 cache(CSV)에 남겨 다음에는 다시 읽지 않는다.
    argonaut.skymaps.info 웹 API 는 2026-10-12 응답이 없어 지도 파일을 직접 쓴다(dustmaps 패키지 없이)."""
    import gzip
    import struct
    from astropy_healpix import HEALPix
    from astropy.coordinates import Galactic
    import astropy.units as u
    if cache.exists():
        df = pd.read_csv(cache)
        if set(targets) <= set(df["cluster"]):
            return df
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        log(f"   Bayestar19 지도 내려받기(0.54 GB) → {path}")
        subprocess.run(["curl", "-sL", "-m", "3600", "-o", str(path), B19_URL], check=True)
    want = {}
    for name, (l, b) in targets.items():
        for k in range(6, 12):
            nside = 2 ** k
            hp = HEALPix(nside=nside, order="nested", frame=Galactic())
            idx = int(hp.lonlat_to_healpix(l * u.deg, b * u.deg))
            want.setdefault((nside, idx), []).append(name)
    rowlen, off = 2913, 8640
    found = []
    with gzip.open(path, "rb") as fh:
        fh.read(off)
        chunk_rows = 20000
        while True:
            buf = fh.read(rowlen * chunk_rows)
            if not buf:
                break
            n = len(buf) // rowlen
            for r in range(n):
                o = r * rowlen
                nside, idx = struct.unpack(">iq", buf[o:o + 12])
                if (nside, idx) in want:
                    conv = buf[o + 12]
                    dmin, dmax = struct.unpack(">ff", buf[o + 13:o + 21])
                    best = np.frombuffer(buf[o + 33:o + 33 + 480], dtype=">f4").astype(float)
                    samp = np.frombuffer(buf[o + 513:o + 513 + 2400], dtype=">f4").astype(float).reshape(5, 120)
                    for name in want[(nside, idx)]:
                        found.append(dict(cluster=name, nside=nside, healpix=idx, converged=int(conv), dm_min=dmin, dm_max=dmax,
                                          best=json.dumps(best.round(4).tolist()), samples=json.dumps(samp.round(4).tolist())))
    df = pd.DataFrame(found)
    df.to_csv(cache, index=False)
    log(f"   Bayestar19 화소 {len(df)}개 뽑음")
    return df


def bayestar(row_df, name, dist_pc):
    """뽑은 화소에서 거리 dist_pc 의 누적 적색화(지도 단위)와 E(B−V)(×0.883)."""
    if row_df is None or row_df.empty or not np.isfinite(dist_pc):
        return {}
    r = row_df[row_df["cluster"] == name]
    if r.empty:
        return dict(B19_note="지도 범위 밖")
    r = r.iloc[0]
    mu = 5 * np.log10(dist_pc) - 5
    best = np.array(json.loads(r["best"]))
    samp = np.array(json.loads(r["samples"]))
    vb = float(np.interp(mu, B19_DM, best))
    vs = np.array([np.interp(mu, B19_DM, s) for s in samp])
    out = dict(B19_best=vb, B19_p16=float(np.percentile(vs, 16)), B19_p50=float(np.median(vs)),
               B19_p84=float(np.percentile(vs, 84)), B19_converged=bool(r["converged"]),
               B19_dm_reliable=f"{r['dm_min']:.2f}–{r['dm_max']:.2f}", B19_distmod_used=float(mu),
               B19_in_reliable=bool(r["dm_min"] <= mu <= r["dm_max"]), B19_nside=int(r["nside"]))
    for k in ("p16", "p50", "p84"):
        out[f"EBV_B19_{k}"] = out[f"B19_{k}"] * B19_TO_EBV
    return out


def parsec(mh, lo, hi, step, outdir, bundle, log, refresh=False):
    f = outdir / f"parsec_MH{mh:+.2f}_lage{lo:.2f}-{hi:.2f}_d{step:.3f}.dat"
    if f.exists() and not refresh and f.stat().st_size > 10000:
        return f
    args = dict(cmd_version="3.9", track_parsec="parsec_CAF09_v1.2S", track_colibri="parsec_CAF09_v1.2S_S_LMC_08_web",
                track_postagb="no", n_inTPC="10", eta_reimers="0.2", kind_interp="1", kind_postagb="-1",
                photsys_file="YBC_tab_mag_odfnew/tab_mag_ubvrijhk.dat", photsys_version="YBCnewVega",
                dust_sourceM="dpmod60alox40", dust_sourceC="AMCSIC15", kind_mag="2", kind_dust="0",
                extinction_av="0.0", extinction_coeff="constant", extinction_curve="cardelli", kind_LPV="4",
                imf_file="tab_imf/imf_kroupa_orig.dat", isoc_isagelog="1", isoc_lagelow=f"{lo:.3f}",
                isoc_lageupp=f"{hi:.3f}", isoc_dlage=f"{step:.3f}", isoc_ismetlog="1", isoc_metlow=f"{mh:.3f}",
                isoc_metupp=f"{mh:.3f}", isoc_dmet="0.0", output_kind="0", output_evstage="1",
                track_omegai="0.00", submit_form="Submit")
    cmd = ["curl", "-sS", "-m", "600", "--cacert", str(bundle), PARSEC_URL]
    for k, v in args.items():
        cmd += ["-F", f"{k}={v}"]
    for k in range(3):
        r = subprocess.run(cmd, capture_output=True, text=True)
        m = re.search(r"href=\.\./tmp/(output\d+\.dat)", r.stdout)
        if m:
            subprocess.run(["curl", "-sS", "-m", "600", "--cacert", str(bundle),
                            f"https://stev.oapd.inaf.it/tmp/{m.group(1)}", "-o", str(f)], check=True)
            log(f"   PARSEC [M/H]={mh:+.2f} logAge {lo:.2f}–{hi:.2f}/{step}: {f.name}")
            return f
        log(f"   PARSEC 요청 실패 {k + 1}/3: {r.stderr[-200:]} {r.stdout[-300:]}")
        time.sleep(20)
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(description="CMD 거리 맞춤 참고 자료(문헌·소광 지도·PARSEC 등시선)")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--mh-shift", type=float, default=0.0, help="민감도 시험: 채택 [M/H] 에 더할 값(dex)")
    ap.add_argument("--age-halfwidth", type=float, default=0.5, help="산개성단 나이 격자 반폭(dex, 기본 ±0.5)")
    ap.add_argument("--gc-age-lo", type=float, default=9.90, help="구상성단 나이 격자 하한(log yr, 기본 9.90)")
    ap.add_argument("--suffix", default="", help="출력 이름 꼬리(cmd_references<꼬리>.csv) — 민감도 시험용")
    ap.add_argument("--basedir", default=None)
    args = ap.parse_args(argv)
    base = get_basedir(args.basedir)
    out = paths.OUTPUT_DIR / "cmd"
    iso_dir = out / "isochrones"
    iso_dir.mkdir(parents=True, exist_ok=True)
    tmp = Path.home() / "astro_work" / "_tmp_cmd"
    tmp.mkdir(parents=True, exist_ok=True)
    bundle = ca_bundle(tmp)
    log = print
    M01 = _load("m0801", "08_01_cmd_reduce.py")
    M02 = _load("m0802", "08_02_cmd_photometry.py")
    plan = pd.read_csv(out / "cmd_job_plan.csv")
    rows, rows_b19 = [], []
    for obj in sorted(plan["cluster"].unique()):
        log(f"== {obj}")
        c = M01.simbad_coord(obj)
        row = dict(cluster=obj, ra=c.ra.deg, dec=c.dec.deg, l=c.galactic.l.deg, b=c.galactic.b.deg,
                   kind="globular" if obj in GLOBULAR else "open", hr23_name=M02.hr23_name(obj))
        h = vz("J/A+A/673/A114/clusters", Name=row["hr23_name"])
        if len(h):
            h = h.iloc[0]
            for k in ("dist16", "dist50", "dist84", "logAge16", "logAge50", "logAge84", "AV16", "AV50", "AV84",
                      "MOD50", "r50", "N", "Plx", "Type"):
                row[f"HR23_{k}"] = h.get(k)
        cg = vz_cone("J/A+A/640/A1/table1", c, 0.2)
        if len(cg):
            cg = cg.sort_values("_r").iloc[0]
            row.update(CG20_name=cg["Cluster"], CG20_DistPc=cg.get("DistPc"), CG20_AgeNN=cg.get("AgeNN"),
                       CG20_AVNN=cg.get("AVNN"), CG20_DMNN=cg.get("DMNN"))
        dd = vz_cone("J/MNRAS/504/356/table12", c, 0.2)
        if len(dd):
            dd = dd.sort_values("_r").iloc[0]
            row.update(Dias21_name=dd["Cluster"], Dias21_FeH=dd.get("[Fe/H]"), Dias21_eFeH=dd.get("e_[Fe/H]"),
                       Dias21_logage=dd.get("logage"), Dias21_Av=dd.get("Av"), Dias21_Dist=dd.get("Dist"))
        if obj in GLOBULAR:
            hh = vz("VII/202/catalog", ID=GLOBULAR[obj])
            if len(hh):
                hh = hh.iloc[0]
                row.update(Harris_FeH=hh["[Fe/H]"], Harris_EBV=hh["E(B-V)"], Harris_mMV=hh["(m-M)V"],
                           Harris_Rsun_kpc=hh["Rsun"], Harris_VHB=hh["V(HB)"])
            row.update(bv21(GLOBULAR[obj], out / "bv21_orbits_table.txt", log))
            log(f"   BV21 {GLOBULAR[obj]}: {row.get('BV21_Rsun_kpc')} ± {row.get('e_BV21_Rsun_kpc')} kpc ({row.get('BV21_src')})")
        try:
            row.update(irsa_dust(row["ra"], row["dec"]))
        except Exception as e:
            row["dust_note"] = f"IRSA 실패 {e}"
        dist_lit = row.get("HR23_dist50")
        if dist_lit is None or not np.isfinite(dist_lit):
            dist_lit = row.get("CG20_DistPc", np.nan)
        row["dist_for_3d"] = dist_lit
        rows_b19.append((obj, row))
        # 등시선
        if obj in GLOBULAR and np.isfinite(row.get("Harris_FeH", np.nan)):
            mh, mh_src = row["Harris_FeH"] + SALARIS_ALPHA, f"Harris [Fe/H] {row['Harris_FeH']:+.2f} + {SALARIS_ALPHA}(α)"
            lo, hi, st = args.gc_age_lo, 10.13, 0.023
        else:
            feh = row.get("Dias21_FeH", np.nan)
            mh, mh_src = (feh, "Dias+2021") if feh is not None and np.isfinite(feh) else (0.0, "가정(태양 금속량, 문헌값 없음)")
            age0 = next((v for v in (row.get("HR23_logAge50"), row.get("Dias21_logage"), row.get("CG20_AgeNN"))
                         if v is not None and np.isfinite(v)), None)
            if age0 is None:
                lo, hi, st = 7.0, 10.1, 0.1
            else:
                hw = args.age_halfwidth
                lo, hi, st = max(6.6, round(age0 - hw, 2)), min(10.13, round(age0 + hw, 2)), 0.05
        mh = float(np.clip(round((mh + args.mh_shift) / 0.05) * 0.05, -2.19, 0.6))
        f = parsec(mh, lo, hi, st, iso_dir, bundle, log, args.refresh)
        row.update(iso_MH=mh, iso_MH_src=mh_src, iso_lage_lo=lo, iso_lage_hi=hi, iso_dlage=st,
                   iso_file=f.relative_to(paths.REPO_ROOT).as_posix() if f else "")
        rows.append(row)
    # Bayestar19(적위 > −30°): 지도 파일에서 한 번에 뽑음
    tg = {o: (r["l"], r["b"]) for o, r in rows_b19 if r["dec"] > -30}
    try:
        b19 = bayestar_rows(tg, out / "bayestar19_pixels.csv", log)
    except Exception as e:
        log(f"   Bayestar19 실패: {e}")
        b19 = None
    for o, r in rows_b19:
        d = r.get("dist_for_3d")
        r.update(bayestar(b19, o, float(d) if d is not None else np.nan))
    df = pd.DataFrame(rows)
    df["B19_to_EBV"] = B19_TO_EBV
    df.to_csv(out / f"cmd_references{args.suffix}.csv", index=False)
    log(f"→ {out / f'cmd_references{args.suffix}.csv'} ({len(df)}성단)")


if __name__ == "__main__":
    main()
