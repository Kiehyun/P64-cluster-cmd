# =============================================================================
# 08_04_cmd_diagnostics.py — per-job diagnostics: camera gain setting, QC rejections, stack make-up
#                            작업별 진단: 카메라 이득 설정·QC 제외 내역·스택 구성
#
# English
#   Paper: Section III.3 (gain 350 night, V 120 s rejected), Table 2 notes.
#   In   : output/cmd/cmd_job_plan.csv; <data root>/C5-CMD/_cmd/<job>/04_qc, 05_stack; raw FITS headers
#   Out  : <data root>/C5-CMD/_cmd/<job>/06_phot/diagnostics.json;
#          output/cmd/cmd_job_diagnostics.csv (shipped: results/cmd_job_diagnostics.csv)
#   Run  : python code/08_04_cmd_diagnostics.py --basedir <data root>
#          then  python code/08_02_cmd_photometry.py --summarize-only --basedir <data root>
#   Public version: only paths and this header changed.
#
# 한국어
#   논문 Ⅲ장 3절(이득 350 밤에 V 120 s 가 QC 로 빠짐)과 표 2 주석의 근거. 경로와 이 주석만 바꿨다.
# =============================================================================
"""
08_04_cmd_diagnostics.py — 성단 CMD 작업별 진단 기록(카메라 이득 설정·QC 제외 내역·스택 구성) (2026-10-12)

모의 심사(paper_03) 요청: 논문이 "2024-12-23 R1 밤은 GAIN 350 이었고 그 밤 V 120 s 는 하늘 > 포화 50% QC 로 모두
빠졌다", "M67 GSON300 작업은 V 정렬 실패로 스택이 손상됐다"처럼 원인을 정확히 쓸 수 있도록 작업마다 다음을 남긴다.
  - 카메라 설정: 밤·필터·노출별 헤더 GAIN(ZWO 정수 이득 설정 등)·EGAIN(e-/ADU)·OFFSET — A3 원본 헤더를 읽기만 한다
  - QC: 필터·노출별 프레임 수, 통과 수, 제외 사유별 수(하늘 밝음·냉각 꺼짐·다른 지향·FWHM·타원율·별 신호 등)
  - 스택: 필터별 QC 통과 → 정렬 성공·WCS 재투영·정렬 실패 → 결합 장수, 스택 FWHM(08_02), 표준화 실패 사유
출력: C5-CMD/_cmd/<작업>/06_phot/diagnostics.json (08_02 summarize 가 cmd_jobs.csv 열로 펼침),
      output/cmd/cmd_job_diagnostics.csv (필터·노출 단위 긴 표).
대상: 현재 계획(output/cmd/cmd_job_plan.csv)의 작업.

사용: python Code/08_04_cmd_diagnostics.py  (그다음 08_02 의 summarize 를 다시: python Code/08_02_cmd_photometry.py --summarize-only)
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from config import get_basedir  # noqa: E402
import paths  # noqa: E402  (repository folders / 저장소 폴더)

REASONS = [("하늘 밝음", "sky_bright"), ("냉각 꺼짐", "cooling_off"), ("다른 지향", "pointing"), ("FWHM", "fwhm"),
           ("타원율", "ellipticity"), ("별 신호", "transparency"), ("배경/초", "background"), ("별 부족", "few_stars"),
           ("별 측정 실패", "measure_fail")]


def reason_keys(txt):
    txt = str(txt or "")
    return [k for pat, k in REASONS if pat in txt]


def header_settings(base, job, q):
    """밤·필터·노출 묶음마다 A3 원본 헤더 하나에서 GAIN·EGAIN·OFFSET 을 읽는다(같은 묶음은 같은 설정이라고 보고 첫 장만)."""
    out = []
    srcs = {Path(s).name: s for s in job["sources"]}
    for (night, f, t), g in q.groupby(["night", "filter", "exptime"]):
        name = Path(g["src"].iloc[0]).name
        a3 = base / srcs.get(night, "") / name if night in srcs else None
        rec = dict(night=night, filter=f, exptime=t, frame=name)
        try:
            h = fits.getheader(a3)
            for k in ("GAIN", "EGAIN", "OFFSET", "CCD-TEMP", "SET-TEMP", "XBINNING"):
                rec[k] = h.get(k)
        except Exception as e:
            rec["header_error"] = f"{type(e).__name__}"
        out.append(rec)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="CMD 작업별 진단(이득 설정·QC 제외·스택 구성)")
    ap.add_argument("--basedir", default=None)
    args = ap.parse_args(argv)
    base = get_basedir(args.basedir)
    plan = pd.read_csv(paths.OUTPUT_DIR / "cmd" / "cmd_job_plan.csv")
    rows = []
    for jn in plan["job"]:
        d = base / "C5-CMD" / "_cmd" / jn
        try:
            job = json.loads((d / "job.json").read_text(encoding="utf-8"))
            q = pd.read_csv(d / "04_qc" / "qc.csv")
        except Exception as e:
            print(f"{jn}: 입력 없음 {e}")
            continue
        q = q[q["filter"].isin(["B", "V"])].copy()
        q["key"] = q["file"].map(lambda p: Path(p).name)
        rep = pd.read_csv(d / "05_stack" / "align_report.csv") if (d / "05_stack" / "align_report.csv").exists() else pd.DataFrame()
        if len(rep):
            rep["key"] = rep["file"].map(lambda p: Path(p).name)
            st = dict(zip(rep["key"], rep["status"].astype(str)))
        else:
            st = {}
        q["stack_status"] = q["key"].map(lambda k: st.get(k, ""))
        hs = header_settings(base, job, q)
        hs_df = pd.DataFrame(hs)
        diag = dict(job=jn)
        # 이득 설정 요약: "밤 YYYY-MM-DD: GAIN g (EGAIN e)" — 밤마다 한 값이면 하나로
        parts = []
        for night, g in hs_df.groupby("night"):
            gains = sorted({str(v) for v in g.get("GAIN", pd.Series(dtype=object)).dropna()})
            egs = sorted({f"{float(v):.4g}" for v in g.get("EGAIN", pd.Series(dtype=object)).dropna()
                          if str(v).replace('.', '', 1).replace('-', '', 1).isdigit() or isinstance(v, (int, float))})
            date = re.search(r"\d{4}-\d{2}-\d{2}", night)
            parts.append(f"{date.group(0) if date else night}: GAIN {'/'.join(gains) or '?'} (EGAIN {'/'.join(egs) or '?'})")
        diag["gain_settings"] = "; ".join(parts)
        # QC 와 스택 구성(필터·노출별)
        qc_parts, stack_parts = [], []
        for (f, t), g in q.groupby(["filter", "exptime"]):
            acc = int(g["accepted"].sum())
            rk = {}
            for r in g.loc[~g["accepted"], "reject"]:
                for k in reason_keys(r):
                    rk[k] = rk.get(k, 0) + 1
            stacked = int(((g["stack_status"] != "") & ~g["stack_status"].str.startswith("정렬 실패") & g["accepted"]).sum())
            alfail = int(g["stack_status"].str.startswith("정렬 실패").sum())
            reproj = int(g["stack_status"].str.startswith("WCS").sum())
            gains = hs_df[(hs_df["filter"] == f) & (hs_df["exptime"] == t)]
            rows.append(dict(job=jn, filter=f, exptime=t, n_frames=len(g), n_qc_pass=acc, n_stacked=stacked,
                             n_align_fail=alfail, n_wcs_reproj=reproj,
                             **{f"rej_{k}": rk.get(k, 0) for _, k in REASONS},
                             gain=";".join(sorted({str(v) for v in gains.get("GAIN", pd.Series(dtype=object)).dropna()})),
                             egain=";".join(sorted({str(v) for v in gains.get("EGAIN", pd.Series(dtype=object)).dropna()}))))
            rej = ", ".join(f"{k} {v}" for k, v in rk.items())
            qc_parts.append(f"{f}{t:g}s {acc}/{len(g)}" + (f" [{rej}]" if rej else ""))
            stack_parts.append(f"{f}{t:g}s {stacked}" + (f"(정렬 실패 {alfail})" if alfail else ""))
            diag[f"n_sky_reject_{f}"] = diag.get(f"n_sky_reject_{f}", 0) + rk.get("sky_bright", 0)
            diag[f"n_align_fail_{f}"] = diag.get(f"n_align_fail_{f}", 0) + alfail
        diag["qc_by_exposure"] = "; ".join(qc_parts)
        diag["stack_by_exposure"] = "; ".join(stack_parts)
        sj = d / "06_phot" / "std_fit.json"
        stf = json.loads(sj.read_text(encoding="utf-8")) if sj.exists() else {}
        for f in ("B", "V"):
            gq = q[q["filter"] == f]
            diag[f"n_qc_pass_{f}"] = int(gq["accepted"].sum())
            diag[f"n_stacked_{f}"] = int(((gq["stack_status"] != "") & ~gq["stack_status"].str.startswith("정렬 실패")
                                          & gq["accepted"]).sum())
        # 스택 진단 문장(표준화 실패 작업의 원인 기록용)
        fwb, fwv = stf.get("fwhm_B_px"), stf.get("fwhm_V_px")
        msg = []
        for f in ("B", "V"):
            if diag.get(f"n_align_fail_{f}"):
                msg.append(f"{f}: QC 통과 {diag[f'n_qc_pass_{f}']}장 중 정렬 실패 {diag[f'n_align_fail_{f}']}장 → 스택 {diag[f'n_stacked_{f}']}장")
        if fwb and fwv and max(fwb, fwv) / max(min(fwb, fwv), 1e-6) > 2.5:
            msg.append(f"스택 FWHM 비정상(B {fwb:.2f}·V {fwv:.2f} px)")
        if diag.get("n_sky_reject_V") or diag.get("n_sky_reject_B"):
            msg.append(f"하늘 > 포화 50% QC 제외 B {diag.get('n_sky_reject_B', 0)}·V {diag.get('n_sky_reject_V', 0)}장")
        diag["stack_diag"] = "; ".join(msg)
        (d / "06_phot").mkdir(exist_ok=True)
        (d / "06_phot" / "diagnostics.json").write_text(json.dumps(dict(diag, headers=hs), ensure_ascii=False, indent=1,
                                                                   default=str), encoding="utf-8")
        print(f"{jn}: {diag['gain_settings']} | {diag['stack_diag']}")
    out = paths.OUTPUT_DIR / "cmd" / "cmd_job_diagnostics.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"→ {out} ({len(rows)}행)")


if __name__ == "__main__":
    main()
