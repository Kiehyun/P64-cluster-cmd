"""
_astro_utilities.py — folder names and instrument tables (excerpt for this repository)
                      폴더 이름 상수와 장비 제원표(이 저장소용 발췌)

English
-------
The observatory's _astro_utilities.py is a large collection of helpers. The cluster CMD
pipeline needs only two parts of it, copied here unchanged:
  * folder-name constants (A3_CCD_obs_raw, master_files, ...) used by _calib_select.py
  * CCDDIC / OPTICDIC (pixel size, focal length, ...) read from instruments.toml; 06_01 uses
    them for the pixel scale of a frame without WCS.
The observing-site block was left out (no script here uses it).

한국어
------
관측소 공용 모듈 가운데 CMD 파이프라인이 쓰는 두 부분만 그대로 옮겼다: 폴더 이름 상수,
instruments.toml 에서 읽는 카메라·광학계 제원(CCDDIC·OPTICDIC). 관측지 좌표 부분은 쓰지 않아 뺐다.
"""
from pathlib import Path

CCD_obs_raw_dir = "A3_CCD_obs_raw"
CCD_NEW_dir = "A1_CCD_new_files"
CCD_NEWUP_dir = "A2_CCD_newUpdated_files"
CCD_duplicate_dir = "A4_CCD_duplicate_files"

bad_fits_dir = "Bad_fits"
master_dir = "master_files"
master_dir_ys = "master_files_ys"
reduced_dir = "reduced"
reduced_dir2 = "reduced2"
reduced_nightsky_dir = "reduced_nightsky"
solved_dir = "solved"
solved_dir2 = "solved2"
DAOfinder_result_dir = "DAOfinder_result"
IRAFfinder_result_dir = "IRAFfinder_result"
APh_result_dir = "APh_result"
Asteroid_result_dir = "Asteroid_result"
Asteroid_diff_Phot_dir = "Asteroid_diff_Phot"
Inst_Mag_dir = "Inst_Mag_result"
Diff_Phot_dir = "Diff_Phot_result"
Exoplanet_diff_Phot_dir = "Exoplanet_diff_Phot"
Bad_fits_dir = "Bad_fits"

master_file_dir = 'master_file_Python/'
processing_dir = 'processing_Python/'
integration_dir = 'integration_Python/'
alignment_dir = 'alignment_Python/'

#######################################################
# OBS instruments information
#######################################################
# 관측지/카메라/광학계 제원은 코드가 아니라 별도 데이터 파일(instruments.toml)에
# 두고 여기서 읽어 들인다. 기존과 동일한 이름/구조(CCDDIC, OPTICDIC)로
# 노출하므로 _astro_utilities.CCDDIC 등을 쓰던 코드는 그대로 동작한다.
# 장비를 추가/수정할 때는 instruments.toml 만 고치면 되고 코드는 건드릴 필요가 없다.
import tomllib as _tomllib

_INSTRUMENTS_PATH = Path(__file__).with_name("instruments.toml")
try:
    with open(_INSTRUMENTS_PATH, "rb") as _f:
        _INSTRUMENTS = _tomllib.load(_f)
except FileNotFoundError as _e:
    raise FileNotFoundError(
        f"장비 제원 파일을 찾을 수 없습니다: {_INSTRUMENTS_PATH}\n"
        f"  instruments.toml 이 _astro_utilities.py 와 같은 폴더에 있어야 합니다."
    ) from _e

# 카메라 제원. RESOLUTION 은 기존 코드 호환을 위해 리스트→튜플로 되돌린다.
CCDDIC = {}
for _name, _spec in _INSTRUMENTS.get("ccd", {}).items():
    _spec = dict(_spec)
    if "RESOLUTION" in _spec:
        _spec["RESOLUTION"] = tuple(_spec["RESOLUTION"])
    CCDDIC[_name] = _spec

# 카메라 개체 태그(예: 'STF-8300M-SN1709', instruments.toml [cameras]/[[camera_history]])로
# 조회해도 모델 제원이 나오도록 같은 사양을 태그 이름으로도 등록한다.
for _cam in list(_INSTRUMENTS.get("cameras", {}).values()) + list(_INSTRUMENTS.get("camera_history", [])):
    if _cam.get("model") in CCDDIC and _cam.get("tag"):
        CCDDIC.setdefault(_cam["tag"], CCDDIC[_cam["model"]])

# 광학계 제원 (APATURE[mm], FOCALLEN[mm])
OPTICDIC = {_name: dict(_spec)
            for _name, _spec in _INSTRUMENTS.get("optic", {}).items()}

# 파일명 생성용 헤더 키 순서 (장비 제원은 아니지만 instruments.toml 에서 함께 관리)
fnameKEYs = list(_INSTRUMENTS.get("filename", {}).get("keys", []))
