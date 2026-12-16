# P64 cluster CMDs — pipeline, results and figures

Code and processed results for the paper

> **Open-Cluster Color–Magnitude Diagrams from Urban School-Observatory *B*, *V* Photometry Standardized with Gaia Synthetic Photometry: Distance Validation and a Distance-Feasibility Verdict**
> (Gaia 기준으로 표준화한 도심 학교 천문대 *B*, *V* 측광의 산개성단 색-등급도: 거리 검증과 추정 가능성 판정)
> *Journal of the Korean Earth Science Society* (submitted, 2026).

The data are *B* and *V* frames of 18 star clusters taken in 2024–2025 at an urban school observatory in Suwon, Korea (MPC code P64), with a 0.3 m (GSON300) and a 0.6 m (RiLA600) telescope and three camera models. One cluster observed with one telescope–camera combination is an **observation set** ("job" in the code; 31 sets). For every set the pipeline makes linear stacks, measures aperture and PSF photometry, standardizes it with Gaia DR3 synthetic *B*, *V* photometry of the field stars, fits PARSEC isochrones to Gaia-selected members, adopts a reddening, derives the distance and gives a **feasibility verdict** (GOOD / MARGINAL / NOT POSSIBLE — "feasible / marginal / not feasible" in the paper) that does not use the fitted distance.

**Another school observatory can use the verdict criteria as a checklist before observing, and run the same steps on its own frames.** Only the instrument tables (`code/instruments.toml`) and the target list have to change.

한국어 설명은 [아래](#한국어-안내)에 있습니다.

---

## 1. What is in this repository

| Folder / file | Contents |
|---|---|
| `code/` | Python pipeline `08_01` … `08_04` and the shell driver `08_00_cmd_pipeline.sh`; shared modules (`06_01_deepsky_process.py`, `_calib_select.py`, `_fits_naming.py`, `_local_work.py`, `_astro_utilities.py`, `config.py`, `paths.py`, `_Python_utilities.py`); instrument tables `instruments.toml` |
| `code/R/` | `cmd_fit.R` (isochrone fit, reddening, distance, verdict), `cmd_robustness.R` (systematics and sensitivity), `_common.R`, `install_packages.R` |
| `figures/` | Figures of the paper: greyscale print version `F*_bw.png` and colour version `F*_color.png` |
| `figures/scripts/` | `make_tables_numbers.R` (numbers in the text, Tables 1, 2, 4) and `make_figures.R` (figures) |
| `results/` | Processed results behind every table and figure: job and cluster tables (CSV), the 14 PARSEC isochrone files of the baseline fit (`isochrones/`), the run logs of `cmd_fit.R` and `cmd_robustness.R` |
| `results/jobs/<set>/` | Per observation set: `04_qc/qc.csv` (frame quality), `05_stack/align_report.csv` (frames in the stack), `06_phot/cmd_<set>.csv` (one row per star: instrumental and standardized *B*, *V*, flags, Gaia match, membership), `06_phot/std_fit.json` (standardization), `06_phot/diagnostics.json` |
| `requirements.txt`, `environment.yml`, `code/R/install_packages.R` | Software environment (section 3) |

**Not included:** the raw FITS frames and the stacks (several hundred GB). Every script that needs them takes the data root from `--basedir` or the environment variable `ASTRO_DATA_DIR`. Absolute paths of frames inside `qc.csv` and `align_report.csv` are written as `<data root>/...`; no other value was changed. Everything in the paper — numbers, tables and figures — can be made from `results/` alone (section 4).

### Figures and tables of the paper

| Paper | File | Made by | Input in `results/` |
|---|---|---|---|
| Fig. 1 observed CMDs with the fitted isochrone | `figures/F1_cmd_panels_bw.png` | `figures/scripts/make_figures.R` | `cmd_distances.csv`, `cmd_references.csv`, `isochrones/`, `jobs/*/06_phot/cmd_*.csv` |
| Fig. 2 CMD distance vs. literature distance | `figures/F3_distance_bw.png` | `make_figures.R` | `cmd_distances.csv`, `cmd_references.csv`, `paper03_derived.csv` (written by `make_tables_numbers.R`) |
| Fig. 3 fitted vs. independent *E*(*B*−*V*) | `figures/F4_reddening_bw.png` | `make_figures.R` | `cmd_distances.csv`, `cmd_references.csv` |
| Fig. 4 short-exposure stack and saturation limit | `figures/F6_multi_exposure_bw.png` | `make_figures.R` | `cmd_distances.csv`, `jobs/*/06_phot/cmd_*.csv`, `isochrones/` |
| (supplementary) dereddened CMDs; standardization residuals | `figures/F2_dereddened_bw.png`, `figures/F5_std_residuals_bw.png` | `make_figures.R` | as above |
| Table 1 observing systems | — | `figures/scripts/make_tables_numbers.R` → `tab_systems.tex` | `cmd_distances.csv`, `cmd_job_plan.csv`, `jobs/*/04_qc`, `jobs/*/05_stack` |
| Table 2 data, standardization and verdict per set | — | `make_tables_numbers.R` → `tab_obslog.tex` | `cmd_distances.csv`, `cmd_jobs.csv`, `cmd_job_diagnostics.csv`, `jobs/*/04_qc`, `jobs/*/05_stack` |
| Table 3 feasibility criteria | — | thresholds `FEAS` in `code/R/cmd_fit.R` (the table text is in the manuscript) | — |
| Table 4 reddening and distance per cluster | — | `make_tables_numbers.R` → `tab_results.tex` | `cmd_distances.csv`, `cmd_references.csv`, `cmd_distances_systematic.csv` |
| Numbers in the text (`\PV{key}`) | — | `make_tables_numbers.R` → `numbers.tex` | all of the above, `cmd_extinction_rule_comparison.csv`, `cmd_sensitivity.csv`, `cmd_verdict_diagnostics.csv` |

The file names F1–F6 are working names; they do not follow the figure numbers (F2 and F5 were moved out of the paper). Table numbers follow the order of the tables in the manuscript of December 2026.

---

## 2. Pipeline

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 job list | `code/08_01_cmd_reduce.py --plan` | find the raw folders of each cluster; one job per cluster × telescope × camera × binning; nights from 2024-12-01 | `output/cmd/cmd_job_plan.csv` (paper: `results/cmd_job_plan.csv`) |
| 2 reduction | `code/08_01_cmd_reduce.py --all` | copy frames, master bias/dark/flat (B and V flats of the same night; bias/dark nearest in time, flat within 180 days), calibrate, QC per frame, align (astroalign; WCS re-projection as fallback), linear stack per filter, short-exposure stack, saturation map from the raw frames, single-frame photometry | `<data root>/C5-CMD/_cmd/<job>/` (paper: `results/jobs/<job>/04_qc`, `05_stack`) |
| 3 diagnostics | `code/08_04_cmd_diagnostics.py` | camera gain setting per night, QC rejections, stack make-up | `output/cmd/cmd_job_diagnostics.csv`, `<job>/06_phot/diagnostics.json` |
| 4 photometry | `code/08_02_cmd_photometry.py --all` | aperture and ePSF photometry on the stacks, saturation flags, short-stack splice, standardization with Gaia DR3 synthetic JKC *B*, *V* (Montegriffo et al. 2023), Hunt & Reffert (2023) members, aperture/PSF choice per job | `<job>/06_phot/cmd_<job>.csv`, `std_fit.json`, `output/cmd/cmd_jobs.csv` |
| 5 references | `code/08_03_cmd_references.py` | literature values (HR23, CG20, Dias21, Harris, Baumgardt & Vasiliev 2021), SFD/SF11 and Bayestar19 reddening, PARSEC v1.2S isochrones (CMD 3.9) | `output/cmd/cmd_references.csv`, `output/cmd/isochrones/` |
| 6 fit and verdict | `code/R/cmd_fit.R` | isochrone fit ((*m*−*M*)<sub>*V*</sub>, *E*(*B*−*V*), age; bootstrap), reddening adoption, (*m*−*M*)<sub>0</sub> = (*m*−*M*)<sub>*V*</sub> − 3.1 *E*(*B*−*V*), verdict, per-cluster combination | `output/cmd/cmd_distances.csv`, `cmd_distances_cluster.csv`, `output/cmd/figures/` |
| 7 robustness | `code/R/cmd_robustness.R` | extinction-rule comparison, systematic floor, sensitivity to [M/H], *R*<sub>*V*</sub> and the age grid (needs the reference tables of `08_03 --mh-shift ±0.2 --suffix _MHm0.2` / `_MHp0.2` and of `--age-halfwidth ... --suffix _agewide`) | `output/cmd/cmd_*systematic.csv`, `cmd_sensitivity.csv`, `cmd_verdict_*.csv` |
| paper | `figures/scripts/make_tables_numbers.R`, `make_figures.R` | numbers, tables and figures | `output/paper/` |

`code/08_00_cmd_pipeline.sh` runs steps 2–6 in order. Every script starts with a header (English, then Korean) that says what it does, which part of the paper it serves, what it reads and writes, and how to run it; `python <script> --help` lists the options.

**What was changed for the public version.** The scripts are the ones used for the paper. Only the path handling (repository folders through `code/paths.py` and `code/R/_common.R`; the data root through `--basedir` / `ASTRO_DATA_DIR`; ASTAP found on PATH; the Liberation Sans font file taken from the R package *sysfonts* when it is not a system font; the C time locale for reading the date in the isochrone header) and the header comments were changed. `_calib_select.py` is an unchanged excerpt of the observatory's general preprocessing script (its plate-solving part, which uses an online API key, was left out), and `_astro_utilities.py` keeps only the folder names and the instrument tables. No calculation or constant was changed.

---

## 3. Software environment

| | Version tested | Needed for |
|---|---|---|
| R | 4.5.3 (≥ 4.3) | the paper's numbers, tables and figures (`figures/scripts/`), `code/R/` |
| readr 2.2.0, dplyr 1.2.1, tidyr 1.3.2, purrr, stringr, tibble, ggplot2 4.0.5, scales 1.4.0, patchwork 1.3.2, ggrepel 0.9.8, ragg 1.5.2, systemfonts 1.3.4, sysfonts 0.8.9, jsonlite 2.0.0, Rcpp 1.1.2 | see `code/R/install_packages.R` | |
| Python | 3.12 (≥ 3.11) | the pipeline in `code/` (raw frames needed) |
| astropy, astroquery, photutils, numpy, pandas, scipy, sep, astroalign, ccdproc, reproject, astropy-healpix, matplotlib, scikit-image | see `requirements.txt` | |

The paper's pipeline run was made in October 2026 on Ubuntu Linux (photutils 3.0.0, astropy 8.0.0, astroalign 2.6.2, sep 1.4.1, ASTAP 2026.09.19). The public version was checked in December 2026 on Windows 11 (section 4; the Python steps only with `--help`, since they need the raw frames).

```bash
# with conda (Python and R together)
conda env create -f environment.yml
conda activate p64-cluster-cmd

# or: Python with pip, R packages separately
pip install -r requirements.txt
Rscript code/R/install_packages.R
```

### Programs and services outside Python and R

| What | Needed by | Notes |
|---|---|---|
| ASTAP and a star database | `08_01` (only for frames without a WCS) | <https://www.hnsky.org/astap.htm>; `astap` on PATH |
| `rsync` | `08_01` default mode (process a job on a local disk, then copy it to the data root) | give `--no-local` to work in the data root directly (e.g. on Windows) |
| Internet: Gaia DR3 and VizieR (CDS), IRSA dust service, PARSEC CMD 3.9 web form, Harvard Dataverse (Bayestar19 map, 0.54 GB, downloaded once) | `08_02`, `08_03` | free, no account, **no API key** |

---

## 4. Reproduce the numbers, tables and figures (no raw frames needed)

Run from the repository root:

```bash
Rscript figures/scripts/make_tables_numbers.R   # -> output/paper/sub/numbers.tex, tab_systems.tex, tab_obslog.tex, tab_results.tex
Rscript figures/scripts/make_figures.R          # -> output/paper/images/F*_{bw,color}.{png,pdf}
```

Checked on Windows 11 (R 4.5.3) against the files of the manuscript:

- `tab_systems.tex`, `tab_obslog.tex`, `tab_results.tex` and `paper03_derived.csv`: identical.
- `numbers.tex`: all 1,534 values identical except one rounding: `M13-SFD` (SFD reddening of M13, stored as 0.0165) prints as 0.016 on Windows and 0.017 on Linux, because the C libraries round the binary value 0.016500000000000000078 differently. The comment line with the run time and the input-file time differs by design.
- Figures: identical input files and the same content, but not pixel-identical on Windows: the anti-aliasing of text and of semi-transparent points differs between the Linux and Windows builds of the graphics libraries (0.2–9 % of the pixels differ, mostly by a few grey levels at edges).

To re-run the fit itself without raw frames, copy the job and reference tables to the pipeline folder and run `cmd_fit.R`; it then reads the per-set star tables from `results/jobs/`:

```bash
mkdir -p output/cmd && cp results/cmd_jobs.csv results/cmd_references.csv output/cmd/
cp -r results/isochrones output/cmd/
Rscript code/R/cmd_fit.R
```

---

## 5. Running the pipeline at another observatory

1. **Install** the environment (section 3).
2. **Arrange the raw frames** under a data root, by camera and binning, one folder per target and night; calibration frames go under `Cal/` (bias, dark) and `Cal_<telescope>/` (flats):

   ```
   <data root>/A3_CCD_obs_raw/<camera>_<N>bin/LIGHT_<telescope>/<target>_LIGHT_-_<YYYY-MM-DD>_-_<telescope>_<camera>_-_<N>bin/*.fit
   <data root>/A3_CCD_obs_raw/<camera>_<N>bin/Cal/-_BIAS_-_<YYYY-MM>_.../   -_DARK_-_<YYYY-MM>_.../
   <data root>/A3_CCD_obs_raw/<camera>_<N>bin/Cal_<telescope>/-_FLAT_-_<YYYY-MM>_.../
   ```

   Frame names follow `OBJECT_IMAGETYP_FILTER_DATETIME_<exp>sec_OPTIC_CAMERA_<temp>c_<N>bin.fit` (`code/_fits_naming.py`).

   ```bash
   export ASTRO_DATA_DIR=/path/to/data_root          # Windows: set ASTRO_DATA_DIR=D:\data_root
   ```
3. **Describe your instruments** in `code/instruments.toml` (`[ccd.*]`, `[optic.*]`, `[cameras.*]`) and set the targets and the telescope–camera combinations at the top of `code/08_01_cmd_reduce.py` (`CLUSTERS`, `CAMPAIGN`, `NIGHTS_FROM`, `EXCLUDE_JOBS`).
4. **Run** `bash code/08_00_cmd_pipeline.sh --workers 2` (or the steps of section 2 one by one), then `Rscript code/R/cmd_robustness.R` and the two scripts of section 4.

Outputs go to `output/` inside the repository (ignored by git) and to the job folders under the data root.

---

## 6. Personal settings

None. No password, key, address or e-mail is needed or stored; the pipeline uses only public services without an account, so there is no `.env` file.

---

## 7. Notes

- Verdict names: the code and the CSV files use GOOD / MARGINAL / NOT POSSIBLE; the paper writes feasible / marginal / not feasible.
- System IDs of the paper: G1 = GSON300 + SBIG STF-8300M (SN1709), G2 = GSON300 + SBIG STL-11000M (SN1244), G3 = GSON300 + SBIG STL-11000M (SN4587), R1 = RiLA600 + ZWO ASI6200MM Pro (3×3 binning).
- The main results use the multi-exposure sets; single-exposure sets are reported separately (column `multi_exposure` in `cmd_distances.csv`).
- `results/cmd_references_MHm0.2.csv`, `_MHp0.2.csv` and `_agewide.csv` are the reference tables of the sensitivity runs; the isochrones they name are not included (re-create them with `08_03 --mh-shift` / `--age-halfwidth`; about 125 MB). `results/isochrones/` holds the 14 isochrone files of the baseline fit (35 MB).
- The frame-by-frame comparison tables `framecheck.csv` (about 4 MB per set) and the Gaia/HR23 catalogue caches are not included; `cmd_fit.R` skips the diagnostic figure that uses `framecheck.csv`.

## License

Code: MIT License (`LICENSE`). Processed results and figures: CC BY 4.0. Please cite the paper when you use them.

---

## 한국어 안내

수원의 도심 학교 천문대(MPC 관측소 코드 P64)에서 2024–2025년에 0.3 m(GSON300)·0.6 m(RiLA600) 망원경으로 얻은 성단 18개의 *B*, *V* 영상(관측 세트 31개)을 처리한 코드와, 논문의 표·그림·본문 수치를 만드는 처리 결과(CSV)·스크립트입니다. 처리 순서는 선형 스택 → 조리개·PSF 측광 → Gaia DR3 합성 측광으로 표준화 → Gaia 구성원에 PARSEC 등연령곡선 맞춤 → 적색화 채택·거리 → 거리 추정 가능성 판정입니다.

**들어 있는 것과 없는 것**
- 들어 있는 것: 코드(`code/`), 처리 결과(`results/` — 작업·성단 요약표, 관측 세트별 측광표, 기준 맞춤에 쓴 등연령곡선), 논문 그림(`figures/`), 표·그림 스크립트(`figures/scripts/`).
- 없는 것: 원시 FITS 영상과 스택(용량 때문). 측광표 안의 영상 경로는 `<data root>/...` 로 적었고 다른 값은 바꾸지 않았습니다.
- 논문의 본문 수치·표·그림은 `results/` 만으로 다시 만들 수 있습니다(4절).

**다시 만들기(원자료 불필요, 저장소 맨 위에서)**
```bash
Rscript figures/scripts/make_tables_numbers.R   # output/paper/sub/*.tex
Rscript figures/scripts/make_figures.R          # output/paper/images/F*
```
윈도 11 에서 확인한 결과: 표 3개와 `paper03_derived.csv` 는 원고 판과 같고, `numbers.tex` 는 1,534개 값 가운데 하나(M13 의 SFD 적색화 0.0165 → 윈도 0.016, 리눅스 0.017; C 라이브러리의 반올림 차이)와 생성 시각 주석만 다릅니다. 그림은 입력 파일이 같고 내용도 같지만, 글자·반투명 점의 안티에일리어싱이 리눅스와 윈도에서 달라 픽셀까지 같지는 않습니다.

**그림 파일 이름과 논문 그림 번호**

| 논문 | 파일 |
|---|---|
| 그림 1 관측 색-등급도와 맞춘 등연령곡선 | F1 |
| 그림 2 CMD 거리 대 문헌 거리 | F3 |
| 그림 3 맞춘 적색화 대 독립 추정 | F4 |
| 그림 4 짧은 노출 스택과 포화 한계 | F6 |
| (보충) 소광 보정 CMD, 표준화 잔차 | F2, F5 |

표 1(관측 시스템)·표 2(관측 세트별 자료·표준화·판정)·표 4(성단별 적색화·거리)는 `make_tables_numbers.R` 가 만들고, 표 3(판정 기준)의 문턱값은 `code/R/cmd_fit.R` 의 `FEAS` 에 있습니다.

**실행 환경**
- R 4.5.3(4.3 이상): `Rscript code/R/install_packages.R`. 논문 수치·표·그림에는 R 만 있으면 됩니다.
- 파이썬 3.12(3.11 이상): 원자료가 있을 때 파이프라인용. `pip install -r requirements.txt` 또는 `conda env create -f environment.yml`.
- 비밀번호·API 키·개인 설정은 필요 없습니다.

**다른 관측소에서**: `code/instruments.toml` 에 자기 장비를, `code/08_01_cmd_reduce.py` 머리의 `CLUSTERS`·`CAMPAIGN`·`NIGHTS_FROM`·`EXCLUDE_JOBS` 에 대상과 장비 조합을 넣고, `ASTRO_DATA_DIR` 에 원자료 위치를 준 뒤 `bash code/08_00_cmd_pipeline.sh` 를 실행합니다. 판정 기준(표 3)은 관측 전 점검 목록으로 쓸 수 있습니다.

**공개판에서 바꾼 것**: 경로 처리와 머리 주석뿐이며 계산·상수는 논문 처리 그대로입니다(2절 끝 참조).

**라이선스**: 코드 MIT, 처리 결과·그림 CC BY 4.0.
