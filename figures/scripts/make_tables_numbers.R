# =============================================================================
# make_tables_numbers.R — the numbers in the text and Tables 1, 2 and 4 of the paper
#                         논문 본문 수치(\PV{key})와 표 1·2·4 를 결과 CSV 에서 만든다
#
# English
#   Run from the repository root (no raw data needed):
#       Rscript figures/scripts/make_tables_numbers.R
#   In   : results/cmd_distances.csv, cmd_distances_cluster.csv, cmd_jobs.csv, cmd_references.csv,
#          cmd_job_plan.csv, cmd_job_diagnostics.csv, cmd_distances_systematic.csv,
#          cmd_extinction_rule_comparison.csv, cmd_sensitivity.csv, cmd_verdict_diagnostics.csv,
#          results/jobs/<job>/04_qc/qc.csv, 05_stack/align_report.csv, results/isochrones/ (header line)
#   Out  : output/paper/sub/numbers.tex     values called in the text as \PV{key}
#          output/paper/sub/tab_systems.tex Table 1  observing systems
#          output/paper/sub/tab_obslog.tex  Table 2  data, standardization and verdict per job
#          output/paper/sub/tab_results.tex Table 4  reddening, distance and literature per cluster
#          output/paper/scripts/paper03_derived.csv  basis of the statistics in the text (read by make_figures.R)
#   The first comment lines of numbers.tex carry the run time and the input file time; they differ
#   from the paper's copy, the values do not. Rows that are filtered out are reported on stdout.
#   Public version: only input/output paths changed (block "Paths" below) and this header added.
#
# 한국어
#   저장소 맨 위에서 실행(원자료 불필요). 입력은 results/, 출력은 output/paper/sub/*.tex 와
#   output/paper/scripts/paper03_derived.csv. numbers.tex 첫 주석 줄의 생성 시각만 논문 판과 다르다.
#   공개판에서 바꾼 것: 입출력 경로와 이 머리 주석뿐.
# =============================================================================

# make_tables_numbers.R — paper_03 표·본문 수치를 파이프라인 CSV 에서 만든다(손으로 옮기지 않기 위해).
#
# 입력(전부 파이프라인 산출물, 읽기만):
#   output/cmd/cmd_distances.csv          작업별 판정·맞춤·채택 소광·거리 (Code/R/cmd_fit.R)
#   output/cmd/cmd_distances_cluster.csv  성단별 GOOD+MARGINAL 역분산 가중 결합 (cmd_fit.R)
#   output/cmd/cmd_jobs.csv               작업별 표준화 계수·RMS·낱장 비교 (Code/08_02)
#   output/cmd/cmd_references.csv         문헌값·소광 지도 (Code/08_03)
#   output/cmd/cmd_job_plan.csv           작업 목록·밤 (Code/08_01 --plan)
#   C5-CMD/_cmd/<작업>/04_qc/qc.csv, 05_stack/align_report.csv   스택에 들어간 프레임의 노출·FWHM
# 출력(논문 폴더):
#   sub/numbers.tex     \PV{키} 로 부르는 본문 수치
#   sub/tab_systems.tex Table 1 관측 시스템
#   sub/tab_obslog.tex  Table 2 작업별 자료·표준화·판정
#   sub/tab_results.tex Table 3 성단별 소광·거리·문헌 비교
#   scripts/paper03_derived.csv   본문 통계의 근거(성단별 GOOD 결합, 문헌 차이)
#
# 실행(볼트 루트에서): ~/anaconda3/envs/R_env/bin/Rscript paper/paper_03_cluster_cmd/scripts/make_tables_numbers.R
# 걸러 낸 행과 이유는 표준출력에 남긴다.

# Paths (public repository): run from the repository root. Inputs come from results/, everything
# written goes to output/paper/ (sub/*.tex, scripts/paper03_derived.csv, images/F*).
# 경로(공개 저장소): 저장소 맨 위에서 실행. 입력은 results/, 출력은 output/paper/ 아래(sub/, scripts/, images/).
source("code/R/_common.R")
PROJ <- REPO
PAPER <- file.path(REPO, "output", "paper")
for (d in c("sub", "scripts", "images")) dir.create(file.path(PAPER, d), recursive = TRUE, showWarnings = FALSE)
# English month/day names in the isochrone header ("Sun Oct 11 ...") are parsed with strptime(),
# which follows the locale: use the C locale so that it also works on a non-English system.
# 등연령곡선 머리글의 영어 날짜를 읽는 strptime() 이 한국어 등 다른 로캘에서도 되도록 C 로캘을 쓴다.
invisible(Sys.setlocale("LC_TIME", "C"))
suppressPackageStartupMessages(library(jsonlite))
cat("PROJ =", PROJ, "\nPAPER =", PAPER, "\n")

rd <- function(f) read_csv(results_path(f), show_col_types = FALSE, guess_max = 1e5)
dist <- rd("cmd_distances.csv")
clus <- rd("cmd_distances_cluster.csv")
jobs <- rd("cmd_jobs.csv")
refs <- rd("cmd_references.csv")
plan <- rd("cmd_job_plan.csv")
cat(sprintf("작업 %d (distances), %d (jobs), %d (plan); 성단 %d (references)\n",
            nrow(dist), nrow(jobs), nrow(plan), nrow(refs)))
if (nrow(dist) != nrow(plan)) cat(sprintf("★ 경고: 작업 수 불일치 distances %d vs plan %d\n", nrow(dist), nrow(plan)))

# ------------------------------------------------------------------ 이름표
SYS <- tribble(
  ~combo,                              ~sys, ~tel,       ~cam,                   ~bin, ~ord,
  "GSON300_STF-8300M-SN1709_1bin",     "G1", "GSON300", "SBIG STF-8300M",       1, 1,
  "GSON300_STL-11000M-SN1244_1bin",    "G2", "GSON300", "SBIG STL-11000M (SN1244)", 1, 2,
  "GSON300_STL-11000M-SN4587_1bin",    "G3", "GSON300", "SBIG STL-11000M (SN4587)", 1, 3,
  "RiLA600_ASI6200MMPro_3bin",         "R1", "RiLA600", "ZWO ASI6200MM Pro",    3, 4)
unk <- setdiff(unique(dist$combo), SYS$combo)
if (length(unk)) {
  cat("이름표 없는 장비 조합(원래 이름으로 표기):", paste(unk, collapse = ", "), "\n")
  SYS <- bind_rows(SYS, tibble(combo = unk, sys = unk, tel = sub("_.*", "", unk), cam = unk, bin = NA, ord = 99))
}
CL <- tribble(
  ~cluster,          ~name_tex,                         ~ord,
  "NGC2682",         "M67 (NGC~2682)",                  1,
  "M36",             "M36 (NGC~1960)",                  2,
  "NGC2281",         "NGC~2281",                        3,
  "NGC7789",         "NGC~7789",                        4,
  "NGC869",          "NGC~869 ($h$~Per)",               5,
  "NGC884",          "NGC~884 ($\\chi$~Per)",           6,
  "NGC7790",         "NGC~7790",                        7,
  "NGC2259",         "NGC~2259",                        8,
  "M3",              "M3 (NGC~5272)",                   9,
  "M13",             "M13 (NGC~6205)",                  10,
  "M39",             "M39 (NGC~7092)",                  11,
  "ComaStarCluster", "Melotte~111 (Coma)",              12,
  "NGC1444",         "NGC~1444",                        13,
  "NGC1496",         "NGC~1496",                        14,
  "NGC2165",         "NGC~2165",                        15,
  "NGC2395",         "NGC~2395",                        16,
  "NGC2664",         "NGC~2664",                        17,
  "NGC7261",         "NGC~7261",                        18,
  "NGC7296",         "NGC~7296",                        19)
unkc <- setdiff(unique(dist$cluster), CL$cluster)
if (length(unkc)) CL <- bind_rows(CL, tibble(cluster = unkc, name_tex = unkc, ord = 50 + seq_along(unkc)))

`%|%` <- function(a, b) ifelse(is.na(a), b, a)
fmt <- function(x, d = 2) {   # '-0.00' 같은 음의 영은 '0.00' 으로
  # 1e-9 relative nudge so exact binary halves (e.g. 0.0165) round the same way on Windows and Linux
  s <- ifelse(is.finite(x), formatC(x * (1 + 1e-9), format = "f", digits = d), "---")
  sub("^-(0\\.?0*)$", "\\1", s)
}
sgn <- function(s) ifelse(grepl("^0\\.?0*$", s), s, sub("^([0-9])", "+\\1", s))   # 양수에 '+'
fmti <- function(x) ifelse(is.finite(x), formatC(round(x), format = "d", big.mark = "{,}"), "---")
# 4자리 이상 정수에 천 단위 쉼표(KESS 양식, paper_02 와 같게 '{,}')
VERD <- c(GOOD = "F", MARGINAL = "M", `NOT POSSIBLE` = "N")   # 표 약호(2026-10-13): F = feasible, M = marginal, N = not feasible
VKO <- c(GOOD = "가능", MARGINAL = "경계", `NOT POSSIBLE` = "불가")   # 본문(국문) 표기

# ------------------------------------------------------------------ 스택 프레임의 노출·FWHM (작업별)
frame_info <- function(jn) {
  d <- results_path("jobs", jn)
  fq <- file.path(d, "04_qc", "qc.csv"); fa <- file.path(d, "05_stack", "align_report.csv")
  if (!file.exists(fq) || !file.exists(fa)) return(tibble(job = jn))
  qc <- read_csv(fq, show_col_types = FALSE) |> mutate(key = basename(file))
  al <- read_csv(fa, show_col_types = FALSE) |> mutate(key = basename(file))
  al <- al |> filter(status %in% c("ok", "WCS 재투영(astroalign 실패)"), is.finite(scale))   # 08_02 와 같은 기준
  fr <- al |> select(key, filter) |> left_join(qc |> select(key, exptime, fwhm_arcsec), by = "key")
  s <- fr |> filter(filter %in% c("B", "V")) |> group_by(filter) |>
    summarise(n = n(), texp = sum(exptime, na.rm = TRUE), fwhm = median(fwhm_arcsec, na.rm = TRUE), .groups = "drop")
  g <- function(f, k) { v <- s[[k]][s$filter == f]; if (length(v)) v else NA_real_ }
  tibble(job = jn, nB_stack = g("B", "n"), nV_stack = g("V", "n"),
         texpB_min = g("B", "texp") / 60, texpV_min = g("V", "texp") / 60,
         fwhmV = g("V", "fwhm"))
}
fi <- bind_rows(lapply(dist$job, frame_info))
# 다중 노출: 파이프라인(08_02) 열을 그대로 쓴다 — multi_exposure(B·V 두 필터 모두 노출이 둘 이상, 저자 결정 2026-10-12), exptimes("B:30,60; V:30"),
# short_used(짧은 노출 스택으로 포화 별을 되살림), V_bright_main/V_bright_all(긴 노출만/짧은 스택 포함 밝은 끝),
# n_member_from_short, n_member_wing. 여기서는 exptimes 를 풀어 필터별 노출 가짓수만 더 센다.
parse_ex <- function(x, f) {
  m <- regmatches(x, regexec(paste0(f, ":([0-9.,]+)"), x))[[1]]
  if (length(m) < 2) return(numeric(0)); as.numeric(strsplit(m[2], ",")[[1]])
}
ex_tab <- function(x, f) vapply(x, function(z) { v <- parse_ex(z, f); if (!length(v)) "---" else if (length(v) == 1) sprintf("%g", v) else sprintf("%g--%g (%d)", min(v), max(v), length(v)) }, "")
ex_n <- function(x, f) vapply(x, function(z) length(parse_ex(z, f)), 0L)
ex_ratio <- function(x, f) vapply(x, function(z) { v <- parse_ex(z, f); if (length(v) > 1) max(v) / min(v) else NA_real_ }, 0)
dist <- dist |> mutate(multi = as.logical(multi_exposure), short_used = as.logical(short_used),
                       nexB = ex_n(exptimes, "B"), nexV = ex_n(exptimes, "V"),
                       exB = ex_tab(exptimes, "B"), exV = ex_tab(exptimes, "V"),
                       ratioV = ex_ratio(exptimes, "V"), ratioB = ex_ratio(exptimes, "B"),
                       ex_class = case_when(nexB > 1 & nexV > 1 ~ "both", nexB > 1 | nexV > 1 ~ "one", TRUE ~ "single"))   # 다중 = B·V 모두(저자 결정 2026-10-12)
cat("노출 구성(작업 수):\n"); print(count(dist, multi, ex_class))

D <- dist |> left_join(SYS, by = "combo") |> left_join(CL |> rename(cord = ord), by = "cluster") |>
  left_join(fi, by = "job") |>
  left_join(jobs |> select(job, pixscale, n_comp_BV, spatial_V, spatial_BV, fc_B_scatter, fail, starts_with("psf_minus_ap"), starts_with("qstd_"), starts_with("gaia_d"), starts_with("short_"), starts_with("n_sat_"), matches("^n_short_[BV]$"), starts_with("n_wing_"), starts_with("n_lost_"), residV_bin_range) |> select(-any_of("short_used")), by = "job") |>
  left_join(refs |> select(cluster, kind, l, b, HR23_dist16, HR23_dist50, HR23_dist84, HR23_logAge50, HR23_AV50,
                           Harris_Rsun_kpc, Harris_EBV, Harris_mMV, iso_MH_src), by = "cluster")
cat(sprintf("프레임 수 대조(08_02 frames_B/V 와 스택 목록): B 불일치 %d, V 불일치 %d\n",
            sum(D$frames_B != D$nB_stack, na.rm = TRUE), sum(D$frames_V != D$nV_stack, na.rm = TRUE)))

# ------------------------------------------------------------------ Table 1 관측 시스템
FMT <- c(`SBIG STF-8300M` = "3352x2532",
         `SBIG STL-11000M (SN1244)` = "4008x2672", `SBIG STL-11000M (SN4587)` = "4008x2672",
         `ZWO ASI6200MM Pro` = "9576x6388", `SBIG STX-16803` = "4096x4096")   # Code/instruments.toml RESOLUTION
PIX <- c(`SBIG STF-8300M` = 5.4, `SBIG STL-11000M (SN1244)` = 9.0,
         `SBIG STL-11000M (SN4587)` = 9.0, `ZWO ASI6200MM Pro` = 3.76, `SBIG STX-16803` = 9.0)  # instruments.toml PIXSIZE
S1 <- D |> group_by(sys, ord, tel, cam, bin) |>
  summarise(n_jobs = n(), clusters = n_distinct(cluster),
            d0 = min(unlist(strsplit(paste(nights, collapse = ";"), ";"))),
            d1 = max(unlist(strsplit(paste(nights, collapse = ";"), ";"))),
            nights = n_distinct(unlist(strsplit(paste(nights, collapse = ";"), ";"))),
            scale = median(pixscale, na.rm = TRUE), .groups = "drop") |> arrange(ord)
S1 <- S1 |> mutate(fmt = FMT[cam], pix = PIX[cam],
                   nx = as.numeric(sub("x.*", "", fmt)) / bin, ny = as.numeric(sub(".*x", "", fmt)) / bin,
                   fovx = nx * scale / 60, fovy = ny * scale / 60)
optic <- function(t) ifelse(t == "RiLA600", "0.6~m, $f/5$", "0.3~m, $f/4$")
tab1 <- c("\\begin{WideTable}[htbp]", "\\centering",
          "\\caption{Observing systems (telescope + camera + binning) used for the $B$, $V$ cluster images}",
          "\\label{table:systems}",
          "\\begin{tabularx}{\\textwidth}{@{}l l X c c c c c c@{}}", "\\toprule",
          "\\textbf{ID} & \\textbf{Telescope} & \\textbf{Camera} & \\textbf{Binning} & \\textbf{Pixel} & \\textbf{Scale$^{\\rm a}$} & \\textbf{Field$^{\\rm b}$} & \\textbf{Sets} & \\textbf{Nights (range)} \\\\",
          " & & & & ($\\mu$m) & ($''$\\,px$^{-1}$) & ($'$) & (clusters) & \\\\", "\\midrule")
for (i in seq_len(nrow(S1))) {
  r <- S1[i, ]
  tab1 <- c(tab1, sprintf("%s & %s (%s) & %s & $%d\\times%d$ & %s & %s & $%s\\times%s$ & %d (%d) & %d (%s--%s) \\\\",
                          r$sys, r$tel, optic(r$tel), r$cam, r$bin, r$bin, fmt(r$pix, 2), fmt(r$scale, 3),
                          fmt(r$fovx, 0), fmt(r$fovy, 0), r$n_jobs, r$clusters, r$nights,
                          substr(r$d0, 1, 7), substr(r$d1, 1, 7)))
}
tab1 <- c(tab1, "\\bottomrule", "\\end{tabularx}",
          "\\TableNote{$^{\\rm a}$Median plate scale of the stacked images measured by the pipeline. $^{\\rm b}$Detector format divided by the binning, multiplied by the scale. G2 and G3 are two units of the same camera model, treated as separate systems. The CMOS camera of R1 was run at gain setting \\PV{StdGain} (\\PV{StdEgain}~e$^-$\\,ADU$^{-1}$) except on \\PV{HighGainDate} (gain \\PV{HighGain}, \\PV{HighEgain}~e$^-$\\,ADU$^{-1}$; Section III.\\ref{sec:multiexp}). The pixel size of R1 is before $3\\times3$ binning. An observation set is one cluster observed with one system; nights of the same system are combined into one stack, and different systems are never combined.}",
          "\\end{WideTable}")
writeLines(tab1, file.path(PAPER, "sub", "tab_systems.tex"))

# ------------------------------------------------------------------ Table 2 작업별
T2 <- D |> arrange(cord, ord)
nights_txt <- function(x) {   # 한 밤: 날짜, 여러 밤: 첫 달--끝 달 (밤 수)
  v <- sort(strsplit(x, ";")[[1]]); if (length(v) == 1) return(v)
  a <- substr(min(v), 1, 7); b <- substr(max(v), 1, 7)
  if (a == b) sprintf("%s (%d)", a, length(v))
  else if (substr(a, 1, 4) == substr(b, 1, 4)) sprintf("%s--%s (%d)", a, substr(b, 6, 7), length(v))
  else sprintf("%s--%s (%d)", a, b, length(v))
}
num0 <- function(x) suppressWarnings(as.numeric(x))
dg0 <- rd("cmd_job_diagnostics.csv")
# 그 노출의 V 영상이 전부 빠진 작업만(2차 심사 §6-7)
rejV <- dg0 |> filter(filter == "V", num0(n_frames) > 0, num0(rej_sky_bright) == num0(n_frames)) |> left_join(D |> select(job, sys, name_tex), by = "job")
rej_note <- if (nrow(rejV)) sprintf(" For the %s observation sets of %s the %s~s $V$ frames were all rejected by the sky-level check (Section III.\\ref{sec:multiexp}).",
                                    paste(unique(rejV$sys), collapse = "/"), paste(unique(sub(" \\(.*\\)$", "", rejV$name_tex)), collapse = " and "),
                                    paste(unique(sprintf("%g", num0(rejV$exptime))), collapse = "/")) else ""
tab2 <- c("\\begin{WideTable}[htbp]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{3pt}", "\\ifDocFinal\\else\\setlength{\\tabcolsep}{1.4pt}\\fi % 투고·심사본(1단)에서 Night(s) 열의 날짜가 쪼개지지 않게", "\\renewcommand{\\arraystretch}{0.92}",
          "\\caption{Data, exposure structure, standardization and feasibility verdict of each observation set (cluster $\\times$ system)}",
          "\\label{table:obslog}",
          "\\begin{tabularx}{\\textwidth}{@{}l l >{\\raggedright\\arraybackslash}X l l r c r r r l r c@{}}", "\\toprule",
          "\\textbf{Cluster} & \\textbf{Sys.} & \\textbf{Night(s)$^{\\rm a}$} & \\textbf{Exp.\\ $B$} & \\textbf{Exp.\\ $V$} & \\textbf{FWHM} & \\textbf{Ph.$^{\\rm b}$} & \\textbf{$N_{\\rm cmp}$} & \\textbf{RMS$_V$} & \\textbf{RMS$_{B-V}$} & \\textbf{$V_{\\rm br}$$^{\\rm c}$} & \\textbf{$N_{\\rm fit}$} & \\textbf{V.$^{\\rm d}$} \\\\",
          " & & & (s) & (s) & ($''$) & & & (mag) & (mag) & (mag) & & \\\\", "\\midrule")
# 거리 불가(N) 작업의 이유 기호(사용자 요청 2026-10-12): cmd_fit.R 의 판정 이유(reasons)에서 정한다
np_code <- function(r) {
  if (r$verdict != "NOT POSSIBLE") return("")
  rs <- if (is.null(r$reasons) || is.na(r$reasons)) "" else r$reasons
  # 사유는 약호 대신 짧은 말(2026-10-13: 예전 C/L/M 의 M 이 marginal 과 겹쳤음)
  code <- if (grepl("비교성", rs)) "cmp"   # (NGC 7296 은 2026-10-12 사용자 결정으로 표본에서 빠짐)
          else if (grepl("멤버 목록 없음", rs)) "list"
          else if (grepl("맞춤 멤버", rs)) "fit" else "?"
  sprintf(" (%s)", code)
}
prev <- ""
for (i in seq_len(nrow(T2))) {
  r <- T2[i, ]
  cn <- if (r$cluster != prev) sub(" \\(.*\\)$", "", r$name_tex) else ""
  if (r$cluster == "ComaStarCluster" && nchar(cn)) cn <- "Coma (Mel~111)"   # 통칭과 목록 이름 함께(사용자 요청 2026-10-12)
  prev <- r$cluster
  vbr <- if (is.finite(r$V_bright_main) && is.finite(r$V_bright_all) && isTRUE(r$short_used) && r$V_bright_all < r$V_bright_main - 0.05)
    sprintf("%s$\\to$%s", fmt(r$V_bright_main, 1), fmt(r$V_bright_all, 1)) else fmt(r$V_bright_main, 1)
  # 성단 이름은 첫 열, 성단의 첫 행에만(사용자 요청 2026-10-13; 예전 2026-10-12 판은 묶음 제목 줄). 성단 사이는 조금 띄운다
  if (nchar(cn) && i > 1) tab2 <- c(tab2, "\\addlinespace[2pt]")
  tab2 <- c(tab2, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
                          cn, r$sys, nights_txt(r$nights), r$exB, r$exV,
                          fmt(r$fwhmV, 1), c(psf = "P", aper = "A")[r$phot_method] %|% "---", fmti(r$n_comp_V), fmt(r$rms_V, 3), fmt(r$rms_BV, 3), vbr,
                          fmti(r$n_fit), paste0(VERD[r$verdict], np_code(r))))
}
tab2 <- c(tab2, "\\bottomrule", "\\end{tabularx}",
          paste0("\\TableNote{Exp.: exposure time of the stacked frames, or shortest--longest (number of different exposure times); a set with more than one exposure time in both $B$ and $V$ is a multi-exposure set. FWHM: median of the $V$ frames; $N_{\\rm cmp}$: Gaia synthetic-photometry comparison stars used for $V$; RMS: scatter of the standardization residuals; $N_{\\rm fit}$: members used in the isochrone fit. $^{\\rm a}$UT date in the file name, or first--last month (number of nights). $^{\\rm b}$Main photometry: P = PSF, A = aperture (Section II.\\ref{sec:standardization}). $^{\\rm c}$Brightest well-measured star, from the long-exposure stack $\\to$ including the short-exposure stack. $^{\\rm d}$Verdict of distance feasibility: F = feasible, M = marginal, N = not feasible (Section II.\\ref{sec:feasibility}), with the reason for N: cmp = fewer than 8 comparison stars (standardization impossible), list = no membership list (not in Hunt \\& Reffert 2023 and no proper-motion clump), fit = fewer than 10 members for the fit. Coma = Coma Star Cluster (Melotte~111).", rej_note, "}"),
          "\\end{WideTable}")
writeLines(tab2, file.path(PAPER, "sub", "tab_obslog.tex"))

# ------------------------------------------------------------------ 성단별 결합 — cmd_fit.R 의 결합과 같은 식(역분산 가중)
comb <- function(x) {
  x <- x |> filter(is.finite(mM0)) |> mutate(s = pmax((mM0_84 - mM0_16) / 2, 0.01))
  if (!nrow(x)) return(NULL)
  w <- 1 / x$s^2
  m <- sum(w * x$mM0) / sum(w); e <- sqrt(1 / sum(w))
  tibble(n = nrow(x), mM0 = m, e_mM0 = e, EBV = sum(w * x$EBV_adopted) / sum(w),
         chi2 = if (nrow(x) > 1) sum(w * (x$mM0 - m)^2) else NA_real_,
         spread = if (nrow(x) > 1) diff(range(x$mM0)) else NA_real_)
}
add_lit <- function(CC) CC |> left_join(CL, by = "cluster") |>
  left_join(refs |> select(cluster, kind, l, b, HR23_dist16, HR23_dist50, HR23_dist84, Harris_Rsun_kpc,
                           EBV_SF11, EBV_SFD, EBV_B19_p50, HR23_AV50, Harris_EBV), by = "cluster") |>
  mutate(dist = 10^(mM0 / 5 + 1), d16 = 10^((mM0 - e_mM0) / 5 + 1), d84 = 10^((mM0 + e_mM0) / 5 + 1),
         lit = ifelse(kind == "globular", Harris_Rsun_kpc * 1000, HR23_dist50),
         mu_lit = 5 * log10(lit) - 5,
         e_mu_lit = ifelse(kind == "globular", NA_real_, (5 * log10(HR23_dist84) - 5 * log10(HR23_dist16)) / 2),
         dmu = mM0 - mu_lit, rel = dist / lit - 1, EBV_HR23 = HR23_AV50 / 3.1) |> arrange(ord)
good <- D |> filter(verdict == "GOOD")
marg <- D |> filter(verdict == "MARGINAL")
DM <- D |> filter(multi)                           # 주 결과: 다중 노출 작업
DS <- D |> filter(!multi)                          # 보조: 단일 노출 작업
CG <- DM |> filter(verdict == "GOOD") |> group_by(cluster) |> group_modify(~ comb(.x)) |> ungroup() |> mutate(set = "GOOD")
CM <- DM |> filter(verdict %in% c("GOOD", "MARGINAL"), !cluster %in% CG$cluster) |>
  group_by(cluster) |> group_modify(~ comb(.x)) |> ungroup() |> mutate(set = "MARGINAL")
CC <- add_lit(bind_rows(CG, CM))
vs <- DM |> filter(verdict %in% c("GOOD", "MARGINAL")) |>
  mutate(use = (cluster %in% CG$cluster & verdict == "GOOD") | !(cluster %in% CG$cluster)) |>
  filter(use) |> group_by(cluster) |>
  summarise(vstr = paste(paste0(sys, ":", VERD[verdict]), collapse = ", "),
            src = paste(unique(EBV_adopted_src), collapse = "; "), .groups = "drop")
CC <- CC |> left_join(vs, by = "cluster")
write_csv(CC, file.path(PAPER, "scripts", "paper03_derived.csv"))
cat("성단별 결합(다중 노출 작업; GOOD 우선, 없으면 GOOD+MARGINAL):\n")
print(CC |> select(cluster, set, n, mM0, e_mM0, EBV, dist, lit, dmu), n = 50)
# 참고: 파이프라인 결합(모든 노출, GOOD+MARGINAL)
cat("참고 — 파이프라인 결합(cmd_distances_cluster.csv, 노출 구분 없이 GOOD+MARGINAL):\n")
print(clus |> select(cluster, n_jobs, mM0, e_mM0), n = 50)

# ------------------------------------------------------------------ Table 3 성단별(다중 노출)
src_short <- function(s) {
  s <- gsub("맞춤\\(사진측광, 사용자 채택\\)", "fit$^{\\\\rm d}$", s)
  s <- gsub("맞춤\\(사진측광\\)", "fit", s)
  s <- gsub("Harris E\\(B−V\\)", "H96", s)
  s <- gsub("HR23 AV50/3.1", "HR23", s)
  s <- gsub("Bayestar19\\(문헌 거리\\)", "B19", s)
  s <- gsub("SF11 시선 전체\\(상한\\)", "SF11", s)
  s
}
# 계통 바닥값(모의 심사 §5-6): GOOD 성단 Δμ 의 표준편차를 경험적 계통 오차로 둔다(결합 오차와 제곱합).
SYS_FLOOR <- sd(CC$dmu[CC$set == "GOOD"])
b19conv <- setNames(as.logical(refs$B19_converged), refs$cluster)
b19txt <- function(cl, v) if (isTRUE(b19conv[cl])) fmt(v, 3) else "---"
TS <- DS |> arrange(cord, ord) |> mutate(lit = ifelse(kind == "globular", Harris_Rsun_kpc * 1000, HR23_dist50),
                                         dmu = mM0 - (5 * log10(lit) - 5))
sy <- rd("cmd_distances_systematic.csv") |> mutate(across(c(mM0_err_sys, mM0_err_sysfloor, mM0_err_total, mM0_err_total_model, sig_MH, sig_RV), num0))
SIG_ZP <- median(sy$mM0_err_sysfloor, na.rm = TRUE)
etot_cl <- function(cl, set) {   # 결합에 쓴 작업들의 총 오차(영점 계통 ⊕ 금속량·R_V 모형)를 역분산 결합
  jj <- DM |> filter(cluster == cl, verdict %in% (if (set == "GOOD") "GOOD" else c("GOOD", "MARGINAL")), is.finite(mM0)) |>
    left_join(sy |> select(job, mM0_err_total_model), by = "job")
  sqrt(1 / sum(1 / jj$mM0_err_total_model^2))
}
CC$etot <- mapply(etot_cl, CC$cluster, CC$set)
tab3 <- c("\\begin{WideTable}[htbp]", "\\centering",
          "\\ifDocFinal\\else\\setlength{\\tabcolsep}{2.2pt}\\fi % 투고·심사본(1단 15 cm)에서 Cluster 열(X)이 접혀 겹치지 않게",
          "\\caption{Reddening, distance modulus and distance of the clusters, compared with independent estimates}",
          "\\label{table:results}",
          "\\begin{tabularx}{\\textwidth}{@{}>{\\raggedright\\arraybackslash}X l c l c c c c c r r r@{}}", "\\toprule",
          "\\textbf{Cluster} & \\textbf{Sets$^{\\rm a}$} & \\multicolumn{2}{c}{\\textbf{$E(B-V)$ adopted}} & \\multicolumn{3}{c}{\\textbf{$E(B-V)$ comparison$^{\\rm b}$}} & \\textbf{$(m-M)_0$$^{\\rm c}$} & \\textbf{$\\sigma_{\\rm tot}$$^{\\rm c}$} & \\textbf{$d$} & \\textbf{$d_{\\rm lit}$} & \\textbf{$\\Delta\\mu$} \\\\",
          "\\cmidrule(lr){3-4}\\cmidrule(lr){5-7}",
          " & & value & source & SF11 & B19 & HR23/H96 & (mag) & (mag) & (pc) & (pc) & (mag) \\\\", "\\midrule")
for (set in c("GOOD", "MARGINAL")) {
  x <- CC |> filter(set == !!set)
  if (!nrow(x)) next
  tab3 <- c(tab3, sprintf("\\multicolumn{12}{@{}l}{\\textit{%s}}\\\\",
                          if (set == "GOOD") "Multi-exposure sets: clusters with at least one feasible set (feasible sets combined)"
                          else "Multi-exposure sets: clusters with marginal sets only (reference values)"))
  for (i in seq_len(nrow(x))) {
    r <- x[i, ]
    ecmp <- if (r$kind == "globular") r$Harris_EBV else r$EBV_HR23
    tab3 <- c(tab3, sprintf("%s & %s & %s & %s & %s & %s & %s & $%s\\pm%s$ & %s & %s & %s%s & $%s$ \\\\",
                            r$name_tex, r$vstr, fmt(r$EBV, 3), src_short(r$src),
                            fmt(r$EBV_SF11, 3), b19txt(r$cluster, r$EBV_B19_p50), fmt(ecmp, 3),
                            fmt(r$mM0, 2), fmt(r$e_mM0, 2), fmt(r$etot, 2), fmti(r$dist), fmti(r$lit),
                            if (r$kind == "globular") "$^{\\rm e}$" else "",
                            sgn(fmt(r$dmu, 2))))
  }
}
TSd <- TS |> filter(is.finite(mM0))
if (nrow(TSd)) {
  tab3 <- c(tab3, "\\multicolumn{12}{@{}l}{\\textit{Single-exposure sets (each set; Section III.\\ref{sec:multiexp})}}\\\\")
  for (i in seq_len(nrow(TSd))) {
    r <- TSd[i, ]
    ecmp <- if (r$kind == "globular") r$Harris_EBV else r$HR23_AV50 / 3.1
    etj <- sy$mM0_err_total_model[sy$job == r$job]
    tab3 <- c(tab3, sprintf("%s & %s & %s & %s & %s & %s & %s & $%s\\pm%s$ & %s & %s & %s & $%s$ \\\\",
                            r$name_tex, paste0(r$sys, ":", VERD[r$verdict]), fmt(r$EBV_adopted, 3), src_short(r$EBV_adopted_src),
                            fmt(r$EBV_SF11, 3), b19txt(r$cluster, r$EBV_B19), fmt(ecmp, 3),
                            fmt(r$mM0, 2), fmt((r$mM0_84 - r$mM0_16) / 2, 2), fmt(etj, 2), fmti(r$dist_pc), fmti(r$lit), sgn(fmt(r$dmu, 2))))
  }
}
tab3 <- c(tab3, "\\bottomrule", "\\end{tabularx}",
          sprintf("\\TableNote{$^{\\rm a}$System ID (Table~\\ref{table:systems}) and verdict (F/M) of the sets entering the combination. $(m-M)_0$ and $E(B-V)$ are inverse-variance weighted means of these sets. $\\Delta\\mu=(m-M)_0-\\mu_{\\rm lit}$ with $\\mu_{\\rm lit}=5\\log_{10}d_{\\rm lit}-5$. $^{\\rm b}$SF11: \\textcite{Schlafly2011_SF11} recalibration of the SFD map, integrated over the whole line of sight; B19: Bayestar19 at the literature distance (--- where the map did not converge); HR23: $A_V/3.1$ of \\textcite{Hunt2023_OCcensus}; H96: \\textcite{Harris1996_GC} for globular clusters (VizieR VII/202, 1997 revision). $^{\\rm c}$$\\pm$: statistical error of the combination (bootstrap and age degeneracy); $\\sigma_{\\rm tot}$ adds in quadrature the zero-point systematic error (%s~mag) and the model systematic error from metallicity and $R_V$ (Section III.\\ref{sec:distance}). $^{\\rm d}$Fitted value adopted although it exceeds the SF11 line-of-sight value (Section II.\\ref{sec:extinction_method}). $^{\\rm e}$Distance from the Sun in the catalogue of \\textcite{Harris1996_GC}; other literature distances are Gaia parallax distances of \\textcite{Hunt2023_OCcensus}.}", fmt(SIG_ZP, 3)),
          "\\end{WideTable}")
writeLines(tab3, file.path(PAPER, "sub", "tab_results.tex"))


# ------------------------------------------------------------------ 본문 수치 \PV{키}
pv <- list()
put <- function(k, v) pv[[k]] <<- v
pc <- function(x) fmt(100 * x, 0)
put("NJobs", nrow(D)); put("NClusters", n_distinct(D$cluster)); put("NSystems", n_distinct(D$sys))
# 프레임 선택·품질 검사 장수(2026-10-13, 사용자 결정): 냉각 꺼짐·다른 지향은 '자료 선택'(II.1), 나머지 제외는 '품질 검사'(II.2)
qcall <- bind_rows(lapply(D$job, function(jn) {
  fq <- results_path("jobs", jn, "04_qc", "qc.csv")
  if (!file.exists(fq)) { cat("★ qc.csv 없음:", jn, "\n"); return(NULL) }
  read_csv(fq, show_col_types = FALSE, col_types = cols(.default = "c")) |> transmute(job = jn, reject = coalesce(reject, ""), accepted = accepted)
}))
qcall <- qcall |> mutate(cool = grepl("냉각 꺼짐", reject), off = grepl("다른 지향", reject), sel = cool | off,
                         ok = accepted %in% c("True", "TRUE", "true", "1"))
qcq <- qcall |> filter(!sel)
cat(sprintf("프레임: 전체 %d, 자료 선택에서 제외 %d(냉각 꺼짐 %d, 다른 지향 %d, 겹침 %d), 품질 검사 대상 %d 중 제외 %d, 통과 %d\n",
            nrow(qcall), sum(qcall$sel), sum(qcall$cool), sum(qcall$off), sum(qcall$cool & qcall$off), nrow(qcq), sum(!qcq$ok), sum(qcq$ok)))
stopifnot(all(!qcall$ok[qcall$sel]))
put("NFrAll", fmti(nrow(qcall))); put("NFrCool", sum(qcall$cool)); put("NFrOff", sum(qcall$off))
put("NFrQC", fmti(nrow(qcq))); put("NFrQCRej", sum(!qcq$ok)); put("NFrQCRejPct", round(100 * mean(!qcq$ok)))
put("NGood", sum(D$verdict == "GOOD")); put("NMarg", sum(D$verdict == "MARGINAL")); put("NNot", sum(D$verdict == "NOT POSSIBLE"))
put("NGlob", sum(refs$kind == "globular")); put("NOpen", sum(refs$kind != "globular"))
alln <- unlist(strsplit(paste(D$nights, collapse = ";"), ";"))
put("NNights", length(unique(alln))); put("DateFirst", min(alln)); put("DateLast", max(alln))
put("YearFirst", substr(min(alln), 1, 4)); put("YearLast", substr(max(alln), 1, 4))
put("NFramesB", fmti(sum(D$frames_B, na.rm = TRUE))); put("NFramesV", fmti(sum(D$frames_V, na.rm = TRUE)))
# 다중 노출
put("NMulti", sum(D$multi)); put("NSingle", sum(!D$multi)); put("NMultiBoth", sum(D$ex_class == "both"))
put("NMultiOne", sum(D$ex_class == "one")); put("NSingleAll", sum(D$ex_class == "single")); put("NShortUsed", sum(D$short_used, na.rm = TRUE))
for (g in c("multi", "single")) {
  x <- if (g == "multi") DM else DS
  G <- if (g == "multi") "M" else "S"
  put(paste0(G, "NGood"), sum(x$verdict == "GOOD")); put(paste0(G, "NMarg"), sum(x$verdict == "MARGINAL"))
  put(paste0(G, "NNot"), sum(x$verdict == "NOT POSSIBLE"))
  y <- x |> filter(is.finite(mM0))
  put(paste0(G, "NDist"), nrow(y))
  put(paste0(G, "SigMed"), fmt(median((y$mM0_84 - y$mM0_16) / 2), 2))
  yl <- y |> mutate(lit = ifelse(kind == "globular", Harris_Rsun_kpc * 1000, HR23_dist50), dmu = mM0 - (5 * log10(lit) - 5))
  put(paste0(G, "AbsDmuMed"), fmt(median(abs(yl$dmu)), 2))
  yg <- yl |> filter(verdict == "GOOD")
  if (nrow(yg)) { put(paste0(G, "GoodAbsDmuMed"), fmt(median(abs(yg$dmu)), 2)); put(paste0(G, "GoodN"), nrow(yg)) }
  put(paste0(G, "NfitMed"), fmti(median(y$n_fit)))
}
mu <- DM |> filter(short_used, is.finite(V_bright_main), is.finite(V_bright_all))
gain <- mu$V_bright_main - mu$V_bright_all
allex <- unlist(lapply(D$exptimes, function(z) c(parse_ex(z, "B"), parse_ex(z, "V"))))
put("ExpMin", fmt(min(allex), 0)); put("ExpMax", fmt(max(allex), 0))
put("NGainJobs", nrow(mu)); put("GainMed", fmt(median(gain), 1)); put("GainMax", fmt(max(gain), 1))
put("NMemShort", fmti(sum(D$n_member_from_short, na.rm = TRUE)))
put("NMemShortJobs", sum(D$n_member_from_short > 0, na.rm = TRUE))
put("NMemWing", fmti(sum(D$n_member_wing, na.rm = TRUE)))
put("NSatV", fmti(sum(D$n_sat_V, na.rm = TRUE))); put("NShortV", fmti(sum(D$n_short_V, na.rm = TRUE)))
put("NWingV", fmti(sum(D$n_wing_V, na.rm = TRUE))); put("NLostV", fmti(sum(D$n_lost_V, na.rm = TRUE)))
rg <- mu |> filter(is.finite(ratioV))
put("NRatio", nrow(rg)); put("RatioVMed", fmt(median(rg$ratioV), 0))
put("ExpGainMed", fmt(median(2.5 * log10(rg$ratioV)), 1)); put("ObsGainMedR", fmt(median(rg$V_bright_main - rg$V_bright_all), 1))
# 같은 성단의 다중·단일 노출 비교(단일 노출 작업 중 거리가 있는 것)
pair <- TS |> filter(is.finite(mM0)) |> left_join(CC |> select(cluster, dmu_m = dmu, set_m = set), by = "cluster") |> filter(is.finite(dmu_m))
put("NPair", nrow(pair)); put("NPairMultiBetter", sum(abs(pair$dmu_m) < abs(pair$dmu)))
for (i in seq_len(nrow(TS))) { r <- TS[i, ]; k <- paste0("S-", r$cluster)
  put(paste0(k, "-dmu"), sgn(fmt(r$dmu, 2))); put(paste0(k, "-d"), fmti(r$dist_pc))
  put(paste0(k, "-wing"), fmti(r$n_member_wing)); put(paste0(k, "-nfit"), fmti(r$n_fit)) }
# 표준화·측광 검증
std <- D |> filter(is.finite(rms_V))
put("NStd", nrow(std)); put("NStdFail", sum(!is.finite(D$rms_V)))
put("RmsVmin", fmt(min(std$rms_V), 3)); put("RmsVmax", fmt(max(std$rms_V), 3)); put("RmsVmed", fmt(median(std$rms_V), 3))
put("RmsBVmin", fmt(min(std$rms_BV), 3)); put("RmsBVmax", fmt(max(std$rms_BV), 3)); put("RmsBVmed", fmt(median(std$rms_BV), 3))
put("NStdOK", sum(std$rms_V <= 0.05 & std$rms_BV <= 0.05))
put("NcmpMin", fmti(min(std$n_comp_V))); put("NcmpMax", fmti(max(std$n_comp_V))); put("NcmpMed", fmti(median(std$n_comp_V)))
put("kVmin", fmt(min(std$k_V), 3)); put("kVmax", fmt(max(std$k_V), 3))
put("kcmin", fmt(min(std$k_c), 3)); put("kcmax", fmt(max(std$k_c), 3))
put("NSpatialV", sum(std$spatial_V > 0, na.rm = TRUE)); put("NSpatialBV", sum(std$spatial_BV > 0, na.rm = TRUE))
for (s in unique(std$sys)) {
  x <- std |> filter(sys == s)
  put(paste0("RmsV", s), fmt(median(x$rms_V), 3)); put(paste0("RmsBV", s), fmt(median(x$rms_BV), 3))
  put(paste0("NStd", s), nrow(x))
}
put("NPSF", sum(D$phot_method == "psf", na.rm = TRUE)); put("NPSFGlob", sum(D$phot_method == "psf" & D$kind == "globular", na.rm = TRUE)); put("NJobsGlob", sum(D$kind == "globular")); put("NAper", sum(D$phot_method == "aper", na.rm = TRUE))
pa <- D |> filter(is.finite(psf_minus_ap_V_med))
put("PsfApMed", fmt(median(pa$psf_minus_ap_V_med), 3)); put("PsfApRsdMed", fmt(median(pa$psf_minus_ap_V_rsd), 3))
put("NPsfApOut", sum(abs(pa$psf_minus_ap_V_med) > 0.05))
qs <- D |> filter(is.finite(qstd_psf_rmsV), is.finite(qstd_aper_rmsV))
put("NQstd", nrow(qs))
put("QPsfV", fmt(median(qs$qstd_psf_rmsV), 3)); put("QApV", fmt(median(qs$qstd_aper_rmsV), 3))
put("QPsfBV", fmt(median(qs$qstd_psf_rmsBV), 3)); put("QApBV", fmt(median(qs$qstd_aper_rmsBV), 3))
put("NQpsfBetterBV", sum(qs$qstd_psf_rmsBV < qs$qstd_aper_rmsBV)); put("NQpsfBetterV", sum(qs$qstd_psf_rmsV < qs$qstd_aper_rmsV))
gs <- D |> filter(is.finite(gaia_dV_short_n), gaia_dV_short_n >= 10)
put("NGaiaShortJobs", nrow(gs)); put("NGaiaShortStars", fmti(sum(gs$gaia_dV_short_n)))
put("GaiaShortMed", fmt(median(gs$gaia_dV_short_med), 3)); put("GaiaShortRsd", fmt(median(gs$gaia_dV_short_rsd), 3))
gw <- D |> filter(is.finite(gaia_dV_wing_n), gaia_dV_wing_n >= 10)
put("NGaiaWingJobs", nrow(gw)); put("NGaiaWingStars", fmti(sum(gw$gaia_dV_wing_n)))
put("GaiaWingMed", fmt(median(gw$gaia_dV_wing_med), 3)); put("GaiaWingRsd", fmt(median(gw$gaia_dV_wing_rsd), 3))
put("GaiaWingRsdMax", fmt(max(gw$gaia_dV_wing_rsd), 2))
sj <- D |> filter(is.finite(short_V_rms), short_used)
put("ShortJoinRmsMed", fmt(median(sj$short_V_rms), 3))
put("NVarCand", fmti(sum(D$n_member_var, na.rm = TRUE)))
# GOOD 문헌 비교(작업 단위, 다중 노출)
gj <- DM |> filter(verdict == "GOOD") |> mutate(lit = ifelse(kind == "globular", Harris_Rsun_kpc * 1000, HR23_dist50),
                     dmu = mM0 - (5 * log10(lit) - 5), rel = dist_pc / lit - 1)
put("GoodJobN", nrow(gj))
put("GoodJobDmuMed", fmt(median(gj$dmu), 2)); put("GoodJobAbsDmuMed", fmt(median(abs(gj$dmu)), 2))
put("GoodJobRelMed", pc(median(abs(gj$rel)))); put("GoodJobRelMax", pc(max(abs(gj$rel))))
put("GoodJobDmuMin", fmt(min(gj$dmu), 2)); put("GoodJobDmuMax", fmt(max(gj$dmu), 2))
put("GoodJobSigMed", fmt(median((gj$mM0_84 - gj$mM0_16) / 2), 2))
cg <- CC |> filter(set == "GOOD")
etot <- sqrt(cg$e_mM0^2 + ifelse(is.finite(cg$e_mu_lit), cg$e_mu_lit, 0)^2)
put("NGoodCl", nrow(cg)); put("NClMargOnly", sum(CC$set == "MARGINAL")); put("NClDist", nrow(CC))
put("NClNot", n_distinct(D$cluster) - nrow(CC))
put("GoodClAbsDmuMed", fmt(median(abs(cg$dmu)), 2)); put("GoodClRelMed", pc(median(abs(cg$rel))))
put("GoodClRelMax", pc(max(abs(cg$rel))))
put("GoodClDmuMean", fmt(mean(cg$dmu), 2)); put("GoodClDmuSD", fmt(sd(cg$dmu), 2))
put("GoodClN1sig", sum(abs(cg$dmu) <= etot)); put("GoodClN2sig", sum(abs(cg$dmu) <= 2 * etot))
for (i in seq_len(nrow(CC))) {
  r <- CC[i, ]; k <- r$cluster
  put(paste0(k, "-mM0"), fmt(r$mM0, 2)); put(paste0(k, "-emM0"), fmt(r$e_mM0, 2))
  put(paste0(k, "-d"), fmti(r$dist)); put(paste0(k, "-d16"), fmti(r$d16)); put(paste0(k, "-d84"), fmti(r$d84))
  put(paste0(k, "-ed"), fmti((r$d84 - r$d16) / 2))
  put(paste0(k, "-lit"), fmti(r$lit)); put(paste0(k, "-dmu"), sgn(fmt(r$dmu, 2)))
  put(paste0(k, "-rel"), sgn(pc(r$rel)))
  put(paste0(k, "-E"), fmt(r$EBV, 3)); put(paste0(k, "-SF11"), fmt(r$EBV_SF11, 3)); put(paste0(k, "-SFD"), fmt(r$EBV_SFD, 3))
  put(paste0(k, "-B19"), fmt(r$EBV_B19_p50, 3)); put(paste0(k, "-HRE"), fmt(r$EBV_HR23, 3)); put(paste0(k, "-HarE"), fmt(r$Harris_EBV, 3))
  put(paste0(k, "-n"), r$n); put(paste0(k, "-b"), fmt(abs(r$b), 1))
  if (is.finite(r$spread)) put(paste0(k, "-spread"), fmt(r$spread, 2))
}
for (i in seq_len(nrow(D))) {
  r <- D[i, ]; k <- r$job
  put(paste0(k, "-fitE"), fmt(r$fit_EBV, 3)); put(paste0(k, "-fitE16"), fmt(r$fit_EBV16, 3)); put(paste0(k, "-fitE84"), fmt(r$fit_EBV84, 3))
  put(paste0(k, "-E"), fmt(r$EBV_adopted, 3)); put(paste0(k, "-Eerr"), fmt(r$EBV_adopted_err, 3))
  put(paste0(k, "-mMV"), fmt(r$mMV_adopted, 2)); put(paste0(k, "-mM0"), fmt(r$mM0, 2))
  put(paste0(k, "-emM0"), fmt((r$mM0_84 - r$mM0_16) / 2, 2))
  put(paste0(k, "-stat"), fmt(r$mM0_err_stat, 2)); put(paste0(k, "-sys"), fmt(r$mM0_err_sys, 2))
  put(paste0(k, "-d"), fmti(r$dist_pc)); put(paste0(k, "-age"), fmt(r$logAge_adopted, 2))
  put(paste0(k, "-fitage"), fmt(r$fit_logAge, 2)); put(paste0(k, "-litage"), fmt(r$lit_logAge_HR23, 2))
  put(paste0(k, "-nfit"), fmti(r$n_fit)); put(paste0(k, "-nmem"), fmti(r$n_member))
  put(paste0(k, "-Vlim"), fmt(r$V_lim95, 1)); put(paste0(k, "-VTO"), fmt(r$V_TO_expected, 1))
  put(paste0(k, "-VHB"), fmt(r$V_HB_obs, 2)); put(paste0(k, "-VHBH"), fmt(r$V_HB_Harris, 2))
  put(paste0(k, "-dHB"), fmti(r$dist_pc_HB)); put(paste0(k, "-mM0HB"), fmt(r$mM0_HB, 2))
  put(paste0(k, "-rmsV"), fmt(r$rms_V, 3)); put(paste0(k, "-rmsBV"), fmt(r$rms_BV, 3))
  put(paste0(k, "-ncmp"), fmti(r$n_comp_V)); put(paste0(k, "-nvar"), fmti(r$n_member_var))
  put(paste0(k, "-Vbm"), fmt(r$V_bright_main, 1)); put(paste0(k, "-Vba"), fmt(r$V_bright_all, 1))
  put(paste0(k, "-mshort"), fmti(r$n_member_from_short)); put(paste0(k, "-mwing"), fmti(r$n_member_wing)); put(paste0(k, "-nHB"), fmti(r$HB_n))
  put(paste0(k, "-Vmin"), fmt(r$V_member_min, 1)); put(paste0(k, "-Vmax"), fmt(r$V_member_max, 1))
}
hb <- D |> filter(kind == "globular", is.finite(dist_pc_HB))
for (k in unique(hb$cluster)) {
  x <- hb |> filter(cluster == k)
  put(paste0(k, "-dHBmin"), fmti(min(x$dist_pc_HB))); put(paste0(k, "-dHBmax"), fmti(max(x$dist_pc_HB))); put(paste0(k, "-nHB"), nrow(x))
}
gl <- D |> filter(kind == "globular", is.finite(V_lim95))
put("GCVlimMin", fmt(min(gl$V_lim95), 1)); put("GCVlimMax", fmt(max(gl$V_lim95), 1))
put("GCVTOMin", fmt(min(gl$V_TO_expected, na.rm = TRUE), 1)); put("GCVTOMax", fmt(max(gl$V_TO_expected, na.rm = TRUE), 1))
gld <- D |> filter(kind == "globular", is.finite(dist_pc))
for (k in unique(gld$cluster)) { x <- gld |> filter(cluster == k)
  put(paste0(k, "-dmin"), fmti(min(x$dist_pc))); put(paste0(k, "-dmax"), fmti(max(x$dist_pc))); put(paste0(k, "-njobs"), nrow(x)) }
src <- D |> filter(verdict %in% c("GOOD", "MARGINAL")) |> count(EBV_adopted_src)
cat("채택 소광 출처:\n"); print(src)
put("NEfit", sum(src$n[grepl("^맞춤\\(사진측광", src$EBV_adopted_src)]))
put("NEfitUser", sum(src$n[grepl("사용자", src$EBV_adopted_src)]))
put("NEHarris", sum(src$n[grepl("Harris", src$EBV_adopted_src)]))
put("NEHR", sum(src$n[grepl("HR23", src$EBV_adopted_src)]))
put("NEB19", sum(src$n[grepl("Bayestar", src$EBV_adopted_src)]))
put("NESF", sum(src$n[grepl("SF11", src$EBV_adopted_src)]))
fe <- D |> filter(verdict == "GOOD", kind != "globular", is.finite(fit_EBV), is.finite(HR23_AV50))
put("NfitHR", nrow(fe)); put("fitHRmed", fmt(median(fe$fit_EBV - fe$HR23_AV50 / 3.1), 3))
put("fitHRmad", fmt(median(abs(fe$fit_EBV - fe$HR23_AV50 / 3.1)), 3))
np <- D |> filter(verdict == "NOT POSSIBLE")
put("NNotStd", sum(grepl("표준화", np$reasons))); put("NNotNoMem", sum(grepl("멤버 목록 없음", np$reasons)))
put("NNotFewMem", sum(!grepl("표준화|멤버 목록 없음", np$reasons)))
cat("NOT POSSIBLE 사유:\n"); print(np |> select(job, reasons), n = 50)
cat("MARGINAL 사유:\n"); print(marg |> select(job, reasons), n = 50)

# ------------------------------------------------------------------ 모의 심사(2026-10-12) 반영 수치
# 카메라 이득(08_01 진단: output/cmd/cmd_job_diagnostics.csv) — CMOS(R1) 이득 설정이 밤마다 같지 않음
dg <- rd("cmd_job_diagnostics.csv") |> mutate(gain = suppressWarnings(as.numeric(gain)), egain = suppressWarnings(as.numeric(egain)))
dgR <- dg |> filter(grepl("ASI6200", job), is.finite(gain)) |> distinct(job, gain, egain)
gtab <- dgR |> count(gain, egain) |> arrange(gain)
if (nrow(gtab) >= 2) {
  hi <- gtab[which.max(gtab$gain), ]; lo <- gtab[which.min(gtab$gain), ]
  put("HighGain", fmt(hi$gain, 0)); put("HighEgain", fmt(hi$egain, 4)); put("StdGain", fmt(lo$gain, 0)); put("StdEgain", fmt(lo$egain, 3))
  put("EgainRatio", fmt(lo$egain / hi$egain, 1)); put("GainSatMag", fmt(2.5 * log10(lo$egain / hi$egain), 1))
  hjobs <- dgR$job[dgR$gain == hi$gain]
  put("HighGainDate", paste(sort(unique(unlist(strsplit(D$nights[D$job %in% hjobs], ";")))), collapse = ", "))
  put("NHighGainJobs", length(hjobs))
  # 이득 높은 밤의 V 긴 노출이 하늘 밝기 QC 로 빠진 장수
  hv <- dg |> filter(job %in% hjobs, filter == "V") |> group_by(job) |>
    summarise(nrej = sum(as.numeric(rej_sky_bright), na.rm = TRUE), nall = sum(as.numeric(n_frames)),
              texp_rej = paste(unique(exptime[as.numeric(rej_sky_bright) > 0]), collapse = ","), .groups = "drop")
  for (k in seq_len(nrow(hv))) { cl <- sub("__.*", "", hv$job[k]); put(paste0("HG-", cl, "-Vrej"), hv$nrej[k]); put(paste0("HG-", cl, "-Vall"), hv$nall[k]) }
  put("HGVrejExp", fmt(as.numeric(strsplit(hv$texp_rej[1], ",")[[1]][1]), 0))
  put("HGVrejSum", sum(hv$nrej))
  # 표준 이득 R1 다중 노출 작업의 30 s 짧은 스택 밝은 끝
  stdR <- D |> filter(combo == "RiLA600_ASI6200MMPro_3bin", !job %in% hjobs, multi, is.finite(V_bright_all), as.logical(short_used))
  put("R1StdVbrMin", fmt(min(stdR$V_bright_all), 1)); put("R1StdVbrMax", fmt(max(stdR$V_bright_all), 1)); put("NR1Std", nrow(stdR))
  hgR <- D |> filter(job %in% hjobs)
  put("R1HGVbr", fmt(median(hgR$V_bright_all, na.rm = TRUE), 1))
  put("R1HGwing", sum(hgR$n_member_wing, na.rm = TRUE))
}
# 짧은 스택으로 되살린 멤버: 다중 노출 작업만
put("NMemShortMulti", fmti(sum(DM$n_member_from_short, na.rm = TRUE))); put("NMemShortMultiJobs", sum(DM$n_member_from_short > 0, na.rm = TRUE))
# 적색화: 성단 기준(Table 결합값) vs HR23
cgE <- CC |> filter(set == "GOOD", kind != "globular")
put("fitHRmadCl", fmt(median(abs(cgE$EBV - cgE$EBV_HR23)), 3)); put("NfitHRCl", nrow(cgE))
put("NGC2682-rel1", sgn(fmt(100 * CC$rel[CC$cluster == "NGC2682"], 1)))
# 소광 예외가 적용된 작업
uj <- D |> filter(grepl("사용자", EBV_adopted_src))
put("UserFitJobs", paste(sprintf("NGC~%s %s", sub("^NGC", "", uj$cluster), uj$sys), collapse = ", "))
# 핵심 등급 색 오차가 평가되지 않은 GOOD 작업
put("NKeyNA", sum(D$verdict == "GOOD" & !is.finite(D$e_BV_at_key)))
# 판정별 문헌 차(작업 단위; 구상은 Harris)
vj <- D |> filter(verdict %in% c("GOOD", "MARGINAL"), is.finite(mM0)) |>
  mutate(lit = ifelse(kind == "globular", Harris_Rsun_kpc * 1000, HR23_dist50), dmu = mM0 - (5 * log10(lit) - 5))
for (v in c("GOOD", "MARGINAL")) { x <- vj |> filter(verdict == v); k <- if (v == "GOOD") "VG" else "VM"
  put(paste0(k, "N"), nrow(x)); put(paste0(k, "AbsDmuMed"), fmt(median(abs(x$dmu)), 2)); put(paste0(k, "AbsDmuMax"), fmt(max(abs(x$dmu)), 2))
  put(paste0(k, "Nout"), sum(abs(x$dmu) > 0.3)) }
# 구상성단: HR23 Gaia 거리 기준 Δμ (결합값, 작업별)
for (cl in c("M3", "M13")) {
  r <- CC |> filter(cluster == cl); g <- refs |> filter(cluster == cl)
  if (nrow(r) && nrow(g)) {
    put(paste0(cl, "-litHR"), fmti(g$HR23_dist50)); put(paste0(cl, "-dmuHR"), sgn(fmt(r$mM0 - (5 * log10(g$HR23_dist50) - 5), 2)))
    jj <- D |> filter(cluster == cl, is.finite(mM0)) |> mutate(d = mM0 - (5 * log10(g$HR23_dist50) - 5))
    put(paste0(cl, "-dmuHRmin"), sgn(fmt(min(jj$d), 2))); put(paste0(cl, "-dmuHRmax"), sgn(fmt(max(jj$d), 2)))
  }
}
# 구상성단: Baumgardt & Vasiliev 2021 (Gaia EDR3+HST) 거리 기준 Δμ ('끝(5차)', lit_dist_BV21)
if ("lit_dist_BV21" %in% names(D)) for (cl in c("M3", "M13")) {
  r <- CC |> filter(cluster == cl); bv <- D$lit_dist_BV21[D$cluster == cl][1]; ebv <- D$lit_e_dist_BV21[D$cluster == cl][1]
  if (nrow(r) && is.finite(bv)) {
    put(paste0(cl, "-litBV"), fmti(bv)); put(paste0(cl, "-elitBV"), fmti(ebv)); put(paste0(cl, "-dmuBV"), sgn(fmt(r$mM0 - (5 * log10(bv) - 5), 2)))
    jj <- D |> filter(cluster == cl, is.finite(mM0)) |> mutate(d = mM0 - (5 * log10(bv) - 5))
    put(paste0(cl, "-dmuBVmin"), sgn(fmt(min(jj$d), 2))); put(paste0(cl, "-dmuBVmax"), sgn(fmt(max(jj$d), 2)))
  }
}
# 계통 바닥값을 더했을 때의 1σ 포함
etf <- sqrt(cg$e_mM0^2 + ifelse(is.finite(cg$e_mu_lit), cg$e_mu_lit, 0)^2 + SYS_FLOOR^2)
put("SysFloor", fmt(SYS_FLOOR, 2)); put("GoodClN1sigFloor", sum(abs(cg$dmu) <= etf))
put("GoodClDmuNneg", sum(cg$dmu < 0)); put("GoodClDmuSE", fmt(sd(cg$dmu) / sqrt(nrow(cg)), 3))
# M67 GSON300 작업 실패 원인(08_01 진단)
mg <- dg |> filter(job == "NGC2682__GSON300_STF-8300M-SN1709_1bin", filter == "V")
if (nrow(mg)) { put("M67G1-Vall", sum(as.numeric(mg$n_frames))); put("M67G1-Vqc", sum(as.numeric(mg$n_qc_pass)))
  put("M67G1-Vstack", sum(as.numeric(mg$n_stacked))); put("M67G1-Valignfail", sum(as.numeric(mg$n_align_fail))) }
# G3 FWHM
g3 <- D |> filter(sys == "G3"); put("G3FwhmMin", fmt(min(g3$fwhmV, na.rm = TRUE), 1)); put("G3FwhmMax", fmt(max(g3$fwhmV, na.rm = TRUE), 1))
oth <- D |> filter(sys != "G3"); put("OthFwhmMin", fmt(min(oth$fwhmV, na.rm = TRUE), 1)); put("OthFwhmMax", fmt(max(oth$fwhmV, na.rm = TRUE), 1))
put("G3ScaleRatio", fmt(100 * (S1$scale[S1$sys == "G3"] / S1$scale[S1$sys == "G2"] - 1), 1))
# NOT POSSIBLE 이유 수(갱신)
# ------------------------------------------------------------------ 견고성 점검(Code/R/cmd_robustness.R, '끝(4차)')
num0 <- function(x) suppressWarnings(as.numeric(x))
lit_mu <- function(cl) { r <- refs[refs$cluster == cl, ]; if (r$kind == "globular") 5 * log10(r$Harris_Rsun_kpc * 1000) - 5 else 5 * log10(r$HR23_dist50) - 5 }
# (1) h·χ Per 소광 예외 대 원래 규칙(작업 단위) → 주 결과(GOOD 다중 노출 결합)에서 NGC 869 가 어떻게 바뀌나
xr <- rd("cmd_extinction_rule_comparison.csv") |> filter(level == "job") |>
  mutate(across(c(mM0_exception, mM0_rule, err_rule, dist_rule, dist_exception, EBV_rule, d_dist_pct), num0), exception_applied = as.logical(exception_applied))
CCr <- CC
for (cl in unique(xr$cluster)) {
  jj <- DM |> filter(cluster == cl, verdict == "GOOD")
  if (!nrow(jj) || !cl %in% CCr$cluster) next
  rr <- xr |> filter(job %in% jj$job)
  if (!any(rr$exception_applied)) next
  w <- 1 / pmax(rr$err_rule, 0.01)^2
  m <- sum(w * rr$mM0_rule) / sum(w)
  CCr$mM0[CCr$cluster == cl] <- m; CCr$dmu[CCr$cluster == cl] <- m - lit_mu(cl)
  CCr$rel[CCr$cluster == cl] <- 10^((m - lit_mu(cl)) / 5) - 1
  put(paste0("Rule-", cl, "-d"), fmti(10^(m / 5 + 1))); put(paste0("Rule-", cl, "-dmu"), sgn(fmt(m - lit_mu(cl), 2)))
  put(paste0("Rule-", cl, "-rel"), sgn(fmt(100 * (10^((m - lit_mu(cl)) / 5) - 1), 0))); put(paste0("Rule-", cl, "-E"), fmt(rr$EBV_rule[1], 3))
}
cgr <- CCr |> filter(set == "GOOD")
put("RuleGoodClRelMed", fmt(100 * median(abs(cgr$rel)), 0)); put("RuleGoodClRelMax", fmt(100 * max(abs(cgr$rel)), 0))
put("RuleGoodClAbsDmuMed", fmt(median(abs(cgr$dmu)), 2))
xa <- xr |> filter(exception_applied)
put("RuleNjobs", nrow(xa))
g869 <- paste(DM$sys[DM$cluster == "NGC869" & DM$verdict == "GOOD"], collapse = "$\\cdot$")
ruleS <- sprintf("규칙대로 SF11 비교를 적용하면 NGC~869에는 \\textcite{Hunt2023_OCcensus}의 $E(B-V)=%s$\\가 채택되어, 주 결과(가능 관측 세트 %s)의 거리는 %s~pc($\\Delta\\mu=%s$, %s%%)가 되고 가능 판정 성단 %d개의 거리 차는 중앙값 %s%%(최대 %s%%)가 된다(Table~\\ref{table:results}의 값은 예외를 적용한 것이다).",
                 pv[["Rule-NGC869-E"]], g869, pv[["Rule-NGC869-d"]], pv[["Rule-NGC869-dmu"]], pv[["Rule-NGC869-rel"]], nrow(cgr),
                 pv[["RuleGoodClRelMed"]], pv[["RuleGoodClRelMax"]])
put("RuleSentence", ruleS)
# (2) 민감도: 금속량 ±0.2 dex, R_V 2.8/3.4, 넓은 나이 격자(성단 단위 Δ(m−M)_0)
sn <- rd("cmd_sensitivity.csv") |> mutate(d_mM0 = num0(d_mM0))
snc <- sn |> filter(level == "cluster")
if (!nrow(snc)) snc <- sn |> group_by(test, cluster) |> summarise(d_mM0 = median(d_mM0, na.rm = TRUE), .groups = "drop")
sstat <- function(t) { x <- snc |> filter(test == t); c(med = median(x$d_mM0, na.rm = TRUE), mx = max(abs(x$d_mM0), na.rm = TRUE)) }
for (t in c("MHm0.2", "MHp0.2", "RV2.8", "RV3.4", "agewide")) { v <- sstat(t); k <- gsub("[.]", "", t)
  put(paste0("Sens", k, "Med"), sgn(fmt(v["med"], 2))); put(paste0("Sens", k, "Max"), fmt(v["mx"], 2)) }
vch <- sn |> filter(level == "job", verdict_base != verdict_variant)
put("SensVerdictChanged", nrow(vch))
put("SensVerdictChangedTxt", if (nrow(vch)) paste(sprintf("%s(%s에서 %s$\\to$%s)", sub("__.*", "", vch$job) |> sub(pattern = "NGC2682", replacement = "M67"), c(MHm0.2 = "[M/H] $-0.2$~dex", MHp0.2 = "[M/H] $+0.2$~dex", RV2.8 = "$R_V=2.8$", RV3.4 = "$R_V=3.4$", agewide = "넓은 나이 격자")[vch$test], VKO[vch$verdict_base], VKO[vch$verdict_variant]), collapse = ", ") else "없음")
# 총 오차(통계 ⊕ 영점 계통 ⊕ 금속량·R_V 모형): 작업별 mM0_err_total_model 을 같은 가중으로 결합
sy <- rd("cmd_distances_systematic.csv") |> mutate(across(c(mM0_err_sys, mM0_err_sysfloor, mM0_err_total, mM0_err_total_model, sig_MH, sig_RV), num0))
put("SigZP", fmt(median(sy$mM0_err_sysfloor, na.rm = TRUE), 3))
cg <- CC |> filter(set == "GOOD")   # etot 열이 붙은 뒤 다시 뽑음
etm <- cg$etot
etm2 <- sqrt(etm^2 + ifelse(is.finite(cg$e_mu_lit), cg$e_mu_lit, 0)^2)
put("GoodClN1sigModel", sum(abs(cg$dmu) <= etm2)); put("GoodClEModelMed", fmt(median(etm), 2))
put("GoodClEModelMin", fmt(min(etm), 2)); put("GoodClEModelMax", fmt(max(etm), 2))
put("GoodClEModelPct", fmt(100 * (10^(median(etm) / 5) - 1), 0))
for (i in seq_len(nrow(CC))) put(paste0(CC$cluster[i], "-etot"), fmt(CC$etot[i], 2))
sensS <- sprintf("중원소 함량을 $\\pm0.2$~dex 바꾸면 성단의 $(m-M)_0$\\은 중앙값 %s/%s등급(최대 %s), $R_V$\\를 2.8/3.4로 바꾸면 %s/%s등급(최대 %s), 나이 격자를 넓히면 중앙값 %s등급(최대 %s) 변하였고, 판정이 바뀐 관측 세트는 %s이었다.",
                  pv[["SensMHm02Med"]], pv[["SensMHp02Med"]], max(num0(pv[["SensMHm02Max"]]), num0(pv[["SensMHp02Max"]])) |> fmt(2),
                  pv[["SensRV28Med"]], pv[["SensRV34Med"]], max(num0(pv[["SensRV28Max"]]), num0(pv[["SensRV34Max"]])) |> fmt(2),
                  pv[["SensagewideMed"]], pv[["SensagewideMax"]], pv[["SensVerdictChangedTxt"]])
put("SensSentence", sensS)
# (3) 판정 진단: 기준별로 실제 평가된 작업 수, 나이 격자 끝, 문턱 ±50 % 민감도
vd <- rd("cmd_verdict_diagnostics.csv") |> filter(verdict %in% c("GOOD", "MARGINAL")) |>
  mutate(across(c(n_fit, rms_V, rms_BV, ms_span_mag, e_BV_at_key, frac_member_crowd, sig_mM0, d_mu_ref), num0),
         across(c(ok_TO_sat, ok_gc_depth, age_at_grid_edge), as.logical))
put("NAgeEdgeMarg", sum(vd$age_at_grid_edge & vd$verdict == "MARGINAL", na.rm = TRUE)); put("NAgeEdgeGood", sum(vd$age_at_grid_edge & vd$verdict == "GOOD", na.rm = TRUE))
put("NEvKey", sum(is.finite(vd$e_BV_at_key))); put("NEvAll", nrow(vd))
own_pm <- vd$job %in% D$job[grepl("자체", D$member_src)]
reclass <- function(f) {   # f < 1: 문턱을 느슨하게, f > 1: 엄격하게
  ok <- vd$n_fit >= 30 * f & vd$rms_V <= 0.05 / f & vd$rms_BV <= 0.05 / f & vd$ms_span_mag >= 2 * f &
    (!is.finite(vd$e_BV_at_key) | vd$e_BV_at_key <= 0.05 / f) & (!is.finite(vd$frac_member_crowd) | vd$frac_member_crowd <= 0.5 / f) &
    vd$sig_mM0 <= 0.5 / f & (vd$ok_TO_sat %in% c(TRUE, NA)) & (vd$ok_gc_depth %in% c(TRUE, NA)) & !own_pm
  ok %in% TRUE
}
base_ok <- vd$verdict == "GOOD"
for (f in c(0.5, 1.5)) { ok <- reclass(f); k <- if (f < 1) "Loose" else "Strict"
  put(paste0("Thr", k, "NGood"), sum(ok)); put(paste0("Thr", k, "AbsDmuMed"), fmt(median(abs(vd$d_mu_ref[ok]), na.rm = TRUE), 2))
  put(paste0("Thr", k, "AbsDmuMax"), fmt(max(abs(vd$d_mu_ref[ok]), na.rm = TRUE), 2))
  put(paste0("Thr", k, "Nout"), sum(abs(vd$d_mu_ref[ok]) > 0.3, na.rm = TRUE)) }
ae <- vd |> filter(age_at_grid_edge %in% TRUE) |> left_join(D |> select(job, sys), by = "job") |> group_by(cluster) |>
  summarise(s = paste(sys, collapse = "·"), .groups = "drop")
put("AgeEdgeJobs", if (nrow(ae)) paste(sprintf("%s %s", sub("^NGC", "NGC~", ae$cluster), ae$s), collapse = ", ") else "없음")
put("ThrBaseCheck", sum(reclass(1) == base_ok))
thrS <- sprintf("가능 판정의 문턱값을 모두 50%% 느슨하게 하면 가능 관측 세트는 %s개($|\\Delta\\mu|$ 중앙값 %s, 최대 %s등급)로 늘며 0.3등급 넘는 이탈 %s개가 섞여 들어오고, 50%% 엄격하게 하면 %s개(중앙값 %s, 최대 %s등급)로 줄지만 정확도는 나아지지 않는다. 현재 문턱은 큰 이탈을 막는 최소한의 기준으로 기능한다.",
                pv[["ThrLooseNGood"]], pv[["ThrLooseAbsDmuMed"]], pv[["ThrLooseAbsDmuMax"]], pv[["ThrLooseNout"]], pv[["ThrStrictNGood"]], pv[["ThrStrictAbsDmuMed"]], pv[["ThrStrictAbsDmuMax"]])
put("ThrSentence", thrS)
# 작업별 Δμ(문헌 기준)
for (i in seq_len(nrow(D))) { r <- D[i, ]; if (is.finite(r$mM0)) put(paste0(r$job, "-dmu"), sgn(fmt(r$mM0 - lit_mu(r$cluster), 2))) }
put("VGAbsDmuMax", fmt(max(abs(vj$dmu[vj$verdict == "GOOD"])), 2))

# 소프트웨어 판(parks_EXOPlanet 환경, 2026-10-12 확인)과 등시선 조회일(등시선 파일 머리글)
put("VerPhotutils", "3.0.0"); put("VerAstroalign", "2.6.2"); put("VerSep", "1.4.1"); put("VerAstropy", "8.0.0"); put("VerAstap", "2026.09.19")
isoh <- readLines(iso_path(refs$iso_file[1]), n = 1)
put("CmdQueryDate", format(as.Date(strptime(sub(".* on ", "", isoh), "%a %b %d %H:%M:%S UTC %Y", tz = "UTC")), "%Y-%m-%d"))

esc <- function(s) gsub("%", "\\\\%", s)
lines <- c("% 자동 생성: scripts/make_tables_numbers.R — 손으로 고치지 말 것",
           sprintf("%% 생성 %s, 입력 output/cmd/cmd_distances.csv (%s)", format(Sys.time(), "%Y-%m-%d %H:%M"),
                   format(file.mtime(results_path("cmd_distances.csv")), "%Y-%m-%d %H:%M")),
           "\\makeatletter")
# 음수 부호: 하이픈 대신 수학 빼기 기호(본문·수식 어디서나 쓰이도록 \ensuremath). 2025-09 같은 범위·날짜와 -- 는 그대로.
minus <- function(s) gsub("(^|[^0-9A-Za-z}-])-([0-9])", "\\1\\\\ensuremath{-}\\2", s, perl = TRUE)
for (k in names(pv)) lines <- c(lines, sprintf("\\@namedef{pv@%s}{%s}", k, minus(esc(as.character(pv[[k]])))))
lines <- c(lines, "\\makeatother")
writeLines(lines, file.path(PAPER, "sub", "numbers.tex"))
cat(sprintf("수치 %d개 → sub/numbers.tex, 표 4개 → sub/tab_*.tex\n", length(pv)))
