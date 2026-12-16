# _common.R — shared setup for every R script in this repository
#             이 저장소의 모든 R 스크립트가 맨 처음 읽는 공통 설정
#
# English
#   Every script starts with   source("code/R/_common.R")   and is run from the
#   repository root, e.g.      Rscript figures/scripts/make_tables_numbers.R
#   This file provides
#     * the packages the scripts use (loaded quietly),
#     * folder helpers:
#         REPO / PROJ          repository root
#         results_path(...)    results/...   processed results shipped with the paper
#         proj_path(...)       <repo>/...    (pipeline scripts: output/cmd/... inputs)
#         out_path(...)        output/...    (created when needed; not tracked by git)
#         job_path(job, ...)   per-job folder: <data root>/C5-CMD/_cmd/<job>/ when the raw-data
#                              archive is given by ASTRO_DATA_DIR, otherwise results/jobs/<job>/
#         iso_path(f)          an isochrone file named in cmd_references.csv (iso_file column):
#                              <repo>/<f> if it exists (fresh 08_03 run), else results/isochrones/<name>
#     * the figure style theme_exo(), colour palette PAL_EXO, save_fig() and small statistics helpers.
#   Calculations are the same as in the observatory's original _common.R; only the folder
#   handling was adapted to this repository.
#
# 한국어
#   모든 스크립트는 맨 위에서 source("code/R/_common.R") 를 부르고 저장소 맨 위 폴더에서 실행한다.
#   폴더 도우미(results_path, out_path, job_path, iso_path), 그림 양식(theme_exo, PAL_EXO, save_fig),
#   통계 도우미(wmean, rsd, describe1)를 정의한다. 원래 _common.R 과 계산은 같고 폴더 처리만 바꿨다.
#
# Packages (R >= 4.3; tested with R 4.5.3) / 필요한 패키지 — install with  Rscript code/R/install_packages.R
#   readr, dplyr, tidyr, purrr, stringr, tibble, ggplot2, scales, patchwork, ragg, systemfonts,
#   jsonlite, Rcpp (cmd_fit.R, optional speed-up), sysfonts (only for its Liberation Sans font files)

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(ggplot2); library(scales); library(patchwork)
  library(ragg)
})

# ------------------------------------------------------------------ folders / 폴더
# REPO = the working directory if it holds README.md and code/, otherwise the first parent that does.
# REPO = 작업 폴더에 README.md 와 code/ 가 있으면 그곳, 아니면 위로 올라가며 찾는다.
.find_repo <- function(start = getwd()) {
  d <- normalizePath(start, winslash = "/")
  repeat {
    if (file.exists(file.path(d, "README.md")) && dir.exists(file.path(d, "code"))) return(d)
    up <- dirname(d)
    if (up == d) stop("Run the script from the repository root (the folder with README.md and code/).")
    d <- up
  }
}
REPO <- .find_repo()
assign("PROJ", REPO, envir = globalenv())
setwd(REPO)

proj_path <- function(...) file.path(get("PROJ", envir = globalenv()), ...)
out_path  <- function(...) {
  p <- proj_path("output", ...)
  d <- dirname(p); if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  p
}
results_path <- function(...) file.path(REPO, "results", ...)

# Raw-data archive (only the pipeline needs it) / 원자료 위치(파이프라인만 필요) — 환경변수 ASTRO_DATA_DIR
ASTRO_DATA_DIR <- Sys.getenv("ASTRO_DATA_DIR", "")
job_path <- function(job, ...) {
  if (nzchar(ASTRO_DATA_DIR) && dir.exists(file.path(ASTRO_DATA_DIR, "C5-CMD", "_cmd", job)))
    return(file.path(ASTRO_DATA_DIR, "C5-CMD", "_cmd", job, ...))
  results_path("jobs", job, ...)
}
iso_path <- function(f) {
  p <- file.path(REPO, f)
  if (file.exists(p)) p else results_path("isochrones", basename(f))
}

# ---------------------------------------------------------------------- fonts / 글꼴
# ragg uses installed system fonts by family name. A Korean-capable sans font is preferred;
# if none is installed the generic "sans" is used. (make_figures.R registers Liberation Sans itself.)
# ragg 는 설치된 글꼴을 이름으로 쓴다. 한글 글꼴을 먼저 찾고, 없으면 sans.
.pick_font <- function(candidates, fallback = "sans") {
  have <- tryCatch(systemfonts::system_fonts()$family, error = function(e) character(0))
  hit  <- candidates[candidates %in% have]
  if (length(hit)) hit[1] else fallback
}
KO_SERIF <- .pick_font(c("NanumMyeongjo", "Noto Serif KR", "Batang"))
KO_SANS  <- .pick_font(c("NanumGothic", "Malgun Gothic", "Noto Sans KR"))

# ------------------------------------------------------------------ ggplot theme / 그림 양식
# White background, thin black frame, inward ticks (astronomy convention), minimal grid.
# 흰 배경, 얇은 검정 테두리, 안쪽 눈금(천문 관례), 최소한의 격자.
theme_exo <- function(base_size = 10, base_family = KO_SANS, grid = TRUE) {
  th <- theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.grid.major = if (grid) element_line(linewidth = 0.2, colour = "grey88")
                         else element_blank(),
      axis.ticks       = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.length = unit(-2, "pt"),          # inward ticks / 눈금 안쪽
      axis.text.x      = element_text(margin = margin(t = 5)),
      axis.text.y      = element_text(margin = margin(r = 5)),
      axis.title       = element_text(size = rel(1.0)),
      strip.background = element_rect(fill = "grey94", colour = "black", linewidth = 0.3),
      legend.key       = element_blank(),
      legend.background = element_blank(),
      plot.title       = element_text(size = rel(1.05), face = "plain"),
      plot.margin      = margin(6, 8, 6, 6)
    )
  th
}
theme_set(theme_exo())
update_geom_defaults("point", list(size = 1.1))
update_geom_defaults("line",  list(linewidth = 0.5))

# Colour-blind-safe palette (Okabe–Ito) / 색맹 안전 팔레트
PAL_EXO <- c("#000000", "#0072B2", "#D55E00", "#009E73",
             "#CC79A7", "#E69F00", "#56B4E9", "#F0E442")
scale_colour_exo <- function(...) scale_colour_manual(values = PAL_EXO, ...)
scale_color_exo  <- scale_colour_exo
scale_fill_exo   <- function(...) scale_fill_manual(values = PAL_EXO, ...)

# ------------------------------------------------------------------ saving / 그림 저장
# save_fig(plot, name, width, height, dir = "figures_R")  -> output/<dir>/<name>.{pdf,png}; size in mm
save_fig <- function(plot, name, width = 88, height = 66, units = "mm",
                     dpi = 600, formats = c("pdf", "png"), dir = "figures_R") {
  stopifnot(inherits(plot, "ggplot") || inherits(plot, "patchwork"))
  paths <- character(0)
  for (fmt in formats) {
    p <- out_path(dir, paste0(name, ".", fmt))
    dev <- switch(fmt,
      png = ragg::agg_png,
      pdf = grDevices::cairo_pdf,
      svg = svglite::svglite,
      stop("unsupported format: ", fmt))
    ggsave(p, plot, device = dev, width = width, height = height,
           units = units, dpi = dpi, bg = "white")
    paths <- c(paths, p)
  }
  message("saved: ", paste(basename(paths), collapse = ", "), "  ->  ", dirname(paths[1]))
  invisible(paths)
}

# ------------------------------------------------------------------ statistics / 통계 도우미
# Weighted mean and its standard error / 가중평균과 표준오차
wmean <- function(x, sigma) {
  ok <- is.finite(x) & is.finite(sigma) & sigma > 0
  w  <- 1 / sigma[ok]^2
  c(mean = sum(w * x[ok]) / sum(w), se = sqrt(1 / sum(w)), n = sum(ok))
}

# Robust scatter: MAD scaled to a standard deviation / 로버스트 산포(MAD 를 표준편차로 환산)
rsd <- function(x, na.rm = TRUE) stats::mad(x, constant = 1.4826, na.rm = na.rm)

# One-line summary (n / median / mean / SD / robust SD / min–max) / 기술통계 한 줄 요약
describe1 <- function(x, digits = 4) {
  x <- x[is.finite(x)]
  tibble::tibble(n = length(x), median = median(x), mean = mean(x),
                 sd = sd(x), rsd = rsd(x), min = min(x), max = max(x)) |>
    dplyr::mutate(dplyr::across(-n, ~ round(.x, digits)))
}

message("R setup loaded | repository: ", REPO, " | font: sans=", KO_SANS)
