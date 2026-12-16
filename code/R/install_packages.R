# install_packages.R — install the R packages used by code/R/*.R and figures/scripts/*.R
# code/R/*.R 와 figures/scripts/*.R 이 쓰는 R 패키지를 설치한다.
#
#   Rscript code/R/install_packages.R
#
# Tested with R 4.5.3 (2026-12, Windows 11): readr 2.2.0, dplyr 1.2.1, tidyr 1.3.2, purrr 1.2.2,
# stringr 1.6.0, tibble 3.3.1, ggplot2 4.0.5, scales 1.4.0, patchwork 1.3.2, ragg 1.5.2,
# systemfonts 1.3.4, jsonlite 2.0.0, Rcpp 1.1.2, ggrepel 0.9.8, sysfonts 0.8.9.
# R 4.5.3 에서 위 판으로 시험했다. 이미 깔린 패키지는 건너뛴다.
#   Rcpp     : optional speed-up of the χ² core in cmd_fit.R (it falls back to plain R)
#              cmd_fit.R 의 χ² 계산 가속(없으면 R 로 계산; C++ 컴파일러 필요)
#   sysfonts : only for its copy of the Liberation Sans font files (figure font, make_figures.R)
#              그림 글꼴 Liberation Sans 파일을 쓰려고 설치(리눅스는 시스템 글꼴로 대신)
pkgs <- c(
  "readr", "dplyr", "tidyr", "purrr", "stringr", "tibble",  # read CSV, reshape / CSV 읽기·정리
  "ggplot2", "scales", "patchwork", "ggrepel",              # figures / 그림
  "ragg", "systemfonts", "sysfonts",                        # PNG device, fonts / PNG 저장·글꼴
  "jsonlite", "Rcpp"                                        # JSON, C++ speed-up / JSON, 가속
)
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All R packages are already installed. / 필요한 R 패키지가 모두 설치돼 있다.")
}
