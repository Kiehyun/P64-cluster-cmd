# =============================================================================
# cmd_fit.R — Step 4: isochrone fit, adopted reddening, distance, feasibility verdict
#             4단계: 등연령곡선 맞춤·적색화 채택·거리·판정
#
# English
#   What : for each job fits PARSEC isochrones to the members on the (B−V, V) plane, giving
#          (m−M)_V, E(B−V) and log age with bootstrap errors; adopts the fitted or an independent
#          E(B−V) (rule in the comments below); (m−M)_0 = (m−M)_V − 3.1 E(B−V); verdict
#          GOOD / MARGINAL / NOT POSSIBLE (thresholds FEAS below = Table 3 of the paper);
#          inverse-variance combination per cluster.
#   Paper: Section II.3–II.4, III.1–III.2; Table 3 (criteria), Table 4 (results), Figs. 1–3.
#   In   : output/cmd/cmd_jobs.csv (08_02), output/cmd/cmd_references.csv + isochrones/ (08_03),
#          per-job star tables <job>/06_phot/cmd_<job>.csv found by job_path() in _common.R:
#          <data root>/C5-CMD/_cmd/<job>/ if ASTRO_DATA_DIR is set, else results/jobs/<job>/
#   Out  : output/cmd/cmd_distances.csv, cmd_distances_cluster.csv, cmd_fit_log.txt, figures/
#          (the paper's copies: results/cmd_distances*.csv)
#   Run  : Rscript code/R/cmd_fit.R [job ...]       (from the repository root)
#          Without raw data: copy results/cmd_jobs.csv, results/cmd_references.csv to output/cmd/
#          and results/isochrones/ to output/cmd/isochrones/ first (see README §4).
#   Public version: only paths (job_path, code/R/_common.R) and this header changed.
#
# 한국어
#   하는 일: 작업마다 구성원 별에 PARSEC 등연령곡선을 맞춰 (m−M)_V·E(B−V)·나이와 부트스트랩 오차를
#          얻고, 적색화를 채택해 (m−M)_0 와 거리를 구하며, 판정(GOOD/MARGINAL/NOT POSSIBLE; 문턱값 FEAS
#          = 논문 표 3)과 성단별 역분산 가중 결합을 한다.
#   논문  : Ⅱ장 3·4절, Ⅲ장 1·2절, 표 3·표 4, 그림 1–3.
#   실행  : 저장소 맨 위에서  Rscript code/R/cmd_fit.R
#   공개판에서 바꾼 것: 경로(job_path, code/R/_common.R)와 이 머리 주석뿐.
# =============================================================================
# cmd_fit.R — 성단 CMD 그림 + 등시선 맞춤으로 거리·소광 추정 + 거리 추정 가능성 판정 (2026-10-12)
#
# 입력(파이프라인 산출물만 읽는다 — 수치를 지어내지 않는다)
#   output/cmd/cmd_jobs.csv                       [[08_02_cmd_photometry]] 작업 요약(표준화 계수·RMS·낱장 비교)
#   output/cmd/cmd_references.csv                 [[08_03_cmd_references]] 문헌값·소광 지도·등시선 파일
#   C5-CMD/_cmd/<작업>/06_phot/cmd_<작업>.csv     별 목록(V, B−V, 오차, 표시, 멤버)
#   output/cmd/isochrones/parsec_*.dat            PARSEC 등시선(A_V = 0)
# 출력
#   output/cmd/cmd_distances.csv          작업별: 판정(GOOD/MARGINAL/NOT POSSIBLE)·근거, 맞춘 (m−M)_V·E(B−V)·logAge,
#                                         채택 소광과 그 이유, (m−M)_0, 거리[pc](16/50/84), 문헌·지도 비교
#   output/cmd/cmd_distances_cluster.csv  성단별: GOOD·MARGINAL 작업의 역분산 가중 평균
#   output/cmd/cmd_fit_log.txt            뺀 행 수·이유, 판정 근거 전부
#   output/cmd/figures/                   CMD(관측 + 소광 보정), 표준화 잔차, 낱장 비교, 거리 비교
#
# 맞춤 방법
#   별 i 와 등시선(나이 t) 사이 거리: χ²_i = min_j [((c_i − E − c_j)/σc_i)² + ((V_i − μ_V − M_j)/σV_i)²],
#   c = B−V, σc = √(e_BV² + 0.02²), σV = √(e_V² + 0.03²) (0.02·0.03 = 등시선·표준화 계통 바닥값).
#   목적함수 = Σ min(χ²_i, 9) (3σ 에서 자른 χ² — 쌍성·남은 비멤버에 강건). μ_V = (m−M)_V, A_V = 3.1·E(B−V) (R_V = 3.1 고정;
#   색에 따른 R 변화는 넣지 않음 — 한계로 기록). 나이마다 거친 격자(E 0.03, μ 0.15) → Nelder–Mead 다듬기.
#   불확도: 별을 다시 뽑는 부트스트랩 100회(최적 나이 ±1 칸에서 다시 맞춤, 통계) ⊕ 나이 축퇴(목적함수가 최솟값의
#   5% 안인 나이들의 (m−M)_0 범위 절반, 계통). 맞춤 별은 많으면 무작위 500개 16/50/84 백분위.
#
# 소광 채택(사용자 요구 2026-10-12: 성간 소광 보정)
#   ① 맞춤 E(B−V)(사진측광): 부트스트랩 σ_E ≤ 0.05 이고, 격자 끝이 아니고, SF11 시선 전체값 + 2σ + 0.03 을 넘지 않으면 채택
#      (|b| > 15° 이고 문헌 거리 > 1 kpc 인 성단은 먼지층 밖이라 SF11 과 ±(2σ + 0.03) 안이어야 함).
#   ② 아니면 독립 추정: (구상성단은 Harris E(B−V) 먼저 — HR23 의 나이·소광 신경망 값은 구상성단에 맞지 않음, 예: M13 logAge 8.97)
#      산개성단: HR23 AV50/3.1(성단 멤버 Gaia 측광) → Bayestar19(문헌 거리, 수렴·신뢰 범위) → SF11(시선 전체, 상한) 순.
#      Bayestar19 를 HR23 뒤에 둔 이유(2026-10-12 확인): 성단 거리 바로 뒤에서 적색화가 계단처럼 뛰는 시선이 많아
#      (NGC869: DM 11.6 에서 0.07 → 12.8 에서 0.44, 지도 단위) 거리 분해능 안에서 값이 크게 흔들린다.
#      독립값을 채택하면 E 를 그 값에 고정하고 μ_V 를 다시 맞춘다(그 오차에 σ_E·3.1 을 더함).
#   (m−M)_0 = (m−M)_V − 3.1·E(B−V)_채택, d = 10^((m−M)_0/5 + 1) pc.
#   사용자 결정(2026-10-12): h·χ Per(NGC869·NGC884)는 맞춤 E 가 잘 묶이면(σ ≤ 0.05, 격자 끝 아님) SF11 시선값을 넘어도 맞춤 E 를 채택
#   (USER_FIT_E). 성단 멤버로 직접 맞춘 값을 믿는다.
#
# 거리 추정 가능성 판정(맞춤 전에 자료로 계산; 문턱값은 아래 FEAS 목록)
#   NOT POSSIBLE: 표준화 실패(비교성 < 8), 멤버 목록 없음, 맞춤에 쓸 멤버 < 10.
#   GOOD        : 멤버 ≥ 30, 표준화 RMS(V·B−V) ≤ 0.05, 주계열 구간(맞춤 멤버 V 의 5–95% 범위) ≥ 2 mag,
#                 산개성단 나이 ≥ 10^8.5 이면 전향점이 포화 영역이 아님(더 젊으면 기록만 — 주계열 맞춤),
#                 전향점(산개)·수평가지(구상) 예상 등급에서의 색 오차 ≤ 0.05, 구상성단은 한계 등급이 전향점 + 0.5 보다 어두움.
#                 멤버 중 이웃 오염(crowd) 비율 ≤ 0.5(구상성단 중심부 혼잡).
#   MARGINAL    : 위를 못 채우지만 NOT POSSIBLE 도 아님. 맞춘 뒤 (m−M)_0 오차 > 0.5 mag 이거나 E 가 격자 끝이면 GOOD → MARGINAL.
#   예상 전향점·수평가지 등급 = 사전 나이(HR23 logAge50)의 등시선 + 문헌 거리·소광(HR23 MOD50·AV50, 구상은 Harris (m−M)V·V(HB)).
#   멤버 구분: HR23 Gaia 멤버(Prob ≥ 0.5)를 쓰므로 들판 별과의 구분은 멤버 목록이 맡는다. 자체 고유운동 군집(목록 없는 성단)은 MARGINAL 이 최대.
#
# 구상성단 보조 거리(수평가지): M_V(HB) = 0.16[Fe/H] + 0.84, V_HB = (B−V)_0 0–0.5 멤버의 V 중앙값 → 표의 *_HB 열(비교용).
#
# 실행(볼트 루트에서): ~/anaconda3/envs/R_env/bin/Rscript Code/R/cmd_fit.R [작업이름 ...]
source("code/R/_common.R")
suppressPackageStartupMessages({ library(jsonlite) })
set.seed(20261012)
# 글꼴: 이 PC 의 R_env 에서는 systemfonts::match_fonts("NanumGothic") 가 EBGaramond 기울임꼴을 돌려줘(conda fontconfig,
# 2026-10-12 확인) 한글·'−' 가 네모로 나온다 → 나눔고딕 파일을 직접 등록해 쓴다.
FONT_CMD <- KO_SANS
local({
  p <- "/usr/share/fonts/truetype/nanum/NanumGothic.ttf"
  if (file.exists(p)) {
    b <- sub("NanumGothic.ttf", "NanumGothicBold.ttf", p, fixed = TRUE)
    try(systemfonts::register_font("CMDSans", plain = p, bold = if (file.exists(b)) b else p), silent = TRUE)
    FONT_CMD <<- "CMDSans"
  }
})
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# 변형 실행(민감도·규칙 비교, cmd_robustness.R 이 부름 — 2026-10-12 모의 심사 대응). 환경 변수가 없으면 기본(기준) 실행.
#   CMD_VARIANT=<이름>   출력 output/cmd/variants/<이름>/(그림 없음), 작업마다 이름에서 정한 난수 씨앗(같은 작업 = 같은 부트스트랩)
#   CMD_USER_FIT_E=none  소광 예외(USER_FIT_E) 없이 원래 규칙   CMD_RV=<값>  R_V 바꿈   CMD_REFS=<파일>  참고표(output/cmd 기준)
VARIANT <- Sys.getenv("CMD_VARIANT", "")
OUT <- if (nzchar(VARIANT)) file.path("cmd", "variants", VARIANT) else "cmd"
LOGF <- out_path(OUT, "cmd_fit_log.txt")
cat(sprintf("cmd_fit.R 실행 %s\n", format(Sys.time())), file = LOGF)
say <- function(...) { m <- paste0(...); message(m); cat(m, "\n", file = LOGF, append = TRUE) }

FEAS <- list(n_min = 10, n_good = 30, rms_good = 0.05, ms_span_good = 2.0, e_bv_to_good = 0.05,
             gc_depth_below_to = 0.5, n_comp_min = 8, sig_mu0_marg = 0.5, crowd_max = 0.5)
FLOOR_C <- 0.02; FLOOR_V <- 0.03; CAP <- 9; RV <- 3.1; NBOOT <- 100; NMAX <- 500
USER_FIT_E <- c("NGC869", "NGC884")   # 맞춤 E 채택(사용자 결정 2026-10-12, 위 '소광 채택' 설명)
if (Sys.getenv("CMD_USER_FIT_E") == "none") USER_FIT_E <- character(0)
if (nzchar(Sys.getenv("CMD_RV"))) RV <- as.numeric(Sys.getenv("CMD_RV"))
seed_of <- function(x) sum(utf8ToInt(x) * seq_along(utf8ToInt(x))) %% 100000L

# ------------------------------------------------------------------ χ² 핵심(C++ 가능하면, 아니면 R)
chi_fun <- NULL
local({
  rb <- file.path(dirname(dirname(R.home())), "bin")
  if (dir.exists(rb)) Sys.setenv(PATH = paste(rb, Sys.getenv("PATH"), sep = ":"))
  ok <- tryCatch({
    Rcpp::cppFunction('
      NumericVector chi_each(NumericVector c, NumericVector v, NumericVector sc, NumericVector sv,
                             NumericVector ic, NumericVector im, double E, double mu, double cap) {
        int n = c.size(), m = ic.size(); NumericVector out(n);
        for (int i = 0; i < n; i++) {
          double ci = c[i] - E, vi = v[i] - mu, a = 1.0 / sc[i], b = 1.0 / sv[i], best = cap;
          for (int j = 0; j < m; j++) {
            double dc = (ci - ic[j]) * a, d2 = dc * dc;
            if (d2 >= best) continue;
            double dv = (vi - im[j]) * b; d2 += dv * dv;
            if (d2 < best) best = d2;
          }
          out[i] = best;
        }
        return out;
      }')
    TRUE
  }, error = function(e) FALSE)
  if (ok) {
    chi_fun <<- function(st, iso, E, mu) chi_each(st$c, st$v, st$sc, st$sv, iso$c, iso$m, E, mu, CAP)
    message("χ² 핵심: C++(Rcpp)")
  } else {
    chi_fun <<- function(st, iso, E, mu) {
      dc <- outer((st$c - E), iso$c, "-") / st$sc
      dv <- outer((st$v - mu), iso$m, "-") / st$sv
      d2 <- dc^2 + dv^2
      pmin(d2[cbind(seq_len(nrow(d2)), max.col(-d2, ties.method = "first"))], CAP)
    }
    message("χ² 핵심: R(outer + max.col) — 느림")
  }
})
obj_fun <- function(st, iso, E, mu) sum(chi_fun(st, iso, E, mu))

# ------------------------------------------------------------------ 등시선
read_parsec <- function(path) {
  x <- readLines(path)
  hdr <- tail(grep("^# Zini", x, value = TRUE), 1)
  cn <- strsplit(sub("^#\\s*", "", hdr), "\\s+")[[1]]
  d <- read.table(text = x[!grepl("^#", x)], col.names = cn, fill = TRUE)
  d |> mutate(BV0 = Bmag - Vmag, MV = Vmag) |> filter(label <= 7)
}
# 한 나이의 등시선을 촘촘하게(같은 진화 단계 안에서, 0.01 mag 간격으로 선형 보간; 단계 사이 0.3 mag 넘는 틈은 잇지 않음)
dense_iso <- function(d) {
  d <- d[order(d$Mini), ]
  out_c <- list(); out_m <- list()
  for (k in seq_len(nrow(d) - 1)) {
    c0 <- d$BV0[k]; c1 <- d$BV0[k + 1]; m0 <- d$MV[k]; m1 <- d$MV[k + 1]
    gap <- sqrt((c1 - c0)^2 + (m1 - m0)^2)
    if (d$label[k] != d$label[k + 1] && gap > 0.3) { out_c[[k]] <- c0; out_m[[k]] <- m0; next }
    n <- max(1, ceiling(gap / 0.02))
    t <- (0:(n - 1)) / n
    out_c[[k]] <- c0 + t * (c1 - c0); out_m[[k]] <- m0 + t * (m1 - m0)
  }
  list(c = c(unlist(out_c), tail(d$BV0, 1)), m = c(unlist(out_m), tail(d$MV, 1)))
}
turnoff_mv <- function(d) {        # 주계열 끝(label 1 중 가장 무거운 점)
  ms <- d[d$label == 1, ]
  if (!nrow(ms)) return(NA_real_)
  ms$MV[which.max(ms$Mini)]
}

# ------------------------------------------------------------------ 맞춤
fit_one_age <- function(st, iso, Egrid, mugrid, E_fix = NA) {
  if (!is.na(E_fix)) Egrid <- E_fix
  g <- expand.grid(E = Egrid, mu = mugrid)
  g$f <- mapply(function(E, mu) obj_fun(st, iso, E, mu), g$E, g$mu)
  b <- g[which.min(g$f), ]
  if (is.na(E_fix)) {
    o <- optim(c(b$E, b$mu), function(p) if (p[1] < 0) 1e9 else obj_fun(st, iso, p[1], p[2]),
               method = "Nelder-Mead", control = list(reltol = 1e-6, maxit = 300))
    c(E = o$par[1], mu = o$par[2], f = o$value)
  } else {
    o <- optimize(function(mu) obj_fun(st, iso, E_fix, mu), c(b$mu - 0.15, b$mu + 0.15))
    c(E = E_fix, mu = o$minimum, f = o$objective)
  }
}
refit_local <- function(st, iso, start, E_fix = NA) {
  if (is.na(E_fix)) {
    o <- optim(start[1:2], function(p) if (p[1] < 0) 1e9 else obj_fun(st, iso, p[1], p[2]),
               method = "Nelder-Mead", control = list(reltol = 1e-5, maxit = 200))
    c(E = o$par[1], mu = o$par[2], f = o$value)
  } else {
    o <- optimize(function(mu) obj_fun(st, iso, E_fix, mu), c(start[2] - 0.6, start[2] + 0.6))
    c(E = E_fix, mu = o$minimum, f = o$objective)
  }
}
fit_job <- function(st, isos, Erng, murng, E_fix = NA, nboot = NBOOT) {
  Egrid <- seq(Erng[1], Erng[2], by = 0.03)
  mugrid <- seq(murng[1], murng[2], by = 0.15)
  res <- t(sapply(isos$dense, function(iso) fit_one_age(st, iso, Egrid, mugrid, E_fix)))
  res <- data.frame(logAge = isos$ages, res)
  k <- which.min(res$f)
  best <- res[k, ]
  near <- max(1, k - 1):min(nrow(res), k + 1)
  boot <- t(replicate(nboot, {
    s <- st[sample.int(nrow(st), replace = TRUE), ]
    r <- t(sapply(near, function(a) refit_local(s, isos$dense[[a]], c(best$E, best$mu), E_fix)))
    j <- which.min(r[, "f"])
    c(logAge = isos$ages[near[j]], r[j, ])
  }))
  list(grid = res, best = best, boot = as.data.frame(boot), edgeE = is.na(E_fix) &&
         (best$E < Erng[1] + 0.01 || best$E > Erng[2] - 0.03))
}
q3 <- function(x) quantile(x, c(0.16, 0.5, 0.84), na.rm = TRUE, names = FALSE)

# ------------------------------------------------------------------ 입력
jobs <- read_csv(proj_path("output", "cmd", "cmd_jobs.csv"), show_col_types = FALSE)
refs <- read_csv(proj_path("output", "cmd", Sys.getenv("CMD_REFS", "cmd_references.csv")), show_col_types = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) jobs <- jobs |> filter(job %in% args)
say(sprintf("작업 %d개, 참고표 %d성단", nrow(jobs), nrow(refs)))
num <- function(x) suppressWarnings(as.numeric(x))
gv <- function(r, k) if (k %in% names(r) && NROW(r) > 0) num(r[[k]][1]) else NA_real_

iso_cache <- list()
get_isos <- function(path) {
  if (!is.null(iso_cache[[path]])) return(iso_cache[[path]])
  d <- read_parsec(proj_path(path))
  ages <- sort(unique(round(d$logAge, 3)))
  raw <- lapply(ages, function(a) d[abs(d$logAge - a) < 1e-4, ])
  x <- list(ages = ages, raw = raw, dense = lapply(raw, dense_iso))
  iso_cache[[path]] <<- x
  x
}

results <- list(); cmd_all <- list(); fits_all <- list(); wing_all <- list()
for (ji in seq_len(nrow(jobs))) {
  J <- jobs[ji, ]
  jn <- J$job; cl <- J$cluster
  say("\n== ", jn)
  if (nzchar(VARIANT)) set.seed(seed_of(jn))
  R <- refs |> filter(cluster == cl)
  out <- list(job = jn, cluster = cl, combo = J$combo, nights = J$nights,
              frames_B = gv(J, "frames_B"), frames_V = gv(J, "frames_V"),
              n_comp_V = gv(J, "n_comp_V"), rms_V = gv(J, "rms_V"), rms_BV = gv(J, "rms_BV"),
              k_V = gv(J, "k_V"), k_c = gv(J, "k_c"), member_src = J$member_src %||% NA,
              fc_V_scatter = gv(J, "fc_V_scatter"), n_var_cand = gv(J, "n_var_cand"),
              phot_method = if ("phot_method" %in% names(J)) J$phot_method else NA,
              multi_exposure = if ("multi_exposure" %in% names(J)) as.logical(J$multi_exposure) else NA,
              exptimes = if ("exptimes" %in% names(J)) J$exptimes else NA,
              n_short_frames_B = gv(J, "n_short_frames_B"), n_short_frames_V = gv(J, "n_short_frames_V"),
              n_long_frames_B = gv(J, "n_long_frames_B"), n_long_frames_V = gv(J, "n_long_frames_V"),
              short_used = if ("short_used" %in% names(J)) as.logical(J$short_used) else NA,
              V_bright_main = gv(J, "V_bright_main"), V_bright_all = gv(J, "V_bright_all"),
              n_member_from_short = gv(J, "n_member_from_short"), n_member_wing = gv(J, "n_member_wing"),
              V_member_min = gv(J, "V_member_min"), V_member_max = gv(J, "V_member_max"),
              gain_settings = if ("gain_settings" %in% names(J)) J$gain_settings else NA,
              n_sky_reject_B = gv(J, "n_sky_reject_B"), n_sky_reject_V = gv(J, "n_sky_reject_V"),
              qc_by_exposure = if ("qc_by_exposure" %in% names(J)) J$qc_by_exposure else NA,
              stack_diag = if ("stack_diag" %in% names(J)) J$stack_diag else NA)
  reasons <- character(0)
  f_csv <- job_path(jn, "06_phot", paste0("cmd_", jn, ".csv"))
  if (!file.exists(f_csv) || (("fail" %in% names(J)) && !is.na(J$fail))) {
    out$verdict <- "NOT POSSIBLE"
    out$reasons <- paste0("측광·표준화 실패: ", if ("fail" %in% names(J)) J$fail else "CSV 없음",
                          if (!is.na(out$stack_diag) && nzchar(out$stack_diag)) paste0(" — 스택 진단: ", out$stack_diag) else "")
    say("  ", out$reasons); results[[jn]] <- out; next
  }
  t <- read_csv(f_csv, show_col_types = FALSE, guess_max = 1e5)
  n0 <- nrow(t)
  t <- t |> mutate(across(c(good, member, var_cand, sat_b, sat_v, edge, crowd), ~ as.logical(.x)))
  ok <- t |> filter(good, is.finite(V), is.finite(BV), e_V < 0.1, e_BV < 0.1)
  say(sprintf("  검출 %d → 측광 양호(포화·가장자리·이웃오염 없음, e<0.1) %d (뺀 수: 표시 %d, 표준화 안 됨 %d, 오차 ≥0.1 %d)",
              n0, nrow(ok), sum(!t$good, na.rm = TRUE), sum(t$good & !(is.finite(t$V) & is.finite(t$BV)), na.rm = TRUE),
              sum(t$good & is.finite(t$V) & is.finite(t$BV) & !(t$e_V < 0.1 & t$e_BV < 0.1), na.rm = TRUE)))
  mem <- ok |> filter(member)
  fitset <- mem |> filter(!var_cand)
  say(sprintf("  멤버 %d (측광 양호 멤버 %d, 변광 후보 %d 뺌) → 맞춤 %d", sum(t$member, na.rm = TRUE), nrow(mem),
              sum(mem$var_cand), nrow(fitset)))
  out$n_det <- n0; out$n_good <- nrow(ok); out$n_member <- sum(t$member, na.rm = TRUE); out$n_fit <- nrow(fitset)
  mm <- t |> filter(member)
  out$frac_crowd_all <- mean(t$crowd, na.rm = TRUE)                       # 이웃 오염(구상성단 중심부 등)
  out$frac_member_sat <- if (nrow(mm)) mean(mm$sat_b | mm$sat_v, na.rm = TRUE) else NA   # 밝은 끝 포화
  out$frac_member_crowd <- if (nrow(mm)) mean(mm$crowd, na.rm = TRUE) else NA
  out$n_member_var <- sum(mem$var_cand)
  say(sprintf("  이웃 오염 비율(전체 검출) %.2f, 멤버 중 포화 %.2f·오염 %.2f", out$frac_crowd_all,
              out$frac_member_sat %||% NA, out$frac_member_crowd %||% NA))
  has_src <- all(c("src_v", "src_b") %in% names(t))
  cmd_all[[jn]] <- ok |> mutate(job = jn, cluster = cl,
                                from_short = if (has_src) (src_v == "short" | src_b == "short") else FALSE) |>
    select(job, cluster, V, BV, e_V, e_BV, member, var_cand, from_short)
  # 포화 별 날개 맞춤(sat_wing): 그림에만 다른 기호로, 표준화·등시선 맞춤에서는 뺀다(08_02 에서 good = FALSE)
  wing_all[[jn]] <- if ("sat_wing" %in% names(t)) t |> filter(as.logical(sat_wing), is.finite(V), is.finite(BV)) |>
    transmute(job = jn, V, BV, member = as.logical(member)) else NULL

  # --------------------------- 판정용 지표
  kind <- if (nrow(R)) R$kind[1] else "open"
  iso_file <- if (nrow(R)) R$iso_file[1] else ""
  isos <- if (nchar(iso_file %||% "") && file.exists(proj_path(iso_file))) get_isos(iso_file) else NULL
  lage0 <- if (kind == "globular") 10.1 else gv(R, "HR23_logAge50")
  if (!is.finite(lage0)) lage0 <- gv(R, "Dias21_logage")
  muV0 <- if (kind == "globular") gv(R, "Harris_mMV") else gv(R, "HR23_MOD50") + gv(R, "HR23_AV50")
  if (!is.finite(muV0)) muV0 <- gv(R, "CG20_DMNN") + gv(R, "CG20_AVNN")
  V_lim <- if (nrow(ok)) quantile(ok$V, 0.95, names = FALSE) else NA
  V_bright <- if (nrow(ok)) quantile(ok$V, 0.01, names = FALSE) else NA
  V_TO <- NA_real_
  if (!is.null(isos) && is.finite(lage0) && is.finite(muV0)) {
    a <- which.min(abs(isos$ages - lage0)); V_TO <- turnoff_mv(isos$raw[[a]]) + muV0
  }
  V_key <- if (kind == "globular") gv(R, "Harris_VHB") else V_TO
  # 주계열 구간 = 맞춤에 쓸 멤버의 V 범위(5–95 백분위). 처음엔 '예상 전향점 ~ 한계 등급'으로 했으나 젊은 성단은
  # 전향점이 포화 영역이라 구간이 과소평가됐다(2026-10-12 M36·h&χ Per) — 주계열(ZAMS) 맞춤에는 전향점이 꼭 필요하지 않다.
  ms_span <- if (nrow(fitset) >= 3) diff(quantile(fitset$V, c(0.05, 0.95), names = FALSE)) else NA
  e_key <- if (is.finite(V_key) && nrow(ok)) median(ok$e_BV[abs(ok$V - V_key) < 0.5], na.rm = TRUE) else NA
  out[c("V_lim95", "V_bright01", "V_TO_expected", "V_HB_Harris", "ms_span_mag", "e_BV_at_key")] <-
    list(V_lim, V_bright, V_TO, gv(R, "Harris_VHB"), ms_span, e_key)
  say(sprintf("  한계 V(95%%) %.2f, 밝은 끝 %.2f, 예상 전향점 V %.2f, 수평가지 V %s, 주계열 구간 %.2f mag, 핵심 등급 색오차 %s",
              V_lim, V_bright, V_TO, format(gv(R, "Harris_VHB")), ms_span, format(round(e_key, 3))))

  verdict <- "GOOD"
  if (!is.finite(out$n_comp_V) || out$n_comp_V < FEAS$n_comp_min) { verdict <- "NOT POSSIBLE"; reasons <- c(reasons, "비교성 부족") }
  if (grepl("^없음", out$member_src %||% "없음")) { verdict <- "NOT POSSIBLE"; reasons <- c(reasons, "멤버 목록 없음(HR23 미등재, 고유운동 군집 안 보임)") }
  if (nrow(fitset) < FEAS$n_min) { verdict <- "NOT POSSIBLE"; reasons <- c(reasons, sprintf("맞춤 멤버 %d < %d", nrow(fitset), FEAS$n_min)) }
  if (is.null(isos)) { verdict <- "NOT POSSIBLE"; reasons <- c(reasons, "등시선 없음") }
  if (verdict != "NOT POSSIBLE") {
    m <- character(0)
    if (nrow(fitset) < FEAS$n_good) m <- c(m, sprintf("맞춤 멤버 %d < %d", nrow(fitset), FEAS$n_good))
    if (!is.finite(out$rms_V) || out$rms_V > FEAS$rms_good || !is.finite(out$rms_BV) || out$rms_BV > FEAS$rms_good)
      m <- c(m, sprintf("표준화 RMS V %.3f·B−V %.3f > %.2f", out$rms_V, out$rms_BV, FEAS$rms_good))
    if (kind == "globular") {
      if (!is.finite(V_TO) || !is.finite(V_lim) || V_lim < V_TO + FEAS$gc_depth_below_to)
        m <- c(m, sprintf("전향점(예상 V %.1f)까지 못 내려감(한계 %.1f) → 적색거성·수평가지만으로 맞춤", V_TO, V_lim))
    } else {
      if (!is.finite(ms_span) || ms_span < FEAS$ms_span_good) m <- c(m, sprintf("주계열 구간 %.1f mag < %.1f", ms_span, FEAS$ms_span_good))
      # 전향점이 포화 영역이면 나이는 못 정하지만 주계열 맞춤 거리는 가능 → 나이 8.5 이상(전향점이 나이·거리 모두에
      # 중요한 성단)일 때만 감점, 젊은 성단은 기록만.
      if (is.finite(V_TO) && is.finite(V_bright) && V_TO < V_bright - 0.5) {
        msg <- sprintf("전향점(예상 V %.1f)이 포화 영역(밝은 끝 %.1f)", V_TO, V_bright)
        if (is.finite(lage0) && lage0 >= 8.5) m <- c(m, msg) else out$note_TO <- paste0(msg, " — 나이 미정, 주계열 맞춤")
      }
    }
    if (is.finite(e_key) && e_key > FEAS$e_bv_to_good) m <- c(m, sprintf("핵심 등급 색오차 %.3f > %.2f", e_key, FEAS$e_bv_to_good))
    if (grepl("자체 선택", out$member_src %||% "")) m <- c(m, "멤버가 자체 고유운동 선택(목록 아님)")
    if (is.finite(out$frac_member_crowd) && out$frac_member_crowd > FEAS$crowd_max)
      m <- c(m, sprintf("멤버의 %.0f%%가 이웃 오염(혼잡)", 100 * out$frac_member_crowd))
    if (length(m)) { verdict <- "MARGINAL"; reasons <- c(reasons, m) }
  }
  say("  판정(맞춤 전): ", verdict, if (length(reasons)) paste0(" — ", paste(reasons, collapse = "; ")) else "")

  # --------------------------- 맞춤
  if (verdict != "NOT POSSIBLE") {
    st <- fitset |> transmute(c = BV, v = V, sc = sqrt(e_BV^2 + FLOOR_C^2), sv = sqrt(e_V^2 + FLOOR_V^2))
    if (nrow(st) > NMAX) { st <- st[sample.int(nrow(st), NMAX), ]; say(sprintf("  맞춤 별 %d개로 무작위 표본(계산량)", NMAX)) }
    E_ind <- c(gv(R, "EBV_SF11"), gv(R, "EBV_B19_p50"), gv(R, "HR23_AV50") / RV, gv(R, "Harris_EBV"))
    Emax <- min(3.5, max(1.0, 2.5 * max(E_ind, na.rm = TRUE), na.rm = TRUE))
    murng <- if (is.finite(muV0)) c(muV0 - 3, muV0 + 3) else c(4, 19)
    t0 <- Sys.time()
    F <- fit_job(st, isos, c(0, Emax), murng)
    b <- F$best; bt <- F$boot
    qE <- q3(bt$E); qmu <- q3(bt$mu); qA <- q3(bt$logAge)
    mu0_b <- bt$mu - RV * bt$E
    sigE <- (qE[3] - qE[1]) / 2
    say(sprintf("  맞춤(%.0f초): logAge %.2f [%.2f, %.2f], E(B−V) %.3f [%.3f, %.3f], (m−M)_V %.3f [%.3f, %.3f], 목적함수 %.1f (N=%d)",
                as.numeric(Sys.time() - t0, units = "secs"), b$logAge, qA[1], qA[3], b$E, qE[1], qE[3], b$mu, qmu[1], qmu[3], b$f, nrow(st)))
    # 소광 채택
    sf11 <- gv(R, "EBV_SF11"); b19 <- gv(R, "EBV_B19_p50"); hrE <- gv(R, "HR23_AV50") / RV
    b19ok <- is.finite(b19) && isTRUE(as.logical(R$B19_converged %||% NA)) && isTRUE(as.logical(R$B19_in_reliable %||% NA))
    # SF11 은 시선 전체 적분 → 보통은 상한. 은위 |b| > 15° 이고 문헌 거리 > 1 kpc 이면 성단이 먼지층 바깥이라 SF11 ≈ 실제값
    # → 그때는 양쪽으로 비교한다(맞춤 E 가 SF11 보다 너무 작아도 불일치).
    far_out <- is.finite(gv(R, "b")) && abs(gv(R, "b")) > 15 &&
      is.finite(dl <- coalesce(gv(R, "Harris_Rsun_kpc") * 1000, gv(R, "HR23_dist50"))) && dl > 1000
    upper_ok <- !is.finite(sf11) || (if (far_out) abs(b$E - sf11) <= 2 * sigE + 0.03 else b$E <= sf11 + 2 * sigE + 0.03)
    user_fit <- cl %in% USER_FIT_E && !upper_ok   # 사용자 결정으로 SF11 비교를 넘김(2026-10-12)
    if (sigE <= 0.05 && !F$edgeE && (upper_ok || cl %in% USER_FIT_E)) {
      E_ad <- b$E; E_src <- if (user_fit) "맞춤(사진측광, 사용자 채택)" else "맞춤(사진측광)"; E_err <- sigE
      why <- if (user_fit) sprintf("맞춤 E 가 잘 묶임(σ %.3f), SF11 %.3f 보다 크지만 사용자 결정으로 채택(2026-10-12)", sigE, sf11) else sprintf("맞춤 E 가 잘 묶임(σ %.3f)·SF11 %.3f 와 맞음(%s)", sigE, sf11, if (far_out) "먼지층 밖: ±2σ+0.03" else "상한")
      mu_ad <- b$mu; mu_q <- qmu; mu0_q <- q3(mu0_b); age_ad <- b$logAge; Gsys <- F$grid
    } else {
      hrsE <- gv(R, "Harris_EBV")
      if (kind == "globular" && is.finite(hrsE)) { E_ad <- hrsE; E_src <- "Harris E(B−V)"; E_err <- 0.02 }
      else if (kind != "globular" && is.finite(hrE)) { E_ad <- hrE; E_src <- "HR23 AV50/3.1"; E_err <- max(0.03, (gv(R, "HR23_AV84") - gv(R, "HR23_AV16")) / 2 / RV) }
      else if (b19ok) { E_ad <- b19; E_src <- "Bayestar19(문헌 거리)"; E_err <- max(0.03, (gv(R, "EBV_B19_p84") - gv(R, "EBV_B19_p16")) / 2) }
      else if (is.finite(sf11)) { E_ad <- sf11; E_src <- "SF11 시선 전체(상한)"; E_err <- 0.1 * sf11 + 0.02 }
      else { E_ad <- b$E; E_src <- "맞춤(독립값 없음)"; E_err <- sigE }
      why <- paste0("맞춤 E 불확실(", paste(c(if (sigE > 0.05) sprintf("σ %.3f > 0.05", sigE),
                                              if (F$edgeE) "격자 끝", if (!upper_ok) sprintf("SF11 %.3f 와 불일치", sf11)), collapse = ", "),
                    ") → 독립 추정 채택")
      F2 <- fit_job(st, isos, c(E_ad, E_ad), murng, E_fix = E_ad, nboot = NBOOT)
      mu_ad <- F2$best$mu; age_ad <- F2$best$logAge
      mu_q <- q3(F2$boot$mu)
      mu0_q <- q3(F2$boot$mu - RV * E_ad + rnorm(nrow(F2$boot), 0, RV * E_err)); Gsys <- F2$grid
    }
    # 계통 오차(나이 축퇴): 목적함수가 최솟값의 5% 안인 나이들의 (m−M)_0 범위의 절반. 부트스트랩(통계)과 제곱합.
    gs <- Gsys[Gsys$f <= min(Gsys$f) * 1.05, ]
    m0s <- gs$mu - RV * gs$E
    sig_stat <- (mu0_q[3] - mu0_q[1]) / 2
    sig_sys <- if (nrow(gs) > 1) (max(m0s) - min(m0s)) / 2 else 0
    sig_mu0 <- sqrt(sig_stat^2 + sig_sys^2)
    mu0_q <- c(mu0_q[2] - sig_mu0, mu0_q[2], mu0_q[2] + sig_mu0)
    say(sprintf("  (m−M)_0 오차: 부트스트랩 %.3f, 나이 축퇴(목적함수 5%% 안 나이 %d개) %.3f → 합 %.3f",
                sig_stat, nrow(gs), sig_sys, sig_mu0))
    d_q <- 10^(mu0_q / 5 + 1)
    if (verdict == "GOOD" && (sig_mu0 > FEAS$sig_mu0_marg || F$edgeE)) {
      verdict <- "MARGINAL"; reasons <- c(reasons, sprintf("맞춘 뒤 σ(m−M)_0 %.2f%s", sig_mu0, if (F$edgeE) ", E 격자 끝" else ""))
    }
    say(sprintf("  채택 E(B−V) %.3f±%.3f (%s; %s) → (m−M)_0 %.3f [%.3f, %.3f], 거리 %.0f pc [%.0f, %.0f]",
                E_ad, E_err, E_src, why, mu0_q[2], mu0_q[1], mu0_q[3], d_q[2], d_q[1], d_q[3]))
    out <- c(out, list(fit_logAge = b$logAge, fit_logAge16 = qA[1], fit_logAge84 = qA[3],
                       fit_EBV = b$E, fit_EBV16 = qE[1], fit_EBV84 = qE[3], fit_mMV = b$mu, fit_mMV16 = qmu[1], fit_mMV84 = qmu[3],
                       fit_obj = b$f, fit_E_edge = F$edgeE,
                       EBV_adopted = E_ad, EBV_adopted_err = E_err, EBV_adopted_src = E_src, EBV_adopt_why = why,
                       mMV_adopted = mu_ad, logAge_adopted = age_ad, AV_adopted = RV * E_ad,
                       mM0_16 = mu0_q[1], mM0 = mu0_q[2], mM0_84 = mu0_q[3], mM0_err_stat = sig_stat, mM0_err_sys = sig_sys,
                       dist_pc16 = d_q[1], dist_pc = d_q[2], dist_pc84 = d_q[3]))
    # 구상성단 보조 거리: 수평가지 등급. M_V(HB) = 0.16[Fe/H] + 0.84 (Harris 2010 목록의 관계), [Fe/H] = Harris.
    # V_HB = 멤버(변광 후보 제외) 중 (B−V)_0 0.0–0.5(수평가지·RR Lyrae 띠)이고 V 가 RGB 보다 아래인 별의 V 중앙값.
    if (kind == "globular" && is.finite(gv(R, "Harris_FeH"))) {
      hb <- fitset |> filter(BV - E_ad >= 0.0, BV - E_ad <= 0.5)
      if (is.finite(gv(R, "Harris_VHB"))) hb <- hb |> filter(abs(V - median(V)) < 0.7)
      if (nrow(hb) >= 5) {
        MV_HB <- 0.16 * gv(R, "Harris_FeH") + 0.84
        V_HB <- median(hb$V); eV_HB <- 1.2533 * sd(hb$V) / sqrt(nrow(hb))
        mu0_HB <- V_HB - MV_HB - RV * E_ad
        out <- c(out, list(HB_n = nrow(hb), V_HB_obs = V_HB, e_V_HB_obs = eV_HB, MV_HB = MV_HB,
                           mMV_HB = V_HB - MV_HB, mM0_HB = mu0_HB, dist_pc_HB = 10^(mu0_HB / 5 + 1)))
        say(sprintf("  수평가지 보조 거리: V_HB %.2f±%.2f (N=%d, Harris V(HB) %.2f), M_V(HB) %.2f → (m−M)_0 %.2f, %.0f pc",
                    V_HB, eV_HB, nrow(hb), gv(R, "Harris_VHB"), MV_HB, mu0_HB, 10^(mu0_HB / 5 + 1)))
      } else say(sprintf("  수평가지 보조 거리: (B−V)_0 0–0.5 멤버 %d개 → 못 함", nrow(hb)))
    }
    fits_all[[jn]] <- list(iso = isos$raw[[which.min(abs(isos$ages - age_ad))]], E = E_ad, mu = mu_ad,
                           mu0 = mu0_q[2], fitset = fitset)
  }
  out$verdict <- verdict
  out$reasons <- paste(reasons, collapse = "; ")
  if (verdict == "MARGINAL") out$warning <- "경고: 판정 MARGINAL — 거리는 참고값"
  # 비교값
  out <- c(out, list(EBV_SF11 = gv(R, "EBV_SF11"), EBV_SFD = gv(R, "EBV_SFD"), EBV_B19 = gv(R, "EBV_B19_p50"),
                     B19_converged = R$B19_converged %||% NA, EBV_HR23 = gv(R, "HR23_AV50") / RV, EBV_Harris = gv(R, "Harris_EBV"),
                     lit_dist_HR23 = gv(R, "HR23_dist50"), lit_dist_HR23_16 = gv(R, "HR23_dist16"), lit_dist_HR23_84 = gv(R, "HR23_dist84"),
                     lit_logAge_HR23 = gv(R, "HR23_logAge50"), lit_dist_CG20 = gv(R, "CG20_DistPc"),
                     lit_dist_Harris = gv(R, "Harris_Rsun_kpc") * 1000, lit_mMV_Harris = gv(R, "Harris_mMV"),
                     lit_dist_BV21 = gv(R, "BV21_Rsun_kpc") * 1000, lit_e_dist_BV21 = gv(R, "e_BV21_Rsun_kpc") * 1000,
                     iso_MH = gv(R, "iso_MH"), iso_MH_src = R$iso_MH_src %||% NA))
  say("  최종 판정: ", verdict, if (nchar(out$reasons)) paste0(" — ", out$reasons) else "")
  results[[jn]] <- out
}
res <- bind_rows(lapply(results, function(x) as_tibble(lapply(x, function(v) if (is.null(v)) NA else v))))
write_csv(res, out_path(OUT, "cmd_distances.csv"))
say("\n→ output/cmd/cmd_distances.csv (", nrow(res), "작업)")

# 성단별 결합(GOOD·MARGINAL, (m−M)_0 역분산 가중)
if ("mM0" %in% names(res)) {
  cl <- res |> filter(verdict %in% c("GOOD", "MARGINAL"), is.finite(mM0)) |>
    mutate(s = pmax((mM0_84 - mM0_16) / 2, 0.01)) |>
    group_by(cluster) |>
    summarise(n_jobs = n(), jobs = paste(job, collapse = ";"), verdicts = paste(verdict, collapse = ";"),
              mM0 = sum(mM0 / s^2) / sum(1 / s^2), e_mM0 = sqrt(1 / sum(1 / s^2)),
              EBV = sum(EBV_adopted / s^2) / sum(1 / s^2),
              lit_dist_HR23 = first(lit_dist_HR23), lit_dist_Harris = first(lit_dist_Harris),
              lit_dist_BV21 = first(lit_dist_BV21), .groups = "drop") |>
    mutate(dist_pc = 10^(mM0 / 5 + 1), dist_pc16 = 10^((mM0 - e_mM0) / 5 + 1), dist_pc84 = 10^((mM0 + e_mM0) / 5 + 1))
  write_csv(cl, out_path(OUT, "cmd_distances_cluster.csv"))
}

if (nzchar(VARIANT)) { say("변형 실행 끝(그림 없음)"); quit(save = "no") }
# ------------------------------------------------------------------ 그림
fdir <- file.path(OUT, "figures")
iso_line <- function(iso, E, mu) iso |> arrange(Mini) |> mutate(x = BV0 + E, y = MV + mu)
for (jn in names(cmd_all)) {
  d <- cmd_all[[jn]]
  r <- results[[jn]]
  lab <- sprintf("%s  [%s]", jn, r$verdict)
  p1 <- ggplot(d, aes(BV, V)) +
    geom_point(data = filter(d, !member), colour = "grey70", size = 0.4) +
    geom_point(data = filter(d, member, !var_cand), colour = PAL_EXO[2], size = 0.8) +
    geom_point(data = filter(d, member, var_cand), colour = PAL_EXO[3], shape = 4, size = 1.2) +
    geom_point(data = filter(d, from_short), shape = 1, colour = "black", size = 1.6, stroke = 0.3) +
    scale_y_reverse() + labs(x = "B - V", y = "V", title = lab,
                             caption = "파랑=멤버, 회색=들판, ×=변광 후보, ○=짧은 노출 스택에서 잰 별, △=포화 날개 맞춤(맞춤 제외)") +
    theme_exo(base_size = 8, base_family = FONT_CMD)
  wg <- wing_all[[jn]]
  if (!is.null(wg) && nrow(wg)) p1 <- p1 + geom_point(data = wg, aes(BV, V, colour = member), shape = 2, size = 1.1,
                                                      show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = PAL_EXO[2], `FALSE` = "grey55"))
  if (!is.null(fits_all[[jn]])) {
    f <- fits_all[[jn]]
    il <- iso_line(f$iso, f$E, f$mu)
    p1 <- p1 + geom_path(data = il, aes(x, y, group = label), colour = PAL_EXO[3], linewidth = 0.4) +
      coord_cartesian(xlim = range(d$BV, na.rm = TRUE) + c(-0.15, 0.15), ylim = range(d$V, na.rm = TRUE) + c(-0.5, 0.5))
    md <- f$fitset |> mutate(BV0 = BV - f$E, MV = V - f$mu)
    p2 <- ggplot(md, aes(BV0, MV)) + geom_point(colour = PAL_EXO[2], size = 0.8) +
      geom_path(data = iso_line(f$iso, 0, 0), aes(BV0, MV, group = label), colour = PAL_EXO[3], linewidth = 0.4) +
      scale_y_reverse() + coord_cartesian(xlim = range(md$BV0, na.rm = TRUE) + c(-0.2, 0.2),
                                          ylim = rev(range(md$MV, na.rm = TRUE) + c(-1, 1))) +
      labs(x = "(B-V)_0", y = "M_V",
           title = gsub("−", "-", sprintf("소광 보정 CMD: E(B-V) = %.2f (%s)\n(m-M)_0 = %.2f, d = %.0f pc", r$EBV_adopted, r$EBV_adopted_src, r$mM0, r$dist_pc))) +
      theme_exo(base_size = 8, base_family = FONT_CMD)
    save_fig(p1 + p2, paste0("cmd_", jn), width = 180, height = 95, dir = fdir, formats = "png")
  } else {
    save_fig(p1, paste0("cmd_", jn), width = 88, height = 95, dir = fdir, formats = "png")
  }
}
# 표준화 잔차(모든 작업)
rs <- bind_rows(lapply(names(results), function(jn) {
  f <- job_path(jn, "06_phot", paste0("cmd_", jn, ".csv"))
  if (!file.exists(f)) return(NULL)
  d <- read_csv(f, show_col_types = FALSE, guess_max = 1e5)
  if (!all(c("comp", "resid_V", "BV_syn", "comp_used_V") %in% names(d))) return(NULL)
  d |> filter(as.logical(comp), is.finite(resid_V)) |>
    transmute(job = jn, BV_syn, V_syn, resid_V, resid_BV, used = as.logical(comp_used_V))
}))
if (nrow(rs)) {
  p <- ggplot(rs, aes(BV_syn, resid_V, colour = used)) + geom_hline(yintercept = 0, linewidth = 0.2) +
    geom_point(size = 0.4) + facet_wrap(~job, ncol = 4) + coord_cartesian(ylim = c(-0.3, 0.3)) +
    scale_colour_manual(values = c(`TRUE` = PAL_EXO[2], `FALSE` = "grey60"), name = "맞춤에 씀") +
    labs(x = "(B - V) Gaia 합성 측광", y = "V 잔차 (합성 - 우리)") + theme_exo(base_size = 6, base_family = FONT_CMD)
  save_fig(p, "cmd_std_residuals", width = 180, height = 230, dir = fdir, formats = "png")
}
# 낱장 비교
fc <- bind_rows(lapply(names(results), function(jn) {
  f <- job_path(jn, "06_phot", "framecheck.csv")
  if (!file.exists(f)) return(NULL)
  d <- read_csv(f, show_col_types = FALSE)
  if (!all(c("filter", "V_std", "resid") %in% names(d))) return(NULL)
  d |> transmute(job = jn, filter, V_std, resid)
}))
if (nrow(fc)) {
  p <- ggplot(fc, aes(V_std, resid, colour = filter)) + geom_hline(yintercept = 0, linewidth = 0.2) +
    geom_point(size = 0.2, alpha = 0.4) + facet_wrap(~job, ncol = 4) + coord_cartesian(ylim = c(-0.3, 0.3)) +
    scale_colour_manual(values = c(B = PAL_EXO[2], V = PAL_EXO[4])) +
    labs(x = "V (스택 표준 등급)", y = "낱장 - 스택 (프레임 영점 뺌)") + theme_exo(base_size = 6, base_family = FONT_CMD)
  save_fig(p, "cmd_frame_check", width = 180, height = 230, dir = fdir, formats = "png")
}
# 측광 검증 모음(2026-10-12): 모든 작업의 별을 모아 (1) 고립 별 PSF − 조리개, (2) 짧은 노출 스택으로 되살린 별과
# (3) 포화 날개 맞춤 별의 Gaia 합성 측광 대비 차(고립된 별만: 우리 검출 이웃 오염 ≤ 2%, Gaia 이웃 오염 ≤ 2%)를 통계로.
vrows <- bind_rows(lapply(names(results), function(jn) {
  f <- job_path(jn, "06_phot", paste0("cmd_", jn, ".csv"))
  if (!file.exists(f)) return(NULL)
  d <- read_csv(f, show_col_types = FALSE, guess_max = 1e5)
  need <- c("ap_v_inst", "psf_v_inst", "contam_crowd", "src_v", "src_b", "V_syn", "BV_syn", "gaia_blend", "ap_snr_v")
  if (!all(need %in% names(d))) return(NULL)
  d |> transmute(job = jn, V, BV, V_syn, BV_syn, src_v, src_b,
                 iso = !as.logical(contam_crowd) & !as.logical(sat_b) & !as.logical(sat_v) & !as.logical(edge) & ap_snr_v > 50,
                 clean = !as.logical(contam_crowd) & !coalesce(as.logical(gaia_blend), TRUE),
                 dpsf_v = psf_v_inst - ap_v_inst, dpsf_b = psf_b_inst - ap_b_inst)
}))
if (nrow(vrows)) {
  st <- function(x) { x <- x[is.finite(x)]; tibble(n = length(x), median = if (length(x)) median(x) else NA_real_,
                                                   rsd = if (length(x) >= 3) rsd(x) else NA_real_) }
  vs <- bind_rows(
    st(vrows$dpsf_v[vrows$iso]) |> mutate(test = "PSF − 조리개 (V, 고립 별)"),
    st(vrows$dpsf_b[vrows$iso]) |> mutate(test = "PSF − 조리개 (B, 고립 별)"),
    st((vrows$V_syn - vrows$V)[vrows$clean & vrows$src_v == "short"]) |> mutate(test = "Gaia − 우리 V (짧은 스택 별)"),
    st((vrows$BV_syn - vrows$BV)[vrows$clean & (vrows$src_v == "short" | vrows$src_b == "short")]) |> mutate(test = "Gaia − 우리 B−V (짧은 스택 별)"),
    st((vrows$V_syn - vrows$V)[vrows$clean & vrows$src_v == "wing"]) |> mutate(test = "Gaia − 우리 V (날개 맞춤 별)"),
    st((vrows$BV_syn - vrows$BV)[vrows$clean & (vrows$src_v == "wing" | vrows$src_b == "wing")]) |> mutate(test = "Gaia − 우리 B−V (날개 맞춤 별)")
  ) |> select(test, n, median, rsd)
  write_csv(vs, out_path(OUT, "cmd_validation_summary.csv"))
  say("\n측광 검증 모음(모든 작업):")
  for (i in seq_len(nrow(vs))) say(sprintf("  %s: N %d, 중앙 %+.3f, 로버스트 σ %.3f", vs$test[i], vs$n[i], vs$median[i], vs$rsd[i]))
  vv <- vrows |> filter(clean, src_v %in% c("short", "wing"), is.finite(V_syn), is.finite(V)) |>
    mutate(src = ifelse(src_v == "short", "짧은 노출 스택", "날개 맞춤"))
  if (nrow(vv)) {
    p <- ggplot(vv, aes(V_syn, V_syn - V, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.2) +
      geom_point(size = 0.6, alpha = 0.7) + coord_cartesian(ylim = c(-0.6, 0.6)) +
      scale_colour_manual(values = c(`짧은 노출 스택` = PAL_EXO[2], `날개 맞춤` = PAL_EXO[3]), name = NULL) +
      labs(x = "V (Gaia 합성)", y = "V: Gaia 합성 − 우리") + theme_exo(base_size = 8, base_family = FONT_CMD)
    save_fig(p, "cmd_bright_star_validation", width = 88, height = 70, dir = file.path(OUT, "figures"), formats = c("png", "pdf"))
  }
}

# 다중 노출 비교(논문용, 2026-10-12 사용자 요청): (a) 다중/단일 노출 작업의 σ(m−M)_0·판정, (b) 밝은 끝 한계(짧은 스택 전후),
# (c) 짧은 스택으로 멤버를 가장 많이 얻은 다중 노출 작업 vs 단일 노출 작업의 CMD
if ("multi_exposure" %in% names(res) && any(!is.na(res$multi_exposure))) {
  mx <- res |> filter(!is.na(multi_exposure)) |>
    mutate(expo = ifelse(multi_exposure, "다중 노출", "단일 노출"),
           sig_mM0 = if ("mM0_84" %in% names(res)) (mM0_84 - mM0_16) / 2 else NA_real_)
  pa <- ggplot(mx, aes(expo, sig_mM0, colour = verdict)) + geom_jitter(width = 0.15, height = 0, size = 1.2) +
    scale_colour_manual(values = c(GOOD = PAL_EXO[2], MARGINAL = PAL_EXO[6], `NOT POSSIBLE` = "grey55")) +
    labs(x = NULL, y = "σ(m-M)_0 [mag]", title = "(a) 거리 오차") + theme_exo(base_size = 7, base_family = FONT_CMD)
  pb <- ggplot(mx |> filter(multi_exposure, is.finite(V_bright_main)), aes(V_bright_main, V_bright_all)) +
    geom_abline(linewidth = 0.2) + geom_point(aes(colour = short_used), size = 1.2) +
    scale_colour_manual(values = c(`TRUE` = PAL_EXO[3], `FALSE` = "grey55"), name = "짧은 스택 사용") +
    scale_x_reverse() + scale_y_reverse() +
    labs(x = "밝은 끝 V (긴 노출만)", y = "밝은 끝 V (짧은 스택 포함)", title = "(b) 밝은 끝 한계") +
    theme_exo(base_size = 7, base_family = FONT_CMD)
  cand_m <- mx |> filter(multi_exposure, verdict != "NOT POSSIBLE") |> arrange(desc(coalesce(n_member_from_short, 0)))
  cand_s <- mx |> filter(!multi_exposure, verdict != "NOT POSSIBLE") |> arrange(desc(n_fit))
  pc <- list()
  for (jj in c(cand_m$job[1], cand_s$job[1])) {
    if (is.na(jj) || is.null(cmd_all[[jj]])) next
    d <- cmd_all[[jj]]
    pc[[jj]] <- ggplot(d, aes(BV, V)) + geom_point(data = filter(d, !member), colour = "grey70", size = 0.3) +
      geom_point(data = filter(d, member), colour = PAL_EXO[2], size = 0.6) +
      geom_point(data = filter(d, from_short), shape = 1, colour = "black", size = 1.3, stroke = 0.3) +
      scale_y_reverse() + labs(x = "B - V", y = "V",
                               title = sprintf("%s\n%s", jj, mx$exptimes[mx$job == jj][1])) +
      theme_exo(base_size = 6, base_family = FONT_CMD)
  }
  pp <- if (length(pc)) (pa | pb) / wrap_plots(pc, nrow = 1) else (pa | pb)
  save_fig(pp, "cmd_multi_exposure", width = 180, height = 170, dir = fdir, formats = c("png", "pdf"))
  say(sprintf("다중 노출 비교: 다중 %d·단일 %d 작업, CMD 비교 %s vs %s", sum(mx$multi_exposure), sum(!mx$multi_exposure),
              cand_m$job[1], cand_s$job[1]))
}
# 거리 비교
if ("dist_pc" %in% names(res)) {
  dd <- res |> filter(is.finite(dist_pc)) |> mutate(lit = coalesce(lit_dist_Harris, lit_dist_HR23))
  if (nrow(dd)) {
    p <- ggplot(dd, aes(lit, dist_pc, colour = verdict)) + geom_abline(linewidth = 0.2) +
      geom_errorbar(aes(ymin = dist_pc16, ymax = dist_pc84), width = 0) + geom_point(size = 1.2) +
      ggrepel::geom_text_repel(aes(label = cluster), size = 2, colour = "black", max.overlaps = 30, family = FONT_CMD) +
      scale_x_log10() + scale_y_log10() +
      scale_colour_manual(values = c(GOOD = PAL_EXO[2], MARGINAL = PAL_EXO[6])) +
      labs(x = "문헌 거리 [pc] (구상: Harris, 산개: HR23 Gaia)", y = "CMD 거리 [pc]") + theme_exo(base_size = 8, base_family = FONT_CMD)
    save_fig(p, "cmd_distance_vs_literature", width = 88, height = 80, dir = fdir, formats = c("png", "pdf"))
  }
}
say("끝")
