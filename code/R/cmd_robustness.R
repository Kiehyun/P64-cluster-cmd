# =============================================================================
# cmd_robustness.R — robustness checks around the baseline fit (re-runs cmd_fit.R with variants)
#                    기준 맞춤 주변의 견고성 점검(cmd_fit.R 을 변형 설정으로 다시 실행)
#
# English
#   What : extinction-rule comparison (h & χ Per exception off), systematic error floor,
#          sensitivity to [M/H] ±0.2 dex, R_V 2.8/3.4 and a wider age grid, verdict diagnostics.
#   Paper: Section III (systematic errors, sensitivity), Table 4 total errors.
#   In   : output/cmd/cmd_distances.csv, cmd_references*.csv (08_03 --mh-shift/--suffix)
#   Out  : output/cmd/cmd_extinction_rule_comparison.csv, cmd_distances_systematic.csv,
#          cmd_distances_cluster_systematic.csv, cmd_sensitivity.csv, cmd_verdict_diagnostics.csv,
#          cmd_verdict_summary.csv, variants/<name>/   (the paper's copies are in results/)
#   Run  : Rscript code/R/cmd_robustness.R [--rerun]     (from the repository root)
#   Public version: only paths and this header changed.
#
# 한국어
#   소광 규칙 비교, 계통 오차 바닥, [M/H]·R_V·나이 격자 민감도, 판정 진단을 만든다.
#   논문 Ⅲ장(계통 오차·민감도), 표 4 의 총오차. 경로와 이 머리 주석만 바꿨다.
# =============================================================================
# cmd_robustness.R — 성단 CMD 거리의 견고성 점검(모의 심사 paper_03 대응, 2026-10-12)
#
# 기준 결과(cmd_fit.R 기본 실행: output/cmd/cmd_distances.csv·cmd_distances_cluster.csv)는 바꾸지 않고, 그 옆에 다음을 만든다.
#  1 소광 예외 비교   h·χ Per(NGC869·NGC884) 작업을 원래 소광 채택 규칙(USER_FIT_E 없음)으로도 맞춰 나란히
#                     → output/cmd/cmd_extinction_rule_comparison.csv (작업·성단 결합)
#  2 계통 오차 바닥   같은 성단의 독립 작업(장비 조합)끼리 (m−M)_0 산포가 통계 오차로 설명되지 않는 몫 σ_inter(최대우도:
#                     χ²/자유도 = 1)과 표준화 영점 계통 σ_ZP 중 큰 값을 σ_sys 로 두고 총오차 = √(통계² + σ_sys²).
#                     여기에 모형 계통(작업별 민감도: [M/H] 1σ 0.1 dex, R_V 1σ 0.2)을 더한 총오차(+모형)도 따로.
#                     → output/cmd/cmd_distances_systematic.csv(작업), cmd_distances_cluster_systematic.csv(성단)
#  3 민감도           [M/H] ±0.2 dex, R_V 2.8·3.4, 나이 격자 넓힘(산개 ±1.0 dex, 구상 9.70–10.13)
#                     → output/cmd/cmd_sensitivity.csv (작업·성단별 Δ(m−M)_0·ΔE(B−V)·Δlog t)
#  4 판정 진단        판정과 문헌 대비 차의 관계, 기준마다 평가됐는지(NA)·통과했는지, 구상성단은 Harris·HR23·BV21(Baumgardt & Vasiliev 2021) 모두
#                     → output/cmd/cmd_verdict_diagnostics.csv, cmd_verdict_summary.csv
# 변형 맞춤은 cmd_fit.R 을 환경 변수(CMD_VARIANT·CMD_USER_FIT_E·CMD_RV·CMD_REFS)로 다시 불러 output/cmd/variants/<이름>/ 에
# 만든다. 변형들은 작업마다 같은 난수 씨앗을 써서(부트스트랩이 같음) 'variants/base' 와의 차이가 설정 변화만의 효과다.
# 민감도용 참고표는 08_03 이 만든다: --mh-shift ±0.2 --suffix _MHm0.2/_MHp0.2, --age-halfwidth 1.0 --gc-age-lo 9.70 --suffix _agewide.
#
# 실행(볼트 루트): ~/anaconda3/envs/R_env/bin/Rscript Code/R/cmd_robustness.R [--rerun]
source("code/R/_common.R")
OUT <- "cmd"
LOGF <- out_path(OUT, "cmd_robustness_log.txt")
cat(sprintf("cmd_robustness.R 실행 %s\n", format(Sys.time())), file = LOGF)
say <- function(...) { m <- paste0(...); message(m); cat(m, "\n", file = LOGF, append = TRUE) }
rerun <- "--rerun" %in% commandArgs(trailingOnly = TRUE)
RV0 <- 3.1
SIG_ZP <- sqrt(0.02^2 + (RV0 * 0.01)^2)   # 표준화 영점 계통: V 0.02, B−V 0.01(→ E → 3.1×) — Gaia 합성 JKC 의 1–2% 계통(Montegriffo+2023)

base_d <- read_csv(out_path(OUT, "cmd_distances.csv"), show_col_types = FALSE)
refs <- read_csv(out_path(OUT, "cmd_references.csv"), show_col_types = FALSE)
gm_jobs <- base_d |> filter(verdict %in% c("GOOD", "MARGINAL")) |> pull(job)
say(sprintf("기준: %d작업(GOOD %d, MARGINAL %d)", nrow(base_d), sum(base_d$verdict == "GOOD"), sum(base_d$verdict == "MARGINAL")))
mu_of <- function(d) 5 * log10(d) - 5
half <- function(a, b) (b - a) / 2

# ------------------------------------------------------------------ 변형 실행
rscript <- file.path(R.home("bin"), "Rscript")
variants <- list(
  base       = list(env = character(0), jobs = gm_jobs),
  rule_noexc = list(env = c(CMD_USER_FIT_E = "none"), jobs = base_d$job[base_d$cluster %in% c("NGC869", "NGC884") & base_d$verdict != "NOT POSSIBLE"]),
  RV2.8      = list(env = c(CMD_RV = "2.8"), jobs = gm_jobs),
  RV3.4      = list(env = c(CMD_RV = "3.4"), jobs = gm_jobs),
  MHm0.2     = list(env = c(CMD_REFS = "cmd_references_MHm0.2.csv"), jobs = gm_jobs),
  MHp0.2     = list(env = c(CMD_REFS = "cmd_references_MHp0.2.csv"), jobs = gm_jobs),
  agewide    = list(env = c(CMD_REFS = "cmd_references_agewide.csv"), jobs = gm_jobs)
)
vres <- list()
for (vn in names(variants)) {
  v <- variants[[vn]]
  f <- out_path(OUT, "variants", vn, "cmd_distances.csv")
  if (rerun || !file.exists(f)) {
    if (length(v$env) && "CMD_REFS" %in% names(v$env) && !file.exists(out_path(OUT, v$env[["CMD_REFS"]]))) {
      say("변형 ", vn, ": 참고표 ", v$env[["CMD_REFS"]], " 없음 → 건너뜀(08_03 으로 만들 것)"); next
    }
    env <- c(paste0("CMD_VARIANT=", vn), if (length(v$env)) paste0(names(v$env), "=", v$env))
    say(sprintf("변형 %s 실행(%d작업) %s", vn, length(v$jobs), paste(env, collapse = " ")))
    rc <- system2(rscript, c("code/R/cmd_fit.R", v$jobs), env = env, stdout = FALSE, stderr = FALSE)
    if (rc != 0) say("  실패 코드 ", rc)
  }
  if (file.exists(f)) vres[[vn]] <- read_csv(f, show_col_types = FALSE) |> mutate(variant = vn)
}

comb <- function(d) {   # cmd_fit.R 과 같은 결합(역분산 가중, s 하한 0.01)
  d |> filter(verdict %in% c("GOOD", "MARGINAL"), is.finite(mM0)) |>
    mutate(s = pmax((mM0_84 - mM0_16) / 2, 0.01)) |>
    group_by(cluster) |>
    summarise(n_jobs = n(), mM0 = sum(mM0 / s^2) / sum(1 / s^2), e_mM0 = sqrt(1 / sum(1 / s^2)),
              EBV = sum(EBV_adopted / s^2) / sum(1 / s^2), .groups = "drop") |>
    mutate(dist_pc = 10^(mM0 / 5 + 1))
}

# ------------------------------------------------------------------ 1 소광 예외 비교
if (!is.null(vres$rule_noexc) && !is.null(vres$base)) {
  hx <- base_d |> filter(cluster %in% c("NGC869", "NGC884"), verdict != "NOT POSSIBLE") |>
    transmute(job, cluster, verdict, fit_EBV, EBV_SF11, EBV_HR23,
              EBV_exception = EBV_adopted, src_exception = EBV_adopted_src, mM0_exception = mM0,
              err_exception = half(mM0_16, mM0_84), dist_exception = dist_pc)
  nr <- vres$rule_noexc |> transmute(job, verdict_rule = verdict, EBV_rule = EBV_adopted, src_rule = EBV_adopted_src,
                                     mM0_rule = mM0, err_rule = half(mM0_16, mM0_84), dist_rule = dist_pc)
  bs <- vres$base |> filter(job %in% hx$job) |> transmute(job, mM0_base_seeded = mM0)
  cmpx <- hx |> left_join(nr, by = "job") |> left_join(bs, by = "job") |>
    mutate(d_mM0_rule_minus_exception = mM0_rule - mM0_base_seeded,
           d_dist_pct = 100 * (10^(d_mM0_rule_minus_exception / 5) - 1), exception_applied = src_exception != src_rule)
  cl_exc <- comb(base_d |> filter(cluster %in% c("NGC869", "NGC884"))) |> mutate(choice = "예외(맞춤 E 채택, 기준 결과)")
  cl_rule <- comb(vres$rule_noexc) |> mutate(choice = "원래 규칙(SF11 비교 → HR23 E)")
  cl_x <- bind_rows(cl_exc, cl_rule) |> left_join(refs |> select(cluster, HR23_dist50), by = "cluster") |>
    mutate(d_mu_HR23 = mM0 - mu_of(HR23_dist50))
  write_csv(bind_rows(cmpx |> mutate(level = "job"),
                      cl_x |> transmute(level = "cluster", cluster, choice, n_jobs, EBV_comb = EBV, mM0_comb = mM0,
                                        e_mM0_comb = e_mM0, dist_comb = dist_pc, HR23_dist50, d_mu_HR23)),
            out_path(OUT, "cmd_extinction_rule_comparison.csv"))
  say("\n[1] h·χ Per 소광 예외 비교(작업):")
  for (i in seq_len(nrow(cmpx))) with(cmpx[i, ], say(sprintf(
    "  %s: 예외 E %.3f → (m−M)_0 %.2f (%.0f pc) | 원래 규칙 E %.3f (%s) → %.2f (%.0f pc), Δμ %+.2f (%+.1f%%)%s",
    job, EBV_exception, mM0_exception, dist_exception, EBV_rule, src_rule, mM0_rule, dist_rule,
    d_mM0_rule_minus_exception, d_dist_pct, if (exception_applied) "" else " — 예외가 실제로 작용하지 않은 작업")))
  for (i in seq_len(nrow(cl_x))) with(cl_x[i, ], say(sprintf("  성단 %s [%s]: E %.3f, (m−M)_0 %.2f ± %.2f, %.0f pc, Gaia 대비 Δμ %+.2f",
                                                             cluster, choice, EBV, mM0, e_mM0, dist_pc, d_mu_HR23)))
}

# ------------------------------------------------------------------ 2 계통 오차 바닥
jj <- base_d |> filter(verdict %in% c("GOOD", "MARGINAL"), is.finite(mM0)) |> mutate(s = pmax(half(mM0_16, mM0_84), 0.01))
multi <- jj |> group_by(cluster) |> filter(n() >= 2) |> ungroup()
chi_ratio <- function(ss, d) {
  d |> group_by(cluster) |> mutate(w = 1 / (s^2 + ss^2), mbar = sum(w * mM0) / sum(w)) |>
    summarise(chi = sum((mM0 - mbar)^2 * w), dof = n() - 1, .groups = "drop") |>
    summarise(r = sum(chi) / sum(dof)) |> pull(r)
}
sig_inter <- function(d) if (nrow(d) < 2 || chi_ratio(0, d) <= 1) 0 else uniroot(function(x) chi_ratio(x, d) - 1, c(0, 3))$root
s_all <- sig_inter(multi)
s_good <- sig_inter(multi |> filter(verdict == "GOOD") |> group_by(cluster) |> filter(n() >= 2) |> ungroup())
SIG_SYS <- max(s_all, SIG_ZP)
say(sprintf("\n[2] 계통 오차: 장비 조합 사이 σ_inter = %.3f mag(GOOD·MARGINAL, 2작업 이상 성단 %d개·%d작업; χ²/자유도 %.2f → 1), GOOD 만 %.3f; 영점 σ_ZP = %.3f → σ_sys = %.3f mag",
            s_all, n_distinct(multi$cluster), nrow(multi), chi_ratio(0, multi), s_good, SIG_ZP, SIG_SYS))
# 모형 계통(작업별, 민감도 변형에서): [M/H] 1σ = 0.1 dex 로 보고 ±0.2 dex 응답의 반폭 × 0.5, R_V 1σ = 0.2 로 보고
# 2.8·3.4 응답의 반폭 × 2/3 (응답이 선형이라고 가정). 변형이 없는 작업은 NA.
dmu_of <- function(vn) if (is.null(vres[[vn]]) || is.null(vres$base)) NULL else
  vres[[vn]] |> select(job, mM0) |> inner_join(vres$base |> select(job, m0 = mM0), by = "job") |> transmute(job, d = mM0 - m0)
mod <- tibble(job = base_d$job)
for (vn in c("MHm0.2", "MHp0.2", "RV2.8", "RV3.4")) { x <- dmu_of(vn); if (!is.null(x)) mod <- mod |> left_join(x |> rename(!!vn := d), by = "job") }
mod <- mod |> mutate(sig_MH = if (all(c("MHm0.2", "MHp0.2") %in% names(mod))) abs(MHp0.2 - MHm0.2) / 2 * 0.5 else NA_real_,
                     sig_RV = if (all(c("RV2.8", "RV3.4") %in% names(mod))) abs(RV2.8 - RV3.4) / 2 * (2 / 3) else NA_real_)
sysj <- base_d |> left_join(mod |> select(job, sig_MH, sig_RV), by = "job") |>
  mutate(mM0_err_statsys = half(mM0_16, mM0_84), mM0_err_sysfloor = ifelse(is.finite(mM0), SIG_SYS, NA),
         mM0_err_total = sqrt(mM0_err_statsys^2 + mM0_err_sysfloor^2),
         mM0_err_model = sqrt(sig_MH^2 + sig_RV^2),
         mM0_err_total_model = sqrt(mM0_err_total^2 + mM0_err_model^2),
         dist_pc16_total = 10^((mM0 - mM0_err_total) / 5 + 1), dist_pc84_total = 10^((mM0 + mM0_err_total) / 5 + 1),
         dist_pc16_total_model = 10^((mM0 - mM0_err_total_model) / 5 + 1), dist_pc84_total_model = 10^((mM0 + mM0_err_total_model) / 5 + 1)) |>
  select(job, cluster, verdict, mM0, mM0_err_stat, mM0_err_sys, mM0_err_statsys, mM0_err_sysfloor, mM0_err_total,
         sig_MH, sig_RV, mM0_err_model, mM0_err_total_model,
         dist_pc, dist_pc16, dist_pc84, dist_pc16_total, dist_pc84_total, dist_pc16_total_model, dist_pc84_total_model)
write_csv(sysj, out_path(OUT, "cmd_distances_systematic.csv"))
clt <- jj |> left_join(sysj |> select(job, mM0_err_model), by = "job") |>
  mutate(st = sqrt(s^2 + SIG_SYS^2), sm = sqrt(st^2 + coalesce(mM0_err_model, 0)^2)) |> group_by(cluster) |>
  summarise(n_jobs = n(), verdicts = paste(verdict, collapse = ";"), mM0 = sum(mM0 / s^2) / sum(1 / s^2),
            e_stat = sqrt(1 / sum(1 / s^2)), mM0_tot = sum(mM0 / st^2) / sum(1 / st^2), e_total = sqrt(1 / sum(1 / st^2)),
            mM0_totm = sum(mM0 / sm^2) / sum(1 / sm^2),
            e_total_model = sqrt(1 / sum(1 / sm^2)), .groups = "drop") |>
  left_join(refs |> select(cluster, kind, HR23_dist50, HR23_dist16, HR23_dist84, Harris_Rsun_kpc, BV21_Rsun_kpc, e_BV21_Rsun_kpc), by = "cluster") |>
  mutate(e_lit = half(mu_of(HR23_dist16), mu_of(HR23_dist84)), d_mu_HR23 = mM0 - mu_of(HR23_dist50),
         d_mu_HR23_tot = mM0_tot - mu_of(HR23_dist50),
         z_stat = d_mu_HR23 / sqrt(e_stat^2 + e_lit^2), z_total = d_mu_HR23_tot / sqrt(e_total^2 + e_lit^2),
         d_mu_HR23_totm = mM0_totm - mu_of(HR23_dist50), z_total_model = d_mu_HR23_totm / sqrt(e_total_model^2 + e_lit^2),
         d_mu_Harris = ifelse(is.finite(Harris_Rsun_kpc), mM0 - mu_of(Harris_Rsun_kpc * 1000), NA),
         d_mu_BV21 = ifelse(is.finite(BV21_Rsun_kpc), mM0 - mu_of(BV21_Rsun_kpc * 1000), NA),
         e_mu_BV21 = ifelse(is.finite(BV21_Rsun_kpc), 5 / log(10) * e_BV21_Rsun_kpc / BV21_Rsun_kpc, NA),
         z_BV21_total = d_mu_BV21 / sqrt(e_total^2 + e_mu_BV21^2),
         dist_pc = 10^(mM0 / 5 + 1), dist_pc_tot = 10^(mM0_tot / 5 + 1),
         good_cluster = grepl("GOOD", verdicts))
write_csv(clt, out_path(OUT, "cmd_distances_cluster_systematic.csv"))
gc6 <- clt |> filter(good_cluster)
say(sprintf("  GOOD 성단 %d개: Gaia(HR23) 대비 1σ 안 — 통계만 %d / +영점 바닥 %d / +모형([M/H]·R_V) %d; 2σ 안 — %d / %d / %d",
            nrow(gc6), sum(abs(gc6$z_stat) <= 1), sum(abs(gc6$z_total) <= 1), sum(abs(gc6$z_total_model) <= 1),
            sum(abs(gc6$z_stat) <= 2), sum(abs(gc6$z_total) <= 2), sum(abs(gc6$z_total_model) <= 2)))
# 참고: Gaia 와의 차이 자체로 정한 경험적 바닥(순환적이라 채택하지 않음): Σ Δμ²/(e²+σ²) = N 이 되는 σ
emp <- function(x) if (sum(x^2 / (gc6$e_stat^2 + gc6$e_lit^2)) <= nrow(gc6)) 0 else
  uniroot(function(ss) sum(gc6$d_mu_HR23^2 / (gc6$e_stat^2 + gc6$e_lit^2 + ss^2)) - nrow(gc6), c(0, 3))$root
say(sprintf("  참고: GOOD 성단 Δμ(HR23) 표준편차 %.3f, Gaia 대비 경험적 바닥(χ²/N = 1) %.3f mag(순환적이라 채택 안 함)",
            sd(gc6$d_mu_HR23), emp(gc6$d_mu_HR23)))
for (i in seq_len(nrow(gc6))) with(gc6[i, ], say(sprintf("    %s: (m−M)_0 %.2f ± %.2f(통계) → ± %.2f(+영점) → ± %.2f(+모형), Δμ(HR23) %+.2f, z %+.1f → %+.1f → %+.1f",
                                                         cluster, mM0, e_stat, e_total, e_total_model, d_mu_HR23, z_stat, z_total, z_total_model)))

# ------------------------------------------------------------------ 3 민감도
if (!is.null(vres$base)) {
  b0 <- vres$base |> select(job, cluster, verdict0 = verdict, mM0_0 = mM0, E_0 = EBV_adopted, age_0 = logAge_adopted)
  sens <- bind_rows(lapply(setdiff(names(vres), c("base", "rule_noexc")), function(vn) {
    vres[[vn]] |> select(job, verdict, mM0, EBV_adopted, logAge_adopted) |> inner_join(b0, by = "job") |>
      transmute(level = "job", test = vn, job, cluster, verdict_base = verdict0, verdict_variant = verdict,
                d_mM0 = mM0 - mM0_0, d_EBV = EBV_adopted - E_0, d_logAge = logAge_adopted - age_0)
  }))
  cb0 <- comb(vres$base |> filter(job %in% gm_jobs)) |> select(cluster, mM0_0 = mM0, E_0 = EBV)
  sens_cl <- bind_rows(lapply(setdiff(names(vres), c("base", "rule_noexc")), function(vn) {
    comb(vres[[vn]] |> filter(job %in% gm_jobs)) |> inner_join(cb0, by = "cluster") |>
      transmute(level = "cluster", test = vn, cluster, d_mM0 = mM0 - mM0_0, d_EBV = EBV - E_0)
  }))
  write_csv(bind_rows(sens, sens_cl), out_path(OUT, "cmd_sensitivity.csv"))
  say("\n[3] 민감도(성단 결합 (m−M)_0·E(B−V) 변화, 기준 = 같은 씨앗의 variants/base):")
  sm <- sens_cl |> group_by(test) |> summarise(n = n(), med_dmu = median(d_mM0), max_abs_dmu = max(abs(d_mM0)),
                                               med_dE = median(d_EBV), max_abs_dE = max(abs(d_EBV)), .groups = "drop")
  for (i in seq_len(nrow(sm))) with(sm[i, ], say(sprintf("  %-7s 성단 %d: Δμ 중앙 %+.3f, |Δμ| 최대 %.3f; ΔE 중앙 %+.3f, |ΔE| 최대 %.3f",
                                                         test, n, med_dmu, max_abs_dmu, med_dE, max_abs_dE)))
  for (cc in unique(sens_cl$cluster)) {
    x <- sens_cl |> filter(cluster == cc)
    say(sprintf("    %s: %s", cc, paste(sprintf("%s Δμ %+.2f ΔE %+.3f", x$test, x$d_mM0, x$d_EBV), collapse = "; ")))
  }
  chg <- sens |> filter(verdict_base != verdict_variant)
  if (nrow(chg)) say("  판정이 바뀐 작업: ", paste(sprintf("%s(%s: %s→%s)", chg$job, chg$test, chg$verdict_base, chg$verdict_variant), collapse = ", "))
}

# ------------------------------------------------------------------ 4 판정 진단
FEAS_RMS <- 0.05; FEAS_SPAN <- 2.0; FEAS_E <- 0.05; FEAS_N <- 30; FEAS_SIG <- 0.5; FEAS_CROWD <- 0.5
vd <- base_d |> left_join(refs |> select(cluster, kind, HR23_dist50, HR23_logAge50, iso_lage_lo, iso_lage_hi), by = "cluster") |>
  mutate(globular = kind == "globular",
         d_mu_HR23 = ifelse(is.finite(mM0), mM0 - mu_of(HR23_dist50), NA),
         d_mu_Harris = ifelse(is.finite(mM0) & is.finite(lit_dist_Harris), mM0 - mu_of(lit_dist_Harris), NA),
         d_mu_BV21 = ifelse(is.finite(mM0) & is.finite(lit_dist_BV21), mM0 - mu_of(lit_dist_BV21), NA),
         d_mu_ref = ifelse(globular, d_mu_Harris, d_mu_HR23),
         sig_mM0 = half(mM0_16, mM0_84),
         ev_members = is.finite(n_fit), ok_members = n_fit >= FEAS_N,
         ev_rms = is.finite(rms_V) & is.finite(rms_BV), ok_rms = rms_V <= FEAS_RMS & rms_BV <= FEAS_RMS,
         ev_ms_span = !globular & is.finite(ms_span_mag), ok_ms_span = ms_span_mag >= FEAS_SPAN,
         ev_TO_sat = !globular & is.finite(V_TO_expected) & is.finite(HR23_logAge50) & HR23_logAge50 >= 8.5,
         ok_TO_sat = !(V_TO_expected < V_bright01 - 0.5),
         ev_color_err_key = is.finite(e_BV_at_key), ok_color_err_key = e_BV_at_key <= FEAS_E,
         ev_gc_depth = globular & is.finite(V_TO_expected) & is.finite(V_lim95), ok_gc_depth = V_lim95 >= V_TO_expected + 0.5,
         ev_crowd = is.finite(frac_member_crowd), ok_crowd = frac_member_crowd <= FEAS_CROWD,
         ev_sig = is.finite(sig_mM0), ok_sig = sig_mM0 <= FEAS_SIG,
         age_at_grid_edge = is.finite(fit_logAge) & (abs(fit_logAge - iso_lage_lo) < 1e-3 | abs(fit_logAge - iso_lage_hi) < 0.03),
         E_at_grid_edge = as.logical(fit_E_edge))
crit <- c("members", "rms", "ms_span", "TO_sat", "color_err_key", "gc_depth", "crowd", "sig")
for (k in crit) vd[[paste0("ok_", k)]] <- ifelse(vd[[paste0("ev_", k)]], vd[[paste0("ok_", k)]], NA)
write_csv(vd |> select(job, cluster, verdict, globular, mM0, sig_mM0, d_mu_HR23, d_mu_Harris, d_mu_BV21, d_mu_ref, n_fit, rms_V, rms_BV,
                       ms_span_mag, V_TO_expected, V_bright01, V_lim95, e_BV_at_key, frac_member_crowd, fit_logAge,
                       iso_lage_lo, iso_lage_hi, age_at_grid_edge, E_at_grid_edge,
                       all_of(c(paste0("ev_", crit), paste0("ok_", crit))), reasons),
          out_path(OUT, "cmd_verdict_diagnostics.csv"))
vs <- vd |> filter(is.finite(d_mu_ref)) |> group_by(verdict) |>
  summarise(n = n(), med_abs_dmu_ref = median(abs(d_mu_ref)), max_abs_dmu_ref = max(abs(d_mu_ref)),
            med_abs_dmu_HR23 = median(abs(d_mu_HR23), na.rm = TRUE), max_abs_dmu_HR23 = max(abs(d_mu_HR23), na.rm = TRUE),
            n_age_edge = sum(age_at_grid_edge, na.rm = TRUE), .groups = "drop")
evs <- vd |> filter(verdict != "NOT POSSIBLE") |> summarise(across(starts_with("ev_"), ~ sum(.x, na.rm = TRUE)), n = n())
write_csv(bind_rows(vs |> mutate(row = "by_verdict"),
                    evs |> mutate(row = "n_jobs_where_criterion_evaluated", verdict = "GOOD+MARGINAL")),
          out_path(OUT, "cmd_verdict_summary.csv"))
say("\n[4] 판정 진단(문헌 기준: 산개 HR23 Gaia, 구상 Harris):")
for (i in seq_len(nrow(vs))) with(vs[i, ], say(sprintf("  %-9s %2d작업: |Δμ| 중앙 %.2f, 최대 %.2f (HR23 기준 중앙 %.2f, 최대 %.2f), 나이 격자 끝 %d",
                                                       verdict, n, med_abs_dmu_ref, max_abs_dmu_ref, med_abs_dmu_HR23, max_abs_dmu_HR23, n_age_edge)))
say("  기준별 실제로 평가된 작업 수(GOOD+MARGINAL ", evs$n, "): ",
    paste(sprintf("%s %d", sub("ev_", "", names(evs)[startsWith(names(evs), "ev_")]), unlist(evs[startsWith(names(evs), "ev_")])), collapse = ", "))
gcd <- vd |> filter(globular, is.finite(mM0))
for (i in seq_len(nrow(gcd))) with(gcd[i, ], say(sprintf("  구상 %s: Δμ Harris %+.2f, HR23(Gaia) %+.2f, BV21 %+.2f", job, d_mu_Harris, d_mu_HR23, d_mu_BV21)))
gcc <- clt |> filter(kind == "globular")
for (i in seq_len(nrow(gcc))) with(gcc[i, ], say(sprintf("  구상 성단 %s 결합: Δμ Harris %+.2f, HR23(Gaia) %+.2f, BV21 %+.2f (BV21 %.0f ± %.0f pc, z(총오차) %+.1f)",
                                                         cluster, d_mu_Harris, d_mu_HR23, d_mu_BV21, BV21_Rsun_kpc * 1000, e_BV21_Rsun_kpc * 1000, z_BV21_total)))
say("끝")
