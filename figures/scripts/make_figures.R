# =============================================================================
# make_figures.R — the figures of the paper (greyscale *_bw for print, *_color for slides)
#                  논문 그림(인쇄용 흑백 *_bw, 강의용 컬러 *_color)
#
# English
#   Run from the repository root after make_tables_numbers.R (it reads paper03_derived.csv):
#       Rscript figures/scripts/make_figures.R
#   In   : results/cmd_distances.csv, cmd_references.csv, results/isochrones/,
#          results/jobs/<job>/06_phot/cmd_<job>.csv, output/paper/scripts/paper03_derived.csv
#   Out  : output/paper/images/F*_{bw,color}.{pdf,png}   (the paper's copies: figures/)
#          F1_cmd_panels      Fig. 1  observed CMDs with the fitted isochrone
#          F3_distance        Fig. 2  CMD distance vs. literature (Gaia) distance
#          F4_reddening       Fig. 3  fitted vs. independent E(B−V)
#          F6_multi_exposure  Fig. 4  short-exposure stack and the saturation limit
#          F2_dereddened, F5_std_residuals  supplementary (not in the paper)
#   Font : Liberation Sans (Linux system copy, else the copy in the R package sysfonts).
#   Public version: only input/output paths and the font file location changed; this header added.
#
# 한국어
#   make_tables_numbers.R 다음에 저장소 맨 위에서 실행. 출력은 output/paper/images/.
#   논문 그림 1 = F1, 그림 2 = F3, 그림 3 = F4, 그림 4 = F6 (F2·F5 는 보충 그림).
#   공개판에서 바꾼 것: 입출력 경로·글꼴 파일 위치와 이 머리 주석뿐.
# =============================================================================

# make_figures.R — paper_03 그림(F1–F5)을 파이프라인 산출물에서 R 로 그린다.
#
# 입력(읽기만): output/cmd/cmd_distances.csv, cmd_references.csv, isochrones/*.dat,
#              C5-CMD/_cmd/<작업>/06_phot/cmd_<작업>.csv, scripts/paper03_derived.csv(make_tables_numbers.R)
# (2026-10-12 최종: 다중 노출 작업을 주 결과로, F6 다중·단일 노출 비교 추가)
# 출력(각 그림 _color·_bw 두 판, 논문은 _bw): images/F1_cmd_panels.{pdf,png}  대표 작업의 관측 CMD + 맞춘 등시선
#       images/F2_dereddened.{pdf,png}  GOOD 성단의 소광 보정 CMD(M_V vs (B−V)_0) — 2026-10-12 축약으로 논문에서는 뺌
#       images/F3_distance.{pdf,png}    CMD 거리 대 문헌 거리, Δμ
#       images/F4_reddening.{pdf,png}   맞춤 E(B−V) 대 독립 추정(HR23, SF11, Bayestar19)
#       images/F5_std_residuals.{pdf,png} Gaia 합성 측광 표준화 잔차(시스템별)
# 그림 폭: 단폭 88 mm, 양단 180 mm (CLAUDE.md). 축 이름은 영어(캡션이 영어인 KESS 관례, paper_02 와 같게).
# 실행(볼트 루트에서): ~/anaconda3/envs/R_env/bin/Rscript paper/paper_03_cluster_cmd/scripts/make_figures.R

# Paths (public repository): run from the repository root. Inputs come from results/, everything
# written goes to output/paper/ (sub/*.tex, scripts/paper03_derived.csv, images/F*).
# 경로(공개 저장소): 저장소 맨 위에서 실행. 입력은 results/, 출력은 output/paper/ 아래(sub/, scripts/, images/).
source("code/R/_common.R")
PROJ <- REPO
PAPER <- file.path(REPO, "output", "paper")
for (d in c("sub", "scripts", "images")) dir.create(file.path(PAPER, d), recursive = TRUE, showWarnings = FALSE)
# R_env 의 fontconfig 가 NanumGothic 을 다른 글꼴로 잡는 문제(cmd_fit.R 주석) → 파일을 직접 등록
FONT <- KO_SANS
# 그림 글자는 영어뿐이므로 '−'(U+2212)·그리스 문자가 있는 Liberation Sans 를 직접 등록해 쓴다
# (R_env 의 fontconfig 가 이름으로 다른 글꼴을 잡는 문제 — cmd_fit.R 주석; 나눔고딕에는 U+2212 가 없어 네모로 나왔다).
local({
  # Liberation Sans: the Linux system copy, else the copy shipped with the R package sysfonts
  # Liberation Sans: 리눅스 시스템 글꼴, 없으면 R 패키지 sysfonts 에 들어 있는 것
  d <- "/usr/share/fonts/truetype/liberation/"
  if (!file.exists(file.path(d, "LiberationSans-Regular.ttf"))) d <- paste0(system.file("fonts", package = "sysfonts"), "/")
  f <- paste0(d, c("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSans-Italic.ttf", "LiberationSans-BoldItalic.ttf"))
  if (all(file.exists(f))) {
    try(systemfonts::register_font("P06Sans", plain = f[1], bold = f[2], italic = f[3], bolditalic = f[4]), silent = TRUE)
    FONT <<- "P06Sans"
  }
})
IMG <- file.path(PAPER, "images")
savep <- function(p, name, w, h) {
  for (fmt in c("pdf", "png")) {
    f <- file.path(IMG, paste0(name, ".", fmt))
    ggsave(f, p, device = if (fmt == "pdf") grDevices::cairo_pdf else ragg::agg_png,
           width = w, height = h, units = "mm", dpi = 600, bg = "white")
  }
  message("저장: ", name)
}
th <- function(bs = 7) theme_exo(base_size = bs, base_family = FONT) +
  theme(plot.title = element_text(size = bs, face = "plain"), legend.key.size = unit(3, "mm"))

dist <- read_csv(results_path("cmd_distances.csv"), show_col_types = FALSE, guess_max = 1e5)
refs <- read_csv(results_path("cmd_references.csv"), show_col_types = FALSE, guess_max = 1e5)
CC <- read_csv(file.path(PAPER, "scripts", "paper03_derived.csv"), show_col_types = FALSE)
SYSID <- c(`GSON300_STF-8300M-SN1709_1bin` = "G1", `GSON300_STL-11000M-SN1244_1bin` = "G2",
           `GSON300_STL-11000M-SN4587_1bin` = "G3", `RiLA600_ASI6200MMPro_3bin` = "R1")
CLN <- c(NGC2682 = "M67", M36 = "M36", NGC2281 = "NGC 2281", NGC7789 = "NGC 7789", NGC869 = "NGC 869 (h Per)",
         NGC884 = "NGC 884 (\u03c7 Per)", NGC7790 = "NGC 7790", NGC1496 = "NGC 1496", NGC2259 = "NGC 2259", M3 = "M3", M13 = "M13")
dist <- dist |> mutate(sys = coalesce(SYSID[combo], combo), cname = coalesce(CLN[cluster], cluster), multi = as.logical(multi_exposure))

read_parsec <- function(path) {
  x <- readLines(path)
  hdr <- tail(grep("^# Zini", x, value = TRUE), 1)
  cn <- strsplit(sub("^#\\s*", "", hdr), "\\s+")[[1]]
  d <- read.table(text = x[!grepl("^#", x)], col.names = cn, fill = TRUE)
  d |> mutate(BV0 = Bmag - Vmag, MV = Vmag) |> filter(label <= 7)
}
iso_for <- function(r) {     # 채택 나이의 등시선(cmd_fit.R 과 같은 선택: 가장 가까운 logAge)
  f <- refs$iso_file[refs$cluster == r$cluster][1]
  d <- read_parsec(iso_path(f))
  a <- unique(round(d$logAge, 3)); a <- a[which.min(abs(a - r$logAge_adopted))]
  d |> filter(abs(logAge - a) < 1e-4) |> arrange(Mini)
}
# 별 목록: 그림용 분류. fit = 맞춤에 쓰인 멤버(측광 양호·변광 후보 아님), short = 그 가운데 짧은 노출 스택 값,
# wing = 포화되어 날개 맞춤만 된 멤버(맞춤 제외), var = 변광 후보 멤버, field = 측광 양호 비멤버.
# 측광 양호 기준은 cmd_fit.R 과 같다(good, V·B−V 있음, 오차 < 0.1).
stars <- function(jn) {
  f <- results_path("jobs", jn, "06_phot", paste0("cmd_", jn, ".csv"))
  d <- read_csv(f, show_col_types = FALSE, guess_max = 1e5) |>
    mutate(across(any_of(c("good", "member", "var_cand", "sat_wing")), as.logical))
  if (!"sat_wing" %in% names(d)) d$sat_wing <- FALSE
  ok <- d$good & is.finite(d$V) & is.finite(d$BV) & d$e_V < 0.1 & d$e_BV < 0.1
  d |> mutate(ok = ok %in% TRUE,
              cls = case_when(member & sat_wing & is.finite(V) & is.finite(BV) ~ "wing",
                              !ok ~ NA_character_,
                              member & var_cand ~ "var",
                              member & (src_v == "short" | src_b == "short") ~ "short",
                              member ~ "fit",
                              TRUE ~ "field")) |> filter(!is.na(cls))
}
v_range <- function(s) range(c(s$V[s$cls != "field"], quantile(s$V, c(0.001, 0.999)))) + c(-0.3, 0.3)
# ------------------------------------------------------------------ 컬러·흑백 두 판(사용자 요청 2026-10-12)
# 모든 그림을 컬러(images/F*_color.*)와 흑백(images/F*_bw.*)으로 저장한다. 논문에는 흑백만 넣는다(컬러는 강의 자료용).
# 흑백판은 색상만으로 구분하지 않는다: 기호(채움/빈 원·세모·×), 선 종류, 회색 단계(black / grey40 / grey70)로 나눈다.
SYS_LEV <- c("G1", "G2", "G3", "R1")
# 판정 표기(사용자 결정 2026-10-13): 파이프라인 값 GOOD/MARGINAL/NOT POSSIBLE → 그림에는 feasible/marginal/not feasible
VLAB <- c(GOOD = "feasible", MARGINAL = "marginal", `NOT POSSIBLE` = "not feasible")
SYS_SHAPE <- c(G1 = 21, G2 = 22, G3 = 24, R1 = 23)                 # 흑백: 시스템 = 기호 모양
sty <- function(bw) { if (bw) list(fit = "black", short = "black", var = "grey35", wing = "grey40", iso = "grey45", field = "grey80",
                                isolty = "solid", isolwd = 0.6, pt = "black", fn = "black", fnlty = "dashed")
                       else list(fit = PAL_EXO[2], short = PAL_EXO[2], var = PAL_EXO[6], wing = PAL_EXO[5], iso = PAL_EXO[3], field = "grey78",
                                isolty = "solid", isolwd = 0.35, pt = PAL_EXO[2], fn = PAL_EXO[3], fnlty = "solid") }
save2 <- function(build, name, w, h) {   # build(bw) → ggplot
  for (bw in c(FALSE, TRUE)) savep(build(bw), paste0(name, if (bw) "_bw" else "_color"), w, h)
}
cmd_panel <- function(r, ttl, bs = 6.5, ylim = NULL, bw = FALSE) {
  st <- sty(bw)
  s <- stars(r$job)
  if (is.null(ylim)) ylim <- v_range(s)
  iso <- iso_for(r) |> arrange(Mini) |> mutate(x = BV0 + r$EBV_adopted, y = MV + r$mMV_adopted)
  iso$seg <- c(0, cumsum(sqrt(diff(iso$x)^2 + diff(iso$y)^2) > 0.4))
  ggplot(s, aes(BV, V)) +
    geom_point(data = filter(s, cls == "field"), colour = st$field, size = 0.15) +
    geom_path(data = iso, aes(x, y, group = seg), colour = st$iso, linewidth = st$isolwd, linetype = st$isolty) +
    geom_point(data = filter(s, cls == "fit"), colour = st$fit, size = 0.35) +
    geom_point(data = filter(s, cls == "short"), colour = st$short, shape = 1, size = 1.1, stroke = 0.35) +
    geom_point(data = filter(s, cls == "var"), colour = if (bw) "black" else st$var, shape = 4, size = 1.4, stroke = 0.55) +
    geom_point(data = filter(s, cls == "wing"), colour = st$wing, shape = 2, size = 0.9, stroke = 0.35) +
    scale_y_reverse() +
    coord_cartesian(xlim = quantile(s$BV, c(0.002, 0.998)) + c(-0.1, 0.1), ylim = rev(ylim)) +
    labs(x = expression(italic(B) * "−" * italic(V)), y = expression(italic(V)), title = ttl) + th(bs)
}

# ------------------------------------------------------------------ F1 대표 CMD(다중 노출 작업)
pick <- c("NGC2682__RiLA600_ASI6200MMPro_3bin", "M36__RiLA600_ASI6200MMPro_3bin",
          "NGC2281__RiLA600_ASI6200MMPro_3bin", "NGC869__GSON300_STF-8300M-SN1709_1bin",
          "NGC7789__GSON300_STL-11000M-SN1244_1bin", "M3__RiLA600_ASI6200MMPro_3bin")
pick <- pick[pick %in% dist$job[is.finite(dist$mM0)]]
# 세로축(V)은 모든 패널에 같게(사용자 요청 2026-10-12)
VLIM <- range(unlist(lapply(pick, function(j) v_range(stars(j)))))
VLIM <- c(floor(VLIM[1] * 2) / 2, ceiling(VLIM[2] * 2) / 2)
cat(sprintf("F1 공통 V 범위: %.1f – %.1f\n", VLIM[1], VLIM[2]))
save2(function(bw) wrap_plots(lapply(seq_along(pick), function(k) {
  r <- dist |> filter(job == pick[k])
  cmd_panel(r, sprintf("(%s) %s, %s [%s]", letters[k], r$cname, r$sys, VLAB[r$verdict]), ylim = VLIM, bw = bw)
}), ncol = 3), "F1_cmd_panels", 180, 118)

# ------------------------------------------------------------------ F2 소광 보정 CMD(강의용; 2026-10-12 축약으로 논문에서는 뺌)
gb <- dist |> filter(verdict == "GOOD", multi, is.finite(mM0)) |> mutate(s = (mM0_84 - mM0_16) / 2) |>
  group_by(cluster) |> slice_min(s, n = 1, with_ties = FALSE) |> ungroup()
pts <- bind_rows(lapply(seq_len(nrow(gb)), function(i) { r <- gb[i, ]
  stars(r$job) |> filter(cls %in% c("fit", "short")) |> transmute(cname = r$cname, BV0 = BV - r$EBV_adopted, MV = V - r$mMV_adopted) }))
isos <- bind_rows(lapply(seq_len(nrow(gb)), function(i) { r <- gb[i, ]; iso_for(r) |> transmute(cname = r$cname, label, BV0, MV) }))
mvtop <- pts |> group_by(cname) |> summarise(top = min(MV) - 1, .groups = "drop")
isos <- isos |> left_join(mvtop, by = "cname") |> filter(MV >= top)
lev <- unique(gb$cname[order(gb$logAge_adopted)])
pts$cname <- factor(pts$cname, lev); isos$cname <- factor(isos$cname, lev)
save2(function(bw) {
  p <- ggplot(pts, aes(BV0, MV)) + scale_y_reverse() + coord_cartesian(xlim = c(-0.4, 1.7), ylim = c(7.5, min(pts$MV) - 1)) +
    labs(x = expression((italic(B) * "−" * italic(V))[0]), y = expression(italic(M)[italic(V)])) + th(7) +
    theme(legend.position = c(0.01, 0.01), legend.justification = c(0, 0), legend.background = element_blank())
  if (bw) { p + geom_point(aes(shape = cname), size = 0.6, colour = "grey30") +
    geom_path(data = isos, aes(group = interaction(cname, label), linetype = cname), linewidth = 0.35, colour = "black") +
    scale_shape_manual(values = c(16, 1, 2, 0, 4, 3)[seq_along(lev)], name = NULL) +
    scale_linetype_manual(values = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")[seq_along(lev)], name = NULL)
  } else { p + geom_point(aes(colour = cname), size = 0.3, alpha = 0.7) +
    geom_path(data = isos, aes(group = interaction(cname, label), colour = cname), linewidth = 0.35) +
    scale_colour_manual(values = PAL_EXO[c(2, 3, 4, 5, 6, 1, 7, 8)][seq_along(lev)], name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 1.2, alpha = 1, linewidth = 0.5))) }
}, "F2_dereddened", 88, 95)

# ------------------------------------------------------------------ F3 거리 비교
dd <- dist |> filter(is.finite(dist_pc), verdict %in% c("GOOD", "MARGINAL")) |>
  left_join(refs |> select(cluster, kind), by = "cluster") |>
  mutate(lit = ifelse(kind == "globular", lit_dist_Harris, lit_dist_HR23),
         sys = factor(sys, SYS_LEV),
         grp = factor(paste0(ifelse(multi, "multi-exp., ", "single-exp., "), VLAB[verdict]),
                      c("multi-exp., feasible", "multi-exp., marginal", "single-exp., feasible", "single-exp., marginal")))
dd <- dd |> arrange(desc(multi))                         # 단일 노출 점을 나중에(위에) 그린다
labs_dd <- bind_rows(dd |> group_by(cluster) |> slice(1) |> ungroup() |> mutate(lab = cname),
                     dd |> filter(cluster == "NGC869", sys == "G3") |> mutate(lab = "NGC 869 G3"))   # 가장 큰 이탈 작업
cc <- CC |> mutate(cname = coalesce(CLN[cluster], cluster), e = sqrt(e_mM0^2 + ifelse(is.finite(e_mu_lit), e_mu_lit, 0)^2)) |>
  arrange(dmu) |> mutate(cname = factor(cname, cname))
save2(function(bw) {
  pA <- ggplot(dd, aes(lit, dist_pc)) + geom_abline(linewidth = 0.2) +
    geom_errorbar(aes(ymin = dist_pc16, ymax = dist_pc84), width = 0, linewidth = 0.3, colour = if (bw) "grey50" else "grey40") +
    scale_x_log10() + scale_y_log10() +
    ggrepel::geom_text_repel(data = labs_dd, aes(label = lab), size = 1.8, colour = "black", family = FONT,
                             min.segment.length = 0, seed = 3, max.overlaps = Inf, max.iter = 50000, max.time = 5,
                             box.padding = 0.45, point.padding = 0.25, segment.size = 0.25, segment.colour = "grey40") +
    labs(x = "Literature distance (pc)", y = "CMD distance (pc)", title = "(a) Each observation set") + th(7) +
    theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))
  if (bw) {   # 흑백: 시스템 = 모양, 판정·노출 = 채움(검정 GOOD 다중, 흰 MARGINAL 다중, 회색 단일 노출)
    pA <- pA + geom_point(aes(shape = sys, fill = grp), size = 1.5, stroke = 0.4) +
      scale_shape_manual(values = SYS_SHAPE, name = NULL, drop = TRUE) +
      scale_fill_manual(values = c(`multi-exp., feasible` = "black", `multi-exp., marginal` = "white", `single-exp., feasible` = "grey60", `single-exp., marginal` = "grey90"),
                        name = NULL, drop = TRUE) +
      guides(fill = guide_legend(nrow = 1, override.aes = list(shape = 21)), shape = guide_legend(nrow = 1))
  } else {
    pA <- pA + geom_point(aes(shape = grp, colour = sys), size = 1.3) +
      scale_shape_manual(values = c(`multi-exp., feasible` = 16, `multi-exp., marginal` = 1, `single-exp., feasible` = 15, `single-exp., marginal` = 0), name = NULL, drop = TRUE) +
      scale_colour_manual(values = setNames(PAL_EXO[c(2, 7, 5, 3)], SYS_LEV), name = NULL) +
      guides(shape = guide_legend(nrow = 1), colour = guide_legend(nrow = 1))
  }
  pB <- ggplot(cc, aes(dmu, cname, shape = set)) + geom_vline(xintercept = 0, linewidth = 0.2) +
    geom_errorbar(aes(xmin = dmu - e, xmax = dmu + e), width = 0, linewidth = 0.3, orientation = "y") +
    geom_point(size = 1.4) + scale_shape_manual(values = c(GOOD = 16, MARGINAL = 1), labels = VLAB, name = NULL) +
    labs(x = expression("Δμ = (" * italic(m) * "−" * italic(M) * ")"[0] * " − μ"[lit] * " (mag)"), y = NULL,
         title = "(b) Each cluster (multi-exposure sets combined)") + th(7) + theme(legend.position = "bottom")
  pA + pB + plot_layout(widths = c(1.1, 1))
}, "F3_distance", 180, 86)

# ------------------------------------------------------------------ F4 소광 비교
fe <- dist |> filter(verdict %in% c("GOOD", "MARGINAL"), multi, is.finite(fit_EBV)) |>
  left_join(refs |> select(cluster, kind), by = "cluster") |> filter(kind != "globular")
SRC <- c("HR23 (Gaia members)", "SF11 (whole line of sight)", "Bayestar19 (at literature distance)")
fl <- bind_rows(
  fe |> transmute(cname, fit = fit_EBV, lo = fit_EBV16, hi = fit_EBV84, ref = EBV_HR23, src = SRC[1]),
  fe |> transmute(cname, fit = fit_EBV, lo = fit_EBV16, hi = fit_EBV84, ref = EBV_SF11, src = SRC[2]),
  fe |> transmute(cname, fit = fit_EBV, lo = fit_EBV16, hi = fit_EBV84, ref = EBV_B19, src = SRC[3])) |>
  filter(is.finite(ref)) |> mutate(src = factor(src, SRC))
save2(function(bw) ggplot(fl, aes(ref, fit, shape = src, colour = src)) + geom_abline(linewidth = 0.2) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.25) + geom_point(size = 1.2) +
  scale_shape_manual(values = c(16, 2, 0), name = NULL) +
  scale_colour_manual(values = if (bw) c("black", "grey40", "grey60") else PAL_EXO[c(2, 3, 4)], name = NULL) +
  coord_equal(xlim = c(0, 1.3), ylim = c(0, 1.3)) +
  labs(x = expression("Independent " * italic(E) * "(" * italic(B) * "−" * italic(V) * ")"),
       y = expression("Fitted " * italic(E) * "(" * italic(B) * "−" * italic(V) * ")")) +
  th(7) + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.background = element_blank()),
  "F4_reddening", 88, 80)

# ------------------------------------------------------------------ F5 표준화 잔차
rs <- bind_rows(lapply(dist$job[is.finite(dist$rms_V)], function(jn) {
  f <- results_path("jobs", jn, "06_phot", paste0("cmd_", jn, ".csv"))
  d <- read_csv(f, show_col_types = FALSE, guess_max = 1e5)
  d |> filter(as.logical(comp), is.finite(resid_V)) |>
    transmute(job = jn, BV_syn, resid_V, resid_BV, usedV = as.logical(comp_used_V), usedBV = as.logical(comp_used_BV))
})) |> left_join(dist |> select(job, sys), by = "job")
rl <- bind_rows(rs |> filter(usedV) |> transmute(sys, BV_syn, r = resid_V, q = "V residual"),
                rs |> filter(usedBV) |> transmute(sys, BV_syn, r = resid_BV, q = "(B−V) residual"))
rl$q <- factor(rl$q, c("V residual", "(B−V) residual"))
save2(function(bw) ggplot(rl, aes(BV_syn, r)) + geom_hline(yintercept = 0, linewidth = 0.2) +
  geom_point(size = 0.12, alpha = 0.35, colour = if (bw) "black" else PAL_EXO[2]) +
  facet_grid(q ~ sys) + coord_cartesian(ylim = c(-0.15, 0.15), xlim = c(-0.2, 2.0)) +
  labs(x = expression((italic(B) * "−" * italic(V))[Gaia ~ synth]), y = "Synthetic − standardized (mag)") + th(6.5),
  "F5_std_residuals", 180, 66)
cat(sprintf("F5 비교성 점: V %d, B−V %d (맞춤에 쓴 것만)\n", sum(rs$usedV, na.rm = TRUE), sum(rs$usedBV, na.rm = TRUE)))

# ------------------------------------------------------------------ F6 짧은 노출 스택과 포화 한계
pa <- dist |> filter(job == "NGC869__RiLA600_ASI6200MMPro_3bin")       # 이득 350 밤: V 120 s 가 QC 로 빠져 30 s 만 남음
pb <- dist |> filter(job == "NGC869__GSON300_STF-8300M-SN1709_1bin")   # B·V 모두 다중 노출
ex_ratio <- function(x, f) vapply(x, function(z) {
  m <- regmatches(z, regexec(paste0(f, ":([0-9.,]+)"), z))[[1]]
  if (length(m) < 2) return(NA_real_); v <- as.numeric(strsplit(m[2], ",")[[1]]); if (length(v) > 1) max(v) / min(v) else NA_real_ }, 0)
gg <- dist |> filter(multi, as.logical(short_used), is.finite(V_bright_main), is.finite(V_bright_all)) |>
  mutate(ratioV = ex_ratio(exptimes, "V"), gain = V_bright_main - V_bright_all, sys = factor(sys, SYS_LEV)) |> filter(is.finite(ratioV))
cat(sprintf("F6(c) 작업 %d개\n", nrow(gg)))
V6 <- range(unlist(lapply(c(pa$job, pb$job), function(j) v_range(stars(j)))))
V6 <- c(floor(V6[1] * 2) / 2, ceiling(V6[2] * 2) / 2)
save2(function(bw) {
  st <- sty(bw)
  pC <- ggplot(gg, aes(ratioV, gain)) +
    geom_function(fun = function(x) 2.5 * log10(x), colour = st$fn, linetype = st$fnlty, linewidth = 0.35,
                  xlim = c(1, max(gg$ratioV, na.rm = TRUE) * 1.05)) +
    scale_x_continuous(breaks = 1:10, limits = c(1, NA)) +
    labs(x = expression("Longest / shortest " * italic(V) * " exposure"), y = "Bright-end gain (mag)",
         title = "(c) Bright end recovered\nby the short stack") + th(6.5) + theme(legend.position = "bottom")
  pC <- if (bw) { pC + geom_point(aes(shape = sys), fill = "white", colour = "black", size = 1.3, stroke = 0.4,
                                position = position_jitter(width = 0.04, height = 0, seed = 1)) + scale_shape_manual(values = SYS_SHAPE, name = NULL) }
        else { pC + geom_point(aes(colour = sys), size = 1.2, position = position_jitter(width = 0.04, height = 0, seed = 1)) +
          scale_colour_manual(values = setNames(PAL_EXO[c(2, 7, 5, 3)], SYS_LEV), name = NULL) }
  wrap_plots(list(cmd_panel(pa, sprintf("(a) %s, %s [%s]\ngain 350: V 30 s only", pa$cname, pa$sys, VLAB[pa$verdict]), ylim = V6, bw = bw),
                  cmd_panel(pb, sprintf("(b) %s, %s [%s]\nmulti-exposure", pb$cname, pb$sys, VLAB[pb$verdict]), ylim = V6, bw = bw),
                  pC), ncol = 3)
}, "F6_multi_exposure", 180, 70)
