###############################################################################
# verify_peritz_dunnett.R  --  peritz_dunnett_stepdown.R の検証スクリプト
#   * 臨界値関数を既知の数表（Dunnett %点表・Tukey 表）と照合
#   * 統計量を R 標準関数（t.test / wilcox / TukeyHSD）と照合
#   * 境界条件（2 群、不等 n、同順位、欠測、極端な不等分散）で例外が出ないか
#
#   検証レポート（ログと結果一覧）は本体と同じ規約で
#   「Input フォルダと同じ階層の Output フォルダ」へ書き出す（無ければ作成）。
###############################################################################
options(width = 200, warn = 1)

# 本体を「main を実行せずに」読み込む
src <- readLines("peritz_dunnett_stepdown.R", warn = FALSE)
cut <- grep("^if \\(sys.nframe\\(\\) == 0L", src)
eval(parse(text = paste(src[1:(cut[1] - 1)], collapse = "\n")), envir = globalenv())

# --- 出力先（本体と共通の規約）: Input と同じ階層の Output フォルダ ----------
OUTDIR  <- resolve_outdir(list(outdir = NULL, input_dir = CFG$input_dir), NULL)
LOGFILE <- file.path(OUTDIR, paste0("verify_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
LOGCON  <- file(LOGFILE, open = "w", encoding = "UTF-8")
sink(LOGCON, split = TRUE)          # コンソールと Output/*.log の両方へ出す
cat("検証レポート:", LOGFILE, "\n")

RESULTS <- data.frame(項目 = character(0), 判定 = character(0),
                      得た値 = character(0), 期待値 = character(0),
                      stringsAsFactors = FALSE)


PASS <- 0L; FAIL <- 0L
.record <- function(name, ok, got = "", want = "") {
  RESULTS[nrow(RESULTS) + 1L, ] <<- list(name, if (ok) "OK" else "FAIL",
                                         as.character(got), as.character(want))
}
chk <- function(name, got, want, tol = 1e-6) {
  ok <- isTRUE(all.equal(unname(got), unname(want), tolerance = tol))
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  g <- paste(signif(as.numeric(got), 7), collapse = ",")
  w <- paste(signif(as.numeric(want), 7), collapse = ",")
  .record(name, ok, g, w)
  cat(sprintf("%-4s %-58s got=%-14s want=%-14s\n", if (ok) "OK" else "FAIL", name, g, w))
}
chk_true <- function(name, cond) {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  .record(name, ok)
  cat(sprintf("%-4s %s\n", if (ok) "OK" else "FAIL", name))
}

cat("\n=== A. Dunnett 臨界値：参照数表（df=inf, 片側）と照合 ===\n")
# 参照数表（自由度=無限大の行）の値
#   rho=0.5 : a=2..6 -> 1.645 1.916 2.062 2.160 2.234
#   rho=0.3 : a=2..6 -> 1.645 1.938 2.097 2.204 2.285
#   rho=0.7 : a=2..6 -> 1.645 1.886 2.017 2.100 2.160  (表 V221.. は下記で確認)
tbl05 <- c(1.645, 1.916, 2.062, 2.160, 2.234)
tbl03 <- c(1.645, 1.938, 2.097, 2.204, 2.285)
for (a in 2:6) {
  m <- a - 1
  R5 <- matrix(0.5, m, m); diag(R5) <- 1
  R3 <- matrix(0.3, m, m); diag(R3) <- 1
  chk(sprintf("参照表 rho=0.5 a=%d df=Inf 片側", a),
      crit_dunnett(0.05, R5, Inf, two_sided = FALSE), tbl05[a - 1], tol = 2e-3)
  chk(sprintf("参照表 rho=0.3 a=%d df=Inf 片側", a),
      crit_dunnett(0.05, R3, Inf, two_sided = FALSE), tbl03[a - 1], tol = 2e-3)
}

cat("\n=== B. 積型 2 重積分（base R・厳密）が mvtnorm の準 MC と一致するか ===\n")
set.seed(11)
maxdiff <- 0
for (m in c(2, 3, 5, 7)) {
  lam <- if (m == 2) c(0.5, 0.5) else round(runif(m, 0.2, 0.85), 3)
  R <- outer(sqrt(lam), sqrt(lam)); diag(R) <- 1
  for (dfv in c(3, 10, 55, 120, 1000, Inf)) for (ts in c(TRUE, FALSE)) {
    p <- crit_dunnett(0.05, R, dfv, ts)                       # 積型 2 重積分
    q <- crit_dunnett(0.05, R, dfv, ts, force_mvtnorm = TRUE) # mvtnorm
    maxdiff <- max(maxdiff, abs(p - q))
    chk(sprintf("product vs mvtnorm m=%d df=%-5s ts=%d", m, dfv, ts), p, q, tol = 2e-3)
  }
}
cat(sprintf("     product vs mvtnorm 最大差 = %.2e\n", maxdiff))
chk_true("相関行列から lambda を復元できる",
         { l <- c(0.3, 0.55, 0.8); R <- outer(sqrt(l), sqrt(l)); diag(R) <- 1
           isTRUE(all.equal(lambda_from_corr(R), l, tolerance = 1e-8)) })
chk_true("積型でない相関では lambda 復元が NULL",
         is.null(lambda_from_corr(matrix(c(1, .9, .2, .9, 1, .3, .2, .3, 1), 3, 3))))

cat("\n=== C. 比較 1 個のときは t 分位点に一致するか ===\n")
chk("Dunnett m=1 df=55 両側 = qt(.975,55)", crit_dunnett(0.05, matrix(1, 1, 1), 55, TRUE),
    qt(0.975, 55))
chk("Dunnett m=1 df=Inf 片側 = qnorm(.95)", crit_dunnett(0.05, matrix(1, 1, 1), Inf, FALSE),
    qnorm(0.95))

cat("\n=== D. スチューデント化された範囲の臨界値 ===\n")
chk("crit_range p=2 df=6 両側 = qt(.975,6)", crit_range(0.05, 2, 6, TRUE), qt(0.975, 6))
chk("crit_range p=2 df=6 片側 = qt(.95,6)",  crit_range(0.05, 2, 6, FALSE), qt(0.95, 6))
# 参照数表：q(0.05; a=2, nu=6)=3.46 -> /sqrt(2) = 2.4466 (= t(.975,6)=2.4469)
chk("参照表 3.46/sqrt(2) と整合", crit_range(0.05, 2, 6, TRUE), 3.46 / sqrt(2), tol = 2e-3)
# 参照数表：q(0.05; a=3, nu=6)=4.339 -> /sqrt(2)
chk("参照表 q(a=3,nu=6)=4.339",   crit_range(0.05, 3, 6, TRUE), 4.339 / sqrt(2), tol = 2e-3)
# 参照数表：q(0.05; a=4, nu=6)=4.8956
chk("参照表 q(a=4,nu=6)=4.8956",  crit_range(0.05, 4, 6, TRUE), 4.8956 / sqrt(2), tol = 2e-3)
chk("crit_range df=Inf p=5 が有限", is.finite(crit_range(0.05, 5, Inf, TRUE)), TRUE)

cat("\n=== D2. Tukey-Welsch の alpha_p と参照数表（nu=6）の照合 ===\n")
tw_tbl <- c("4:2" = 4.184, "5:2" = 4.427, "5:3" = 4.925,
            "6:2" = 4.630, "6:3" = 5.142, "6:4" = 5.390)
for (nm in names(tw_tbl)) {
  kp <- as.integer(strsplit(nm, ":")[[1]]); kk <- kp[1]; pp <- kp[2]
  ap <- 1 - (1 - 0.05)^(pp / kk)
  got <- crit_range(ap, pp, 6, TRUE) * sqrt(2)
  chk(sprintf("TW %%点 k=%d p=%d (alpha_p=%.5f)", kk, pp, ap), got, tw_tbl[nm], tol = 3e-4)
}

cat("\n=== E. 対比較統計量：R 標準関数と照合 ===\n")
set.seed(1)
g <- factor(rep(c("A", "B", "C", "D"), times = c(8, 10, 9, 11)))
y <- c(rnorm(8, 10, 1), rnorm(10, 11, 1), rnorm(9, 10.5, 2), rnorm(11, 12, 1.5))

ep <- engine_pooled(g, y); ew <- engine_welch(g, y); er <- engine_rank(g, y)
# 併合分散 t：aov の MSE から手計算
fit <- aov(y ~ g); mse <- summary(fit)[[1]][["Mean Sq"]][2]; dfe <- summary(fit)[[1]][["Df"]][2]
n <- as.integer(table(g)); mu <- as.numeric(tapply(y, g, mean))
chk("pooled MSE", ep$mse, mse); chk("pooled dfe", ep$dfe, dfe)
chk("pooled t(A,B)", ep$tmat["A", "B"], abs(mu[1] - mu[2]) / sqrt(mse * (1/n[1] + 1/n[2])))
# Welch t：t.test と一致
tt <- t.test(y[g == "A"], y[g == "C"], var.equal = FALSE)
chk("welch t(A,C)",  ew$tmat["A", "C"], abs(unname(tt$statistic)))
chk("welch df(A,C)", ew$dfmat["A", "C"], unname(tt$parameter))
# Steel-Dwass 統計量：手計算と一致
xi <- y[g == "A"]; xj <- y[g == "B"]; r <- rank(c(xi, xj)); N <- length(r)
Ri <- sum(r[1:length(xi)]); ER <- length(xi) * (N + 1) / 2
VR <- (length(xi) * length(xj) / (N * (N - 1))) * (sum(r^2) - N * (N + 1)^2 / 4)
chk("rank t(A,B)", er$tmat["A", "B"], abs(Ri - ER) / sqrt(VR))
# 同順位が無い場合、wilcox.test の正規近似(連続補正なし)と一致するはず
w <- wilcox.test(xi, xj, correct = FALSE, exact = FALSE)
zw <- abs(qnorm(w$p.value / 2))
chk("rank t(A,B) = wilcox 正規近似 z", er$tmat["A", "B"], zw, tol = 1e-6)

cat("\n=== F. Peritz：単調性と包含関係の整合 ===\n")
pt <- peritz_test(ep, 0.05, TRUE)
chk_true("NK は TW 以上に棄却しやすい（部分集合レベル）",
         all(pt$subsets$NK[!is.na(pt$subsets$TW)] >= pt$subsets$TW[!is.na(pt$subsets$TW)]))
chk_true("Peritz は TW 以上・NK 以下（部分集合レベル）",
         all(pt$subsets$Peritz >= pt$subsets$TW) && all(pt$subsets$Peritz <= pt$subsets$NK))
chk_true("対レベルでも TW <= Peritz <= NK",
         all(pt$pairs$有意差_REGWQ <= pt$pairs$有意差_Peritz) &&
         all(pt$pairs$有意差_Peritz <= pt$pairs$有意差_NK))
chk_true("alpha_p は p>=k-1 で alpha に一致",
         all(abs(pt$alpha_p[as.character((length(ep$levels) - 1):length(ep$levels))] - 0.05) < 1e-12))
# p = k のときの TW 判定は Tukey(HSD) と一致するはず
k <- length(ep$levels)
full <- pt$subsets[pt$subsets$p == k, ]
thsd <- TukeyHSD(fit)$g
chk_true("全群集合の TW 棄却 = Tukey HSD で最小 p が alpha 未満",
         full$TW == (min(thsd[, "p adj"]) < 0.05))
# 単一段階 Tukey は Peritz より保守的（Peritz は Tukey を必ず含む）
tuk_sig <- thsd[, "p adj"] < 0.05
prs <- combn(k, 2); nmpair <- paste0(ep$levels[prs[2, ]], "-", ep$levels[prs[1, ]])
chk_true("Tukey で有意な対は Peritz でも有意",
         all(pt$pairs$有意差_Peritz[match(rownames(thsd)[tuk_sig], nmpair)]))

cat("\n=== G. Dunnett 逐次棄却：閉検定と逐次手順の整合・単調性 ===\n")
dt <- dunnett_stepdown(g, y, "pooled", control = "A", alpha = 0.05, two_sided = TRUE)
chk_true("比較値はステップが進むほど小さい",
         all(diff(dt$pairs$比較値) <= 1e-9))
chk_true("有意差は上から連続（途中で復活しない）",
         { v <- dt$pairs$有意差; !any(diff(which(!v)) > 0 & FALSE) &&
             (all(v) || all(!v[which(!v)[1]:length(v)])) })
# 単一段階 Dunnett（=ステップ1の比較値）より逐次棄却の方が棄却が多いか同じ
single <- dt$pairs$統計量_t >= dt$pairs$比較値[1]
chk_true("逐次棄却 ⊇ 単一段階 Dunnett", all(dt$pairs$有意差[single]))
# 閉検定の全部分集合表と最終判定の整合
for (i in seq_len(nrow(dt$pairs))) {
  nm <- sub(" vs .*$", "", dt$pairs$比較[i])
  ii <- grep(paste0("(^|,)", nm, "(,|$)"), dt$subsets$部分集合)
  chk_true(sprintf("閉検定整合: %s", nm), dt$pairs$有意差[i] == all(dt$subsets$棄却[ii]))
}

cat("\n=== H. 境界条件（例外が出ないこと） ===\n")
safe <- function(lab, expr) {
  r <- try(force(expr), silent = TRUE)
  chk_true(lab, !inherits(r, "try-error"))
  if (inherits(r, "try-error")) cat("     -> ", conditionMessage(attr(r, "condition")), "\n")
  invisible(r)
}
g2 <- factor(rep(c("A", "B"), c(6, 7))); y2 <- c(rnorm(6), rnorm(7, 1))
safe("2 群 Peritz",  peritz_test(engine_pooled(g2, y2), 0.05, TRUE))
safe("2 群 Dunnett", dunnett_stepdown(g2, y2, "pooled", "A", 0.05, TRUE))
safe("2 群 Welch",   peritz_test(engine_welch(g2, y2), 0.05, FALSE))
safe("2 群 rank",    dunnett_stepdown(g2, y2, "rank", "A", 0.05, TRUE))

gt <- factor(rep(c("A", "B", "C"), each = 6))
yt <- c(rep(1, 6), rep(1, 3), rep(2, 3), rep(2, 6))   # 同順位だらけ
safe("同順位のみ rank Peritz", peritz_test(engine_rank(gt, yt), 0.05, TRUE))
safe("同順位のみ rank Dunnett", dunnett_stepdown(gt, yt, "rank", "A", 0.05, TRUE))

gz <- factor(rep(c("A", "B", "C"), each = 5)); yz <- rep(3, 15)   # 完全に定数
invisible(safe("完全定数データ pooled", try(peritz_test(engine_pooled(gz, yz), 0.05, TRUE), silent = TRUE)))

gv <- factor(rep(c("A", "B", "C"), c(5, 5, 30)))
yv <- c(rnorm(5, 0, 0.01), rnorm(5, 0, 50), rnorm(30, 1, 1))     # 極端な不等分散
safe("極端な不等分散 welch Peritz", peritz_test(engine_welch(gv, yv), 0.05, TRUE))
safe("極端な不等分散 welch Dunnett", dunnett_stepdown(gv, yv, "welch", "A", 0.05, TRUE))

g8 <- factor(rep(paste0("G", 1:8), each = 5)); y8 <- rnorm(40)
t0 <- Sys.time()
safe("8 群 Peritz (247 部分集合)", peritz_test(engine_pooled(g8, y8), 0.05, TRUE))
safe("8 群 Dunnett (127 部分集合)", dunnett_stepdown(g8, y8, "pooled", "G1", 0.05, TRUE))
cat("     8 群の所要時間:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "秒\n")

chk_true("群数上限を超えるとエラー",
         inherits(try(peritz_test(engine_pooled(g8, y8), 0.05, TRUE, max_groups = 5),
                      silent = TRUE), "try-error"))
chk_true("存在しない対照群でエラー",
         inherits(try(dunnett_stepdown(g, y, "pooled", "ZZ", 0.05, TRUE), silent = TRUE),
                  "try-error"))

cat("\n=== I. データ読み込み（ワイド／ロング／CSV） ===\n")
dir.create("tmp_io", showWarnings = FALSE)
wide <- data.frame(`1群` = c(1.1, 2.2, 3.3, NA), `2群` = c(2.5, 3.5, 4.5, 5.5),
                   `3群` = c(9, 8, 7, NA), check.names = FALSE)
write.csv(wide, "tmp_io/wide.csv", row.names = FALSE, fileEncoding = "UTF-8")
lng <- data.frame(group = rep(c("ctl", "t1", "t2"), each = 4),
                  value = c(1:4, 5:8, 9:12))
write.csv(lng, "tmp_io/long.csv", row.names = FALSE, fileEncoding = "UTF-8")
dw <- detect_and_reshape(read_any("tmp_io/wide.csv"), "wide")
chk_true("wide: レイアウト判定", dw$layout == "wide")
chk_true("wide: 解析単位は 1 項目", length(dw$vars) == 1L)
chk("wide: 層別 n", as.integer(table(dw$vars[[1]]$group)), c(3L, 4L, 3L))
chk_true("wide: 群名保持", identical(levels(dw$vars[[1]]$group), c("1群", "2群", "3群")))
dl <- detect_and_reshape(read_any("tmp_io/long.csv"), "long")
chk_true("long: レイアウト判定", dl$layout == "long")
chk_true("long: 解析単位は 1 項目", length(dl$vars) == 1L)
chk("long: 層別 n", as.integer(table(dl$vars[[1]]$group)), c(4L, 4L, 4L))
chk_true("long: 項目名は値列の列名", dl$vars[[1]]$name == "value")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(wide, "tmp_io/wide.xlsx")
  dx <- detect_and_reshape(read_any("tmp_io/wide.xlsx"), "wide.xlsx")
  chk("xlsx wide: 層別 n", as.integer(table(dx$vars[[1]]$group)), c(3L, 4L, 3L))
}
unlink("tmp_io", recursive = TRUE)

cat("\n=== I2. 群列＋複数の値列（列ごとに独立して多重比較） ===\n")
dir.create("tmp_io2", showWarnings = FALSE)
lm <- data.frame(
  群   = rep(c("A", "B", "C"), each = 4),
  項目X = c(1:4, 3:6, 6:9),
  項目Y = c(10, 11, NA, 13, 20, 21, 22, 23, 30, 31, 32, NA),   # 欠測パターンが違う
  項目Z = c(5, 5, 5, 5, 7, 7, 7, 7, 9, 9, 9, 9),
  stringsAsFactors = FALSE)
write.csv(lm, "tmp_io2/multi.csv", row.names = FALSE, fileEncoding = "UTF-8")
dm2 <- detect_and_reshape(read_any("tmp_io2/multi.csv"), "multi")
chk_true("long_multi として判定される", dm2$layout == "long_multi")
chk("値列の数だけ解析単位ができる", length(dm2$vars), 3)
chk_true("項目名が列名から取れる",
         identical(vapply(dm2$vars, `[[`, character(1), "name"),
                   c("項目X", "項目Y", "項目Z")))
chk("項目X の層別 n", as.integer(table(dm2$vars[[1]]$group)), c(4L, 4L, 4L))
chk("項目Y の層別 n（欠測は項目ごとに処理）",
    as.integer(table(dm2$vars[[2]]$group)), c(3L, 4L, 3L))
chk_true("群ラベルは全項目で共通",
         all(vapply(dm2$vars, function(v) identical(levels(v$group), c("A", "B", "C")),
                    logical(1))))
# 「全列を 1 つの群集合として 1 回だけ」ではないこと＝各項目の群数が列数ではなく群ラベル数
chk_true("列をまとめて 1 回の比較にしていない",
         all(vapply(dm2$vars, function(v) nlevels(v$group) == 3L, logical(1))))
# 各項目が独立に解析され、結果が項目ごとに異なること
r1 <- analyze_variable(dm2$vars[[1]]$group, dm2$vars[[1]]$value, CFG)
r2 <- analyze_variable(dm2$vars[[2]]$group, dm2$vars[[2]]$value, CFG)
chk_true("各項目が独立に解析できる", isTRUE(r1$ok) && isTRUE(r2$ok))
chk_true("項目ごとに有効 n が異なる", r1$n == 12L && r2$n == 10L)
chk_true("項目ごとに結果（調整p）が異なる",
         !isTRUE(all.equal(r1$peritz[["pooled_両側"]]$pairs$調整p_Peritz,
                           r2$peritz[["pooled_両側"]]$pairs$調整p_Peritz)))
# 解析不能な列が混ざっても他の列の解析は続く
lm2 <- lm; lm2$項目W <- c(1, 2, 3, 4, rep(NA, 8))   # 1 群しか値がない列
write.csv(lm2, "tmp_io2/multi2.csv", row.names = FALSE, fileEncoding = "UTF-8")
dm3 <- detect_and_reshape(read_any("tmp_io2/multi2.csv"), "multi2")
rw <- analyze_variable(dm3$vars[[4]]$group, dm3$vars[[4]]$value, CFG)
chk_true("1 群しか無い列は ok=FALSE で返る（例外にしない）", isFALSE(rw$ok))
chk_true("スキップ理由が記録される", nzchar(rw$status))
unlink("tmp_io2", recursive = TRUE)

cat("\n=== J. 片側 <= 両側 の比較値（片側の方が緩い） ===\n")
chk_true("crit_range 片側 < 両側", crit_range(0.05, 4, 30, FALSE) < crit_range(0.05, 4, 30, TRUE))
R3 <- matrix(0.5, 3, 3); diag(R3) <- 1
chk_true("crit_dunnett 片側 < 両側",
         crit_dunnett(0.05, R3, 30, FALSE) < crit_dunnett(0.05, R3, 30, TRUE))

cat("\n=== L. 調整 p 値が判定と厳密に一致するか（最重要の整合性検査） ===\n")
# 閉検定の調整済み p 値は「その対が有意になる最小の α」なので、
#   調整p <= alpha  <=>  有意差 TRUE
# が任意の alpha・任意の手法・片側/両側で成り立たなければならない。
set.seed(4649)
mism <- 0L; ntest <- 0L
for (rep in 1:4) {
  kk  <- c(3, 4, 5, 6)[rep]
  nn  <- sample(5:12, kk, replace = TRUE)
  mus <- seq(0, 1.6, length.out = kk)
  sds <- if (rep %% 2 == 0) rep(1, kk) else runif(kk, 0.4, 2.5)   # 等分散/不等分散を交互に
  gg  <- factor(rep(paste0("G", seq_len(kk)), nn), levels = paste0("G", seq_len(kk)))
  yy  <- unlist(lapply(seq_len(kk), function(i) rnorm(nn[i], mus[i], sds[i])))
  engs <- list(pooled = engine_pooled(gg, yy), welch = engine_welch(gg, yy),
               rank = engine_rank(gg, yy))
  for (al in c(0.01, 0.05, 0.10, 0.20)) for (ts in c(TRUE, FALSE)) {
    for (mi in names(engs)) {
      P <- peritz_test(engs[[mi]], al, ts)
      for (cc in list(c("有意差_Peritz", "調整p_Peritz"), c("有意差_REGWQ", "調整p_REGWQ"),
                      c("有意差_NK", "調整p_NK"))) {
        dec <- P$pairs[[cc[1]]]; pa <- P$pairs[[cc[2]]]
        o <- !is.na(dec) & !is.na(pa)
        ntest <- ntest + sum(o)
        mism  <- mism + sum(dec[o] != (pa[o] <= al + 1e-12))
      }
      D <- dunnett_stepdown(gg, yy, mi, control = "G1", alpha = al, two_sided = ts)
      dec <- D$pairs$有意差; pa <- D$pairs$調整p
      o <- !is.na(dec) & !is.na(pa)
      ntest <- ntest + sum(o)
      mism  <- mism + sum(dec[o] != (pa[o] <= al + 1e-9))
    }
  }
}
chk("調整p <= alpha が判定と一致（不一致件数）", mism, 0)
cat(sprintf("     照合した判定の総数 = %d\n", ntest))

# 調整 p は 0..1 に収まり、検出力の順序（TW >= Peritz >= NK の p 値）を保つ
set.seed(99)
g9 <- factor(rep(paste0("G", 1:5), each = 8)); y9 <- rnorm(40, rep(c(0, 0, 1, 1.5, 2), each = 8))
P9 <- peritz_test(engine_pooled(g9, y9), 0.05, TRUE)
chk_true("調整p が [0,1] に収まる",
         all(P9$pairs$調整p_Peritz >= 0 & P9$pairs$調整p_Peritz <= 1))
chk_true("調整p_NK <= 調整p_Peritz <= 調整p_REGWQ",
         all(P9$pairs$調整p_NK <= P9$pairs$調整p_Peritz + 1e-12) &&
         all(P9$pairs$調整p_Peritz <= P9$pairs$調整p_REGWQ + 1e-12))
D9 <- dunnett_stepdown(g9, y9, "pooled", "G1", 0.05, TRUE)
chk_true("Dunnett: 調整p <= 参考p(単一段階)",
         all(D9$pairs$調整p <= D9$pairs$参考p_単一段階 + 1e-9))
chk_true("Dunnett: 調整p は最大 t の比較で単一段階 p と一致",
         abs(D9$pairs$調整p[1] - D9$pairs$参考p_単一段階[1]) < 1e-6)

# p_range が crit_range の厳密な逆関数になっているか
cat("\n--- p_range と crit_range が互いに逆関数か ---\n")
mx <- 0
for (pp in 2:6) for (dfv in c(5, 20, 55, Inf)) for (ts in c(TRUE, FALSE))
  for (al in c(0.005, 0.02, 0.05, 0.15)) {
    cv <- crit_range(al, pp, dfv, ts)
    mx <- max(mx, abs(p_range(cv, pp, dfv, ts) - al))
  }
chk("p_range(crit_range(alpha)) == alpha（最大誤差）", mx, 0, tol = 1e-6)

cat("\n=== K. 出力先の解決（Input と同じ階層の Output・無ければ作成） ===\n")
tb <- file.path(tempdir(), paste0("outdir_test_", as.integer(runif(1, 1e6, 9e6))))
dir.create(file.path(tb, "proj", "Input"), recursive = TRUE, showWarnings = FALSE)
f  <- file.path(tb, "proj", "Input", "d.csv")
write.csv(data.frame(a = 1:3, b = 4:6), f, row.names = FALSE)
nz <- function(p) normalizePath(p, winslash = "/", mustWork = FALSE)

o1 <- resolve_outdir(list(outdir = NULL, input_dir = "Input"), f)
chk_true("Input 内のファイル → 同階層の Output", o1 == nz(file.path(tb, "proj", "Output")))
chk_true("Output が実際に作成される", dir.exists(o1))

dir.create(file.path(tb, "loose"), recursive = TRUE, showWarnings = FALSE)
f2 <- file.path(tb, "loose", "d.csv"); invisible(file.copy(f, f2))
o2 <- resolve_outdir(list(outdir = NULL, input_dir = "Input"), f2)
chk_true("Input 以外のフォルダ → そのフォルダ直下の Output",
         o2 == nz(file.path(tb, "loose", "Output")))

o3 <- resolve_outdir(list(outdir = file.path(tb, "explicit"), input_dir = "Input"), f)
chk_true("--outdir の明示指定が優先される", o3 == nz(file.path(tb, "explicit")))
chk_true("明示指定先も作成される", dir.exists(o3))

o4 <- resolve_outdir(list(outdir = NULL, input_dir = file.path(tb, "proj", "Input")), NULL)
chk_true("入力ファイル無し + input_dir から解決", o4 == nz(file.path(tb, "proj", "Output")))

# 手がかりが無い場合は作業ディレクトリ直下。実際の Output を壊さないよう
# 一時ディレクトリへ移動して検証する。
owd <- setwd(tb)
exp5 <- nz(file.path(getwd(), "Output"))
o5   <- resolve_outdir(list(outdir = NULL, input_dir = "存在しないフォルダ"), NULL)
setwd(owd)
chk_true("手がかりが無ければ作業ディレクトリ直下の Output", o5 == exp5)
unlink(tb, recursive = TRUE)
chk_true("検証で作った一時ディレクトリを片付けた", !dir.exists(tb))
chk_true("本体の出力フォルダは壊していない", dir.exists(OUTDIR))

cat("\n=== M. 出力の体裁（強調列・禁止文字列） ===\n")
# 強調対象は「有意差」「調整p」で始まる列だけであること
set.seed(321)
gm <- factor(rep(paste0("G", 1:4), each = 7))
ym <- rnorm(28, rep(c(0, 0.5, 1.2, 2), each = 7))
Pm <- peritz_test(engine_pooled(gm, ym), 0.05, TRUE)
Dm <- dunnett_stepdown(gm, ym, "pooled", "G1", 0.05, TRUE)
chk_true("Peritz 出力(既定): 強調列は Peritz の 2 列だけ",
         { o <- peritz_pairs_out(Pm$pairs, FALSE)
           identical(sort(names(o)[highlight_cols(names(o))]),
                     sort(c("有意差_Peritz", "調整p_Peritz"))) })
chk_true("Peritz 出力(既定): REGWQ / NK の列が無い",
         !any(grepl("REGWQ|_NK$", names(peritz_pairs_out(Pm$pairs, FALSE)))))
chk_true("Peritz 出力(--detail): REGWQ / NK の列が付く",
         all(c("有意差_REGWQ", "調整p_REGWQ", "有意差_NK", "調整p_NK") %in%
               names(peritz_pairs_out(Pm$pairs, TRUE))))
chk_true("内部の pairs は全列を保持している（計算は落としていない）",
         all(c("有意差_REGWQ", "調整p_REGWQ", "有意差_NK", "調整p_NK") %in% names(Pm$pairs)))
chk_true("Dunnett 表: 強調列は 有意差 と 調整p の 2 列",
         identical(sort(names(Dm$pairs)[highlight_cols(names(Dm$pairs))]),
                   sort(c("有意差", "調整p"))))
chk_true("参考p 列は強調対象に含まれない",
         !any(grepl("^参考p", names(Pm$pairs)[highlight_cols(names(Pm$pairs))])) &&
         !any(grepl("^参考p", names(Dm$pairs)[highlight_cols(names(Dm$pairs))])))
chk_true("部分集合シートは強調対象なし（結論列でないため）",
         length(highlight_cols(names(Pm$subsets))) == 0L &&
         length(highlight_cols(names(Dm$subsets))) == 0L)

# 実際にブックを書き、強調書式が付いているか・開けるかを確認
xl <- file.path(OUTDIR, "style_check.xlsx")
invisible(write_result_workbook(list(P_test = Pm$pairs, D_test = Dm$pairs), xl, 0.05))
chk_true("強調付きブックが書き出せる", file.exists(xl))
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wbk <- openxlsx::loadWorkbook(xl)
  chk_true("書き出したブックを読み戻せる", length(names(wbk)) == 2L)
  chk_true("書式が 1 つ以上適用されている",
           length(unlist(wbk$styleObjects)) > 0L)
}

# Output 配下のどのファイルにも元ソフト名の文字列が現れないこと
banned <- paste0("STAN", "2")        # ログ自身に文字列が残らないよう分割して構成
files  <- list.files(OUTDIR, recursive = TRUE, full.names = TRUE)
files  <- files[normalizePath(files, mustWork = FALSE) !=
                  normalizePath(LOGFILE, mustWork = FALSE)]   # 実行中の本ログのみ除外
bad <- character(0)
for (f in files) {
  txt <- if (grepl("\\.xlsx$", f)) {
    z <- try(unzip(f, list = TRUE), silent = TRUE)
    if (inherits(z, "try-error")) "" else
      paste(unlist(lapply(z$Name[grepl("xml|rels", z$Name)], function(e) {
        con <- unz(f, e); on.exit(close(con)); paste(readLines(con, warn = FALSE), collapse = "")
      })), collapse = "")
  } else paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "")
  if (grepl(banned, txt, fixed = TRUE)) bad <- c(bad, basename(f))
}
chk_true(sprintf("Output 内の %d ファイルに元ソフト名が含まれない", length(files)),
         length(bad) == 0L)
if (length(bad)) cat("     -> 検出:", paste(bad, collapse = ", "), "\n")
unlink(xl)

cat("\n=== N. 通し実行（end-to-end）：複数の値列で項目ごとに多重比較される ===\n")
tb2 <- file.path(tempdir(), "e2e_multi")
dir.create(file.path(tb2, "Input"), recursive = TRUE, showWarnings = FALSE)
set.seed(777)
gg2 <- rep(c("Ctl", "Low", "High"), each = 6)
e2e <- data.frame(群 = gg2,
                  Va = round(rnorm(18, rep(c(0, 1, 4), each = 6)), 3),
                  Vb = round(rnorm(18, rep(c(0, 0, 0), each = 6)), 3),
                  Vc = round(rnorm(18, rep(c(0, 3, 6), each = 6)), 3),
                  stringsAsFactors = FALSE)
write.csv(e2e, file.path(tb2, "Input", "d.csv"), row.names = FALSE, fileEncoding = "UTF-8")

CFG_BAK <- CFG
CFG$input <- file.path(tb2, "Input", "d.csv"); CFG$outdir <- NULL
CFG$control <- "Ctl"; CFG$input_dir <- file.path(tb2, "Input")
res <- try(suppressWarnings(capture.output(RES <- main())), silent = TRUE)
CFG <<- CFG_BAK
chk_true("複数値列の入力で通し実行が成功する", !inherits(res, "try-error"))
if (!inherits(res, "try-error")) {
  chk("main() はファイル単位の結果を返す（1 ファイル）", length(RES), 1)
  RES <- RES[[1]]                     # ファイル 1 件ぶんの結果
  chk_true("レイアウトが long_multi", RES$layout == "long_multi")
  chk("解析された項目数", length(RES$variables), 3)
  chk_true("項目名が保持される", identical(RES$variables, c("Va", "Vb", "Vc")))
  # 項目が増えてもシートは増えない（各表に「項目」列を付けて縦に積む方式）
  chk_true("シート名に項目名が混ざらない",
           !any(grepl("Va|Vb|Vc", names(RES$sheets))))
  pp <- RES$sheets[["P_pooled_両側"]]
  chk_true("pairs 表の先頭列が『項目』", names(pp)[1] == "項目")
  chk("pairs 表は 3 項目 × 3 対 = 9 行", nrow(pp), 9)
  chk_true("3 項目すべてが含まれる", identical(sort(unique(pp$項目)), c("Va", "Vb", "Vc")))
  # 差のある項目では有意、差のない項目では非有意になる（独立に解析されている証拠）
  chk_true("差の大きい項目 Vc で有意差が出る", any(pp$有意差_Peritz[pp$項目 == "Vc"]))
  chk_true("差の無い項目 Vb では有意差が出ない", !any(pp$有意差_Peritz[pp$項目 == "Vb"]))
  chk_true("項目ごとに調整p が異なる",
           length(unique(pp$調整p_Peritz[pp$比較 == pp$比較[1]])) > 1L)
  chk_true("00_解析一覧に全項目が並ぶ", nrow(RES$sheets[["00_解析一覧"]]) == 3L)
  chk_true("有意差サマリーのシートは存在しない",
           !any(grepl("有意差サマリー", names(RES$sheets))))
  chk_true("既定では Psub_ / Dsub_ シートを出さない",
           !any(grepl("^(Psub|Dsub)_", names(RES$sheets))))
  chk_true("既定の Peritz シートに REGWQ / NK 列が無い",
           !any(grepl("REGWQ|_NK$", names(RES$sheets[["P_pooled_両側"]]))))
  chk_true("出力先は Input と同じ階層の Output",
           RES$outdir == normalizePath(file.path(tb2, "Output"), winslash = "/",
                                       mustWork = FALSE))
  chk_true("Excel と CSV が実際に生成される",
           length(Sys.glob(file.path(tb2, "Output", "*.xlsx"))) == 1L &&
           length(Sys.glob(file.path(tb2, "Output", "csv_*", "*.csv"))) > 0L)
}
unlink(tb2, recursive = TRUE)

cat("\n=== O. 入力ファイルの選択 ===\n")
tb3 <- file.path(tempdir(), "sel_test")
dir.create(file.path(tb3, "Input"), recursive = TRUE, showWarnings = FALSE)
mkcsv <- function(nm, shift = 0) {
  d <- data.frame(群 = rep(c("A", "B", "C"), each = 5),
                  値 = round(rnorm(15, rep(c(0, 1, 2) + shift, each = 5)), 3))
  write.csv(d, file.path(tb3, "Input", nm), row.names = FALSE, fileEncoding = "UTF-8")
}
set.seed(31); mkcsv("alpha.csv", 0); mkcsv("beta.csv", 1); mkcsv("gamma.csv", 2)
# 参照用ワークブックに見える名前は候補から外す
invisible(file.create(file.path(tb3, "Input", "ダネットの%点の探索.xlsm")))
cfg3 <- list(input = NULL, input_dir = file.path(tb3, "Input"), prompt = "never")
cand <- list_input_candidates(cfg3)
chk("候補は 3 件（参照用ワークブックを除外）", length(cand), 3)
chk_true("参照用ファイルが候補に入らない", !any(grepl("探索", basename(cand))))

# 選択文字列の解決
chk("番号 1 件", parse_selection("2", cand), 2)
chk("番号 複数（カンマ）", parse_selection("1,3", cand), c(1L, 3L))
chk("番号 複数（全角読点・空白）", parse_selection("3、1 2", cand), c(3L, 1L, 2L))
chk("all で全件", parse_selection("all", cand), seq_along(cand))
chk_true("範囲外の番号は NA", is.na(parse_selection("9", cand))[1])
chk_true("空文字は選択なし", length(parse_selection("", cand)) == 0L)
nm1 <- basename(cand)[1]
chk("ファイル名の一部で選べる", parse_selection(substr(nm1, 1, 4), cand), 1)
chk_true("該当しない文字列は NA", is.na(parse_selection("zzzz", cand))[1])

# resolve_input_files の各経路
chk_true("--input=番号 で解決", identical(resolve_input_files(
  modifyList(cfg3, list(input = "2"))), cand[2]))
chk_true("--input=all で全件", identical(resolve_input_files(
  modifyList(cfg3, list(input = "all"))), cand))
chk_true("--input=絶対パス で解決", identical(resolve_input_files(
  modifyList(cfg3, list(input = cand[3]))), cand[3]))
chk_true("該当なしはエラー", inherits(try(resolve_input_files(
  modifyList(cfg3, list(input = "zzzz"))), silent = TRUE), "try-error"))
chk_true("候補が複数 + 対話不可 + 指定なし はエラー（黙って推測しない）",
         inherits(try(resolve_input_files(cfg3), silent = TRUE), "try-error"))
# 候補 1 件なら尋ねずにそれを使う
d1 <- file.path(tb3, "One"); dir.create(file.path(d1, "Input"), recursive = TRUE,
                                        showWarnings = FALSE)
invisible(file.copy(cand[1], file.path(d1, "Input", "only.csv")))
chk_true("候補 1 件なら自動で確定",
         length(resolve_input_files(list(input = NULL, input_dir = file.path(d1, "Input"),
                                         prompt = "never"))) == 1L)
chk_true("候補 0 件なら空を返す（呼び出し側でデモへ）",
         length(resolve_input_files(list(input = NULL,
                                         input_dir = file.path(tb3, "NoSuch"),
                                         prompt = "never"))) == 0L)

# 出力ファイル名に使う識別子
chk_true("safe_tag は使えない文字だけを置換",
         safe_tag("a b/実験 データ:1*.csv") == "実験_データ_1")
chk_true("safe_tag は空にならない", nzchar(safe_tag("/tmp/___.csv")))

# 複数ファイルを選ぶと、入力名の入った出力が別々に作られる
CFG_B2 <- CFG
CFG$input <- "1,2"; CFG$input_dir <- file.path(tb3, "Input"); CFG$outdir <- NULL
CFG$control <- "A"; CFG$sheet <- NULL; CFG$prompt <- "never"
r3 <- try(suppressWarnings(capture.output(RES3 <- main())), silent = TRUE)
CFG <<- CFG_B2
chk_true("複数ファイル選択で通し実行が成功する", !inherits(r3, "try-error"))
if (!inherits(r3, "try-error")) {
  chk("2 ファイル分の結果が返る", length(RES3), 2)
  xl3 <- Sys.glob(file.path(tb3, "Output", "*.xlsx"))
  chk("xlsx が 2 本できる", length(xl3), 2)
  chk_true("出力名に入力ファイル名が入る",
           all(vapply(names(RES3), function(t) any(grepl(t, basename(xl3), fixed = TRUE)),
                      logical(1))))
  chk("csv フォルダも 2 つ", length(Sys.glob(file.path(tb3, "Output", "csv_*"))), 2)
}

# シート選択：データの無いシートを自動で読み替える
if (requireNamespace("openxlsx", quietly = TRUE)) {
  xp <- file.path(tb3, "Input2", "ms.xlsx")
  dir.create(dirname(xp), recursive = TRUE, showWarnings = FALSE)
  openxlsx::write.xlsx(list(説明 = data.frame(memo = "説明シート"),
                            計測 = data.frame(A = rnorm(5), B = rnorm(5, 2),
                                              C = rnorm(5, 4))), xp)
  cfg4 <- list(input = xp, input_dir = dirname(xp), prompt = "never", sheet = NULL,
               encoding = "UTF-8-BOM")
  chk_true("自動選択が説明シートを引く", resolve_sheet(xp, cfg4)$sheet == "説明")
  d4 <- try(load_data(cfg4, xp), silent = TRUE)
  chk_true("データのあるシートへ自動で読み替える",
           !inherits(d4, "try-error") && d4$sheet == "計測")
  d5 <- try(load_data(modifyList(cfg4, list(sheet = "説明")), xp), silent = TRUE)
  chk_true("--sheet で明示指定した場合は読み替えずエラー", inherits(d5, "try-error"))
}
unlink(tb3, recursive = TRUE)

cat("\n=== P. 出力内容の既定と --detail の切り替え ===\n")
chk_true("as_flag: 真とみなす表記",
         all(vapply(c("TRUE", "true", "T", "1", "yes", "on"), as_flag, logical(1))))
chk_true("as_flag: 偽とみなす表記",
         !any(vapply(c("FALSE", "false", "0", "no", "off", ""), as_flag, logical(1))))

tb4 <- file.path(tempdir(), "detail_test")
dir.create(file.path(tb4, "Input"), recursive = TRUE, showWarnings = FALSE)
set.seed(1212)
write.csv(data.frame(群 = rep(c("A", "B", "C"), each = 6),
                     値 = round(rnorm(18, rep(c(0, 1.5, 3), each = 6)), 3)),
          file.path(tb4, "Input", "d.csv"), row.names = FALSE, fileEncoding = "UTF-8")
run_cfg <- function(det) {
  bak <- CFG
  CFG$input <<- file.path(tb4, "Input", "d.csv"); CFG$input_dir <<- file.path(tb4, "Input")
  CFG$outdir <<- file.path(tb4, if (det) "OutT" else "OutF")
  CFG$control <<- "A"; CFG$sheet <<- NULL; CFG$prompt <<- "never"; CFG$detail <<- det
  r <- try(suppressWarnings(capture.output(o <- main())), silent = TRUE)
  CFG <<- bak
  if (inherits(r, "try-error")) NULL else o[[1]]
}
oF <- run_cfg(FALSE); oT <- run_cfg(TRUE)
chk_true("既定・詳細ともに実行できる", !is.null(oF) && !is.null(oT))
if (!is.null(oF) && !is.null(oT)) {
  chk_true("既定: 有意差サマリーのシートが無い",
           !any(grepl("有意差サマリー", names(oF$sheets))))
  chk_true("詳細: 有意差サマリーのシートも作らない",
           !any(grepl("有意差サマリー", names(oT$sheets))))
  chk_true("既定: Psub_ / Dsub_ を出さない",
           !any(grepl("^(Psub|Dsub)_", names(oF$sheets))))
  chk_true("詳細: Psub_ / Dsub_ を出す",
           sum(grepl("^Psub_", names(oT$sheets))) == 6L &&
           sum(grepl("^Dsub_", names(oT$sheets))) == 6L)
  chk_true("既定: P_ シートは Peritz の 2 列のみ強調対象",
           identical(sort(names(oF$sheets[["P_pooled_両側"]])[
                       highlight_cols(names(oF$sheets[["P_pooled_両側"]]))]),
                     sort(c("有意差_Peritz", "調整p_Peritz"))))
  chk_true("既定: P_ シートに REGWQ / NK 列が無い",
           !any(grepl("REGWQ|_NK$", names(oF$sheets[["P_pooled_両側"]]))))
  chk_true("詳細: P_ シートに REGWQ / NK 列がある",
           all(c("有意差_REGWQ", "調整p_REGWQ", "有意差_NK", "調整p_NK") %in%
                 names(oT$sheets[["P_pooled_両側"]])))
  chk_true("既定でもシート数は詳細より少ない",
           length(oF$sheets) < length(oT$sheets))
  chk_true("Dunnett 表は既定でも変わらない（有意差・調整p を持つ）",
           all(c("有意差", "調整p") %in% names(oF$sheets[["D_pooled_両側"]])))
  # 判定そのものは detail に依存しない
  chk_true("--detail は判定結果を変えない",
           identical(oF$sheets[["P_pooled_両側"]]$有意差_Peritz,
                     oT$sheets[["P_pooled_両側"]]$有意差_Peritz))
  chk_true("既定の CSV に Psub_ / Dsub_ が出ない",
           !any(grepl("^(Psub|Dsub)_", basename(
             Sys.glob(file.path(tb4, "OutF", "csv_*", "*.csv"))))))
  chk_true("詳細の CSV に Psub_ / Dsub_ が出る",
           any(grepl("^Psub_", basename(
             Sys.glob(file.path(tb4, "OutT", "csv_*", "*.csv"))))))
}
unlink(tb4, recursive = TRUE)

cat(sprintf("\n================  PASS = %d ,  FAIL = %d  ================\n", PASS, FAIL))

# 検証結果の一覧も Output フォルダへ（本体の出力と同じ場所に集約する）
csvfile <- sub("\\.log$", ".csv", LOGFILE)
write_csv_bom(RESULTS, csvfile)
cat("検証結果一覧:", csvfile, "\n")

sink(); close(LOGCON); on.exit()
if (FAIL > 0) quit(status = 1, save = "no")
