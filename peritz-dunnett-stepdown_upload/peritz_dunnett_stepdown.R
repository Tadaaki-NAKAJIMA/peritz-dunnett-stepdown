###############################################################################
# peritz_dunnett_stepdown.R
#
#   平均値の多重比較：ステップダウン（逐次棄却）型 2 手法
#     (A) Peritz の検定          … 全対比較（closed testing / NK × TW）
#     (B) Dunnett の逐次棄却検定 … 対照群 vs 各処理群（closed testing）
#
#   参考実装： STAN2 ver.3.1.2.xlsx
#              （シート「検定」「ノンパラメトリック」「levene検定」）
#
#   仕様
#     * 等分散性の検定（Bartlett / Levene / Brown-Forsythe / F 検定）を実施し
#       結果を必ず出力する。
#     * 等分散性の検定結果に依らず、常に次の 3 法すべてを計算・表示する。
#         M1 パラメトリック          : 併合分散（プールした MSE）を使用
#         M2 非併合分散(Welch 型)    : 等分散を仮定せず併合分散を用いない
#                                      （Games-Howell / Dunnett T3 系）
#         M3 順位(ノンパラメトリック): 正規分布を仮定せず順位に基づく
#                                      （Steel-Dwass / Steel）
#     * 片側・両側の双方を出力する。
#     * 入力レイアウトを自動判別する。
#         wide       … 1 列 = 1 群（列名が群名）。解析は 1 回。
#         long       … 第 1 列 = 群、第 2 列 = 値。解析は 1 回。
#         long_multi … 第 1 列 = 群、第 2 列以降がそれぞれ別の測定項目。
#                      **列ごとに独立して多重比較を繰り返す**（列をまとめて
#                      1 回だけ、でもなく、第 2 列だけ、でもない）。
#     * 出力は結論に必要な列だけに絞る。Peritz は「有意差／調整p」のみを出す
#       （REGWQ・Newman-Keuls の列、および部分集合ごとの中間結果は
#        --detail=TRUE のときだけ出力する）。
#     * 出力： コンソール ＋ Excel(1 ファイル・複数シート) ＋ CSV
#       出力先は「Input フォルダが存在するのと同じ階層にある Output フォルダ」。
#       存在しなければ自動で作成する（--outdir= を指定した場合はそちらを優先）。
#
#     * 解析するファイルは使用者が選ぶ。Input フォルダの一覧を番号付きで表示し、
#       端末から起動されていれば番号を尋ねる。--input= で番号／ファイル名の一部／
#       パス／"all"（全件）を指定すれば尋ねずに進む。
#       Excel でシートが複数ある場合はシートも同様に選べる。
#
#   実行例
#     Rscript peritz_dunnett_stepdown.R                  # 一覧を出して番号を尋ねる
#     Rscript peritz_dunnett_stepdown.R --input=2        # 一覧の 2 番
#     Rscript peritz_dunnett_stepdown.R --input=1,3      # 複数まとめて
#     Rscript peritz_dunnett_stepdown.R --input=all      # Input 内の全ファイル
#     Rscript peritz_dunnett_stepdown.R --input=sample   # ファイル名の一部で指定
#     Rscript peritz_dunnett_stepdown.R --input=Input/sample_data.xlsx --sheet=試験2
#     Rscript peritz_dunnett_stepdown.R --control="1群" --alpha=0.05
#     Rscript peritz_dunnett_stepdown.R --outdir=D:/results   # 出力先を明示指定
#     Rscript peritz_dunnett_stepdown.R --input=all --prompt=never  # 完全に無人で
#     Rscript peritz_dunnett_stepdown.R --input=2 --detail=TRUE      # 詳細も出す
#
#   R 4.x / base R のみでも動作（mvtnorm, readxl, openxlsx があれば精度・
#   利便性が向上する。無い場合は自動で代替経路に切り替わる）。
###############################################################################

suppressWarnings(rm(list = ls()))
options(stringsAsFactors = FALSE, warn = 1, width = 200)

## =============================================================== 0. 設定 ====

CFG <- list(
  # 解析するファイル。NULL なら Input フォルダの一覧を出して使用者に選ばせる。
  # パス／候補番号（"2" や "1,3"）／"all"／ファイル名の一部でも指定できる。
  input      = NULL,
  input_dir  = "Input",   # 入力フォルダ
  # 出力フォルダ。NULL（既定）なら「Input フォルダと同じ階層にある Output」を
  # 自動的に使う（存在しなければ作成する）。--outdir= で明示指定した場合はそちらを優先。
  outdir     = NULL,
  sheet      = NULL,      # Excel のシート名/番号。NULL なら選択（尋ねられなければ自動）
  prompt     = "auto",    # 対話選択: "auto"（端末なら尋ねる）/ "always" / "never"
  alpha      = 0.05,      # 有意水準（FWER）
  control    = NULL,      # Dunnett の対照群。NULL なら「最初の群」
  max_groups = 12,        # 閉検定を全列挙する上限群数（安全弁）
  # 詳細出力。既定 FALSE では結論に必要な列だけを出す。
  #   FALSE : Peritz の「有意差／調整p」だけ。部分集合シートは出力しない。
  #   TRUE  : 参考として REGWQ・Newman-Keuls の列を併記し、
  #           部分集合ごとの中間結果（Psub_ / Dsub_ シート）も書き出す。
  detail     = FALSE,
  digits     = 4,
  encoding   = "UTF-8-BOM"   # 入力 CSV の読み込み（BOM 付き・無しの両対応）
)

# "TRUE"/"1"/"yes"/"on" などを寛容に真偽値へ。as.logical("1") は NA になるため自作する。
as_flag <- function(v) {
  if (is.logical(v)) return(isTRUE(v))
  x <- tolower(trimws(as.character(v)))
  if (x %in% c("t", "true", "1", "y", "yes", "on", "有効", "する")) return(TRUE)
  if (x %in% c("f", "false", "0", "n", "no", "off", "無効", "しない", "")) return(FALSE)
  isTRUE(as.logical(x))
}

# コマンドライン引数（--key=value）で上書き
.args <- commandArgs(trailingOnly = TRUE)
for (a in .args) {
  if (grepl("^--[A-Za-z_]+=", a)) {
    k <- sub("^--([A-Za-z_]+)=.*$", "\\1", a)
    v <- sub("^--[A-Za-z_]+=", "", a)
    if (k %in% names(CFG)) {
      CFG[[k]] <- if (k %in% c("alpha", "max_groups", "digits")) as.numeric(v)
                  else if (k %in% c("detail")) as_flag(v)
                  else v
    } else {
      warning(sprintf("未知の引数を無視しました: %s", a))
    }
  }
}

HAS_MVTNORM  <- requireNamespace("mvtnorm",  quietly = TRUE)
HAS_READXL   <- requireNamespace("readxl",   quietly = TRUE)
HAS_OPENXLSX <- requireNamespace("openxlsx", quietly = TRUE)

## ====================================================== 1. 汎用ユーティリティ ====

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

msg <- function(...) cat(..., "\n", sep = "")

rule <- function(title = "", ch = "=", width = 78) {
  if (nzchar(title)) {
    pad <- max(0, width - nchar(title, type = "width") - 3)
    cat(strrep(ch, 2), " ", title, " ", strrep(ch, max(0, pad - 1)), "\n", sep = "")
  } else {
    cat(strrep(ch, width), "\n", sep = "")
  }
}

fmt <- function(x, d = CFG$digits) {
  ifelse(is.na(x), "NA", formatC(as.numeric(x), format = "f", digits = d))
}

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 1e-4, "<0.0001", formatC(p, format = "f", digits = 4)))
}

yesno <- function(x) ifelse(is.na(x), "-", ifelse(x, "あり", "なし"))

# Excel（特に日本語版 Windows）で文字化けしないよう UTF-8 BOM 付きで書き出す
write_csv_bom <- function(x, path) {
  con <- file(path, open = "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines("\ufeff", con, sep = "")
  utils::write.csv(x, con, row.names = FALSE)
  invisible(path)
}

print_df <- function(df, digits = CFG$digits) {
  if (is.null(df) || nrow(df) == 0L) { msg("  (該当なし)"); return(invisible(NULL)) }
  d <- df
  for (j in seq_along(d)) if (is.numeric(d[[j]])) d[[j]] <- round(d[[j]], digits)
  print(d, row.names = FALSE, right = FALSE)
  invisible(NULL)
}

## ============================================ 2. 分布関数（臨界値の計算） ====

# --- 2.1 スチューデント化された範囲 q(1-a; p, df) / sqrt(2) --------------------
# 「対比較の t 統計量」と直接比較できるスケールに直した臨界値。
#   two.sided : |t| を q(1-a)/sqrt(2) と比較（標準的な Tukey 型）
#   one.sided : |t| を q(1-2a)/sqrt(2) と比較（p=2 で t(1-a, df) に一致）
# STAN2 の「片側」列の比較値は q(0.05)/sqrt(2) すなわち本コードの two.sided と
# 同じ値である（STAN2 のラベルは q 分布の上側確率を指している）。
crit_range <- function(alpha, p, df, two_sided = TRUE) {
  if (is.na(p) || p < 2) return(NA_real_)
  if (is.na(df) || df <= 0) return(NA_real_)
  a <- if (two_sided) alpha else min(2 * alpha, 0.999999)
  if (a <= 0 || a >= 1) return(NA_real_)
  dff <- if (is.infinite(df)) 1e7 else df       # qtukey は df=Inf を扱えない
  if (p == 2) {
    # p = 2 では厳密に t 分布に一致（数値安定性のためこちらを使う）
    return(stats::qt(1 - a / 2, dff))
  }
  out <- try(stats::qtukey(1 - a, nmeans = p, df = dff) / sqrt(2), silent = TRUE)
  if (inherits(out, "try-error") || !is.finite(out)) NA_real_ else out
}

# --- 2.2 Dunnett 型 等座標分位点 ----------------------------------------------
#
# 本コードで現れる「対照群 vs 各処理群」の比較統計量の相関は、いずれも
#      rho_ij = sqrt(lambda_i * lambda_j)     （積型・product correlation）
# という構造を持つ（併合分散: lambda_i = n_i/(n_i+n_0)、Welch 型:
# lambda_i = v_0/(v_0+v_i)、順位法: 併合分散と同形）。
# この構造では多重積分が 2 重積分に厳密に分解できる：
#      Z_i = sqrt(lambda_i) W + sqrt(1-lambda_i) U_i     (W, U_i i.i.d. N(0,1))
#      P(all T_i <= c) = ∫ g_nu(s) ∫ phi(w) Π_i Phi((c*s - sqrt(l_i) w)/sqrt(1-l_i)) dw ds
# ゆえに mvtnorm の準モンテカルロを使わずに、高速かつ厳密に計算できる。
# （mvtnorm は検証用に使用する。）

# S = chi_nu / sqrt(nu) の対数密度（大きな nu でも桁あふれしないよう対数で計算）
.logdens_s <- function(s, nu) {
  out <- rep(-Inf, length(s)); ok <- s > 0
  out[ok] <- (nu / 2) * log(nu) + (nu - 1) * log(s[ok]) - nu * s[ok]^2 / 2 -
    (nu / 2 - 1) * log(2) - lgamma(nu / 2)
  out
}

# Gauss-Legendre 基本節点（[-1,1]）。実際の区間へは .gl_scale で写す。
.gauss_legendre_base <- function(n) {
  i <- 1:(n - 1); d <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- d; J[cbind(i + 1, i)] <- d
  e <- eigen(J, symmetric = TRUE)
  list(x = rev(e$values), w = 2 * rev(e$vectors[1, ])^2)
}
.gl_scale <- function(base, a, b)
  list(x = (b - a) / 2 * base$x + (a + b) / 2, w = (b - a) / 2 * base$w)

.GLB_W <- .gauss_legendre_base(96)   # W 方向
.GLB_S <- .gauss_legendre_base(96)   # S 方向
.GLW   <- .gl_scale(.GLB_W, -8.5, 8.5)

# S = chi_nu/sqrt(nu) の実効的な積分区間。nu が大きいと密度が s=1 の近傍に
# 鋭く集中するため、固定区間 [0, 6] では求積が破綻する。分位点で区間を決める。
.s_range <- function(nu) {
  lo <- sqrt(stats::qchisq(1e-12, nu) / nu)
  hi <- sqrt(stats::qchisq(1 - 1e-12, nu) / nu)
  c(max(0, lo * 0.98), hi * 1.02)
}
.SCACHE <- new.env(parent = emptyenv())
.s_nodes <- function(nu) {
  kk <- paste0("nu", signif(nu, 12))
  if (!is.null(.SCACHE[[kk]])) return(.SCACHE[[kk]])
  rg <- .s_range(nu)
  gl <- .gl_scale(.GLB_S, rg[1], rg[2])
  w  <- gl$w * exp(.logdens_s(gl$x, nu))
  # 数値誤差の蓄積を防ぐため、密度の積分が 1 になるよう規格化
  tot <- sum(w); if (is.finite(tot) && tot > 0) w <- w / tot
  out <- list(x = gl$x, w = w)
  .SCACHE[[kk]] <- out
  out
}

# P(all T_i <= c) （two_sided なら |T_i| < c）を積型相関のもとで厳密計算
prob_dunnett_product <- function(c, lambda, df, two_sided = TRUE) {
  lam <- pmin(pmax(lambda, 1e-10), 1 - 1e-10)
  sl  <- sqrt(lam); s1 <- sqrt(1 - lam)
  wq  <- .GLW$x; ww <- .GLW$w * stats::dnorm(wq)
  inner <- function(s) {
    # 各 w について Π_i を対数和で評価（m が大きくても安定）
    M  <- (outer(wq, sl, function(w, a) (c * s - a * w))) / rep(s1, each = length(wq))
    pr <- stats::pnorm(M)
    if (two_sided) {
      M2 <- (outer(wq, sl, function(w, a) (-c * s - a * w))) / rep(s1, each = length(wq))
      pr <- pr - stats::pnorm(M2)
    }
    sum(ww * exp(rowSums(log(pmax(pr, 1e-300)))))
  }
  if (is.infinite(df) || df > 1e6) return(inner(1))
  nd <- .s_nodes(df)
  sum(nd$w * vapply(nd$x, inner, numeric(1)))
}

# 積型相関 Dunnett 臨界値（base R のみ・厳密）
crit_dunnett_product <- function(alpha, lambda, df, two_sided = TRUE) {
  m <- length(lambda)
  if (m < 1) return(NA_real_)
  if (!is.na(df) && is.finite(df) && df <= 0) return(NA_real_)
  if (m == 1)
    return(if (is.infinite(df)) stats::qnorm(1 - if (two_sided) alpha / 2 else alpha)
           else stats::qt(1 - if (two_sided) alpha / 2 else alpha, df))
  f <- function(c) prob_dunnett_product(c, lambda, df, two_sided) - (1 - alpha)
  out <- try(stats::uniroot(f, c(0.5, 15), tol = 1e-8)$root, silent = TRUE)
  if (inherits(out, "try-error")) NA_real_ else out
}

# 相関行列から積型パラメータ lambda を復元（できなければ NULL）
lambda_from_corr <- function(corr, tol = 1e-6) {
  m <- nrow(corr)
  if (m == 1) return(1)
  if (m == 2) return(rep(max(0, min(corr[1, 2], 1 - 1e-10)), 2))
  lam <- numeric(m)
  for (i in seq_len(m)) {
    jk <- setdiff(seq_len(m), i)[1:2]; j <- jk[1]; k <- jk[2]
    d <- corr[j, k]
    if (!is.finite(d) || abs(d) < 1e-12) return(NULL)
    v <- corr[i, j] * corr[i, k] / d
    if (!is.finite(v) || v <= 0 || v >= 1) return(NULL)
    lam[i] <- v
  }
  chk <- outer(sqrt(lam), sqrt(lam)); diag(chk) <- 1
  if (max(abs(chk - corr)) > tol) return(NULL)
  lam
}

# 一般インタフェース：corr（相関行列）から臨界値を得る
#   two_sided = TRUE  → P(|T_i| < c, all i) = 1-alpha
#   two_sided = FALSE → P( T_i  < c, all i) = 1-alpha
crit_dunnett <- function(alpha, corr, df, two_sided = TRUE, force_mvtnorm = FALSE) {
  m <- nrow(corr)
  if (is.na(m) || m < 1) return(NA_real_)
  if (!force_mvtnorm) {
    lam <- lambda_from_corr(corr)
    if (!is.null(lam)) return(crit_dunnett_product(alpha, lam, df, two_sided))
  }
  if (HAS_MVTNORM) {
    q <- try(mvtnorm::qmvt(1 - alpha,
                           tail = if (two_sided) "both.tails" else "lower.tail",
                           df   = if (is.infinite(df)) 0 else round(df),
                           corr = corr,
                           algorithm = mvtnorm::GenzBretz(maxpts = 25000L,
                                                          abseps = 1e-4))$quantile,
             silent = TRUE)
    if (!inherits(q, "try-error") && is.finite(q)) return(as.numeric(q))
  }
  # 最終手段：平均相関による等相関近似（STAN2 と同じ考え方）
  rho <- mean(corr[upper.tri(corr)])
  crit_dunnett_product(alpha, rep(max(0, min(rho, 0.999)), m), df, two_sided)
}

# 等相関の場合の簡易インタフェース（検証・フォールバック用）
crit_dunnett_equicorr <- function(alpha, m, rho, df, two_sided = TRUE) {
  crit_dunnett_product(alpha, rep(max(0, min(rho, 0.999)), m), df, two_sided)
}

# --- 2.3 参考用の p 値 --------------------------------------------------------
# crit_range() の厳密な逆関数。すなわち
#     tstat >= crit_range(alpha, p, df, two_sided)  <=>  p_range(...) <= alpha
# が数値的にも成り立つように、p = 2 の分岐を crit_range と揃えてある。
# （crit_range が p=2 で qt() を使うため、ここも pt() を使う。ptukey を使うと
#   4 桁目でずれ、判定と p 値が食い違うことがある。）
p_range <- function(tstat, p, df, two_sided = TRUE) {
  if (is.na(tstat) || is.na(p) || p < 2) return(NA_real_)
  if (is.na(df) || df <= 0) return(NA_real_)
  dff <- if (is.infinite(df)) 1e7 else df
  if (p == 2) {
    a <- 2 * stats::pt(-abs(tstat), dff)          # 両側 t の p 値
  } else {
    a <- try(stats::ptukey(abs(tstat) * sqrt(2), nmeans = p, df = dff, lower.tail = FALSE),
             silent = TRUE)
    if (inherits(a, "try-error") || !is.finite(a)) return(NA_real_)
  }
  min(1, max(0, if (two_sided) a else a / 2))
}

p_dunnett <- function(tstat, corr, df, two_sided = TRUE) {
  if (is.na(tstat)) return(NA_real_)
  m <- nrow(corr)
  if (m == 1) {
    pv <- if (is.infinite(df)) stats::pnorm(abs(tstat), lower.tail = FALSE)
          else stats::pt(abs(tstat), df, lower.tail = FALSE)
    return(min(1, if (two_sided) 2 * pv else pv))
  }
  lam <- lambda_from_corr(corr)
  if (!is.null(lam))
    return(max(0, min(1, 1 - prob_dunnett_product(abs(tstat), lam, df, two_sided))))
  if (!HAS_MVTNORM) return(NA_real_)
  lo <- if (two_sided) rep(-abs(tstat), m) else rep(-Inf, m)
  pv <- try(1 - mvtnorm::pmvt(lower = lo, upper = rep(abs(tstat), m),
                              df = if (is.infinite(df)) 0 else round(df),
                              corr = corr,
                              algorithm = mvtnorm::GenzBretz(maxpts = 25000L, abseps = 1e-4)),
            silent = TRUE)
  if (inherits(pv, "try-error")) NA_real_ else max(0, min(1, as.numeric(pv)))
}

## =================================================== 3. データの読み込み ====

# 入力レイアウトを自動判別して「解析単位（変数）のリスト」を返す。
#
#   戻り値: list(layout = "wide" | "long" | "long_multi",
#                vars   = list( list(name = 変数名, group = factor, value = numeric), ... ))
#
# 対応する 3 つのレイアウト
#   (1) wide       … 1 列 = 1 群。列名が群名。解析は 1 回。
#   (2) long       … 第 1 列 = 群、第 2 列 = 値。解析は 1 回。
#   (3) long_multi … 第 1 列 = 群、第 2 列以降が「それぞれ別の測定項目」。
#                    列ごとに独立して多重比較を行う（列をまとめて 1 回だけ、でもなく、
#                    第 2 列だけ、でもない）。項目数だけ解析を繰り返す。
detect_and_reshape <- function(raw, file_label = "") {
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)
  nonempty <- vapply(raw, function(x) any(!is.na(x) & trimws(as.character(x)) != ""),
                     logical(1))
  # 空白列で区切られている場合は最初のブロックだけを使う。
  # （STAN2 の「ノンパラメトリック」シートのように、生データの右側に
  #   計算用の中間列が並んでいるシートを誤読しないための処置。）
  if (any(!nonempty)) {
    first_blank <- which(!nonempty)[1]
    if (first_blank > 1L) raw <- raw[, seq_len(first_blank - 1L), drop = FALSE]
  }
  # 残った完全な空列・空行を除去
  keep_col <- vapply(raw, function(x) any(!is.na(x) & trimws(as.character(x)) != ""), logical(1))
  raw <- raw[, keep_col, drop = FALSE]
  if (ncol(raw) == 0L) stop(sprintf("[%s] 有効な列がありません。", file_label))
  keep_row <- apply(raw, 1L, function(r) any(!is.na(r) & trimws(as.character(r)) != ""))
  raw <- raw[keep_row, , drop = FALSE]
  if (nrow(raw) == 0L) stop(sprintf("[%s] 有効な行がありません。", file_label))

  as_num <- function(x) suppressWarnings(as.numeric(gsub("[, ]", "", as.character(x))))
  num_ratio <- vapply(raw, function(x) {
    v <- x[!is.na(x) & trimws(as.character(x)) != ""]
    if (length(v) == 0) return(0)
    mean(!is.na(as_num(v)))
  }, numeric(1))

  # 第 1 列が「文字列（群ラベル）」で、2 列目以降に数値列があるならロング形式。
  # 値列が 2 つ以上あれば、その各列を独立した測定項目として扱う（long_multi）。
  val_cols <- which(num_ratio > 0.9)
  val_cols <- val_cols[val_cols != 1L]
  is_long  <- ncol(raw) >= 2L && num_ratio[1] < 0.5 && length(val_cols) >= 1L

  nm_of <- function(nms, j, prefix) {
    x <- if (is.null(nms)) "" else trimws(as.character(nms[j]))
    if (!nzchar(x) || grepl("^(V|X|\\.\\.\\.)[0-9]*$", x)) paste0(prefix, j) else x
  }

  if (is_long) {
    gsrc <- trimws(as.character(raw[[1L]]))
    vnames <- make.unique(vapply(val_cols, function(j) nm_of(names(raw), j, "項目"),
                                 character(1)))
    vars <- list()
    for (a in seq_along(val_cols)) {
      v  <- as_num(raw[[val_cols[a]]])
      ok <- !is.na(v) & nzchar(gsrc) & gsrc != "NA"
      if (!any(ok)) next          # その項目に有効な値が無ければ飛ばす
      vars[[length(vars) + 1L]] <- list(
        name  = vnames[a],
        group = factor(gsrc[ok], levels = unique(gsrc[ok])),
        value = v[ok])
    }
    if (length(vars) == 0L) stop(sprintf("[%s] 数値データが見つかりません。", file_label))
    return(list(layout = if (length(vars) > 1L) "long_multi" else "long", vars = vars))
  }

  # ワイド形式：列名を群名にする（解析は 1 回）
  nm <- make.unique(vapply(seq_along(raw), function(j) nm_of(names(raw), j, "群"),
                           character(1)))
  g <- character(0); v <- numeric(0)
  for (j in seq_along(raw)) {
    x <- as_num(raw[[j]]); x <- x[!is.na(x)]
    if (length(x) == 0L) next
    g <- c(g, rep(nm[j], length(x))); v <- c(v, x)
  }
  if (length(v) == 0L) stop(sprintf("[%s] 数値データが見つかりません。", file_label))
  list(layout = "wide",
       vars = list(list(name = "値", group = factor(g, levels = unique(g)), value = v)))
}

excel_sheet_names <- function(path) {
  if (HAS_READXL)   return(readxl::excel_sheets(path))
  if (HAS_OPENXLSX) return(openxlsx::getSheetNames(path))
  character(0)
}

read_any <- function(path, sheet = NULL) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv", "txt", "tsv")) {
    sep <- if (ext == "tsv") "\t" else ","
    raw <- utils::read.csv(path, sep = sep, header = TRUE, check.names = FALSE,
                           fileEncoding = CFG$encoding, na.strings = c("", "NA"))
    return(raw)
  }
  if (!ext %in% c("xlsx", "xlsm", "xls"))
    stop(sprintf("対応していない拡張子です: %s", ext))

  sheets <- excel_sheet_names(path)
  if (length(sheets) == 0L)
    stop("Excel を読むには readxl か openxlsx が必要です。CSV をご利用ください。")
  sh <- if (!is.null(sheet) && nzchar(as.character(sheet))) {
    s <- as.character(sheet)
    if (grepl("^[0-9]+$", s)) sheets[as.integer(s)] else s
  } else auto_pick_sheet(sheets)
  if (is.na(sh) || !sh %in% sheets)
    stop(sprintf("シート '%s' が見つかりません。候補: %s", sheet, paste(sheets, collapse = ", ")))

  raw <- if (HAS_READXL)
    readxl::read_excel(path, sheet = sh, col_names = TRUE, .name_repair = "minimal")
  else
    openxlsx::read.xlsx(path, sheet = sh, colNames = TRUE, sep.names = " ")
  raw <- as.data.frame(raw, check.names = FALSE)
  attr(raw, "sheet") <- sh
  raw
}

# シートが複数あるときの既定の選び方（生データが入っていそうな名前を優先）
auto_pick_sheet <- function(sheets) {
  hit <- grep("ノンパラメトリック|data|Data|DATA|生データ|入力", sheets, value = TRUE)
  if (length(hit)) hit[1] else sheets[1]
}

## ---------------- 入力ファイルの選択（使用者が選べるようにする） -----------

# Input フォルダ内の解析対象候補。更新日時の新しい順。
list_input_candidates <- function(cfg) {
  if (is.null(cfg$input_dir) || !dir.exists(cfg$input_dir)) return(character(0))
  cand <- list.files(cfg$input_dir, pattern = "\\.(xlsx|xlsm|csv|tsv|txt)$",
                     full.names = TRUE, ignore.case = TRUE)
  cand <- cand[!grepl("^~\\$", basename(cand))]          # Excel の一時ファイル
  cand <- cand[!grepl("探索|STAN2", basename(cand))]     # 参照用ワークブックは除外
  if (length(cand) > 1L) cand <- cand[order(file.mtime(cand), decreasing = TRUE)]
  cand
}

print_input_menu <- function(cand) {
  msg("\nInput フォルダ内の解析可能なファイル:")
  for (i in seq_along(cand)) {
    sh <- if (tolower(tools::file_ext(cand[i])) %in% c("xlsx", "xlsm", "xls")) {
      s <- try(excel_sheet_names(cand[i]), silent = TRUE)
      if (inherits(s, "try-error") || length(s) == 0L) "" else
        sprintf("  [シート: %s]", paste(s, collapse = ", "))
    } else ""
    msg(sprintf("  %2d) %-40s %8.1f KB  %s%s", i, basename(cand[i]),
                file.size(cand[i]) / 1024,
                format(file.mtime(cand[i]), "%Y-%m-%d %H:%M"), sh))
  }
  invisible(NULL)
}

# 対話的に尋ねてよい状況か（R コンソール、または端末から起動された Rscript）
can_prompt <- function(cfg) {
  if (identical(as.character(cfg$prompt %||% "auto"), "never")) return(FALSE)
  if (identical(as.character(cfg$prompt %||% "auto"), "always")) return(TRUE)
  if (interactive()) return(TRUE)
  isTRUE(try(isatty(stdin()), silent = TRUE))
}

# stdin の接続は 1 度だけ開いて使い回す。
# readLines("stdin", n = 1) は毎回新しい接続を作るため、聞き直しの 2 回目以降が
# 必ず空になる（入力し直してもらえない）。実際にその不具合を出した。
.IO <- new.env(parent = emptyenv())
ask_line <- function(prompt) {
  if (interactive()) return(trimws(readline(prompt)))
  cat(prompt)
  if (is.null(.IO$stdin_con)) {
    con <- try(file("stdin", open = "rt"), silent = TRUE)
    if (inherits(con, "try-error")) return("")
    .IO$stdin_con <- con
  }
  ans <- try(readLines(.IO$stdin_con, n = 1L), silent = TRUE)
  if (inherits(ans, "try-error") || length(ans) == 0L) "" else trimws(ans[1])
}

# 選択文字列（"2" / "1,3" / "all" / ファイル名の一部）を候補の添字に解決する
parse_selection <- function(sel, cand) {
  sel <- trimws(sel)
  if (!nzchar(sel)) return(integer(0))
  if (tolower(sel) %in% c("all", "a", "*", "すべて", "全部")) return(seq_along(cand))
  if (grepl("^[0-9]+([ ,、]+[0-9]+)*$", sel)) {
    ix <- as.integer(strsplit(sel, "[ ,、]+")[[1]])
    if (any(is.na(ix)) || any(ix < 1L) || any(ix > length(cand))) return(NA_integer_)
    return(unique(ix))
  }
  hit <- which(grepl(sel, basename(cand), fixed = TRUE))
  if (length(hit) == 0L) return(NA_integer_)
  hit
}

# 解析するファイルのベクトルを決める。
#   --input=<パス>          … そのファイル（Input 外でも可）
#   --input=<番号> / <番号,番号> / all … 候補からの選択
#   --input=<ファイル名の一部>          … 部分一致で選択
#   指定なし … 候補 1 件ならそれ、複数なら対話的に選択（不可なら一覧を出して停止）
resolve_input_files <- function(cfg) {
  cand <- list_input_candidates(cfg)
  sel  <- cfg$input

  if (!is.null(sel) && nzchar(as.character(sel))) {
    sel <- as.character(sel)
    if (file.exists(sel) && !dir.exists(sel)) return(sel)      # 直接パス指定
    ix <- parse_selection(sel, cand)
    if (length(ix) && !any(is.na(ix))) return(cand[ix])
    if (length(cand)) print_input_menu(cand)
    stop(sprintf("--input='%s' に該当するファイルがありません。", sel))
  }

  if (length(cand) == 0L) return(character(0))                  # 呼び出し側でデモへ
  if (length(cand) == 1L) {
    msg("\nInput フォルダ内の解析可能なファイルは 1 件でした: ", basename(cand[1]))
    return(cand)
  }

  print_input_menu(cand)
  if (!can_prompt(cfg))
    stop(paste0("解析するファイルを選んでください（対話入力ができない環境です）。\n",
                "  例) Rscript peritz_dunnett_stepdown.R --input=1\n",
                "      Rscript peritz_dunnett_stepdown.R --input=1,3\n",
                "      Rscript peritz_dunnett_stepdown.R --input=all\n",
                "      Rscript peritz_dunnett_stepdown.R --input=", basename(cand[1])))

  for (attempt in 1:5) {
    ans <- ask_line(sprintf(
      "\n解析するファイルの番号を入力（1-%d、カンマ区切りで複数可、all=全件、q=中止）: ",
      length(cand)))
    if (tolower(ans) %in% c("q", "quit", "exit", "中止")) stop("使用者の指示により中止しました。")
    ix <- parse_selection(ans, cand)
    if (length(ix) && !any(is.na(ix))) return(cand[ix])
    msg("  入力を解釈できませんでした。もう一度お願いします。")
  }
  stop("ファイルの選択が確定しませんでした。")
}

# シートの選択（Excel でシートが複数あり、--sheet 未指定なら使用者に尋ねる）
#   戻り値 list(sheet, by = "user" | "auto")。"auto" のときは
#   load_data() が「データが入っていないシートを引いた場合の読み替え」を行う。
resolve_sheet <- function(path, cfg) {
  if (!is.null(cfg$sheet) && nzchar(as.character(cfg$sheet)))
    return(list(sheet = as.character(cfg$sheet), by = "user"))
  if (!tolower(tools::file_ext(path)) %in% c("xlsx", "xlsm", "xls"))
    return(list(sheet = NULL, by = "user"))
  sheets <- try(excel_sheet_names(path), silent = TRUE)
  if (inherits(sheets, "try-error") || length(sheets) == 0L)
    return(list(sheet = NULL, by = "auto"))
  if (length(sheets) == 1L) return(list(sheet = sheets[1], by = "user"))
  if (!can_prompt(cfg)) return(list(sheet = auto_pick_sheet(sheets), by = "auto"))

  msg("\n[", basename(path), "] にはシートが ", length(sheets), " 枚あります:")
  for (i in seq_along(sheets)) msg(sprintf("  %2d) %s", i, sheets[i]))
  for (attempt in 1:5) {
    ans <- ask_line(sprintf("解析するシートの番号を入力（1-%d、空欄で自動選択）: ",
                            length(sheets)))
    if (!nzchar(ans)) return(list(sheet = auto_pick_sheet(sheets), by = "auto"))
    if (grepl("^[0-9]+$", ans)) {
      i <- as.integer(ans)
      if (i >= 1L && i <= length(sheets)) return(list(sheet = sheets[i], by = "user"))
    } else if (ans %in% sheets) return(list(sheet = ans, by = "user"))
    msg("  入力を解釈できませんでした。もう一度お願いします。")
  }
  list(sheet = auto_pick_sheet(sheets), by = "auto")
}

# 1 シートを読んで解析単位に変換（失敗したら NULL）
.try_parse_sheet <- function(path, sheet) {
  raw <- try(read_any(path, sheet), silent = TRUE)
  if (inherits(raw, "try-error")) return(NULL)
  d <- try(detect_and_reshape(raw, basename(path)), silent = TRUE)
  if (inherits(d, "try-error")) return(NULL)
  # 群が 2 つ以上ある項目が 1 つでもあれば「データが入っている」と判断する
  usable <- any(vapply(d$vars, function(v) nlevels(droplevels(v$group)) >= 2L, logical(1)))
  if (!usable) return(NULL)
  d$sheet <- attr(raw, "sheet") %||% NA_character_
  d
}

load_data <- function(cfg, path = NULL) {
  if (is.null(path)) {
    f <- resolve_input_files(cfg)
    if (length(f) == 0L) return(NULL)
    path <- f[1]
  }
  if (!file.exists(path)) stop(sprintf("入力ファイルが見つかりません: %s", path))

  sel <- resolve_sheet(path, cfg)
  d <- .try_parse_sheet(path, sel$sheet)

  # 自動選択で外した場合は、他のシートも順に試す。
  # （説明用シートが先頭にある workbook で「データ無し」で止まらないように）
  if (is.null(d) && identical(sel$by, "auto") &&
      tolower(tools::file_ext(path)) %in% c("xlsx", "xlsm", "xls")) {
    sheets <- try(excel_sheet_names(path), silent = TRUE)
    if (!inherits(sheets, "try-error")) {
      for (sh in setdiff(sheets, sel$sheet)) {
        d <- .try_parse_sheet(path, sh)
        if (!is.null(d)) {
          msg("  ※ シート '", sel$sheet, "' に解析可能なデータが無かったため '", sh,
              "' を使用します（--sheet= で明示指定できます）。")
          break
        }
      }
    }
  }
  if (is.null(d))
    stop(sprintf("[%s] 解析可能なデータが見つかりません（シート: %s）。",
                 basename(path), sel$sheet %||% "-"))
  d$file <- path
  d
}

# 出力先の決定 ---------------------------------------------------------------
# 既定では「Input フォルダが存在するのと同じ階層」にある Output フォルダへ出力する。
#   例) .../projects/Peritz/Input/data.xlsx  →  .../projects/Peritz/Output/
# Output が無ければ作成する。--outdir= で明示された場合はその指定を優先する。
resolve_outdir <- function(cfg, input_path = NULL) {
  norm <- function(p) normalizePath(p, winslash = "/", mustWork = FALSE)
  # Input フォルダの親を探す。フォルダ名が Input でなければそのフォルダ自身を親とみなす。
  parent_of_input <- function(dir_path) {
    d <- norm(dir_path)
    if (tolower(basename(d)) == "input") dirname(d) else d
  }

  if (!is.null(cfg$outdir) && nzchar(as.character(cfg$outdir))) {
    outdir <- norm(cfg$outdir)                       # --outdir= の明示指定を優先
  } else {
    base <- NULL
    if (!is.null(input_path) && nzchar(input_path) && file.exists(input_path))
      base <- parent_of_input(dirname(input_path))   # 実際に読んだファイルの位置を基準に
    if (is.null(base) && !is.null(cfg$input_dir) && dir.exists(cfg$input_dir))
      base <- parent_of_input(cfg$input_dir)
    if (is.null(base)) base <- norm(getwd())
    outdir <- file.path(base, "Output")
  }

  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(outdir))
      stop(sprintf("出力フォルダを作成できませんでした: %s", outdir))
  }
  norm(outdir)
}

demo_data <- function() {
  set.seed(20260807)
  n <- c(10, 13, 14, 12, 11)
  mu <- c(10.0, 10.6, 11.4, 12.2, 10.2)
  sdv <- c(1.0, 1.1, 1.2, 1.0, 1.4)
  g <- unlist(mapply(function(i, k) rep(paste0("G", i), k), seq_along(n), n, SIMPLIFY = FALSE))
  v <- unlist(mapply(function(i, k) stats::rnorm(k, mu[i], sdv[i]), seq_along(n), n,
                     SIMPLIFY = FALSE))
  list(layout = "demo", file = "(内蔵デモデータ)", sheet = NA_character_,
       vars = list(list(name = "値", group = factor(g, levels = unique(g)), value = v)))
}

## ============================================== 4. 記述統計・前提の検定 ====

describe_groups <- function(g, y) {
  s <- split(y, g)
  data.frame(
    群     = names(s),
    n      = vapply(s, length, integer(1)),
    平均   = vapply(s, mean, numeric(1)),
    SD     = vapply(s, stats::sd, numeric(1)),
    分散   = vapply(s, stats::var, numeric(1)),
    中央値 = vapply(s, stats::median, numeric(1)),
    最小   = vapply(s, min, numeric(1)),
    最大   = vapply(s, max, numeric(1)),
    row.names = NULL
  )
}

# Levene 型検定（center = mean は STAN2 の levene 検定シートと同一の定義）
levene_test <- function(g, y, center = c("mean", "median")) {
  center <- match.arg(center)
  g <- droplevels(factor(g))
  ctr <- if (center == "mean") tapply(y, g, mean) else tapply(y, g, stats::median)
  z <- abs(y - ctr[as.character(g)])
  k <- nlevels(g); N <- length(y)
  if (k < 2 || N - k <= 0) return(list(stat = NA_real_, df1 = NA, df2 = NA, p = NA_real_))
  zbar <- tapply(z, g, mean); nz <- tapply(z, g, length); zall <- mean(z)
  num <- sum(nz * (zbar - zall)^2) * (N - k)
  den <- sum((z - zbar[as.character(g)])^2) * (k - 1)
  F <- if (den > 0) num / den else NA_real_
  list(stat = F, df1 = k - 1, df2 = N - k,
       p = if (is.na(F)) NA_real_ else stats::pf(F, k - 1, N - k, lower.tail = FALSE))
}

variance_tests <- function(g, y) {
  g <- droplevels(factor(g)); k <- nlevels(g)
  out <- list()
  bt <- try(stats::bartlett.test(y, g), silent = TRUE)
  out$bartlett <- if (inherits(bt, "try-error")) NULL else bt
  out$levene_mean   <- levene_test(g, y, "mean")
  out$levene_median <- levene_test(g, y, "median")   # Brown-Forsythe
  if (k == 2L) {
    s <- split(y, g)
    ft <- try(stats::var.test(s[[1]], s[[2]]), silent = TRUE)
    out$ftest <- if (inherits(ft, "try-error")) NULL else ft
  }
  out$table <- do.call(rbind, Filter(Negate(is.null), list(
    if (!is.null(out$bartlett))
      data.frame(検定 = "Bartlett 検定", 統計量 = unname(out$bartlett$statistic),
                 自由度 = paste0("df=", unname(out$bartlett$parameter)),
                 p値 = unname(out$bartlett$p.value)),
    data.frame(検定 = "Levene 検定 (平均基準)", 統計量 = out$levene_mean$stat,
               自由度 = paste0("df1=", out$levene_mean$df1, ", df2=", out$levene_mean$df2),
               p値 = out$levene_mean$p),
    data.frame(検定 = "Brown-Forsythe 検定 (中央値基準)", 統計量 = out$levene_median$stat,
               自由度 = paste0("df1=", out$levene_median$df1, ", df2=", out$levene_median$df2),
               p値 = out$levene_median$p),
    if (!is.null(out$ftest))
      data.frame(検定 = "F 検定 (2 群の等分散性)", 統計量 = unname(out$ftest$statistic),
                 自由度 = paste0("df=", paste(unname(out$ftest$parameter), collapse = ",")),
                 p値 = unname(out$ftest$p.value))
  )))
  out$table$判定 <- ifelse(is.na(out$table$p値), "-",
                           ifelse(out$table$p値 < CFG$alpha, "等分散でない", "等分散"))
  out
}

normality_tests <- function(g, y) {
  s <- split(y, g)
  do.call(rbind, lapply(names(s), function(nm) {
    x <- s[[nm]]
    if (length(x) < 3L || length(unique(x)) < 3L)
      return(data.frame(群 = nm, n = length(x), W = NA_real_, p値 = NA_real_, 判定 = "-"))
    sw <- try(stats::shapiro.test(x), silent = TRUE)
    if (inherits(sw, "try-error"))
      return(data.frame(群 = nm, n = length(x), W = NA_real_, p値 = NA_real_, 判定 = "-"))
    data.frame(群 = nm, n = length(x), W = unname(sw$statistic), p値 = unname(sw$p.value),
               判定 = ifelse(sw$p.value < CFG$alpha, "正規性を棄却", "正規性を棄却せず"))
  }))
}

omnibus_tests <- function(g, y) {
  g <- droplevels(factor(g))
  av <- summary(stats::aov(y ~ g))[[1]]
  ow <- try(stats::oneway.test(y ~ g, var.equal = FALSE), silent = TRUE)  # Welch ANOVA
  kw <- try(stats::kruskal.test(y, g), silent = TRUE)
  rows <- list(
    data.frame(検定 = "一元配置分散分析 (等分散仮定)",
               統計量 = av[["F value"]][1],
               自由度 = paste0("df1=", av[["Df"]][1], ", df2=", av[["Df"]][2]),
               p値 = av[["Pr(>F)"]][1])
  )
  if (!inherits(ow, "try-error"))
    rows <- c(rows, list(data.frame(検定 = "Welch の分散分析 (不等分散)",
                                    統計量 = unname(ow$statistic),
                                    自由度 = paste0("df1=", round(unname(ow$parameter)[1], 3),
                                                    ", df2=", round(unname(ow$parameter)[2], 3)),
                                    p値 = unname(ow$p.value))))
  if (!inherits(kw, "try-error"))
    rows <- c(rows, list(data.frame(検定 = "Kruskal-Wallis 検定 (順位)",
                                    統計量 = unname(kw$statistic),
                                    自由度 = paste0("df=", unname(kw$parameter)),
                                    p値 = unname(kw$p.value))))
  out <- do.call(rbind, rows)
  out$判定 <- ifelse(out$p値 < CFG$alpha, "有意", "非有意")
  out
}

## ====================================== 5. 3 つの「対比較統計量」エンジン ====
#  いずれも次を返す：
#    tmat : k×k 行列（|t| 統計量、対称、対角 NA）
#    dfmat: k×k 行列（各対の自由度。順位法は Inf）
#    diff : k×k 行列（平均値差 mean_i - mean_j。順位法は順位和のずれの符号）
#    label: 手法名

# --- 5.1 パラメトリック（併合分散） -------------------------------------------
engine_pooled <- function(g, y) {
  g <- droplevels(factor(g)); lev <- levels(g); k <- length(lev)
  n <- as.integer(table(g)); m <- as.numeric(tapply(y, g, mean))
  v <- as.numeric(tapply(y, g, stats::var))
  N <- sum(n); dfe <- N - k
  mse <- sum((n - 1) * v) / dfe
  tm <- dm <- matrix(NA_real_, k, k, dimnames = list(lev, lev))
  for (i in 1:(k - 1)) for (j in (i + 1):k) {
    se <- sqrt(mse * (1 / n[i] + 1 / n[j]))
    d  <- m[i] - m[j]
    tm[i, j] <- tm[j, i] <- abs(d) / se
    dm[i, j] <- d; dm[j, i] <- -d
  }
  list(label = "M1 パラメトリック (併合分散)", tmat = tm, diff = dm,
       dfmat = matrix(dfe, k, k, dimnames = list(lev, lev)),
       levels = lev, n = n, mean = m, var = v, mse = mse, dfe = dfe)
}

# --- 5.2 非併合分散（Welch 型：Games-Howell / Dunnett T3 系） ------------------
engine_welch <- function(g, y) {
  g <- droplevels(factor(g)); lev <- levels(g); k <- length(lev)
  n <- as.integer(table(g)); m <- as.numeric(tapply(y, g, mean))
  v <- as.numeric(tapply(y, g, stats::var))
  tm <- dm <- dfm <- matrix(NA_real_, k, k, dimnames = list(lev, lev))
  for (i in 1:(k - 1)) for (j in (i + 1):k) {
    a <- v[i] / n[i]; b <- v[j] / n[j]
    se <- sqrt(a + b)
    nu <- if (se > 0) (a + b)^2 / (a^2 / (n[i] - 1) + b^2 / (n[j] - 1)) else NA_real_
    d  <- m[i] - m[j]
    tm[i, j] <- tm[j, i] <- if (se > 0) abs(d) / se else NA_real_
    dm[i, j] <- d; dm[j, i] <- -d
    dfm[i, j] <- dfm[j, i] <- nu
  }
  list(label = "M2 非併合分散 (Welch 型: Games-Howell 系)", tmat = tm, diff = dm,
       dfmat = dfm, levels = lev, n = n, mean = m, var = v, mse = NA_real_, dfe = NA_real_)
}

# --- 5.3 順位（Steel-Dwass：対ごとに順位づけ・同順位補正あり） ----------------
engine_rank <- function(g, y) {
  g <- droplevels(factor(g)); lev <- levels(g); k <- length(lev)
  s <- split(y, g); n <- as.integer(table(g))
  tm <- dm <- matrix(NA_real_, k, k, dimnames = list(lev, lev))
  for (i in 1:(k - 1)) for (j in (i + 1):k) {
    xi <- s[[i]]; xj <- s[[j]]
    ni <- length(xi); nj <- length(xj); Nij <- ni + nj
    if (ni < 1 || nj < 1) next
    r  <- rank(c(xi, xj))                 # 同順位は平均順位
    Ri <- sum(r[seq_len(ni)])
    ER <- ni * (Nij + 1) / 2
    VR <- (ni * nj / (Nij * (Nij - 1))) * (sum(r^2) - Nij * (Nij + 1)^2 / 4)
    tm[i, j] <- tm[j, i] <- if (VR > 0) abs(Ri - ER) / sqrt(VR) else NA_real_
    dm[i, j] <- Ri - ER; dm[j, i] <- -(Ri - ER)
  }
  list(label = "M3 順位 (ノンパラメトリック: Steel-Dwass 系)", tmat = tm, diff = dm,
       dfmat = matrix(Inf, k, k, dimnames = list(lev, lev)),
       levels = lev, n = n,
       mean = as.numeric(tapply(y, g, mean)), var = as.numeric(tapply(y, g, stats::var)),
       mse = NA_real_, dfe = Inf)
}

## ============================== 6. Peritz の検定（閉検定 : NK × TW/REGWQ） ====
#
#  部分集合 P（|P| = p ≥ 2）ごとに
#     Q_P    = max_{i,j in P} |t_ij|
#     NK 臨界 = c(alpha,   p)          … Newman-Keuls
#     TW 臨界 = c(alpha_p, p)          … Tukey-Welsch(REGWQ)
#                 alpha_p = 1-(1-alpha)^(p/k)   (p <= k-2)
#                 alpha_p = alpha               (p >= k-1)
#                 かつ p について単調増加になるよう下位 p の臨界値で下支え
#  Peritz 判定（STAN2 の「補集合」列と同一のルール）
#     Peritz_P = NK_P かつ ( TW_P または P の補集合の全部分集合(|Q|>=2)が TW 棄却 )
#  対 (i,j) の最終判定 = {i,j} を含む全部分集合 P で Peritz_P が棄却
#
subsets_ge2 <- function(k) {
  out <- list()
  for (sz in 2:k) out <- c(out, utils::combn(k, sz, simplify = FALSE))
  out
}

peritz_test <- function(eng, alpha, two_sided = TRUE, max_groups = 12) {
  lev <- eng$levels; k <- length(lev)
  if (k < 2) stop("群が 2 未満です。")
  if (k > max_groups)
    stop(sprintf("群数 %d は閉検定の全列挙上限 %d を超えています。", k, max_groups))

  subs <- subsets_ge2(k)
  key  <- vapply(subs, function(s) paste(s, collapse = ","), character(1))
  idx  <- stats::setNames(seq_along(subs), key)

  # --- 有意水準列（Tukey-Welsch）
  alpha_p <- vapply(2:k, function(p) if (p >= k - 1) alpha else 1 - (1 - alpha)^(p / k),
                    numeric(1))
  names(alpha_p) <- as.character(2:k)

  # --- 部分集合ごとの統計量と臨界値
  nS <- length(subs)
  res <- data.frame(部分集合 = vapply(subs, function(s) paste(lev[s], collapse = ","), character(1)),
                    p = vapply(subs, length, integer(1)),
                    alpha_TW = NA_real_, Q = NA_real_,
                    比較値_NK = NA_real_, 比較値_TW = NA_real_,
                    NK = NA, TW = NA, Peritz = NA,
                    stringsAsFactors = FALSE)

  # 対ごとに臨界値が変わりうる（Welch 型）ので、部分集合内で対単位に判定する
  crit_pair <- function(a, p, dfij) crit_range(a, p, dfij, two_sided)

  # TW 臨界値は p について単調非減少になるよう、下位 p の臨界値で下支えする
  tw_cache <- new.env(parent = emptyenv())
  tw_crit <- function(p, dfij) {
    if (is.na(dfij)) return(NA_real_)
    kk <- paste0(p, "|", signif(dfij, 12))
    if (!is.null(tw_cache[[kk]])) return(tw_cache[[kk]])
    vals <- vapply(2:p, function(q) crit_pair(alpha_p[as.character(q)], q, dfij), numeric(1))
    val <- if (all(is.na(vals))) NA_real_ else max(vals, na.rm = TRUE)
    tw_cache[[kk]] <- val
    val
  }
  nk_cache <- new.env(parent = emptyenv())
  nk_crit <- function(p, dfij) {
    if (is.na(dfij)) return(NA_real_)
    kk <- paste0(p, "|", signif(dfij, 12))
    if (!is.null(nk_cache[[kk]])) return(nk_cache[[kk]])
    val <- crit_pair(alpha, p, dfij)
    nk_cache[[kk]] <- val
    val
  }

  # ---- 部分集合ごとの「局所 p 値」（この部分集合仮説を棄却できる最小の α）
  #
  # crit_range() は α について単調減少なので、対 (i,j) が部分集合サイズ q の
  # 基準分布で棄却される最小の α は p_range(t, q, df) で与えられる（厳密な逆関数）。
  #   NK  : 水準は常に α          → しきい値 = p_range(t, p, df)
  #   TW  : 水準は α_q = 1-(1-α)^(q/k) （q <= k-2）で、さらに q について max を取る
  #         → α_q = a を満たす α は  α = 1-(1-a)^(k/q)   （q >= k-1 では α = a）
  #         → しきい値 = max_{q=2..p} invTW(p_range(t, q, df), q)
  # 部分集合は「どれか 1 対でも超えれば棄却」なので、対についての min を取る。
  invTW <- function(a, q) {
    if (is.na(a)) return(NA_real_)
    if (q >= k - 1) return(a)
    min(1, max(0, 1 - (1 - a)^(k / q)))
  }
  p_nk_cache <- new.env(parent = emptyenv())
  p_tw_cache <- new.env(parent = emptyenv())
  p_nk_thr <- function(t, p, dfij) {
    if (is.na(t) || is.na(dfij)) return(NA_real_)
    kk <- paste0(signif(t, 12), "|", p, "|", signif(dfij, 12))
    if (!is.null(p_nk_cache[[kk]])) return(p_nk_cache[[kk]])
    val <- p_range(t, p, dfij, two_sided)
    p_nk_cache[[kk]] <- val
    val
  }
  p_tw_thr <- function(t, p, dfij) {
    if (is.na(t) || is.na(dfij)) return(NA_real_)
    kk <- paste0(signif(t, 12), "|", p, "|", signif(dfij, 12))
    if (!is.null(p_tw_cache[[kk]])) return(p_tw_cache[[kk]])
    vals <- vapply(2:p, function(q) invTW(p_range(t, q, dfij, two_sided), q), numeric(1))
    val <- if (all(is.na(vals))) NA_real_ else max(vals, na.rm = TRUE)
    p_tw_cache[[kk]] <- val
    val
  }

  res$p_NK <- NA_real_; res$p_TW <- NA_real_; res$p_Peritz <- NA_real_

  for (a in seq_len(nS)) {
    s <- subs[[a]]; p <- length(s)
    prs <- utils::combn(s, 2)
    tv <- cv_nk <- cv_tw <- pn <- pt <- numeric(ncol(prs))
    for (b in seq_len(ncol(prs))) {
      i <- prs[1, b]; j <- prs[2, b]
      tv[b]    <- eng$tmat[i, j]
      dfij     <- eng$dfmat[i, j]
      cv_nk[b] <- nk_crit(p, dfij)
      cv_tw[b] <- tw_crit(p, dfij)
      pn[b]    <- p_nk_thr(tv[b], p, dfij)
      pt[b]    <- p_tw_thr(tv[b], p, dfij)
    }
    ok <- !is.na(tv) & !is.na(cv_nk) & !is.na(cv_tw)
    res$alpha_TW[a]  <- alpha_p[as.character(p)]
    res$Q[a]         <- if (any(ok)) max(tv[ok]) else NA_real_
    # 併合分散・順位法では対によらず臨界値が一定。Welch 型は対ごとに異なるため
    # 表の「比較値」は代表値（中央値）を表示し、判定は対ごとの臨界値で行う。
    res$比較値_NK[a] <- if (any(ok)) stats::median(cv_nk[ok]) else NA_real_
    res$比較値_TW[a] <- if (any(ok)) stats::median(cv_tw[ok]) else NA_real_
    res$NK[a] <- if (!any(ok)) NA else any(tv[ok] >= cv_nk[ok])
    res$TW[a] <- if (!any(ok)) NA else any(tv[ok] >= cv_tw[ok])
    res$p_NK[a] <- if (!any(ok)) NA_real_ else min(pn[ok], na.rm = TRUE)
    res$p_TW[a] <- if (!any(ok)) NA_real_ else min(pt[ok], na.rm = TRUE)
  }

  # --- Peritz 判定（補集合ルール）と、その局所 p 値
  #
  # 論理式  Peritz_P = NK_P ∧ ( TW_P ∨ 「P の補集合の全部分集合が TW で棄却」)
  # は α について単調（各項が単調）なので、しきい値の代数に置き換えられる：
  #   p_Peritz_P = max( p_NK_P , min( p_TW_P , max_{Q ⊆ P^c, |Q|>=2} p_TW_Q ) )
  # 補集合の族が空のときは条件が真空的に真なので、内側の max は 0 とみなす。
  full <- seq_len(k)
  for (a in seq_len(nS)) {
    s <- subs[[a]]
    nk <- res$NK[a]; tw <- res$TW[a]
    comp <- setdiff(full, s)
    comp_idx <- if (length(comp) < 2L) integer(0)
                else vapply(subsets_ge2(length(comp)),
                            function(cs) idx[[paste(sort(comp[cs]), collapse = ",")]],
                            integer(1))

    # 局所 p 値（補集合条件を満たす最小の α）
    p_comp <- if (length(comp_idx) == 0L) 0 else {
      v <- res$p_TW[comp_idx]
      if (any(is.na(v))) NA_real_ else max(v)
    }
    res$p_Peritz[a] <- if (is.na(res$p_NK[a])) NA_real_ else
      max(res$p_NK[a], min(res$p_TW[a], p_comp, na.rm = FALSE), na.rm = FALSE)

    # 真偽判定（従来どおり比較値との照合で決める）
    if (is.na(nk)) { res$Peritz[a] <- NA; next }
    if (!nk) { res$Peritz[a] <- FALSE; next }
    if (isTRUE(tw)) { res$Peritz[a] <- TRUE; next }
    if (length(comp_idx) == 0L) { res$Peritz[a] <- TRUE; next }  # 真空的に真
    v <- res$TW[comp_idx]
    res$Peritz[a] <- if (any(is.na(v))) NA else all(v)
  }

  # --- 対ごとの最終判定（閉検定：{i,j} を含む全部分集合が棄却）
  prs <- utils::combn(k, 2)
  final <- data.frame(
    比較 = paste0(lev[prs[1, ]], " vs ", lev[prs[2, ]]),
    差   = eng$diff[cbind(prs[1, ], prs[2, ])],
    統計量_t = eng$tmat[cbind(prs[1, ], prs[2, ])],
    自由度   = eng$dfmat[cbind(prs[1, ], prs[2, ])],
    stringsAsFactors = FALSE
  )
  containing <- lapply(seq_len(ncol(prs)), function(b) {
    i <- prs[1, b]; j <- prs[2, b]
    which(vapply(subs, function(s) all(c(i, j) %in% s), logical(1)))
  })
  allrej <- function(col) vapply(containing, function(ii) {
    v <- res[[col]][ii]; if (any(is.na(v))) NA else all(v)
  }, logical(1))
  # --- 閉検定の調整済み p 値（multiplicity-adjusted p-value）
  # 対 (i,j) は「{i,j} を含む全部分集合が棄却」で有意になるので、
  #   調整p(i,j) = max_{P ⊇ {i,j}} 局所p(P)
  # これは「その対が有意になる最小の FWER 水準 α」であり、
  #   調整p <= α  <=>  有意差あり
  # が厳密に成り立つ（検証スクリプトの L 節で毎回照合している）。
  maxp <- function(col) vapply(containing, function(ii) {
    v <- res[[col]][ii]; if (any(is.na(v))) NA_real_ else min(1, max(v))
  }, numeric(1))

  # 参考：全体集合(P = 全群)での比較値と、単一段階 Tukey の p 値
  final$比較値_全体  <- vapply(seq_len(ncol(prs)), function(b)
    nk_crit(k, eng$dfmat[prs[1, b], prs[2, b]]), numeric(1))

  # 列名は「有意差_○○」「調整p_○○」で統一する。出力側（Excel）はこの接頭辞を見て
  # 強調表示するため、名前を変える場合は highlight_cols() も併せて直すこと。
  final$有意差_Peritz <- allrej("Peritz")
  final$調整p_Peritz  <- maxp("p_Peritz")
  final$有意差_REGWQ  <- allrej("TW")      # REGWQ = Tukey-Welsch
  final$調整p_REGWQ   <- maxp("p_TW")
  final$有意差_NK     <- allrej("NK")      # Newman-Keuls
  final$調整p_NK      <- maxp("p_NK")

  final$参考p_Tukey  <- vapply(seq_len(ncol(prs)), function(b)
    p_range(eng$tmat[prs[1, b], prs[2, b]], k, eng$dfmat[prs[1, b], prs[2, b]], two_sided),
    numeric(1))

  # 結論（有意差・調整p）を「比較」の直後に置き、横スクロールせずに読めるようにする
  final <- final[, c("比較",
                     "有意差_Peritz", "調整p_Peritz",
                     "有意差_REGWQ",  "調整p_REGWQ",
                     "有意差_NK",     "調整p_NK",
                     "差", "統計量_t", "自由度", "比較値_全体", "参考p_Tukey")]

  list(subsets = res, pairs = final, alpha_p = alpha_p,
       label = eng$label, side = if (two_sided) "両側" else "片側")
}

## ==================== 7. Dunnett の逐次棄却検定（閉検定 : 対照群 vs 処理群） ====
#
#  対照群 0、処理群 1..m。部分集合 S ⊆ {1..m} ごとに
#     H_S : mu_i = mu_0 (i in S) を max_{i in S} |t_i| と Dunnett 臨界値で検定
#  H_i の棄却 = i を含む全ての S が棄却（閉検定）。等相関のときは
#  「大きい統計量から順に a=m, m-1, ... の比較値で判定し、最初の非有意で打ち切る」
#  という STAN2 の逐次手順と厳密に一致する。
#
dunnett_stepdown <- function(g, y, method = c("pooled", "welch", "rank"),
                             control = NULL, alpha = 0.05, two_sided = TRUE,
                             max_groups = 12) {
  method <- match.arg(method)
  g <- droplevels(factor(g)); lev <- levels(g); k <- length(lev)
  if (k < 2) stop("群が 2 未満です。")
  ctrl <- if (is.null(control) || !nzchar(as.character(control))) lev[1] else as.character(control)
  if (!ctrl %in% lev) stop(sprintf("対照群 '%s' がデータ中に存在しません。候補: %s",
                                   ctrl, paste(lev, collapse = ", ")))
  ci <- match(ctrl, lev); trt <- setdiff(seq_len(k), ci); m <- length(trt)
  if (m > max_groups) stop("処理群が多すぎます。")

  n <- as.integer(table(g)); mu <- as.numeric(tapply(y, g, mean))
  v  <- as.numeric(tapply(y, g, stats::var))
  s  <- split(y, g)

  tstat <- numeric(m); dfv <- numeric(m); dif <- numeric(m)
  if (method == "pooled") {
    dfe <- length(y) - k
    mse <- sum((n - 1) * v) / dfe
    for (a in seq_len(m)) {
      i <- trt[a]
      se <- sqrt(mse * (1 / n[i] + 1 / n[ci]))
      dif[a] <- mu[i] - mu[ci]; tstat[a] <- abs(dif[a]) / se; dfv[a] <- dfe
    }
    # rho_ij = sqrt( lambda_i * lambda_j ),  lambda_i = n_i / (n_i + n_0)
    lam <- n[trt] / (n[trt] + n[ci])
    R <- outer(sqrt(lam), sqrt(lam)); diag(R) <- 1
    dfset <- function(S) dfe
    label <- "M1 パラメトリック (併合分散 / Dunnett)"
  } else if (method == "welch") {
    v0 <- v[ci] / n[ci]
    for (a in seq_len(m)) {
      i <- trt[a]; vi <- v[i] / n[i]
      se <- sqrt(v0 + vi)
      dif[a] <- mu[i] - mu[ci]; tstat[a] <- abs(dif[a]) / se
      dfv[a] <- (v0 + vi)^2 / (v0^2 / (n[ci] - 1) + vi^2 / (n[i] - 1))
    }
    vi_all <- v[trt] / n[trt]
    R <- outer(seq_len(m), seq_len(m), Vectorize(function(a, b)
      v0 / sqrt((v0 + vi_all[a]) * (v0 + vi_all[b]))))
    diag(R) <- 1
    dfset <- function(S) min(dfv[S])   # 保守的に最小の Welch 自由度を用いる
    label <- "M2 非併合分散 (Welch 型 / Dunnett T3 系)"
  } else {
    for (a in seq_len(m)) {
      i <- trt[a]
      xi <- s[[i]]; x0 <- s[[ci]]
      ni <- length(xi); n0 <- length(x0); N <- ni + n0
      r <- rank(c(xi, x0)); Ri <- sum(r[seq_len(ni)])
      ER <- ni * (N + 1) / 2
      VR <- (ni * n0 / (N * (N - 1))) * (sum(r^2) - N * (N + 1)^2 / 4)
      dif[a] <- Ri - ER
      tstat[a] <- if (VR > 0) abs(Ri - ER) / sqrt(VR) else NA_real_
      dfv[a] <- Inf
    }
    lam <- n[trt] / (n[trt] + n[ci])
    R <- outer(sqrt(lam), sqrt(lam)); diag(R) <- 1
    dfset <- function(S) Inf
    label <- "M3 順位 (ノンパラメトリック / Steel 系)"
  }

  # --- 閉検定：全部分集合 S ⊆ {1..m}
  subs <- unlist(lapply(1:m, function(sz) utils::combn(m, sz, simplify = FALSE)),
                 recursive = FALSE)
  cache <- new.env(parent = emptyenv())
  crit_of <- function(S) {
    Rs <- R[S, S, drop = FALSE]
    kk <- paste0(paste(round(Rs[upper.tri(Rs)], 8), collapse = "_"), "|",
                 length(S), "|", signif(dfset(S), 10))
    if (!is.null(cache[[kk]])) return(cache[[kk]])
    val <- crit_dunnett(alpha, Rs, dfset(S), two_sided)
    cache[[kk]] <- val
    val
  }
  sub_tab <- data.frame(
    部分集合 = vapply(subs, function(S) paste(lev[trt[S]], collapse = ","), character(1)),
    サイズ   = vapply(subs, length, integer(1)),
    最大t    = NA_real_, 比較値 = NA_real_, 棄却 = NA, 局所p = NA_real_,
    stringsAsFactors = FALSE)
  for (a in seq_along(subs)) {
    S <- subs[[a]]
    tv <- tstat[S]; ok <- !is.na(tv)
    cv <- crit_of(S)
    sub_tab$最大t[a]  <- if (any(ok)) max(tv[ok]) else NA_real_
    sub_tab$比較値[a] <- cv
    sub_tab$棄却[a]   <- if (!any(ok) || is.na(cv)) NA else max(tv[ok]) >= cv
    # 局所 p 値：H_S を棄却できる最小の α = P(max_{j in S}|T_j| >= 観測された最大t)
    sub_tab$局所p[a]  <- if (!any(ok)) NA_real_ else
      p_dunnett(max(tv[ok]), R[S, S, drop = FALSE], dfset(S), two_sided)
  }

  containing <- lapply(seq_len(m), function(i)
    which(vapply(subs, function(S) i %in% S, logical(1))))

  dec <- vapply(seq_len(m), function(i) {
    vv <- sub_tab$棄却[containing[[i]]]
    if (any(is.na(vv))) NA else all(vv)
  }, logical(1))

  # 閉検定の調整済み p 値： 調整p(i) = max_{S ∋ i} 局所p(S)
  #   調整p <= α  <=>  有意差あり（検証スクリプト L 節で毎回照合）
  padj <- vapply(seq_len(m), function(i) {
    vv <- sub_tab$局所p[containing[[i]]]
    if (any(is.na(vv))) NA_real_ else min(1, max(vv))
  }, numeric(1))

  ord <- order(tstat, decreasing = TRUE, na.last = TRUE)
  step_no <- integer(m); step_no[ord] <- seq_len(m)

  pairs <- data.frame(
    比較     = paste0(lev[trt], " vs ", ctrl, "(対照)"),
    差       = dif,
    統計量_t = tstat,
    自由度   = dfv,
    ステップ = step_no,
    比較値   = vapply(seq_len(m), function(i) {
      # 逐次手順における当該ステップの比較値。
      # ステップ 1（最大統計量）は m 個すべてを含む集合、
      # ステップ s では「まだ棄却されていない m-s+1 個」の集合で判定する。
      S <- ord[step_no[i]:m]
      crit_of(sort(S))
    }, numeric(1)),
    有意差   = dec,
    # 逐次棄却（閉検定）の調整済み p 値。これを α と比べると「有意差」列と一致する。
    調整p    = padj,
    # 参考：単一段階 Dunnett（全 m 比較を一度に補正）の p 値。
    # 逐次棄却より保守的なので、調整p より大きくなる（＝有意差 TRUE でも 0.05 を超え得る）。
    参考p_単一段階 = vapply(seq_len(m), function(i)
      p_dunnett(tstat[i], R, dfset(seq_len(m)), two_sided), numeric(1)),
    stringsAsFactors = FALSE
  )
  pairs <- pairs[order(pairs$ステップ), ]
  # 結論（有意差・調整p）を「比較」の直後に置く
  pairs <- pairs[, c("比較", "有意差", "調整p", "ステップ",
                     "差", "統計量_t", "自由度", "比較値", "参考p_単一段階")]

  list(pairs = pairs, subsets = sub_tab, control = ctrl, corr = R,
       label = label, side = if (two_sided) "両側" else "片側")
}

## ================================================== 8. 出力ヘルパ ==========

# 強調対象の列（結論そのものに当たる列だけを対象にする）。
# 列名の接頭辞で判定するので、pairs 表の列名を変える場合はここも合わせる。
highlight_cols <- function(nms) which(grepl("^(有意差|調整p)", nms))

# Peritz の pairs 表から「出力する列」を選ぶ。
# 実務では Peritz の有意差と調整p だけを使うので、既定では REGWQ / Newman-Keuls の
# 列を出さない（内部では計算しており、--detail=TRUE で参考列として併記できる）。
peritz_pairs_out <- function(pairs, detail = FALSE) {
  drop <- c("有意差_REGWQ", "調整p_REGWQ", "有意差_NK", "調整p_NK")
  if (isTRUE(detail)) return(pairs)
  pairs[, setdiff(names(pairs), drop), drop = FALSE]
}

# 書き出し用に数値を丸める（生の 15 桁は読みにくい）。
# p 値は 1e-9 のような小さい値もあるので有効数字で、それ以外は小数点以下 digits 桁で。
export_round <- function(df, digits = CFG$digits) {
  for (j in seq_along(df)) {
    if (!is.numeric(df[[j]])) next
    df[[j]] <- if (grepl("(調整p|参考p|局所p|^p_|^alpha)", names(df)[j]))
      signif(df[[j]], 4) else round(df[[j]], digits)
  }
  df
}

# 結果ブックの書き出し。「有意差」「調整p」の列だけ色を変えて強調する。
#   ・見出し  : オレンジ濃色 + 白太字
#   ・データ  : オレンジ淡色 + 太字
#   ・有意な値: さらに赤の太字（有意差が TRUE、または 調整p <= alpha）
# それ以外の列は淡い青の見出しのみで、視線が結論列に向くようにする。
write_result_workbook <- function(sheets, path, alpha) {
  ox <- asNamespace("openxlsx")
  s_hdr      <- ox$createStyle(textDecoration = "bold", fgFill = "#DDEBF7",
                   border = "bottom", borderColour = "#9DB9D6", halign = "center")
  s_hdr_key  <- ox$createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#ED7D31",
                   border = "TopBottomLeftRight", borderColour = "#B85C1E", halign = "center")
  s_key      <- ox$createStyle(fgFill = "#FCE4D6", textDecoration = "bold", halign = "center",
                   border = "LeftRight", borderColour = "#F0B08A")
  s_key_sig  <- ox$createStyle(fgFill = "#FCE4D6", textDecoration = "bold", fontColour = "#C00000",
                   halign = "center", border = "LeftRight", borderColour = "#F0B08A")

  wb <- ox$createWorkbook()
  for (nm in names(sheets)) {
    df <- export_round(sheets[[nm]])
    sn <- substr(gsub("[][*/\\\\?:]", "_", nm), 1, 31)
    ox$addWorksheet(wb, sn)
    ox$writeData(wb, sn, df, headerStyle = s_hdr)
    # 見出し行と 1 列目（比較）を固定して、横に見ても対応が分かるようにする
    ox$freezePane(wb, sn, firstActiveRow = 2, firstActiveCol = 2)
    ox$setColWidths(wb, sn, cols = seq_along(df), widths = "auto")

    key <- highlight_cols(names(df))
    nr  <- nrow(df)
    if (length(key) && nr > 0L) {
      ox$addStyle(wb, sn, s_hdr_key, rows = 1L, cols = key, gridExpand = TRUE)
      ox$addStyle(wb, sn, s_key, rows = 2L:(nr + 1L), cols = key, gridExpand = TRUE)
      # 有意な行だけ赤太字にする（列ごとに条件が違うので 1 列ずつ処理する）
      for (cj in key) {
        v <- df[[cj]]
        hit <- if (is.logical(v)) which(!is.na(v) & v)
               else if (is.numeric(v)) which(!is.na(v) & v <= alpha)
               else which(!is.na(v) & as.character(v) %in% c("あり", "TRUE"))
        if (length(hit))
          ox$addStyle(wb, sn, s_key_sig, rows = hit + 1L, cols = cj, gridExpand = TRUE)
      }
    }
  }
  ox$saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

sig_letters_note <- function() {
  paste0("判定は FWER = ", CFG$alpha, " のもとでの閉検定（ステップダウン）による。")
}

pretty_pairs_peritz <- function(pt, detail = as_flag(CFG$detail)) {
  d <- pt$pairs
  out <- data.frame(
    比較 = d$比較,
    `[有意差]` = yesno(d$有意差_Peritz),
    `[調整p]` = fmt_p(d$調整p_Peritz),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if (isTRUE(detail)) {
    out$`REGWQ 有意差` <- yesno(d$有意差_REGWQ)
    out$`REGWQ 調整p`  <- fmt_p(d$調整p_REGWQ)
    out$`NK 有意差`    <- yesno(d$有意差_NK)
    out$`NK 調整p`     <- fmt_p(d$調整p_NK)
  }
  out$差            <- round(d$差, CFG$digits)
  out$`統計量t`     <- round(d$統計量_t, CFG$digits)
  out$自由度        <- ifelse(is.infinite(d$自由度), "Inf", round(d$自由度, 2))
  out$`比較値(全群)` <- round(d$比較値_全体, CFG$digits)
  out$`参考p(Tukey)` <- fmt_p(d$参考p_Tukey)
  out
}

pretty_pairs_dunnett <- function(dt) {
  d <- dt$pairs
  data.frame(
    比較 = d$比較,
    `[有意差]` = yesno(d$有意差),
    `[調整p]` = fmt_p(d$調整p),
    ステップ = d$ステップ,
    差 = round(d$差, CFG$digits),
    `統計量t` = round(d$統計量_t, CFG$digits),
    自由度 = ifelse(is.infinite(d$自由度), "Inf", round(d$自由度, 2)),
    比較値 = round(d$比較値, CFG$digits),
    `参考p(単一段階)` = fmt_p(d$参考p_単一段階),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

## ======================================== 9. 1 測定項目ぶんの解析 =========
#
# 「群列 ＋ 複数の値列」の入力では、値列ごとに独立して多重比較を行う。
# その 1 列ぶんをここで完結させる（印字はしない。表だけを返す）。
analyze_variable <- function(g, y, cfg) {
  notes <- character(0)
  bad <- is.na(y) | is.na(g)
  g <- droplevels(factor(g)[!bad]); y <- as.numeric(y)[!bad]

  small <- names(which(table(g) < 2))
  if (length(small)) {
    notes <- c(notes, paste0("n<2 のため除外: ", paste(small, collapse = ", ")))
    keep <- g %in% setdiff(levels(g), small)
    g <- droplevels(g[keep]); y <- y[keep]
  }
  lev <- levels(g); k <- length(lev)
  if (k < 2)
    return(list(ok = FALSE, k = k, n = length(y),
                status = "有効な群が 2 未満（解析不可）", notes = notes))
  if (k > cfg$max_groups)
    return(list(ok = FALSE, k = k, n = length(y),
                status = sprintf("群数 %d が上限 %d を超過", k, cfg$max_groups),
                notes = notes))

  ctrl_req <- if (is.null(cfg$control) || !nzchar(as.character(cfg$control)))
    lev[1] else as.character(cfg$control)
  ctrl <- if (ctrl_req %in% lev) ctrl_req else NA_character_
  if (is.na(ctrl))
    notes <- c(notes, sprintf("対照群 '%s' が無いため Dunnett は省略", ctrl_req))

  engines <- list(pooled = engine_pooled(g, y),
                  welch  = engine_welch(g, y),
                  rank   = engine_rank(g, y))
  side_name <- c("両側", "片側")

  peritz <- list(); dunnett <- list()
  for (mi in names(engines)) for (si in 1:2) {
    ts <- (si == 1); nm <- paste0(mi, "_", side_name[si])
    pt <- try(peritz_test(engines[[mi]], cfg$alpha, two_sided = ts,
                          max_groups = cfg$max_groups), silent = TRUE)
    if (inherits(pt, "try-error"))
      notes <- c(notes, paste0("Peritz[", nm, "] 失敗: ",
                               conditionMessage(attr(pt, "condition"))))
    else peritz[[nm]] <- pt
    if (!is.na(ctrl)) {
      dt <- try(dunnett_stepdown(g, y, method = mi, control = ctrl, alpha = cfg$alpha,
                                 two_sided = ts, max_groups = cfg$max_groups), silent = TRUE)
      if (inherits(dt, "try-error"))
        notes <- c(notes, paste0("Dunnett[", nm, "] 失敗: ",
                                 conditionMessage(attr(dt, "condition"))))
      else dunnett[[nm]] <- dt
    }
  }

  list(ok = TRUE, k = k, n = length(y), levels = lev, ctrl = ctrl,
       status = "正常", notes = notes,
       desc = describe_groups(g, y), variance = variance_tests(g, y),
       normality = normality_tests(g, y), omnibus = omnibus_tests(g, y),
       peritz = peritz, dunnett = dunnett, labels = vapply(engines, `[[`, character(1), "label"))
}

# 1 測定項目ぶんの結果をコンソールへ
print_variable_report <- function(r) {
  if (!isTRUE(r$ok)) {
    msg("  [スキップ] ", r$status)
    for (nt in r$notes) msg("    - ", nt)
    return(invisible(NULL))
  }
  msg("群数 = ", r$k, " / 有効 n = ", r$n,
      if (!is.na(r$ctrl)) paste0(" / 対照群 = ", r$ctrl) else " / 対照群なし")
  for (nt in r$notes) msg("  [注意] ", nt)

  rule("1. 記述統計", "-"); print_df(r$desc)

  rule("2. 等分散性の検定", "-")
  vtab <- r$variance$table
  vtab$p値 <- fmt_p(vtab$p値); vtab$統計量 <- round(as.numeric(vtab$統計量), CFG$digits)
  print_df(vtab)
  msg("\n  ※ 以降の多重比較は、この等分散性の判定に依らず 3 法すべてを出力します。")

  rule("3. 正規性の検定 (Shapiro-Wilk・参考)", "-")
  nt2 <- r$normality; nt2$p値 <- fmt_p(nt2$p値); nt2$W <- round(nt2$W, CFG$digits)
  print_df(nt2)

  rule("4. 全体（オムニバス）検定・参考", "-")
  ot2 <- r$omnibus; ot2$p値 <- fmt_p(ot2$p値); ot2$統計量 <- round(ot2$統計量, CFG$digits)
  print_df(ot2)

  rule("5. Peritz の検定（ステップダウン・全対比較）", "-")
  for (nm in names(r$peritz)) {
    p <- r$peritz[[nm]]
    msg("\n■ ", p$label, "  【", p$side, "】")
    print_df(pretty_pairs_peritz(p))
  }

  rule("6. Dunnett の逐次棄却検定（ステップダウン・対照群との比較）", "-")
  if (length(r$dunnett) == 0L) msg("  (対照群が特定できないため省略)")
  for (nm in names(r$dunnett)) {
    d <- r$dunnett[[nm]]
    msg("\n■ ", d$label, "  【", d$side, "】")
    print_df(pretty_pairs_dunnett(d))
  }
  invisible(NULL)
}

## ======================== 10. 1 ファイルぶんの解析と書き出し ===============

# 1 ファイルぶんの解析と書き出し。tag は出力ファイル名に入れる識別子。
run_for_file <- function(dat, outdir, stamp, tag = "") {
  vars <- dat$vars
  multi <- length(vars) > 1L

  msg("\n入力ファイル : ", dat$file)
  if (!is.na(dat$sheet %||% NA)) msg("シート       : ", dat$sheet)
  msg("レイアウト   : ", dat$layout)
  msg("解析単位     : ", length(vars), " 項目",
      if (multi) "（値の列ごとに独立して多重比較を実施）" else "")
  if (multi) msg("  項目: ", paste(vapply(vars, `[[`, character(1), "name"), collapse = ", "))
  msg("有意水準     : α = ", CFG$alpha, " (FWER)")
  msg("対照群       : ",
      if (is.null(CFG$control) || !nzchar(as.character(CFG$control)))
        "(各項目の第 1 群)" else as.character(CFG$control),
      "  （--control= で変更可）")

  ## ---- 項目ごとに解析（ここが「全ての列で多重比較を行う」本体）
  results <- vector("list", length(vars))
  names(results) <- make.unique(vapply(vars, `[[`, character(1), "name"))
  for (a in seq_along(vars)) {
    v <- vars[[a]]
    if (multi)
      rule(sprintf("【項目 %d/%d】 %s", a, length(vars), names(results)[a]), "=")
    results[[a]] <- analyze_variable(v$group, v$value, CFG)
    print_variable_report(results[[a]])
  }
  ok_any <- any(vapply(results, function(r) isTRUE(r$ok), logical(1)))
  if (!ok_any) {
    msg("\n[警告] このファイルには解析可能な項目がありませんでした。")
    return(invisible(NULL))
  }

  rule("注記", "-")
  if (multi)
    msg("・各項目（値の列）ごとに独立した多重比較を行っています。項目間の多重性は補正していません。")
  msg("・", sig_letters_note())
  msg("・【調整p】は閉検定の多重性調整済み p 値です。調整p ≤ α と『有意差あり』は必ず一致します。")
  msg("  判定の根拠として読むのはこの列です。")
  msg("・【参考p】は単一段階手法（Tukey / Dunnett）の p 値で、別の手続きの値です。")
  msg("  ステップダウンの方が検出力が高いため、参考p > α でも有意差あり になり得ます")
  msg("  （これは誤りではなく、逐次棄却型を使う理由そのものです）。")
  msg("・【片側】は |t| を片側水準の比較値と照合します")
  msg("  （差の向きは『差』列の符号で確認してください）。論文報告には【両側】を推奨します。")
  msg("・M2 は併合分散を使わず対ごとの Welch 自由度、M3 は対ごとの順位に基づきます。")
  if (!as_flag(CFG$detail))
    msg("・--detail=TRUE を付けると、参考の REGWQ / Newman-Keuls の列と、",
        "部分集合ごとの\n  中間結果（Psub_ / Dsub_ シート）も出力します。")

  ## ---- 出力ファイル（outdir は main() で確定済み：Input と同じ階層の Output）
  # 項目が複数あってもシート数は増やさず、各表の先頭に「項目」列を付けて縦に積む。
  # （項目ごとにシートを増やすと 28 × 項目数 になって扱えなくなるため）
  stack_by_var <- function(extract) {
    parts <- list()
    for (a in seq_along(results)) {
      r <- results[[a]]
      if (!isTRUE(r$ok)) next
      d <- extract(r)
      if (is.null(d) || nrow(d) == 0L) next
      parts[[length(parts) + 1L]] <-
        if (multi) cbind(項目 = names(results)[a], d, stringsAsFactors = FALSE) else d
    }
    if (length(parts) == 0L) NULL else do.call(rbind, parts)
  }
  keys <- unique(unlist(lapply(results, function(r)
    if (isTRUE(r$ok)) union(names(r$peritz), names(r$dunnett)) else NULL)))

  sheets <- list()
  sheets[["00_解析一覧"]] <- do.call(rbind, lapply(seq_along(results), function(a) {
    r <- results[[a]]
    data.frame(項目 = names(results)[a], 群数 = r$k %||% NA, 有効n = r$n %||% NA,
               対照群 = if (isTRUE(r$ok)) (r$ctrl %||% NA) else NA_character_,
               状態 = r$status,
               備考 = if (length(r$notes)) paste(r$notes, collapse = " / ") else "",
               stringsAsFactors = FALSE)
  }))
  sheets[["01_記述統計"]]     <- stack_by_var(function(r) r$desc)
  sheets[["02_等分散性検定"]] <- stack_by_var(function(r) r$variance$table)
  sheets[["03_正規性検定"]]   <- stack_by_var(function(r) r$normality)
  sheets[["04_全体検定"]]     <- stack_by_var(function(r) r$omnibus)

  detail <- as_flag(CFG$detail)
  for (nm in keys)
    sheets[[paste0("P_", nm)]] <- stack_by_var(function(r)
      peritz_pairs_out(r$peritz[[nm]]$pairs, detail))
  for (nm in keys)
    sheets[[paste0("D_", nm)]] <- stack_by_var(function(r) r$dunnett[[nm]]$pairs)

  # 部分集合ごとの中間結果は既定では出さない（--detail=TRUE のときだけ）
  if (detail) {
    for (nm in keys)
      sheets[[paste0("Psub_", nm)]] <- stack_by_var(function(r) r$peritz[[nm]]$subsets)
    for (nm in keys)
      sheets[[paste0("Dsub_", nm)]] <- stack_by_var(function(r) r$dunnett[[nm]]$subsets)
  }
  sheets <- Filter(function(d) !is.null(d) && nrow(d) > 0L, sheets)

  # 選んだファイルが複数のときに上書きし合わないよう、名前に入力名を入れる
  suffix <- if (nzchar(tag)) paste0(tag, "_", stamp) else stamp

  # CSV
  csvdir <- file.path(outdir, paste0("csv_", suffix))
  dir.create(csvdir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(sheets)) {
    f <- file.path(csvdir, paste0(nm, ".csv"))
    write_csv_bom(export_round(sheets[[nm]]), f)
  }
  msg("\nCSV 出力  : ", normalizePath(csvdir, winslash = "/", mustWork = FALSE))

  # Excel（結論に当たる「有意差」「調整p」列だけを色分けして強調する）
  xlsx <- NA_character_
  if (HAS_OPENXLSX) {
    xlsx <- file.path(outdir, paste0("multiple_comparison_", suffix, ".xlsx"))
    write_result_workbook(sheets, xlsx, CFG$alpha)
    msg("Excel 出力: ", normalizePath(xlsx, winslash = "/", mustWork = FALSE))
    msg("  → 『有意差』『調整p』の列だけをオレンジ系で強調し、有意な行は赤太字にしています。")
  } else {
    msg("Excel 出力: openxlsx が無いためスキップしました（CSV は出力済み）。")
  }

  invisible(list(file = dat$file, sheet = dat$sheet, layout = dat$layout,
                 variables = names(results), results = results, sheets = sheets,
                 outdir = outdir, xlsx = xlsx, csvdir = csvdir))
}

## ====================================================== 11. メイン処理 =====

# 出力ファイル名に使えるよう、入力ファイル名を安全な文字列にする
safe_tag <- function(path) {
  s <- tools::file_path_sans_ext(basename(path))
  # 「許す文字を列挙」ではなく「ファイル名に使えない文字だけを置換」する。
  # 許可リスト方式は locale によって [:alnum:] の範囲が変わり、日本語を含む名前で
  # 正規表現自体が不正になることがある（実際にエラーを出した）。
  s <- gsub("[\\\\/:*?\"<>|[:space:]]+", "_", s)
  s <- gsub("_+", "_", s)
  s <- gsub("^_|_$", "", s)
  substr(if (nzchar(s)) s else "data", 1, 40)
}

main <- function() {

  rule("平均値の多重比較：Peritz 検定 と Dunnett 逐次棄却検定", "=")
  msg("実行日時 : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  msg("R        : ", R.version.string)
  msg("依存      : mvtnorm=", HAS_MVTNORM, " / readxl=", HAS_READXL,
      " / openxlsx=", HAS_OPENXLSX)
  if (!HAS_MVTNORM)
    msg("  * mvtnorm が無いため Dunnett 臨界値は等相関近似（数値積分）で計算します。")

  ## ---- 解析するファイルを使用者に選ばせる
  files <- resolve_input_files(CFG)
  use_demo <- length(files) == 0L
  if (use_demo)
    msg("\nInput フォルダに解析可能なファイルが無いため、内蔵デモデータで実行します。")

  outdir <- resolve_outdir(CFG, if (use_demo) NULL else files[1])
  msg("\n出力先       : ", outdir, "  （--outdir= で変更可）")
  if (!use_demo) {
    msg("解析対象     : ", length(files), " ファイル")
    for (f in files) msg("  - ", basename(f))
  }
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

  out <- list()
  for (a in seq_along(if (use_demo) 1L else files)) {
    if (use_demo) {
      dat <- demo_data(); tag <- "demo"
    } else {
      rule(sprintf("《ファイル %d/%d》 %s", a, length(files), basename(files[a])), "=")
      dat <- try(load_data(CFG, files[a]), silent = TRUE)
      if (inherits(dat, "try-error")) {
        msg("[警告] 読み込みに失敗したため飛ばします: ",
            conditionMessage(attr(dat, "condition")))
        next
      }
      tag <- safe_tag(files[a])
    }
    r <- try(run_for_file(dat, outdir, stamp, tag), silent = TRUE)
    if (inherits(r, "try-error")) {
      msg("[警告] 解析に失敗したため飛ばします: ", conditionMessage(attr(r, "condition")))
      next
    }
    if (!is.null(r)) out[[tag]] <- r
  }
  if (length(out) == 0L) stop("解析できたファイルがありませんでした。")

  rule("完了", "=")
  msg("解析したファイル: ", length(out), " 件 → ", outdir)
  invisible(out)
}

if (sys.nframe() == 0L || identical(environment(), globalenv())) {
  .RESULT <- try(main(), silent = TRUE)
  if (inherits(.RESULT, "try-error")) {
    message("\n[エラー] ", conditionMessage(attr(.RESULT, "condition")))
    quit(status = 1, save = "no")
  }
}
