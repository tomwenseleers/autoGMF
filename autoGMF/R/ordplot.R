# Internal helper: Okabe-Ito colorblind-safe discrete palette
.gmf_palette <- function(n) {
  base_cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
                 "#E69F00", "#56B4E9", "#000000", "#7F7F7F")
  if (n <= length(base_cols)) return(base_cols[seq_len(n)])
  grDevices::colorRampPalette(base_cols[1:6])(n)
}

# Internal helper: 2D normal confidence ellipse coordinates per group (zero extra deps)
.gmf_ellipse_df <- function(df, prob = 0.95, npoints = 100L) {
  r <- sqrt(stats::qchisq(prob, df = 2))
  th <- seq(0, 2 * pi, length.out = npoints)
  unit_circle <- rbind(cos(th), sin(th))
  grps <- levels(df$group)
  out <- lapply(grps, function(g) {
    sub <- df[df$group == g, c("x", "y"), drop = FALSE]
    if (nrow(sub) < 3L) return(NULL)
    S <- stats::cov(sub)
    if (any(!is.finite(S))) return(NULL)
    eg <- eigen(S, symmetric = TRUE)
    vals <- pmax(eg$values, 0)
    if (sum(vals) <= 0) return(NULL)
    A <- eg$vectors %*% diag(sqrt(vals), 2L, 2L)
    pts <- sweep(t(A %*% (r * unit_circle)), 2L, colMeans(sub), "+")
    data.frame(x = pts[, 1L], y = pts[, 2L], group = factor(g, levels = grps))
  })
  out <- Filter(Negate(is.null), out)
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Internal helper: convex hulls per group
.gmf_hull_df <- function(df) {
  grps <- levels(df$group)
  out <- lapply(grps, function(g) {
    sub <- df[df$group == g, c("x", "y"), drop = FALSE]
    if (nrow(sub) < 3L) return(NULL)
    idx <- grDevices::chull(sub$x, sub$y)
    data.frame(x = sub$x[idx], y = sub$y[idx], group = factor(g, levels = grps))
  })
  out <- Filter(Negate(is.null), out)
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Internal helper: orthogonal principal axes from U V^T without forming n x p
.gmf_principal_axes <- function(U, V, clr = FALSE) {
  U <- as.matrix(U); V <- as.matrix(V)
  k <- ncol(U)
  if (clr && ncol(V) > 0L) {
    V <- sweep(V, 2L, colMeans(V), "-")
  }
  if (k == 0L) return(list(U = U, V = V, d = numeric(0L), pct = numeric(0L)))
  qU <- qr(U); qV <- qr(V)
  RU <- qr.R(qU); RV <- qr.R(qV)
  sv <- svd(RU %*% t(RV))
  U_ord <- qr.Q(qU) %*% sv$u
  V_ord <- qr.Q(qV) %*% sv$v
  # Deterministic sign convention: largest magnitude loading entry positive
  for (j in seq_len(length(sv$d))) {
    idx <- which.max(abs(V_ord[, j]))
    if (length(idx) && V_ord[idx, j] < 0) {
      U_ord[, j] <- -U_ord[, j]
      V_ord[, j] <- -V_ord[, j]
    }
  }
  d2 <- sv$d^2
  pct <- if (sum(d2) > 0) 100 * d2 / sum(d2) else rep(0, length(d2))
  list(U = U_ord, V = V_ord, d = sv$d, pct = pct)
}

#' Publication-Quality Ordination Plots
#'
#' Generic function for \pkg{ggplot2}-based ordination biplots, triplots,
#' discriminant plots, and rank-selection scree diagnostics inspired by
#' \pkg{ggord} without requiring external ordination plotting dependencies.
#'
#' @param x A fitted ordination object (e.g. \code{autoGMF}).
#' @param ... Additional arguments passed to methods.
#' @return A \code{ggplot2} object.
#' @example examples/ordplot.R
#' @export
ordplot <- function(x, ...) UseMethod("ordplot")

#' Ordination Biplot and Rank-Selection Plot for \code{autoGMF}
#'
#' Produces a \pkg{ggplot2} biplot, sample score plot, or component scree
#' diagnostic from a fitted \code{\link{gmf}} object. General
#' (potentially non-orthogonal) factors \code{U, V} are rotated via a thin
#' \eqn{k \times k} SVD into principal orthogonal ordination axes ordered by
#' signal share; setting \code{clr = TRUE} (default automatically when
#' \code{row_intercept = TRUE} and \code{family$link == "log"}) centres
#' loadings to the exact Aitchison CLR gauge before plotting.
#'
#' @param x A fitted \code{autoGMF} object.
#' @param axes Integer vector of length 2 giving the principal axes to plot
#'   (default \code{c(1L, 2L)}). When \code{x$k == 1L}, plots a 1-D score strip.
#' @param type One of \code{"biplot"} (sample scores + top loading arrows),
#'   \code{"scores"} (sample scores only), or \code{"scree"} (component
#'   singular values / Fisher-information signal share).
#' @param groups Optional factor or vector of length \code{nrow(x$U)} giving
#'   sample group labels for colour, confidence ellipses, hulls, or spiders.
#' @param scaling Biplot scaling: \code{"symmetric"} (\eqn{U \Sigma^{1/2}},
#'   \eqn{V \Sigma^{1/2}}), \code{"sites"} (\eqn{U \Sigma}, \eqn{V}), or
#'   \code{"species"} (\eqn{U}, \eqn{V \Sigma}).
#' @param top_loadings Integer number of strongest loading vectors to display
#'   on biplots (default \code{12L}; set \code{0L} to omit vectors).
#' @param select_loadings How to choose the \code{top_loadings} arrows:
#'   \code{"magnitude"} selects the largest Euclidean norms in the 2-D plane,
#'   whereas \code{"extremes"} balances selection across all angular sectors so
#'   biplot arrows span every direction of the ordination.
#' @param clr Logical; if \code{TRUE}, plot CLR-centred log-ratio loadings
#'   (\eqn{\sum_j \tilde{v}_{jd} = 0}). Defaults to \code{TRUE} for log-link
#'   models fitted with \code{row_intercept = TRUE}.
#' @param shrink Logical; plot optimally shrunk factors when available.
#' @param vec_ext Positive numeric arrow-length scale factor relative to the
#'   sample score cloud (default \code{0.82}).
#' @param ellipse Logical; draw normal confidence ellipses per group
#'   (default \code{!is.null(groups)}).
#' @param ellipse_prob Confidence level for group ellipses (default \code{0.95}).
#' @param hull Logical; draw convex hulls around groups.
#' @param spider Logical; connect each sample point to its group centroid.
#' @param point_size Numeric point size (default \code{2.3}).
#' @param point_alpha Point transparency in \code{(0, 1]} (default \code{0.82}).
#' @param label_size Text size for loading arrow labels (default \code{3.0}).
#' @param palette Optional character vector of colours for \code{groups}.
#' @param repel Logical; use \pkg{ggrepel} for non-overlapping vector labels
#'   when installed (default \code{TRUE}).
#' @param title,subtitle Optional plot title and subtitle.
#' @param ... Unused; reserved for S3 compatibility.
#' @return A \code{ggplot2} object that can be further customised with standard
#'   \pkg{ggplot2} layers and themes.
#' @seealso \code{\link{gmf}}, \code{\link{clr_loadings}},
#'   \code{\link{fitted_compositions}}
#' @example examples/ordplot.autoGMF.R
#' @export
ordplot.autoGMF <- function(
    x, axes = c(1L, 2L), type = c("biplot", "scores", "scree"),
    groups = NULL, scaling = c("symmetric", "sites", "species"),
    top_loadings = 12L, select_loadings = c("magnitude", "extremes"),
    clr = isTRUE(x$row_intercept) && identical(x$family$link, "log"),
    shrink = FALSE, vec_ext = 0.82,
    ellipse = !is.null(groups), ellipse_prob = 0.95,
    hull = FALSE, spider = FALSE,
    point_size = 2.3, point_alpha = 0.82, label_size = 3.0,
    palette = NULL, repel = TRUE,
    title = NULL, subtitle = NULL, ...) {

  type <- match.arg(type)
  scaling <- match.arg(scaling)
  select_loadings <- match.arg(select_loadings)
  if (x$k < 1L) stop("Cannot plot ordination: fitted rank k = 0.")

  U_raw <- if (isTRUE(shrink) && !is.null(x$shrunken)) x$shrunken$U else x$U
  V_raw <- if (isTRUE(shrink) && !is.null(x$shrunken)) x$shrunken$V else x$V
  pa <- .gmf_principal_axes(U_raw, V_raw, clr = clr)

  # --- Scree / rank-selection diagnostic ---
  if (type == "scree") {
    d_df <- data.frame(
      Component = seq_along(pa$d),
      Strength = pa$d,
      Share = pa$pct
    )
    p <- ggplot2::ggplot(d_df, ggplot2::aes(x = .data$Component, y = .data$Strength)) +
      ggplot2::geom_col(fill = "#0072B2", alpha = 0.82, width = 0.65) +
      ggplot2::geom_point(color = "#0B1F3A", size = 2.4) +
      ggplot2::geom_line(color = "#0B1F3A", linewidth = 0.6) +
      ggplot2::scale_x_continuous(breaks = d_df$Component) +
      ggplot2::labs(
        x = "Principal latent axis",
        y = "Latent singular value",
        title = if (is.null(title)) sprintf("autoGMF scree (selected rank k = %d)", x$k) else title,
        subtitle = if (is.null(subtitle)) sprintf("%s (%s link) | ic = %s", x$family$family, x$family$link, x$criterion) else subtitle
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
    return(p)
  }

  # Handle 1-D rank cleanly
  if (x$k == 1L) {
    sc1 <- pa$U[, 1L] * pa$d[1L]
    df1 <- data.frame(x = sc1, y = seq_along(sc1))
    if (!is.null(groups)) {
      stopifnot(length(groups) == nrow(df1))
      df1$group <- as.factor(groups)
      cols <- if (is.null(palette)) .gmf_palette(nlevels(df1$group)) else palette
      p <- ggplot2::ggplot(df1, ggplot2::aes(x = .data$x, y = .data$group, color = .data$group)) +
        ggplot2::geom_jitter(height = 0.15, size = point_size, alpha = point_alpha) +
        ggplot2::scale_color_manual(values = cols) +
        ggplot2::labs(x = "Axis 1 (100%)", y = NULL, color = NULL,
                      title = title, subtitle = subtitle) +
        ggplot2::theme_minimal(base_size = 11)
    } else {
      p <- ggplot2::ggplot(df1, ggplot2::aes(x = .data$x, y = 0)) +
        ggplot2::geom_jitter(height = 0.12, color = "#0072B2", size = point_size, alpha = point_alpha) +
        ggplot2::labs(x = "Axis 1 (100%)", y = NULL, title = title, subtitle = subtitle) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
    }
    return(p)
  }

  axes <- as.integer(axes)
  if (length(axes) != 2L || anyNA(axes) || any(axes < 1L) || any(axes > x$k)) {
    stop(sprintf("axes must be 2 integers between 1 and k = %d.", x$k))
  }
  a1 <- axes[1L]; a2 <- axes[2L]

  # Biplot scaling
  u_pow <- switch(scaling, symmetric = 0.5, sites = 1.0, species = 0.0)
  v_pow <- 1.0 - u_pow
  scores_xy <- cbind(pa$U[, a1] * (pa$d[a1]^u_pow),
                     pa$U[, a2] * (pa$d[a2]^u_pow))
  loads_xy  <- cbind(pa$V[, a1] * (pa$d[a1]^v_pow),
                     pa$V[, a2] * (pa$d[a2]^v_pow))

  df_pts <- data.frame(x = scores_xy[, 1L], y = scores_xy[, 2L])
  if (!is.null(groups)) {
    stopifnot(length(groups) == nrow(df_pts))
    df_pts$group <- as.factor(groups)
    cols <- if (is.null(palette)) .gmf_palette(nlevels(df_pts$group)) else palette
  }

  xlab <- sprintf("Axis %d (%.1f%%)", a1, pa$pct[a1])
  ylab <- sprintf("Axis %d (%.1f%%)", a2, pa$pct[a2])
  if (is.null(subtitle)) {
    mode_tag <- if (clr) "CLR compositional" else paste0(x$family$family, "/", x$family$link)
    subtitle <- sprintf("gmf (%s, k = %d, ic = %s)", mode_tag, x$k, x$criterion)
  }

  p <- ggplot2::ggplot(df_pts, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.45) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.45)

  if (!is.null(groups)) {
    if (isTRUE(ellipse)) {
      ell <- .gmf_ellipse_df(df_pts, prob = ellipse_prob)
      if (!is.null(ell)) {
        p <- p + ggplot2::geom_polygon(
          data = ell,
          ggplot2::aes(x = .data$x, y = .data$y, fill = .data$group, color = .data$group),
          alpha = 0.14, linewidth = 0.65, inherit.aes = FALSE
        )
      }
    }
    if (isTRUE(hull)) {
      hl <- .gmf_hull_df(df_pts)
      if (!is.null(hl)) {
        p <- p + ggplot2::geom_polygon(
          data = hl,
          ggplot2::aes(x = .data$x, y = .data$y, fill = .data$group, color = .data$group),
          alpha = 0.10, linewidth = 0.55, linetype = "dotted", inherit.aes = FALSE
        )
      }
    }
    if (isTRUE(spider)) {
      cen <- stats::aggregate(cbind(x, y) ~ group, data = df_pts, FUN = mean)
      sp_df <- merge(df_pts, cen, by = "group", suffixes = c("", "_cen"))
      p <- p + ggplot2::geom_segment(
        data = sp_df,
        ggplot2::aes(x = .data$x_cen, y = .data$y_cen, xend = .data$x, yend = .data$y, color = .data$group),
        alpha = 0.35, linewidth = 0.4, inherit.aes = FALSE
      )
    }
    p <- p +
      ggplot2::geom_point(ggplot2::aes(color = .data$group), size = point_size, alpha = point_alpha) +
      ggplot2::scale_color_manual(values = cols) +
      ggplot2::scale_fill_manual(values = cols)
  } else {
    p <- p + ggplot2::geom_point(color = "#0072B2", size = point_size, alpha = point_alpha)
  }

  # Loading vectors on biplot
  if (type == "biplot" && is.numeric(top_loadings) && top_loadings > 0L) {
    v_norm <- sqrt(rowSums(loads_xy^2))
    pos_idx <- which(v_norm > 0)
    if (length(pos_idx) > 0L) {
      m_keep <- min(as.integer(top_loadings), length(pos_idx))
      if (select_loadings == "extremes" && length(pos_idx) > m_keep) {
        ang <- atan2(loads_xy[pos_idx, 2L], loads_xy[pos_idx, 1L])
        n_sec <- min(6L, m_keep)
        sec <- cut(ang, breaks = seq(-pi, pi, length.out = n_sec + 1L),
                   include.lowest = TRUE, labels = FALSE)
        per_sec <- ceiling(m_keep / n_sec)
        picked <- unlist(lapply(seq_len(n_sec), function(s) {
          cand <- pos_idx[sec == s]
          if (!length(cand)) return(integer(0L))
          cand[order(v_norm[cand], decreasing = TRUE)[seq_len(min(per_sec, length(cand)))]]
        }))
        keep <- unique(picked)
        if (length(keep) > m_keep) keep <- keep[order(v_norm[keep], decreasing = TRUE)[seq_len(m_keep)]]
        if (length(keep) < m_keep) {
          rem <- setdiff(pos_idx[order(v_norm[pos_idx], decreasing = TRUE)], keep)
          keep <- c(keep, rem[seq_len(m_keep - length(keep))])
        }
      } else {
        keep <- pos_idx[order(v_norm[pos_idx], decreasing = TRUE)[seq_len(m_keep)]]
      }
      v_sub <- loads_xy[keep, , drop = FALSE]
      max_pt <- max(abs(scores_xy), na.rm = TRUE)
      max_v  <- max(abs(v_sub), na.rm = TRUE)
      mult <- if (max_v > 0 && max_pt > 0) vec_ext * max_pt / max_v else 1
      v_names <- rownames(x$V)
      if (is.null(v_names)) v_names <- paste0("V", seq_len(nrow(x$V)))
      df_vec <- data.frame(
        xend = v_sub[, 1L] * mult,
        yend = v_sub[, 2L] * mult,
        lx   = v_sub[, 1L] * mult * 1.08,
        ly   = v_sub[, 2L] * mult * 1.08,
        label = v_names[keep],
        stringsAsFactors = FALSE
      )
      p <- p + ggplot2::geom_segment(
        data = df_vec,
        ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
        arrow = ggplot2::arrow(length = grid::unit(0.18, "cm"), type = "closed"),
        color = "#334155", linewidth = 0.52, alpha = 0.85, inherit.aes = FALSE
      )
      if (isTRUE(repel) && requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data = df_vec,
          ggplot2::aes(x = .data$xend, y = .data$yend, label = .data$label),
          color = "#1E293B", size = label_size, fontface = "italic",
          max.overlaps = 30L, segment.alpha = 0.35, inherit.aes = FALSE
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = df_vec,
          ggplot2::aes(x = .data$lx, y = .data$ly, label = .data$label),
          color = "#1E293B", size = label_size, fontface = "italic",
          inherit.aes = FALSE
        )
      }
    }
  }

  p +
    ggplot2::labs(x = xlab, y = ylab, color = NULL, fill = NULL,
                  title = title, subtitle = subtitle) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "right",
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "#475569", size = 9.5)
    )
}

#' Plot a Fitted \code{autoGMF} Model
#'
#' Convenience S3 \code{plot()} method forwarding directly to
#' \code{\link{ordplot.autoGMF}}.
#'
#' @param x A fitted \code{autoGMF} object.
#' @param ... Arguments passed to \code{\link{ordplot.autoGMF}}.
#' @return A \code{ggplot2} object.
#' @example examples/plot.autoGMF.R
#' @export
plot.autoGMF <- function(x, ...) {
  ordplot.autoGMF(x, ...)
}

#' @rdname ordplot.autoGMF
#' @param object A fitted \code{autoGMF} object.
#' @exportS3Method ggplot2::autoplot
autoplot.autoGMF <- function(object, ...) {
  ordplot.autoGMF(object, ...)
}

#' @importFrom rlang .data
NULL
