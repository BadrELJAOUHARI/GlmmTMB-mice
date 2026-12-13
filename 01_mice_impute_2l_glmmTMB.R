# Adapted from mice.impute.2l.lmer (mice package, GPL).
# The fitting and parameter extraction use glmmTMB.
# Original: https://github.com/amices/mice/blob/master/R/mice.impute.2l.lmer.R

mice.impute.2l.glmmTMB <- function(
  y,
  ry,
  x,
  type,
  wy = NULL,
  intercept = TRUE,
  ...
) {
  if (is.null(wy)) {
    wy <- !ry
  }
  if (intercept) {
    x <- cbind(1, as.matrix(x))
    type <- c(2, type)
    names(type)[1] <- colnames(x)[1] <- "(Intercept)"
  }

  clust <- names(type[type == -2])
  rande <- names(type[type == 2])
  fixe <- names(type[type > 0])

  if (length(clust) != 1L || length(rande) == 0L) {
    stop("Specify one grouping variable and at least one random effect.")
  }

  lev <- unique(x[, clust])

  X <- x[, fixe, drop = FALSE]
  Z <- x[, rande, drop = FALSE]
  xobs <- x[ry, , drop = FALSE]
  yobs <- y[ry]
  Xobs <- X[ry, , drop = FALSE]
  Zobs <- Z[ry, , drop = FALSE]
  # Build the conditional mixed model.
  fixed_terms <- setdiff(fixe, "(Intercept)")
  random_terms <- setdiff(rande, "(Intercept)")
  fixed_part <- paste(c(if (intercept) "1" else "0", fixed_terms), collapse = " + ")
  random_part <- paste(c(if (intercept) "1" else "0", random_terms), collapse = " + ")
  randmodel <- paste("yobs ~", fixed_part, "+ (", random_part, "|", clust, ")")
  suppressWarnings(
    fit <- try(
      glmmTMB::glmmTMB(
        formula(randmodel),
        data = data.frame(yobs, xobs),
        family = gaussian(),
        ...
      ),
      silent = TRUE
    )
  )
  if (inherits(fit, "try-error")) {
    stop("glmmTMB imputation model failed to fit.")
  }

  # Draw the residual variance.
  sigmahat <- stats::sigma(fit)
  df <- length(yobs) - length(glmmTMB::fixef(fit)$cond)
  sigma2star <- df * sigmahat^2 / rchisq(1, df)

  # Draw the fixed effects.
  beta <- glmmTMB::fixef(fit)$cond
  # Rescale the fitted covariance using the drawn residual variance.
  covmat <- (sigma2star / sigmahat^2) * as.matrix(stats::vcov(fit)$cond)
  rv <- t(chol(covmat))
  beta.star <- beta + rv %*% rnorm(ncol(rv))
  # Draw the random-effects covariance matrix.
  rancoef <- as.matrix(glmmTMB::ranef(fit)$cond[[clust]])
  lambda <- t(rancoef) %*% rancoef
  df.psi <- nrow(rancoef)
  temp.psi.star <- stats::rWishart(1, df.psi, diag(nrow(lambda)))[, , 1]
  temp <- MASS::ginv(lambda)
  ev <- eigen(temp)
  if (sum(ev$values > 0) == length(ev$values)) {
    deco <- ev$vectors %*% diag(sqrt(ev$values), nrow = length(ev$values))
    psi.star <- MASS::ginv(deco %*% temp.psi.star %*% t(deco))
  } else {
    temp.svd <- try(svd(lambda), silent = TRUE)
    if (!inherits(temp.svd, "try-error")) {
      deco <- temp.svd$u %*% diag(sqrt(temp.svd$d), nrow = length(temp.svd$d))
      psi.star <- MASS::ginv(deco %*% temp.psi.star %*% t(deco))
    } else {
      psi.star <- temp
      warning("psi fixed to estimate")
    }
  }
  # Draw school effects conditional on the observed values.
  for (jj in lev) {
    if (jj %in% unique(xobs[, clust])) {
      Xi <- Xobs[xobs[, clust] == jj, , drop = FALSE]
      Zi <- Zobs[xobs[, clust] == jj, , drop = FALSE]
      yi <- yobs[xobs[, clust] == jj]
      sigma2 <- diag(sigma2star, nrow = nrow(Zi))
      Mi <- psi.star %*%
        t(Zi) %*%
        MASS::ginv(Zi %*% psi.star %*% t(Zi) + sigma2)
      myi <- Mi %*% (yi - Xi %*% beta.star)
      vyi <- psi.star - Mi %*% Zi %*% psi.star
    } else {
      myi <- matrix(0, nrow = nrow(psi.star), ncol = 1)
      vyi <- psi.star
    }
    vyi <- vyi - upper.tri(vyi) * vyi + t(lower.tri(vyi) * vyi)
    # Draw from the school-specific conditional distribution.
    deco1 <- eigen(vyi)
    if (sum(deco1$values > 0) == length(deco1$values)) {
      A <- deco1$vectors %*%
        sqrt(diag(deco1$values, nrow = length(deco1$values)))
      bi.star <- myi + A %*% rnorm(length(myi))
    } else {
      # Use SVD if the eigenvalue decomposition is singular.
      deco1 <- try(svd(vyi), silent = TRUE)
      if (!inherits(deco1, "try-error")) {
        A <- deco1$u %*% sqrt(diag(deco1$d, nrow = length(deco1$d)))
        bi.star <- myi + A %*% rnorm(length(myi))
      } else {
        bi.star <- myi
        warning("b_", jj, " fixed to estimate")
      }
    }
    # Generate the missing values, including residual noise.
    y[wy & x[, clust] == jj] <- as.vector(
      as.matrix(X[wy & x[, clust] == jj, , drop = FALSE]) %*%
        beta.star +
        as.matrix(Z[wy & x[, clust] == jj, , drop = FALSE]) %*%
          as.matrix(bi.star) +
        rnorm(sum(wy & x[, clust] == jj)) * sqrt(sigma2star)
    )
  }
  y[wy]
}
