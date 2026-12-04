################################################################################
#
# R auxiliary functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Normality tests
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

# D'Agostino skewness transformation (minimum eight observations) ----------
skewness.test <- function(x) {
  n <- as.numeric(length(x))
  if (n < 8) {
    stop("The skewness test requires at least 8 observations.")
  }
  meanX <- mean(x)
  s <- sqrt(mean((x - meanX)^2))
  a3 <- mean((x - meanX)^3) / s^3
  SD3 <- sqrt(6 * (n - 2) / ((n + 1) * (n + 3)))
  U3 <- a3 / SD3
  b <- (3 * (n^2 + 27 * n - 70) * (n + 1) * (n + 3)) /
    ((n -
      2) *
      (n + 5) *
      (n + 7) *
      (n + 9))
  W2 <- sqrt(2 * (b - 1)) - 1
  delta <- 1 / sqrt(log(sqrt(W2)))
  a <- sqrt(2 / (W2 - 1))
  Z3 <- delta * asinh(U3 / a)
  pZ3 <- 2 * pnorm(-abs(Z3))
  names(Z3) <- "Z3"
  RVAL <- list(statistic = Z3, p.value = pZ3)
  return(RVAL)
}

kurtosis.test <- function(x) {
  n <- as.numeric(length(x))
  if (n < 20) {
    stop("The kurtosis test requires at least 20 observations.")
  }
  meanX <- mean(x)
  s <- sqrt(mean((x - meanX)^2))
  a4 <- mean((x - meanX)^4) / s^4
  SD4 <- sqrt(
    24 *
      (n - 2) *
      (n - 3) *
      n /
      ((n + 1)^2 *
        (n +
          3) *
        (n + 5))
  )
  U4 <- (a4 - 3 + 6 / (n + 1)) / SD4
  B <- (6 * (n * n - 5 * n + 2) / ((n + 7) * (n + 9))) *
    sqrt(
      (6 *
        (n + 3) *
        (n + 5)) /
        (n * (n - 2) * (n - 3))
    )
  A <- 6 + (8 / B) * ((2 / B) + sqrt(1 + 4 / (B^2)))
  jm <- sqrt(2 / (9 * A))
  root <- (1 - 2 / A) / (1 + U4 * sqrt(2 / (A - 4)))
  pos <- sign(root) * abs(root)^(1 / 3)
  Z4 <- (1 - 2 / (9 * A) - pos) / jm
  pZ4 <- 2 * pnorm(-abs(Z4))
  names(Z4) <- "Z4"
  RVAL <- list(statistic = Z4, p.value = pZ4)
  return(RVAL)
}

omnibus.test <- function(x) {
  n <- as.numeric(length(x))
  if (n < 20) {
    stop("The omnibus test requires at least 20 observations.")
  }
  meanX <- mean(x)
  s <- sqrt(mean((x - meanX)^2))
  a3 <- mean((x - meanX)^3) / s^3
  a4 <- mean((x - meanX)^4) / s^4
  SD3 <- sqrt(6 * (n - 2) / ((n + 1) * (n + 3)))
  SD4 <- sqrt(
    24 *
      (n - 2) *
      (n - 3) *
      n /
      ((n + 1)^2 *
        (n +
          3) *
        (n + 5))
  )
  U3 <- a3 / SD3
  U4 <- (a4 - 3 + 6 / (n + 1)) / SD4
  b <- (3 * (n^2 + 27 * n - 70) * (n + 1) * (n + 3)) /
    ((n -
      2) *
      (n + 5) *
      (n + 7) *
      (n + 9))
  W2 <- sqrt(2 * (b - 1)) - 1
  delta <- 1 / sqrt(log(sqrt(W2)))
  a <- sqrt(2 / (W2 - 1))
  Z3 <- delta * asinh(U3 / a)
  B <- (6 * (n * n - 5 * n + 2) / ((n + 7) * (n + 9))) *
    sqrt(
      (6 *
        (n + 3) *
        (n + 5)) /
        (n * (n - 2) * (n - 3))
    )
  A <- 6 + (8 / B) * ((2 / B) + sqrt(1 + 4 / (B^2)))
  jm <- sqrt(2 / (9 * A))
  root <- (1 - 2 / A) / (1 + U4 * sqrt(2 / (A - 4)))
  pos <- sign(root) * abs(root)^(1 / 3)
  Z4 <- (1 - 2 / (9 * A) - pos) / jm
  omni <- Z3^2 + Z4^2
  pomni <- pchisq(omni, 2, lower.tail = FALSE)
  RVAL <- list(statistic = omni, p.value = pomni)
  return(RVAL)
}

dagoTest <- function(x) {
  x <- as.vector(x)
  call <- match.call()
  test <- omnibus.test(x)
  skew <- skewness.test(x)
  kurt <- kurtosis.test(x)
  test$data.name <- "ols residuals"
  PVAL <- c(test$p.value, skew$p.value, kurt$p.value)
  names(PVAL) <- c("Omnibus  Test", "Skewness Test", "Kurtosis Test")
  test$p.value <- PVAL
  STATISTIC <- c(test$statistic, skew$statistic, kurt$statistic)
  names(STATISTIC) <- c("Chi2 | Omnibus", "Z3  | Skewness", "Z4  | Kurtosis")
  test$statistic <- STATISTIC
  class(test) <- "list"
  title <- "D'Agostino Normality Test"
  new(
    "dagoTest",
    call = call,
    data = list(x = x),
    test = test,
    title = as.character(title)
  )
}

setClass(
  "dagoTest",
  representation(
    call = "call",
    data = "list",
    test = "list",
    title = "character"
  )
)

setMethod("show", "dagoTest", function(object) {
  # Unlike print the argument for show is 'object'.
  x <- object
  # Title:
  cat("## ", "D'Agostino's test", " ##\n", sep = "")
  # Test Results:
  test <- x@test
  cat("\nTest Results:\n", sep = "")
  # Statistic:
  if (!is.null(test$statistic)) {
    statistic <- test$statistic
    Names <- names(statistic)
    cat("  STATISTIC:\n")
    for (i in seq_len(length(Names))) {
      if (!is.na(statistic[i])) {
        cat(paste(
          "    ",
          Names[i],
          ": ",
          round(statistic[i], digits = 4),
          "\n",
          sep = ""
        ))
      }
    }
  }
  # P-Value:
  if (!is.null(test$p.value)) {
    pval <- test$p.value
    Names <- names(pval)
    if (Names[1] == "") {
      space <- ""
    } else {
      space <- ": "
    }
    cat("  P.VALUE:\n")
    for (i in seq_len(length(Names))) {
      if (!is.na(pval[i])) {
        if (!inherits(version, "Sversion")) {
          cat(paste(
            "    ",
            Names[i],
            space,
            format.pval(pval[i], digits = 4),
            " \n",
            sep = ""
          ))
        } else {
          cat(paste(
            "    ",
            Names[i],
            space,
            round(pval[i], digits = 4),
            " \n",
            sep = ""
          ))
        }
      }
    }
  }
})
