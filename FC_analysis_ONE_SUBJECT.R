# Load libraries
library(large)
library(stringr)
library(corrplot)
library(CVglasso)
library(glasso)
library(huge)
library(parallel)
library(reshape2)
library(ggplot2)
library(PCGLASSO)
library(gridExtra)

#-------------------------------------------#
#---------------- 1. Paths  ----------------#
#-------------------------------------------#
setwd("~/Documents/Cornell/Projects/FC_SC/Code/Data_analysis/fs86_hpf_tsclean_993subj/")
in_path <- "~/Documents/Cornell/Projects/FC_SC/Code/Data_analysis/fs86_hpf_tsclean_993subj/"
# setwd("~/Documents/Cornell/Projects/FC_SC/Code/Data_analysis/shen268_hpf_tsclean/")
# in_path <- "~/Documents/Cornell/Projects/FC_SC/Code/Data_analysis/shen268_hpf_tsclean/"
out_path <- "~/Documents/Cornell/Projects/FC_SC/Code/Results/Plots"

r     <- 86
n_fit <- 1200   # time points per scan (total N = 4 * n_fit)
files <- list.files(path = in_path, pattern = "\\.RData$")

#-------------------------------------------#
#------------ 3. Estimate FC ---------------#
#-------------------------------------------#
set.seed(1)
(sj <- sample(1:length(files), 1))
regions <- 1:r

# Main loop body wrapped in a function
analyze_subject <- function(i) {
  load(files[i])
  id  <- sub("_TS.*", "", basename(files[i]))
  pen <- TRUE
  
  # first n_fit points of each scan, centered per scan, then concatenated
  X <- do.call(rbind, lapply(0:3, function(s)
    scale(timeseries[s * 1200 + 1:n_fit, regions], scale = FALSE)))
  S <- cov(X); n <- nrow(X)
  
  # LARGE (ATTglasso)
  out.att.glasso <- fit_large(X = X, alpha = 0.02, thr = 0.005, maxit = 50,
                              penalize_diag = pen, verbose = TRUE)$Theta
  
  # huge: one glasso path, shared by EBIC / RIC / StARS
  out.huge <- huge(X, method = "glasso", verbose = FALSE)
  glasso_crit <- function(crit) {
    lam <- huge.select(out.huge, criterion = crit, verbose = FALSE)$opt.lambda
    glasso(s = S, rho = lam, penalize.diagonal = pen)$wi
  }
  out.huge.ebic  <- glasso_crit("ebic")
  out.huge.ric   <- glasso_crit("ric")
  out.huge.stars <- glasso_crit("stars")
  
  # CVglasso
  cv_lam <- CVglasso(X = X, S = S, crit.cv = "loglik", K = 5,
                     diagonal = pen, trace = "none")$Tuning[2]
  out.cv.loglik <- glasso(s = S, rho = cv_lam, penalize.diagonal = pen)$wi
  
  # huge TIGER
  out.huge.tiger <- huge.tiger(X, lambda = sqrt(log(ncol(X)) / n),
                               verbose = FALSE)$icov[[1]]
  
  # PC-GLASSO with rho chosen by BIC
  compute_bic <- function(Theta_hat) {
    num_edges <- sum(Theta_hat[lower.tri(Theta_hat)] != 0)
    log_lik <- (n / 2) * (determinant(Theta_hat, logarithm = TRUE)$modulus -
                            sum(diag(S %*% Theta_hat)))
    as.numeric(log(n) * num_edges - 2 * log_lik)
  }
  lambda.grid <- seq(0, 1, by = 0.1)
  bic.arr <- sapply(lambda.grid, function(lam) {
    Th <- pcglasso(S = S, rho = lam)
    if (any(is.na(Th))) NA else compute_bic(Th)
  })
  out.huge.pc <- pcglasso(S = S, rho = lambda.grid[which.min(bic.arr)])
  
  return(list(ATT   = out.att.glasso,
              EBIC  = out.huge.ebic,
              CV    = out.cv.loglik,
              STARS = out.huge.stars,
              RIC   = out.huge.ric,
              TIGER = out.huge.tiger,
              PC    = out.huge.pc))
}

# Run in parallel across subjects (adjust as needed)
# results <- mclapply(1:5, analyze_subject, mc.cores = detectCores() - 1)
results <- analyze_subject(sj)

#-------------------------------------------#
#--------- 4. Plot FC networks -------------#
#-------------------------------------------#
prec2corr <- function(Theta) {
  D <- 1 / sqrt(diag(Theta))
  P <- diag(D) %*% Theta %*% diag(D)  # scaled precision matrix
  return(P)
}

mat2df <- function(M, method) {
  df <- melt(M)
  colnames(df) <- c("Var1", "Var2", "value")
  df$Method <- method
  df
}

plot_corr <- function(df, method, sparsity) {
  # set diagonal values to NA
  df$value[df$Var1 == df$Var2] <- NA
  
  ggplot(df, aes(x = Var1, y = Var2, fill = value)) +
    geom_tile() +
    scale_fill_gradient2(low = "#08306B", high = "#67000D",
                         mid = "white", midpoint = 0,
                         na.value = "white",
                         limits = c(-0.5, 0.5),
                         oob = scales::squish) +
    coord_equal() +
    theme_minimal(base_size = 12) +
    theme(axis.text = element_blank(),
          axis.title = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(size = 10, face = "bold"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)) +
    guides(fill = "none") +
    labs(title = paste0(method, " (FC)", 
                        ", density = ", round(100 - sparsity), "%"))
}

calc_sparsity <- function(Theta.hat) {
  (1 - sum(abs(Theta.hat[upper.tri(Theta.hat)]) > 1e-6) / choose(r, 2)) * 100
}

df <- mat2df(prec2corr(results$ATT), "Autotune")
p1 <- plot_corr(df, "LARGE", calc_sparsity(results$ATT))

df <- mat2df(prec2corr(results$EBIC), "EBIC")
p2 <- plot_corr(df, "EBIC", calc_sparsity(results$EBIC))

df <- mat2df(prec2corr(results$RIC), "RIC")
p3 <- plot_corr(df, "RIC", calc_sparsity(results$RIC))

df <- mat2df(prec2corr(results$STARS), "StARS")
p4 <- plot_corr(df, "StARS", calc_sparsity(results$STARS))

df <- mat2df(prec2corr(results$CV), "CV")
p5 <- plot_corr(df, "CV", calc_sparsity(results$CV))

df <- mat2df(prec2corr(results$TIGER), "TIGER")
p6 <- plot_corr(df, "TIGER", calc_sparsity(results$TIGER))

df <- mat2df(prec2corr(results$PC), "PCGLASSO")
p7 <- plot_corr(df, "PCGLASSO", calc_sparsity(results$PC))

#-------- Shared legend --------#
# Pull the legend grob out of a ggplot (works for old and new ggplot2 versions)
get_legend <- function(p) {
  g <- ggplotGrob(p)
  idx <- grep("guide-box", sapply(g$grobs, function(x) x$name))
  boxes <- g$grobs[idx]
  boxes[!sapply(boxes, inherits, "zeroGrob")][[1]]
}

grid.arrange(p1, p6,
             p7, p2, p3,
             p4, p5,  
             ncol = 4)

ggsave(file.path(out_path, paste0("FC_", sj, ".pdf")),
       grid.arrange(p1, p6,
             p7, p2, p3,
             p4, p5,  ncol = 4), width = 10, height = 6)

#-----------------------------------------------#  
#---------------- VOCALNO PLOTS ----------------#
#-----------------------------------------------#  

p      <- 86      # regions
n_scan <- 1200    # time points per scan (MLE reference always uses all of them)
n_fit  <- 1200     # time points per scan used to fit LARGE and benchmarks (e.g. 300, 500, 1200)
pen    <- TRUE    # penalize diagonal
tol    <- 1e-6    # |entry| > tol counts as a selected edge
alpha  <- 0.05    # FDR level
ycap   <- 50      # cap for -log10(q) (strongest edges underflow to q = 0)

#---------------- Fit all methods to one scan ----------------#
fit_all <- function(X) {
  S <- cov(X); n <- nrow(X)
  
  # GLASSO with lambda chosen by a huge criterion
  glasso_huge <- function(crit) {
    lam <- huge.select(huge(X, method = "glasso", verbose = FALSE),
                       criterion = crit, verbose = FALSE)$opt.lambda
    glasso(S, rho = lam, penalize.diagonal = pen)$wi
  }
  
  # GLASSO with lambda chosen by 5-fold CV
  cv_lam <- CVglasso(X = X, S = S, crit.cv = "loglik", K = 5,
                     diagonal = pen, trace = "none")$Tuning[2]
  
  # PC-GLASSO with rho chosen by BIC
  bic <- function(Th) {
    ll <- (n / 2) * (determinant(Th, logarithm = TRUE)$modulus - sum(diag(S %*% Th)))
    as.numeric(log(n) * sum(Th[lower.tri(Th)] != 0) - 2 * ll)
  }
  rhos <- seq(0, 1, by = 0.1)
  bics <- sapply(rhos, function(rho) {
    Th <- pcglasso(S = S, rho = rho)
    if (any(is.na(Th))) NA else bic(Th)
  })
  
  list(LARGE    = fit_large(X = X, alpha = 0.02, thr = 0.05, maxit = 20,
                            penalize_diag = pen)$Theta,
       TIGER    = huge.tiger(X, lambda = sqrt(log(p) / n), verbose = FALSE)$icov[[1]],
       PCGLASSO = pcglasso(S = S, rho = rhos[which.min(bics)]),
       EBIC     = glasso_huge("ebic"),
       RIC      = glasso_huge("ric"),
       StARS    = glasso_huge("stars"),
       CV       = glasso(S, rho = cv_lam, penalize.diagonal = pen)$wi)
}

#---------------- MLE edge test on pooled scans ----------------#
# Each scan is centered separately, then all scans are pooled (N = 4 x 1200).
# Exact t-test for partial correlations; df = N - (#scans) - (p - 1).
mle_edge_test <- function(scans) {
  Xc <- do.call(rbind, lapply(scans, scale, scale = FALSE))
  N  <- nrow(Xc)
  df <- N - length(scans) - (p - 1)
  Theta <- solve(crossprod(Xc) / N)
  pr <- which(upper.tri(Theta), arr.ind = TRUE)
  d  <- diag(Theta)
  rho  <- -Theta[pr] / sqrt(d[pr[, 1]] * d[pr[, 2]])
  tval <- rho * sqrt(df / (1 - rho^2))
  pval <- 2 * pt(-abs(tval), df = df)
  data.frame(j = pr[, 1], k = pr[, 2], pcor = rho,
             p =  p.adjust(pval, method = "BH"))
}

#---------------- Analyze one subject ----------------#
analyze_subject <- function(file) {
  env <- new.env(); load(file, envir = env)
  ts  <- env$timeseries
  scans <- lapply(0:3, function(s) ts[s * n_scan + 1:n_scan, 1:p])   # full 1200 per scan
  
  # methods: first n_fit points of each scan, centered per scan, then concatenated
  X_cat <- do.call(rbind, lapply(scans, function(X) scale(X[1:n_fit, ], scale = FALSE)))
  Theta <- fit_all(X_cat)                                              # one fit, N = 4 * n_fit
  
  list(id    = sub("_TS.*", "", basename(file)),
       Theta = Theta,
       ref   = mle_edge_test(scans))                                   # MLE: all 1200 points
}

#---------------- Volcano plot ----------------#
volcano_plot <- function(res) {
  ref <- res$ref
  dat <- do.call(rbind, lapply(names(res$Theta), function(m) {
    Th  <- res$Theta[[m]]; d <- diag(Th)
    pc  <- -Th[cbind(ref$j, ref$k)] / sqrt(d[ref$j] * d[ref$k])
    sel <- abs(pc) > tol
    data.frame(method   = m,
               # unselected edges drawn in a thin strip left of 0
               x        = ifelse(sel, sqrt(abs(pc)), -runif(length(pc), 0, 0.03)),
               y        = pmin(-log10(ref$p), ycap),
               selected = sel,
               sig      = ref$p < alpha)
  }))
  dat$method <- factor(dat$method, levels = names(res$Theta))
  
  # earliest x at which a selected edge reaches the y cap, per method
  peak <- do.call(rbind, lapply(split(dat, dat$method), function(d) {
    hit <- d$selected & d$y >= ycap
    if (!any(hit)) return(NULL)
    data.frame(method = d$method[1], xpeak = min(d$x[hit]))
  }))
  peak$method <- factor(peak$method, levels = levels(dat$method))
  
  lab <- do.call(rbind, lapply(split(dat, dat$method), function(d) {
    TP <- as.numeric(sum(d$selected & d$sig))
    FP <- as.numeric(sum(d$selected & !d$sig))
    FN <- as.numeric(sum(!d$selected & d$sig))
    TN <- as.numeric(sum(!d$selected & !d$sig))
    prec <- TP / max(1, TP + FP)
    rec  <- TP / max(1, TP + FN)
    f1   <- 2 * TP / max(1, 2 * TP + FP + FN)
    f05  <- 1.25 * TP / max(1, 1.25 * TP + 0.25 * FN + FP)
    mcc  <- (TP * TN - FP * FN) / sqrt(max(1, (TP + FP) * (TP + FN) * (TN + FP) * (TN + FN)))
    data.frame(method = d$method[1], txt="")
               # txt = sprintf(paste0("density: %.0f%%\nsel & sig: %d\nsel & not sig: %d\n"),
               #               100 * mean(d$selected), TP, FP)
  }))
  
  ggplot(dat, aes(x, y, colour = selected)) +
    geom_point(alpha = 0.5, size = 0.8) +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_text(data = lab, aes(x = Inf, y = Inf, label = txt), inherit.aes = FALSE,
              hjust = 1.05, vjust = 1.1, size = 2.8) +
    facet_wrap(~ method, nrow = 2) +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"),
                        labels = c("not selected", "selected"), name = NULL) +
    labs(x = expression(sqrt("|estimated partial correlation|")),
         y = expression(-log[10]("MLE p-value")),
         title = paste0("Methods fit on 4 concatenated scans x ", n_fit,
                        " time points; MLE reference; p = ", p)) +
    geom_vline(data = peak, aes(xintercept = xpeak),
               colour = "blue", linetype = "dashed", linewidth = 0.4) +
    theme_bw()
}

#---------------- Run ----------------#
res <- analyze_subject(files[sj])
v <- volcano_plot(res)
print(v)
ggsave(file.path(out_path, paste0("volcano_", res$id, "_nfit", n_fit, ".pdf")),
       v, width = 10, height = 6)
