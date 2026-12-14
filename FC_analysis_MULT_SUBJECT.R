# Load libraries
library(large)
library(CVglasso)
library(glasso)
library(huge)
library(PCGLASSO)
library(parallel)
library(ggplot2)

#-------------------------------------------#
#---------------- 1. Settings --------------#
#-------------------------------------------#
in_path  <- "~/Documents/Cornell/Projects/FC_SC/Code/Data_analysis/fs86_hpf_tsclean_993subj/"
out_path <- "~/Documents/Cornell/Projects/FC_SC/Code/Results/Plots"
files    <- list.files(path = in_path, pattern = "\\.RData$", full.names = TRUE)

p       <- 86      # regions
n_scan  <- 1200    # time points per scan (MLE reference always uses all of them)
n_fit   <- 1200    # time points per scan used to fit LARGE and benchmarks
pen     <- TRUE    # penalize diagonal
tol     <- 1e-6    # |entry| > tol counts as a selected edge
alpha   <- 0.05    # FDR level
ycap    <- 50      # cap for -log10(q)
n_subj  <- 20      # subjects for the density boxplot
n_volc  <- 6       # subjects (out of n_subj) for volcano plots
n_cores <- max(1, detectCores() - 1)

#-------------------------------------------#
#--------- 2. Fit all methods --------------#
#-------------------------------------------#
fit_all <- function(X) {
  S <- cov(X); n <- nrow(X)
  
  # one glasso path, shared by EBIC and StARS
  huge_path <- huge(X, method = "glasso", verbose = FALSE)
  glasso_huge <- function(crit) {
    lam <- huge.select(huge_path, criterion = crit, verbose = FALSE)$opt.lambda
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
  
  list(LARGE    = fit_large(X = X, alpha = 0.02, thr = 0.005, maxit = 50,
                            penalize_diag = pen)$Theta,
       TIGER    = huge.tiger(X, lambda = sqrt(log(p) / n), verbose = FALSE)$icov[[1]],
       PCGLASSO = pcglasso(S = S, rho = rhos[which.min(bics)]),
       EBIC     = glasso_huge("ebic"),
       RIC      = glasso_huge("ric"),
       StARS    = glasso_huge("stars"),
       CV       = glasso(S, rho = cv_lam, penalize.diagonal = pen)$wi)
}

#-------------------------------------------#
#--------- 3. MLE edge test (reference) ----#
#-------------------------------------------#
# Each scan centered separately, then pooled (N = 4 x 1200).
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
             p = p.adjust(pval, method = "BH"))
}

#-------------------------------------------#
#--------- 4. Analyze one subject ----------#
#-------------------------------------------#
analyze_subject <- function(file) {
  env <- new.env(); load(file, envir = env)
  ts  <- env$timeseries
  scans <- lapply(0:3, function(s) ts[s * n_scan + 1:n_scan, 1:p])
  
  X_cat <- do.call(rbind, lapply(scans, function(X) scale(X[1:n_fit, ], scale = FALSE)))
  
  list(id    = sub("_TS.*", "", basename(file)),
       Theta = fit_all(X_cat),
       ref   = mle_edge_test(scans))
}

#-------------------------------------------#
#--------- 5. Run on n_subj subjects -------#
#-------------------------------------------#
set.seed(1)
subj_idx <- sample(length(files), n_subj)

results <- mclapply(files[subj_idx], analyze_subject,
                    mc.cores = n_cores, mc.preschedule = FALSE)

# drop subjects that failed (mclapply returns "try-error" objects)
failed <- sapply(results, inherits, "try-error")
if (any(failed)) {
  warning("Failed subjects: ", paste(basename(files[subj_idx][failed]), collapse = ", "))
  print(results[failed])
}
results <- results[!failed]

# save fits so plots can be redone without refitting
saveRDS(results, file.path(out_path, paste0("fits_", length(results), "subj_nfit", n_fit, ".rds")))
# results <- readRDS(file.path(out_path, "fits_20subj_nfit1200.rds"))

#-------------------------------------------#
#--------- 6. Density boxplot --------------#
#-------------------------------------------#
calc_density <- function(Th) 100 * mean(abs(Th[upper.tri(Th)]) > tol)

dens <- do.call(rbind, lapply(results, function(res)
  data.frame(id      = res$id,
             method  = names(res$Theta),
             density = sapply(res$Theta, calc_density))))
dens$method <- factor(dens$method, levels = names(results[[1]]$Theta))

write.csv(dens, file.path(out_path, paste0("density_", length(results), "subj_nfit", n_fit, ".csv")),
          row.names = FALSE)

pb <- ggplot(dens, aes(x = method, y = density)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92", width = 0.6) +
  geom_jitter(width = 0.15, height = 0, size = 1.3, alpha = 0.7, colour = "firebrick") +
  labs(x = NULL, y = "Density of precision matrix estimate (%)",
       title = paste0("Edge density across ", length(results), " subjects (4 scans x ",
                      n_fit, " time points, p = ", p, ")")) +
  theme_bw(base_size = 12)
print(pb)

ggsave(file.path(out_path, paste0("density_boxplot_", length(results), "subj_nfit", n_fit, ".pdf")),
       pb, width = 7, height = 5)

#-------------------------------------------#
#--------- 7. Volcano plots ----------------#
#-------------------------------------------#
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
  
  g <- ggplot(dat, aes(x, y, colour = selected)) +
    geom_point(alpha = 0.5, size = 0.8) +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
    facet_wrap(~ method, nrow = 2) +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"),
                        labels = c("not selected", "selected"), name = NULL) +
    labs(x = expression(sqrt("|estimated partial correlation|")),
         y = expression(-log[10]("MLE p-value")),
         title = paste0("Subject ", res$id, ": methods fit on 4 concatenated scans x ",
                        n_fit, " time points; MLE reference; p = ", p)) +
    theme_bw()
  
  if (!is.null(peak)) {
    peak$method <- factor(peak$method, levels = levels(dat$method))
    g <- g + geom_vline(data = peak, aes(xintercept = xpeak),
                        colour = "blue", linetype = "dashed", linewidth = 0.4)
  }
  g
}

# All n_volc subjects on ONE page: rows = subjects, columns = methods
volcano_data <- function(res) {
  ref <- res$ref
  do.call(rbind, lapply(names(res$Theta), function(m) {
    Th  <- res$Theta[[m]]; d <- diag(Th)
    pc  <- -Th[cbind(ref$j, ref$k)] / sqrt(d[ref$j] * d[ref$k])
    sel <- abs(pc) > tol
    data.frame(id       = res$id,
               method   = m,
               x        = ifelse(sel, sqrt(abs(pc)), -runif(length(pc), 0, 0.03)),
               y        = pmin(-log10(ref$p), ycap),
               selected = sel)
  }))
}

volc_res <- results[seq_len(min(n_volc, length(results)))]
dat <- do.call(rbind, lapply(volc_res, volcano_data))
dat$method <- factor(dat$method, levels = names(volc_res[[1]]$Theta))
dat$id     <- factor(dat$id, levels = sapply(volc_res, `[[`, "id"))

# earliest x at which a selected edge reaches the y cap, per subject x method
peak <- do.call(rbind, lapply(split(dat, list(dat$id, dat$method), drop = TRUE), function(d) {
  hit <- d$selected & d$y >= ycap
  if (!any(hit)) return(NULL)
  data.frame(id = d$id[1], method = d$method[1], xpeak = min(d$x[hit]))
}))

gv <- ggplot(dat, aes(x, y, colour = selected)) +
  geom_point(alpha = 0.5, size = 0.5) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  facet_grid(id ~ method) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"),
                      labels = c("not selected", "selected"), name = NULL) +
  labs(x = expression(sqrt("|estimated partial correlation|")),
       y = expression(-log[10]("MLE p-value")),
       title = paste0("Methods fit on 4 concatenated scans x ", n_fit,
                      " time points; MLE reference; p = ", p)) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 8))

if (!is.null(peak))
  gv <- gv + geom_vline(data = peak, aes(xintercept = xpeak),
                        colour = "blue", linetype = "dashed", linewidth = 0.3)

ggsave(file.path(out_path, paste0("volcano_", length(volc_res), "subj_nfit", n_fit, "_grid.pdf")),
       gv, width = 14, height = 2 * length(volc_res) + 1)