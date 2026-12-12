## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE)


## -----------------------------------------------------------------------------
# Input data

data_turbin <- data.frame( no = 1:15, X = c(12.4, 14.1, 11.8, 15.6, 10.9, 13.5, 16.8,
                                            12.0, 14.7, 11.2, 17.5, 13.0, 15.2, 10.5,
                                            24.8),
                           Y = c(21.8, 24.5, 20.2, 28.1, 18.7, 23.9,
                                 30.4, 20.9, 26.3, 19.4, 32.1, 22.8,
                                 27.5, 17.9, 36.2) )

n <- nrow(data_turbin) 
B <- 2000

stat_ratio <- function(x, y){
  mean(y)/mean(x) }

stat_risk <- function(x,y = NULL){
  as.numeric(quantile(x, probs = 0.90, type = 7))
  }


## -----------------------------------------------------------------------------
# Tantangan 1: Arsitektur Algoritma Resampling Murni (From-Scratch Core Engine)

## (a) Fungsi Jackknife Leave One Out deterministik untuk data bivariat
jackknife_bivariat <- function(x, y, stat_fn){
  n_obs <-length(x)
  theta_topi <- stat_fn(x,y)
  
  # Replikasi leave one out
  theta_i <- numeric(n_obs)
  for(i in seq_len(n_obs)){
    theta_i[i] <- stat_fn(x[-i], y[-i])
  }
  
  theta_dot <- mean(theta_i)
  bias_jack <- (n_obs - 1)*(theta_dot - theta_topi)
  theta_bc <- theta_topi - bias_jack
  se_jack <- sqrt(((n_obs - 1)/n_obs)*sum((theta_i - theta_dot)^2))
  
  # Pseudo value dan empirical influence
  pseudo_values <- n_obs * theta_topi - (n_obs - 1) * theta_i
  emp_inf_raw <- theta_topi - theta_i
  emp_inf_eif <- (n_obs - 1) * (theta_topi - theta_i)
  
  list(
    theta_topi = theta_topi,
    theta_i = theta_i,
    theta_dot = theta_dot,
    bias = bias_jack,
    theta_bc = theta_bc,
    se = se_jack,
    pseudo_values = pseudo_values,
    influence_raw = emp_inf_raw,
    influence_eif = emp_inf_eif
  )
}

## (b) Fungsi Pairwise Nonparametrik Bootstrap Stokastik
boots_pairwise <- function(x,y, stat_fn, B = 2000, seed = 2026){
  set.seed(seed)
  n_obs <- length(x)
  theta_topi <- stat_fn(x,y)
  
  # Matriks indeks acak
  idx_matrix <- matrix(
    sample.int(n_obs, size = B * n_obs, replace = TRUE),
    nrow = B,
    ncol = n_obs
  )
  
  theta_bintang <- apply(idx_matrix, 1, function(idx){
    stat_fn(x[idx], y[idx])
  })
  
  theta_bar_bintang <- mean(theta_bintang)
  bias_boot <- theta_bar_bintang - theta_topi
  theta_bc <- theta_topi - bias_boot
  se_boot <- sqrt(sum((theta_bintang - theta_bar_bintang)^2)/(B - 1))
  
  list(
    theta_topi = theta_topi,
    theta_bintang = theta_bintang,
    theta_bar_bintang = theta_bar_bintang,
    bias = bias_boot,
    theta_bc = theta_bc,
    se = se_boot,
    B = B,
    seed = seed
  )
}

jk_ratio <- jackknife_bivariat(data_turbin$X, data_turbin$Y, stat_ratio)
boot_ratio <- boots_pairwise(data_turbin$X, data_turbin$Y,
                             stat_ratio, B = 2000, seed = 2026)


## -----------------------------------------------------------------------------
# TANTANGAN 2: Estimasi Presisi, Pengukuran Bias, dan Koreksi Estimator

tabel_ratio <- data.frame(
  Metode = c("Sampel Asal (Plug-in)", "Jackknife (LOO, n=15)", "Bootstrap (B=2000)"),
  Estimasi_Titik = c(stat_ratio(data_turbin$X, data_turbin$Y), jk_ratio$theta_topi,
                     boot_ratio$theta_topi),
  Estimasi_Bias = c(0, jk_ratio$bias, boot_ratio$bias),
  Estimator_BC = c(NA, jk_ratio$theta_bc, boot_ratio$theta_bc),
  Standard_Error = c(NA, jk_ratio$se, boot_ratio$se)
)

cat("\n=== TABEL 1: RINGKASAN ESTIMASI RASIO EFISIENSI TERMAL ===\n")
print(tabel_ratio, digits = 6)

# Bukti komputasi
uji_mse_bias_correction <- function(N_sim = 2000, n_samp = 15, seed = 2026) {
  set.seed(seed)
  theta_true <- (0.9333 * 13.5 * 1.76 + 0.0667 * 24.8 * 1.46) /
                (0.9333 * 13.5 + 0.0667 * 24.8)
  
  est_raw  <- numeric(N_sim)
  est_jack <- numeric(N_sim)
  
  for (s in seq_len(N_sim)) {
    is_anomaly <- rbinom(n_samp, 1, 1/15)
    x_sim <- ifelse(is_anomaly == 1, rnorm(n_samp, 24.8, 0.5), rnorm(n_samp, 13.5, 2.0))
    y_sim <- ifelse(is_anomaly == 1, 1.46 * x_sim + rnorm(n_samp, 0, 0.4),
                                     1.76 * x_sim + rnorm(n_samp, 0, 0.4))
    
    jk_sim      <- jackknife_bivariat(x_sim, y_sim, stat_ratio)
    est_raw[s]  <- jk_sim$theta_topi
    est_jack[s] <- jk_sim$theta_bc
  }
  
  bias_raw  <- mean(est_raw) - theta_true
  var_raw   <- var(est_raw)
  mse_raw   <- mean((est_raw - theta_true)^2)
  
  bias_jack <- mean(est_jack) - theta_true
  var_jack  <- var(est_jack)
  mse_jack  <- mean((est_jack - theta_true)^2)
  
  data.frame(
    Estimator = c("Plug-in Tanpa Koreksi", "Terkoreksi Bias (Jackknife)"),
    Theta_True = round(theta_true, 6),
    Rata_rata  = round(c(mean(est_raw), mean(est_jack)), 6),
    Bias = round(c(bias_raw, bias_jack), 6),
    Variansi = round(c(var_raw, var_jack), 6),
    MSE = round(c(mse_raw, mse_jack), 6),
    RMSE = round(sqrt(c(mse_raw, mse_jack)), 6)
  )
}

cat("\n=== TABEL 2: BUKTI SIMULASI BIAS-VARIANCE TRADEOFF & MSE ===\n")
print(uji_mse_bias_correction())


## -----------------------------------------------------------------------------
# TANTANGAN 3: Profiling Titik Berpengaruh (Empirical Influence Curve & Leverage) 

tabel_influence <- data.frame(
  No_i = data_turbin$no,
  X_GJh = data_turbin$X,
  Y_MWh = data_turbin$Y,
  Rasio_Indiv = round(data_turbin$Y / data_turbin$X, 4),
  Theta_LOO = round(jk_ratio$theta_i, 6),
  Pergeseran = round(jk_ratio$influence_raw, 6),
  EIF_Terskala = round(jk_ratio$influence_eif, 6)
)

cat("=== TABEL 3: PROFILING EMPIRICAL INFLUENCE PER OBSERVASI ===\n")
print(tabel_influence)

# Grafik Diagnostik 1: Influence Index Plot
par(mar = c(5, 5, 4, 2))
warna_titik  <- ifelse(data_turbin$no == 15, "#D90429", "#1D3557")
ukuran_titik <- ifelse(data_turbin$no == 15, 1.8, 1.2)

plot(
  data_turbin$no, jk_ratio$influence_eif,
  type = "h", lwd = 2, col = warna_titik,
  xlab = "Indeks Observasi (i)",
  ylab = expression(paste("Empirical Influence Function, ",
                          EIF[i] == (n - 1)(hat(theta) - hat(theta)[(i)]))),
  main = "Influence Index Plot: Dampak Titik Anomali ke-15 pada Rasio Efisiensi",
  ylim = c(-0.55, 0.20), xaxt = "n",
  cex.main = 0.9,
  cex.lab = 0.9
)
axis(1, at = 1:15)
abline(h = 0, lty = 2, col = "gray40", lwd = 1.5)
points(data_turbin$no, jk_ratio$influence_eif, pch = 19, col = warna_titik,
       cex = ukuran_titik)
text(
  15, jk_ratio$influence_eif[15],
  labels = sprintf("Obs #15 (X=24.8, Y=36.2)\nEIF = %.4f | Pergeseran = %.4f",
                   jk_ratio$influence_eif[15], jk_ratio$influence_raw[15]),
  pos = 2, col = "#D90429", font = 2, cex = 0.85
)


## -----------------------------------------------------------------------------
# TANTANGAN 4: Konstruksi Interval Kepercayaan Komparatif (Khususnya BCa) 
hitung_ci_bootstrap <- function(boot_obj, jk_obj, alpha = 0.05) {
  theta_topi <- boot_obj$theta_topi
  theta_bintang <- boot_obj$theta_bintang
  bias_boot <- boot_obj$bias
  se_boot <- boot_obj$se
  
  z_low <- qnorm(alpha / 2)
  z_high <- qnorm(1 - alpha / 2)
  
  # 1. Standard Normal CI (Terkoreksi Bias)
  ci_norm <- c(
    (theta_topi - bias_boot) + z_low * se_boot,
    (theta_topi - bias_boot) + z_high * se_boot
  )
  
  # Kuantil empiris distribusi bootstrap
  q_low <- as.numeric(quantile(theta_bintang, probs = alpha / 2, type = 7))
  q_high <- as.numeric(quantile(theta_bintang, probs = 1 - alpha / 2, type = 7))
  
  # 2. Basic / Empirical CI
  ci_basic <- c(2 * theta_topi - q_high, 2 * theta_topi - q_low)
  
  # 3. Percentile CI
  ci_perc <- c(q_low, q_high)
  
  # 4. BCa CI (Bias-Corrected and Accelerated)
  prop_less <- mean(theta_bintang < theta_topi)
  z0 <- qnorm(prop_less)
  
  # Parameter akselerasi (a) dari replikasi Jackknife parsial
  d_i <- jk_obj$theta_dot - jk_obj$theta_i
  a_topi <- sum(d_i^3) / (6 * (sum(d_i^2))^(1.5))
  
  alpha_1 <- pnorm(z0 + (z0 + z_low)  / (1 - a_topi * (z0 + z_low)))
  alpha_2 <- pnorm(z0 + (z0 + z_high) / (1 - a_topi * (z0 + z_high)))
  
  ci_bca <- as.numeric(quantile(theta_bintang, probs = c(alpha_1, alpha_2), type = 7))
  
  hasil_ci <- data.frame(
    Metode_CI = c("1. Standard Normal", "2. Basic / Empirical", "3. Percentile",
                  "4. BCa (Jackknife-Accel)"),
    Batas_Bawah = c(ci_norm[1], ci_basic[1], ci_perc[1], ci_bca[1]),
    Batas_AtaS = c(ci_norm[2], ci_basic[2], ci_perc[2], ci_bca[2]),
    Lebar_CI = c(diff(ci_norm), diff(ci_basic), diff(ci_perc), diff(ci_bca))
  )
  
  list(
    tabel_ci = hasil_ci,
    z0 = z0,
    a_topi = a_topi,
    alpha_1 = alpha_1,
    alpha_2 = alpha_2
  )
}

ci_ratio_res <- hitung_ci_bootstrap(boot_ratio, jk_ratio, alpha = 0.05)
cat("=== TABEL 4: PERBANDINGAN 4 INTERVAL KEPERCAYAAN 95% (theta_ratio) ===\n")
print(ci_ratio_res$tabel_ci, digits = 6)
cat(sprintf("Parameter BCa -> z0 = %.6f | a_topi (Jackknife) = %.6f | alpha1 = %.6f
            | alpha2 = %.6f\n",
            ci_ratio_res$z0, ci_ratio_res$a_topi, ci_ratio_res$alpha_1,
            ci_ratio_res$alpha_2))


## -----------------------------------------------------------------------------
# Tantanga 5: Eksplorasi Fenomena Keruntuhan Metode

jk_risk   <- jackknife_bivariat(data_turbin$X, data_turbin$Y, stat_risk)
boot_risk <- boots_pairwise(data_turbin$X, data_turbin$Y, stat_risk, B = 2000, seed = 2026)

tabel_risk <- data.frame(
  Metode            = c("Jackknife LOO (n=15)", "Bootstrap Pairwise (B=2000)"),
  Estimasi_Asli     = c(jk_risk$theta_topi, boot_risk$theta_topi),
  Estimasi_Bias     = c(jk_risk$bias, boot_risk$bias),
  Standard_Error    = c(jk_risk$se, boot_risk$se),
  Jumlah_Nilai_Unik = c(length(unique(round(jk_risk$theta_i, 6))),
                        length(unique(round(boot_risk$theta_bintang, 6))))
)

cat("=== TABEL 5: PERBANDINGAN JACKKNIFE VS BOOTSTRAP PADA Q_0.90(X) ===\n")
print(tabel_risk, digits = 6)

cat("\nDistribusi Frekuensi Replikasi Jackknife untuk Q_0.90(X):\n")
print(table(round(jk_risk$theta_i, 4)))

# Grafik Diagnostik 2: Perbandingan Sebaran Replikasi Q_0.90(X)
par(mfrow = c(1, 2), mar = c(5, 4.5, 4, 2))

# Panel Kiri: Keruntuhan Diskret Jackknife LOO
jk_tab <- table(round(jk_risk$theta_i, 4))
bp <- barplot(
  jk_tab, col = "#E63946", border = "white",
  ylim = c(0, 15),
  xlab = expression(paste("Nilai Replikasi Jackknife ", hat(theta)[(i)])),
  ylab = "Frekuensi (dari n = 15)",
  main = "Jackknife LOO pada Q_0.90(X)\n(Keruntuhan: Hanya 3 Nilai Diskret)",
  cex.main = 0.9,
  cex.lab = 0.9
)
text(bp, jk_tab + 0.7, labels = paste0(jk_tab, "x"), font = 2, col = "#1D3557")

# Panel Kanan: Rekonstruksi Distribusi Empiris Bootstrap
hist(
  boot_risk$theta_bintang, breaks = 25, col = "#457B9D", border = "white",
  xlab = expression(paste("Nilai Replikasi Bootstrap ", hat(theta)[b]^"*")),
  ylab = "Frekuensi (dari B = 2000)",
  main = "Pairwise Bootstrap pada Q_0.90(X)\n(Rekonstruksi Sebaran Empiris)",
  cex.main = 0.9,
  cex.lab = 0.9
)
abline(v = boot_risk$theta_topi, col = "#D90429", lwd = 2.5, lty = 2)
legend("topright", legend = sprintf("Q_0.90 Asli = %.2f", boot_risk$theta_topi),
       col = "#D90429", lty = 2, lwd = 2.5, bty = "n")


