install.packages("readxl")  
library(readxl)
library(dunn.test)
library(dplyr)
library(ggplot2)
library(corrplot)
library(rstatix)
Se_uptake <- read_excel("Shoot_Root_samples_Se_P_S.xlsx", sheet = 1)

#shoots

# Shoots only Se
shoot_se <- subset(Se_uptake, Tissue == "Shoots")

shoot_numeric <- shoot_se %>%
  select(Se, P, S, DW, Cl, K, Ca, Ti, Mn, Fe, Co, Ni, Cu, Zn) %>%
  cor_test(method = "pearson")  # Computes r and p-values

# Your numeric data
shoot_numeric <- shoot_se %>%
  select(Se, P, S, DW, Cl, K, Ca, Ti, Mn, Fe, Co, Ni, Cu, Zn)

# Convert ALL columns to numeric 
shoot_numeric <- shoot_se %>%
  select(Se, P, S, DW, Cl, K, Ca, Ti, Mn, Fe, Co, Ni, Cu, Zn) %>%
  mutate(across(everything(), as.numeric))

# Base R: pairwise correlations with p-values
vars <- names(shoot_numeric)
n <- length(vars)
r_mat <- p_mat <- matrix(NA, n, n, dimnames = list(vars, vars))

for(i in 1:n) {
  for(j in i:n) {
    if(i == j) {
      r_mat[i,j] <- 1; p_mat[i,j] <- 0
    } else {
      x_vec <- as.numeric(shoot_numeric[[i]])
      y_vec <- as.numeric(shoot_numeric[[j]])
      test <- cor.test(x_vec, y_vec, use = "pairwise.complete.obs")
      r_mat[i,j] <- r_mat[j,i] <- round(test$estimate, 2)
      p_mat[i,j] <- p_mat[j,i] <- test$p.value
    }
  }
}

# Square matrix plot
corrplot(r_mat, p.mat = p_mat, sig.level = 0.05, 
         insig = "blank", 
         method = "color", type = "full",
         tl.col = "black", tl.cex = 0.7, 
         number.cex = 0.7, number.digits = 2, 
         addCoef.col = "black")


# Subset to just DW, Se, P and convert to numeric
dw_se_p <- shoot_se %>%
  select(DW, Se, P) %>%
  mutate(across(everything(), as.numeric))

# Check classes
print(sapply(dw_se_p, class))  

# Pairwise correlations with p-values (4x4 matrix)
vars <- names(dw_se_p)
n <- length(vars)
r_mat <- p_mat <- matrix(NA, n, n, dimnames = list(vars, vars))

for(i in 1:n) {
  for(j in i:n) {
    if(i == j) {
      r_mat[i,j] <- 1; p_mat[i,j] <- 0
    } else {
      x_vec <- as.numeric(dw_se_ps[[i]])
      y_vec <- as.numeric(dw_se_ps[[j]])
      test <- cor.test(x_vec, y_vec, use = "pairwise.complete.obs")
      r_mat[i,j] <- r_mat[j,i] <- round(test$estimate, 2)
      p_mat[i,j] <- p_mat[j,i] <- test$p.value
    }
  }
}

# Plot: ONLY significant coefficients (p<0.05)
corrplot(r_mat, p.mat = p_mat, sig.level = 0.05, 
         insig = "blank", 
         method = "color", type = "upper",
         tl.col = "black", tl.cex = 0.8, 
         number.cex = 0.9, number.digits = 2, 
         addCoef.col = "black")


# Your shoots numeric data 
shoot_numeric <- shoot_se %>%
  select(Se, P, S, DW, Cl, K, Ca, Ti, Mn, Fe, Co, Ni, Cu, Zn) %>%
  mutate(across(everything(), as.numeric))

# Extract significant correlations into long table
vars <- names(shoot_numeric)
sig_corrs <- data.frame()

for(i in 1:length(vars)) {
  for(j in i:length(vars)) {
    if(i != j) {
      x_vec <- as.numeric(shoot_numeric[[vars[i]]])
      y_vec <- as.numeric(shoot_numeric[[vars[j]]])
      test <- cor.test(x_vec, y_vec, use = "pairwise.complete.obs")
      
      if(test$p.value < 0.05) {
        sig_corrs <- rbind(sig_corrs, data.frame(
          Pair = paste(vars[i], "-", vars[j]),
          Coefficient = round(test$estimate, 3),
          P_value = format.pval(test$p.value, digits = 3)
        ))
      }
    }
  }
}

# Sort by absolute coefficient strength and display
sig_corrs_sorted <- sig_corrs %>%
  mutate(abs_coef = abs(Coefficient)) %>%
  arrange(desc(abs_coef))

print("SIGNIFICANT CORRELATIONS IN SHOOTS (p < 0.05):")
print(sig_corrs_sorted)

# DOWNLOAD TABLE (CSV format - opens/downloads automatically)
write.csv(sig_corrs_sorted[,1:3], "shoots_significant_correlations.csv", row.names = FALSE)


# Split data by tissue
shoots <- subset(Se_uptake, Tissue == "Shoots")
roots <- subset(Se_uptake, Tissue == "Roots")

# Compute correlations
cor_shoot <- cor.test(shoots$Se, shoots$P)
cor_root <- cor.test(roots$Se, roots$P)

# Create the exact scatterplot
p <- ggplot() +
  # Roots (red)
  geom_point(data = roots, aes(x = Se, y = P, color = "Roots"), size = 2.5) +
  geom_smooth(data = roots, aes(x = Se, y = P), method = "lm", 
              color = "red", se = TRUE, alpha = 0.3) +
  # Shoots (blue)  
  geom_point(data = shoots, aes(x = Se, y = P, color = "Shoots"), size = 2.5) +
  geom_smooth(data = shoots, aes(x = Se, y = P), method = "lm", 
              color = "blue", se = TRUE, alpha = 0.3) +
  
  # Legend and labels
  scale_color_manual(values = c("Roots" = "red", "Shoots" = "blue")) +
  labs(title = "Se vs P correlation by tissue",
       x = "Se (µg/kg DW)", y = "P (µg/Kg DW)",
       color = "Tissue") +
  
  # R² and p-values (positioned like your plot)
  annotate("text", x = 350, y = 1100, 
           label = paste("R² =", round(cor_shoot$estimate^2, 3), 
                         "p =", format.pval(cor_shoot$p.value, digits = 2)), 
           color = "blue", size = 4, fontface = "bold") +
  annotate("text", x = 150, y = 600, 
           label = paste("R² =", round(cor_root$estimate^2, 3), 
                         "p =", format.pval(cor_root$p.value, digits = 2)), 
           color = "red", size = 4, fontface = "bold") +
  
  theme_bw() +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

print(p)
ggsave("Se_P_scatter_tissue.png", p, width=8, height=6, dpi=300)




