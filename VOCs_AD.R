##### VOCs analysis ####
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(janitor)
library(ggplot2)
# library vegan
library(permute)
library(lattice)
library(vegan)
# library test Post-hoc
library(emmeans)
library(performance)
library(rstatix)
library(glmmTMB)
library(DHARMa)
library(sessioninfo)

setwd("~/Documents/Master /Thèse Master/Terrain/VOCs")

##### Paramètres #####
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4")
 d <- read_excel("Vocs_R.xlsx", col_names = FALSE, na = c("NA", ""))
smp <- 2:ncol(d)
Vocs <- d[-(1:2), ]
names(Vocs) <- c("compound",
                 paste(unlist(d[1, smp]), unlist(d[2, smp]), sep = "__"))


terpenes <- c("alpha-pinene", "beta-Terpinene", "3-carene", "D-Limonene")

Vocs4 <- Vocs %>%
  mutate(compound = trimws(compound)) %>%
  filter(compound %in% terpenes) %>%
  pivot_longer(-compound, names_to = c("sampling", "plant"),
               names_sep = "__", values_to = "area") %>%
  filter(sampling == "S4") %>%
  mutate(area = replace_na(as.numeric(area), 0)) %>%
  group_by(plant) %>%
  summarise(total = sum(area), .groups = "drop") %>%
  mutate(treatment = factor(sub("^(Mx[124]|FB|OSR|Ex).*$", "\\1", plant),
                            levels = c("OSR", "FB", "Mx1", "Mx2", "Mx4", "Ex")))


#### GLM - sur le total ##### 
mod_vocs <- glmmTMB(total ~ treatment, family = tweedie(link = "log"), data = Vocs4)

# Assumptions 
res <-simulateResiduals(mod_vocs, n = 1000)

#qqplot + residus
plot(res)                                  

# Homogénéité
plotResiduals(res, form = Vocs4$treatment)          # homogénéité 
testCategorical(res, catPred = Vocs4$treatment)     # homogénéité

testDispersion(res)                                 # dispersion ok
testZeroInflation(res)                              # modélisation des 0 ok
testOutliers(res, type = "bootstrap")               #  valeurs abérante non significatif 
mod_vocs$sdr$pdHess                                 #  convergence -> true 

# test et post-hoc - pas significatif 
anova <- anova(update(mod_vocs, . ~ 1), mod_vocs)   # modèle ss trt (modèle nul) vs mon modèle et comparaison -> test du rapport de vraisemblance 
p_lab <- sprintf("Lrt : χ² = %.2f, ddl = %d, p = %.3f",
                 anova$Chisq[2], anova$`Chi Df`[2], anova$`Pr(>Chisq)`[2])

emm_vocs <- as.data.frame(emmeans(mod_vocs, ~ treatment, type = "response"))
names(emm_vocs)[names(emm_vocs) %in% c("asymp.LCL", "lower.CL")] <- "lcl"
names(emm_vocs)[names(emm_vocs) %in% c("asymp.UCL", "upper.CL")] <- "ucl"

ct <- contrast(emmeans(mod_vocs, ~ treatment, type = "response"),
               "trt.vs.ctrl", ref = "OSR")
ct
confint(ct)
p_lab

FB <- contrast(emmeans(mod_vocs, ~ treatment, type = "response"),   # pas de diff
               "trt.vs.ctrl", ref = "FB")
FB 
##### Graphique ####
Vocs4$treatment <- factor(Vocs4$treatment,
                          levels = c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4"))

trt_levels <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")
terpenes   <- c("alpha-pinene", "beta-Terpinene", "3-carene", "D-Limonene")
labels_fr  <- c("alpha-pinene"   = "α-pinène",
                "beta-Terpinene" = "β-terpinène",
                "3-carene"       = "3-carène",
                "D-Limonene"     = "limonène")


# graphique - barplot VOCs tot

moy <- Vocs4 %>%
  group_by(treatment) %>%
  summarise(mean = mean(total), se = sd(total) / sqrt(n()))

vocs_total <- ggplot(moy, aes(treatment, mean)) +
  geom_col(width = 0.65, fill = "#F36C5F", colour = "black") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.25) +
  scale_x_discrete(labels = noms_trt) +
  labs(x = "Treatment",
       y = "Total VOC intensity (ng/gDW/h)") +
  theme_bw()

vocs_total
ggsave("vocs_total.pdf", vocs_total, width = 16, height = 14, units = "cm", dpi = 300)

# trt vs OSR (IC 95 %, Dunnett)
ct <- as.data.frame(confint(contrast(emmeans(mod_vocs, ~ treatment, type = "response"),
                                     "trt.vs.ctrl", ref = "OSR")))

#### Permanova sur les proportions #####
paires <- list(c("OSR","FB"), c("OSR","Ex"), c("OSR","Mx1"), c("OSR","Mx2"), c("OSR","Mx4"),
               c("FB","Ex"), c("FB","Mx1"), c("FB","Mx2"), c("FB","Mx4"))

prop_S4 <- Vocs %>%
  mutate(compound = trimws(compound)) %>%
  filter(compound %in% terpenes) %>%
  pivot_longer(-compound, names_to = c("sampling", "plant"),
               names_sep = "__", values_to = "area") %>%
  filter(sampling == "S4") %>%
  mutate(area = replace_na(as.numeric(area), 0),
         treatment = factor(sub("^(Mx[124]|FB|OSR|Ex).*$", "\\1", plant),
                            levels = trt_levels)) %>%
  group_by(plant) %>%
  filter(sum(area) > 0) %>%                 # 1 plante sans aucun terpène est exclue (FB)
  mutate(prop = area / sum(area)) %>%
  ungroup() %>%
  dplyr::select(plant, treatment, compound, prop) %>%
  pivot_wider(names_from = compound, values_from = prop)

m_prop <- as.matrix(prop_S4[, terpenes])

set.seed(42)
permutest(betadisper(vegdist(m_prop, "bray"), prop_S4$treatment),  # dispersion non significative 
          permutations = 9999)

adonis2(m_prop ~ treatment, data = prop_S4, method = "bray", permutations = 9999)

pw <- do.call(rbind, lapply(paires, function(p) {
  sub <- droplevels(prop_S4[prop_S4$treatment %in% p, ])
  a <- adonis2(as.matrix(sub[, terpenes]) ~ treatment, data = sub,
               method = "bray", permutations = 9999)
  data.frame(paire = paste(p, collapse = " vs "),
             R2 = round(a$R2[1], 2), p = a$`Pr(>F)`[1])
}))
pw$p_holm <- p.adjust(pw$p, "holm")
pw
#### GLM par composé -> les quantités #####
s4_long <- Vocs %>%
  mutate(compound = trimws(compound)) %>%
  filter(compound %in% terpenes) %>%
  pivot_longer(-compound, names_to = c("sampling", "plant"),
               names_sep = "__", values_to = "area") %>%
  filter(sampling == "S4") %>%
  mutate(area      = replace_na(as.numeric(area), 0),
         treatment = factor(sub("^(Mx[124]|FB|OSR|Ex).*$", "\\1", plant),
                            levels = trt_levels),
         compound  = factor(compound, levels = terpenes,
                            labels = c("α-pinène", "β-terpinène", "3-carène", "limonène")))

quantite_comp <- lapply(levels(s4_long$compound), function(cp) {
  d  <- filter(s4_long, compound == cp)
  m1 <- glmmTMB(area ~ treatment, family = tweedie(link = "log"), data = d)
  m0 <- update(m1, . ~ 1)  
  a  <- anova(m0, m1)                                                               # compare un modèle avec trt et un modèle ss, si celui avec s'ajuste nettement mieux que celui ss, ça veut dire que y'a un effet du trt
  r  <- simulateResiduals(m1, n = 1000)
  data.frame(compound  = cp,
             chisq     = round(a$Chisq[2], 2),
             df        = a$`Chi Df`[2],
             p         = a$`Pr(>Chisq)`[2],
             converge  = isTRUE(m1$sdr$pdHess),
             p_KS      = testUniformity(r, plot = FALSE)$p.value,                  #pas respectée pour tous α-pinène"
             p_disp    = testDispersion(r, plot = FALSE)$p.value)                  # pas respectée pour tous α-pinène", "β-terpinène"
}) %>% bind_rows() %>%
  mutate(p_FDR = p.adjust(p, method = "BH"))
quantite_comp

# correction a faire pour 3-carene et b-terpinene afin de voir si assumptions respectée et si signficatif
for (cp in c("α-pinène", "β-terpinène")) {
  d  <- filter(s4_long, compound == cp)
  m1 <- glmmTMB(area ~ treatment, dispformula = ~ treatment,
                family = tweedie(link = "log"), data = d)
  m0 <- glmmTMB(area ~ 1,         dispformula = ~ treatment,
                family = tweedie(link = "log"), data = d)
  r  <- simulateResiduals(m1, n = 1000)
  cat("\n=====", cp, "=====\n")
  print(anova(m0, m1))
  cat("converge :", isTRUE(m1$sdr$pdHess),
      "| KS :", round(testUniformity(r, plot = FALSE)$p.value, 3),
      "| dispersion :", round(testDispersion(r, plot = FALSE)$p.value, 3), "\n")
}

# Comparaisons vs OSR et vs FB, correction de Holm sur les 9
for (cp in c("β-terpinène", "3-carène")) {
  d    <- filter(s4_long, compound == cp)
  disp <- if (cp == "β-terpinène") ~ treatment else ~ 1
  m1 <- glmmTMB(area ~ treatment, dispformula = disp,
                family = tweedie(link = "log"), data = d)
  emm <- emmeans(m1, ~ treatment, type = "response")
  
  ct_osr <- contrast(emm, "trt.vs.ctrl", ref = "OSR")                  # 5 comparaisons
  ct_fb  <- contrast(emm, "trt.vs.ctrl", ref = "FB", exclude = "OSR")  # 4 comparaisons
  ct_all <- rbind(ct_osr, ct_fb, adjust = "mvt")                      # mvt sur les 9 pour que les IC soient les mêmes corrections
  
  cat("\n=====", cp, "=====\n")
  print(ct_all)
  print(confint(ct_all))
}


#### Graphique ####
# Pcoa sur les proportions 

cols_trt <- c(OSR = "#ccc", FB = "#fa85b9", Ex = "#2196f3",
          Mx1 = "#F7F056", Mx2 = "#99ff66", Mx4 = "#015f03")

pcoa_res <- cmdscale(vegdist(m_prop, "bray"), k = 2, eig = TRUE)
var_expl <- round(100 * pcoa_res$eig[1:2] / sum(pcoa_res$eig[pcoa_res$eig > 0]), 1)
pts_pcoa <- data.frame(PC1 = pcoa_res$points[, 1], PC2 = pcoa_res$points[, 2],
                       treatment = prop_S4$treatment)
centres_pcoa <- pts_pcoa %>%
  group_by(treatment) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

fleches_pcoa <- data.frame(cor(m_prop, pcoa_res$points[, 1:2]) * 0.4,
                           compose = c("α-pinene", "β-terpinene", "3-carene", "D-limonene"))
names(fleches_pcoa)[1:2] <- c("PC1", "PC2")

Vocs_pcoa <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(data = pts_pcoa, aes(PC1, PC2, colour = treatment),          # plantes
             size = 1.8, alpha = 0.35) +
  geom_segment(data = fleches_pcoa, aes(0, 0, xend = PC1, yend = PC2),
               colour = "grey40", arrow = arrow(length = unit(0.2, "cm"))) +
  geom_text(data = fleches_pcoa, aes(PC1 * 1.15, PC2 * 1.15, label = compose),
            colour = "grey30", size = 3.5, fontface = "italic") +
  geom_point(data = centres_pcoa, aes(PC1, PC2, colour = treatment), size = 5) +  # centres
  geom_text(data = centres_pcoa,
            aes(PC1, PC2, label = noms_trt[as.character(treatment)], colour = treatment),
            vjust = -1.2, fontface = "bold", size = 4) +
  scale_colour_manual(values = cols_trt, guide = "none") +
  coord_fixed() +
  labs(x = paste0("PCo1 (", var_expl[1], " %)"),
       y = paste0("PCo2 (", var_expl[2], " %)")) +
  theme_bw() + theme(panel.grid = element_blank())
Vocs_pcoa


#### graphique  composition avec sign ####
resume <- s4_long %>%
  group_by(compound, treatment) %>%
  summarise(moy = mean(area), se = sd(area) / sqrt(n()), .groups = "drop") %>%
  mutate(treatment = factor(treatment, levels = trt_levels))

etoiles <- data.frame(
  compound  = c("β-terpinène", "3-carène", "3-carène"),
  treatment = c("Mx4",         "FB",       "Mx4"),
  lab       = c("*",           "**",       "*")       # p = 0.023 ; 0.004 ; 0.033
) %>%
  mutate(treatment = factor(treatment, levels = trt_levels),
         compound  = factor(compound, levels = levels(s4_long$compound))) %>%
  left_join(resume, by = c("compound", "treatment"))

fig_comp <- ggplot(resume, aes(treatment, moy)) +
  geom_col(width = 0.6, fill = "#F36C5F", colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = moy - se, ymax = moy + se), width = 0.2, linewidth = 0.4) +
  geom_text(data = etoiles, aes(treatment, moy + se, label = lab),
            vjust = -0.3, size = 5) +
  facet_wrap(~ compound, ncol = 2, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_x_discrete(labels = noms_trt) +
  labs(x = "Treatment",
       y = "Intensity (ng/g/DW/h)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
fig_comp

ggsave("fig_comp.pdf", fig_comp, width = 16, height = 14, units = "cm", dpi = 300)

session_info()

