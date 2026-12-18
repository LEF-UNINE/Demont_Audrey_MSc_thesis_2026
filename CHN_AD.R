########## CHN analysis ###########
library(readxl)
library(dplyr)
library(ggplot2)
library(lme4)
library(Matrix)
library(lmerTest)
library(car)
library(nlme)
library(performance)
library(see)
library(emmeans)
library(ggpubr)
library(sessioninfo)

setwd("~/Documents/Master /Thèse Master/Terrain/CHN")
chn <- read_excel("CHN_R.xlsx")

#### Paramètres ####
couleurs_trt <- c(OSR = "#ccc", FB = "#fa85b9", Ex = "#2196f3",
                  Mx1 = "#F7F056", Mx2 = "#99ff66", Mx4 = "#015f03")
trt_ordre <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4")



chn_mod <- chn %>%
  filter(Stage %in% c("S3", "S4", "S5"), Treatment != "Control") %>% 
  mutate(
    Treatment = factor(Treatment),
    Stage = factor(Stage, levels= c("S3", "S4", "S5")),
    Pot = interaction(Treatment, Replicate, drop = TRUE)
  )

#### Carbone ####
# modèle 
mod_C <- lmer(Carbone_pct ~ Treatment * Stage + (1 | Pot), data = chn_mod)
anova(mod_C, type = 2)
emm_stage_C <- emmeans(mod_C, ~ Stage)
pairs(emm_stage_C, adjust = "tukey")

# Diagnostic normalité - C 
hist(chn_mod$Carbone_pct)
par(mfrow= c(1,2))
qqnorm(resid(mod_C), main = "QQ-plot residus - Carbon"); qqline(resid(mod_C))
plot(fitted(mod_C), resid(mod_C), main = "Residus vs valeurs ajustees- Carbon")

res_C <- residuals(mod_C)
shapiro.test(res_C) # suit une normalité :)

## Homogénéité des variances ## 
chn_mod$resid_C <- residuals(mod_C)
leveneTest(resid_C ~ Treatment, data = chn_mod) # homogénéité 
leveneTest(resid_C ~ Stage, data = chn_mod) # hétérogénéité
chn_mod$grp <- interaction(chn_mod$Treatment, chn_mod$Stage) #  homogénéité 
leveneTest(resid_C ~ grp, data = chn_mod)

chn_mod |> group_by(Stage) |>
  summarise(sd_residus = sd(resid_C), sd_C = sd(Carbone_pct))     # contrôle des variances ->ok pour anova 

#### Graphique Carbone ####

ggplot(chn_mod, aes(x = Treatment, y = Carbone_pct, fill = Stage)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    title = "Organic carbon (%) by treatment and stage",
    x = "Treatment",
    y = "Organic carbon (%)",
    fill = "Stage"
  ) +
  scale_fill_manual(
    values = c(
      "S3" = "#EFE696",
      "S4" = "#F36C5F",
      "S5" = "#99cc99"
    )
  ) +
  theme_minimal()
# grahhique étoile 

pw <- as.data.frame(pairs(emm_stage_C, adjust = "tukey")) |>
  mutate(group1 = substr(contrast, 1, 2),
         group2 = substr(contrast, 6, 7),
         p.signif = case_when(p.value < 0.001 ~ "***",
                              p.value < 0.01  ~ "**",
                              p.value < 0.05  ~ "*",
                              TRUE            ~ "ns"),
         y.position = max(chn_mod$Carbone_pct) + c(1, 3, 5))

CHN_C_sampling <- ggplot(chn_mod, aes(x = Stage, y = Carbone_pct)) +
  geom_boxplot(fill = "grey90", outlier.shape = NA) +
  geom_jitter(aes(colour = Treatment), width = 0.15, alpha = 0.7) +
  scale_colour_manual(values = couleurs_trt, labels = noms_trt, breaks = trt_ordre) +
  stat_pvalue_manual(pw, label = "p.signif", tip.length = 0.01) +
  labs(x = "Sampling", y = "Organic carbon (%)") +
  theme_minimal()
CHN_C_sampling
ggsave("CHN_C_sampling.pdf", CHN_C_sampling, width = 16, height = 14, units = "cm", dpi = 300)


#### Azote ####
# modèle N
chn_mod$Treatment <- factor(chn_mod$Treatment, levels = c("OSR", "FB", "Mx1", "Mx2", "Mx4", "Ex"))
mod_N <- lmer(Azote_pct ~ Treatment * Stage + (1 | Pot), data = chn_mod)

anova(mod_N, type = 2)

emm_N <- emmeans(mod_N, ~ Stage)
pairs(emm_N, adjust = "tukey")
emm_N2 <- emmeans(mod_N, ~ Stage | Treatment)
pairs(emm_N2, adjust = "tukey")

emm_N3 <- emmeans(mod_N, ~ Treatment | Stage)
lv <- levels(chn_mod$Treatment)        # OSR, FB, Mx1, Mx2, Mx4, Ex

# Dunnett contre OSR
dunnett_N         <- contrast(emm_N3, method = "trt.vs.ctrl", ref = which(lv == "OSR"), adjust = "mvt")
dunnett_osr_tab_N <- as.data.frame(summary(dunnett_N, infer = c(TRUE, TRUE)))

# Dunnett contre FB, OSR exclu
dunnett_fb_N      <- contrast(emm_N3, "trt.vs.ctrl",
                              ref     = which(lv == "FB"),
                              exclude = which(lv == "OSR"),
                              adjust  = "mvt")
dunnett_fb_tab_N  <- as.data.frame(summary(dunnett_fb_N, infer = c(TRUE, TRUE)))

dunnett_N
dunnett_fb_N
# moyenne 
chn_mod |>
  filter(Stage == "S3") |>
  group_by(Treatment) |>
  summarise(moy = mean(Azote_pct), sd = sd(Azote_pct), n = n(),
            dates = paste(unique(Date_CHN), collapse = ", "))


# Diagnostic normalité - N 
hist(chn_mod$Azote_pct)
par(mfrow= c(1,2))
qqnorm(resid(mod_N), main = "QQ-plot residus - Nitrogen"); qqline(resid(mod_N))
plot(fitted(mod_N), resid(mod_N), main = "Residus vs valeurs ajustees- Nitrogen")

res_N <- residuals(mod_N)
shapiro.test(res_N) #  normalité

chn_mod$resid_N <- residuals(mod_N)
leveneTest(resid_N ~ Treatment, data = chn_mod) # homogénéité 
leveneTest(resid_N ~ Stage, data = chn_mod) 
chn_mod$grp <- interaction(chn_mod$Treatment, chn_mod$Stage) # homogénéité 
leveneTest(resid_N ~ grp, data = chn_mod)


#### Graphique N ####
ggplot(chn_mod, aes(x = Treatment, y = Azote_pct, fill = Stage)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    title = "Total nitrogen (%) by treatment and stage",
    x = "Treatment",
    y = "Total nitrogen (%)",
    fill = "Stage"
  ) +
  scale_fill_manual(
    values = c(
      "S3" = "#EFE696",
      "S4" = "#F36C5F",
      "S5" = "#99cc99"
    )
  ) +
  theme_minimal()

ggplot(chn_mod, aes(x = Stage, y = Azote_pct, fill = Treatment)) +
  geom_boxplot(width = 0.7) +
  scale_fill_manual(values = couleurs_trt, labels = noms_trt) +
  labs(
    x = "Sampling", y = "Total nitrogen (%)",
  ) +
  theme_minimal()

# Graphique N sig
chn_mod$Treatment <- factor(chn_mod$Treatment, levels = trt_ordre)
lv <- levels(chn_mod$Treatment)
lv_N <- lv
largeur <- 0.8
# étoiles OSR
etoiles_N <- dunnett_osr_tab_N |>
  mutate(Treatment = trimws(sub("-\\s*OSR", "", contrast)),
         sig = as.character(cut(p.value, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                labels = c("***", "**", "*", "")))) |>
  filter(sig != "") |>
  left_join(chn_mod |> group_by(Treatment, Stage) |>
              summarise(y = max(Azote_pct) + 0.03, .groups = "drop") |>
              mutate(Treatment = as.character(Treatment)),
            by = c("Treatment", "Stage")) |>
  mutate(x = as.numeric(Stage) +
           (match(Treatment, lv_N) - (length(lv_N) + 1) / 2) * largeur / length(lv_N))

# # FB
dieses_N <- dunnett_fb_tab_N |>
  mutate(Treatment = trimws(sub("-\\s*FB", "", contrast)),
         sig = as.character(cut(p.value, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                labels = c("###", "##", "#", "")))) |>
  filter(sig != "") |>
  left_join(chn_mod |> group_by(Treatment, Stage) |>
              summarise(y = max(Azote_pct) + 0.03, .groups = "drop") |>
              mutate(Treatment = as.character(Treatment)),
            by = c("Treatment", "Stage")) |>
  mutate(x = as.numeric(Stage) +
           (match(Treatment, lv_N) - (length(lv_N) + 1) / 2) * largeur / length(lv_N))

# graphique
CHN_N_sampling <- ggplot(chn_mod, aes(Stage, Azote_pct, fill = Treatment)) +
  geom_boxplot(position = position_dodge(largeur), width = 0.7,
               outlier.shape = NA, alpha = 0.85, key_glyph = "rect") +
  geom_text(data = etoiles_N, aes(x = x, y = y, label = sig),
            inherit.aes = FALSE, size = 5) +
  geom_text(data = dieses_N, aes(x = x, y = y, label = sig),
            inherit.aes = FALSE, size = 4) +
  scale_fill_manual(values = couleurs_trt, labels = noms_trt) +
  labs(x = "Sampling", y = "Total nitrogen (%)", fill = "Treatment") +
  theme_classic() +
  theme(legend.position = "right")

CHN_N_sampling

ggsave("CHN_N_sampling.pdf", CHN_N_sampling, width = 16, height = 14, units = "cm", dpi = 300)

#### rapport C/N ####
# Modèle ratio C/N 
mod_CN <- lmer(CN ~Treatment * Stage + (1|Pot), data = chn_mod)
anova(mod_CN, type = 2)
car::Anova(mod_CN, type = 2, test.statistic = "F")
summary(mod_CN)

emm_stage_CN <- emmeans(mod_CN, ~ Stage)
pairs(emm_stage_CN)

# Assumptions
hist(chn_mod$CN)
par(mfrow= c(1,2))
qqnorm(resid(mod_CN), main = "QQ-plot residus - CN"); qqline(resid(mod_CN))
plot(fitted(mod_CN), resid(mod_CN), main = "Residus vs valeurs ajustees- CN")

res_CN <- residuals(mod_CN)
shapiro.test(res_CN) # normalité

chn_mod$resid_CN <- residuals(mod_CN)
leveneTest(resid_CN ~ Treatment, data = chn_mod)           
leveneTest(resid_CN ~ Stage, data = chn_mod)              

#### graphique C:N ####
emm <- emmeans(mod_CN, ~ Stage)
pw  <- as.data.frame(pairs(emm, adjust = "tukey")) |>
  mutate(group1 = substr(contrast, 1, 2), group2 = substr(contrast, 6, 7),
         p.signif = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**", p.value < 0.05 ~ "*", TRUE ~ "ns"),
         y.position = max(chn_mod$CN) + diff(range(chn_mod$CN)) * c(0.05, 0.12, 0.19))

CHN_CN_sampling <- ggplot(chn_mod, aes(Stage, CN)) +
  geom_boxplot(fill = "grey90", outlier.shape = NA) +
  geom_jitter(aes(fill = Treatment), shape = 21, colour = "grey30", width = 0.15, alpha = 0.8, size = 1.8) +
  scale_fill_manual(values = couleurs_trt, labels = noms_trt) +
  stat_pvalue_manual(pw, label = "p.signif", tip.length = 0.01, hide.ns = TRUE) +
  labs(x = "Sampling", y = "C/N ratio", fill = NULL) +
  theme_classic()

CHN_CN_sampling
ggsave("CHN_CN_sampling.pdf", CHN_CN_sampling, width = 14, height = 11, units = "cm", dpi = 300)

# Graphique C/N
ggplot(chn_mod, aes(x = Stage, y = CN, fill = Treatment)) +
  geom_boxplot(width = 0.7) +
  labs(
    title = "CN by treatment and stage",
    x = "Stage",
    y = "CN",
    fill = "Treatment"
  ) +
  scale_fill_manual(values = couleurs_trt) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11)
  )

ggplot(chn_mod, aes(x = Treatment, y = CN, fill = Stage)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(title = "C/N by treatment and stage", x = "Treatment", y = "C/N", fill = "Stage") +
  scale_fill_manual(values = c("S3" = "#EFE696", "S4" = "#F36C5F", "S5" = "#99cc99")) +
  theme_minimal()

# graphique étoile 
pw <- as.data.frame(pairs(emm_stage_CN, adjust = "tukey")) |>
  mutate(group1 = substr(contrast, 1, 2),
         group2 = substr(contrast, 6, 7),
         p.signif = case_when(p.value < 0.001 ~ "***",
                              p.value < 0.01  ~ "**",
                              p.value < 0.05  ~ "*",
                              TRUE            ~ "ns"),
         y.position = max(chn_mod$Carbone_pct) + c(1, 3, 5))

ggplot(chn_mod, aes(x = Stage, y = Carbone_pct)) +
  geom_boxplot(fill = "grey90", outlier.shape = NA) +
  geom_jitter(aes(colour = Treatment), width = 0.15, alpha = 0.7) +
  scale_colour_manual(values = couleurs_trt) +
  stat_pvalue_manual(pw, label = "p.signif", tip.length = 0.01) +
  labs(x = "Stage", y = " ratio C/N") +
  theme_minimal()

session_info()
