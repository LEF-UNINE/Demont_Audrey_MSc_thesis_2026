#### pH analysis ####
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(janitor)
library(ggplot2)
library(Matrix)
library(lme4)
library(lmerTest)
library(purrr)
library(car)
library(emmeans)
library(performance)
library(rstatix)
library(sessioninfo)

setwd("~/Documents/Master /Thèse Master/Terrain/pH")
ph <- read_excel("pH_R.xlsx")

#### Paramètres ####
cols <- c(OSR = "#ccc", FB = "#fa85b9", Ex = "#2196f3",
          Mx1 = "#F7F056", Mx2 = "#99ff66", Mx4 = "#015f03")

trt_ordre <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4")


  ph <- ph |>
  filter(Stage %in% c("S3", "S4", "S5"), Treatment != "Control") |>
  # filter(has_CHN_match) |>  # <- decommenter pour restreindre aux 6 pots communs avec le CHN
  mutate(
    Treatment = factor(Treatment),
    Stage     = factor(Stage, levels = c("S3", "S4", "S5")),
    Pot       = factor(paste(Treatment, Replicate, sep = "_"))
  )

ph$Treatment <- factor(ph$Treatment,
                           levels = c("OSR", "FB", "Mx1", "Mx2", "Mx4", "Ex"))

#### Modèle ####
hist(ph$pH)
hist(log(ph$pH +1))
# Modèle 
lmer_ph <- lmer(pH ~ Treatment * Stage + (1 | Pot), data = ph)

# Diagnostics 
ph$resid_ph  <- residuals(lmer_ph)     # résidus du BON modèle
ph$fitted_ph <- fitted(lmer_ph)

plot(lmer_ph, main = "Résidus vs ajustés - pH")
qqnorm(ph$resid_ph, main = "QQ-plot résidus - pH"); qqline(ph$resid_ph)
qqnorm(ranef(lmer_ph)$Pot[, 1], main = "QQ-plot effets aléatoires Pot") 
qqline(ranef(lmer_ph)$Pot[, 1])
boxplot(resid_ph ~ Treatment * Stage, data = ph, las = 2, cex.axis = 0.7)

shapiro.test(ph$resid_ph)                         
leveneTest(resid_ph ~ Treatment, data = ph)       
leveneTest(resid_ph ~ Stage,     data = ph)

performance::check_model(lmer_ph)
performance::check_outliers(lmer_ph)


#### Test de sensibilité ####
# résidus pas normaux 
ph$resid_ph <- residuals(lmer_ph)        

ph |>                                   
  dplyr::arrange(dplyr::desc(resid_ph)) |>
  dplyr::select(Pot, Stage, pH, resid_ph) |>
  head(6) 

pots_ext <- order(ph$resid_ph, decreasing = TRUE)[1:6]  
ph_sens  <- ph[-pots_ext, ]                             
lmer_sens <- lmer(pH ~ Treatment * Stage + (1 | Pot), data = ph_sens) 

shapiro.test(residuals(lmer_sens))  
qqnorm(residuals(lmer_sens)); qqline(residuals(lmer_sens))

anova(lmer_ph)
anova(lmer_sens)

d_full <- as.data.frame(summary(contrast(emmeans(lmer_ph,   ~ Treatment | Stage),
                                         "trt.vs.ctrl", ref = "OSR"), infer = c(TRUE, TRUE)))
d_sens <- as.data.frame(summary(contrast(emmeans(lmer_sens, ~ Treatment | Stage),
                                         "trt.vs.ctrl", ref = "OSR"), infer = c(TRUE, TRUE)))

comparaison <- data.frame(    
  contrast   = d_full$contrast,
  Stage      = d_full$Stage,
  est_complet = round(d_full$estimate, 3),
  p_complet   = round(d_full$p.value, 4),
  est_sans6   = round(d_sens$estimate, 3),
  p_sans6     = round(d_sens$p.value, 4)
)
comparaison


####Test####
anova(lmer_ph, type = 2) 


# Test post-hoc
#stage
lv <- levels(ph$Treatment)
emm_st <- emmeans(lmer_ph, ~ Stage | Treatment)

sampling <- pairs(emm_st)     
sampling_ic <- as.data.frame(confint(sampling))
emm_ts <- emmeans(lmer_ph, ~ Treatment | Stage)
dunnett <- contrast(emm_ts, "trt.vs.ctrl", ref = "OSR")
dunnett_ic  <- as.data.frame(confint(dunnett))              
dunnett_osr_tab <- as.data.frame(summary(dunnett, infer = c(TRUE, TRUE)))

dunnett_fb <- contrast(emm_ts, "trt.vs.ctrl", ref = which(lv == "FB"),
                       exclude = which(lv == "OSR"))
dunnett_fb_ic <- as.data.frame(confint(dunnett_fb))             #
dunnett_fb_tab <- as.data.frame(summary(dunnett_fb, infer = c(TRUE, TRUE)))


##### Graphique #####
dunnett_ic$contrast <- factor(dunnett_ic$contrast,
                              levels = rev(c("FB - OSR","Ex - OSR", "Mx1 - OSR", "Mx2 - OSR", "Mx4 - OSR")))
ggplot(dunnett_ic, aes(x = estimate, y = contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower.CL, xmax = upper.CL),
                width = 0.2, orientation = "y") +
  geom_point(size = 2.5) +
  facet_wrap(~ Stage, ncol = 3) +
  labs(x = "Différence de pH vs OSR (IC 95 %, ajustement Dunnett)",
       y = NULL) +
  theme_bw()


#### graphique boxplot par stade ####
ph$Treatment <- factor(ph$Treatment, levels = trt_ordre)
lv <- levels(ph$Treatment)
largeur <- 0.8                                     

# étoile OSR
etoiles <- dunnett_osr_tab |>
  mutate(Treatment = trimws(sub("-\\s*OSR", "", contrast)),
         sig = as.character(cut(p.value, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                labels = c("***", "**", "*", "")))) |>
  filter(sig != "") |>
  left_join(ph |> group_by(Treatment, Stage) |>
              summarise(y = max(pH) + 0.07, .groups = "drop") |>
              mutate(Treatment = as.character(Treatment)),
            by = c("Treatment", "Stage")) |>
  mutate(x = as.numeric(Stage) +
           (match(Treatment, lv) - (length(lv) + 1) / 2) * largeur / length(lv))
# etoile FB
dieses <- dunnett_fb_tab |>
  mutate(Treatment = trimws(sub("-\\s*FB", "", contrast)),
         sig = as.character(cut(p.value, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                labels = c("###", "##", "#", "")))) |>
  filter(sig != "") |>
  left_join(ph |> group_by(Treatment, Stage) |>
              summarise(y = max(pH) + 0.07, .groups = "drop") |>
              mutate(Treatment = as.character(Treatment)),
            by = c("Treatment", "Stage")) |>
  mutate(x = as.numeric(Stage) +
           (match(Treatment, lv) - (length(lv) + 1) / 2) * largeur / length(lv))

pH_sampling <- ggplot(ph, aes(Stage, pH, fill = Treatment)) +
  geom_boxplot(position = position_dodge(largeur), width = 0.7,
               outlier.shape = NA, alpha = 0.85, key_glyph = "rect") +
  geom_text(data = etoiles, aes(x = x, y = y, label = sig),
            inherit.aes = FALSE, size = 5) +
  geom_text(data = dieses, aes(x = x, y = y, label = sig),
            inherit.aes = FALSE, size = 4) +
  scale_fill_manual(values = cols, breaks = trt_ordre, labels = noms_trt) +
  labs(x = "Sampling", y = "Soil pH (H2O)", fill = "Treatment") +
  theme_classic() +
  theme(legend.position = "right")

pH_sampling
ggsave("pH_sampling.pdf", pH_sampling, width = 16, height = 14, units = "cm", dpi = 300)

session_info()