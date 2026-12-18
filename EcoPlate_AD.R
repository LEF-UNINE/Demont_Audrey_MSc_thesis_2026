#### EcoPlate analysis ####  
library(rstatix)
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(Matrix)
library(lme4)
library(lmerTest) 
library(emmeans) 
library(vegan)
library(car)
library(performance)
library(nlme)
library(multcomp) 
library(patchwork)
library(sessioninfo)
select <- dplyr::select
recode <- dplyr::recode

setwd("~/Documents/Master /Thèse Master/Terrain/Ecoplate /Ecoplate_S3_S4_S5")

#### paramètres #### 
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4")
H_test <- 96
H_sensibilité <- c(48,72,96,120)
seuil_richesse <- 0.25 
prelevements       <- c("S3", "S4", "S5")
ordre              <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4", "Control")
ordre_trt <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")
ordre_sans_ctrl    <- setdiff(ordre, "Control")   
autres             <- ordre_sans_ctrl[-1]         
variables          <- c("AUC", "AWCD", "richesse", "shannon")  
couleurs <- c(OSR = "#ccc", FB = "#fa85b9", Ex = "#2196f3",
              Mx1 = "#F7F056", Mx2 = "#99ff66", Mx4 = "#015f03")

guildes <- bind_rows(
  tibble(guilde = "Carbohydrates",      puits = c("A2", "A3","B2","C2","D2","E2","G1","G2","H1","H2")),
  tibble(guilde = "Carboxylic acids",   puits = c("B1","B3","E3","F2","F3","G3", "H3")),
  tibble(guilde = "Amino acids",        puits = c("A4","B4","C4","D4","E4","F4")),
  tibble(guilde = "Amines",             puits = c("G4","H4")),
  tibble(guilde = "Polymers",           puits = c("C1","D1","E1","F1")),
  tibble(guilde = "Phenolic compounds", puits = c("C3","D3")))

#### IMPORT ####
dossier <- "."
fichiers <- c(S3= "S3_Ecoplate.xlsx",
              S4= "S4_Ecoplate.xlsx", 
              S5= "S5_Ecoplate.xlsx")


ecoplate <- function(sampling) {
  chemin <- file.path(dossier, fichiers[[sampling]])
  map_dfr(excel_sheets(chemin), function(f) {
    d <- read_excel(chemin, sheet=f) [, 1:8]
    names(d) <- c("plate", "rep_id", "run", "row", "c1", "c2", "c3", "c4")
    d %>% filter(!is.na(rep_id)) %>%
      mutate(across(c1:c4, as.numeric), sampling= sampling, trt=f)
  })
}

brut <- map_dfr(names(fichiers), ecoplate) %>%
  mutate(run  = trimws(run),                        # "H2 " -> "H2"
         hour = 24 * as.integer(sub("H", "", run)), # lectures toutes les 24 h
         trt  = dplyr::recode(trt, Exudat = "Ex"),
         pot  = paste(trt, rep_id, sep = "_"))

long <- brut %>%
  pivot_longer(c1:c4, names_to = "colonne", values_to = "DO") %>%
  mutate(puits= paste0(row, sub("c", "", colonne)))

#### corrections ####
# H0_blanc: (DO - DO de A1 du puit) 

blanc <- long %>% filter(puits == "A1") %>%
  select(sampling, pot, hour, DO_blanc= DO) 

sub31 <- long %>% filter(puits != "A1") %>% # je prends tous les puits sauf le blanc A1
  left_join(blanc, by= c("sampling", "pot", "hour")) %>%
  mutate(DO_cor = pmax(DO- DO_blanc, 0)) # j'ai appliqué ma correction 


#### Indices par pot et par lecture ####
indices <- sub31 %>%
  group_by(sampling, trt, pot, hour) %>%
  summarise(n_puits  = sum(!is.na(DO_cor)),
            AWCD     = mean(DO_cor),
            richesse = sum(DO_cor > 0.25),
            shannon  = { p <- DO_cor / sum(DO_cor); -sum(p[p > 0] * log(p[p > 0])) },
            pielou   = { u <- DO_cor[DO_cor > 0.25]                      # les puits "utilisés"
            if (length(u) >= 2) { q <- u / sum(u); -sum(q * log(q)) / log(length(u)) } else NA_real_ },
            .groups = "drop") %>%
  filter(n_puits == 31)

indices$traitement <- factor(indices$trt, levels = ordre)

auc <- indices %>%
  filter(!is.na(AWCD)) %>%
  arrange(sampling, trt, pot, hour) %>%
  group_by(sampling, trt, pot) %>%
  summarise(n_lectures = n(),
            AUC = sum(diff(hour) * (head(AWCD, -1) + tail(AWCD, -1)) / 2),
            .groups = "drop")

# observation de la transformation log + 1
auc_ss_control <- auc %>%
  filter(trt != "Control")
hist(auc_ss_control$AUC)
hist(log(auc_ss_control$AUC +1))

# données totale 
donnees <- indices %>%
  filter(hour == H_test, trt != "Control") %>%
  select(sampling, trt, pot, AWCD, richesse, shannon, pielou) %>%
  left_join(auc %>% select(sampling, pot, AUC), by = c("sampling", "pot"))
donnees$traitement <- factor(donnees$trt, levels = ordre_sans_ctrl)   
donnees$sampling   <- factor(donnees$sampling)
donnees$pot <- factor(donnees$pot)

#### AUC ####
auc <- indices %>%
  filter(!is.na(AWCD)) %>%
  arrange(sampling, trt, pot, hour) %>%
  group_by(sampling, trt, pot) %>%
  summarise(n_lectures = n(),
            AUC = sum(diff(hour) * (head(AWCD, -1) + tail(AWCD, -1)) / 2),
            .groups = "drop")

hist(auc$AUC)

donnees <- indices %>%
  filter(hour == H_test, trt != "Control") %>%
  select(sampling, trt, pot, AWCD, richesse, shannon) %>%
  left_join(auc %>% select(sampling, pot, AUC), by = c("sampling", "pot"))
donnees$traitement <- factor(donnees$trt, levels = ordre_sans_ctrl)   
donnees$sampling   <- factor(donnees$sampling)
donnees$pot        <- factor(donnees$pot)
donnees$trt <- factor(donnees$trt, levels = c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4"))

table(donnees$trt, donnees$sampling)

# modèle de mon AUC
mod_auc <- lmer(AUC ~ trt * sampling + (1 | pot), data = donnees)
print(summary(mod_auc))
anova(mod_auc, type = 2)

# Diagnostics sur les résidus
qqnorm(resid(mod_auc)); qqline(resid(mod_auc))
plot(fitted(mod_auc), resid(mod_auc)); abline(h = 0, lty = 2)
boxplot(resid(mod_auc) ~ donnees$sampling)        
shapiro.test(resid(mod_auc)) #  normal
car::leveneTest(AUC ~ interaction(trt, sampling), data = donnees) # homogénéité 


# Dunnett par prélèvement - OSR
emm_auc <- emmeans(mod_auc, ~ trt | sampling)
contrast(emm_auc, "trt.vs.ctrl", ref = 1, adjust = "mvt")

emm_stage_auc <- emmeans(mod_auc, ~ sampling | trt)
# Dunnett - FB
contrast(emm_auc, "trt.vs.ctrl", ref = "FB", exclude = "OSR", adjust = "mvt", infer = TRUE)

# moyennes marginales
emm_ts <- emmeans(mod_auc, ~ trt | sampling)   
emm_st <- emmeans(mod_auc, ~ sampling | trt)   
pairs(emm_st, adjust= "tukey")
# Dunnett
dunnett    <- contrast(emm_ts, "trt.vs.ctrl", ref = "OSR")
dunnett_ic <- as.data.frame(confint(dunnett))
dunnett
dunnett_ic

#### Graphique AUC ####
ordre <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")

sig <- function(p, sym) {
  s <- as.character(cut(p, c(-Inf, .001, .01, .05, Inf), labels = c("3", "2", "1", "0")))
  strrep(sym, as.integer(s))
}

emm_auc <- emmeans(mod_auc, ~ trt | sampling)

vs_osr <- as.data.frame(contrast(emm_auc, "trt.vs.ctrl", ref = "OSR", adjust = "mvt")) %>%
  mutate(trt = sub(" - .*", "", contrast), s_osr = sig(p.value, "*")) %>%
  select(sampling, trt, s_osr)

emm_sans_osr <- emmeans(mod_auc, ~ trt | sampling,
                        at = list(trt = c("FB", "Ex", "Mx1", "Mx2", "Mx4")))
vs_fb <- as.data.frame(contrast(emm_sans_osr, "trt.vs.ctrl", ref = "FB", adjust = "mvt")) %>%
  mutate(trt = sub(" - .*", "", contrast), s_fb = sig(p.value, "#")) %>%
  select(sampling, trt, s_fb)

moy <- donnees %>%
  mutate(trt = factor(trt, levels = ordre)) %>%
  filter(!is.na(trt)) %>%
  group_by(sampling, trt) %>%
  summarise(moy = mean(AUC), es = sd(AUC) / sqrt(n()), .groups = "drop") %>%
  mutate(trt = as.character(trt)) %>%
  left_join(vs_osr, by = c("sampling", "trt")) %>%
  left_join(vs_fb,  by = c("sampling", "trt")) %>%
  mutate(trt = factor(trt, levels = ordre),
         label = paste0(replace_na(s_osr, ""), replace_na(s_fb, "")))

eco_AUC <- ggplot(moy, aes(sampling, moy, fill = trt)) +
  geom_col(position = position_dodge(.8), width = .75, colour = "black") +
  geom_errorbar(aes(ymin = moy - es, ymax = moy + es),
                position = position_dodge(.8), width = .25) +
  geom_text(aes(y = moy + es, label = s_osr),
            position = position_dodge(.8), vjust = -.1, size = 6, na.rm = TRUE) +
  geom_text(aes(y = moy + es, label = s_fb),
            position = position_dodge(.8), vjust = -1.3, size = 4, na.rm = TRUE) +
  scale_fill_manual(values = couleurs, name = "Treatment", labels = noms_trt) +
  scale_y_continuous(expand = expansion(mult = c(0, .12))) +
  labs(x = "Sampling", y = "AUC (0\u2013168 h), mean \u00b1 SE") +
  theme_bw()
eco_AUC

ggsave("eco_AUC.pdf", eco_AUC, width = 18, height = 14, units = "cm", dpi = 300)

#### Indice de Shannon ####
mod_sh <- lmer(shannon ~ traitement * sampling + (1 | pot), data = donnees)
check_model(mod_sh)

qqnorm(resid(mod_sh)); qqline(resid(mod_sh))
plot(fitted(mod_sh), resid(mod_sh)); abline(h = 0, lty = 2)
boxplot(resid(mod_sh) ~ donnees$sampling)        
shapiro.test(resid(mod_sh)) # c'est normal

car::leveneTest(resid(mod_sh) ~ donnees$sampling) # hétérogénéité
car::leveneTest(resid(mod_sh) ~ donnees$trt)      # hétérogénéité
donnees %>% group_by(sampling) %>% summarise(sd = sd(shannon))

# l'hétérogénéité vient principalement du prélèvement -> créer un modèle où on fait changer la variance 
m1 <- lme(shannon ~ trt * sampling, random = ~ 1 | pot, data = donnees)
m2 <- lme(shannon ~ trt * sampling, random = ~ 1 | pot, data = donnees,
          weights = varIdent(form = ~ 1 | sampling))
m3 <- lme(shannon ~ trt * sampling, random = ~ 1 | pot, data = donnees,
          weights = varComb(varIdent(form = ~ 1 | sampling),
                            varIdent(form = ~ 1 | trt)))
AIC(m1, m2, m3) 

r2 <- resid(m2, type = "normalized")  # hétérogénéité 
car::leveneTest(r2 ~ donnees$sampling)
car::leveneTest(r2 ~ donnees$trt)

r3 <- resid(m3, type = "normalized")  # homogénéité 
car::leveneTest(r3 ~ donnees$sampling)
car::leveneTest(r3 ~ donnees$trt)

# test + post-hoc 
anova(m3)          
# Traitements vs OSR 
H <- emmeans(m3, ~ trt | sampling)
contrast(H, "trt.vs.ctrl", ref = "OSR", adjust = "mvt", infer = TRUE)

# treatment vs FB
contrast(H, "trt.vs.ctrl", ref = "FB", exclude = "OSR", adjust = "mvt", infer = TRUE)

# Prélèvements entre eux (effet moyen)
pairs(emmeans(m3, ~ sampling), infer = TRUE)


emm_trt <- emmeans(m3, ~ trt)
emm_s  <- emmeans(m3, ~ sampling)
pairs(emm_s, infer = TRUE)                       
lettres <- as.data.frame(cld(emm_s, Letters = letters))
lettres$.group <- trimws(lettres$.group)

ggplot() +
  geom_jitter(data = donnees, aes(sampling, shannon, colour = trt),
              width = 0.15, size = 1.3, alpha = 0.7) +
  geom_point(data = lettres, aes(sampling, emmean), size = 3.5) +
  geom_errorbar(data = lettres, aes(sampling, ymin = lower.CL, ymax = upper.CL),
                width = 0.15, linewidth = 0.8) +
  geom_text(data = lettres, aes(sampling, upper.CL, label = .group),
            vjust = -0.8, size = 5) +
  scale_colour_manual(values = couleurs, name = "Treatment") +
  labs(x = "Sampling", y = "Shannon Index (96 h)") +
  theme_bw() 

#### Richesse specifique #####
hist(donnees$shannon)

mod_RS <- glmer(cbind(richesse, 31 - richesse) ~ traitement * sampling + (1 | pot),
              family = binomial, data = donnees)
check_overdispersion(mod_RS)   # sousdispersion 

mod_RS <- lmer(richesse ~ trt * sampling + (1 | pot), data = donnees)

qqnorm(resid(mod_RS)); qqline(resid(mod_RS))
shapiro.test(resid(mod_RS)) # normal
car::leveneTest(resid(mod_RS) ~ donnees$sampling) # hétérogénéité des prélèvements 
car::leveneTest(resid(mod_RS) ~ donnees$trt) # homogénéité 

rs1 <- lme(richesse ~ trt * sampling, random = ~ 1 | pot, data = donnees)
rs2 <- lme(richesse ~ trt * sampling, random = ~ 1 | pot, data = donnees,
          weights = varIdent(form = ~ 1 | sampling))      
AIC(rs1, rs2)  

# Assumptions
rn <- resid(rs2, type = "normalized")
car::leveneTest(rn ~ donnees$sampling)    
car::leveneTest(rn ~ donnees$trt)         
qqnorm(rn); qqline(rn)
shapiro_test(rn)

# test + post-hoc
anova(rs2)
pairs(emmeans(rs2, ~ sampling), infer = TRUE)

# graphique 
fig_sampling <- function(mod, var, titre) {
  emm <- emmeans(mod, ~ sampling)
  let <- as.data.frame(cld(emm, Letters = letters))
  let$.group <- trimws(let$.group)
  ggplot() +
    geom_jitter(data = donnees, aes(sampling, .data[[var]], colour = trt),
                width = 0.15, size = 1.3, alpha = 0.7) +
    geom_point(data = let, aes(sampling, emmean), size = 3.5) +
    geom_errorbar(data = let, aes(sampling, ymin = lower.CL, ymax = upper.CL),
                  width = 0.15, linewidth = 0.8) +
    geom_text(data = let, aes(sampling, upper.CL, label = .group), vjust = -0.8, size = 5) +
    scale_colour_manual(values = couleurs,labels = noms_trt, name = "Treatment") +
    labs(x = "Sampling", y = titre) +
    theme_bw()
}

# 0-168h AWCD - Shannon - Richesse 

cin <- indices %>%
  filter(trt != "Control") %>%
  dplyr::select(sampling, trt, pot, hour, AWCD, shannon, richesse) %>%
  pivot_longer(c(AWCD, shannon, richesse), names_to = "indice", values_to = "valeur") %>%
  filter(!(indice == "shannon" & hour == 0)) %>%          # Shannon à 0 h = bruit
  group_by(sampling, trt, hour, indice) %>%
  summarise(moy = mean(valeur), se = sd(valeur) / sqrt(n()), n = n(), .groups = "drop") %>%
  mutate(trt = factor(trt, levels = ordre_sans_ctrl),
         indice = factor(dplyr::recode(indice, AWCD = "AWCD",
                                       shannon = "Shannon (H')",
                                       richesse = "Richesse"),
                         levels = c("AWCD", "Shannon (H')", "Richesse")))

ggplot(cin, aes(hour, moy, colour = trt, linetype = trt)) +
  geom_vline(xintercept = H_test, linetype = "dashed", colour = "grey60") +
  geom_line() +
  geom_point(size = 1.3) +
  geom_errorbar(aes(ymin = moy - se, ymax = moy + se), width = 4, linetype = "solid") +
  facet_grid(indice ~ sampling, scales = "free_y") +
  scale_colour_manual(values = couleurs,  name = "Traitement") +
  scale_linetype_manual(values = c(OSR = "solid", FB = "solid", Ex = "solid",
                                   Mx1 = "dotted", Mx2 = "dashed", Mx4 = "solid"),
                        name = "Traitement") +
  scale_x_continuous(breaks = seq(0, 168, 24)) +
  labs(x = "Temps d'incubation (h)", y = NULL) +
  theme_bw()

eco_acwd_cin <- cin %>%          
  filter(indice == "AWCD") %>%
  mutate(trt = factor(trt, levels = c("OSR","FB","Ex","Mx1","Mx2","Mx4"))) %>%
  ggplot(aes(hour, moy, colour = trt, group = trt)) +
  geom_vline(xintercept = 96, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = .6) +
  geom_point(size = 1.2) +
  geom_errorbar(aes(ymin = moy - se, ymax = moy + se), width = 3, alpha = .6) +
  facet_wrap(~ sampling, nrow = 1) +
  scale_colour_manual(values = couleurs, labels = noms_trt, name = "Treatment") +
  scale_x_continuous(breaks = seq(0, 168, 24)) +
  labs(x = "Incubation time (h)", y = "AWCD (mean \u00b1 SE)") +
  theme_bw()

ggsave("eco_acwd_cin.pdf", eco_acwd_cin, width = 16, height = 14, units = "cm", dpi = 300)


eco_H_SR <- fig_sampling(m3,  "shannon",  "Shannon index (H', 96 h)") +
  fig_sampling(rs2, "richesse", "Substrate richness (SR, 96 h)") +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A")

eco_H_SR

ggsave("eco_H_SR.pdf", eco_H_SR, width = 16, height = 14, units = "cm", dpi = 300)

#### AWCD ####
cor(donnees$AUC, donnees$AWCD) #0.9713204

mod_awcd <- lmer(AWCD ~ trt * sampling + (1 | pot), data = donnees)    #
qqnorm(resid(mod_awcd)); qqline(resid(mod_awcd))
car::leveneTest(resid(mod_awcd) ~ donnees$sampling) # hétérogénéité dû aux prélèvements
car::leveneTest(resid(mod_awcd) ~ donnees$trt) # homogénéité pour les trt
shapiro_test(resid(mod_awcd)) #   pas normal 

# modèle 
awcd_brut <- lme(AWCD ~ trt * sampling, random = ~ 1 | pot, data = donnees,
               weights = varIdent(form = ~ 1 | sampling))
awcd_log  <- lme(log(AWCD) ~ trt * sampling, random = ~ 1 | pot, data = donnees,    # ne permet pas de respecté l'hétérogéneité
               weights = varIdent(form = ~ 1 | sampling))

awcd <- resid(awcd_brut, type = "normalized")        # garde celui-ci, meilleur 
car::leveneTest(awcd ~ donnees$sampling)             # homogène 
car::leveneTest(awcd ~ donnees$trt)                  # homogène
qqnorm(resid(awcd_brut)); qqline(resid(awcd_brut))
shapiro.test(awcd)                                  # p.value 0.048 

awcd_l <- resid(awcd_log, type = "normalized")
car::leveneTest(awcd_l ~ donnees$sampling)         # homogène 
car::leveneTest(awcd_l ~ donnees$trt)              # hétérogénéité
qqnorm(resid(awcd_log)); qqline(resid(awcd_log))
shapiro.test(awcd_l)                               # normal

# test et post-hoc
anova(awcd_brut)
emm_awcd <- emmeans(awcd_brut, ~ trt | sampling)
emm_stage_awcd <- emmeans(awcd_brut, ~ sampling | trt)

# dunnett OSR and FB
contrast(emm_awcd, "trt.vs.ctrl", ref = "OSR", adjust = "mvt", infer = TRUE)
contrast(emm_awcd, "trt.vs.ctrl", ref = "FB", exclude = "OSR", adjust = "mvt", infer = TRUE)
pairs(emmeans(awcd_brut, ~ sampling | trt), infer = TRUE)

# graphique barplot 

#### Graphique ACWD avec sig ####
sig <- function(p, sym) {
  n <- as.integer(as.character(cut(p, c(-Inf, .001, .01, .05, Inf),
                                   labels = c("3", "2", "1", "0"))))
  strrep(sym, n)
}

emm_awcd <- emmeans(awcd_brut, ~ trt | sampling)

vs_osr <- as.data.frame(contrast(emm_awcd, "trt.vs.ctrl", ref = "OSR", adjust = "mvt")) %>%
  mutate(trt = sub(" - .*", "", contrast), s_osr = sig(p.value, "*")) %>%
  select(sampling, trt, s_osr)
emm_sans_osr <- emmeans(awcd_brut, ~ trt | sampling,
                        at = list(trt = c("FB", "Ex", "Mx1", "Mx2", "Mx4")))

vs_fb <- as.data.frame(contrast(emm_sans_osr, "trt.vs.ctrl", ref = "FB", adjust = "mvt")) %>%
  mutate(trt = sub(" - .*", "", contrast), s_fb = sig(p.value, "#")) %>%
  select(sampling, trt, s_fb)

moy <- donnees %>%
  mutate(trt = factor(trt, levels = ordre)) %>%
  filter(!is.na(trt)) %>%
  group_by(sampling, trt) %>%
  summarise(moy = mean(AWCD), es = sd(AWCD) / sqrt(n()), .groups = "drop") %>%
  mutate(trt = as.character(trt)) %>%
  left_join(vs_osr, by = c("sampling", "trt")) %>%
  left_join(vs_fb,  by = c("sampling", "trt")) %>%
  mutate(trt   = factor(trt, levels = ordre),
         s_osr = replace_na(s_osr, ""),
         s_fb  = replace_na(s_fb, ""))
decal <- 0.07 * max(moy$moy + moy$es)   

moy <- moy %>%
  mutate(y_star = moy + es,
         y_fb   = moy + es + ifelse(s_osr != "", decal, 0))

eco_awcd <- ggplot(moy, aes(sampling, moy, fill = trt)) +
  geom_col(position = position_dodge(.8), width = .75, colour = "black") +
  geom_errorbar(aes(ymin = moy - es, ymax = moy + es),
                position = position_dodge(.8), width = .25) +
  geom_text(aes(y = y_star, label = s_osr),
            position = position_dodge(.8), vjust = -.1, size = 6, na.rm = TRUE) +
  geom_text(aes(y = y_fb, label = s_fb),
            position = position_dodge(.8), vjust = -.3, size = 4, na.rm = TRUE) +
  scale_fill_manual(values = couleurs, labels = noms_trt, name = "Treatment") +
  scale_y_continuous(expand = expansion(mult = c(0, .2))) +
  labs(x = "Sampling", y = "AWCD at 96 h, mean \u00b1 SE") +
  theme_bw()

eco_awcd
ggsave("eco_awcd.pdf", eco_awcd, width = 19, height = 14, units = "cm", dpi = 300)

####  guilde ####
# graphique 
auc_puits <- sub31 %>%
  semi_join(indices, by = c("sampling", "pot", "hour")) %>%
  arrange(sampling, pot, puits, hour) %>%
  group_by(sampling, trt, pot, puits) %>%
  summarise(AUC = sum(diff(hour) * (head(DO_cor, -1) + tail(DO_cor, -1)) / 2),
            .groups = "drop")

guilde <- auc_puits %>%
  left_join(guildes, by = "puits") %>%
  group_by(sampling, trt, pot, guilde) %>%
  summarise(AUC_somme = sum(AUC), AUC_moy = mean(AUC), .groups = "drop") %>%
  group_by(sampling, pot) %>%
  mutate(part = AUC_somme / sum(AUC_somme)) %>%
  ungroup() %>%
  mutate(trt = factor(trt, levels = c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4", "Control")),
         sampling = factor(sampling))

guilde_test <- guilde %>% filter(trt != "Control") %>% droplevels()

# test permanova  
set.seed(123)
p_permanova <- c()
for (s in levels(guilde_test$sampling)) {
  w <- guilde_test %>% filter(sampling == s) %>%
    select(pot, trt, guilde, part) %>%
    pivot_wider(names_from = guilde, values_from = part)
  res <- adonis2(w[, -(1:2)] ~ trt, data = w, method = "bray", permutations = 999)
  p_permanova[s] <- res$`Pr(>F)`[1]
  cat("\n=====", s, "=====\n"); print(res)
  print(anova(betadisper(sqrt(vegdist(w[, -(1:2)], "bray")), w$trt)))
}
p.adjust(p_permanova, method = "holm") 

# Anova
set.seed(123)
guildes_liste <- levels(factor(guilde_test$guilde))
modeles <- list()
p_tab   <- data.frame()
for (gu in guildes_liste) {
  d <- filter(guilde_test, guilde == gu)
  m <- lmer(part ~ trt * sampling + (1 | pot), data = d)
  modeles[[gu]] <- m
  a <- anova(m, type = 2)
  p_tab <- rbind(p_tab, data.frame(guilde = gu,
                                   singulier = isSingular(m),
                                   p_trt = a["trt", "Pr(>F)"],
                                   p_sampling = a["sampling", "Pr(>F)"],
                                   p_inter = a["trt:sampling", "Pr(>F)"]))
}

# assumptions
diag_tab <- data.frame()
par(mfrow = c(2, 3))
for (gu in guildes_liste) {
  d <- filter(guilde_test, guilde == gu)
  r <- resid(modeles[[gu]])
  qqnorm(r, main = gu); qqline(r)
  diag_tab <- rbind(diag_tab, data.frame(
    guilde      = gu,
    shapiro     = shapiro.test(r)$p.value,
    levene_samp = car::leveneTest(r ~ d$sampling)$`Pr(>F)`[1],
    levene_trt  = car::leveneTest(r ~ d$trt)$`Pr(>F)`[1]))
}
diag_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))    

# correction de modèle -> vairance ∆ par sampling
modeles <- list()
for (gu in guildes_liste) {
  d <- filter(guilde_test, guilde == gu)
  modeles[[gu]] <- lme(part ~ trt * sampling, random = ~ 1 | pot, data = d,
                       weights = varIdent(form = ~ 1 | sampling))
}

diag_tab <- data.frame()
par(mfrow = c(2, 3))
for (gu in guildes_liste) {
  d <- filter(guilde_test, guilde == gu)
  r <- resid(modeles[[gu]], type = "normalized")
  qqnorm(r, main = gu); qqline(r)
  diag_tab <- rbind(diag_tab, data.frame(
    guilde      = gu,
    shapiro     = shapiro.test(r)$p.value,
    levene_samp = car::leveneTest(r ~ d$sampling)$`Pr(>F)`[1],
    levene_trt  = car::leveneTest(r ~ d$trt)$`Pr(>F)`[1]))
}
diag_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))  

d_poly <- filter(guilde_test, guilde == "Polymers")
poly2  <- lme(part ~ trt * sampling, random = ~ 1 | pot, data = d_poly,
              weights = varComb(varIdent(form = ~ 1 | sampling),
                                varIdent(form = ~ 1 | trt)))
anova(modeles[["Polymers"]], poly2)        

rn <- resid(poly2, type = "normalized")
car::leveneTest(rn ~ d_poly$sampling)
car::leveneTest(rn ~ d_poly$trt)
qqnorm(rn); qqline(rn)
shapiro_test(rn)
modeles[["Polymers"]] <- poly2

# qqplot de phenolic compounds pour observer la normalité
rn_phen <- resid(modeles[["Phenolic compounds"]], type = "normalized")
par(mfrow = c(1, 1))
qqnorm(rn_phen, main = "Phenolic compounds"); qqline(rn_phen)

#### ANOVA des 6 guildes  ####
p_tab <- data.frame()
for (gu in guildes_liste) {
  a <- anova(modeles[[gu]])
  p_tab <- rbind(p_tab, data.frame(
    guilde     = gu,
    F_trt      = a["trt", "F-value"],          p_trt      = a["trt", "p-value"],
    F_sampling = a["sampling", "F-value"],     p_sampling = a["sampling", "p-value"],
    F_inter    = a["trt:sampling", "F-value"], p_inter    = a["trt:sampling", "p-value"]))
}
# correction de Holm sur les 6 guildes
p_tab$p_trt_holm      <- p.adjust(p_tab$p_trt, "holm")
p_tab$p_sampling_holm <- p.adjust(p_tab$p_sampling, "holm")
p_tab$p_inter_holm    <- p.adjust(p_tab$p_inter, "holm")
p_tab %>% mutate(across(where(is.numeric), ~ signif(.x, 2)))

# post-hoc
for (gu in guildes_liste) {
  m <- modeles[[gu]]
  r <- p_tab[p_tab$guilde == gu, ]
  cat("\n\n==========", gu, "==========\n")
  
  if (r$p_inter_holm < 0.05) {
    cat("-> Interaction significative\n")
    cat("--- vs OSR ---\n")
    print(contrast(emmeans(m, ~ trt | sampling), "trt.vs.ctrl", ref = "OSR",
                   adjust = "mvt", infer = TRUE))
    cat("--- vs FB (sans OSR) ---\n")
    print(contrast(emmeans(m, ~ trt | sampling), "trt.vs.ctrl", ref = "FB",
                   exclude = "OSR", adjust = "mvt", infer = TRUE))
    print(pairs(emmeans(m, ~ sampling | trt), infer = TRUE))
    
  } else {
    if (r$p_trt_holm < 0.05) {
      cat("-> Effet traitement (moyen)\n")
      cat("--- vs OSR ---\n")
      print(contrast(emmeans(m, ~ trt), "trt.vs.ctrl", ref = "OSR",
                     adjust = "mvt", infer = TRUE))
      cat("--- vs FB (sans OSR) ---\n")
      print(contrast(emmeans(m, ~ trt), "trt.vs.ctrl", ref = "FB",
                     exclude = "OSR", adjust = "mvt", infer = TRUE))
    }
    if (r$p_sampling_holm < 0.05) {
      cat("-> Effet prélèvement (moyen)\n")
      print(pairs(emmeans(m, ~ sampling), infer = TRUE))
    }
    if (r$p_trt_holm >= 0.05 & r$p_sampling_holm >= 0.05) cat("-> Rien de significatif\n")
  }
}

#### graphique guilde + sign ####
d_plot <- guilde %>%
  filter(trt != "Control") %>%
  mutate(trt = factor(trt, levels = ordre_trt), sampling = as.character(sampling))

resume <- d_plot %>%
  group_by(guilde, trt, sampling) %>%
  summarise(moy = mean(part) * 100, se = sd(part) / sqrt(n()) * 100, .groups = "drop")

sig_fun <- function(p, sym) ifelse(p < 0.001, strrep(sym, 3),
                                   ifelse(p < 0.01, strrep(sym, 2),
                                          ifelse(p < 0.05, sym, "")))

guildes_inter <- p_tab$guilde[p_tab$p_inter_holm < 0.05]

sig <- data.frame()
for (gu in guildes_inter) {
  emm <- emmeans(modeles[[gu]], ~ trt | sampling)
  a <- as.data.frame(contrast(emm, "trt.vs.ctrl", ref = "OSR", adjust = "mvt")) %>%
    mutate(trt = sub(" - OSR", "", contrast), lab_osr = sig_fun(p.value, "*")) %>%
    dplyr::select(trt, sampling, lab_osr)
  b <- as.data.frame(contrast(emm, "trt.vs.ctrl", ref = "FB", exclude = "OSR", adjust = "mvt")) %>%
    mutate(trt = sub(" - FB", "", contrast), lab_fb = sig_fun(p.value, "#")) %>%
    dplyr::select(trt, sampling, lab_fb)
  sig <- rbind(sig, full_join(a, b, by = c("trt", "sampling")) %>% mutate(guilde = gu))
}
sig <- sig %>%
  mutate(sampling = as.character(sampling),
         lab_osr = tidyr::replace_na(lab_osr, ""),
         lab_fb  = tidyr::replace_na(lab_fb, ""),
         label   = trimws(paste(lab_osr, lab_fb, sep = "\n")),
         trt     = factor(trt, levels = ordre_trt)) %>%
  left_join(resume, by = c("guilde", "trt", "sampling")) %>%
  filter(label != "")

lab <- resume %>%
  left_join(sig %>% dplyr::select(guilde, trt, sampling, lab_osr, lab_fb),
            by = c("guilde", "trt", "sampling")) %>%
  mutate(lab_osr = tidyr::replace_na(lab_osr, ""),
         lab_fb  = tidyr::replace_na(lab_fb, "")) %>%
  group_by(guilde) %>%
  mutate(decal = 0.07 * max(moy + se)) %>%          
  ungroup() %>%
  mutate(y_fb   = moy + se,
         y_star = moy + se + ifelse(lab_fb != "", decal, 0))   

# Dunnett vs OSR et vs FB, seulement pour les guildes avec interaction significative

guilde <- ggplot(resume, aes(trt, moy, fill = sampling)) +
  geom_col(position = position_dodge(0.8), width = 0.7, colour = "black") +
  geom_errorbar(aes(ymin = moy - se, ymax = moy + se),
                position = position_dodge(0.8), width = 0.25) +
  geom_text(data = lab, aes(trt, y_fb, label = lab_fb, group = sampling),
            position = position_dodge(0.8), vjust = -0.3, size = 2.8) +
  geom_text(data = lab, aes(trt, y_star, label = lab_osr, group = sampling),
            position = position_dodge(0.8), vjust = 0.2, size = 4) +
  facet_wrap(~ guilde, scales = "free_y", ncol = 2) +
  scale_x_discrete(labels = noms_trt) +
  scale_fill_manual(values = c(S3 = "#EBE38A", S4 = "#E8574F", S5 = "#9DC3A8"),
                    name = "Sampling") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Treatment", y = "Share of total AUC (%)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

guilde
ggsave("guilde.pdf", guilde, width = 22, height = 16, units = "cm", dpi = 300)

##### Heat map ####
noms <- c(A2 = "β-Methyl-D-glucoside", A3 = "D-Galactonic acid γ-lactone", A4 = "L-Arginine",
          B1 = "Pyruvic acid methyl ester", B2 = "D-Xylose", B3 = "D-Galacturonic acid",
          B4 = "L-Asparagine", C1 = "Tween 40", C2 = "i-Erythritol", C3 = "2-Hydroxybenzoic acid",
          C4 = "L-Phenylalanine", D1 = "Tween 80", D2 = "D-Mannitol", D3 = "4-Hydroxybenzoic acid",
          D4 = "L-Serine", E1 = "α-Cyclodextrin", E2 = "N-Acetyl-D-glucosamine",
          E3 = "γ-Hydroxybutyric acid", E4 = "L-Threonine", F1 = "Glycogen",
          F2 = "D-Glucosaminic acid", F3 = "Itaconic acid", F4 = "Glycyl-L-glutamic acid",
          G1 = "D-Cellobiose", G2 = "Glucose-1-phosphate", G3 = "α-Ketobutyric acid",
          G4 = "Phenylethylamine", H1 = "α-D-Lactose", H2 = "D,L-α-Glycerol phosphate",
          H3 = "D-Malic acid", H4 = "Putrescine")


ordre_trt_hm <- c("OSR","Ex", "Mx1", "Mx2", "Mx4","FB")
noms_trt_hm <- c(OSR = "WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4",FB = "FB+WOR")
hm <- auc_puits %>%
  filter(trt != "Control") %>%
  left_join(guildes, by = "puits") %>%
  mutate(substrat = noms[puits]) %>%
  group_by(sampling, trt, guilde, substrat) %>%
  summarise(AUC = mean(AUC), .groups = "drop") %>%
  group_by(sampling, substrat) %>%
  mutate(z = if (sd(AUC) > 0) (AUC - mean(AUC)) / sd(AUC) else 0) %>%   # z-score par substrat
  ungroup() %>%
  mutate(trt = factor(trt, levels = ordre_trt_hm))

eco_heatmap <- ggplot(hm, aes(trt, substrat, fill = z)) +
  geom_tile(colour = "white") +
  facet_grid(guilde ~ sampling, scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "z-score") +
  scale_x_discrete(labels = noms_trt_hm) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 0, hjust = 0),
        panel.grid = element_blank())
eco_heatmap
ggsave("eco_heatmap.pdf", eco_heatmap, width = 20, height = 14, units = "cm", dpi = 300)

session_info()
