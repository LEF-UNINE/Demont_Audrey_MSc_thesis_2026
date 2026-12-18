############### GLS analysis ##############
library(readxl)
library(dplyr)
library(corrplot)
library(rstatix)
library(tidyr)
library(stringr)
library(janitor)
library(ggplot2)
library(tibble)
# library lMM
library(Matrix)
library(nlme)
library(lme4)
library(lmerTest)
library(purrr)
# library vegan
library(permute)
library(lattice)
library(vegan)
# library test Post-hoc
library(emmeans)
library(tibble)
library(purrr)
library(sessioninfo)


setwd("~/Documents/Master /Thèse Master/Terrain/GLs")

# Paramètres 
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4")

Gls <- read_excel("Gls_R.xlsx") %>%
  rename(plant_id = name) %>%
  mutate(
    time      = factor(time, levels = c("S4", "S5")),
    treatment = str_extract(plant_id, "^(Mx1|Mx2|Mx4|Ex|FB|OSR)"),
    treatment = factor(treatment, levels = c("OSR", "FB", "Mx1", "Mx2", "Mx4", "Ex")),
    plant_id  = factor(plant_id)
  )

datlong <- Gls %>%
  pivot_longer(Glucoraphanin:Hydroxygluco_brassicin, names_to = "GLS", values_to = "C")  
datlong <- datlong %>% mutate(C_log = log(C + 1))


# Modèle sans aucune transformation (données 100% brutes)
resid_gls <- function(d, y) {
  d$y <- d[[y]]
  m <- lmer(y ~ treatment * time + (1 | plant_id), data = d)
  d$res <- residuals(m)
  d$grp <- interaction(d$treatment, d$time)       
  d
}

# Assumptions 
# normalité
res_brut <- datlong %>% split(.$GLS) %>% map_dfr(resid_gls, y = "C")
res_log  <- datlong %>% split(.$GLS) %>% map_dfr(resid_gls, y = "C_log")

shapiro <- bind_rows(brut = res_brut %>% group_by(GLS) %>% shapiro_test(res),
                  log  = res_log  %>% group_by(GLS) %>% shapiro_test(res),
                  .id = "transfo")
shapiro %>% dplyr::select(transfo, GLS, p) %>% tidyr::pivot_wider(names_from = transfo, values_from = p)

par(mfrow = c(3, 4))
res_log %>% split(.$GLS) %>% walk(~ { qqnorm(.x$res, main = unique(.x$GLS)); qqline(.x$res, col = "red") })              
par(mfrow = c(1, 1))

# homogénéité 
levene <- bind_rows(brut = res_brut %>% group_by(GLS) %>% levene_test(res ~ grp),
                 log  = res_log  %>% group_by(GLS) %>% levene_test(res ~ grp),
                 .id = "transfo")
levene %>% dplyr::select(transfo, GLS, p) %>% tidyr::pivot_wider(names_from = transfo, values_from = p)

# transformation 
brut <- c("Gluco_brassicanapin", "Gluconapin", "Gluco_nasturtiin")   # les 3 bruts

datlong <- datlong %>%
  mutate(y       = ifelse(GLS %in% brut, C, log(C + 1)),              
         transfo = ifelse(GLS %in% brut, "brut", "log"))              

datlong %>% distinct(GLS, transfo)     # vérification 

# modèle avec transformation 
resid_gls <- function(d, y) {
  d$y <- d[[y]]
  m <- lmer(y ~ treatment * time + (1 | plant_id), data = d)
  d$res <- residuals(m)
  d$fit <- fitted(m)                                 
  d$grp <- interaction(d$treatment, d$time)
  d
}

res_y <- datlong %>% split(.$GLS) %>% map_dfr(resid_gls, y = "y")

gls_lmer <- datlong %>% split(.$GLS) %>%
  map(~ lmer(y ~ treatment * time + (1 | plant_id), data = .x))

# homogénéité à contrôler 
performance::check_model(gls_lmer[["Gluco_napoleiferin"]])
performance::check_outliers(gls_lmer[["Gluco_napoleiferin"]])

performance::check_model(gls_lmer[["Gluco_brassicin"]])
performance::check_outliers(gls_lmer[["Gluco_brassicin"]])

performance::check_model(gls_lmer[["Hydroxygluco_brassicin"]])
performance::check_outliers(gls_lmer[["Hydroxygluco_brassicin"]])

# résidus contre valeur ajustée 
ggplot(res_y, aes(x = fit, y = res)) +
  geom_point(alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "red") +
  facet_wrap(~ GLS, scales = "free") +
  theme_bw()


#### obersvation variance ####
# pour gluco_brassicin et hydroxy en fonction du graphique
S4 <- c("Gluco_brassicin", "Hydroxygluco_brassicin")
detection <- datlong %>%
  group_by(GLS, time, treatment) %>%
  summarise(detecte = paste0(sum(C > 0, na.rm = TRUE), "/", n()), .groups = "drop") %>%  # résultat: que hydroxy en S4, presque aucune détection en S5
  pivot_wider(names_from = treatment, values_from = detecte)
print(detection %>% filter(GLS %in% S4))

S4 <- "Hydroxygluco_brassicin"                     # seul GLS analysé à S4 uniquement, presque 0 detection à S5. 
gls_11 <- setdiff(unique(datlong$GLS), S4)

test_var <- map_dfr(gls_11, function(g) {          # variance ∆ entre S4 et S5 ?
  dg <- datlong %>% filter(GLS == g)
  m0 <- lme(y ~ treatment * time, random = ~ 1 | plant_id, data = dg)
  m1 <- update(m0, weights = varIdent(form = ~ 1 | time))
  a  <- anova(m0, m1)
  data.frame(GLS = g, p_var = a$`p-value`[2])
})
test_var

# 1. Tester l'hétérogénéité de variance pour les 11 GLS modélisés sur S4 + S5
gls_11 <- setdiff(unique(datlong$GLS), S4)

test_var <- map_dfr(gls_11, function(g) {
  dg <- datlong %>% filter(GLS == g)
  m0 <- lme(y ~ treatment * time, random = ~ 1 | plant_id, data = dg)
  m1 <- update(m0, weights = varIdent(form = ~ 1 | time))
  a  <- anova(m0, m1)
  data.frame(GLS = g, delta_AIC = a$AIC[1] - a$AIC[2], p_var = a$`p-value`[2])
})
test_var

#  Lme variance par temps si p_var < 0.05, sinon lmer
mods_final <- map(gls_11, function(g) {
  dg <- datlong %>% filter(GLS == g)
  if (test_var$p_var[test_var$GLS == g] < 0.05) {
    lme(y ~ treatment * time, random = ~ 1 | plant_id,
        weights = varIdent(form = ~ 1 | time), data = dg)
  } else {
    gls_lmer[[g]]
  }
}) %>% set_names(gls_11)

# Anova de chaque modèle

# Hydroxygluco : test à S4 
h4 <- datlong %>% filter(GLS == "Hydroxygluco_brassicin", time == "S4")
h_lm4 <- lm(y ~ treatment, data = h4)
car::Anova(h_lm4)
contrast(emmeans(h_lm4, ~ treatment), "trt.vs.ctrl", ref = 1)
contrast(emmeans(h_lm4, ~ treatment), "trt.vs.ctrl", ref = 2)

# assumption - respectée 
plot(h_lm4, which = 1:2)                           
shapiro.test(resid(h_lm4))
car::leveneTest(y ~ treatment, data = h4)
h4 %>% group_by(treatment) %>% summarise(sd = sd(y)) %>%
  summarise(ratio = max(sd) / min(sd))

# test anova 
tab_11 <- data.frame()

for (g in gls_11) {
  jt <- as.data.frame(joint_tests(mods_final[[g]]))
  tab_11 <- rbind(tab_11, data.frame(GLS   = g,
                                     effet = jt$`model term`,
                                     F     = jt$F.ratio,
                                     df1   = jt$df1,
                                     df2   = jt$df2,
                                     p     = jt$p.value))
}

# ajout hydroxy à S4
jt_h  <- as.data.frame(joint_tests(h_lm4))
tab_h <- data.frame(GLS   = "Hydroxygluco_brassicin",
                    effet = jt_h$`model term`,
                    F     = jt_h$F.ratio,
                    df1   = jt_h$df1,
                    df2   = jt_h$df2,
                    p     = jt_h$p.value)

tableau <- rbind(tab_11, tab_h) %>%
  group_by(effet) %>%
  mutate(p_ajuste = p.adjust(p, "BH")) %>%
  ungroup() %>%
  arrange(effet, p)

print(tableau, n = Inf)

# recap
modeles_tab <- map_dfr(mods_final, function(m) {
  tibble(modele  = class(m)[1],
         varIdent = inherits(m, "lme") && !is.null(m$modelStruct$varStruct))
}, .id = "GLS") %>%
  left_join(datlong %>% distinct(GLS, transfo), by = "GLS")
modeles_tab

# test post-hoc 
# traitement 
# Gluco_brassicin : effet traitement (p ajustée = 0.045) mais interaction pas significative (p = 0.41) 
emm_gb <- emmeans(mods_final[["Gluco_brassicin"]], ~ treatment)
contrast(emm_gb, "trt.vs.ctrl", ref = 1)      
contrast(emm_gb, "trt.vs.ctrl", ref = 2)      


# Interaction
# Glucoalyssin (p ajustée = 0.021) 
emm_ga <- emmeans(mods_final[["Glucoalyssin"]], ~ treatment | time)
contrast(emm_ga, "trt.vs.ctrl", ref = 1)
contrast(emm_ga, "trt.vs.ctrl", ref = 2)

# graphique de cohen's - appendix 
m      <- mods_final[["Glucoalyssin"]]
emm_ga <- emmeans(m, ~ treatment | time)

d_ga <- as.data.frame(eff_size(emm_ga, sigma = sigma(m), edf = 30,
                               method = "trt.vs.ctrl", ref = 1))


glucoalyssin <- d_ga %>%
  mutate(treatment = factor(sub(" - OSR", "", contrast), levels = c("FB", "Ex", "Mx1", "Mx2", "Mx4"))) %>%
  ggplot(aes(x = effect.size, y = treatment, colour = time)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lower.CL, xmax = upper.CL), orientation = "y",
                 position = position_dodge(0.5)) +
  geom_point(position = position_dodge(0.5), size = 2.5) +
  scale_y_discrete(labels = noms_trt) + 
  scale_colour_manual(values = c(S4 = "#F36C5F", S5 = "#99cc99"), name = "Time") +
  labs(x = "Standardised effect size (Cohen's d vs WOR, 95% CI)", y = NULL,
       title = "Glucoalyssin")+
         theme_bw()

glucoalyssin
ggsave("glucoalyssin_cohen.pdf", glucoalyssin, width = 16, height = 14, units = "cm", dpi = 300)


#### Permanova #####
mat_brut <- Gls %>% dplyr::select(Glucoraphanin:Hydroxygluco_brassicin) %>% as.matrix()
mat <- log1p(mat_brut)

p_perm <- c()                                   
set.seed(42)
for (tp in levels(Gls$time)) {
  sel  <- Gls$time == tp
  m_tp <- scale(mat[sel, ])                     # tous mes gls 
  d_tp <- as.data.frame(Gls[sel, ])
  cat("\n=====", tp, "===== colonnes :", ncol(m_tp), "| NA :", anyNA(m_tp), "\n")   
  
  perm <- adonis2(m_tp ~ treatment, data = d_tp, method = "euclidean", permutations = 9999)
  print(perm)
  print(permutest(betadisper(dist(m_tp), d_tp$treatment), permutations = 9999))
  p_perm[tp] <- perm$`Pr(>F)`[1]
}

p.adjust(p_perm, method = "holm")


# Comparaisons par paires vs OSR à S4

sel <- Gls$time == "S4"
m4  <- scale(mat[sel, ])                    
d4  <- as.data.frame(Gls[sel, ])
ncol(m4)

p_paires <- c()
set.seed(42)
for (tr in c("FB", "Mx1", "Mx2", "Mx4", "Ex")) {
  s2 <- d4$treatment %in% c("OSR", tr)
  m2 <- m4[s2, ]
  d2 <- droplevels(d4[s2, ])
  p_paires[tr] <- adonis2(m2 ~ treatment, data = d2, method = "euclidean",
                          permutations = 9999)$`Pr(>F)`[1]
}
p_paires
p.adjust(p_paires, method = "holm")

fb_paires <- c()

set.seed(42)
for (tr in c("Mx1", "Mx2", "Mx4", "Ex")) {
  s2 <- d4$treatment %in% c("FB", tr)
  m2 <- m4[s2, ]
  d2 <- droplevels(d4[s2, ])
  fb_paires[tr] <- adonis2(m2 ~ treatment, data = d2, method = "euclidean",
                           permutations = 9999)$`Pr(>F)`[1]
}
fb_paires
p.adjust(fb_paires, method = "holm")

##### PERMANOVA composition (Hellinger) #####
p_comp <- c()
set.seed(42)
for (tp in levels(Gls$time)) {
  sel  <- Gls$time == tp
  comp <- decostand(mat_brut[sel, ], "hellinger")      #
  d_tp <- as.data.frame(Gls[sel, ])
  
  cat("\n=====", tp, "===== composition\n")
  perm <- adonis2(comp ~ treatment, data = d_tp, method = "euclidean", permutations = 9999)
  print(perm)
  print(permutest(betadisper(dist(comp), d_tp$treatment), permutations = 9999))
  p_comp[tp] <- perm$`Pr(>F)`[1]
}
p.adjust(p_comp, method = "holm")

# Paires vs OSR à S4 (composition)
sel   <- Gls$time == "S4"
comp4 <- decostand(mat_brut[sel, ], "hellinger")       
d4    <- as.data.frame(Gls[sel, ])
ncol(comp4)                                             

p_paires_comp <- c()
set.seed(42)
for (tr in c("FB", "Mx1", "Mx2", "Mx4", "Ex")) {
  s2 <- d4$treatment %in% c("OSR", tr)
  m2 <- comp4[s2, ]
  d2 <- droplevels(d4[s2, ])
  p_paires_comp[tr] <- adonis2(m2 ~ treatment, data = d2, method = "euclidean",
                               permutations = 9999)$`Pr(>F)`[1]
}
p_paires_comp
p.adjust(p_paires_comp, method = "holm")

# paires vs FB à S4 (composition)
fb_paires_comp <- c()

for (tr in c("Mx1", "Mx2", "Mx4", "Ex")) {
  s2 <- d4$treatment %in% c("FB", tr)
  m2 <- comp4[s2, ]
  d2 <- droplevels(d4[s2, ])
  fb_paires_comp[tr] <- adonis2(m2 ~ treatment, data = d2, method = "euclidean",
                                permutations = 9999)$`Pr(>F)`[1]
}
fb_paires_comp
p.adjust(fb_paires_comp, method = "holm")

#### gls tot #####
gls_total <- datlong %>%  
  group_by(plant_id, treatment, time) %>%  
  summarise(C = sum(C), .groups = "drop") %>%
  mutate(classe = "Total")

hist(gls_total$C)
m_tot <- lmer(C ~ treatment * time + (1 | plant_id), data = gls_total)
plot(m_tot)                                   
qqnorm(resid(m_tot)); qqline(resid(m_tot))    
shapiro.test(resid(m_tot))
tot_res <- data.frame(res = resid(m_tot),
                      grp = interaction(Gls$treatment, Gls$time))
car::leveneTest(res ~ grp, data = tot_res)

car::Anova(m_tot, type = 2, test.statistic = "F")
contrast(emmeans(m_tot, ~ treatment), "trt.vs.ctrl", ref = 1)

# ∆ vs FB
contrast(emmeans(m_tot, ~ treatment), "trt.vs.ctrl", ref = 2)

#### gls par classe + tot ####
class_gls <- tibble::tibble(
  GLS = c("Glucoraphanin", "Progoitrin_isomer", "Glucoalyssin",
          "Gluco_napoleiferin", "Gluconapin", "Butyl_GS",
          "Gluco_brassicanapin", "Gluco_brassicin", "Gluco_nasturtiin",
          "Methoxyglucobrassicin", "Neogluco_brassicin",
          "Hydroxygluco_brassicin"),
  classe = c(rep("Aliphatic", 7), "Indolic", "Aromatic", rep("Indolic", 3))
)


gls_class <- datlong %>%
  left_join(class_gls, by= "GLS") %>%
  group_by(plant_id, treatment, time, classe) %>% 
  summarise(C= sum(C), .groups = "drop")


gls_class_tot <- bind_rows(gls_class, gls_total) %>%  
  mutate(classe = factor(classe, levels = c("Aliphatic", "Indolic",
                                            "Aromatic", "Total")))   

#  lmer par classe + le total (même modèle que pour m_tot : C brut)
modeles_cl <- gls_class_tot %>% split(.$classe) %>%
  map(~ lmer(C ~ treatment * time + (1 | plant_id), data = .x))

#  tests + BH 
tab_cl <- map_dfr(modeles_cl, function(m) {
  as.data.frame(car::Anova(m, type = 2, test.statistic = "F")) %>% rownames_to_column("effet")
}, .id = "classe") %>%
  rename(p = `Pr(>F)`) %>%
  group_by(effet) %>%
  mutate(p_ajuste = p.adjust(p, method = "BH")) %>%
  ungroup()

print(tab_cl %>% dplyr::select(classe, effet, F, p, p_ajuste), n = Inf)

# assumption -> hypothèses non respectée pour Indolic
diag_cl <- map_dfr(modeles_cl, function(m) {
  d   <- model.frame(m)
  res <- resid(m)
  grp <- interaction(d$treatment, d$time)
  sd_cellule <- tapply(res, grp, sd)
  sd_temps   <- tapply(res, d$time, sd)
  data.frame(shapiro      = shapiro.test(res)$p.value,
             levene       = car::leveneTest(res, grp)$`Pr(>F)`[1],
             ratio_cellule = max(sd_cellule) / min(sd_cellule),
             ratio_temps   = max(sd_temps) / min(sd_temps))
}, .id = "classe")
diag_cl

# QQ plot 
par(mfrow = c(2, 2))
walk(names(modeles_cl), ~ { qqnorm(resid(modeles_cl[[.x]]), main = .x); qqline(resid(modeles_cl[[.x]])) })

# Transformation Indolic 
ind <- gls_class_tot %>% filter(classe == "Indolic") %>% mutate(y = log(C + 1))

m_ind <- lmer(y ~ treatment * time + (1 | plant_id), data = ind)
res_i <- resid(m_ind)
grp_i <- interaction(ind$treatment, ind$time)

shapiro.test(res_i)
car::leveneTest(res_i, grp_i)

# nouveau modèle avec les données corrigées 
gls_class_tot <- gls_class_tot %>%
  mutate(y = ifelse(classe == "Indolic", log(C + 1), C))

modeles_cl <- gls_class_tot %>% split(.$classe) %>%
  map(~ lmer(y ~ treatment * time + (1 | plant_id), data = .x))

tab_cl <- map_dfr(modeles_cl, function(m) {
  as.data.frame(car::Anova(m, type = 2, test.statistic = "F")) %>% rownames_to_column("effet")
}, .id = "classe") %>%
  rename(p = `Pr(>F)`) %>%
  group_by(effet) %>%
  mutate(p_ajuste = p.adjust(p, method = "BH")) %>%
  ungroup()

print(tab_cl %>% dplyr::select(classe, effet, F, p, p_ajuste), n = Inf)


### graphique ####
# graphique par classe 
compute_class <- gls_class_tot %>%
  group_by(classe, treatment, time) %>%
  summarise(moyenne = mean(C), SEM = sd(C) / sqrt(n()), .groups = "drop")  %>%
  mutate(treatment = factor(treatment, levels = c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")))

GLS_class <- ggplot(compute_class, aes(x = treatment, y = moyenne, fill = time)) +
  geom_bar(stat = "identity", position = position_dodge(0.7),
           width = 0.6, colour = "black") +
  geom_errorbar(aes(ymin = moyenne - SEM, ymax = moyenne + SEM),
                width = 0.25, position = position_dodge(0.7)) +
  facet_wrap(~ classe, scales = "free_y") +
  scale_x_discrete(labels = noms_trt) +
  scale_fill_manual(values = c(S4 = "#F36C5F", S5 = "#99cc99"), name = "Time") +
  xlab("Treatment") + ylab("Concentration (µg / g FW)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

GLS_class

ggsave("GLS_class.pdf", GLS_class, width = 16, height = 14, units = "cm", dpi = 300)

# graphique par composé 
compute_gls <- datlong %>%
  group_by(GLS, treatment, time) %>%
  summarise(moyenne = mean(C), SEM = sd(C) / sqrt(n()), .groups = "drop") %>%
  mutate(GLS = factor(GLS, levels = class_gls$GLS))  %>%
  mutate(treatment = factor(treatment, levels = c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")))


GLS_compose <- ggplot(compute_gls, aes(x = treatment, y = moyenne, fill = time)) +
  geom_bar(stat = "identity", position = position_dodge(0.7),
           width = 0.6, colour = "black") +
  geom_errorbar(aes(ymin = moyenne - SEM, ymax = moyenne + SEM),
                width = 0.25, position = position_dodge(0.7)) +
  facet_wrap(~ GLS, ncol = 3, scales = "free_y") +
  scale_x_discrete(labels = noms_trt) +
  scale_fill_manual(values = c(S4 = "#F36C5F", S5 = "#99cc99"), name = "Time") +
  xlab("Treatment") + ylab("Concentration (µg / g FW)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

marques_t <- tibble::tribble(
  ~GLS,                     ~treatment, ~time, ~label,
  "Glucoalyssin",           "FB",  "S5", "*",
  "Glucoalyssin",           "Mx2", "S5", "*",
  "Glucoalyssin",           "Mx4", "S5", "*",
  "Glucoalyssin",           "Ex",  "S4", "#"
) %>%
  left_join(compute_gls %>% mutate(GLS = as.character(GLS), treatment = as.character(treatment)),
            by = c("GLS", "treatment", "time")) %>%
  mutate(y = moyenne + SEM,
         x = match(treatment, c("OSR","FB","Ex","Mx1","Mx2","Mx4")) + ifelse(time == "S4", -0.175, 0.175),
         GLS = factor(GLS, levels = class_gls$GLS))

marques_c <- compute_gls %>%
  filter(GLS == "Gluco_brassicin", treatment %in% c("FB","Mx1","Mx2","Mx4")) %>%
  group_by(GLS, treatment) %>%
  summarise(y = max(moyenne + SEM), .groups = "drop") %>%
  mutate(x = match(treatment, c("OSR","FB","Ex","Mx1","Mx2","Mx4")), label = "*")

marques_t <- marques_t %>%
  mutate(taille = ifelse(label == "#", 3.5, 5)) 

plot_gls_sig <- GLS_compose +
  geom_text(data = marques_t, aes(x = x, y = y, label = label, size = taille),
            vjust = -0.3, inherit.aes = FALSE, show.legend = FALSE) +
  geom_text(data = marques_c, aes(x = x, y = y, label = label),
            vjust = -0.3, size = 5, inherit.aes = FALSE) +
  scale_size_identity() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  
plot_gls_sig
ggsave("plot_gls_sig.pdf", plot_gls_sig, width = 16, height = 14, units = "cm", dpi = 300)

session_info()
