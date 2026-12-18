#### MPM-100 + growth analysis ####
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(car)
library(emmeans)
library(rstatix)
library(stringr)
library(sessioninfo)
select <- dplyr::select

setwd("~/Documents/Master /Thèse Master/Terrain/growth")

ordre    <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4")
couleurs <- c(OSR = "#ccc", FB = "#fa85b9", Ex = "#2196f3",
          Mx1 = "#F7F056", Mx2 = "#99ff66", Mx4 = "#015f03")
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex", Mx1 = "Mx1", Mx2 = "Mx2", Mx4 = "Mx4")


#### 1. Import ####
mpm <- read_excel("MPM-100_growth.xlsx") %>%
  rename(plant_id = Treatment, Chl = Ch1M, Flav = FlvM, Anth = AnthM, NBI = NFI) %>%
  mutate(treatment = str_extract(plant_id, "^(Mx1|Mx2|Mx4|Ex|FB|OSR)"),
         treatment = factor(treatment, levels = ordre),
         pot = sub("^(OSR|FB|Ex)(\\d+)$", "\\1_\\2", plant_id)) 

long <- mpm %>%
  pivot_longer(c(Chl, Flav, NBI, Anth, Longueur, Diamètre),
               names_to = "variable", values_to = "valeur") %>%
  mutate(variable = factor(variable, levels = c("Chl", "Flav", "NBI", "Anth", "Longueur", "Diamètre")))

resume <- long %>% group_by(variable, treatment) %>%
  summarise(moyenne = mean(valeur, na.rm = TRUE),
            SEM = sd(valeur, na.rm = TRUE) / sqrt(sum(!is.na(valeur))), .groups = "drop")

#### chlorophylle ####

m_chl <- lm(Chl ~ treatment, data = mpm)

# assumptions
shapiro.test(resid(m_chl))                              
leveneTest(resid(m_chl) ~ mpm$treatment)                
plot(m_chl, which = 1:2)

##### Diamètre ####
m_diam <- lm(Diamètre ~ treatment, data = mpm)

# conditions
shapiro.test(resid(m_diam))                              
leveneTest(resid(m_diam) ~ mpm$treatment)                
plot(m_diam, which = 1:2)

# test global
Anova(m_diam, type = 2)                                 

# chaque traitement vs OSR (Dunnett)
contrast(emmeans(m_diam, ~ treatment), "trt.vs.ctrl", ref = 1) 

contrast(emmeans(m_diam, ~ treatment), "trt.vs.ctrl", ref = "FB",
         exclude = "OSR", adjust = "mvt")


#### Flavonols ####
kruskal_test(mpm, Flav ~ treatment)

# chaque traitement vs OSR (Dunn)
dunn_test(mpm, Flav ~ treatment, p.adjust.method = "none") %>%
  filter(group1 %in% c("OSR", "FB")) %>%
  mutate(p.adj9 = p.adjust(p, method = "holm")) %>%
  select(-p.adj, -p.adj.signif)
#### Longueur ####
kruskal_test(mpm, Longueur ~ treatment)


#### Anth ####
m_anth <- lm(Anth ~ treatment, data = mpm)
shapiro.test(resid(m_anth))
car::leveneTest(resid(m_anth) ~ mpm$treatment)
car::Anova(m_anth, type = 2)

contrast(emmeans(m_anth, ~ treatment), "trt.vs.ctrl", ref = 1)              
contrast(emmeans(m_anth, ~ treatment), "trt.vs.ctrl", ref = "FB", exclude = "OSR")  

#### NBI ####
m_nbi <- lm(NBI ~ treatment, data = mpm)
shapiro.test(resid(m_nbi))
car::leveneTest(resid(m_nbi) ~ mpm$treatment)

kruskal_test(mpm, NBI ~ treatment)
dunn_test(mpm, NBI ~ treatment, p.adjust.method = "holm") %>% filter(group1 %in% c("OSR", "FB"))

#### Graphique ####

noms      <- c("Diamètre" = "Diameter", "Longueur" = "Length")
ordre_var <- c("Chl", "Flav", "Anth", "NBI", "Length", "Diameter")

resume <- resume %>%
  mutate(variable = factor(dplyr::recode(as.character(variable), !!!noms), levels = ordre_var))
long <- long %>%
  mutate(variable = factor(dplyr::recode(as.character(variable), !!!noms), levels = ordre_var))

etoiles <- tibble::tribble(
  ~variable,  ~treatment, ~label,
  "Diameter", "Ex",  "##",    # vs FB, p = 0.004
  "Diameter", "Mx1", "#",     # vs FB, p = 0.016
  "Flav",     "Mx2", "#",     # vs FB, p = 0.031
  "Flav",     "Mx4", "#",     # vs FB, p = 0.029
  "Anth",     "FB",  "**",    # vs OSR, p = 0.005
  "Anth",     "Mx1", "###",   # vs FB, p < 0.001
  "Anth",     "Mx2", "#",     # vs FB, p = 0.010
  "Anth",     "Mx4", "##"     # vs FB, p = 0.006
)
etoiles <- etoiles %>%
  left_join(resume %>% select(variable, treatment, moyenne, SEM),
            by = c("variable", "treatment")) %>%
  mutate(y = moyenne + SEM,
         variable = factor(variable, levels = ordre_var))
etoiles <- etoiles %>%
  mutate(taille = ifelse(grepl("#", label), 3, 4),
         haut   = ifelse(grepl("#", label), -0.25, -0.5))

noms_complets <- c(
  Chl      = "Chlorophyll content",
  Flav     = "Flavonol index",
  Anth     = "Anthocyanin index",
  NBI      = "Nitrogen balance index (NBI)",
  Length   = "Length",
  Diameter = "Diameter"
)

physiological_trait <- ggplot(resume, aes(treatment, moyenne, fill = treatment)) +
  geom_col(width = 0.6, colour = "black") +
  geom_errorbar(aes(ymin = moyenne - SEM, ymax = moyenne + SEM), width = 0.25) +
  geom_text(data = etoiles,
            aes(treatment, y, label = label, size = taille, vjust = haut),
            inherit.aes = FALSE) +
  scale_size_identity() +
  facet_wrap(~ variable, scales = "free_y",
             labeller = labeller(variable = noms_complets)) +
  scale_x_discrete(labels = noms_trt) +
  scale_fill_manual(values = couleurs, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, .18))) +
  labs(x = "Treatment", y = NULL) +
  theme_bw() +
  theme(strip.text = element_text(face = "bold"))

ggsave("physiological_trait.pdf", physiological_trait, width = 16, height = 14, units = "cm", dpi = 300)

session_info()
