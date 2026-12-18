### Pieris brassicae analysis #####
library(readxl)
library(dplyr)
library(tidyverse)
library(emmeans)     
library(car)        
library(Matrix)
library(lme4)        
library(tidyr)
library(stringr)
library(readr)
library(Skillings.Mack)
library(sessioninfo)

## Paramètres 
setwd("~/Documents/Master /Thèse Master/Terrain/Pieris")
data <-"pieris_brassicae_R.xlsx"


larve <- read_excel(data, sheet = "Larve", na = "NA", .name_repair = function(x) str_trim(x),
                    col_types = c("text", "text", "text", "date", rep("text", 6)))


couleurs <- c(OSR = "#ccc", FB = "#fa85b9", Ex = "#2196f3") 
noms_trt <- c(OSR = "WOR", FB = "FB+WOR", Ex = "Ex")

theme_set(theme_bw(base_size = 12))


#### Pontes ####
ponte <- read_excel(data, sheet = "Ponte", .name_repair = function(x) str_trim(x)) |> 
  mutate(
    plante_id= paste(cage, plante, sep=""),
    treatment= factor(treatment, levels = c("OSR", "FB", "Ex")),
    cage = factor(cage)
  )

ponte_plante <- ponte |>
  group_by(plante_id, cage, treatment) |>
  summarise(n_pontes= n(), n_oeufs_tot= sum(n_oeufs), taille_moy= mean(n_oeufs), .groups = "drop")

print(ponte_plante |> group_by(treatment) |>
        summarise(n = n(), moy = mean(n_oeufs_tot), sd = sd(n_oeufs_tot), med = median(n_oeufs_tot)))

##### Graphiques #### 
# visualisation
hist(log(ponte_plante$n_oeufs_tot+1))
hist(ponte_plante$n_oeufs_tot)

# répartition des pontes
g_b <- ggplot(ponte, aes(plante, n_oeufs, fill = treatment)) +
  geom_col(colour = "white", linewidth = .3) +
  facet_wrap(~ cage, nrow = 1, scales = "free_x", labeller = label_both) +
  scale_fill_manual(values = couleurs) +
  labs(x = NULL, y = "Eggs", fill = "Treatment",
       title = " Distribution of Eggs by Plant and by Cage") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
g_b

# tailles des pontes
g_c <- ggplot(ponte, aes(n_oeufs, fill = treatment)) +
  geom_histogram(binwidth = 5, colour = "white") +
  facet_wrap(~ treatment, ncol = 1) +
  scale_fill_manual(values = couleurs, guide = "none") +
  labs(x = "number of eggs per clutch", y = "Nomber of clutch", title = "Clutch size")
g_c

# nombres de pontes vs oeufs
g_d <- ggplot(ponte_plante, aes(n_pontes, n_oeufs_tot, colour = treatment)) +
  geom_jitter(width = .1, size = 3) +
  scale_colour_manual(values = couleurs, labels = noms_trt) +
  labs(x = "Number of egg clutchs per plant", y = "Egg per plant", colour = "Treatment",
       title = "Number of egg clutchs vs eggs")
g_d

#### Modèle ####
select <- dplyr::select
test_sm <- function(data, y, titre, B = 10000) {
  d <- data |>
    mutate(cage = as.character(cage), treatment = as.character(treatment)) |>
    select(cage, treatment, valeur = all_of(y))
  
  mat <- d |>
    pivot_wider(names_from = cage, values_from = valeur) |>
    arrange(match(treatment, c("OSR", "FB", "Ex")))
  m <- as.matrix(select(mat, -treatment))
  rownames(m) <- mat$treatment
  
  cat("\n=====", titre, "=====\n")
  print(m)                       
  set.seed(1)                     
  res <- Ski.Mack(m, simulate.p.value = TRUE, B = B)
  print(res)
  invisible(res)
}

test_sm(ponte_plante, "n_oeufs_tot", "Oeufs par plante")
test_sm(ponte_plante, "n_pontes",    "Nombre de ponte par plante")
test_sm(ponte_plante, "taille_moy",  "Taille moyenne d'une ponte, par plante")

#### sans cage 2 ####
# on retire toute la cage 2
test_sm(filter(ponte_plante, cage != 2), "n_pontes", "pontes sans la cage 2")

# on retire seulement la plante FB de la cage 2 (elle devient NA dans la matrice)
ponte_sans_fb2 <- filter(ponte_plante, !(cage == 2 & treatment == "FB"))
test_sm(ponte_sans_fb2, "n_pontes", "Pontes sans la plante FB2")

d_sans2 <- filter(ponte_plante, cage != 2) |> arrange(treatment, cage)
pairwise.wilcox.test(d_sans2$n_pontes, d_sans2$treatment, paired = TRUE, p.adjust.method = "holm")

#### Larves ####
larve_long <- larve |>
  pivot_longer(Mass_L1:Stade_L3, names_to = c(".value", "L"), names_pattern = "(Mass|Stade)_L(\\d)") |>
  mutate(
    Stade     = str_trim(Stade),                              
    cage      = str_remove(cage, "C"),
    plante_id = paste(cage, plante, sep = "_"),
    treatment = factor(treatment, levels = c("OSR", "FB", "Ex")),
    date      = as.Date(date),
    jour      = as.numeric(date - as.Date("2026-04-08")),      
    Mass      = parse_number(as.character(Mass))
  )
# moyenne par plante et par date 
masse_plante <- larve_long |>
  filter(Stade == "pesee", !is.na(Mass)) |>
  group_by(cage, plante_id, plante, treatment, jour) |>
  summarise(n_pesees = n(), masse_moy = mean(Mass), .groups = "drop")

masse_plante |> filter(jour <= 14) |> count(jour, treatment) |> pivot_wider(names_from = treatment, values_from = n)

masse_trt <- masse_plante |> filter(jour <= 14) |>
  group_by(treatment, jour) |>
  summarise(n_plantes = n(), n_larves = sum(n_pesees),
            moyenne = mean(masse_moy), sd = sd(masse_moy), mediane = median(masse_moy), .groups = "drop")
print(masse_trt, n = Inf)


# Modèle 
# Niveau initial J0
d0 <- masse_plante |> filter(jour == 0)
test_sm(d0, "masse_moy", "Masse moyenne à J0")

# pente de croissance par plante  
pentes <- masse_plante |>
  filter(jour <= 12) |>                                  
  group_by(cage, plante_id, plante, treatment) |>
  filter(n() >= 3) |>                                    
  summarise(n_dates = n(), pente = coef(lm(log(masse_moy) ~ jour))[["jour"]], .groups = "drop")

setdiff(unique(masse_plante$plante_id), pentes$plante_id) 
test_sm(pentes, "pente", "Pente de croissance (log mg / jour), plantes avec >= 3 dates") 

# Graphique - annexes 
# croissance masse larvaire 
g_m <- ggplot(filter(masse_plante, jour <= 16), aes(jour, masse_moy, colour = treatment)) +
  geom_point(alpha = .5) +                                         
  stat_summary(fun = mean, geom = "line", linewidth = 1.2) +       
  stat_summary(fun.data = mean_se, geom = "errorbar", width = .3) +  
  scale_y_log10() + scale_colour_manual(values = couleurs, labels = noms_trt) +
  labs(x = "Time", y = "mean mass per plant, mg (log)", colour = "Treatment",
       title = "Mass larvae")
 
Pieris <- ggplot(ponte_plante, aes(treatment, n_pontes)) +
  geom_boxplot(outlier.shape = NA, width = .5, fill = NA, colour = "black") +
  geom_point(aes(colour = treatment), size = 3) +
  scale_colour_manual(values = couleurs, guide = "none") +
  scale_x_discrete(labels = noms_trt) +
  labs(x = NULL, y = "Clutches per plant")

session_info()



