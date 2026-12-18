#### Link entre between VOCs - GLS - EcoPlate - pH - CHN - Pieris - MPM ####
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
library(ggpubr)  
library(patchwork)
library(stringr)
library(tidyverse)
library(ggrepel)
select <- dplyr::select
recode <- dplyr::recode
library(purrr) 
library(sessioninfo)

setwd("~/Documents/Master /Thèse Master/Terrain/Ecoplate /Ecoplate_S3_S4_S5")

cor_lien <- function(data, x, y, lien, par = "sampling") {
  data$groupe <- if (is.null(par)) "unique" else data[[par]]
  grille <- expand.grid(x = x, y = y, stringsAsFactors = FALSE)
  
  map_dfr(split(data, data$groupe), function(d) {
    map_dfr(seq_len(nrow(grille)), function(i) {
      a  <- d[[grille$x[i]]]
      b  <- d[[grille$y[i]]]
      ok <- !is.na(a) & !is.na(b)
      ct <- cor.test(a[ok], b[ok], method = "spearman", exact = FALSE)
      tibble(lien = lien, stade = unique(d$groupe),
             x = grille$x[i], y = grille$y[i],
             n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
    })
  }) %>%
    mutate(p_holm = p.adjust(p, method = "holm"))
}

#### données #####
#### EcoPlate ####
setwd("~/Documents/Master /Thèse Master/Terrain/Ecoplate /Ecoplate_S3_S4_S5")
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

ordre              <- c("OSR", "FB", "Ex", "Mx1", "Mx2", "Mx4", "Control")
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

auc <- auc %>% filter(!(sampling == "S5" & grepl("^Mx4", pot)))

#### Sol ####
setwd("~/Documents/Master /Thèse Master/Terrain/CHN")
chn <- read_excel("CHN_R.xlsx") %>%
  filter(Stage %in% c("S3", "S4", "S5"), Treatment != "Control") %>%
  transmute(sampling = Stage,
            pot = paste(Treatment, Replicate, sep = "_"),
            C = Carbone_pct, N = Azote_pct, CN = CN)

setwd("~/Documents/Master /Thèse Master/Terrain/pH")
ph <- read_excel("pH_R.xlsx") %>%
  filter(Stage %in% c("S3", "S4", "S5"), Treatment != "Control") %>%
  transmute(sampling = Stage,
            pot = paste(Treatment, Replicate, sep = "_"),
            pH = pH)

sol <- inner_join(chn, ph, by = c("sampling", "pot"))   # garde les pots qui ont CHN et pH
#### GLS #####
setwd("~/Documents/Master /Thèse Master/Terrain/GLs")
gls_noms <- c("Glucoraphanin", "Progoitrin_isomer", "Glucoalyssin", "Gluco_napoleiferin",
              "Gluconapin", "Butyl_GS", "Gluco_brassicanapin", "Gluco_brassicin",
              "Gluco_nasturtiin", "Methoxyglucobrassicin", "Neogluco_brassicin",
              "Hydroxygluco_brassicin")
indoliques   <- c("Gluco_brassicin", "Hydroxygluco_brassicin",
                  "Methoxyglucobrassicin", "Neogluco_brassicin")
aliphatiques <- setdiff(gls_noms, c(indoliques, "Gluco_nasturtiin"))

gls <- read_excel("Gls_R.xlsx") %>%
  rename(sampling = time) %>%
  mutate(pot = sub("^(OSR|FB|Ex)(\\d+)$", "\\1_\\2", name),   # OSR8 -> OSR_8
         GLS_total = rowSums(across(all_of(gls_noms))),
         GLS_aliph = rowSums(across(all_of(aliphatiques))),
         GLS_indol = rowSums(across(all_of(indoliques)))) %>%
  dplyr::select(sampling, pot, GLS_total, GLS_aliph, GLS_indol)

#### vocs ####
setwd("~/Documents/Master /Thèse Master/Terrain/VOCs")
v <- read_excel("Vocs_R.xlsx", col_names = FALSE, na = c("NA", ""))
Vocs <- v[-(1:2), ]
names(Vocs) <- c("compound", paste(unlist(v[1, -1]), unlist(v[2, -1]), sep = "__"))
terpenes <- c("alpha-pinene", "beta-Terpinene", "3-carene", "D-Limonene")

vocs <- Vocs %>%
  mutate(compound = trimws(compound)) %>%
  filter(compound %in% terpenes) %>%
  pivot_longer(-compound, names_to = c("sampling", "plant"),
               names_sep = "__", values_to = "area") %>%
  filter(sampling == "S4") %>%
  mutate(area = as.numeric(area)) %>%
  group_by(sampling, plant) %>%
  filter(!all(is.na(area))) %>%                   # échantillon manquant -> retiré, pas 0
  summarise(VOC_total = sum(area, na.rm = TRUE), .groups = "drop") %>%
  mutate(pot = sub("^(OSR|FB|Ex)(\\d+)$", "\\1_\\2", plant)) %>%   # même format de pot
  dplyr::select(sampling, pot, VOC_total)

#### Pieris ####
setwd("~/Documents/Master /Thèse Master/Terrain/Pieris")
data <-"pieris_brassicae_R.xlsx"
larve <- read_excel(data, sheet = "Larve", na = "NA", .name_repair = function(x) str_trim(x),
                    col_types = c("text", "text", "text", "date", rep("text", 6)))
stade_pieris <- "S5"
ponte <- read_excel(data, sheet = "Ponte", .name_repair = function(x) str_trim(x)) |> 
  mutate(
    plante_id= paste(cage, plante, sep=""),
    treatment= factor(treatment, levels = c("OSR", "FB", "Ex")),
    cage = factor(cage)
  )

ponte_plante <- ponte |>
  group_by(plante_id, cage, treatment) |>
  summarise(n_pontes= n(), n_oeufs_tot= sum(n_oeufs), taille_moy= mean(n_oeufs), .groups = "drop")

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
 
masse_plante <- larve_long |>
  filter(Stade == "pesee", !is.na(Mass)) |>
  group_by(cage, plante_id, plante, treatment, jour) |>
  summarise(n_pesees = n(), masse_moy = mean(Mass), .groups = "drop")

pentes <- masse_plante |>
  filter(jour <= 12) |>                                  
  group_by(cage, plante_id, plante, treatment) |>
  filter(n() >= 3) |>                                    
  summarise(n_dates = n(), pente = coef(lm(log(masse_moy) ~ jour))[["jour"]], .groups = "drop")

pieris <- ponte_plante %>%
  left_join(ponte %>% distinct(plante_id, plante), by = "plante_id") %>%
  transmute(pot      = sub("^(OSR|FB|Ex)(\\d+)$", "\\1_\\2", plante),   # FB4 -> FB_4
            n_pontes = n_pontes,
            n_oeufs  = n_oeufs_tot) %>%
  left_join(pentes %>%
              transmute(pot = sub("^(OSR|FB|Ex)(\\d+)$", "\\1_\\2", plante),
                        pente_larve = pente),
            by = "pot")


##### Mpm 
setwd("~/Documents/Master /Thèse Master/Terrain/growth")
mpm <- read_excel("MPM-100_growth.xlsx") %>%
  rename(plant_id = Treatment, Chl = Ch1M, Flav = FlvM, Anth = AnthM, NBI = NFI) %>%
  mutate(treatment = str_extract(plant_id, "^(Mx1|Mx2|Mx4|Ex|FB|OSR)"),
         treatment = factor(treatment, levels = ordre),
         pot = sub("^(OSR|FB|Ex)(\\d+)$", "\\1_\\2", plant_id)) 

morpho <- mpm %>%
  transmute(sampling = "S5",                         
            pot,
            longueur = Longueur,
            diametre = Diamètre,
            NBI, Chl, Flav, Anth)


##### Linking ####

# Sol - AUC: le pH et le CHN expliquent - ils l'activité microbienne ?
l1 <- auc %>% inner_join(sol, by = c("sampling", "pot")) %>%
  cor_lien(x = c("pH", "C", "N"), y = "AUC", lien = "Sol - EcoPlate")

# AUC -  plante : l'activité microbienne est-elle liée aux GLS 
l2 <- gls %>% inner_join(auc, by = c("sampling", "pot")) %>%
  cor_lien(x = "AUC", y = c("GLS_total", "GLS_indol"),
           lien = "2. EcoPlate - GLS")

# AUC - plante : l'activité microbienne est-elle liée aux VOCs ? (S4)
l3 <- vocs %>% inner_join(auc, by = c("sampling", "pot")) %>%
  cor_lien(x = "AUC", y = "VOC_total", lien = "3. EcoPlate - VOCs")

# Plante - Pieris : les VOCs sont-ils liés à la ponte / croissance de Pieris ?
#    (VOCs S4 seulement : décalage dans le temps avec le test Pieris)
l4 <- pieris %>% inner_join(vocs, by = "pot") %>%
  cor_lien(x = "VOC_total", y = c("n_pontes", "pente_larve"),
           lien = "4. VOCs - Pieris", par = NULL)

# Plante  Piers : les GLS sont-ils liés à la ponte / croissance de Pieris ?
l5 <- pieris %>% inner_join(gls %>% filter(sampling == stade_pieris), by = "pot") %>%
  cor_lien(x = c("GLS_total", "GLS_indol"), y = c("n_pontes", "pente_larve"),
           lien = "5. GLS - Pieris", par = NULL)

# AUC - Pieris (lien INDIRECT, exploratoire)
l6 <- pieris %>% inner_join(auc %>% filter(sampling == stade_pieris), by = "pot") %>%
  cor_lien(x = "AUC", y = c("n_pontes", "pente_larve"),
           lien = "6. EcoPlate - Pieris", par = NULL)
session_info()

