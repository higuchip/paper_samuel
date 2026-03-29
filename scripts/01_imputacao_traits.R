# ==============================================================
# 01 - Imputação filogenética de atributos funcionais
# ==============================================================
# Lê dados_limpo, cria a matriz de comunidade, carrega atributos
# funcionais do FT_database, faz a junção com as espécies da
# comunidade e realiza imputação filogenética (Rphylopars +
# V.PhyloMaker2).
# ==============================================================
# Depende de: dados/dados_limpo.csv
# Produz: dados_limpo, matriz, com_traits_filled, traits

# Pacotes
library(dplyr)
library(rgbif)
library(purrr)
library(tibble)
library(ape)
library(flora)
#remotes::install_github("jinyizju/V.PhyloMaker2")
library(V.PhyloMaker2)
library(Rphylopars)
library(vegan)

# Função para correção taxonômica via Flora do Brasil
source("https://gist.githubusercontent.com/higuchip/a5830ae2d0969e586e9bec8b5421107b/raw/a4da0888bd0444b8730369457fc1c70886fcf574/get_flora_corrected_names.R")

# ==============================================================
# 0. Leitura dos dados limpos
# ==============================================================

dados_limpo <- read.csv2("dados/data.csv")

cat("✓ dados_limpo:", nrow(dados_limpo), "registros,",
    length(unique(dados_limpo$Species)), "espécies\n")
cat("  Colunas:", paste(colnames(dados_limpo), collapse = ", "), "\n")

# ==============================================================
# 1. Matriz de comunidade (parcela x espécie)
# ==============================================================

matriz <- table(dados_limpo$Parcela, dados_limpo$Species)
cat("Matriz de comunidade:", nrow(matriz), "parcelas x", ncol(matriz), "espécies\n")

# ==============================================================
# 2. Carregar atributos funcionais do FT_database (LABDENDRO)
# ==============================================================

leaf.traits <- read.table(
  "https://raw.githubusercontent.com/higuchip/FT_database/master/leaf_traits.csv",
  header = TRUE, dec = ",", sep = ";"
)

wd <- read.table(
  "https://raw.githubusercontent.com/higuchip/FT_database/master/wood_density.csv",
  header = TRUE, dec = ",", sep = ";"
)

# Médias por espécie
leaf.traits.mean <- leaf.traits %>%
  group_by(Species) %>%
  summarize(
    mean.la  = mean(Leaf.area, na.rm = FALSE),
    mean.sla = mean(Specific.Leaf.Area, na.rm = FALSE)
  )

wd.mean <- wd %>%
  group_by(Species) %>%
  summarize(
    mean.wd = mean(Wood.Density, na.rm = FALSE),
    mean.h  = mean(Height, na.rm = FALSE)
  )

# Tabela combinada de traits
labdendro_traits <- inner_join(leaf.traits.mean, wd.mean, by = "Species")

# ==============================================================
# 3. Correção taxonômica dos nomes do FT_database
# ==============================================================

nomes_originais_labdendro <- unique(labdendro_traits$Species)
correcao_labdendro <- get_flora_corrected_names(nomes_originais_labdendro)
labdendro_traits$Species <- correcao_labdendro$corrected.name

labdendro_traits_ordered <- labdendro_traits[order(labdendro_traits$Species), ]

# Correção manual
if (!"Myrsine lorentziana" %in% labdendro_traits_ordered$Species &
    "Myrsine umbellata" %in% labdendro_traits_ordered$Species) {
  row_umbellata <- labdendro_traits_ordered[labdendro_traits_ordered$Species == "Myrsine umbellata", ]
  row_lorentziana <- row_umbellata
  row_lorentziana$Species <- "Myrsine lorentziana"
  labdendro_traits_ordered <- rbind(labdendro_traits_ordered, row_lorentziana)
  labdendro_traits_ordered <- labdendro_traits_ordered[order(labdendro_traits_ordered$Species), ]
  cat("→ Myrsine lorentziana: traits herdados de Myrsine umbellata\n")
}

# ==============================================================
# 4. Junção: espécies da comunidade + atributos funcionais
# ==============================================================

# Dataframe com espécies da comunidade
com_traits <- data.frame(Species = colnames(matriz))

# Inicializar colunas com NA
for (attr in c("mean.la", "mean.sla", "mean.wd", "mean.h")) {
  com_traits[[attr]] <- NA
}

# Merge com dados do LABDENDRO
merged_data <- merge(com_traits, labdendro_traits_ordered,
                     by = "Species", all.x = TRUE,
                     suffixes = c("_com", "_labdendro"))

com_traits_filled <- merged_data[, c("Species",
                                     "mean.la_labdendro",
                                     "mean.sla_labdendro",
                                     "mean.wd_labdendro",
                                     "mean.h_labdendro")]

colnames(com_traits_filled) <- c("Species", "mean.la", "mean.sla", "mean.wd", "mean.h")

cat("\nEspécies com traits:", sum(complete.cases(com_traits_filled)), "/",
    nrow(com_traits_filled), "\n")

# ==============================================================
# 5. Construção da filogenia (V.PhyloMaker2)
# ==============================================================

taxonomic_info <- map_dfr(com_traits_filled$Species, function(species) {
  backbone_info <- name_backbone(species)
  tibble(
    species = species,
    genus   = backbone_info$genus,
    family  = backbone_info$family
  )
})
taxonomic_info_df <- as.data.frame(taxonomic_info)

tree <- phylo.maker(
  sp.list  = taxonomic_info_df,
  tree     = GBOTB.extended.TPL,
  nodes    = nodes.info.1.TPL,
  scenarios = "S3"
)

write.tree(tree$scenario.3, "resultados/my.tre")
my_tree <- read.tree("resultados/my.tre")

# Ajustar nomes (underscore → espaço)
my_tree$tip.label <- gsub("_", " ", my_tree$tip.label)

# ==============================================================
# 6. Preparar dados para imputação
# ==============================================================

colnames(com_traits_filled)[2:5] <- c("LA", "SLA", "WD", "h")

dados_funcionais_matched <- com_traits_filled %>%
  filter(Species %in% my_tree$tip.label)

# Ordenar conforme a filogenia
ordem <- match(dados_funcionais_matched$Species, my_tree$tip.label)
dados_funcionais_matched <- dados_funcionais_matched[order(ordem), ]
colnames(dados_funcionais_matched)[1] <- "species"

# ==============================================================
# 7. Imputação filogenética (Rphylopars)
# ==============================================================

p_BM <- phylopars(
  trait_data  = dados_funcionais_matched,
  tree        = my_tree,
  pheno_error = FALSE
)

traits <- p_BM$anc_recon[1:nrow(dados_funcionais_matched), ]
traits <- as.data.frame(traits)

cat("\n✓ Imputação concluída:", nrow(traits), "espécies x",
    ncol(traits), "traits\n")

# ==============================================================
# 8. Resumo da imputação
# ==============================================================

dados_originais <- dados_funcionais_matched[, c("LA", "SLA", "WD", "h")]
rownames(dados_originais) <- dados_funcionais_matched$species

na_counts <- colSums(is.na(dados_originais))
total_values <- nrow(dados_originais)

imputation_summary <- data.frame(
  Trait = names(na_counts),
  Missing = na_counts,
  Total = total_values,
  Percent_Imputed = round((na_counts / total_values) * 100, 2)
)

cat("\n=== RESUMO DA IMPUTAÇÃO ===\n")
print(imputation_summary)

total_cells <- nrow(dados_originais) * ncol(dados_originais)
total_missing <- sum(is.na(dados_originais))
cat("\nTotal de células:", total_cells, "\n")
cat("Células faltantes:", total_missing, "\n")
cat("Percentual imputado:", round((total_missing / total_cells) * 100, 2), "%\n")

# Salvar resumos
write.csv(imputation_summary, "resultados/imputation_summary.csv", row.names = FALSE)

species_imputation <- dados_funcionais_matched %>%
  mutate(
    n_missing = rowSums(is.na(select(., LA, SLA, WD, h))),
    percent_missing = round((n_missing / 4) * 100, 2)
  ) %>%
  select(species, n_missing, percent_missing) %>%
  arrange(desc(n_missing))

write.csv(species_imputation, "resultados/species_imputation_details.csv", row.names = FALSE)

# Tabela para manuscrito (Table S1)
imputation_table <- data.frame(
  Functional.Trait = c("Leaf Area (LA, cm²)",
                       "Specific Leaf Area (SLA, cm²/g)",
                       "Wood Density (WD, g/cm³)",
                       "Maximum Height (h, m)"),
  Species.with.Data = sapply(c("LA", "SLA", "WD", "h"),
                             function(x) sum(!is.na(dados_funcionais_matched[[x]]))),
  Species.Imputed = sapply(c("LA", "SLA", "WD", "h"),
                           function(x) sum(is.na(dados_funcionais_matched[[x]]))),
  Percent.Imputed = sapply(c("LA", "SLA", "WD", "h"),
                           function(x) round((sum(is.na(dados_funcionais_matched[[x]])) /
                                                nrow(dados_funcionais_matched)) * 100, 1))
)

write.csv(imputation_table, "resultados/Table_S1_Trait_Imputation.csv", row.names = FALSE)
print(imputation_table)
