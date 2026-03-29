# ==============================================================
# 03 - Índices de diversidade
# ==============================================================
# Calcula Hill numbers (riqueza efetiva) e monta o dataframe
# de diversidade por parcela com RaoQ. Traduz estágios para
# inglês.
# ==============================================================
# Depende de: 01 (dados_limpo, matriz), 02 (fd_results)
# Produz: diversidade (dataframe por parcela)

# Pacotes
library(vegan)
library(dplyr)

# ==============================================================
# 1. Shannon e Hill numbers por parcela
# ==============================================================

H <- diversity(matriz)
diversidade <- data.frame(
  Parcela = as.integer(names(H)),
  H = as.numeric(H)
)

# Adicionar Hill number (riqueza efetiva)
diversidade <- diversidade %>%
  mutate(Hill = exp(H))

# ==============================================================
# 2. Adicionar Idade e Estágio (a partir de dados_limpo)
# ==============================================================

info_parcelas <- dados_limpo %>%
  group_by(Parcela) %>%
  summarise(
    Idade   = first(Idade),
    Estagio = first(Estagio),
    .groups = "drop"
  )
info_parcelas %>% print(n=32)


diversidade <- diversidade %>%
  left_join(info_parcelas, by = "Parcela")

# ==============================================================
# 3. Adicionar Rao's Q (da diversidade funcional)
# ==============================================================

diversidade$RaoQ <- fd_results$RaoQ

# ==============================================================
# 4. Traduzir estágios para inglês (para modelos e figuras)
# ==============================================================

diversidade$Estagio <- factor(
  diversidade$Estagio,
  levels = c("Inicial", "Intermediario", "Tardio"),
  labels = c("Young", "Intermediate-aged", "Old")
)

diversidade <- diversidade %>%
  select(Parcela, Idade, Estagio, H, Hill, RaoQ)

cat("\n✓ Dataframe de diversidade criado:", nrow(diversidade), "parcelas\n")
cat("  Estágios:", paste(table(diversidade$Estagio), collapse = ", "), "\n")
print(diversidade)
