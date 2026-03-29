# ==============================================================
# 02 - Diversidade funcional
# ==============================================================
# Calcula diversidade funcional (Rao's Q e CWM) a partir dos
# atributos imputados e da matriz de comunidade.
# ==============================================================
# Depende de: 01_imputacao_traits.R (traits, matriz)
# Produz: fd_results (RaoQ, CWM)

# Pacotes
library(FD)
library(dplyr)

# ==============================================================
# 1. Ordenar traits conforme a matriz de comunidade
# ==============================================================

# traits (do script 01) tem nomes de espécies como rownames
# matriz (do script 01) tem espécies como colunas

traits_ordered <- traits[rownames(traits) %in% colnames(matriz), ]
traits_ordered <- traits_ordered[colnames(matriz), ]

cat("Traits:", nrow(traits_ordered), "espécies\n")
cat("Matriz:", ncol(matriz), "espécies x", nrow(matriz), "parcelas\n")

# ==============================================================
# 2. Cálculo de diversidade funcional (dbFD)
# ==============================================================

fd_results <- dbFD(traits_ordered, as.data.frame.matrix(matriz))

cat("\n✓ Diversidade funcional calculada\n")
cat("  Rao's Q (range):", range(fd_results$RaoQ), "\n")
cat("  CWM traits:", colnames(fd_results$CWM), "\n")

