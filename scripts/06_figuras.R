# ==============================================================
# 06 - Figuras para publicação
# ==============================================================
# Gera Figure 2 (painéis de diversidade taxonômica e funcional).
# ==============================================================
# Depende de: 03 (diversidade), 04 (modelo_Hill, modelo_RaoQ)
# Produz: resultados/painel_diversidade.pdf, .tiff, .png

library(ggpubr)
library(patchwork)
library(emmeans)
library(dplyr)
library(ggplot2)
library(glmmTMB)

# ============================================================
# GARANTIR QUE ESTAGIO ESTÁ EM INGLÊS E MODELOS CONSISTENTES
# ============================================================

# Sempre forçar tradução (idempotente: se já está em inglês, não muda)
estagio_char <- as.character(diversidade$Estagio)

if (any(estagio_char %in% c("Inicial", "Intermediario", "Tardio"))) {
  diversidade$Estagio <- factor(
    estagio_char,
    levels = c("Inicial", "Intermediario", "Tardio"),
    labels = c("Young", "Intermediate-aged", "Old")
  )
} else {
  # Já está em inglês, garantir ordem correta dos levels
  diversidade$Estagio <- factor(
    estagio_char,
    levels = c("Young", "Intermediate-aged", "Old")
  )
}

# Sempre reajustar modelos para garantir que emmeans retorna levels corretos
modelo_Hill <- glmmTMB(
  Hill ~ Estagio,
  family = tweedie(link = "log"),
  data = diversidade
)
modelo_RaoQ <- glmmTMB(
  RaoQ ~ Estagio,
  family = tweedie(link = "log"),
  data = diversidade
)

cat("Estagio levels:", levels(diversidade$Estagio), "\n")
cat("N por estágio:", table(diversidade$Estagio), "\n")

# ============================================================
# ESTATÍSTICAS DESCRITIVAS (MEDIANA E DESVIO PADRÃO)
# ============================================================

Hill_stats <- diversidade %>%
  group_by(Estagio) %>%
  summarise(
    median = median(Hill, na.rm = TRUE),
    sd = sd(Hill, na.rm = TRUE),
    ymin = median - sd,
    ymax = median + sd,
    .groups = "drop"
  )

RaoQ_stats <- diversidade %>%
  group_by(Estagio) %>%
  summarise(
    median = median(RaoQ, na.rm = TRUE),
    sd = sd(RaoQ, na.rm = TRUE),
    ymin = median - sd,
    ymax = median + sd,
    .groups = "drop"
  )

# ============================================================
# TESTES ESTATÍSTICOS (GLM TWEEDIE + EMMs + BONFERRONI)
# ============================================================

# Hill
Hill_emm <- emmeans(modelo_Hill, ~ Estagio, type = "response")
Hill.pairs <- contrast(Hill_emm, method = "pairwise", adjust = "bonferroni") %>%
  summary(infer = c(TRUE, TRUE))

# Verificar ordem dos contrastes
cat("\nContrastes Hill:\n")
print(Hill.pairs[, c("contrast", "p.value")])

Hill.pvalues <- data.frame(
  group1 = c("Young", "Young", "Intermediate-aged"),
  group2 = c("Intermediate-aged", "Old", "Old"),
  p.value = Hill.pairs$p.value,
  label = ifelse(Hill.pairs$p.value > 0.05, "ns",
                 ifelse(Hill.pairs$p.value < 0.001, "P < 0.001",
                        paste("P =", round(Hill.pairs$p.value, 3)))),
  y.position = c(14, 15, 13)
)

# RaoQ
RaoQ_emm <- emmeans(modelo_RaoQ, ~ Estagio, type = "response")
RaoQ.pairs <- contrast(RaoQ_emm, method = "pairwise", adjust = "bonferroni") %>%
  summary(infer = c(TRUE, TRUE))

cat("\nContrastes RaoQ:\n")
print(RaoQ.pairs[, c("contrast", "p.value")])

RaoQ.pvalues <- data.frame(
  group1 = c("Young", "Young", "Intermediate-aged"),
  group2 = c("Intermediate-aged", "Old", "Old"),
  p.value = RaoQ.pairs$p.value,
  label = ifelse(RaoQ.pairs$p.value > 0.05, "ns",
                 ifelse(RaoQ.pairs$p.value < 0.001, "P < 0.001",
                        paste("P =", round(RaoQ.pairs$p.value, 3)))),
  y.position = c(4.8, 5.2, 4.4)
)

# ============================================================
# PALETA DE CORES
# ============================================================

stage_colors <- c("Young" = "#D95F02",
                  "Intermediate-aged" = "#7570B3",
                  "Old" = "#1B9E77")

# ============================================================
# FIGURE 2a: EFFECTIVE SPECIES RICHNESS
# ============================================================

gg.Hill <- ggplot(data = diversidade, aes(x = Estagio, y = Hill)) +
  geom_jitter(aes(fill = Estagio),
              alpha = 0.6, size = 4, shape = 21, width = 0.2,
              color = "black", stroke = 0.3) +
  geom_errorbar(data = Hill_stats,
                aes(x = Estagio, y = median,
                    ymin = ymin, ymax = ymax),
                width = 0.15, linewidth = 1.2, color = "black",
                inherit.aes = FALSE) +
  geom_point(data = Hill_stats,
             aes(x = Estagio, y = median, fill = Estagio),
             size = 5, shape = 21, color = "black", stroke = 1.5,
             inherit.aes = FALSE) +
  stat_pvalue_manual(Hill.pvalues,
                     label = "label",
                     y.position = "y.position",
                     size = 4.5,
                     bracket.size = 0.6,
                     tip.length = 0.01) +
  scale_fill_manual(values = stage_colors) +
  scale_y_continuous(limits = c(0, 17),
                     breaks = seq(0, 16, 4),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(y = "Effective Species Richness",
       x = NULL,
       tag = "(a)") +
  theme_classic(base_size = 16) +
  theme(
    axis.title.y = element_text(size = 16, face = "bold", color = "black",
                                margin = margin(r = 10)),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.text.x = element_text(size = 14, color = "black", face = "bold"),
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.ticks.length = unit(0.2, "cm"),
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "none",
    plot.tag = element_text(size = 20, face = "bold", hjust = 0),
    plot.tag.position = c(0.02, 0.98)
  )

print(gg.Hill)

# ============================================================
# FIGURE 2b: FUNCTIONAL DIVERSITY
# ============================================================

gg.RaoQ <- ggplot(data = diversidade, aes(x = Estagio, y = RaoQ)) +
  geom_jitter(aes(fill = Estagio),
              alpha = 0.6, size = 4, shape = 21, width = 0.2,
              color = "black", stroke = 0.3) +
  geom_errorbar(data = RaoQ_stats,
                aes(x = Estagio, y = median,
                    ymin = ymin, ymax = ymax),
                width = 0.15, linewidth = 1.2, color = "black",
                inherit.aes = FALSE) +
  geom_point(data = RaoQ_stats,
             aes(x = Estagio, y = median, fill = Estagio),
             size = 5, shape = 21, color = "black", stroke = 1.5,
             inherit.aes = FALSE) +
  stat_pvalue_manual(RaoQ.pvalues,
                     label = "label",
                     y.position = "y.position",
                     size = 4,
                     bracket.size = 0.5,
                     tip.length = 0.01,
                     step.increase = 0.08) +
  scale_fill_manual(values = stage_colors) +
  scale_y_continuous(limits = c(0, 6),
                     breaks = seq(0, 6, 1),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(y = "Functional Diversity (Rao's Q)",
       x = "Successional Stage",
       tag = "(b)") +
  theme_classic(base_size = 16) +
  theme(
    axis.title = element_text(size = 16, face = "bold", color = "black",
                              margin = margin(t = 10, r = 10)),
    axis.text = element_text(size = 14, color = "black"),
    axis.text.x = element_text(face = "bold"),
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.ticks.length = unit(0.2, "cm"),
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "none",
    plot.tag = element_text(size = 20, face = "bold", hjust = 0),
    plot.tag.position = c(0.02, 0.98)
  )

print(gg.RaoQ)

# ============================================================
# COMBINAR PAINÉIS
# ============================================================

painel <- gg.Hill / gg.RaoQ +
  plot_layout(heights = c(1, 1))

print(painel)

# ============================================================
# SALVAR
# ============================================================

if (!dir.exists("resultados")) {
  dir.create("resultados")
}

ggsave("resultados/painel_diversidade.pdf",
       plot = painel, width = 8, height = 11, dpi = 300)

ggsave("resultados/painel_diversidade.tiff",
       plot = painel, width = 8, height = 11, dpi = 300, compression = "lzw")

ggsave("resultados/painel_diversidade.png",
       plot = painel, width = 8, height = 11, dpi = 300, bg = "white")

cat("\n✓ Figuras salvas em resultados/\n")
