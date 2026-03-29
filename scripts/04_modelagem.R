# ==============================================================
# 04 - Modelagem estatística
# ==============================================================
# GLMs (família Tweedie) para Hill numbers e Rao's Q entre
# estágios sucessionais. Comparações com emmeans + Bonferroni.
# ==============================================================
# Depende de: 03_indices_diversidade.R (diversidade)
# Produz: modelo_Hill, modelo_RaoQ

library(lmtest)
#install.packages('glmmTMB')
library(glmmTMB)
#remotes::install_github("easystats/report")
library(report)

modelo_Hill <- glmmTMB(
  Hill ~  Estagio ,
  family = tweedie(link = "log"),
  data = diversidade
)
modelo_Hill_1<-glmmTMB(
  Hill ~  Estagio ,
  family = tweedie(link = "log"),
  data = diversidade
)

summary(modelo_Hill_1)
library(car)
Anova(modelo_Hill_1, type = "II")
library(emmeans)
emm_hill <- emmeans(modelo_Hill_1, ~ Estagio, type = "response")
summary(emm_hill)
pairs(emm_hill, adjust = "bonferroni")


# Plotar Residuals vs Predicted
valores_preditos_Hill <- predict(modelo_Hill, type = "response")

#  os valores preditos e calcular os resíduos
residuos_Hill <- residuals(modelo_Hill, type = "pearson")

# Plotar Valores Preditos vs Resíduos
plot(valores_preditos_Hill, residuos_Hill,
     xlab = "Valores Preditos",
     ylab = "Resíduos de Pearson",
     main = "Valores Preditos vs Resíduos", pch=20)
abline(h = 0, col = "red")

bptest(modelo_Hill)
summary(modelo_Hill)



modelo_RaoQ <- glmmTMB(
  RaoQ ~  Estagio ,
  family = tweedie(link = "log"),
  data = diversidade
)
summary(modelo_RaoQ)

# Utilizando GLM com família Gamma como alternativa
library(statmod)
# Definindo a família Tweedie
tweedie_family <- tweedie(var.power = 1.5, link.power = 0)

modelo_alternativo_glm <- glm(
  RaoQ ~ Estagio,
  family=tweedie_family,
  data = diversidade
)

report(modelo_alternativo_glm)
summary(modelo_alternativo_glm)
# Plotar Residuals vs Predicted
valores_preditos_RaoQ <- predict(modelo_RaoQ, type = "response")

#  os valores preditos e calcular os resíduos
residuos_RaoQ <- residuals(modelo_RaoQ, type = "pearson")

# Plotar Valores Preditos vs Resíduos
plot(valores_preditos_RaoQ, residuos_RaoQ,
     xlab = "Valores Preditos",
     ylab = "Resíduos de Pearson",
     main = "Valores Preditos vs Resíduos", pch=20)
abline(h = 0, col = "red")

bptest(modelo_RaoQ)
summary(modelo_RaoQ)

# 2. RaoQ (functional diversity)
summary(modelo_RaoQ)
Anova(modelo_RaoQ, type = "II")

emm_raoq <- emmeans(modelo_RaoQ, ~ Estagio, type = "response")
summary(emm_raoq)
pairs(emm_raoq, adjust = "bonferroni")
