# ==============================================================
# 05 - Ordenação multivariada
# ==============================================================
# NMDS (composição taxonômica), PCA (composição funcional via
# CWM), PERMANOVA e análise de espécies indicadoras.
# ==============================================================
# Depende de: 01 (dados_limpo, matriz), 02 (fd_results),
#             03 (diversidade)
# Produz: Figura3.jpeg, Figura4.tiff em resultados/

library(ade4)
library(FactoMineR)
library(factoextra)
library(ggpubr)
library(vegan)
library(indicspecies)
library(ggthemes)

########TAXONOMICA###################

# Nota: diversidade$Estagio já está em inglês (traduzido no script 03)

matriz_estagio <- table(dados_limpo$Species, dados_limpo$Setor)

matriz_nmds <- matriz
colnames(matriz_nmds)<-make.cepnames(colnames(matriz))

spp_NMDS<-metaMDS(as.data.frame.matrix(matriz), # Our community-by-species matrix
                  k=3) # The number of reduced dimensions
jpeg(filename = "resultados/Figura3.jpeg",
     width = 3000, height = 3000, units = "px", pointsize = 12,
     quality = 75,
     bg = "white", res = 300)

fig <-ordiplot(spp_NMDS, type = "none")
points(fig, "sites", pch=19,select=diversidade$Estagio=="Young", col='lightblue',
       cex=2)
points(fig, "sites", pch=19, col='red', cex=2,
       select=diversidade$Estagio=="Intermediate-aged")
points(fig, "sites", pch=19, col='black', cex=2,select=diversidade$Estagio=="Old")

sp.names <- make.cepnames(colnames(matriz))
stems <- colSums(matriz)
orditorp(spp_NMDS, "sp", label = sp.names,
         priority=stems, pch="+", pcol="grey", cex=1)
legend(x = "bottomright", legend = c("Young", "Intermediate-aged",
                                 'Old'), pch = c(19,19,19),
       col=c('lightblue', 'red', 'black'), cex=c(2,2,2))

ordihull(spp_NMDS,groups=diversidade$Estagio,draw="polygon",label=F)
# Adiciona a significância estatística
text(x =- 1, y = 1,
     labels = "PERMANOVA: p < 0.001",
     pos = 4, cex = 1.2, col = "blue")

dev.off()


adonis2(as.data.frame.matrix(matriz) ~ diversidade$Estagio)

#install.packages('indicspecies')
#citation("indicspecies")

indval <- multipatt(as.data.frame.matrix(matriz), diversidade$Estagio,
                    control = how(nperm=999))
summary(indval)



#############FUNCIONAL#######################

fd_results$CWM


res.pca.cwm <- PCA(fd_results$CWM, graph = FALSE)
eig.val.cwm <- get_eigenvalue(res.pca.cwm)
res.pca.cwm$eig

fviz_eig(res.pca.cwm, addlabels = TRUE)
fviz_pca_var(res.pca.cwm, col.var = "black")

vetores<-fviz_pca_var(res.pca.cwm, col.var = "contrib",
                      gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                      repel = TRUE)


var2<-get_pca_ind(res.pca.cwm) # Extract the
var2
coord.ord<-var2$coord[,1:2]
coord.ord
diversidade
coord.ord<-cbind(coord.ord,
                 as.factor(diversidade$Estagio))

colnames(coord.ord)[3]<-"Estagio"
coord.ord
coord.ord<-as.data.frame(coord.ord)
levels(coord.ord$Estagio)<-c("Inicial", "Intermediaria", "Antiga")


fviz_pca_var(res.pca.cwm, col.var = "contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"))

fviz_pca_ind(res.pca.cwm,
             geom.ind = "point", # show points only (nbut not "text")
             col.ind = diversidade$Estagio, # color by groups
             palette = c("#00AFBB", "#E7B800", "#FC4E07"),
             addEllipses = TRUE, # Concentration ellipses
             legend.title = "Groups"
)


ind.p <- fviz_pca_ind(res.pca.cwm, geom = "point", col.ind =
                        diversidade$Estagio)
ggpubr::ggpar(ind.p,
              xlab = "PC1", ylab = "PC2",
              legend.title = "Classe de Idade", legend.position = "top",
              ggtheme = theme_gray(), palette = "jco"
) +theme_clean()

fviz_pca_biplot(res.pca.cwm, repel = TRUE,
                col.var = "#2E9FDF", # Variables color
                col.ind = "#696969"  # Individuals color
)


fviz_pca_biplot(res.pca.cwm,
                col.ind = diversidade$Estagio, palette = "jco",
                addEllipses = TRUE, label = "var",
                col.var = "black", repel = TRUE,
                legend.title = "Species")



jpeg(filename = "resultados/Figura4.tiff",
     width = 2500, height = 2000, units = "px", pointsize = 12,
     quality = 75,
     bg = "white", res = 300)
fviz_pca_biplot(res.pca.cwm,
                # Fill individuals by groups
                geom.ind = "point",
                pointshape = 21,
                pointsize = 2.5,
                fill.ind = diversidade$Estagio,
                col.ind = "black",
                # Color variable by groups

                legend.title = list(fill = "Successional Stage", color = "Clusters"),
                repel = TRUE        # Avoid label overplotting
)+
  ggpubr::fill_palette("jco")+      # Indiviual fill color
  ggpubr::color_palette("npg")+      # Variable colors+
theme_classic(base_size = 20)

dev.off()

summary(res.pca.cwm)
