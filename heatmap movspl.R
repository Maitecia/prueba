setwd("C:/Users/usuario/Desktop/maite/RNAseq/RNASEQ PL/analisis/heatmap R/PL vs MO")

library(RColorBrewer)#display.brewer.all() para ver las paletas de colores 
library(data.table)

# Instalar clusterProfiler si no est� instalado
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("clusterProfiler")

#para hacer el go enrichment de nuevo
install.packages("clusterProfiler")
install.packages("data.table")
install.packages("ggplot2")
install.packages("gridExtra")
install.packages("data.table")
install.packages("viridisLite")
install.packages("pheatmap")

##ENRICHMENT CLUSTERPROFILER
library(clusterProfiler)
library(data.table)
library(ggplot2)
library(gridExtra)# sirve para combinar los gráficos
library(data.table)
library(viridis)
library(pheatmap)

# Leer el archivo CSV o txt, imoprtante que este separado por tabulaciones
datos=fread("pl-mo R.csv")

##Load custom annotation (from biomart)
annotations <- read.delim("mart_export_GO_MG8.txt", sep="\t", header=TRUE)
head(annotations)
length(unique(annotations[,"Gene.stable.ID"]))

#obtengo los genID de los genes que están encada grupo
#filtro mi excel de datos para separar en otra tabla solo los genes up o down regulated
genesup=datos[`PlBzMoPl_vs_PlIzMoPl_DESeq2_(FDR_0.01_FC_2)_regulated` == 1, .(gene_name, `PlBzMoPl_vs_PlIzMoPl_DESeq2_(FDR_0.01_FC_2)_regulated`)]
genIDup=genesup$gene_name

genesdown=datos[`PlBzMoPl_vs_PlIzMoPl_DESeq2_(FDR_0.01_FC_2)_regulated` == (-1), .(gene_name, `PlBzMoPl_vs_PlIzMoPl_DESeq2_(FDR_0.01_FC_2)_regulated`)]
genIDdown=genesdown$gene_name

#UP
#BP: me separa en una lista solo los GO de biological process
gene2go <- annotations[annotations[,"GO.domain"]=="biological_process", c("GO.term.accession", "Gene.stable.ID")]
go2name <- annotations[annotations[,"GO.domain"]=="biological_process", c("GO.term.accession", "GO.term.name")]

#me crea una tabla con los GO de cada gen
goUpBP <- enricher(
  gene = genIDup,    
  TERM2GENE = gene2go,
  TERM2NAME = go2name,
  pvalueCutoff = 0.05)

df <- as.data.frame(goUpBP)
head(df)
write.table(df, file = "Upregulatedbp.txt", sep = "\t", row.names = FALSE, quote = FALSE)

#CC
gene2go <- annotations[annotations[,"GO.domain"]=="cellular_component", c("GO.term.accession", "Gene.stable.ID")]
go2name <- annotations[annotations[,"GO.domain"]=="cellular_component", c("GO.term.accession", "GO.term.name")]

#me crea una tabla con los GO de cada gen
goUpCC <- enricher(
  gene = genIDup,    
  TERM2GENE = gene2go,
  TERM2NAME = go2name,
  pvalueCutoff = 0.05)

df <- as.data.frame(goUpCC)
head(df)
write.table(df, file = "Upregulatedcc.txt", sep = "\t", row.names = FALSE, quote = FALSE)


#MF
gene2go <- annotations[annotations[,"GO.domain"]=="molecular_function", c("GO.term.accession", "Gene.stable.ID")]
go2name <- annotations[annotations[,"GO.domain"]=="molecular_function", c("GO.term.accession", "GO.term.name")]

#me crea una tabla con los GO de cada gen
goUpMF <- enricher(
  gene = genIDup,    
  TERM2GENE = gene2go,
  TERM2NAME = go2name,
  pvalueCutoff = 0.05)

df <- as.data.frame(goUpMF)
head(df)
write.table(df, file = "Upregulatedmf.txt", sep = "\t", row.names = FALSE, quote = FALSE)


plots=list()
plots[[1]]<-dotplot(goUpBP, title="Biological process")
plots[[2]]<-dotplot(goUpCC, title="celullar component")
plots[[3]]<-dotplot(goUpMF, title="Molecular function")
head(plots)


##plot enrichment
pdf("dotplot_up_PlvsMo.pdf",height =8 , width =25 )
grid.arrange(grobs = plots, ncol = 3)
dev.off()

#DOWN
#BP: me separa en una lista solo los GO de biological process
gene2go <- annotations[annotations[,"GO.domain"]=="biological_process", c("GO.term.accession", "Gene.stable.ID")]
go2name <- annotations[annotations[,"GO.domain"]=="biological_process", c("GO.term.accession", "GO.term.name")]

#me crea una tabla con los GO de cada gen
goDownBP <- enricher(
  gene = genIDdown,    
  TERM2GENE = gene2go,
  TERM2NAME = go2name,
  pvalueCutoff = 0.05)

df <- as.data.frame(goDownBP)
head(df)
write.table(df, file = "Downregulatedbp.txt", sep = "\t", row.names = FALSE, quote = FALSE)

#CC
gene2go <- annotations[annotations[,"GO.domain"]=="cellular_component", c("GO.term.accession", "Gene.stable.ID")]
go2name <- annotations[annotations[,"GO.domain"]=="cellular_component", c("GO.term.accession", "GO.term.name")]

#me crea una tabla con los GO de cada gen
goDownCC <- enricher(
  gene = genIDdown,    
  TERM2GENE = gene2go,
  TERM2NAME = go2name,
  pvalueCutoff = 0.05)

df <- as.data.frame(goDownCC)
head(df)
write.table(df, file = "Downregulatedcc.txt", sep = "\t", row.names = FALSE, quote = FALSE)


#MF
gene2go <- annotations[annotations[,"GO.domain"]=="molecular_function", c("GO.term.accession", "Gene.stable.ID")]
go2name <- annotations[annotations[,"GO.domain"]=="molecular_function", c("GO.term.accession", "GO.term.name")]

#me crea una tabla con los GO de cada gen
goDownMF <- enricher(
  gene = genIDdown,    
  TERM2GENE = gene2go,
  TERM2NAME = go2name,
  pvalueCutoff = 0.05)

df <- as.data.frame(goDownMF)
head(df)
write.table(df, file = "Downregulatedmf.txt", sep = "\t", row.names = FALSE, quote = FALSE)


plots=list()
plots[[1]]<-dotplot(goDownBP, title="Biological process")
plots[[2]]<-dotplot(goDownCC, title="celullar component")
plots[[3]]<-dotplot(goDownMF, title="Molecular function")
head(plots)

##plot enrichment
pdf("dotplot_down_PlvsMo.pdf",height =8 , width =25 )
grid.arrange(grobs = plots, ncol = 3)
dev.off()


#haetmap
genID=rbind(cbind("up",as.matrix(read.delim("Upregulatedbp.txt")), "bp"),
            cbind("up",as.matrix(read.delim("Upregulatedcc.txt")), "cc"),
            cbind("up",as.matrix(read.delim("Upregulatedmf.txt")), "mf"),
            cbind("down",as.matrix(read.delim("Downregulatedbp.txt")), "bp"),
            cbind("down",as.matrix(read.delim("Downregulatedcc.txt")), "cc"),
            cbind("down",as.matrix(read.delim("Downregulatedmf.txt")), "mf"))
colnames(genID)[1]="Grupo"
colnames(genID)[14]="term"
head(genID)

#creo vector T/F para seleccionar bp, cc o mf
selbp=genID[, "term"]=="bp" & as.numeric(genID[, "qvalue"])<0.05
selcc=genID[, "term"]=="cc" & as.numeric(genID[, "qvalue"])<0.05
selmf=genID[, "term"]=="mf" & as.numeric(genID[, "qvalue"])<0.05

#ahora voy a crear una tabla 
#nombre de filas = terminos, nombre de col = grupos y valores = Fold.Enrichment

##BP
tablabp <- matrix(NA, nrow = sum(genID[, "term"]=="bp"), ncol = 2)
rownames(tablabp)=genID[selbp,"Description"]
colnames(tablabp)=c("up","down")
head(tablabp)

grupos <- c("up", "down")            
for (i in grupos) {
  filas=selbp & genID[, "Grupo"]==i # Filas de genID que son del grupo i y cumplen el filtro selbp
  if (any(filas)) { # Si hay filas en ese grupo
    termgrupo=genID[filas, "Description"] # Descripciones de selbp que estén en ese grupo i 
    valores=as.numeric(genID[filas, "FoldEnrichment"])#lo mismo con FoldEnrichment
    comunes=intersect(termgrupo, rownames(tablabp)) #intersect está viendo qué descripciones del grupo i están en rownames(tablabp)
    tablabp[comunes, as.character(i)]=valores[match(comunes, termgrupo)]#match(x,y) encuentra la posición de cada elemento de x dentro de y porque puede ser que un termino esté repetido y tenga dos posiciones dentro de termgrupo
  }
}
head(tablabp)

##CC
tablacc <- matrix(NA, nrow = sum(genID[, "term"]=="cc"), ncol = 2)
rownames(tablacc)=genID[selcc,"Description"]
colnames(tablacc)=c("up","down")
head(tablacc)

grupos <- c("up", "down")            
for (i in grupos) {
  filas=selcc & genID[, "Grupo"]==i # Filas de genID que son del grupo i y cumplen el filtro selbp
  if (any(filas)) { # Si hay filas en ese grupo
    termgrupo=genID[filas, "Description"] # Descripciones de selbp que estén en ese grupo i 
    valores=as.numeric(genID[filas, "FoldEnrichment"])#lo mismo con FoldEnrichment
    comunes=intersect(termgrupo, rownames(tablacc)) #intersect está viendo qué descripciones del grupo i están en rownames(tablabp)
    tablacc[comunes, as.character(i)]=valores[match(comunes, termgrupo)]#match(x,y) encuentra la posición de cada elemento de x dentro de y porque puede ser que un termino esté repetido y tenga dos posiciones dentro de termgrupo
  }
}
head(tablacc)


##MF
tablamf <- matrix(NA, nrow = sum(genID[, "term"]=="mf"), ncol = 2)
rownames(tablamf)=genID[selmf,"Description"]
colnames(tablamf)=c("up","down")
head(tablamf)

grupos <- c("up", "down")            
for (i in grupos) {
  filas=selmf & genID[, "Grupo"]==i # Filas de genID que son del grupo i y cumplen el filtro selbp
  if (any(filas)) { # Si hay filas en ese grupo
    termgrupo=genID[filas, "Description"] # Descripciones de selbp que estén en ese grupo i 
    valores=as.numeric(genID[filas, "FoldEnrichment"])#lo mismo con FoldEnrichment
    comunes=intersect(termgrupo, rownames(tablamf)) #intersect está viendo qué descripciones del grupo i están en rownames(tablabp)
    tablamf[comunes, as.character(i)]=valores[match(comunes, termgrupo)]#match(x,y) encuentra la posición de cada elemento de x dentro de y porque puede ser que un termino esté repetido y tenga dos posiciones dentro de termgrupo
  }
}
head(tablamf)

#ahora ordenamos los valores de Fold.Enrichment
ordenBP=order(rowMeans(tablabp, na.rm = TRUE), decreasing = TRUE)#Calcula la media de cada fila para ordenar las barras (no cambia los valores)
tablabp=tablabp[ordenBP, ]
head(tablabp)

ordenCC=order(rowMeans(tablacc, na.rm = TRUE), decreasing = TRUE)
tablacc=tablacc[ordenCC, ]
head(tablacc)

ordenMF=order(rowMeans(tablamf, na.rm = TRUE), decreasing = TRUE)
tablamf=tablamf[ordenMF, ]
head(tablamf)

#heatmap
min=min(tablabp, tablacc, tablamf, na.rm = TRUE)
max=max(tablabp, tablacc, tablamf, na.rm = TRUE)
cortes=seq(min, max, length.out = 101)#Genera una secuencia de 101 valores equidistantes entre el valor min y max. Porque normalmente tienes 100 colores en tu paleta


colores=viridis(100, option = "magma", begin = 1, end = 0.05)

pdf("heatmap_BP_PlvsMo.pdf",height =8 , width =10 )
pheatmap(tablabp, breaks=cortes, angle_col = 0, cluster_rows = F, cluster_cols = F, border_color = "black", na_col = "gray", col=colores, cellwidth = 12, cellheight = 8, fontsize = 7)
dev.off()

pdf("heatmap_CC_PlvsMo.pdf",height =8 , width =10 )
pheatmap(tablacc, breaks=cortes, angle_col = 0, cluster_rows = F, cluster_cols = F, border_color = "black", na_col = "gray", col=colores, cellwidth = 12,cellheight = 8, fontsize = 8)
dev.off()

pdf("heatmap_MF_PlvsMo.pdf",height =8 , width =10 )
pheatmap(tablamf, breaks=cortes, angle_col = 0, cluster_rows = F, cluster_cols = F, border_color = "black", na_col = "gray", col=colores, cellwidth = 12,cellheight = 8, fontsize = 8)
dev.off()

