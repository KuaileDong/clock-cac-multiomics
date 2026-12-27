source('scripts/molecular/common.R');library(org.Hs.eg.db);library(GO.db);library(fgsea)
a=fread(paste0(o,'RNA_Presence.csv'))
g=as.data.table(AnnotationDbi::select(org.Hs.eg.db,keys=a$id,keytype='SYMBOL',columns=c('GOALL','ONTOLOGYALL')))
g=unique(g[ONTOLOGYALL=='BP',.(SYMBOL,GOALL)])
sets=split(g$SYMBOL,g$GOALL);sets=sets[lengths(sets)>=30&lengths(sets)<=300]
for(n in names(ids)){
 x=fread(paste0(o,'RNA_',n,'.csv'))
 v=fgseaSimple(sets,setNames(x$t,x$id),nperm=5000,minSize=30,maxSize=300,nproc=1)
 v[,term:=AnnotationDbi::Term(GOTERM[pathway])];v[,leadingEdge:=sapply(leadingEdge,paste,collapse='|')];fwrite(v,paste0(o,'GO_',n,'.csv'))
}
