source('scripts/molecular/common.R')
x=rna()
for(n in names(ids)){
 a=mod(fitblock(x,ids[[n]]));write(a,paste0('RNA_',n));print(a[order(p)][1:3]);print(sum(a$FDR<.05))
}
library(fgsea)
path=gmtPathways('data/annotations/Hallmark_2020.gmt')
for(n in names(ids)){
 a=fread(paste0(o,'RNA_',n,'.csv'));r=setNames(a$t,a$id)
 g=fgseaMultilevel(lapply(path,function(v)unique(v[nzchar(v)])),r,minSize=15,maxSize=500,nproc=1,eps=1e-10)
 g[,leadingEdge:=sapply(leadingEdge,paste,collapse='|')];write(g,paste0('GSEA_',n))
 ii=ids[[n]];X=design(ii);u=camera(x[,ii],ids2indices(path,rownames(x)),X,contrast=ncol(X),inter.gene.cor=NA)
 write(as.data.table(u,keep.rownames='pathway'),paste0('CAMERA_',n))
}
