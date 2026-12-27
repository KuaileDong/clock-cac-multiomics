source('scripts/molecular/common.R')
ann=fread('data/annotations/GPL13534_platform_table.tsv',select=c('ID','CHR','MAPINFO','UCSC_RefGene_Name','Relation_to_UCSC_CpG_Island','Probe_SNPs_10'),quote='')
setnames(ann,c('id','chr','coord','genes','island','snp'))
ann=ann[chr%in%as.character(1:22)&!is.na(coord)]
ann[,gene:=tstrsplit(genes,';',fixed=TRUE,keep=1)[[1]]];ann[,genes:=NULL];ann[island=='',island:='Open sea']
namesM=readLines(paste0(d,'cg.txt'));stopifnot(file.size(paste0(d,'m.bin'))==4*943*length(namesM))
y=rna();Q=qr(covar)
residUnit=function(x){r=qr.resid(Q,t(x));sweep(r,2,sqrt(colSums(r^2)),'/')}
Y=residUnit(y)
fs=file(paste0(d,'m.bin'),'rb');L=list();P=list()
for(j in seq(1,length(namesM),by=4000)){
 ix=j:min(length(namesM),j+3999)
 x=t(matrix(readBin(fs,'numeric',length(ix)*943,size=4),943));rownames(x)=namesM[ix]
 h=ann[match(rownames(x),id)];keep=!is.na(h$id);h=h[keep];x=x[keep,,drop=F]
 L[[length(L)+1]]=lapply(ids,function(i)fitblock(x,i))
 g=match(h$gene,rownames(y));ok=!is.na(g)
 r=colSums(residUnit(x[ok,,drop=F])*Y[,g[ok],drop=F]);df=943-ncol(covar)-1
 P[[length(P)+1]]=data.table(id=h$id[ok],gene=h$gene[ok],r=r,p=2*pt(-abs(r)*sqrt(df/(1-r*r)),df))
 if(j%%40000==1)print(j)
}
close(fs)
e=rbindlist(P);e[,FDR:=p.adjust(p,'BH')];write(e,'eQTM')
for(n in names(ids)){
 a=mod(rbindlist(lapply(L,'[[',n)));a=merge(a,ann,by='id');a[,strict:=ifelse(is.na(snp)|snp=='',TRUE,FALSE)]
 a[strict==TRUE,FDRstrict:=p.adjust(p,'BH')]
 write(a,paste0('EWAS_',n))
 reg=a[,.(n=.N,p=min(1,min(sort(p)*.N/seq_len(.N))),meanBeta=mean(beta)),by=.(chr,start=floor((coord-1)/1000)*1000+1)][n>=3];reg[,FDR:=p.adjust(p,'BH')];write(reg,paste0('regions_',n))
 b=fread(paste0(o,'RNA_',n,'.csv'))
 u=merge(merge(e,a[,.(id,M=beta,qM=FDR)],by='id'),b[,.(gene=id,R=beta,qR=FDR)],by='gene')
 write(u[FDR<.05],paste0('joint_',n))
}
